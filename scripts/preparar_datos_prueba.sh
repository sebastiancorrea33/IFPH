#!/usr/bin/env bash
# Descarga los tres genomas de prueba de NCBI y arma una corrida de ejemplo:
#   datos_prueba/corrida_ejemplo/genomas/M01.fasta
#   datos_prueba/corrida_ejemplo/referencias/REF_*.fasta
#   datos_prueba/corrida_ejemplo/referencias.csv
# Hace falta el ambiente ifph activo (usa el programa 'datasets').
# Uso: bash scripts/preparar_datos_prueba.sh [carpeta_destino]
set -euo pipefail

RAIZ="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DESTINO="${1:-$RAIZ/datos_prueba/corrida_ejemplo}"

# codigo_corto | acceso_NCBI | carpeta
GENOMAS=(
  "M01|GCF_000007805.1|genomas"
  "REF_Pst_01|GCF_000007805.1|referencias"
  "REF_Pad_01|GCF_004124255.1|referencias"
  "REF_Xal_01|GCF_009931595.1|referencias"
)

if ! command -v datasets >/dev/null 2>&1; then
  echo "ERROR: no se encontró 'datasets'. ¿Activaste el ambiente ifph? (conda activate ifph)" >&2
  exit 1
fi

# Si ya está todo, no se descarga de nuevo.
faltan=0
for entrada in "${GENOMAS[@]}"; do
  IFS='|' read -r codigo acceso carpeta <<< "$entrada"
  [ -s "$DESTINO/$carpeta/$codigo.fasta" ] || faltan=1
done
if [ "$faltan" -eq 0 ] && [ -s "$DESTINO/referencias.csv" ]; then
  echo "Los datos de prueba ya están en $DESTINO"
  exit 0
fi

TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

printf '%s\n' GCF_000007805.1 GCF_004124255.1 GCF_009931595.1 > "$TMP/accesos.txt"
echo "Descargando 3 genomas de NCBI..."
datasets download genome accession --inputfile "$TMP/accesos.txt" --filename "$TMP/genomas.zip"
python -m zipfile -e "$TMP/genomas.zip" "$TMP/descomprimido"

for entrada in "${GENOMAS[@]}"; do
  IFS='|' read -r codigo acceso carpeta <<< "$entrada"
  origen="$(find "$TMP/descomprimido/ncbi_dataset/data/$acceso" -name '*.fna' | head -n 1)"
  if [ -z "$origen" ]; then
    echo "ERROR: no se encontró el genoma $acceso en la descarga" >&2
    exit 1
  fi
  mkdir -p "$DESTINO/$carpeta"
  cp "$origen" "$DESTINO/$carpeta/$codigo.fasta"
done

cat > "$DESTINO/referencias.csv" <<'CSV'
id_referencia,especie,patovar
REF_Pst_01,Pseudomonas syringae,pv. tomato
REF_Pad_01,Candidatus Pseudomonas adelgestsugas,
REF_Xal_01,Xanthomonas albilineans,
CSV

echo "Listo: $DESTINO"
