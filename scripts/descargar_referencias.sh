#!/usr/bin/env bash
# Baja los genomas de docs/referencias_accesiones.csv y los guarda como <id>.fasta
set -euo pipefail

DESTINO="${1:-datos_prueba/referencias}"
TABLA="docs/referencias_accesiones.csv"

command -v datasets >/dev/null || { echo "Falta datasets (activa ifph)"; exit 1; }
command -v unzip >/dev/null || { echo "Falta unzip"; exit 1; }
[ -f "$TABLA" ] || { echo "No existe $TABLA"; exit 1; }

mkdir -p "$DESTINO"
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

while IFS=, read -r id acc resto; do
  if [ -s "$DESTINO/$id.fasta" ]; then
    echo "$id: ya existe, se omite"
    continue
  fi
  echo "Descargando $id ($acc)"
  datasets download genome accession "$acc" --include genome --filename "$TMP/$id.zip" </dev/null
  unzip -q -o "$TMP/$id.zip" -d "$TMP/$id" </dev/null
  n=$(find "$TMP/$id" -name '*.fna' | wc -l)
  if [ "$n" -ne 1 ]; then
    echo "ERROR: $id tiene $n archivos .fna, se esperaba 1"
    exit 1
  fi
  cp "$(find "$TMP/$id" -name '*.fna')" "$DESTINO/$id.fasta"
done < <(tail -n +2 "$TABLA")

echo "Listo: $(ls "$DESTINO"/*.fasta | wc -l) genomas en $DESTINO"
