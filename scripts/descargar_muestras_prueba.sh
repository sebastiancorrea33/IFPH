#!/usr/bin/env bash
# Descarga los genomas y las lecturas públicas de la corrida de prueba real
# (datos/prueba_real/muestras.csv). Se guardan en datos/muestras/ (no se sube a GitHub).
#   - Genomas: NCBI con 'datasets'.
#   - Lecturas de M04 (SRR5196181, P. syringae pv. actinidiae NZ43): ENA.
#     Se toman 400 000 pares (unas 30x) para que SPAdes quepa en poca memoria.
# Uso (desde la raíz del proyecto):  bash scripts/descargar_muestras_prueba.sh
set -euo pipefail

DESTINO="datos/muestras"
mkdir -p "$DESTINO"
command -v datasets >/dev/null || export PATH="$HOME/bioinformatica/software/ncbi:$PATH"
command -v datasets >/dev/null || { echo "Falta datasets"; exit 1; }

# id | acceso de NCBI
GENOMAS=(
  "M01|GCF_002966555.1"
  "M02|GCF_000192045.2"
  "M03|GCF_001908775.1"
  "CTRL_POS|GCF_041379965.2"
  "CTRL_NEG|GCF_000005845.2"
)
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

for entrada in "${GENOMAS[@]}"; do
  IFS='|' read -r id acceso <<< "$entrada"
  if [ -s "$DESTINO/$id.fasta" ]; then echo "$id: ya existe"; continue; fi
  echo "Descargando $id ($acceso)"
  datasets download genome accession "$acceso" --include genome --filename "$TMP/$id.zip" </dev/null >/dev/null
  unzip -q -o "$TMP/$id.zip" -d "$TMP/$id"
  cp "$(find "$TMP/$id" -name '*.fna' | head -n 1)" "$DESTINO/$id.fasta"
done

# Lecturas de M04
LECTURAS="$DESTINO/SRR5196181"
mkdir -p "$LECTURAS"
for r in 1 2; do
  completo="$LECTURAS/SRR5196181_$r.fastq.gz"
  # El archivo .listo marca que la descarga terminó; si se cortó, curl -C - la continúa.
  if [ ! -f "$completo.listo" ]; then
    echo "Descargando SRR5196181_$r (ENA, unos 300 MB)"
    curl -sS -C - -o "$completo" "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR519/001/SRR5196181/SRR5196181_$r.fastq.gz"
    touch "$completo.listo"
  fi
  sub="$LECTURAS/M04_R$r.fastq.gz"
  if [ ! -s "$sub" ]; then
    # 400 000 pares = 1 600 000 líneas (cada lectura FASTQ ocupa 4 líneas)
    (gzip -dc "$completo" | head -n 1600000 | gzip > "$sub") || true
  fi
done
echo "Listo: $(ls "$DESTINO"/*.fasta | wc -l) genomas y lecturas de M04 en $DESTINO"
