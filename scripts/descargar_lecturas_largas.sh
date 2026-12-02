#!/usr/bin/env bash
# Descarga las lecturas largas (Oxford Nanopore) públicas de la prueba con Flye
# (datos/prueba_largas/muestras.csv). Se guardan en datos/muestras/nanopore/ (no se suben a GitHub).
#   - M21: SRR26415500, Xanthomonas euvesicatoria T0319-01, tomate, Taiwán, GridION (BioSample SAMN37865270)
#   - M22: SRR30293567, Xanthomonas vesicatoria WHRI 8302, tomate, Argentina, PromethION (BioSample SAMN40354507)
#
# Fuente: el servicio de NCBI que entrega el FASTQ directo (sra-reads-be). Se usa en vez de ENA porque, desde este
# equipo, ENA bajaba a 70-300 KB/s (unos 40 min a 2 h por archivo) y NCBI a ~2 MB/s (problema T22 de la bitácora).
# Como el archivo de NCBI no es el mismo que el de ENA, no se puede usar el MD5 de ENA: se comprueba que el número de
# lecturas y de bases sea el que publica ENA (read_count y base_count).
# Uso (desde la raíz del proyecto):  bash scripts/descargar_lecturas_largas.sh
set -euo pipefail

DESTINO="datos/muestras/nanopore"
mkdir -p "$DESTINO"

# id | corrida | lecturas | bases (de ENA, campo read_count y base_count)
LECTURAS=(
  "M21|SRR26415500|60538|716726877"
  "M22|SRR30293567|109946|723246113"
)

for entrada in "${LECTURAS[@]}"; do
  IFS='|' read -r id corrida lecturas bases <<< "$entrada"
  archivo="$DESTINO/${id}_nanopore.fastq.gz"
  if [ -f "$archivo.listo" ]; then echo "$id: ya existe"; continue; fi
  echo "Descargando $id ($corrida, unos 650 MB)"
  curl -sSL --retry 3 -o "$archivo" "https://trace.ncbi.nlm.nih.gov/Traces/sra-reads-be/fastq?acc=$corrida"
  # Cada lectura FASTQ ocupa 4 líneas; la 2.a es la secuencia.
  conteo=$(gzip -dc "$archivo" | awk 'NR % 4 == 2 {n++; b += length($0)} END {print n "|" b}')
  if [ "$conteo" != "$lecturas|$bases" ]; then
    echo "$id: se esperaban $lecturas lecturas y $bases bases, llegaron ${conteo/|/ lecturas y } bases. Repite la descarga."
    exit 1
  fi
  echo "$id: $lecturas lecturas y $bases bases, como en ENA"
  touch "$archivo.listo"
done
echo "Listo: $DESTINO"
