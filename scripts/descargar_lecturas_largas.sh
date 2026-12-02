#!/usr/bin/env bash
# Descarga las lecturas largas públicas de las pruebas con Flye. Se guardan en datos/muestras/ (no se suben a GitHub).
# Nanopore (datos/prueba_largas/muestras.csv), en datos/muestras/nanopore/:
#   - M21: SRR26415500, Xanthomonas euvesicatoria T0319-01, tomate, Taiwán, GridION (BioSample SAMN37865270)
#   - M22: SRR30293567, Xanthomonas vesicatoria WHRI 8302, tomate, Argentina, PromethION (BioSample SAMN40354507)
# PacBio (datos/prueba_pacbio/muestras.csv), en datos/muestras/pacbio/:
#   - M24: SRR1973780, Pseudomonas syringae pv. tomato B13-200, tomate, Canadá, PacBio RS II (BioSample SAMN03481242)
#     NCBI entrega una lectura por pozo (ZMW) y ENA las sub-lecturas, así que los números no son los de ENA:
#     se comprueban los de la copia de NCBI bajada el 2026-12-02 (163 522 lecturas de los 163 482 pozos de ENA). T24.
#   - M25: SRR22094557, Xanthomonas phaseoli pv. phaseoli BRA241, fríjol, Brasil, PacBio Sequel II (BioSample SAMN31508446).
#     El protocolo dice HiFi, pero lo que está en SRA son sub-lecturas crudas (Flye midió 11,7 % de divergencia; T25).
#     Esta se baja de ENA (110 MB) y se comprueba con el MD5 de ENA, porque es pequeña.
# PacBio HiFi (datos/prueba_pacbio_hifi/muestras.csv), en datos/muestras/pacbio/:
#   - M26: SRR36530850, Pseudomonas syringae ABR5, manzano, EE. UU., PacBio Revio HiFi (BioSample SAMN50736749)
#
# Fuente: el servicio de NCBI que entrega el FASTQ directo (sra-reads-be). Se usa en vez de ENA porque, desde este
# equipo, ENA bajaba a 70-300 KB/s (unos 40 min a 2 h por archivo) y NCBI a ~2 MB/s (problema T22 de la bitácora).
# Como el archivo de NCBI no es el mismo que el de ENA, no se puede usar el MD5 de ENA: se comprueba que el número de
# lecturas y de bases sea el que publica ENA (read_count y base_count).
# Uso (desde la raíz del proyecto):  bash scripts/descargar_lecturas_largas.sh
set -euo pipefail


# id | corrida | tecnología | lecturas | bases (Nanopore: read_count y base_count de ENA; PacBio: ver arriba)
LECTURAS=(
  "M21|SRR26415500|nanopore|60538|716726877"
  "M22|SRR30293567|nanopore|109946|723246113"
  "M24|SRR1973780|pacbio|163522|773119372"
  "M26|SRR36530850|pacbio|179450|2172686251"
)
# id | URL de ENA | MD5 de ENA (campo fastq_md5)
LECTURAS_ENA=(
  "M25|https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR220/057/SRR22094557/SRR22094557_subreads.fastq.gz|cac9917b38ff780185d0ae9e9bec25c0"
)

for entrada in "${LECTURAS[@]}"; do
  IFS='|' read -r id corrida tecnologia lecturas bases <<< "$entrada"
  DESTINO="datos/muestras/$tecnologia"
  mkdir -p "$DESTINO"
  archivo="$DESTINO/${id}_$tecnologia.fastq.gz"
  if [ -f "$archivo.listo" ]; then echo "$id: ya existe"; continue; fi
  echo "Descargando $id ($corrida, 250 a 650 MB)"
  curl -sSL --retry 3 -o "$archivo" "https://trace.ncbi.nlm.nih.gov/Traces/sra-reads-be/fastq?acc=$corrida"
  # Cada lectura FASTQ ocupa 4 líneas; la 2.a es la secuencia.
  conteo=$(gzip -dc "$archivo" | awk 'NR % 4 == 2 {n++; b += length($0)} END {print n "|" b}')
  if [ "$conteo" != "$lecturas|$bases" ]; then
    echo "$id: se esperaban $lecturas lecturas y $bases bases, llegaron ${conteo/|/ lecturas y } bases. Repite la descarga."
    exit 1
  fi
  echo "$id: $lecturas lecturas y $bases bases, como se esperaba"
  touch "$archivo.listo"
done
for entrada in "${LECTURAS_ENA[@]}"; do
  IFS='|' read -r id url md5 <<< "$entrada"
  archivo="datos/muestras/pacbio/${id}_pacbio.fastq.gz"
  mkdir -p datos/muestras/pacbio
  if [ -f "$archivo.listo" ]; then echo "$id: ya existe"; continue; fi
  echo "Descargando $id de ENA"
  curl -sSL --retry 3 -C - -o "$archivo" "$url"
  if [ "$(md5sum "$archivo" | cut -d' ' -f1)" != "$md5" ]; then
    echo "$id: el MD5 no coincide con el de ENA. Bórralo y repite la descarga."
    exit 1
  fi
  echo "$id: MD5 igual al de ENA"
  touch "$archivo.listo"
done
echo "Listo: datos/muestras/nanopore y datos/muestras/pacbio"
