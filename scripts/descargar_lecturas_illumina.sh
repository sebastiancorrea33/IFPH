#!/usr/bin/env bash
# Descarga las lecturas Illumina públicas de la prueba con SPAdes (datos/prueba_illumina/muestras.csv).
# Se guardan en datos/muestras/illumina/ (no se suben a GitHub).
#   - M23: SRR38483502, Xanthomonas euvesicatoria P750, EE. UU. 2008, Illumina pareadas 2x251 (BioSample SAMN59623478)
#     340 077 pares, 167 Mb en total (unas 30x de un genoma de 5,4 Mb): SPAdes las usa todas en un equipo de 4 GB.
# Fuente: ENA. Se comprueba el MD5 que publica ENA (campo fastq_md5). Si la descarga se corta, curl -C - la continúa.
# Uso (desde la raíz del proyecto):  bash scripts/descargar_lecturas_illumina.sh
# Escrito por Claude el 2026-12-02.
set -euo pipefail

DESTINO="datos/muestras/illumina"
mkdir -p "$DESTINO"
URL="https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR384/002/SRR38483502"

# lectura | MD5 de ENA
ARCHIVOS=(
  "SRR38483502_1.fastq.gz|1d9c5a86a68190a32b9f8e4e4c7da161"
  "SRR38483502_2.fastq.gz|4ed6a8180de29c8c8481864bdbc7350d"
)

for entrada in "${ARCHIVOS[@]}"; do
  IFS='|' read -r nombre md5 <<< "$entrada"
  archivo="$DESTINO/$nombre"
  if [ -f "$archivo.listo" ]; then echo "$nombre: ya existe"; continue; fi
  echo "Descargando $nombre (unos 70 MB)"
  curl -sSL --retry 3 -C - -o "$archivo" "$URL/$nombre"
  if [ "$(md5sum "$archivo" | cut -d' ' -f1)" != "$md5" ]; then
    echo "$nombre: el MD5 no coincide con el de ENA. Bórralo y repite la descarga."
    exit 1
  fi
  echo "$nombre: MD5 igual al de ENA"
  touch "$archivo.listo"
done
echo "Listo: $DESTINO"
