#!/usr/bin/env bash
# Prepara los datos que piden las pruebas de IFPH (tests/test_quality_control.py,
# tests/test_assembly.py y tests/test_host_filter.py). No se suben a GitHub.
#   tests/data/SRR5196181_{1,2}.fastq                       10 000 pares de SRR5196181
#   results/assembly/SRR5196181_illumina_spades/            SPAdes con esos pares
#   references/ICMP11292_reference/ncbi_dataset/...         genoma GCF_001467365.2
# Necesita las lecturas completas: bash scripts/descargar_muestras_prueba.sh
# Uso (desde la raíz del proyecto):  bash scripts/preparar_datos_tests.sh
set -euo pipefail
command -v datasets >/dev/null || export PATH="$HOME/bioinformatica/software/ncbi:$PATH"

LECTURAS="datos/muestras/SRR5196181"
mkdir -p tests/data
for r in 1 2; do
  destino="tests/data/SRR5196181_$r.fastq"
  [ -s "$destino" ] || gzip -dc "$LECTURAS/SRR5196181_$r.fastq.gz" | head -n 40000 > "$destino" || true
done
echo "Lecturas de prueba: $(( $(wc -l < tests/data/SRR5196181_1.fastq) / 4 )) pares"

ENS="results/assembly/SRR5196181_illumina_spades"
if [ ! -s "$ENS/contigs.fasta" ]; then
  mkdir -p results/assembly
  spades.py -1 tests/data/SRR5196181_1.fastq -2 tests/data/SRR5196181_2.fastq \
            -o "$ENS" -t 4 -m 3 --careful > /dev/null
fi
echo "Ensamblaje de prueba: $(grep -c '>' "$ENS/contigs.fasta") contigs"

REF="references/ICMP11292_reference"
if [ ! -d "$REF/ncbi_dataset" ]; then
  mkdir -p "$REF"
  datasets download genome accession GCF_001467365.2 --include genome --filename "$REF/ref.zip" </dev/null > /dev/null
  unzip -q -o "$REF/ref.zip" -d "$REF"
fi
echo "Referencia: $(find "$REF" -name '*.fna')"
