# IFPH

Identificación de fitopatógenos (*Pseudomonas* y *Xanthomonas*) y sus posibles hospedantes a partir de
secuencias genómicas. De un genoma (o de lecturas Illumina) a un reporte por muestra: especie, nivel de
confianza, patovar probable, hospedantes y recomendaciones de manejo.

Este proyecto une dos partes que antes iban separadas:

| Parte | Qué hace | Quién | Carpeta |
| --- | --- | --- | --- |
| **IFPH** (bioinformática) | calidad, ensamblaje, ANI, genes marcadores, árbol, virulencia | Sebastián Correa y Valentina Mariño | `modules/`, `tests/`, `scripts/` |
| **SolanaScan** (programación) | lee los resultados, decide especie y patovar, escribe los reportes | Santiago y Valentina Mariño | `src/`, `pruebas/`, `plantillas/`, `app.py` |

Las dos partes se hablan por el **contrato de datos** (`docs/contrato_datos.md`): 7 archivos por corrida.

> Rama `ifph`: integración hecha el 2026-11-30 (la armó Claude a pedido de Santiago; ver `bitacora.md`).
> Proyecto de las materias de Bioinformática y de Fundamentos de programación para ciencias biológicas,
> Universidad Nacional de Colombia.

> **Guía completa** (qué hace, cómo se corre, qué muestras recibe, cómo se descargan y nombran, dónde quedan los resultados
> y cómo correr solo SolanaScan): [`docs/GUIA_IFPH.md`](docs/GUIA_IFPH.md).

## Flujo

```
muestras.csv ──► [1] lecturas: fastp + FastQC ──► SPAdes ──┐   (solo si la muestra trae lecturas)
                 genoma ensamblado ─────────────────────────┤
                                                            ▼
                 [2] fastANI contra las referencias ──────► ani.tsv
                 [3] gyrB, rpoD, rpoB con blastn ─────────► blast.tsv
                 [4] árbol MLSA (MAFFT + IQ-TREE) ────────► arbol.nwk      (o GToTree con --arbol gtotree)
                 [5] DIAMOND + PHI-base ──────────────────► virulencia.tsv
                 [6] metadatos y controles ───────────────► metadatos.csv, controles.csv, referencias.csv
                                                            ▼
                 [7] SolanaScan ──► reportes/<muestra>/reporte.html (+ reporte.json)
```

## Uso

```bash
source .venv/bin/activate

# Todo el flujo, de la secuencia al reporte
python ifph.py --muestras datos/prueba_real/muestras.csv --controles datos/prueba_real/controles.csv

# Solo la parte de reportes, con una corrida ya hecha (o con los datos simulados)
python solanascan.py --entrada corridas/<corrida> --salida corridas/<corrida>/reportes
python solanascan.py                  # datos simulados -> resultados/

streamlit run app.py                  # app web (http://localhost:8501): flujo completo, solo SolanaScan o ver corridas
pytest                                # pruebas (pruebas/ de SolanaScan y tests/ de IFPH)
```

Opciones de `ifph.py`: `--hilos`, `--memoria` (GB para SPAdes), `--arbol mlsa|gtotree|ninguno`,
`--bootstrap`, `--referencias REF_Pst_01 ...` (usar solo algunas), `--nombre`, `--sin-reporte`.

### `muestras.csv`

Una fila por muestra. Cada una trae **o** un genoma (`genoma`) **o** dos archivos de lecturas Illumina
(`lecturas_r1`, `lecturas_r2`). Los controles `CTRL_POS` y `CTRL_NEG` van como una muestra más; lo que
se espera de ellos va en `controles.csv`.

```
id_muestra,genoma,lecturas_r1,lecturas_r2,plataforma,fecha,hospedante_origen,municipio
M01,datos/muestras/M01.fasta,,,Illumina,2026-11-30,tomate,
M04,,datos/muestras/SRR5196181/M04_R1.fastq.gz,datos/muestras/SRR5196181/M04_R2.fastq.gz,Illumina,2026-11-30,kiwi,
```

## Datos de prueba

| Carpeta | Qué es | Cómo se obtiene |
| --- | --- | --- |
| `datos/entrada/corrida_prueba/` | 7 archivos **simulados** para probar cada camino de SolanaScan | ya está en el repositorio |
| `datos/entrada/corrida_6_muestras/`, `corrida_22_muestras/` | los 7 archivos de las corridas reales, para correr solo SolanaScan | ya están |
| `datos/entrada/errores/` | la corrida de 22 con un error cada una (`LEEME.md`) | `python scripts/crear_corridas_con_error.py` |
| `datos/prueba_muchas/` | `muestras.csv` de 22 muestras públicas | `python scripts/descargar_genomas.py --tabla datos/prueba_muchas/accesiones.csv --destino datos/muestras` |
| `datos/perfiles/` | genomas para calcular los perfiles de patovar | `python scripts/calcular_perfiles.py` |
| `docs/ejemplo_corrida/` | ejemplo del formato que hizo IFPH (casi todo inventado; ver su `LEEME.md`) | ya está |
| `datos/prueba_real/` | `muestras.csv` y `controles.csv` con **genomas y lecturas públicas** | `bash scripts/descargar_muestras_prueba.sh` |
| `datos/genomas_referencia/` | los 14 genomas de `docs/referencias_accesiones.csv` | `bash scripts/descargar_referencias.sh datos/genomas_referencia` (o solo, al correr `ifph.py`) |
| `datos/phibase/` | PHI-base 4.19 (CC BY 4.0) | ya está el FASTA; la base de DIAMOND se crea sola |
| `tests/data/`, `results/`, `references/` | datos de las pruebas originales de IFPH | `bash scripts/preparar_datos_tests.sh` |

Los genomas, las lecturas y las corridas **no se suben** a GitHub (`.gitignore`).

## Instalación

Probado en Ubuntu 22.04 (WSL 2) con 3,7 GB de RAM y 12 núcleos.

1. Python y el entorno: `python3 -m venv .venv && source .venv/bin/activate && pip install -r requirements.txt`
2. Programas de bioinformática. Con conda: `conda env create -f environment.yml`. Sin conda (como se probó):
   - de Ubuntu (`apt`): `ncbi-blast+ mafft iqtree diamond-aligner spades fastp fastqc bowtie2 samtools`
   - ejecutables sueltos en `~/bioinformatica/software/`: fastANI 1.34 (GitHub ParBLiSS/FastANI) y
     `datasets` (NCBI). `ifph.py` los busca ahí aunque no estén en el `PATH` (`config.CARPETAS_PROGRAMAS_EXTRA`).
3. Opcional, para `--arbol gtotree` (probado el 2026-12-01; ocupa ~2,1 GB):

   ```bash
   curl -L -O https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
   bash Miniforge3-Linux-x86_64.sh -b -p ~/miniforge3          # -b: sin preguntas y sin tocar el .bashrc
   ~/miniforge3/bin/conda create -y -n gtotree -c conda-forge -c bioconda --strict-channel-priority gtotree
   ```

   `ifph.py` busca conda en el `PATH` y en `~/miniforge3` (`config.CONDA_POSIBLES`), y comprueba que exista el ambiente `gtotree`.
   minimap2, para lecturas largas, todavía no está.

Detalles y versiones: `docs/instalacion.md` y `docs/DEPENDENCIAS.md`.

## Estructura

```
├── ifph.py                   # flujo completo (secuencia -> reporte)
├── solanascan.py             # solo reportes (7 archivos -> reporte)
├── app.py                    # app web (Streamlit)
├── config.py                 # rutas, columnas del contrato, umbrales y programas (uno solo para las dos partes)
├── modules/                  # IFPH: calidad, ensamblaje, ANI, marcadores, árbol, virulencia
├── src/                      # SolanaScan: carga, limpieza, identificación, controles, virulencia, reporte
├── tests/                    # pruebas de IFPH
├── pruebas/                  # pruebas de SolanaScan, resultados esperados y casos de error
├── scripts/                  # descargas y preparación de datos
├── plantillas/               # plantilla HTML del reporte
├── datos/
│   ├── entrada/corrida_prueba/   # datos simulados
│   ├── referencia/               # hospedantes.csv y plantillas de genes marcadores
│   ├── prueba_real/              # muestras.csv y controles.csv de la prueba con datos públicos
│   └── phibase/                  # PHI-base 4.19
├── corridas/                 # salidas de ifph.py (no se suben)
├── docs/                     # contrato de datos, flujo, instalación, guías
├── PLAN.md, bitacora.md, CLAUDE.md
```

## Limitaciones

- Los textos de `datos/referencia/hospedantes.csv` son **ilustrativos** hasta verificarlos con literatura. Los perfiles de genes se
  calcularon con PHI-base y 37 genomas de NCBI (`docs/perfiles_virulencia.md`), con pocos genomas por patovar.
- Los umbrales de `config.py` son una propuesta sin calibrar.
- El árbol MLSA usa 3 genes: tiene menos resolución que GToTree (172 genes).
- Los genes de virulencia de DIAMOND + PHI-base son **candidatos**, no prueba de virulencia.
- Solo hay 14 referencias: una muestra de una especie que no está entre ellas no se puede identificar por ANI.
