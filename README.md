# IFPH

Identificación de fitopatógenos (*Pseudomonas* y *Xanthomonas*) y sus posibles hospedantes a partir de
secuencias genómicas. De un genoma (o de lecturas Illumina, Nanopore o PacBio) a un reporte por muestra: especie, nivel de
confianza, patovar probable, hospedantes y recomendaciones de manejo.

Este proyecto une dos partes que antes iban separadas:

| Parte | Qué hace | Quién | Carpeta |
| --- | --- | --- | --- |
| **IFPH** (bioinformática) | calidad, ensamblaje, ANI, genes marcadores, árbol, virulencia | Sebastián Correa y Valentina Mariño | `modules/`, `tests/`, `scripts/` |
| **SolanaScan** (programación) | lee los resultados, decide especie y patovar, escribe los reportes | Santiago y Valentina Mariño | `src/`, `pruebas/`, `plantillas/`, `app.py` |

Las dos partes se pasan 7 archivos por corrida (qué trae cada uno: `docs/GUIA_IFPH.md`, sección 7).

> Rama `ifph`: Proyecto de las materias de Bioinformática y de Fundamentos de programación para ciencias biológicas,
> Universidad Nacional de Colombia.

> **¿Primera vez?** Empieza por [`docs/PASO_A_PASO.md`](docs/PASO_A_PASO.md): desde un computador vacío (Windows, Linux o Mac)
> hasta el primer reporte, sin suponer que ya sabes de terminal ni de bioinformática.
>
> **Guía técnica** (cada etapa, opciones, qué muestras recibe, cómo se descargan y nombran, dónde quedan los resultados
> y cómo correr solo SolanaScan): [`docs/GUIA_IFPH.md`](docs/GUIA_IFPH.md).

## Flujo

```
muestras.csv ──► [1] lecturas: fastp + FastQC ──► SPAdes ──┐   (solo si la muestra trae lecturas Illumina)
                 lecturas largas: las más largas ──► Flye ──┤   (solo si trae Nanopore o PacBio)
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

# Todo el flujo, de la secuencia al reporte (genomas y lecturas Illumina)
python ifph.py --muestras datos/prueba_real/muestras.csv --controles datos/prueba_real/controles.csv --nombre prueba_6

# Con lecturas largas Nanopore (necesita Flye)
python ifph.py --muestras datos/prueba_largas/muestras.csv --controles datos/prueba_largas/controles.csv --nombre prueba_largas

# Solo la parte de reportes, con una corrida ya hecha (o con los datos simulados)
python solanascan.py --entrada corridas/<corrida> --salida corridas/<corrida>/reportes
python solanascan.py                  # datos simulados -> resultados/

streamlit run app.py                  # app web (http://localhost:8501): flujo completo, solo SolanaScan o ver corridas
pytest                                # pruebas (pruebas/ de SolanaScan y tests/ de IFPH)
```

Opciones de `ifph.py`: `--hilos`, `--memoria` (GB para SPAdes), `--max-pares` (usar solo N pares de lecturas Illumina),
`--arbol mlsa|gtotree|ninguno`, `--bootstrap`, `--referencias REF_Pst_01 ...` (usar solo algunas), `--nombre`, `--sin-reporte`.
`python ifph.py --help` las explica.

### `muestras.csv`

Una fila por muestra. Cada una trae **una** de estas: un genoma (`genoma`), dos archivos de lecturas Illumina
(`lecturas_r1`, `lecturas_r2`) o un archivo de lecturas largas (`lecturas_largas`, columna opcional; ver `datos/prueba_largas/muestras.csv`). Los controles `CTRL_POS` y `CTRL_NEG` van como una muestra más; lo que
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
| `datos/entrada/errores/` | la corrida de 22 con un error cada una (`LEEME.md`) | ya están |
| `datos/prueba_muchas/` | `muestras.csv` de 22 muestras públicas | `python scripts/descargar_genomas.py --tabla datos/prueba_muchas/accesiones.csv --destino datos/muestras` |
| `docs/ejemplo_corrida/` | ejemplo del formato que hizo IFPH (casi todo inventado; ver su `LEEME.md`) | ya está |
| `datos/prueba_real/` | `muestras.csv` y `controles.csv` con **genomas y lecturas públicas** | `bash scripts/descargar_muestras_prueba.sh` |
| `datos/prueba_largas/` | `muestras.csv` con **lecturas Nanopore públicas** (M21 y M22) | `bash scripts/descargar_lecturas_largas.sh` |
| `datos/entrada/corrida_nanopore_4_muestras/` | los 7 archivos de la corrida con lecturas largas, para correr solo SolanaScan | ya está |
| `datos/prueba_illumina/` | `muestras.csv` con **lecturas Illumina públicas** (M23) | `bash scripts/descargar_lecturas_illumina.sh` |
| `datos/prueba_pacbio_hifi/`, `datos/prueba_pacbio/` | **lecturas PacBio públicas**: HiFi (M26) y crudas (M24, M25; necesitan ~8 GB de RAM, ver `docs/GUIA_IFPH.md`) | `bash scripts/descargar_lecturas_largas.sh` |
| `datos/entrada/corrida_illumina_3_muestras/`, `corrida_pacbio_hifi_3_muestras/` | los 7 archivos de esas corridas, para correr solo SolanaScan | ya están |
| `datos/genomas_referencia/` | los 14 genomas de `docs/referencias_accesiones.csv` | `bash scripts/descargar_referencias.sh datos/genomas_referencia` (o solo, al correr `ifph.py`) |
| `datos/phibase/` | PHI-base 4.19 (CC BY 4.0) | ya está el FASTA; la base de DIAMOND se crea sola |
| `tests/data/`, `results/`, `references/` | datos de las pruebas originales de IFPH | `bash scripts/preparar_datos_tests.sh` |

Los genomas, las lecturas y las corridas **no se suben** a GitHub (`.gitignore`).

## Instalación

Paso a paso para cada sistema (Windows con WSL, Ubuntu, otros Linux y Mac): [`docs/PASO_A_PASO.md`](docs/PASO_A_PASO.md).
Resumen de lo que se probó, en Ubuntu 22.04 (WSL 2) con 3,7 GB de RAM y 12 núcleos:

1. Programas de Ubuntu: `sudo apt install python3-venv curl unzip ncbi-blast+ mafft iqtree diamond-aligner spades fastp fastqc`
2. fastANI 1.34 (GitHub ParBLiSS/FastANI) y `datasets` (NCBI), sueltos en `~/bioinformatica/software/fastani/` y
   `~/bioinformatica/software/ncbi/`. `ifph.py` los busca ahí aunque no estén en el `PATH` (`config.CARPETAS_PROGRAMAS_EXTRA`).
3. Python: `python3 -m venv .venv && source .venv/bin/activate && pip install -r requirements.txt`
4. Opcional, con Miniforge en `~/miniforge3`: `conda env create -f environment_gtotree.yml` (para `--arbol gtotree`, ~2,1 GB) y
   `conda env create -f environment_flye.yml` (para lecturas largas, ~280 MB). `ifph.py` encuentra los ambientes solo (`config.CONDA_POSIBLES`).
5. Comprobar: `python scripts/revisar_instalacion.py`.

En Mac y en Linux que no sean Ubuntu, todo se instala con conda: `conda env create -f environment.yml` (programas del flujo, filtro
de hospedante y las librerías de `requirements.txt`). Conda resuelve los tres archivos `environment*.yml` en Linux, Mac Intel y
Mac Apple Silicon (comprobado con `--dry-run` el 2026-12-01). Pero ese camino **no se ha probado** con una corrida completa, y trae
versiones más nuevas (IQ-TREE 3, SPAdes 4). Detalle: `docs/PASO_A_PASO.md`, sección 7.

Más detalle: `docs/PASO_A_PASO.md` (instalación en cada sistema) y `docs/GUIA_IFPH.md` (cada etapa y sus opciones).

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
│   ├── entrada/                  # los 7 archivos de corridas para correr solo SolanaScan:
│   │   ├── corrida_prueba/       #   datos simulados
│   │   ├── corrida_6_muestras/, corrida_22_muestras/, corrida_nanopore_4_muestras/   # corridas reales
│   │   ├── corrida_illumina_3_muestras/, corrida_pacbio_hifi_3_muestras/            # corridas reales con lecturas
│   │   └── errores/              #   la corrida de 22 con un error a propósito cada una
│   ├── referencia/               # hospedantes.csv y plantillas de genes marcadores
│   ├── prueba_real/              # muestras.csv y controles.csv de la prueba con datos públicos
│   ├── prueba_muchas/            # 20 muestras y 2 controles (genomas públicos)
│   ├── prueba_largas/            # lecturas Nanopore públicas (M21, M22)
│   ├── prueba_illumina/          # lecturas Illumina públicas (M23)
│   ├── prueba_pacbio_hifi/       # lecturas PacBio HiFi públicas (M26)
│   ├── prueba_pacbio/            # lecturas PacBio crudas públicas (M24, M25)
│   └── phibase/                  # PHI-base 4.19
├── corridas/                 # salidas de ifph.py (no se suben)
├── docs/                     # PASO_A_PASO (instalación y uso), GUIA_IFPH (guía técnica), fuentes de hospedantes.csv,
│                             # perfiles de virulencia, referencias y un ejemplo de corrida (para las pruebas)
```

El repositorio del curso (`sciencegalliart/solanascan`) trae además lo que no hace falta para usar el programa:
- la bitácora, el plan y las notas de trabajo (`bitacora.md`, `PLAN.md`, `CLAUDE.md`);
- el contrato de datos y las guías del equipo;
- el cuaderno de exploración;
- los scripts que rehacen los perfiles de patovar y las corridas con error.

## Limitaciones

- Los textos de `datos/referencia/hospedantes.csv` (enfermedad, hospedantes, síntomas y manejo) tienen fuente desde el 2026-12-01
  (`docs/fuentes_hospedantes.md`). Las fuentes son de EE. UU. y África, no de Colombia. No se revisó el registro de productos ante el ICA.
  El manejo de *P. cichorii* es por analogía con la peca bacteriana. Los perfiles de genes se
  calcularon con PHI-base y 37 genomas de NCBI (`docs/perfiles_virulencia.md`), con pocos genomas por patovar.
- Los umbrales de `config.py` son una propuesta sin calibrar.
- El árbol MLSA usa 3 genes: tiene menos resolución que GToTree (172 genes).
- Los genes de virulencia de DIAMOND + PHI-base son **candidatos**, no prueba de virulencia.
- Solo hay 14 referencias: una muestra de una especie que no está entre ellas no se puede identificar por ANI.
- Los ensamblajes de lecturas largas no se pulen con medaka. En la prueba quedaron a 99,98 % y 99,997 % de ANI del genoma publicado, pero
  algunos genes de virulencia salen cortados: con Flye M21 dio Jaccard 0,71, y con el genoma publicado, 0,83.
- Los dos caminos de instalación con conda (Mac y otros Linux) no se han probado de punta a punta.
