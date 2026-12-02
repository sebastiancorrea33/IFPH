# Guía de IFPH: el programa completo

> Escrita por Claude el 2026-12-01 a pedido de Santiago (rama `ifph`). Todo lo que dice se probó en esta rama;
> los números de ejemplo salen de las corridas que están en `corridas/` (ver la sección 6).

## 1. Qué hace

IFPH recibe la secuencia de una o varias bacterias y entrega un reporte por muestra con la especie, el nivel de
confianza, el patovar probable, los hospedantes y el manejo. Está pensado para *Pseudomonas* y *Xanthomonas* de
solanáceas (tomate, pimentón, ají, papa, tomate de árbol).

| Etapa | Qué hace | Programa | Sale |
| --- | --- | --- | --- |
| 0 | Prepara la carpeta de la corrida y enlaza los 14 genomas de referencia (los baja si no están) | `datasets` (NCBI) | `referencias/`, `referencias.csv` |
| 1 | Solo si la muestra trae lecturas: control de calidad y ensamblaje. Illumina: fastp + SPAdes. Lecturas largas: se guardan las más largas hasta ~40x y se ensamblan con Flye | fastp, FastQC, SPAdes / Flye | `trabajo/calidad/`, `trabajo/lecturas/`, `trabajo/ensamblaje/` |
| 2 | ANI de cada muestra contra cada referencia | fastANI | `ani.tsv` |
| 3 | Busca gyrB, rpoD y rpoB en cada genoma y los compara con los de las referencias | blastn | `blast.tsv` |
| 4 | Árbol con esos tres genes (MLSA), enraizado en el punto medio | MAFFT + IQ-TREE (o GToTree) | `arbol.nwk` |
| 5 | Genes de virulencia candidatos | DIAMOND + PHI-base 4.19 | `virulencia.tsv` |
| 6 | Metadatos y controles | — | `metadatos.csv`, `controles.csv` |
| 7 | Decide especie, confianza y patovar, y escribe los reportes | **SolanaScan** | `reportes/` |

Las etapas 0 a 6 son la parte bioinformática (IFPH, carpeta `modules/`). La etapa 7 es SolanaScan (carpeta `src/`).
Las dos partes se pasan 7 archivos por corrida (qué trae cada uno: sección 7).

**Cómo decide la especie:** junta tres evidencias: ANI ≥ 95 % con una referencia, los genes marcadores y el vecino en el árbol
(con bootstrap ≥ 70). Si las tres coinciden, la confianza es alta.
**Cómo decide el patovar:** compara los genes de virulencia de la muestra con los perfiles de `datos/referencia/hospedantes.csv`
(índice de Jaccard ≥ 0,6). Los perfiles se calcularon con PHI-base y genomas de NCBI (`docs/perfiles_virulencia.md`).

## 2. Cómo se corre

Una sola vez, para preparar el equipo (detalles en el `README.md`, sección Instalación):

```bash
cd ~/bioinformatica/proyecto/solanascan
git checkout ifph
source .venv/bin/activate
```

Cada vez:

```bash
python ifph.py --muestras <muestras.csv> --controles <controles.csv> --nombre <nombre_de_la_corrida>
```

Ejemplos que ya funcionan:

```bash
# 6 muestras; M04 llega como lecturas y se ensambla (unos 45 min)
python ifph.py --muestras datos/prueba_real/muestras.csv --controles datos/prueba_real/controles.csv --nombre mi_prueba

# 22 muestras, todas genomas (unos 25 min con 8 hilos)
python ifph.py --muestras datos/prueba_muchas/muestras.csv --controles datos/prueba_muchas/controles.csv --nombre mi_prueba_22 --hilos 8
```

Opciones:

| Opción | Para qué | Por defecto |
| --- | --- | --- |
| `--hilos` | núcleos que usan los programas | 4 |
| `--memoria` | GB de memoria para SPAdes | 3 |
| `--arbol mlsa\|gtotree\|ninguno` | tipo de árbol (`gtotree` necesita Miniforge y el ambiente `gtotree`, ver el README) | `mlsa` |
| `--bootstrap` | réplicas de bootstrap de IQ-TREE | 1000 |
| `--referencias REF_Pst_01 REF_Xeu_01 ...` | usar solo algunas referencias | las 14 |
| `--nombre` | nombre de la carpeta de la corrida | `corrida_AAAAMMDD_HHMM` |
| `--sin-reporte` | solo la parte bioinformática | — |

Si la carpeta `corridas/<nombre>` ya existe, el programa no la pisa: pide otro `--nombre`.

## 3. Qué muestras recibe

| Tipo | Formato | Ejemplo | Nota |
| --- | --- | --- | --- |
| Genoma ensamblado | FASTA (`.fasta`, `.fna`, `.fa`), uno o varios contigs | `datos/muestras/M01.fasta` | lo más rápido |
| Lecturas Illumina pareadas | dos FASTQ (`.fastq` o `.fastq.gz`): R1 y R2 | `datos/muestras/SRR5196181/M04_R1.fastq.gz` | se limpian y se ensamblan; con 3,7 GB de RAM conviene usar unos 400 000 pares |
| Lecturas largas Nanopore o PacBio (desde el 2026-12-01, D53) | un FASTQ (`.fastq` o `.fastq.gz`) | `datos/muestras/nanopore/M21_nanopore.fastq.gz` | se guardan las más largas hasta ~40x y se ensamblan con Flye (necesita el ambiente `flye`, ver el README); ~20 min por muestra |

**Lecturas largas, cómo funciona** (`ifph.py`, funciones `submuestrear_largas`, `elegir_tecnologia` y `ensamblar_largas`):
1. Se descartan las lecturas de menos de 1000 pb o con calidad promedio menor a Q8.
2. De las que quedan, se guardan las más largas hasta juntar 40 × 6 Mb = 240 Mb (unas 40x). Es lo que hace el programa
   Filtlong, pero en Python, para no instalar otro programa. Así Flye usa poca memoria y tarda menos, y las lecturas largas
   son las que mejor cierran el genoma.
3. Se elige el modo de Flye: si `tecnologia_largas` está vacía, con la plataforma y la mediana de calidad
   (Nanopore ≥ Q13 → `nanopore_hq`; si no, `nanopore_raw`; PacBio ≥ Q20 → `pacbio_hifi`; si no, `pacbio_clr`).
4. Flye ensambla en dos partes (`correr_flye_por_partes`, usando las funciones del módulo de IFPH `modules/long_read_assembly.py`):
   - la etapa de ensamblaje con todos los hilos (`--stop-after assembly`);
   - el resto (consenso, grafo, pulido) con 2 hilos (`--resume`, `config.HILOS_FLYE_CONSENSO`). En el consenso, Flye abre un proceso
     por hilo; con 8 o 4 hilos se quedó sin memoria en un equipo de 3,7 GB (problema T23 de la bitácora del repositorio del curso).

   Se guardan los contigs de ≥ 500 pb. `trabajo/ensamblaje/<muestra>_estadisticas.json` dice cuántos contigs quedaron circulares
   (cromosoma o plásmido completo) y cuánto tardó cada parte.

Probado el 2026-12-01 con M21 y M22 (`datos/prueba_largas/`). Corrida completa: 37,8 min, máximo 1,26 GB de RAM.
- Flye tardó 18,0 y 16,1 min y dio genomas cerrados del mismo largo que los publicados (99,98 % y 99,997 % de ANI).
- Resultado: M21 *X. euvesicatoria* pv. perforans y M22 *X. vesicatoria*, las dos con confianza alta. Corrida válida.
- Los 7 archivos están en `datos/entrada/corrida_nanopore_4_muestras/`.

Probado el 2026-12-02 con **PacBio HiFi**: M26 (`datos/prueba_pacbio_hifi/`, Revio). 12,4 min, máximo 1,42 GB de RAM.
- `ifph.py` eligió solo `pacbio_hifi` (calidad mediana Q39,7). Flye tardó 9,8 min y dio 2 contigs circulares del mismo largo que el
  genoma publicado (6 008 749 pb; 99,999 % de ANI).
- M26 queda sin especie: es *P. syringae* en sentido estricto y la única referencia de *P. syringae* es pv. tomato (86,9 % de ANI).

**PacBio crudas (CLR) y Nanopore crudas (`pacbio_clr`, `nanopore_raw`) necesitan unos 8 GB de RAM.** En esos modos Flye pide
8 GiB de memoria de una vez (no usa minimizers). Con 4 GB de RAM + 1 GB de swap falla al instante con `std::bad_alloc`. Con más swap
arranca, pero usa el disco como memoria y se vuelve tan lento que no termina: en la prueba de M24 pasó 1 hora en el primer paso
(el mismo paso tardó menos de 1 minuto con HiFi). La prueba `datos/prueba_pacbio/` (M24, M25) queda para un equipo con más RAM.
Para que Flye arranque hay que subir el swap, pero eso no basta para terminar. En WSL: crear `C:\Users\<usuario>\.wslconfig` con `[wsl2]`, `memory=` y `swap=`, y luego `wsl --shutdown` en PowerShell
(`docs/PASO_A_PASO.md`, sección 3.2).
Ojo: si las lecturas dicen "HiFi" pero Flye no arma nada y su log da una divergencia de ~10 %, son lecturas crudas (pasó con M25).

Valores en `config.py`: `COBERTURA_LARGAS`, `TAMANO_GENOMA_PB`, `LARGO_MIN_LECTURA`, `CALIDAD_MIN_LECTURA`, `CALIDAD_NANO_HQ`.
Limitación: no se pule el ensamblaje con medaka (pide más memoria y otro ambiente); con lecturas viejas (química R9) pueden
quedar errores de una base que cortan algunos genes.

Organismos: cualquier bacteria entra, pero solo se identifican las especies que tienen referencia (las 14 de
`docs/referencias_solanaceas.csv`). Otra especie sale como "especie no determinada". Por ejemplo, *P. cichorii*
(M17 y M18) y *P. syringae* pv. *syringae* (M20) en la corrida de 22 muestras.

### Los controles

En cada corrida van dos controles, como una muestra más en `muestras.csv`:

- `CTRL_POS`: una bacteria conocida. En las pruebas uso *P. syringae* pv. *tomato* GM 113.
- `CTRL_NEG`: algo que no debe dar ninguna especie. En las pruebas uso *E. coli* K-12.

Lo que se espera de ellos va en `controles.csv`:

```
id_control,tipo,especie_esperada,patovar_esperado
CTRL_POS,positivo,Pseudomonas syringae,pv. tomato
CTRL_NEG,negativo,,
```

Si un control no da lo esperado, la corrida sale "no confiable" y todos los reportes lo advierten. Sin `controles.csv`, sale "no evaluada".

## 4. De dónde salen y cómo se descargan

### Genomas: NCBI

1. Buscar en la web: <https://www.ncbi.nlm.nih.gov/datasets/genome/> (por ejemplo "Pseudomonas syringae pv. tomato").
   Copiar la accesión, que empieza por `GCF_` (RefSeq) o `GCA_` (GenBank). Ejemplo: `GCF_002966555.1`.
2. Ponerla en una tabla con el ID que le quiero dar:

   ```
   id_muestra,accesion
   M01,GCF_002966555.1
   M02,GCF_000192045.2
   ```

3. Descargar (queda `datos/muestras/M01.fasta`, `datos/muestras/M02.fasta`, ...):

   ```bash
   python scripts/descargar_genomas.py --tabla mi_tabla.csv --destino datos/muestras
   ```

   También se puede bajar a mano con `datasets download genome accession GCF_002966555.1 --include genome`,
   descomprimir el `.zip` y renombrar el `.fna` a `M01.fasta`.

Ojo con las etiquetas de NCBI: no siempre dicen el patovar. Por ejemplo, NCBI no tiene el taxón "pv. *perforans*"
(lo trata como sinónimo de *X. euvesicatoria*); esa información a veces está en el BioSample y a veces solo en artículos.

### Lecturas: ENA o SRA

1. Buscar la corrida (empieza por `SRR`, `ERR` o `DRR`) en <https://www.ebi.ac.uk/ena/browser/> o en el SRA de NCBI.
2. ENA da los enlaces directos de los dos archivos. Ejemplo, el de M04:

   ```bash
   mkdir -p datos/muestras/SRR5196181 && cd datos/muestras/SRR5196181
   curl -O https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR519/001/SRR5196181/SRR5196181_1.fastq.gz
   curl -O https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR519/001/SRR5196181/SRR5196181_2.fastq.gz
   ```

   (Con el SRA Toolkit: `fasterq-dump SRR5196181`.)

   Para lecturas largas es igual, pero hay un solo archivo. Para buscarlas en ENA: Advanced search → Read →
   `instrument_platform = OXFORD_NANOPORE` (o `PACBIO_SMRT`) y el taxón (por ejemplo *Xanthomonas*, 338). Los de la prueba
   M21 y M22 se bajan con `bash scripts/descargar_lecturas_largas.sh` (comprueba el MD5 de ENA). Las lecturas largas no se
   recortan con `head`: `ifph.py` ya escoge las más largas.
3. Si el equipo tiene poca memoria, tomar solo una parte (400 000 pares = 1 600 000 líneas):

   ```bash
   gzip -dc SRR5196181_1.fastq.gz | head -n 1600000 | gzip > M04_R1.fastq.gz
   gzip -dc SRR5196181_2.fastq.gz | head -n 1600000 | gzip > M04_R2.fastq.gz
   ```

### Lo que ya está listo para bajar con un comando

| Qué | Comando |
| --- | --- |
| Las 6 muestras de `datos/prueba_real/` (genomas y lecturas de M04) | `bash scripts/descargar_muestras_prueba.sh` |
| Las lecturas largas de `datos/prueba_largas/` (Nanopore), `datos/prueba_pacbio_hifi/` y `datos/prueba_pacbio/` (PacBio) | `bash scripts/descargar_lecturas_largas.sh` (y la anterior, para los controles) |
| Las lecturas Illumina de `datos/prueba_illumina/` (M23, ~140 MB) | `bash scripts/descargar_lecturas_illumina.sh` (y la de `prueba_real`, para los controles) |
| Las 21 muestras de `datos/prueba_muchas/` | `python scripts/descargar_genomas.py --tabla datos/prueba_muchas/accesiones.csv --destino datos/muestras` |
| Las 14 referencias | `bash scripts/descargar_referencias.sh datos/genomas_referencia` (`ifph.py` lo hace solo si faltan) |
| Los datos de las pruebas de IFPH | `bash scripts/preparar_datos_tests.sh` |

Los genomas y las lecturas **no se suben a GitHub** (pesan): cada quien los baja con estos comandos.

## 5. Cómo nombrar las cosas

**ID de cada muestra** (`id_muestra`): `M01`, `M02`, ... y `CTRL_POS`, `CTRL_NEG` para los controles.
- Solo letras, números y `_`. Sin espacios, ni `|`, `/`, `(`, `)`, `,`, `:` o `;`. El `|` se usa en `blast.tsv`
  (`M01|gyrB`) y los demás rompen el árbol Newick.
- El mismo ID en todo: si en un lado es `M01` y en otro `M-01`, son dos muestras distintas (ver `datos/entrada/errores/5_id_inconsistente`).

**Archivos:** el nombre del archivo no importa para el programa (la ruta va en `muestras.csv`), pero ayuda usar el ID:
`datos/muestras/M01.fasta`, `datos/muestras/<corrida>/M04_R1.fastq.gz` y `M04_R2.fastq.gz`, `datos/muestras/nanopore/M21_nanopore.fastq.gz`.
En la app, el nombre sí importa: un FASTQ que termina en `_R1`/`_R2` (o `_1`/`_2`) se toma como Illumina y busca su pareja;
cualquier otro FASTQ se toma como lecturas largas.

**`muestras.csv`** (una fila por muestra; **una sola** de estas: `genoma`, `lecturas_r1` + `lecturas_r2`, o `lecturas_largas`):

```
id_muestra,genoma,lecturas_r1,lecturas_r2,plataforma,fecha,hospedante_origen,municipio
M01,datos/muestras/M01.fasta,,,Illumina,2026-11-30,tomate,Rionegro
M04,,datos/muestras/SRR5196181/M04_R1.fastq.gz,datos/muestras/SRR5196181/M04_R2.fastq.gz,Illumina,2026-11-30,kiwi,
CTRL_POS,datos/muestras/CTRL_POS.fasta,,,Illumina,2026-11-30,tomate,
CTRL_NEG,datos/muestras/CTRL_NEG.fasta,,,Illumina,2026-11-30,,
```

- Las columnas `lecturas_largas` y `tecnologia_largas` son opcionales (los `muestras.csv` de antes siguen sirviendo). Ejemplo:
  `datos/prueba_largas/muestras.csv`. `tecnologia_largas` puede ser `nanopore_raw`, `nanopore_hq`, `nanopore_corregido`,
  `pacbio_clr`, `pacbio_hifi` o `pacbio_corregido`; vacía, la elige `ifph.py`.
- `plataforma`: `Illumina`, `Nanopore` o `PacBio` (otra cosa da una advertencia).
- `hospedante_origen`: en español y minúscula (`tomate`, `pimentón`, `ají`, `papa`, `tomate de árbol`), como en `hospedantes.csv`.
- Se pueden agregar columnas extra (por ejemplo `origen_publico`); el programa las ignora.

## 6. Dónde ver los resultados

Cada corrida queda en `corridas/<nombre>/`:

```
corridas/<nombre>/
├── reportes/
│   ├── M01/reporte.html          ← abrir en el navegador
│   ├── M01/reporte.json          (lo mismo, para programas)
│   ├── M01/arbol.png
│   ├── resultados_muestras.csv   ← tabla con todas las muestras
│   ├── resumen_corrida.csv
│   ├── ani_vs_umbral.png
│   └── mapa_virulencia.png
├── ani.tsv, blast.tsv, virulencia.tsv, arbol.nwk, referencias.csv, controles.csv, metadatos.csv   ← los 7 del contrato
├── registro_ifph.json            (parámetros y tiempo de cada etapa)
├── genomas/, referencias/        (enlaces a los FASTA)
└── trabajo/                      (archivos intermedios: calidad, ensamblaje, MLSA, DIAMOND)
```

Corridas que ya están hechas en este equipo (no están en GitHub):

| Carpeta | Qué es |
| --- | --- |
| `corridas/prueba_real_2026-11-30/reportes/` | 6 muestras; M04 desde lecturas (flujo completo con ensamblaje) |
| `corridas/prueba_22_muestras/reportes/` | 22 muestras públicas |
| `corridas/verificacion_final/reportes/` | repetición de la de 6, con M04 ya ensamblado |

Para abrir un reporte desde Windows: en el Explorador, `\\wsl$\Ubuntu\home\sangalliart\bioinformatica\proyecto\solanascan\corridas\`,
o desde la terminal de Ubuntu, `explorer.exe corridas/prueba_22_muestras/reportes`.
Para verlos en la app: `streamlit run app.py` → **Ver una corrida ya hecha** (lista las carpetas de `corridas/`). También se puede usar
"Solo SolanaScan" → "Subir mis archivos" con una carpeta que tenga **solo** los 7 archivos,
por ejemplo `datos/entrada/corrida_22_muestras/` (la carpeta de `corridas/` también trae los genomas y pesa mucho para subirla).

## 7. Correr solo SolanaScan

Sí se puede, cuando ya se tienen los 7 archivos de una corrida (los hizo IFPH antes, o vienen de otro lado). Es rápido (segundos).

Los 7 archivos (los nombres tienen que ser exactamente estos):

| Archivo | Formato | Qué trae |
| --- | --- | --- |
| `ani.tsv` | TSV sin encabezado (salida de fastANI) | muestra, referencia, ANI, fragmentos mapeados, fragmentos totales |
| `blast.tsv` | TSV sin encabezado (BLAST `-outfmt 6`) | `M01\|gyrB`, referencia, identidad, largo, cobertura, e-value, bitscore, especie |
| `virulencia.tsv` | TSV con encabezado | muestra, gen, % identidad (puede ir vacío), % cobertura, producto, base de datos |
| `arbol.nwk` | Newick | el árbol con muestras y referencias |
| `referencias.csv` | CSV | id_referencia, especie, patovar |
| `controles.csv` | CSV | id_control, tipo (positivo/negativo), especie_esperada, patovar_esperado |
| `metadatos.csv` | CSV | id_muestra, plataforma, fecha, hospedante_origen, municipio |

Si falta uno o trae errores, el programa sigue con lo que haya y lo avisa (modo tolerante); con `--estricto` se detiene.

```bash
python solanascan.py --entrada <carpeta_con_los_7_archivos> --salida <carpeta_de_reportes>
```

Carpetas listas en `datos/entrada/`:

| Carpeta | Qué es | Comando |
| --- | --- | --- |
| `corrida_prueba/` | datos **simulados** (6 casos pensados para probar cada camino) | `python solanascan.py` |
| `corrida_6_muestras/` | archivos reales de la corrida de 6 muestras | `python solanascan.py --entrada datos/entrada/corrida_6_muestras --salida resultados/corrida_6_muestras` |
| `corrida_22_muestras/` | archivos reales de la corrida de 22 muestras | `python solanascan.py --entrada datos/entrada/corrida_22_muestras --salida resultados/corrida_22_muestras` |
| `corrida_nanopore_4_muestras/` | archivos reales de la corrida con lecturas largas (M21, M22 y los controles) | `python solanascan.py --entrada datos/entrada/corrida_nanopore_4_muestras --salida resultados/corrida_nanopore` |
| `corrida_illumina_3_muestras/` | archivos reales de la corrida con lecturas Illumina (M23 y los controles) | `python solanascan.py --entrada datos/entrada/corrida_illumina_3_muestras --salida resultados/corrida_illumina` |
| `corrida_pacbio_hifi_3_muestras/` | archivos reales de la corrida con lecturas PacBio HiFi (M26 y los controles) | `python solanascan.py --entrada datos/entrada/corrida_pacbio_hifi_3_muestras --salida resultados/corrida_pacbio_hifi` |
| `errores/1_...` a `errores/7_...` | la corrida de 22 con un error cada una (ver `errores/LEEME.md`) | `python solanascan.py --entrada datos/entrada/errores/2_archivo_vacio --salida resultados/errores/2` |
| `real/` | para datos del laboratorio (no se sube a GitHub) | |

Opciones de `solanascan.py`:
- `--estricto`: se detiene ante cualquier error en los datos (por defecto sigue con lo que haya y lo avisa).
- `--hospedantes <archivo>`: otra base de conocimiento. Por defecto se usa `datos/referencia/hospedantes.csv` para todo, también para
  los datos simulados (sus genes de virulencia se rehicieron con los perfiles de PHI-base el 2026-12-01).

También desde la app: `streamlit run app.py` → **Solo SolanaScan**, con las opciones "Datos de prueba", "Corrida real de ejemplo",
"Corrida con errores" o "Subir mis archivos".

## 7b. La app: el flujo completo sin terminal

`streamlit run app.py` tiene tres modos (decisión D51):
1. **Flujo completo**: se suben genomas (`.fasta`), lecturas Illumina (`.fastq.gz`, en pares `_R1`/`_R2`) o lecturas largas
   (un `.fastq.gz` sin `_R1` ni `_1`), se completa una tabla con
   las muestras y los controles, y la app lanza `ifph.py` aparte (sigue aunque se cierre la página) y muestra el avance de las
   8 etapas. Los archivos quedan en `datos/subidas/<nombre>/` y los resultados en `corridas/<nombre>/`.
2. **Solo SolanaScan**: los 7 archivos (de prueba, de ejemplo, con errores o subidos).
3. **Ver una corrida ya hecha**: las carpetas de `corridas/`, y las que siguen corriendo.

Para lecturas, la app usa `--max-pares` (400 000 por defecto): con 4 GB de RAM SPAdes no puede con millones de pares.

## 7c. Qué cambió en el reporte (2026-12-01)

- **Genes marcadores** (D49): la tarjeta dice qué genes tiene la muestra y con qué referencia encajan
  ("gyrB · rpoD · rpoB — encajan con *Pseudomonas syringae* pv. *tomato* (REF_Pst_01)"). Si a la muestra le falta un gen que
  la referencia sí tiene, la confianza ya no puede ser alta.
- **Árbol** (D50): solo el grupo del género de la muestra, con las referencias escritas con su especie, la muestra en rojo y las
  otras muestras en gris. Debajo, la tabla de las 3 referencias más cercanas (ANI y distancia en el árbol).
- **Árbol de muestras** (D50): `reportes/arbol_muestras.png` (y en la pestaña de estadística de la app): todas las muestras
  comparadas entre sí, sin referencias, coloreadas por género.

## 8. Los perfiles de patovar

Ya vienen calculados en `hospedantes.csv`; cómo se hicieron y con qué genomas está en `docs/perfiles_virulencia.md`.
Para recalcularlos hace falta `scripts/calcular_perfiles.py` y `datos/perfiles/`, que están en el repositorio del curso (`sciencegalliart/solanascan`). Ese script:
1. corre DIAMOND + PHI-base en los 37 genomas de `datos/perfiles/genomas_entrenamiento.csv`;
2. para cada fila de `hospedantes.csv`, escoge los genes que están en ≥ 80 % de los genomas de ese patovar y en ≤ 20 % de los
   genomas con los que se puede confundir;
3. escribe `genes_esperados` en `hospedantes.csv` y la tabla de respaldo en `docs/perfiles_virulencia.md`.

Para mejorar un perfil: agregar genomas a `datos/perfiles/genomas_entrenamiento.csv` (con su especie y patovar), bajarlos y volver a correr el script.

## 9. Problemas comunes

| Mensaje | Qué hacer |
| --- | --- |
| `Faltan programas: fastANI` | revisar que esté en `~/bioinformatica/software/fastani/` o en el `PATH` |
| `Ya existe corridas/...` | usar otro `--nombre` |
| `... debe tener UNA de estas: un genoma, dos archivos de lecturas Illumina ... o un archivo de lecturas largas` | revisar esa fila de `muestras.csv` |
| `Hay lecturas largas, pero Flye no está disponible` | instalar el ambiente `flye` (README, Instalación) |
| SPAdes o DIAMOND se cortan sin mensaje claro ("signal 9") | falta memoria: usar menos lecturas o menos `--hilos` |
| La corrida sale "no confiable" | revisar los controles: ¿la especie esperada está bien escrita en `controles.csv`? |
