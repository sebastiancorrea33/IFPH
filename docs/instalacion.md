# Instalación: lo que se ha hecho

Notas del equipo de pruebas. Sirven de base para el README.

## Equipos en los que se ha probado

| Equipo | Sistema | RAM | Disco libre | Núcleos |
|---|---|---|---|---|
| Portátil personal | Ubuntu 26.04.1 en WSL 2 | 4,6 GiB visibles en WSL | 225 GB | 8 |
| Laboratorio (compartido) | Ubuntu 22.04.5 | 16 GiB | 220 GB | 6 |

conda 26.9.4 (Miniforge). Canales: conda-forge primero, bioconda después, con prioridad estricta.

## Ambiente `ifph` (el del proyecto, 1,6 GB)

Versiones medidas en el laboratorio, salvo las marcadas con (portátil).

| Herramienta | Versión | Para qué |
|---|---|---|
| Python | 3.11.18 | Módulos de IFPH |
| pytest | 9.2.0 (portátil) | Pruebas |
| fastANI | 1.34 (portátil) | ANI |
| ncbi-datasets-cli (`datasets`) | 18.41.1 (portátil) | Descargar genomas de NCBI |
| Bakta | 1.12.2 | Anotación |
| blastn | 2.17.0+ | Marcadores |
| DIAMOND | 2.2.9 | Virulencia (pendiente) |
| MAFFT | 7.526 | Alineamiento |
| IQ-TREE | 3.1.4 (ejecutable `iqtree3`) | Árbol |
| MacSyFinder | 2.1.6 | Sistemas de secreción (pendiente) |

MAFFT e IQ-TREE se añadieron después con `conda install -n ifph -c conda-forge -c bioconda mafft iqtree macsyfinder`.
Antes solo existían los del sistema (`mafft` 7.490 e `iqtree2` 2.0.7 en `/usr/bin`), que no son reproducibles.

## Ambiente `gtotree` (aparte, por incompatibilidad de Python, 1,1 GB)

GToTree exige otro Python que el de `ifph`, así que va en un ambiente propio.

| Dato | Valor |
|---|---|
| GToTree | 1.8.10 (la búsqueda mostraba la 1.8.19, pero se instaló la 1.8.10) |
| Python del ambiente | 3.15.0 |
| IQ-TREE | 3.1.4. Ejecutables `iqtree` e `iqtree3`; no hay `iqtree2` |
| Otros | muscle 5.1, trimAl 1.5.1, HMMER 3.4, Prodigal 2.6.3, FastTree 2.2.0 |
| Conjunto de genes usado | Gammaproteobacteria, 172 genes |

GToTree descarga una tabla de ensamblajes de NCBI la primera vez y la actualiza pasadas 4 semanas.
En el ambiente aparece kofamscan: no hace falta descargar su base de datos.

## Bases de datos

| Base | Versión | Tamaño |
|---|---|---|
| Bakta (ligera) | v6.0, 2025-02-24 | 1,34 GB comprimida, 4,0 GB descomprimida |

La descarga tardó 11 minutos en el portátil. En el laboratorio fue más lenta.

## Tiempos y memoria medidos

| Herramienta | Qué se midió | Equipo | Resultado |
|---|---|---|---|
| Bakta | DC3000 (unos 6,4 MB), 2 hilos | Portátil, 4,6 GiB | 148 min 43 s |
| GToTree `-N` | 11 genomas de *Pseudomonas*, conjunto Gammaproteobacteria, `-j 2` | Laboratorio | 11 min 21 s, 1,23 GiB. Incluye la descarga de la tabla de NCBI |
| IQ-TREE 3.1.4 | Alineamiento de 38.518 sitios, `-m MFP -B 1000 -T 2` | Laboratorio | 21 min 7 s, 0,25 GiB. Modelo elegido: LG+F+R4 |

Con GToTree e IQ-TREE, 11 genomas tardaron unos 32 minutos y usaron menos de 1,5 GiB.
Bakta tardó casi 2 horas y media por un solo genoma: no es viable anotar muchas referencias en cada corrida.

## Comprobado con los programas reales (no solo con programas falsos)

| Función | Programa | Resultado |
|---|---|---|
| `correr_fastani` | fastANI 1.34 | Mismo resultado que a mano |
| `correr_iqtree` | IQ-TREE 3.1.4, desde `ifph` y con el nombre por defecto | Acepta `--prefix`, `--redo`, `--quiet`, `-m` y `-B`; con bootstrap el árbol trae apoyos |
| `correr_mafft` | MAFFT 7.526, desde `ifph` | Tres secuencias alineadas al mismo largo |

## Cosas que aprendimos

- `datasets summary genome taxon 286 --limit 10 --reference` devuelve los diez primeros genomas por orden alfabético, no una muestra representativa. Solo sirve para pruebas técnicas.
- En los ambientes de conda IQ-TREE 3 no se llama `iqtree2`: el nombre está en `config.py` (`EJECUTABLE_IQTREE`).
- IQ-TREE entrega un árbol sin raíz. Hace falta un grupo externo para orientarlo.
- Sin `-B` IQ-TREE no calcula valores de apoyo: `correr_iqtree` acepta `bootstrap=1000`.
- Un alineamiento corto (1.500 columnas) cambia la forma del árbol y baja el apoyo, frente al de 38.518 sitios.
- `du` con dos carpetas a la vez cuenta una sola vez los archivos compartidos (enlaces duros de `conda create --clone`): medir cada ambiente por separado.
- VS Code puede usar otro Python que el de la terminal (el del sistema, 3.10.12): hay que elegir el intérprete de `ifph`.
- Cuidado con las pestañas del editor con punto blanco: son cambios sin guardar y, si se guardan, pisan el archivo del disco.

## Pendiente

- Memoria máxima de Bakta.
- Bases de datos de virulencia (PHI-base, TXSScan) y AnnoTALE: no se ha verificado cómo se instalan.
- Elegir las referencias con criterio y un grupo externo.
