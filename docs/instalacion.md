# Instalación: lo que se ha hecho

Notas del equipo de pruebas. Sirven de base para el README.

## Equipos en los que se ha probado

| Equipo | Sistema | RAM | Disco libre | Núcleos |
|---|---|---|---|---|
| Portátil personal | Ubuntu 26.04.1 en WSL 2 | 4,6 GiB visibles en WSL | 225 GB | 8 |
| Laboratorio (compartido) | Ubuntu 22.04.5 | 16 GiB | 220 GB | 6 |

conda 26.9.4 (Miniforge). Canales: conda-forge primero, bioconda después, con prioridad estricta.

## Ambiente `ifph` (el del proyecto)

| Herramienta | Versión | Para qué |
|---|---|---|
| Python | 3.11.18 | Módulos de IFPH |
| pytest | 9.2.0 | Pruebas |
| fastANI | 1.34 | ANI |
| ncbi-datasets-cli (`datasets`) | 18.41.1 | Descargar genomas de NCBI |
| Bakta | 1.12.2 | Anotación |
| blastn | 2.17.0+ | Marcadores |
| diamond | 2.2.9 | Virulencia (pendiente) |

## Ambiente `gtotree` (aparte, por incompatibilidad de Python)

GToTree exige otro Python que el de `ifph`, así que va en un ambiente propio.

| Dato | Valor |
|---|---|
| GToTree | 1.8.10 (la búsqueda mostraba la 1.8.19, pero se instaló la 1.8.10) |
| Python del ambiente | 3.15.0 |
| IQ-TREE | 3.1.4. Ejecutables `iqtree` e `iqtree3`; no hay `iqtree2` |
| Otros | muscle 5.1, trimAl 1.5.1, HMMER 3.4, Prodigal 2.6.3, FastTree 2.2.0 |
| Tamaño del ambiente | 1,1 GB |
| Conjunto de genes usado | Gammaproteobacteria, 172 genes |

GToTree descarga una tabla de ensamblajes de NCBI la primera vez y la actualiza pasadas 4 semanas.
En el ambiente aparece kofamscan: no hace falta descargar su base de datos.

## Bases de datos

| Base | Versión | Tamaño |
|---|---|---|
| Bakta (ligera) | v6.0, 2025-02-24 | 1,34 GB comprimida, 4,0 GB descomprimida |

## Tiempos y memoria medidos

| Herramienta | Qué se midió | Equipo | Resultado |
|---|---|---|---|
| Bakta | DC3000 (unos 6,4 MB), 2 hilos | Portátil, 4,6 GiB | 148 min 43 s |
| GToTree `-N` | 11 genomas de *Pseudomonas*, conjunto Gammaproteobacteria, `-j 2` | Laboratorio | 11 min 21 s, 1,23 GiB. Incluye la descarga de la tabla de NCBI |
| IQ-TREE 3.1.4 | Alineamiento de 38.518 sitios, `-m MFP -B 1000 -T 2` | Laboratorio | 21 min 7 s, 0,25 GiB. Modelo elegido: LG+F+R4 |

Con GToTree e IQ-TREE, 11 genomas tardaron unos 32 minutos y usaron menos de 1,5 GiB.
Bakta tardó casi 2 horas y media por un solo genoma: no es viable anotar muchas referencias en cada corrida.

## Cosas que aprendimos

- `datasets summary genome taxon 286 --limit 10 --reference` devuelve los diez primeros genomas por orden alfabético, no una muestra representativa. Solo sirve para pruebas técnicas.
- En los ambientes de conda IQ-TREE 3 no se llama `iqtree2`: el nombre está en `config.py` (`EJECUTABLE_IQTREE`).
- IQ-TREE entrega un árbol sin raíz. Hace falta un grupo externo para orientarlo.
- Sin `-B` IQ-TREE no calcula valores de apoyo: `correr_iqtree` acepta `bootstrap=1000`.
- Un alineamiento corto (1.500 columnas) cambia la forma del árbol y baja el apoyo, frente al de 38.518 sitios.

## Pendiente

- Memoria máxima de Bakta.
- Bases de datos de virulencia (PHI-base, TXSScan) y AnnoTALE: no se ha verificado cómo se instalan.
- Elegir las referencias con criterio y un grupo externo.
