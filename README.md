# IFPH

Identificación de fitopatógenos (*Pseudomonas* y *Xanthomonas*) y sus posibles hospedantes a partir de secuencias genómicas. Proyecto de la materia de Bioinformática.

**Estado: en desarrollo.** Hoy funciona el módulo de identificación por ANI (`modules/identification.py`), con sus pruebas. Los demás módulos están por escribir.

## Requisitos

- Linux (Ubuntu) o Windows con WSL 2. Las herramientas de bioinformática son de Linux.
- conda (se recomienda Miniforge).
- Disco: unos 5 GB si se instala la base de Bakta ligera.
- Memoria: el flujo se ha probado con 4,6 GiB visibles en WSL. Las herramientas pesadas (Bakta) son lentas con tan poca.

## Instalación

1. Instalar Miniforge (Linux o WSL):

        curl -L -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
        bash Miniforge3-$(uname)-$(uname -m).sh

   Después, abrir una terminal nueva.

2. Descargar el proyecto:

        git clone https://github.com/sebastiancorrea33/IFPH.git
        cd IFPH

3. Crear el ambiente:

        conda env create -f environment.yml
        conda activate ifph

4. Comprobar que todo funciona:

        python -m pytest

   Todas las pruebas deben pasar.

## Datos de prueba

Con el ambiente `ifph` activo, descarga tres genomas de NCBI y arma una corrida de ejemplo en `datos_prueba/`:

    bash scripts/preparar_datos_prueba.sh
    python scripts/ejecutar_ejemplo.py

Debe imprimir la ruta de `ani.tsv` y `referencias_cercanas: ['REF_Pst_01']`. Los dos scripts se han probado con NCBI y fastANI reales.

## Anotación con Bakta (opcional, pesada)

Hace falta una base de datos de unos 4 GB (versión ligera):

    bakta_db download --output ~/bakta_db --type light

Con DC3000 (unos 6,4 MB), 2 hilos y 4,6 GiB de memoria visible, la anotación tardó unas 2 horas y media.

## Archivos que entrega IFPH

El formato está descrito, con un ejemplo, en `docs/ejemplo_corrida/LEEME.md`.

## Limitaciones conocidas

- Solo está probada la parte de ANI. El resto del flujo no está terminado.
- Varias decisiones con la aplicación SolanaScan siguen abiertas (ver el LEEME de la corrida de ejemplo).
- No se ha probado en macOS ni en Windows sin WSL.
