"""
Configuración central de SolanaScan.

Todos los umbrales viven aquí y NO dentro del código. Si el equipo de
bioinformática cambia un valor, se edita una sola línea.

Los valores son una propuesta inicial: hay que confirmarlos con
bioinformática antes de usar datos reales.
"""

from pathlib import Path

# --- Rutas -----------------------------------------------------------------
RAIZ = Path(__file__).parent
CARPETA_ENTRADA = RAIZ / "datos" / "entrada" / "corrida_prueba"
ARCHIVO_HOSPEDANTES = RAIZ / "datos" / "referencia" / "hospedantes.csv"
# Los datos simulados de corrida_prueba se diseñaron con los perfiles de genes ilustrativos del
# principio (hrpG, avrBs2...). Desde el 2026-11-30 hospedantes.csv tiene perfiles calculados con
# PHI-base (D46), así que la corrida simulada usa una copia con los perfiles viejos.
ARCHIVO_HOSPEDANTES_SIMULADO = RAIZ / "datos" / "referencia" / "hospedantes_simulado.csv"
CARPETA_RESULTADOS = RAIZ / "resultados"
CARPETA_PLANTILLAS = RAIZ / "plantillas"

# --- Nombres de los archivos de una corrida (contrato de datos) -----------
ARCHIVOS_CORRIDA = {
    "arbol": "arbol.nwk",
    "ani": "ani.tsv",
    "blast": "blast.tsv",
    "virulencia": "virulencia.tsv",
    "referencias": "referencias.csv",
    "controles": "controles.csv",
    "metadatos": "metadatos.csv",
}

# --- Columnas esperadas (contrato de datos) --------------------------------
# ani.tsv y blast.tsv vienen SIN encabezado, por eso se nombran aquí.
COLUMNAS_ANI = ["query", "referencia", "ani", "fragmentos_mapeados", "fragmentos_totales"]
COLUMNAS_BLAST = ["qseqid", "sseqid", "pident", "length", "qcovs", "evalue", "bitscore", "sscinames"]
# Estos sí traen encabezado:
COLUMNAS_VIRULENCIA = ["muestra", "gen", "pct_identidad", "pct_cobertura", "producto", "base_datos"]
COLUMNAS_REFERENCIAS = ["id_referencia", "especie", "patovar"]
COLUMNAS_CONTROLES = ["id_control", "tipo", "especie_esperada", "patovar_esperado"]
COLUMNAS_METADATOS = ["id_muestra", "plataforma", "fecha", "hospedante_origen", "municipio"]
COLUMNAS_HOSPEDANTES = [
    "especie", "patovar", "sinonimos", "enfermedad", "hospedantes",
    "sintomas", "manejo", "genes_esperados", "foto", "licencia_foto", "fuente",
]

# --- Umbrales ---------------------------------------------------------------
UMBRAL_ANI = 95.0               # % ANI para considerar "misma especie"
MIN_FRACCION_MAPEADA = 0.50     # fragmentos_mapeados / fragmentos_totales
MIN_PIDENT = 85.0               # % identidad mínima en BLAST
MIN_QCOV = 70.0                 # % cobertura mínima del gen en BLAST
MAX_EVALUE = 1e-20              # e-value máximo en BLAST
MIN_BOOTSTRAP = 70              # soporte mínimo del clado en el árbol
MIN_JACCARD = 0.60              # similitud mínima para proponer un patovar
MIN_COBERTURA_VIRULENCIA = 80.0 # % cobertura mínima para contar un gen de virulencia

# --- Valores aceptados ------------------------------------------------------
# Plataformas de secuenciación reconocidas en metadatos.csv (propuesta: confirmar
# con bioinformática). Una plataforma distinta genera una advertencia, no un error.
PLATAFORMAS_CONOCIDAS = ["Illumina", "Nanopore", "PacBio"]

# =============================================================================
# Parte bioinformática (IFPH). Viene del config.py de IFPH (Sebastián y Valentina).
# Las columnas del contrato son las mismas de arriba: un solo config para los dos.
# =============================================================================

# --- Suposiciones de IFPH (cámbialas aquí si resultan incorrectas) ---
VIRULENCIA_CON_ENCABEZADO = True   # solo ani.tsv y blast.tsv van sin encabezado
QCOVS_MIN = 70                     # cobertura mínima de blast.tsv, según las notas
DIR_GENOMAS = "genomas"            # carpeta que aparece en las rutas de ani.tsv
DIR_REFERENCIAS = "referencias"
EXT_FASTA = ".fasta"

# Nombre del programa de IQ-TREE. En los ambientes de conda de la 3.x es "iqtree3";
# en Ubuntu (apt) es "iqtree2". Si queda en None, ifph.py usa el primero que encuentre.
EJECUTABLE_IQTREE = "iqtree3"
EJECUTABLES_IQTREE_POSIBLES = ["iqtree3", "iqtree2", "iqtree"]

# Carpetas donde buscar programas que no estén en el PATH (por ejemplo fastANI y datasets,
# descargados como ejecutables sueltos). ifph.py las agrega al PATH al empezar.
CARPETAS_PROGRAMAS_EXTRA = [
    Path.home() / "bioinformatica" / "software" / "fastani",
    Path.home() / "bioinformatica" / "software" / "ncbi",
]

# Dónde buscar conda para GToTree (el ambiente se llama "gtotree", como en IFPH). Primero el PATH,
# después estas rutas (Miniforge se instaló en ~/miniforge3 sin tocar el .bashrc, D52).
CONDA_POSIBLES = [
    Path.home() / "miniforge3" / "bin" / "conda",
    Path.home() / "mambaforge" / "bin" / "conda",
    Path.home() / "miniconda3" / "bin" / "conda",
]
AMBIENTE_GTOTREE = "gtotree"
# GToTree entrega un alineamiento de proteínas de ~170 genes (en la prueba: 38 573 columnas). ModelFinder completo
# prueba ~200 modelos de proteínas y en este equipo tardaba ~1 min por modelo (unas 3 h). Por eso se limita a la
# matriz LG con dos formas de variación entre sitios (D52). Para la búsqueda completa: OPCIONES_IQTREE_GTOTREE = [].
OPCIONES_IQTREE_GTOTREE = ["-mset", "LG", "-mrate", "G4,R4"]

# Lecturas largas (Nanopore o PacBio) -> Flye (D53). Flye vive en su propio ambiente de conda.
AMBIENTE_FLYE = "flye"
# Antes de Flye se guardan solo las lecturas más largas hasta juntar COBERTURA_LARGAS x TAMANO_GENOMA_PB bases
# (como hace Filtlong). Con 40x Flye ensambla bien un genoma bacteriano y cabe en un equipo de 4 GB de RAM.
COBERTURA_LARGAS = 40
TAMANO_GENOMA_PB = 6_000_000        # Pseudomonas ~6 Mb, Xanthomonas ~5 Mb: se usa el más grande
LARGO_MIN_LECTURA = 1000            # lecturas más cortas no ayudan a Flye
CALIDAD_MIN_LECTURA = 8             # calidad Phred promedio mínima de una lectura
# Si la mediana de calidad de las lecturas Nanopore es >= este valor se usa el modo --nano-hq de Flye
# (lecturas de química R10 / basecalling SUP, < 5 % de error); si no, --nano-raw.
CALIDAD_NANO_HQ = 13
# Flye se corre en dos partes (T23): la etapa 1 (disjointigs) con todos los hilos, porque ahí está casi todo el tiempo,
# y el resto (consenso, grafo, pulido) con pocos hilos, porque en esas etapas Flye abre un proceso por hilo y cada
# uno carga sus datos. En este equipo (3,7 GB): con 8 y con 4 hilos se quedó sin memoria en el consenso; con 2 pasó
# (máximo 1,26 GB).
HILOS_FLYE_CONSENSO = 2

# --- Archivos de IFPH ---
ARCHIVO_REFERENCIAS_SOLANACEAS = RAIZ / "docs" / "referencias_solanaceas.csv"
ARCHIVO_ACCESIONES = RAIZ / "docs" / "referencias_accesiones.csv"
CARPETA_GENOMAS_REFERENCIA = RAIZ / "datos" / "genomas_referencia"   # no se sube (pesa)
CARPETA_CORRIDAS = RAIZ / "corridas"                                  # salida de ifph.py
GENES_MARCADORES = ["gyrB", "rpoD", "rpoB"]


def hospedantes_para(carpeta_entrada):
    """Base de conocimiento para una corrida: la simulada si es corrida_prueba, la de PHI-base si no."""
    if Path(carpeta_entrada).resolve() == Path(CARPETA_ENTRADA).resolve():
        return ARCHIVO_HOSPEDANTES_SIMULADO
    return ARCHIVO_HOSPEDANTES
