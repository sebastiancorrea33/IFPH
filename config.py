# --- Columnas de los archivos (contrato con SolanaScan) ---
# El ORDEN importa: ani.tsv y blast.tsv se leen sin encabezado, por posición.

COLUMNAS_ANI = ["query", "referencia", "ani",
                "fragmentos_mapeados", "fragmentos_totales"]

COLUMNAS_BLAST = ["qseqid", "sseqid", "pident", "length", "qcovs",
                  "evalue", "bitscore", "sscinames"]

COLUMNAS_VIRULENCIA = ["muestra", "gen", "pct_identidad", "pct_cobertura",
                       "producto", "base_datos"]

COLUMNAS_REFERENCIAS = ["id_referencia", "especie", "patovar"]
COLUMNAS_CONTROLES = ["id_control", "tipo", "especie_esperada", "patovar_esperado"]
COLUMNAS_METADATOS = ["id_muestra", "plataforma", "fecha",
                      "hospedante_origen", "municipio"]

# --- Suposiciones (cámbialas aquí si resultan incorrectas) ---
VIRULENCIA_CON_ENCABEZADO = True   # solo ani.tsv y blast.tsv dicen "sin encabezado"
QCOVS_MIN = 70                     # cobertura mínima de blast.tsv, según las notas
DIR_GENOMAS = "genomas"            # carpeta que aparece en las rutas de ani.tsv
DIR_REFERENCIAS = "referencias"
EXT_FASTA = ".fasta"

# Nombre del programa de IQ-TREE (en los ambientes de conda de la 3.x es iqtree3)
EJECUTABLE_IQTREE = "iqtree3"
