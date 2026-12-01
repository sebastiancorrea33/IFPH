"""Búsqueda de genes marcadores con BLAST."""
import subprocess
from pathlib import Path

from config import COLUMNAS_BLAST

FORMATO_BLAST = "6 " + " ".join(COLUMNAS_BLAST)


def correr_blastn(consulta, genoma, salida, blastn="blastn", hilos=1):
    """Busca las secuencias de consulta (marcadores) en un genoma y escribe blast.tsv.

    El archivo queda con 8 columnas, sin encabezado, en el orden de COLUMNAS_BLAST.
    Devuelve la ruta del archivo de salida.
    """
    consulta = Path(consulta)
    genoma = Path(genoma)
    for ruta in (consulta, genoma):
        if not ruta.exists():
            raise FileNotFoundError(f"No existe el archivo: {ruta}")
    salida = Path(salida)
    salida.parent.mkdir(parents=True, exist_ok=True)
    orden = [blastn, "-query", str(consulta), "-subject", str(genoma),
             "-outfmt", FORMATO_BLAST, "-num_threads", str(hilos),
             "-out", str(salida)]
    try:
        subprocess.run(orden, capture_output=True, text=True, check=True)
    except FileNotFoundError:
        raise RuntimeError(f"No se encontró {blastn}. ¿Activaste el ambiente ifph?")
    except subprocess.CalledProcessError as error:
        raise RuntimeError(f"blastn falló (código {error.returncode}):\n{error.stderr}") from error
    return salida


# =============================================================================
# Genes marcadores para blast.tsv y para el árbol MLSA (agregado en la integración
# IFPH + SolanaScan, 2026-11-30).
#
# Idea:
#   1. En cada genoma (muestras y referencias) se buscan gyrB, rpoD y rpoB con blastn,
#      usando como "plantillas" esos genes de dos genomas anotados
#      (datos/referencia/marcadores_plantilla.fasta: DC3000 y 85-10).
#   2. Se recorta la región encontrada: así cada genoma queda con su propia copia del gen.
#   3. Los genes de cada muestra se comparan con los de todas las referencias: eso es blast.tsv.
# =============================================================================

COLUMNAS_HIT = ["qseqid", "sseqid", "pident", "length", "qcovs", "evalue", "bitscore",
                "sstart", "send", "slen", "qlen"]


def _correr_blastn_tabla(consulta, sujeto, columnas, tarea="dc-megablast", blastn="blastn", extra=None):
    """Corre blastn (-subject, sin base de datos) y devuelve las filas como lista de diccionarios."""
    orden = [blastn, "-task", tarea, "-query", str(consulta), "-subject", str(sujeto),
             "-outfmt", "6 " + " ".join(columnas)] + (extra or [])
    try:
        resultado = subprocess.run(orden, capture_output=True, text=True, check=True)
    except FileNotFoundError:
        raise RuntimeError(f"No se encontró {blastn}.")
    except subprocess.CalledProcessError as error:
        raise RuntimeError(f"blastn falló (código {error.returncode}):\n{error.stderr}") from error
    filas = []
    for linea in resultado.stdout.splitlines():
        valores = linea.split("\t")
        filas.append(dict(zip(columnas, valores)))
    return filas


def extraer_marcadores(genoma, plantillas, id_genoma, cobertura_min=80.0, blastn="blastn"):
    """
    Busca cada gen marcador en un genoma y devuelve {gen: secuencia}.

    - plantillas: FASTA cuyos encabezados empiezan por "gen|origen" (por ejemplo "gyrB|Pseudomonas_DC3000").
    - Para cada gen se queda con el mejor resultado (mayor bitscore) entre todas las plantillas.
    - Se descarta si cubre menos de `cobertura_min` % de la plantilla (gen incompleto o ausente).
    - Si el gen está en la hebra contraria, se devuelve su complemento reverso.
    """
    from Bio import SeqIO

    genoma = Path(genoma)
    if not genoma.exists():
        raise FileNotFoundError(f"No existe el genoma: {genoma}")
    filas = _correr_blastn_tabla(plantillas, genoma, COLUMNAS_HIT, blastn=blastn,
                                 extra=["-evalue", "1e-20", "-max_hsps", "1"])
    mejores = {}
    for fila in filas:
        gen = fila["qseqid"].split("|")[0]
        cobertura = 100 * int(fila["length"]) / int(fila["qlen"])
        if cobertura < cobertura_min:
            continue
        if gen not in mejores or float(fila["bitscore"]) > float(mejores[gen]["bitscore"]):
            mejores[gen] = fila

    contigs = {registro.id: registro.seq for registro in SeqIO.parse(genoma, "fasta")}
    genes = {}
    for gen, fila in mejores.items():
        inicio, fin = int(fila["sstart"]), int(fila["send"])
        secuencia = contigs[fila["sseqid"]]
        if inicio <= fin:
            genes[gen] = str(secuencia[inicio - 1:fin])
        else:  # hebra contraria
            genes[gen] = str(secuencia[fin - 1:inicio].reverse_complement())
    return genes


def escribir_marcadores(genes_por_genoma, ruta):
    """Escribe {id_genoma: {gen: secuencia}} como FASTA con encabezados 'ID|gen'."""
    ruta = Path(ruta)
    ruta.parent.mkdir(parents=True, exist_ok=True)
    lineas = []
    for id_genoma, genes in genes_por_genoma.items():
        for gen, secuencia in sorted(genes.items()):
            lineas += [f">{id_genoma}|{gen}", secuencia]
    ruta.write_text("\n".join(lineas) + "\n")
    return ruta


def nombre_cientifico(fila_referencia):
    """'Pseudomonas syringae' + 'pv. tomato' -> 'Pseudomonas syringae pv. tomato' (formato de sscinames)."""
    import pandas as pd

    especie = fila_referencia["especie"]
    patovar = fila_referencia["patovar"]
    if pd.isna(patovar) or not str(patovar).strip():
        return especie
    patovar = str(patovar).strip()
    if not patovar.lower().startswith("pv"):
        patovar = f"pv. {patovar}"
    return f"{especie} {patovar}"


def escribir_blast_marcadores(genes_muestras, genes_referencias, df_referencias, salida,
                              max_resultados=5, blastn="blastn"):
    """
    Compara los genes de las muestras con los de las referencias y escribe blast.tsv.

    blast.tsv sigue el contrato: 8 columnas sin encabezado, qseqid = 'M01|gyrB'.
    Como se usa -subject (sin base de datos de NCBI), blastn no sabe los nombres científicos:
    la columna sscinames se llena con referencias.csv a partir del ID de la referencia.
    Se guardan los `max_resultados` mejores por gen.
    """
    import pandas as pd

    salida = Path(salida)
    salida.parent.mkdir(parents=True, exist_ok=True)
    columnas = ["qseqid", "sseqid", "pident", "length", "qcovs", "evalue", "bitscore"]
    filas = _correr_blastn_tabla(genes_muestras, genes_referencias, columnas, tarea="blastn", blastn=blastn,
                                 extra=["-max_target_seqs", "500", "-max_hsps", "1"])
    nombres = {fila["id_referencia"]: nombre_cientifico(fila) for _, fila in df_referencias.iterrows()}

    tabla = pd.DataFrame(filas, columns=columnas)
    if tabla.empty:
        salida.write_text("")
        return salida
    tabla["gen_q"] = tabla["qseqid"].str.split("|").str[1]
    tabla["gen_s"] = tabla["sseqid"].str.split("|").str[1]
    tabla = tabla[tabla["gen_q"] == tabla["gen_s"]].copy()   # gyrB solo contra gyrB
    tabla["bitscore_num"] = tabla["bitscore"].astype(float)
    tabla = (tabla.sort_values(["qseqid", "bitscore_num"], ascending=[True, False])
             .groupby("qseqid").head(max_resultados))
    tabla["sscinames"] = tabla["sseqid"].str.split("|").str[0].map(nombres)
    tabla[COLUMNAS_BLAST].to_csv(salida, sep="\t", header=False, index=False)
    return salida
