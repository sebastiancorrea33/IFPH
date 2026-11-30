
from pathlib import Path
from typing import Iterator
import gzip

from Bio import SeqIO
from Bio.SeqRecord import SeqRecord


def detectar_formato(ruta: str | Path) -> str:
    """Identifica archivos FASTA o FASTQ, incluso comprimidos."""
    archivo = Path(ruta)

    if not archivo.is_file():
        raise FileNotFoundError(f"No existe el archivo: {archivo}")

    nombre = archivo.name.lower()

    if nombre.endswith(".gz"):
        nombre = nombre[:-3]

    if nombre.endswith((".fasta", ".fa", ".fna", ".fas")):
        return "fasta"

    if nombre.endswith((".fastq", ".fq")):
        return "fastq"

    raise ValueError(f"Formato no reconocido: {archivo.name}")


def leer_secuencias(ruta: str | Path) -> Iterator[SeqRecord]:
    """Lee secuencias y las entrega individualmente."""
    archivo = Path(ruta)
    formato = detectar_formato(archivo)

    abrir = gzip.open if archivo.name.lower().endswith(".gz") else open
    cantidad = 0

    try:
        with abrir(archivo, "rt") as handle:
            for registro in SeqIO.parse(handle, formato):
                cantidad += 1
                yield registro

    except (ValueError, OSError) as error:
        raise ValueError(
            f"Error leyendo {archivo.name}: {error}"
        ) from error

    if cantidad == 0:
        raise ValueError(
            f"No se encontraron secuencias en {archivo.name}"
        )


def obtener_resumen(ruta: str | Path) -> dict:
    """Calcula estadísticas básicas del archivo."""
    formato = detectar_formato(ruta)

    cantidad = 0
    total_bases = 0
    longitud_minima = None
    longitud_maxima = 0

    for registro in leer_secuencias(ruta):
        longitud = len(registro.seq)
        cantidad += 1
        total_bases += longitud

        if longitud_minima is None or longitud < longitud_minima:
            longitud_minima = longitud

        if longitud > longitud_maxima:
            longitud_maxima = longitud

    return {
        "archivo": Path(ruta).name,
        "formato": formato,
        "numero_secuencias": cantidad,
        "total_bases": total_bases,
        "longitud_minima": longitud_minima,
        "longitud_maxima": longitud_maxima,
    }
