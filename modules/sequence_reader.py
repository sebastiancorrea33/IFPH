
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


# =============================================================================
# Revisar que un archivo sea de verdad un genoma bacteriano o lecturas de ADN
# (agregado el 2026-12-01, decisión D52: la app aceptaba un gen suelto y un FASTA de proteínas).
# =============================================================================

LETRAS_ADN = set("ACGTN")
MIN_FRACCION_ADN = 0.90        # al menos 90 % de las letras deben ser A, C, G, T o N
GENOMA_MIN_PB = 100_000        # menos que esto no es un genoma: es un gen o un fragmento
GENOMA_AVISO_PB = 2_000_000    # menos que esto: genoma incompleto o de otra cosa
GENOMA_MAX_PB = 15_000_000     # más que esto: no parece una bacteria (o hay varias mezcladas)
LETRAS_A_REVISAR = 200_000     # para el alfabeto basta con revisar el comienzo del archivo


def fraccion_adn(texto):
    """Fracción de letras que son A, C, G, T o N (sin contar mayúsculas/minúsculas)."""
    letras = [c for c in texto.upper() if c.isalpha()]
    if not letras:
        return 0.0
    return sum(1 for c in letras if c in LETRAS_ADN) / len(letras)


def revisar_genoma(ruta):
    """
    Revisa un FASTA que dice ser un genoma. Devuelve (errores, avisos, resumen).

    - error si no se puede leer como FASTA o no trae secuencias;
    - error si las letras no son de ADN (por ejemplo, un FASTA de proteínas);
    - error si mide menos de GENOMA_MIN_PB (un gen suelto, como lacZ, mide unos 3 kb);
    - aviso si mide menos de GENOMA_AVISO_PB o más de GENOMA_MAX_PB.
    Los genomas de Pseudomonas y Xanthomonas de este proyecto miden entre 4,6 y 6,6 Mb.
    """
    nombre = Path(ruta).name
    errores, avisos = [], []
    try:
        resumen = obtener_resumen(ruta)
    except (ValueError, FileNotFoundError) as error:
        return [f"{nombre}: no se pudo leer como FASTA ({error})"], [], None

    muestra = ""
    for registro in leer_secuencias(ruta):
        muestra += str(registro.seq)
        if len(muestra) >= LETRAS_A_REVISAR:
            break
    fraccion = fraccion_adn(muestra)
    if fraccion < MIN_FRACCION_ADN:
        errores.append(f"{nombre}: no parece ADN (solo {fraccion:.0%} de las letras son A, C, G, T o N). "
                       f"¿Es un FASTA de proteínas?")
    total = resumen["total_bases"]
    if total < GENOMA_MIN_PB:
        errores.append(f"{nombre}: mide {f'{total:,}'.replace(',', '.')} pb; un genoma bacteriano mide millones de pb. "
                       f"Parece un gen o un fragmento, no un genoma.")
    elif total < GENOMA_AVISO_PB:
        avisos.append(f"{nombre}: mide {f'{total / 1e6:.2f}'.replace('.', ',')} Mb, menos de lo normal para "
                      f"Pseudomonas o Xanthomonas (4,6 a 6,6 Mb en este proyecto). Puede estar incompleto.")
    elif total > GENOMA_MAX_PB:
        avisos.append(f"{nombre}: mide {f'{total / 1e6:.1f}'.replace('.', ',')} Mb, más de lo normal para una bacteria. "
                      f"¿Hay varias muestras mezcladas?")
    return errores, avisos, resumen


def calidad_promedio(texto_calidad):
    """Calidad Phred promedio de una lectura a partir de su línea de calidad FASTQ ('I' = 40, '+' = 10)."""
    if not texto_calidad:
        return 0.0
    return sum(texto_calidad.encode()) / len(texto_calidad) - 33


def revisar_lecturas(ruta, cuantas=1000):
    """Revisa las primeras `cuantas` lecturas de un FASTQ (.fastq o .fastq.gz). Devuelve una lista de errores."""
    nombre = Path(ruta).name
    abrir = gzip.open if nombre.lower().endswith(".gz") else open
    secuencias = []
    try:
        with abrir(ruta, "rt") as handle:
            for numero, registro in enumerate(SeqIO.parse(handle, "fastq")):
                secuencias.append(str(registro.seq))
                if numero + 1 >= cuantas:
                    break
    except (ValueError, OSError) as error:
        return [f"{nombre}: no se pudo leer como FASTQ ({error})"]
    if not secuencias:
        return [f"{nombre}: no trae lecturas"]
    fraccion = fraccion_adn("".join(secuencias))
    if fraccion < MIN_FRACCION_ADN:
        return [f"{nombre}: las lecturas no parecen ADN ({fraccion:.0%} de A, C, G, T o N)"]
    return []
