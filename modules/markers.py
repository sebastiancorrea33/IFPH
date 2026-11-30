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
