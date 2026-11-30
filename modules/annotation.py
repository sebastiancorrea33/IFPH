"""Anotación de genomas con Bakta."""
import subprocess
from pathlib import Path


def correr_bakta(genoma, carpeta_salida, base_datos, prefijo=None, hilos=4):
    """Ejecuta Bakta sobre un genoma y devuelve la ruta de la tabla de anotación (.tsv).

    Bakta escribe varios archivos en carpeta_salida, todos con el nombre prefijo.*
    Si no se da prefijo, se usa el nombre del genoma sin extensión (M01.fasta -> M01).
    """
    genoma = Path(genoma)
    base_datos = Path(base_datos)
    if not genoma.exists():
        raise FileNotFoundError(f"No existe el genoma: {genoma}")
    if not base_datos.exists():
        raise FileNotFoundError(
            f"No existe la base de datos de Bakta: {base_datos}. "
            "Se descarga con: bakta_db download --output ~/bakta_db --type light"
        )
    prefijo = prefijo or genoma.stem
    carpeta_salida = Path(carpeta_salida)
    orden = ["bakta", "--db", str(base_datos), "--output", str(carpeta_salida),
             "--prefix", prefijo, "--threads", str(hilos), "--force", str(genoma)]
    try:
        subprocess.run(orden, capture_output=True, text=True, check=True)
    except FileNotFoundError:
        raise RuntimeError("No se encontró Bakta. ¿Activaste el ambiente ifph?")
    except subprocess.CalledProcessError as error:
        raise RuntimeError(f"Bakta falló (código {error.returncode}):\n{error.stderr}") from error
    return carpeta_salida / f"{prefijo}.tsv"
