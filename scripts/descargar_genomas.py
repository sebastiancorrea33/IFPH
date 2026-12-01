"""
Descarga genomas de NCBI a partir de una tabla CSV.

La tabla necesita la columna `accesion` (por ejemplo GCF_002966555.1). Si además tiene una
columna de ID (por defecto `id_muestra`), el archivo se llama <id>.fasta; si no, <accesion>.fasta.
Los que ya existen no se vuelven a bajar.

Uso (desde la raíz del proyecto):
    python scripts/descargar_genomas.py --tabla datos/perfiles/genomas_entrenamiento.csv --destino datos/perfiles/genomas
    python scripts/descargar_genomas.py --tabla datos/prueba_muchas/accesiones.csv --destino datos/muestras --columna-id id_muestra

Necesita el programa `datasets` de NCBI (en el PATH o en ~/bioinformatica/software/ncbi).
"""

import argparse
import os
import shutil
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

import pandas as pd

RAIZ = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(RAIZ))
import config  # noqa: E402


def main():
    p = argparse.ArgumentParser(description="Descarga genomas de NCBI listados en un CSV.")
    p.add_argument("--tabla", required=True)
    p.add_argument("--destino", required=True)
    p.add_argument("--columna-id", default="id_muestra")
    a = p.parse_args()

    extra = [str(c) for c in config.CARPETAS_PROGRAMAS_EXTRA if Path(c).is_dir()]
    os.environ["PATH"] = os.pathsep.join(extra + [os.environ.get("PATH", "")])
    if shutil.which("datasets") is None:
        raise SystemExit("Falta el programa 'datasets' de NCBI.")

    tabla = pd.read_csv(a.tabla, dtype=str)
    destino = Path(a.destino)
    destino.mkdir(parents=True, exist_ok=True)
    pendientes = {}
    for _, fila in tabla.iterrows():
        nombre = fila[a.columna_id] if a.columna_id in tabla.columns else fila["accesion"]
        if not (destino / f"{nombre}.fasta").exists():
            pendientes[fila["accesion"]] = nombre
    print(f"{len(tabla)} genomas en la tabla; faltan {len(pendientes)}.")
    if not pendientes:
        return

    with tempfile.TemporaryDirectory() as tmp:
        lista = Path(tmp) / "accesiones.txt"
        lista.write_text("\n".join(pendientes) + "\n")
        archivo_zip = Path(tmp) / "genomas.zip"
        subprocess.run(["datasets", "download", "genome", "accession", "--inputfile", str(lista),
                        "--include", "genome", "--filename", str(archivo_zip)],
                       check=True, stdin=subprocess.DEVNULL, capture_output=True)
        with zipfile.ZipFile(archivo_zip) as z:
            z.extractall(tmp)
        for accesion, nombre in pendientes.items():
            encontrados = list((Path(tmp) / "ncbi_dataset" / "data" / accesion).glob("*.fna"))
            if len(encontrados) != 1:
                print(f"  AVISO: {accesion}: se esperaba 1 archivo .fna y hay {len(encontrados)}")
                continue
            shutil.copy(encontrados[0], destino / f"{nombre}.fasta")
            print(f"  {nombre} ({accesion})")
    print(f"Listo: {destino}")


if __name__ == "__main__":
    main()
