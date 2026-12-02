"""
Revisa que estén instalados los programas y librerías que necesita IFPH (docs/PASO_A_PASO.md, sección 9).

Uso (desde la raíz del proyecto, con el entorno activado):
    python scripts/revisar_instalacion.py

Dice qué está, qué versión tiene y, si falta algo, en qué sección de la guía se instala.
Termina con código 0 si está todo lo necesario y 1 si falta algo necesario (los opcionales no cuentan).
Escrito por Claude el 2026-12-01.
"""

import importlib
import os
import shutil
import subprocess
import sys
from pathlib import Path

RAIZ = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(RAIZ))

import config  # noqa: E402  (config está en la raíz del proyecto)

# Las mismas carpetas extra que usa ifph.py (fastANI y datasets sueltos en ~/bioinformatica/software/)
os.environ["PATH"] = os.pathsep.join([str(c) for c in config.CARPETAS_PROGRAMAS_EXTRA if Path(c).is_dir()]
                                     + [os.environ.get("PATH", "")])

# (nombre del programa, cómo pedir la versión, para qué, sección de la guía)
PROGRAMAS = [
    ("fastANI", ["--version"], "ANI contra las referencias", "6.2 o 7.2"),
    ("datasets", ["--version"], "bajar genomas de NCBI", "6.2 o 7.2"),
    ("blastn", ["-version"], "genes marcadores", "6.1 o 7.2"),
    ("mafft", ["--version"], "alinear los genes marcadores", "6.1 o 7.2"),
    ("diamond", ["version"], "genes de virulencia (PHI-base)", "6.1 o 7.2"),
    ("spades.py", ["--version"], "ensamblar lecturas Illumina", "6.1 o 7.2"),
    ("fastp", ["--version"], "limpiar lecturas Illumina", "6.1 o 7.2"),
    ("fastqc", ["--version"], "calidad de lecturas Illumina", "6.1 o 7.2"),
]
LIBRERIAS = ["pandas", "Bio", "matplotlib", "seaborn", "jinja2", "streamlit", "pytest"]


def version_de(orden):
    """Primera línea con texto de lo que imprime el programa al pedirle la versión."""
    try:
        salida = subprocess.run(orden, capture_output=True, text=True, timeout=60)
    except (OSError, subprocess.TimeoutExpired):
        return "?"
    texto = (salida.stdout + "\n" + salida.stderr).strip().splitlines()
    return next((linea.strip() for linea in texto if linea.strip()), "?")[:60]


def main():
    falta_necesario = False
    print(f"Python {sys.version.split()[0]} en {sys.executable}\n")

    print("Programas necesarios")
    for nombre, opcion, para_que, seccion in PROGRAMAS:
        ruta = shutil.which(nombre)
        if ruta:
            print(f"  OK  {nombre:<10} {version_de([ruta] + opcion):<45} ({para_que})")
        else:
            falta_necesario = True
            print(f"  XX  {nombre:<10} NO ESTÁ: {para_que}. Guía, sección {seccion}")
    iqtree = next((n for n in config.EJECUTABLES_IQTREE_POSIBLES if shutil.which(n)), None)
    if iqtree:
        print(f"  OK  {iqtree:<10} {version_de([iqtree, '--version']):<45} (árbol)")
    else:
        falta_necesario = True
        print("  XX  iqtree     NO ESTÁ (ni iqtree3, iqtree2 ni iqtree): árbol. Guía, sección 6.1 o 7.2")

    print("\nLibrerías de Python")
    for libreria in LIBRERIAS:
        try:
            modulo = importlib.import_module(libreria)
            print(f"  OK  {libreria:<10} {getattr(modulo, '__version__', '')}")
        except ImportError:
            falta_necesario = True
            print(f"  XX  {libreria:<10} NO ESTÁ. ¿Activaste el entorno? Luego: pip install -r requirements.txt (sección 6.3 o 7.2)")

    print("\nOpcionales (solo si los vas a usar)")
    import ifph
    gtotree = ifph.comando_gtotree()
    print(f"  {'OK' if gtotree else '--'}  GToTree    {'ambiente gtotree de conda' if gtotree else 'no está (para --arbol gtotree; sección 8)'}")
    flye = ifph.preparar_flye()
    print(f"  {'OK' if flye else '--'}  Flye       {flye if flye else 'no está (para lecturas largas; sección 8)'}")

    print("\nDatos")
    phibase = RAIZ / "datos" / "phibase" / "phi-base_v4-19_2026-11-23.fas"
    print(f"  {'OK' if phibase.exists() else 'XX'}  PHI-base   {'viene con el proyecto' if phibase.exists() else 'falta ' + str(phibase)}")
    falta_necesario |= not phibase.exists()
    controles = all((RAIZ / "datos" / "muestras" / f"{c}.fasta").exists() for c in ["CTRL_POS", "CTRL_NEG"])
    print(f"  {'OK' if controles else '--'}  Controles  {'en datos/muestras/' if controles else 'no están: bash scripts/descargar_muestras_prueba.sh (sección 10)'}")
    referencias = config.RAIZ / "datos" / "genomas_referencia"
    n_refs = len(list(referencias.glob("*.fna"))) + len(list(referencias.glob("*.fasta"))) if referencias.exists() else 0
    print(f"  {'OK' if n_refs else '--'}  Referencias {n_refs} genomas {'(se bajan solas en la primera corrida)' if not n_refs else ''}")

    print()
    if falta_necesario:
        print("Falta algo necesario (las líneas con XX). Instálalo y vuelve a correr este script.")
        return 1
    print("Todo lo necesario está instalado.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
