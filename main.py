"""Une identificación, árbol y virulencia y deja una carpeta por corrida."""
import argparse
import shutil
from datetime import datetime
from pathlib import Path

from config import DIR_GENOMAS, DIR_REFERENCIAS, EXT_FASTA
from modules.identification import identificar
from modules.markers import correr_blastn
from modules.phylogeny import correr_gtotree, correr_iqtree, escribir_arbol
from modules.virulence import buscar_virulencia


def _enlazar(origen, destino):
    """Enlace simbólico; si el sistema no lo permite, copia el archivo."""
    destino.parent.mkdir(parents=True, exist_ok=True)
    try:
        destino.symlink_to(Path(origen).resolve())
    except OSError:
        shutil.copy2(origen, destino)


def construir_arbol(carpeta, id_muestra, hilos, modelo, bootstrap):
    trabajo = carpeta / "trabajo"
    genomas_arbol = trabajo / "genomas_arbol"
    archivos = [carpeta / DIR_GENOMAS / f"{id_muestra}{EXT_FASTA}"]
    archivos += sorted((carpeta / DIR_REFERENCIAS).glob(f"*{EXT_FASTA}"))
    for archivo in archivos:
        _enlazar(archivo, genomas_arbol / archivo.name)
    alineamiento = correr_gtotree(genomas_arbol, trabajo / "gtotree", hilos=hilos)
    arbol = correr_iqtree(alineamiento, trabajo / "iqtree", hilos=hilos,
                          modelo=modelo, bootstrap=bootstrap)
    escribir_arbol(Path(arbol).read_text(), carpeta / "arbol.nwk")


def main():
    p = argparse.ArgumentParser(description="IFPH: genoma ensamblado -> archivos para SolanaScan")
    p.add_argument("--genoma", required=True, help="FASTA del genoma ensamblado")
    p.add_argument("--id", required=True, dest="id_muestra", help="ID de la muestra, por ejemplo M01")
    p.add_argument("--referencias-dir", default="datos_prueba/referencias")
    p.add_argument("--referencias-csv", default="docs/referencias_solanaceas.csv")
    p.add_argument("--phibase", default="datos_prueba/phibase/phibase_bacterias",
                   help="base de DIAMOND con PHI-base")
    p.add_argument("--salida", default="results")
    p.add_argument("--hilos", type=int, default=2)
    p.add_argument("--modelo", default="MFP")
    p.add_argument("--bootstrap", type=int, default=1000)
    p.add_argument("--marcadores", help="FASTA de marcadores para blast.tsv (opcional)")
    p.add_argument("--metadatos", help="metadatos.csv ya escrito (opcional)")
    p.add_argument("--sin-arbol", action="store_true", help="omite GToTree e IQ-TREE")
    a = p.parse_args()

    genoma = Path(a.genoma)
    if not genoma.exists():
        raise SystemExit(f"No existe el genoma: {genoma}")
    carpeta = Path(a.salida) / f"corrida_{datetime.now():%Y%m%d_%H%M}"
    carpeta.mkdir(parents=True, exist_ok=False)
    _enlazar(genoma, carpeta / DIR_GENOMAS / f"{a.id_muestra}{EXT_FASTA}")
    for archivo in sorted(Path(a.referencias_dir).glob(f"*{EXT_FASTA}")):
        _enlazar(archivo, carpeta / DIR_REFERENCIAS / archivo.name)
    shutil.copy2(a.referencias_csv, carpeta / "referencias.csv")
    print(f"Carpeta de la corrida: {carpeta}")

    print("1/4 Identificación por ANI...")
    resultado = identificar(carpeta, a.id_muestra, a.referencias_csv, hilos=a.hilos)
    print(f"    ani.tsv listo; referencias cercanas: {resultado['referencias_cercanas']}")

    if a.sin_arbol:
        print("2/4 Árbol omitido (--sin-arbol)")
    else:
        print("2/4 Árbol (GToTree + IQ-TREE, unos 30 min)...")
        construir_arbol(carpeta, a.id_muestra, a.hilos, a.modelo, a.bootstrap)
        print("    arbol.nwk listo")

    print("3/4 Virulencia (DIAMOND + PHI-base)...")
    buscar_virulencia(carpeta / DIR_GENOMAS / f"{a.id_muestra}{EXT_FASTA}",
                      a.phibase, a.id_muestra, carpeta / "virulencia.tsv", hilos=a.hilos)
    print("    virulencia.tsv listo")

    print("4/4 Marcadores y metadatos...")
    if a.marcadores:
        correr_blastn(a.marcadores, carpeta / DIR_GENOMAS / f"{a.id_muestra}{EXT_FASTA}",
                      carpeta / "blast.tsv", hilos=a.hilos)
        print("    blast.tsv listo")
    else:
        print("    blast.tsv omitido (sin --marcadores)")
    if a.metadatos:
        shutil.copy2(a.metadatos, carpeta / "metadatos.csv")
        print("    metadatos.csv copiado")
    else:
        print("    metadatos.csv omitido (sin --metadatos)")
    print(f"Listo: {carpeta}")


if __name__ == "__main__":
    main()
