"""
Crea carpetas de corridas con un error distinto cada una, a partir de una corrida buena.

Sirven para ver qué hace SolanaScan (modo tolerante y modo estricto) con datos con problemas.
Son los mismos 7 casos que se probaron el 2026-11-28 con los datos simulados (R21 de la bitácora),
ahora sobre la corrida real de 22 muestras.

Uso (desde la raíz del proyecto):
    python scripts/crear_corridas_con_error.py
    python scripts/crear_corridas_con_error.py --base datos/entrada/corrida_22_muestras --destino datos/entrada/errores
"""

import argparse
import shutil
from pathlib import Path

import pandas as pd

RAIZ = Path(__file__).resolve().parent.parent

CASOS = {
    "1_falta_archivo": "Falta controles.csv",
    "2_archivo_vacio": "virulencia.tsv está vacío",
    "3_columnas_faltantes": "blast.tsv tiene 5 columnas en vez de 8",
    "4_ani_fuera_de_rango": "La primera fila de ani.tsv tiene ANI = 150.2",
    "5_id_inconsistente": "En metadatos.csv, M01 está escrito M-01 y la plataforma 'Ilumina'",
    "6_solo_advertencia": "En metadatos.csv, la plataforma de M01 es 'Ilumina' (mal escrita)",
    "7_control_fallido": "controles.csv espera Xanthomonas vesicatoria para CTRL_POS",
}


def copiar_base(base, carpeta):
    if carpeta.exists():
        shutil.rmtree(carpeta)
    shutil.copytree(base, carpeta)


def main():
    p = argparse.ArgumentParser(description="Crea corridas con errores a propósito.")
    p.add_argument("--base", default=str(RAIZ / "datos" / "entrada" / "corrida_22_muestras"))
    p.add_argument("--destino", default=str(RAIZ / "datos" / "entrada" / "errores"))
    a = p.parse_args()
    base, destino = Path(a.base), Path(a.destino)

    for nombre, descripcion in CASOS.items():
        carpeta = destino / nombre
        copiar_base(base, carpeta)

        if nombre == "1_falta_archivo":
            (carpeta / "controles.csv").unlink()
        elif nombre == "2_archivo_vacio":
            (carpeta / "virulencia.tsv").write_text("")
        elif nombre == "3_columnas_faltantes":
            blast = pd.read_csv(carpeta / "blast.tsv", sep="\t", header=None)
            blast.iloc[:, :5].to_csv(carpeta / "blast.tsv", sep="\t", header=False, index=False)
        elif nombre == "4_ani_fuera_de_rango":
            ani = pd.read_csv(carpeta / "ani.tsv", sep="\t", header=None)
            ani.iloc[0, 2] = 150.2
            ani.to_csv(carpeta / "ani.tsv", sep="\t", header=False, index=False)
        elif nombre in ("5_id_inconsistente", "6_solo_advertencia"):
            metadatos = pd.read_csv(carpeta / "metadatos.csv", dtype=str)
            fila = metadatos["id_muestra"] == "M01"
            metadatos.loc[fila, "plataforma"] = "Ilumina"
            if nombre == "5_id_inconsistente":
                metadatos.loc[fila, "id_muestra"] = "M-01"
            metadatos.to_csv(carpeta / "metadatos.csv", index=False)
        elif nombre == "7_control_fallido":
            controles = pd.read_csv(carpeta / "controles.csv", dtype=str)
            controles.loc[controles["id_control"] == "CTRL_POS", "especie_esperada"] = "Xanthomonas vesicatoria"
            controles.to_csv(carpeta / "controles.csv", index=False)

        (carpeta / "ERROR.txt").write_text(descripcion + "\n", encoding="utf-8")
        print(f"{nombre}: {descripcion}")
    print(f"Listo: {destino}")


if __name__ == "__main__":
    main()
