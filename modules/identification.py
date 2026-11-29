"""Identificación de especie por ANI."""
from pathlib import Path

import pandas as pd

from config import COLUMNAS_ANI, COLUMNAS_REFERENCIAS


def cargar_referencias(ruta_csv):
    """Lee referencias.csv y comprueba que sea válido."""
    df = pd.read_csv(ruta_csv)
    if list(df.columns) != COLUMNAS_REFERENCIAS:
        raise ValueError(
            f"referencias.csv tiene columnas incorrectas.\n"
            f"Se esperaba: {COLUMNAS_REFERENCIAS}\nLlegó:       {list(df.columns)}"
        )
    repetidos = df.loc[df["id_referencia"].duplicated(), "id_referencia"].tolist()
    if repetidos:
        raise ValueError(f"Hay id_referencia repetidos: {repetidos}")
    return df


def id_desde_ruta(ruta):
    """'genomas/M01.fasta' -> 'M01'"""
    return Path(ruta).stem


def leer_ani(ruta_tsv):
    """Lee ani.tsv (5 columnas, sin encabezado). Si está vacío, devuelve una tabla vacía."""
    ruta = Path(ruta_tsv)
    if ruta.stat().st_size == 0:
        return pd.DataFrame(columns=COLUMNAS_ANI)
    df = pd.read_csv(ruta, sep="\t", header=None)
    if df.shape[1] != len(COLUMNAS_ANI):
        raise ValueError(
            f"ani.tsv debe tener {len(COLUMNAS_ANI)} columnas y tiene {df.shape[1]}"
        )
    df.columns = COLUMNAS_ANI
    df["ani"] = df["ani"].astype(float)
    df["fragmentos_mapeados"] = df["fragmentos_mapeados"].astype(int)
    df["fragmentos_totales"] = df["fragmentos_totales"].astype(int)
    return df