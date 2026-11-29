"""Identificación de especie por ANI."""
import pandas as pd

from config import COLUMNAS_REFERENCIAS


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