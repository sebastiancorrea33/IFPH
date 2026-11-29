import pandas as pd
import pytest

from config import COLUMNAS_ANI, COLUMNAS_REFERENCIAS
from modules.output_writer import escribir_tabla


def tabla_ani_valida():
    return pd.DataFrame([["M01", "REF_Xeu_02", 98.9, 1598, 1652]], columns=COLUMNAS_ANI)


def test_guarda_y_relee_cinco_columnas(tmp_path):
    ruta = tmp_path / "ani.tsv"
    escribir_tabla(tabla_ani_valida(), COLUMNAS_ANI, ruta)
    leido = pd.read_csv(ruta, sep="\t", header=None)
    assert leido.shape == (1, 5)
    assert leido.iloc[0, 0] == "M01"


def test_falta_una_columna(tmp_path):
    df = tabla_ani_valida().drop(columns=["ani"])
    with pytest.raises(ValueError):
        escribir_tabla(df, COLUMNAS_ANI, tmp_path / "ani.tsv")


def test_orden_distinto(tmp_path):
    df = tabla_ani_valida()[list(reversed(COLUMNAS_ANI))]
    with pytest.raises(ValueError):
        escribir_tabla(df, COLUMNAS_ANI, tmp_path / "ani.tsv")


def test_con_encabezado(tmp_path):
    ruta = tmp_path / "referencias.csv"
    df = pd.DataFrame([["REF_Xeu_02", "Xanthomonas euvesicatoria", None]],
                      columns=COLUMNAS_REFERENCIAS)
    escribir_tabla(df, COLUMNAS_REFERENCIAS, ruta, sep=",", encabezado=True)
    primera_linea = ruta.read_text().splitlines()[0]
    assert primera_linea == "id_referencia,especie,patovar"