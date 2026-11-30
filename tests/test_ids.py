from pathlib import Path

import pandas as pd
import pytest

from config import COLUMNAS_REFERENCIAS
from modules.identification import comprobar_ids_ani, leer_ani

DATOS = Path(__file__).parent / "data"


def referencias(ids):
    return pd.DataFrame([[i, "Especie x", None] for i in ids], columns=COLUMNAS_REFERENCIAS)


def test_ids_coinciden():
    df_ani = leer_ani(DATOS / "fastani_real.tsv")
    comprobar_ids_ani(df_ani, referencias(["REF_Pst_01", "REF_Xal_01"]), ["M01"])


def test_referencia_desconocida():
    df_ani = leer_ani(DATOS / "fastani_real.tsv")
    with pytest.raises(ValueError, match="REF_Pst_01"):
        comprobar_ids_ani(df_ani, referencias(["REF_Xal_01"]), ["M01"])


def test_muestra_desconocida():
    df_ani = leer_ani(DATOS / "fastani_real.tsv")
    with pytest.raises(ValueError, match="M01"):
        comprobar_ids_ani(df_ani, referencias(["REF_Pst_01"]), ["M02"])


def test_ani_vacio_no_da_error(tmp_path):
    vacio = tmp_path / "ani.tsv"
    vacio.write_text("")
    comprobar_ids_ani(leer_ani(vacio), referencias(["REF_Pst_01"]), ["M01"])