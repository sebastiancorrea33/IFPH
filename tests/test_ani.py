from pathlib import Path

import pytest

from config import COLUMNAS_ANI
from modules.identification import id_desde_ruta, leer_ani

DATOS = Path(__file__).parent / "data"


def test_id_desde_ruta():
    assert id_desde_ruta("genomas/M01.fasta") == "M01"
    assert id_desde_ruta("referencias/REF_Xeu_02.fasta") == "REF_Xeu_02"


def test_leer_ani_dos_filas(tmp_path):
    ruta = tmp_path / "ani.tsv"
    ruta.write_text(
        "genomas/M01.fasta\treferencias/REF_Xeu_02.fasta\t98.9412\t1598\t1652\n"
        "genomas/M01.fasta\treferencias/REF_Xve_01.fasta\t93.1\t1300\t1652\n"
    )
    df = leer_ani(ruta)
    assert df.shape == (2, 5)
    assert list(df.columns) == COLUMNAS_ANI
    assert df.loc[0, "ani"] == pytest.approx(98.9412)
    assert df.loc[0, "fragmentos_mapeados"] == 1598


def test_leer_ani_archivo_vacio(tmp_path):
    ruta = tmp_path / "ani.tsv"
    ruta.write_text("")
    df = leer_ani(ruta)
    assert df.empty
    assert list(df.columns) == COLUMNAS_ANI


def test_leer_ani_columnas_incorrectas(tmp_path):
    ruta = tmp_path / "ani.tsv"
    ruta.write_text("M01\tREF_Xeu_02\t98.9\n")
    with pytest.raises(ValueError):
        leer_ani(ruta)


def test_leer_salida_real_de_fastani():
    df = leer_ani(DATOS / "fastani_real.tsv")
    assert df.shape == (1, 5)
    assert id_desde_ruta(df.loc[0, "query"]) == "M01"
    assert id_desde_ruta(df.loc[0, "referencia"]) == "REF_Pst_01"
    assert df["ani"].dtype == float
    assert df.loc[0, "ani"] == 100.0


def test_leer_salida_real_vacia():
    df = leer_ani(DATOS / "fastani_vacio.tsv")
    assert df.empty