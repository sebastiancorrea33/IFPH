from pathlib import Path

import pandas as pd

from config import COLUMNAS_ANI
from modules.identification import elegir_referencias_cercanas, leer_ani

DATOS = Path(__file__).parent / "data"


def tabla(filas):
    return pd.DataFrame(filas, columns=COLUMNAS_ANI)


def test_ordena_por_ani_y_limita():
    df = tabla([
        ["genomas/M01.fasta", "referencias/REF_C.fasta", 93.0, 1300, 1652],
        ["genomas/M01.fasta", "referencias/REF_A.fasta", 98.9, 1598, 1652],
        ["genomas/M01.fasta", "referencias/REF_B.fasta", 96.2, 1500, 1652],
    ])
    assert elegir_referencias_cercanas(df, "M01", n=2) == ["REF_A", "REF_B"]


def test_solo_la_muestra_pedida():
    df = tabla([
        ["genomas/M01.fasta", "referencias/REF_A.fasta", 98.0, 1500, 1652],
        ["genomas/M02.fasta", "referencias/REF_B.fasta", 99.0, 1600, 1652],
    ])
    assert elegir_referencias_cercanas(df, "M01") == ["REF_A"]


def test_empate_es_reproducible():
    # Mismo ANI: gana el que tiene más fragmentos; si también empatan, el nombre.
    df = tabla([
        ["genomas/M01.fasta", "referencias/REF_Z.fasta", 97.0, 1500, 1652],
        ["genomas/M01.fasta", "referencias/REF_B.fasta", 97.0, 1500, 1652],
        ["genomas/M01.fasta", "referencias/REF_Y.fasta", 97.0, 1550, 1652],
    ])
    assert elegir_referencias_cercanas(df, "M01") == ["REF_Y", "REF_B", "REF_Z"]


def test_sin_coincidencias_da_lista_vacia():
    df = leer_ani(DATOS / "fastani_vacio.tsv")
    assert elegir_referencias_cercanas(df, "M01") == []


def test_con_la_salida_real_de_fastani():
    df = leer_ani(DATOS / "fastani_real.tsv")
    assert elegir_referencias_cercanas(df, "M01") == ["REF_Pst_01"]