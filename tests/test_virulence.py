import pandas as pd
import pytest

from config import COLUMNAS_VIRULENCIA
from modules.virulence import escribir_virulencia


def hallazgos_validos():
    return [
        ["M01", "avrPto", 99.2, 100, "efector tipo III", "PHI-base"],
        ["M01", "hrcC", None, 100, "componente del sistema de secrecion tipo III", "TXSScan"],
    ]


def test_escribe_con_encabezado_y_tabulador(tmp_path):
    ruta = tmp_path / "virulencia.tsv"
    escribir_virulencia(hallazgos_validos(), ruta)
    primera_linea = ruta.read_text().splitlines()[0]
    assert primera_linea == "\t".join(COLUMNAS_VIRULENCIA)


def test_se_puede_releer_con_pandas(tmp_path):
    ruta = tmp_path / "virulencia.tsv"
    escribir_virulencia(hallazgos_validos(), ruta)
    leido = pd.read_csv(ruta, sep="\t")
    assert list(leido.columns) == COLUMNAS_VIRULENCIA
    assert leido.shape == (2, 6)


def test_valor_ausente_queda_vacio(tmp_path):
    ruta = tmp_path / "virulencia.tsv"
    escribir_virulencia(hallazgos_validos(), ruta)
    leido = pd.read_csv(ruta, sep="\t")
    assert pd.isna(leido.loc[1, "pct_identidad"])


def test_fila_con_columnas_de_menos(tmp_path):
    with pytest.raises(ValueError):
        escribir_virulencia([["M01", "avrPto", 99.2]], tmp_path / "virulencia.tsv")
