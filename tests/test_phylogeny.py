from pathlib import Path

import pytest

from modules.phylogeny import escribir_arbol, validar_newick

ARBOL = "((M01:0.002,REF_Pst_01:0.001)100:0.003,REF_Pad_01:0.150,REF_Xal_01:0.400);"
EJEMPLO = Path(__file__).resolve().parent.parent / "docs" / "ejemplo_corrida" / "arbol.nwk"


def test_escribe_el_arbol(tmp_path):
    ruta = tmp_path / "arbol.nwk"
    escribir_arbol(ARBOL, ruta)
    assert ruta.read_text().strip() == ARBOL


def test_crea_la_carpeta_si_no_existe(tmp_path):
    ruta = tmp_path / "salida" / "arbol.nwk"
    escribir_arbol(ARBOL, ruta)
    assert ruta.exists()


def test_sin_punto_y_coma(tmp_path):
    with pytest.raises(ValueError):
        escribir_arbol(ARBOL.rstrip(";"), tmp_path / "arbol.nwk")


def test_parentesis_desbalanceados(tmp_path):
    with pytest.raises(ValueError):
        escribir_arbol("((M01:0.1,REF:0.2);", tmp_path / "arbol.nwk")


def test_el_ejemplo_del_contrato_es_valido():
    assert validar_newick(EJEMPLO.read_text()).endswith(";")
