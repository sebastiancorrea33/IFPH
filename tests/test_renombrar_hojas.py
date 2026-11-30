from io import StringIO
from pathlib import Path

import pytest
from Bio import Phylo

from modules.phylogeny import renombrar_hojas

DATOS = Path(__file__).parent / "data"
MAPA = {
    "GCF_000006765.1": "REF_Pae_01", "GCF_000007805.1": "M01",
    "GCF_001543125.1": "REF_Pai_01", "GCF_003444685.1": "REF_Pby_01",
    "GCF_004124255.1": "REF_Pad_01", "GCF_019168305.1": "REF_Pag_01",
    "GCF_023509015.1": "REF_Pbi_01", "GCF_027988105.1": "REF_Pae_02",
    "GCF_039908605.1": "REF_Pas_01", "GCF_048654275.1": "REF_Pau_01",
    "GCF_900100795.1": "REF_Pab_01",
}


def leer(texto):
    return Phylo.read(StringIO(texto), "newick")


def test_renombra_las_once_hojas():
    original = (DATOS / "gtotree_arbol_real.treefile").read_text().strip()
    nuevo = leer(renombrar_hojas(original, MAPA))
    nombres = {hoja.name for hoja in nuevo.get_terminals()}
    assert nombres == set(MAPA.values())
    assert "M01" in nombres


def test_conserva_apoyos_y_longitudes():
    original = (DATOS / "gtotree_arbol_real.treefile").read_text().strip()
    antes, despues = leer(original), leer(renombrar_hojas(original, MAPA))
    apoyos = lambda t: sorted(n.confidence for n in t.get_nonterminals() if n.confidence is not None)
    assert apoyos(antes) == apoyos(despues) == [85, 100, 100, 100, 100, 100, 100, 100]
    assert round(antes.total_branch_length(), 6) == round(despues.total_branch_length(), 6)


def test_falta_una_hoja_en_el_mapa():
    original = (DATOS / "gtotree_arbol_real.treefile").read_text().strip()
    with pytest.raises(ValueError, match="GCF_003444685.1"):
        renombrar_hojas(original, {"GCF_000007805.1": "M01"})
