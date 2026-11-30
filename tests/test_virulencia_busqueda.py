import sys
import pandas as pd
import pytest
from modules.virulence import buscar_virulencia

COLUMNAS = ["muestra", "gen", "pct_identidad", "pct_cobertura", "producto", "base_datos"]

PROGRAMA_FALSO = r"""
import sys
a = sys.argv[1:]
filas = [
    ["q1", 100, 400, "S1", 80.0, 300, 95.0, "1e-50", 200, "A#PHI:1#GeneA#1#Pseudomonas_syringae#reduced_virulence"],
    ["q1", 150, 450, "S2", 70.0, 300, 90.0, "1e-30", 100, "B#PHI:2#GeneX#1#Pseudomonas_syringae#reduced_virulence"],
    ["q1", 1000, 1300, "S3", 50.0, 300, 80.0, "1e-10", 90, "C #PHI:3#GeneB#2#Xanthomonas_oryzae#loss_of_pathogenicity__reduced_virulence"],
    ["q1", 2000, 2300, "S4", 30.0, 300, 80.0, "1e-5", 50, "D#PHI:4#GeneC#3#Xanthomonas_citri#unaffected_pathogenicity"],
]
with open(a[a.index("-o") + 1], "w") as f:
    for fila in filas:
        f.write("\t".join(str(x) for x in fila) + "\n")
"""


def _preparar(tmp_path):
    script = tmp_path / "falso.py"
    script.write_text(PROGRAMA_FALSO)
    genoma = tmp_path / "g.fasta"
    genoma.write_text(">a\nACGT\n")
    return [sys.executable, str(script)], genoma


def test_une_regiones_filtra_y_escribe(tmp_path):
    programa, genoma = _preparar(tmp_path)
    salida = tmp_path / "virulencia.tsv"
    buscar_virulencia(genoma, "db", "M01", salida, diamond=programa)
    t = pd.read_csv(salida, sep="\t")
    assert list(t.columns) == COLUMNAS
    assert list(t["gen"]) == ["GeneA", "GeneB"]
    assert t["pct_identidad"].iloc[0] == 80.0
    assert t["producto"].iloc[1] == "loss_of_pathogenicity; reduced_virulence"
    assert (t["muestra"] == "M01").all()
    assert (t["base_datos"] == "PHI-base 4.19").all()


def test_sin_coincidencias_deja_solo_encabezado(tmp_path):
    genoma = tmp_path / "g.fasta"
    genoma.write_text(">a\nACGT\n")
    vacio = [sys.executable, "-c",
             "import sys; a = sys.argv; open(a[a.index('-o') + 1], 'w').close()"]
    salida = tmp_path / "virulencia.tsv"
    buscar_virulencia(genoma, "db", "M01", salida, diamond=vacio)
    t = pd.read_csv(salida, sep="\t")
    assert list(t.columns) == COLUMNAS and len(t) == 0


def test_diamond_falla(tmp_path):
    genoma = tmp_path / "g.fasta"
    genoma.write_text(">a\nACGT\n")
    with pytest.raises(RuntimeError, match="DIAMOND falló"):
        buscar_virulencia(genoma, "db", "M01", tmp_path / "v.tsv",
                          diamond=[sys.executable, "-c", "import sys; sys.exit(2)"])


def test_sin_genoma(tmp_path):
    with pytest.raises(FileNotFoundError):
        buscar_virulencia(tmp_path / "no_existe.fasta", "db", "M01", tmp_path / "v.tsv")
