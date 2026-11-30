from pathlib import Path

import pandas as pd
import pytest
from Bio import Phylo

from config import (COLUMNAS_ANI, COLUMNAS_BLAST, COLUMNAS_CONTROLES,
                    COLUMNAS_METADATOS, COLUMNAS_REFERENCIAS, COLUMNAS_VIRULENCIA)

EJEMPLO = Path(__file__).parent.parent / "docs" / "ejemplo_corrida"


def test_ani_cinco_columnas_sin_encabezado():
    df = pd.read_csv(EJEMPLO / "ani.tsv", sep="\t", header=None)
    assert df.shape[1] == len(COLUMNAS_ANI)


def test_blast_ocho_columnas_sin_encabezado():
    df = pd.read_csv(EJEMPLO / "blast.tsv", sep="\t", header=None)
    assert df.shape[1] == len(COLUMNAS_BLAST)


def test_virulencia_tiene_encabezado():
    df = pd.read_csv(EJEMPLO / "virulencia.tsv", sep="\t")
    assert list(df.columns) == COLUMNAS_VIRULENCIA


@pytest.mark.parametrize("archivo, columnas", [
    ("referencias.csv", COLUMNAS_REFERENCIAS),
    ("controles.csv", COLUMNAS_CONTROLES),
    ("metadatos.csv", COLUMNAS_METADATOS),
])
def test_csv_con_las_columnas_del_contrato(archivo, columnas):
    df = pd.read_csv(EJEMPLO / archivo)
    assert list(df.columns) == columnas


def test_los_identificadores_coinciden_entre_archivos():
    refs = set(pd.read_csv(EJEMPLO / "referencias.csv")["id_referencia"])
    muestras = set(pd.read_csv(EJEMPLO / "metadatos.csv").iloc[:, 0])
    ani = pd.read_csv(EJEMPLO / "ani.tsv", sep="\t", header=None)
    blast = pd.read_csv(EJEMPLO / "blast.tsv", sep="\t", header=None)
    vir = pd.read_csv(EJEMPLO / "virulencia.tsv", sep="\t")
    arbol = Phylo.read(EJEMPLO / "arbol.nwk", "newick")
    hojas = {hoja.name for hoja in arbol.get_terminals()}

    assert {Path(r).stem for r in ani[1]} <= refs
    assert {Path(q).stem for q in ani[0]} <= muestras
    assert {q.split("|")[0] for q in blast[0]} <= muestras
    assert set(vir["muestra"]) <= muestras
    assert hojas <= refs | muestras