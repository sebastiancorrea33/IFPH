import sys
import pytest
from modules.phylogeny import correr_gtotree

FALSO = (
    "import sys, pathlib\n"
    "a = sys.argv[1:]\n"
    "out = pathlib.Path(a[a.index('-o') + 1]); out.mkdir(parents=True)\n"
    "(out / 'Aligned_SCGs.faa').write_text('>M01\\nAAA\\n')\n"
)


def _genomas(tmp_path):
    carpeta = tmp_path / "genomas"
    carpeta.mkdir()
    (carpeta / "M01.fasta").write_text(">a\nACGT\n")
    (carpeta / "REF_Pst_01.fasta").write_text(">b\nACGT\n")
    return carpeta


def test_correr_gtotree_devuelve_el_alineamiento(tmp_path):
    carpeta = _genomas(tmp_path)
    salida = tmp_path / "gtotree"
    ruta = correr_gtotree(carpeta, salida, gtotree=[sys.executable, "-c", FALSO])
    assert ruta == salida / "Aligned_SCGs.faa" and ruta.exists()
    lista = (tmp_path / "gtotree_lista_fasta.txt").read_text().splitlines()
    assert [l.split("/")[-1] for l in lista] == ["M01.fasta", "REF_Pst_01.fasta"]


def test_correr_gtotree_sin_genomas(tmp_path):
    vacia = tmp_path / "vacia"
    vacia.mkdir()
    with pytest.raises(FileNotFoundError):
        correr_gtotree(vacia, tmp_path / "s")


def test_correr_gtotree_error_del_programa(tmp_path):
    carpeta = _genomas(tmp_path)
    with pytest.raises(RuntimeError, match="GToTree falló"):
        correr_gtotree(carpeta, tmp_path / "s",
                       gtotree=[sys.executable, "-c", "import sys; sys.exit(3)"])
