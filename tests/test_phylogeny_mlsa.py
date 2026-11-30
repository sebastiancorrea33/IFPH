import stat

import pytest

from config import EJECUTABLE_IQTREE
from modules.phylogeny import (concatenar_alineamientos, correr_iqtree,
                               correr_mafft, escribir_fasta, leer_fasta)


def instalar_falso(tmp_path, monkeypatch, nombre, cuerpo):
    """Crea un programa falso y deja solo su carpeta en el PATH."""
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir(exist_ok=True)
    programa = bin_dir / nombre
    programa.write_text("#!/bin/sh\n" + cuerpo)
    programa.chmod(programa.stat().st_mode | stat.S_IEXEC)
    monkeypatch.setenv("PATH", str(bin_dir))


def test_concatenar_une_los_genes():
    gyrB = {"M01": "AC-T", "REF": "ACGT"}
    rpoD = {"M01": "GG", "REF": "GA"}
    assert concatenar_alineamientos([gyrB, rpoD]) == {"M01": "AC-TGG", "REF": "ACGTGA"}


def test_concatenar_muestras_distintas():
    with pytest.raises(ValueError, match="mismas muestras"):
        concatenar_alineamientos([{"M01": "AC"}, {"REF": "AC"}])


def test_concatenar_longitudes_distintas():
    with pytest.raises(ValueError, match="distinta longitud"):
        concatenar_alineamientos([{"M01": "AC", "REF": "ACG"}])


def test_concatenar_sin_alineamientos():
    with pytest.raises(ValueError):
        concatenar_alineamientos([])


def test_fasta_ida_y_vuelta(tmp_path):
    datos = {"M01": "ACGT", "REF_Pst_01": "ACGA"}
    ruta = escribir_fasta(datos, tmp_path / "salida" / "genes.fasta")
    assert leer_fasta(ruta) == datos


def test_correr_mafft_guarda_la_salida(tmp_path, monkeypatch):
    instalar_falso(tmp_path, monkeypatch, "mafft", 'printf ">M01\\nAC-T\\n"\n')
    entrada = tmp_path / "gen.fasta"
    entrada.write_text(">M01\nACT\n")
    salida = correr_mafft(entrada, tmp_path / "aln" / "gen.aln")
    assert salida.read_text().startswith(">M01")


def test_correr_mafft_si_falla(tmp_path, monkeypatch):
    instalar_falso(tmp_path, monkeypatch, "mafft", 'echo "algo salio mal" >&2\nexit 1\n')
    entrada = tmp_path / "gen.fasta"
    entrada.write_text(">M01\nACT\n")
    with pytest.raises(RuntimeError, match="algo salio mal"):
        correr_mafft(entrada, tmp_path / "gen.aln")


def test_correr_mafft_no_instalado(tmp_path, monkeypatch):
    entrada = tmp_path / "gen.fasta"
    entrada.write_text(">M01\nACT\n")
    monkeypatch.setenv("PATH", str(tmp_path / "vacia"))
    with pytest.raises(RuntimeError, match="No se encontró MAFFT"):
        correr_mafft(entrada, tmp_path / "gen.aln")


def test_correr_mafft_sin_archivo(tmp_path):
    with pytest.raises(FileNotFoundError):
        correr_mafft(tmp_path / "no_existe.fasta", tmp_path / "gen.aln")


# El falso busca el argumento que sigue a --prefix y escribe ahí prefijo.treefile.
IQTREE_FALSO_OK = (
    'while [ $# -gt 0 ]; do\n'
    '  if [ "$1" = "--prefix" ]; then prefijo="$2"; fi\n'
    '  shift\n'
    'done\n'
    'echo "(A:0.1,B:0.2);" > "$prefijo.treefile"\n'
)


def test_correr_iqtree_devuelve_el_treefile(tmp_path, monkeypatch):
    instalar_falso(tmp_path, monkeypatch, EJECUTABLE_IQTREE, IQTREE_FALSO_OK)
    aln = tmp_path / "concatenado.aln"
    aln.write_text(">A\nACGT\n>B\nACGA\n")
    ruta = correr_iqtree(aln, tmp_path / "mlsa")
    assert ruta == tmp_path / "mlsa.treefile"
    assert ruta.read_text().startswith("(A")


def test_correr_iqtree_si_falla(tmp_path, monkeypatch):
    instalar_falso(tmp_path, monkeypatch, EJECUTABLE_IQTREE, 'echo "algo salio mal" >&2\nexit 1\n')
    aln = tmp_path / "concatenado.aln"
    aln.write_text(">A\nACGT\n")
    with pytest.raises(RuntimeError, match="algo salio mal"):
        correr_iqtree(aln, tmp_path / "mlsa")


def test_correr_iqtree_no_instalado(tmp_path, monkeypatch):
    aln = tmp_path / "concatenado.aln"
    aln.write_text(">A\nACGT\n")
    monkeypatch.setenv("PATH", str(tmp_path / "vacia"))
    with pytest.raises(RuntimeError, match=f"No se encontró {EJECUTABLE_IQTREE}"):
        correr_iqtree(aln, tmp_path / "mlsa")


IQTREE_QUE_ANOTA = (
    'echo "$*" > "${0%/*}/argumentos.txt"\n'
    'while [ "$1" != "--prefix" ]; do shift; done\n'
    'printf "(A:1,B:1);\\n" > "$2.treefile"\n'
)


def argumentos_usados(tmp_path):
    return (tmp_path / "bin" / "argumentos.txt").read_text().split()


def test_correr_iqtree_pide_modelo_y_bootstrap(tmp_path, monkeypatch):
    instalar_falso(tmp_path, monkeypatch, EJECUTABLE_IQTREE, IQTREE_QUE_ANOTA)
    aln = tmp_path / "a.fasta"
    aln.write_text(">A\nAC\n>B\nAC\n")
    correr_iqtree(aln, tmp_path / "arbol", modelo="MFP", bootstrap=1000)
    args = argumentos_usados(tmp_path)
    assert args[args.index("-m") + 1] == "MFP"
    assert args[args.index("-B") + 1] == "1000"


def test_correr_iqtree_sin_modelo_ni_bootstrap_por_defecto(tmp_path, monkeypatch):
    instalar_falso(tmp_path, monkeypatch, EJECUTABLE_IQTREE, IQTREE_QUE_ANOTA)
    aln = tmp_path / "a.fasta"
    aln.write_text(">A\nAC\n>B\nAC\n")
    correr_iqtree(aln, tmp_path / "arbol")
    args = argumentos_usados(tmp_path)
    assert "-m" not in args
    assert "-B" not in args
