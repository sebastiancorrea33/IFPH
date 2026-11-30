import stat

import pytest

from modules.annotation import correr_bakta


def instalar_falso(tmp_path, monkeypatch, cuerpo):
    """Crea un 'bakta' falso en una carpeta y la pone de primera en el PATH."""
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    programa = bin_dir / "bakta"
    programa.write_text("#!/bin/sh\n" + cuerpo)
    programa.chmod(programa.stat().st_mode | stat.S_IEXEC)
    monkeypatch.setenv("PATH", str(bin_dir))


def preparar_entradas(tmp_path):
    genoma = tmp_path / "M01.fasta"
    genoma.write_text(">contig1\nACGT\n")
    base = tmp_path / "db-light"
    base.mkdir()
    return genoma, base


# El falso lee --output y --prefix, y escribe ahí una tabla.
# Usa /bin/mkdir con ruta completa porque el PATH de la prueba solo tiene el falso.
BAKTA_FALSO_OK = (
    'while [ $# -gt 0 ]; do\n'
    '  case "$1" in\n'
    '    --output) salida="$2";;\n'
    '    --prefix) prefijo="$2";;\n'
    '  esac\n'
    '  shift\n'
    'done\n'
    '/bin/mkdir -p "$salida"\n'
    'printf "#Sequence Id\\tType\\tStart\\n" > "$salida/$prefijo.tsv"\n'
)


def test_correr_bakta_escribe_la_salida(tmp_path, monkeypatch):
    instalar_falso(tmp_path, monkeypatch, BAKTA_FALSO_OK)
    genoma, base = preparar_entradas(tmp_path)
    salida = tmp_path / "anotacion"
    ruta = correr_bakta(genoma, salida, base)
    assert ruta == salida / "M01.tsv"
    assert ruta.read_text().startswith("#Sequence Id")


def test_correr_bakta_si_falla(tmp_path, monkeypatch):
    instalar_falso(tmp_path, monkeypatch, 'echo "algo salio mal" >&2\nexit 1\n')
    genoma, base = preparar_entradas(tmp_path)
    with pytest.raises(RuntimeError, match="algo salio mal"):
        correr_bakta(genoma, tmp_path / "anotacion", base)


def test_correr_bakta_no_instalado(tmp_path, monkeypatch):
    genoma, base = preparar_entradas(tmp_path)
    monkeypatch.setenv("PATH", str(tmp_path / "vacia"))  # no hay bakta
    with pytest.raises(RuntimeError, match="No se encontró Bakta"):
        correr_bakta(genoma, tmp_path / "anotacion", base)


def test_correr_bakta_sin_base_de_datos(tmp_path):
    genoma, _ = preparar_entradas(tmp_path)
    with pytest.raises(FileNotFoundError, match="base de datos"):
        correr_bakta(genoma, tmp_path / "anotacion", tmp_path / "no_existe")


def test_correr_bakta_sin_genoma(tmp_path):
    _, base = preparar_entradas(tmp_path)
    with pytest.raises(FileNotFoundError, match="genoma"):
        correr_bakta(tmp_path / "no_existe.fasta", tmp_path / "anotacion", base)
