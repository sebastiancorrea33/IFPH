import stat

import pytest

from modules.identification import correr_fastani


def instalar_falso(tmp_path, monkeypatch, cuerpo):
    """Crea un 'fastANI' falso en una carpeta y la pone de primera en el PATH."""
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    programa = bin_dir / "fastANI"
    programa.write_text("#!/bin/sh\n" + cuerpo)
    programa.chmod(programa.stat().st_mode | stat.S_IEXEC)
    monkeypatch.setenv("PATH", str(bin_dir))


def test_correr_fastani_escribe_la_salida(tmp_path, monkeypatch):
    # El falso busca el argumento que sigue a -o y escribe ahí una fila.
    instalar_falso(
        tmp_path,
        monkeypatch,
        'while [ "$1" != "-o" ]; do shift; done\n'
        'printf "genomas/M01.fasta\\treferencias/REF_Pst_01.fasta\\t100\\t2174\\t2178\\n" > "$2"\n',
    )
    corrida = tmp_path / "corrida"
    corrida.mkdir()
    ruta = correr_fastani(corrida, "genomas/M01.fasta", "lista.txt")
    assert ruta == corrida / "ani.tsv"
    assert ruta.read_text().startswith("genomas/M01.fasta\t")


def test_correr_fastani_si_falla(tmp_path, monkeypatch):
    instalar_falso(tmp_path, monkeypatch, 'echo "algo salio mal" >&2\nexit 1\n')
    corrida = tmp_path / "corrida"
    corrida.mkdir()
    with pytest.raises(RuntimeError, match="algo salio mal"):
        correr_fastani(corrida, "genomas/M01.fasta", "lista.txt")


def test_correr_fastani_no_instalado(tmp_path, monkeypatch):
    monkeypatch.setenv("PATH", str(tmp_path))  # una carpeta vacía: no hay fastANI
    with pytest.raises(RuntimeError, match="No se encontró fastANI"):
        correr_fastani(tmp_path, "genomas/M01.fasta", "lista.txt")