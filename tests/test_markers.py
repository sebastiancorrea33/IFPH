import stat

import pytest

from modules.markers import FORMATO_BLAST, correr_blastn


def instalar_falso(tmp_path, monkeypatch, cuerpo):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    programa = bin_dir / "blastn"
    programa.write_text("#!/bin/sh\n" + cuerpo)
    programa.chmod(programa.stat().st_mode | stat.S_IEXEC)
    monkeypatch.setenv("PATH", str(bin_dir))


def entradas(tmp_path):
    consulta = tmp_path / "marcadores.fasta"
    consulta.write_text(">gyrB\\nACGT\\n".replace("\\\\n", "\\n"))
    genoma = tmp_path / "M01.fasta"
    genoma.write_text(">contig1\\nACGT\\n".replace("\\\\n", "\\n"))
    return consulta, genoma


# El falso busca el argumento que sigue a -out y escribe ahí una fila de 8 columnas.
BLASTN_FALSO_OK = (
    'while [ $# -gt 0 ]; do\n'
    '  if [ "$1" = "-out" ]; then salida="$2"; fi\n'
    '  shift\n'
    'done\n'
    'printf "gyrB\\\\tcontig1\\\\t99.7\\\\t1380\\\\t100\\\\t0.0\\\\t2532\\\\tN/A\\\\n" > "$salida"\n'
)


def test_formato_tiene_las_ocho_columnas():
    assert FORMATO_BLAST == "6 qseqid sseqid pident length qcovs evalue bitscore sscinames"


def test_correr_blastn_escribe_ocho_columnas(tmp_path, monkeypatch):
    instalar_falso(tmp_path, monkeypatch, BLASTN_FALSO_OK)
    consulta, genoma = entradas(tmp_path)
    ruta = correr_blastn(consulta, genoma, tmp_path / "salida" / "blast.tsv")
    assert len(ruta.read_text().splitlines()[0].split("\t")) == 8


def test_correr_blastn_si_falla(tmp_path, monkeypatch):
    instalar_falso(tmp_path, monkeypatch, 'echo "algo salio mal" >&2\nexit 1\n')
    consulta, genoma = entradas(tmp_path)
    with pytest.raises(RuntimeError, match="algo salio mal"):
        correr_blastn(consulta, genoma, tmp_path / "blast.tsv")


def test_correr_blastn_no_instalado(tmp_path, monkeypatch):
    consulta, genoma = entradas(tmp_path)
    monkeypatch.setenv("PATH", str(tmp_path / "vacia"))
    with pytest.raises(RuntimeError, match="No se encontró blastn"):
        correr_blastn(consulta, genoma, tmp_path / "blast.tsv")


def test_correr_blastn_sin_archivo(tmp_path):
    with pytest.raises(FileNotFoundError):
        correr_blastn(tmp_path / "no.fasta", tmp_path / "no2.fasta", tmp_path / "blast.tsv")
