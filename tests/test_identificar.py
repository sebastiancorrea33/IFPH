import stat

import pytest

from modules.identification import identificar


def instalar_falso(tmp_path, monkeypatch, cuerpo):
    """Crea un 'fastANI' falso y lo pone de primero en el PATH."""
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    programa = bin_dir / "fastANI"
    programa.write_text("#!/bin/sh\n" + cuerpo)
    programa.chmod(programa.stat().st_mode | stat.S_IEXEC)
    monkeypatch.setenv("PATH", str(bin_dir))


def falso_que_escribe(linea):
    """Un fastANI falso que escribe `linea` en el archivo que sigue a -o."""
    return (
        'while [ "$1" != "-o" ]; do shift; done\n'
        f"printf '{linea}\\n' > \"$2\"\n"
    )


def preparar_corrida(tmp_path, con_muestra=True):
    corrida = tmp_path / "corrida"
    (corrida / "genomas").mkdir(parents=True)
    (corrida / "referencias").mkdir()
    if con_muestra:
        (corrida / "genomas" / "M01.fasta").write_text(">x\nACGT\n")
    for ref in ["REF_Pst_01", "REF_Xal_01"]:
        (corrida / "referencias" / f"{ref}.fasta").write_text(">x\nACGT\n")
    csv = tmp_path / "referencias.csv"
    csv.write_text(
        "id_referencia,especie,patovar\n"
        "REF_Pst_01,Pseudomonas syringae,pv. tomato\n"
        "REF_Xal_01,Xanthomonas albilineans,\n"
    )
    return corrida, csv


def test_identificar_de_principio_a_fin(tmp_path, monkeypatch):
    corrida, csv = preparar_corrida(tmp_path)
    instalar_falso(
        tmp_path, monkeypatch,
        falso_que_escribe(r"genomas/M01.fasta\treferencias/REF_Pst_01.fasta\t100\t2174\t2178"),
    )
    resultado = identificar(corrida, "M01", csv)
    assert resultado["ani"] == corrida / "ani.tsv"
    assert resultado["ani"].read_text().startswith("genomas/M01.fasta\t")
    assert resultado["referencias_cercanas"] == ["REF_Pst_01"]
    assert (corrida / "lista_referencias.txt").exists()


def test_identificar_sin_coincidencias(tmp_path, monkeypatch):
    corrida, csv = preparar_corrida(tmp_path)
    instalar_falso(
        tmp_path, monkeypatch,
        'while [ "$1" != "-o" ]; do shift; done\n: > "$2"\n',
    )
    resultado = identificar(corrida, "M01", csv)
    assert resultado["referencias_cercanas"] == []


def test_identificar_sin_el_genoma_de_la_muestra(tmp_path):
    corrida, csv = preparar_corrida(tmp_path, con_muestra=False)
    with pytest.raises(FileNotFoundError, match="M01"):
        identificar(corrida, "M01", csv)


def test_identificar_con_referencia_que_no_esta_en_el_csv(tmp_path, monkeypatch):
    corrida, csv = preparar_corrida(tmp_path)
    instalar_falso(
        tmp_path, monkeypatch,
        falso_que_escribe(r"genomas/M01.fasta\treferencias/REF_Zzz_09.fasta\t99\t2000\t2178"),
    )
    with pytest.raises(ValueError, match="REF_Zzz_09"):
        identificar(corrida, "M01", csv)