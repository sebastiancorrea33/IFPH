"""Pruebas de las funciones de apoyo de la app para el flujo completo (src/flujo_app.py, D51)."""

import pandas as pd

from src import flujo_app


def test_agrupar_archivos_fasta_y_pares_de_lecturas():
    muestras, problemas = flujo_app.agrupar_archivos(
        ["M01.fasta", "M04_R1.fastq.gz", "M04_R2.fastq.gz", "otra muestra.fna", "notas.txt", "M09_1.fq"])
    por_id = {m["id_muestra"]: m for m in muestras}
    assert por_id["M01"]["tipo"] == "genoma"
    assert por_id["otra_muestra"]["genoma"] == "otra muestra.fna"          # el espacio no queda en el ID
    assert por_id["M04"]["lecturas_r1"] == "M04_R1.fastq.gz"
    assert por_id["M04"]["lecturas_r2"] == "M04_R2.fastq.gz"
    assert any("notas.txt" in p for p in problemas)                       # no es FASTA ni FASTQ
    assert any("M09" in p and "R2" in p for p in problemas)               # le falta su pareja


def test_agrupar_archivos_fastq_sin_pareja_son_lecturas_largas():
    muestras, problemas = flujo_app.agrupar_archivos(["M21_nanopore.fastq.gz", "M04_R1.fq", "M04_R2.fq"])
    por_id = {m["id_muestra"]: m for m in muestras}
    assert por_id["M21_nanopore"]["tipo"] == "lecturas largas"
    assert por_id["M21_nanopore"]["lecturas_largas"] == "M21_nanopore.fastq.gz"
    assert por_id["M04"]["tipo"] == "lecturas" and por_id["M04"]["lecturas_largas"] == ""
    assert problemas == []


def test_preparar_entradas_escribe_muestras_csv(tmp_path, monkeypatch):
    monkeypatch.setattr(flujo_app, "CARPETA_SUBIDAS", tmp_path)
    tabla = pd.DataFrame([{"id_muestra": "M01", "genoma": "M01.fasta", "lecturas_r1": "", "lecturas_r2": "",
                           "plataforma": "Illumina", "fecha": "2026-12-01", "hospedante_origen": "tomate", "municipio": ""}])
    controles = pd.DataFrame({"id_control": ["CTRL_POS"], "tipo": ["positivo"],
                              "especie_esperada": ["Pseudomonas syringae"], "patovar_esperado": ["pv. tomato"]})
    carpeta = flujo_app.preparar_entradas("prueba", {"M01.fasta": b">c1\nACGT\n"}, tabla, controles)
    muestras = pd.read_csv(carpeta / "muestras.csv")
    assert (carpeta / "archivos" / "M01.fasta").read_bytes() == b">c1\nACGT\n"
    assert muestras.loc[0, "genoma"].endswith("archivos/M01.fasta")
    assert (carpeta / "controles.csv").exists()


def test_leer_avance_terminado(tmp_path):
    import json
    (tmp_path / "estado.json").write_text(json.dumps({"nombre": "x", "pid": 999999999, "inicio": "hoy"}))
    (tmp_path / "ifph.log").write_text("[0] Referencias\n[1] Genomas\nApprox 5% complete\nIFPH terminó en 1 min.\n")
    avance = flujo_app.leer_avance(tmp_path)
    assert avance["estado"] == "terminado"
    assert len(avance["etapas"]) == 2
    assert "Approx" not in avance["final"]


def test_leer_avance_fallo(tmp_path):
    import json
    (tmp_path / "estado.json").write_text(json.dumps({"nombre": "x", "pid": 999999999, "inicio": "hoy"}))
    (tmp_path / "ifph.log").write_text("[0] Referencias\nTraceback ...\n")
    assert flujo_app.leer_avance(tmp_path)["estado"] == "fallo"


def test_revisar_subidos_rechaza_un_gen_y_proteinas():
    """Un gen suelto y un FASTA de proteínas no son genomas (D52)."""
    gen = ">lacZ\n" + "ATGACTATGATTACAGATTCACTGGCC" * 100 + "\n"
    proteinas = ">sp|P1|X_HUMAN\n" + "MGLEALVPLAMIVAIFLLLVDLMHRHQRW" * 100 + "\n"
    archivos = {"lacZ.fasta": gen.encode(), "humanas.fasta": proteinas.encode()}
    muestras, _ = flujo_app.agrupar_archivos(list(archivos))
    errores, _ = flujo_app.revisar_subidos(archivos, muestras)
    assert any("lacZ.fasta" in e and "no un genoma" in e for e in errores)
    assert any("humanas.fasta" in e and "proteínas" in e for e in errores)


def test_revisar_subidos_acepta_un_genoma():
    import random
    azar = random.Random(1)
    genoma = ">contig1\n" + "".join(azar.choice("ACGT") for _ in range(2_100_000)) + "\n"
    archivos = {"M01.fasta": genoma.encode()}
    muestras, _ = flujo_app.agrupar_archivos(list(archivos))
    errores, avisos = flujo_app.revisar_subidos(archivos, muestras)
    assert errores == [] and avisos == []
