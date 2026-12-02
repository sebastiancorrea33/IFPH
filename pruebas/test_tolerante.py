"""
Pruebas del modo tolerante (alternativas A + B): el programa sigue con lo que haya.

A: un archivo que falta, está vacío o no tiene las columnas acordadas -> esa evidencia queda "sin datos".
B: una fila con un valor imposible -> se descarta solo esa fila.
Se corren desde la raíz del proyecto con:  pytest
"""

import shutil
from pathlib import Path

import pandas as pd

import config
from src.carga import cargar_corrida_con_problemas, depurar_corrida
from src.reporte import armar_reporte, calcular_resultados

CASOS = Path(__file__).parent / "casos_error"


def corrida(tmp_path, reemplazar=None, borrar=None):
    """Copia la corrida de prueba; reemplaza o borra un archivo. Devuelve (datos, resultados)."""
    carpeta = tmp_path / "corrida"
    shutil.copytree(config.CARPETA_ENTRADA, carpeta)
    if reemplazar:
        origen, destino = reemplazar
        shutil.copy(CASOS / origen, carpeta / destino)
    if borrar:
        (carpeta / borrar).unlink()

    datos, problemas = cargar_corrida_con_problemas(carpeta)
    datos, avisos = depurar_corrida(datos)
    hospedantes = pd.read_csv(config.ARCHIVO_HOSPEDANTES)
    return datos, hospedantes, calcular_resultados(datos, hospedantes, problemas, avisos)


def confianza(resultados, muestra):
    tabla = resultados["identificacion"].set_index("muestra")
    return tabla.loc[muestra, "especie_final"], tabla.loc[muestra, "confianza"]


def test_sin_controles_la_corrida_queda_no_evaluada(tmp_path):
    _, _, resultados = corrida(tmp_path, borrar="controles.csv")

    assert resultados["estado_corrida"] == "no evaluada"
    assert confianza(resultados, "M01") == ("Xanthomonas euvesicatoria", "alta")
    assert any("controles.csv" in m for m in resultados["datos_incompletos"])


def test_sin_virulencia_sigue_y_no_hay_patovar(tmp_path):
    datos, hospedantes, resultados = corrida(tmp_path, reemplazar=("virulencia_vacio.tsv", "virulencia.tsv"))

    assert resultados["estado_corrida"] == "válida"   # al control no se le pide patovar
    assert confianza(resultados, "M01") == ("Xanthomonas euvesicatoria", "alta")
    reporte = armar_reporte("M01", resultados, hospedantes, datos["metadatos"])
    assert reporte["virulencia"]["patovar"] is None
    assert any("No hay datos de virulencia" in a for a in reporte["advertencias"])
    assert reporte["datos_incompletos"]


def test_blast_malo_baja_la_confianza_a_media(tmp_path):
    _, _, resultados = corrida(tmp_path, reemplazar=("blast_columnas_faltantes.tsv", "blast.tsv"))

    assert confianza(resultados, "M01") == ("Xanthomonas euvesicatoria", "media")
    assert confianza(resultados, "M02") == ("Pseudomonas syringae", "media")
    assert resultados["estado_corrida"] == "válida"   # al control no se le exige alta


def test_ani_imposible_descarta_solo_esa_fila(tmp_path):
    datos, _, resultados = corrida(tmp_path, reemplazar=("ani_valor_invalido.tsv", "ani.tsv"))

    assert len(datos["ani"]) == 1                      # el archivo tenía 2 filas; se descartó la de 150.2
    assert any("se descartó la fila 1" in m for m in resultados["datos_incompletos"])
    assert "M01" not in set(resultados["ani"]["muestra"])


def test_id_inconsistente_ignora_esa_fila_y_reporta_la_muestra(tmp_path):
    datos, hospedantes, resultados = corrida(
        tmp_path, reemplazar=("metadatos_id_inconsistente.csv", "metadatos.csv"))

    assert "M-01" not in resultados["muestras"]
    assert "M01" in resultados["muestras"]             # sale igual, aunque sin datos de origen
    reporte = armar_reporte("M01", resultados, hospedantes, datos["metadatos"])
    assert reporte["metadatos"] is None
    assert confianza(resultados, "M01") == ("Xanthomonas euvesicatoria", "alta")


def test_sin_referencias_solo_quedan_los_genes(tmp_path):
    _, _, resultados = corrida(tmp_path, borrar="referencias.csv")

    assert resultados["ani"].empty
    # Con una sola evidencia (los genes) la confianza es baja y, por la regla de D23, no se asigna especie.
    assert confianza(resultados, "M01") == (None, "baja")
    genes = resultados["genes"].set_index("muestra")
    assert genes.loc["M01", "especie_genes"] == "Xanthomonas euvesicatoria"  # los genes sí la muestran
    assert any("Sin referencias.csv" in m for m in resultados["datos_incompletos"])


def test_valor_no_numerico_se_descarta(tmp_path):
    carpeta = tmp_path / "corrida"
    shutil.copytree(config.CARPETA_ENTRADA, carpeta)
    texto = (carpeta / "virulencia.tsv").read_text(encoding="utf-8").replace("99.10", "abc", 1)
    (carpeta / "virulencia.tsv").write_text(texto, encoding="utf-8")

    filas_originales = len((config.CARPETA_ENTRADA / "virulencia.tsv").read_text(encoding="utf-8").splitlines()) - 1
    datos, _ = cargar_corrida_con_problemas(carpeta)
    datos, avisos = depurar_corrida(datos)

    assert len(datos["virulencia"]) == filas_originales - 1      # solo se descarta la fila dañada
    assert any("'pct_identidad' vale abc" in a for a in avisos)
