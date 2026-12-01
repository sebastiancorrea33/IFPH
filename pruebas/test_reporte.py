"""
Pruebas del reporte por muestra (Paso 12 del PLAN.md).

Se corren desde la raíz del proyecto con:  pytest
"""

import json

import pandas as pd

import config
from src.carga import cargar_corrida
from src.reporte import armar_reporte, calcular_resultados, guardar_reporte


def preparar():
    datos = cargar_corrida(config.CARPETA_ENTRADA)
    hospedantes = pd.read_csv(config.ARCHIVO_HOSPEDANTES)
    return datos, hospedantes, calcular_resultados(datos, hospedantes)


def test_reporte_m01():
    datos, hospedantes, resultados = preparar()
    reporte = armar_reporte("M01", resultados, hospedantes, datos["metadatos"])

    assert reporte["identificacion"]["especie"] == "Xanthomonas euvesicatoria"
    assert reporte["identificacion"]["confianza"] == "alta"
    assert reporte["virulencia"]["patovar"] == "perforans"
    assert reporte["conocimiento"]["enfermedad"] == "Mancha bacteriana"
    assert reporte["metadatos"]["municipio"] == "Rionegro"
    assert reporte["corrida"]["estado"] == "válida"


def test_reporte_m04_advierte_especie_y_hospedante():
    datos, hospedantes, resultados = preparar()
    reporte = armar_reporte("M04", resultados, hospedantes, datos["metadatos"])

    assert reporte["identificacion"]["especie"] is None
    assert reporte["conocimiento"] is None
    assert any("papa" in aviso for aviso in reporte["advertencias"])


def test_guardar_reporte_crea_json_html_y_arbol(tmp_path):
    datos, hospedantes, resultados = preparar()
    reporte = armar_reporte("M01", resultados, hospedantes, datos["metadatos"])

    guardar_reporte(reporte, tmp_path, arbol=datos["arbol"])

    # El JSON se puede volver a leer y trae los mismos datos.
    with open(tmp_path / "reporte.json", encoding="utf-8") as archivo:
        leido = json.load(archivo)
    assert leido["virulencia"]["patovar"] == "perforans"

    html = (tmp_path / "reporte.html").read_text(encoding="utf-8")
    assert "Muestra M01" in html
    assert "<em>Xanthomonas euvesicatoria</em>" in html
    assert "perforans" in html
    assert (tmp_path / "arbol.png").exists()
