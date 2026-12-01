"""
Pruebas de la carga y la validación (Paso 3 del PLAN.md).

Cada caso de error copia la corrida de prueba a una carpeta temporal y reemplaza
un archivo por su versión con errores (ver pruebas/casos_error/README.md).

Se corren desde la raíz del proyecto con:  pytest
"""

import shutil
from pathlib import Path

import pytest

import config
from src.carga import ArchivoInvalidoError, cargar_corrida, validar_corrida

CARPETA_CASOS_ERROR = Path(__file__).parent / "casos_error"


def corrida_con_error(carpeta_temporal, archivo_con_error, archivo_a_reemplazar):
    """Copia la corrida de prueba y reemplaza un archivo por uno con errores."""
    carpeta = carpeta_temporal / "corrida"
    shutil.copytree(config.CARPETA_ENTRADA, carpeta)
    shutil.copy(CARPETA_CASOS_ERROR / archivo_con_error, carpeta / archivo_a_reemplazar)
    return carpeta


def test_corrida_prueba_es_valida():
    datos = cargar_corrida(config.CARPETA_ENTRADA)
    errores, advertencias = validar_corrida(datos)

    assert len(datos) == 7
    assert errores == []
    assert advertencias == []


def test_ani_valor_invalido(tmp_path):
    carpeta = corrida_con_error(tmp_path, "ani_valor_invalido.tsv", "ani.tsv")
    errores, advertencias = validar_corrida(cargar_corrida(carpeta))

    assert errores == [
        "ani.tsv: fila 1, la columna 'ani' vale 150.2 (debe estar entre 0 y 100)"
    ]


def test_blast_columnas_faltantes(tmp_path):
    carpeta = corrida_con_error(tmp_path, "blast_columnas_faltantes.tsv", "blast.tsv")

    with pytest.raises(ArchivoInvalidoError, match="se esperaban 8 columnas y se encontraron 5"):
        cargar_corrida(carpeta)


def test_virulencia_vacio(tmp_path):
    carpeta = corrida_con_error(tmp_path, "virulencia_vacio.tsv", "virulencia.tsv")

    with pytest.raises(ArchivoInvalidoError, match="el archivo está vacío"):
        cargar_corrida(carpeta)


def test_metadatos_id_inconsistente(tmp_path):
    carpeta = corrida_con_error(tmp_path, "metadatos_id_inconsistente.csv", "metadatos.csv")
    errores, advertencias = validar_corrida(cargar_corrida(carpeta))

    assert errores == ["metadatos.csv: la muestra M-01 no aparece en los otros archivos"]
    assert advertencias == ["metadatos.csv: plataforma no reconocida 'Ilumina'"]


def test_archivo_faltante(tmp_path):
    carpeta = tmp_path / "corrida"
    shutil.copytree(config.CARPETA_ENTRADA, carpeta)
    (carpeta / "controles.csv").unlink()

    with pytest.raises(ArchivoInvalidoError, match="controles.csv: falta este archivo en la carpeta de la corrida"):
        cargar_corrida(carpeta)
