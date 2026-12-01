"""
Configuración común de las pruebas de SolanaScan.

Las pruebas usan los datos simulados de corrida_prueba, que se diseñaron con los perfiles de genes
ilustrativos. Desde el 2026-11-30 hospedantes.csv tiene perfiles calculados con PHI-base (D46),
así que aquí se cambia, solo durante las pruebas, la base de conocimiento por la simulada.
"""

import pytest

import config


@pytest.fixture(autouse=True)
def base_de_conocimiento_simulada(monkeypatch):
    monkeypatch.setattr(config, "ARCHIVO_HOSPEDANTES", config.ARCHIVO_HOSPEDANTES_SIMULADO)
