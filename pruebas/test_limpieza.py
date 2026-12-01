"""
Pruebas de la limpieza y normalización (Paso 4 del PLAN.md).

Se corren desde la raíz del proyecto con:  pytest
"""

import pandas as pd

import config
from src.carga import cargar_corrida
from src.limpieza import (
    construir_tabla_sinonimos,
    filtrar_blast,
    normalizar_blast,
    normalizar_nombre,
)


def tabla_sinonimos():
    return construir_tabla_sinonimos(pd.read_csv(config.ARCHIVO_HOSPEDANTES))


def blast_normalizado():
    blast = cargar_corrida(config.CARPETA_ENTRADA)["blast"]
    return normalizar_blast(blast, tabla_sinonimos())


def test_normalizar_quita_la_cepa():
    assert normalizar_nombre("Xanthomonas perforans str. SIM-91") == ("Xanthomonas perforans", None)


def test_normalizar_separa_el_patovar():
    assert normalizar_nombre("Pseudomonas syringae pv. tomato str. SIM-3000") == (
        "Pseudomonas syringae",
        "tomato",
    )


def test_normalizar_especie_sin_nombre():
    assert normalizar_nombre("Pseudomonas sp. SIM-X7") == ("Pseudomonas sp.", None)


def test_sinonimo_perforans():
    # Criterio del PLAN.md: "Xanthomonas perforans str. SIM-91" -> X. euvesicatoria pv. perforans
    tabla = blast_normalizado()
    fila = tabla[tabla["sscinames"] == "Xanthomonas perforans str. SIM-91"].iloc[0]

    assert fila["especie"] == "Xanthomonas euvesicatoria"
    assert fila["patovar"] == "perforans"


def test_filtro_quita_m04_con_40_de_cobertura():
    # Criterio del PLAN.md: el resultado de M04 con 40 % de cobertura queda filtrado
    filtrado = filtrar_blast(blast_normalizado())
    m04_rpob = filtrado[filtrado["qseqid"] == "M04|rpoB"]

    assert 40 not in m04_rpob["qcovs"].values
    assert len(m04_rpob) == 1  # queda solo el hit de P. putida


def test_filtro_quita_el_control_negativo():
    filtrado = filtrar_blast(blast_normalizado())

    assert "CTRL_NEG|gyrB" not in filtrado["qseqid"].values
    assert len(filtrado) == 28
