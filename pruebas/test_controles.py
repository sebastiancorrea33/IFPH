"""
Pruebas de la evaluación de controles (Paso 9 del PLAN.md).

Se corren desde la raíz del proyecto con:  pytest
"""

import pandas as pd

import config
from src.carga import cargar_corrida
from src.controles import evaluar_controles
from src.filogenia import filogenia_por_muestra
from src.identificacion import especie_por_ani, especie_por_genes, identificar_muestras
from src.limpieza import construir_tabla_sinonimos, filtrar_blast, normalizar_blast


def datos_y_resultados():
    datos = cargar_corrida(config.CARPETA_ENTRADA)
    sinonimos = construir_tabla_sinonimos(pd.read_csv(config.ARCHIVO_HOSPEDANTES))
    ids = list(datos["controles"]["id_control"])
    resultados = identificar_muestras(
        especie_por_ani(datos["ani"], datos["referencias"]),
        especie_por_genes(filtrar_blast(normalizar_blast(datos["blast"], sinonimos))),
        filogenia_por_muestra(datos["arbol"], datos["referencias"], ids),
        ids,
    )
    return datos, resultados


def test_corrida_de_prueba_es_valida():
    # "Estado esperado de la corrida: válida" (RESULTADOS_ESPERADOS.md)
    datos, resultados = datos_y_resultados()
    estado, motivos = evaluar_controles(datos["controles"], resultados)

    assert estado == "válida"
    assert len(motivos) == 2


def test_cambiar_especie_esperada_del_positivo_da_no_confiable():
    # Criterio del PLAN.md
    datos, resultados = datos_y_resultados()
    controles = datos["controles"].copy()
    controles.loc[controles["id_control"] == "CTRL_POS", "especie_esperada"] = "Pseudomonas syringae"

    estado, motivos = evaluar_controles(controles, resultados)

    assert estado == "no confiable"
    assert "se esperaba Pseudomonas syringae y se obtuvo Xanthomonas euvesicatoria" in motivos[0]


def test_negativo_con_especie_da_no_confiable():
    datos, resultados = datos_y_resultados()
    resultados = resultados.copy()
    resultados.loc[resultados["muestra"] == "CTRL_NEG", "especie_final"] = "Bacillus subtilis"

    estado, motivos = evaluar_controles(datos["controles"], resultados)

    assert estado == "no confiable"
    assert "CTRL_NEG (negativo): se identificó Bacillus subtilis" in motivos[1]


def test_positivo_sin_resultados_da_no_confiable():
    datos, resultados = datos_y_resultados()
    sin_positivo = resultados[resultados["muestra"] != "CTRL_POS"]

    estado, motivos = evaluar_controles(datos["controles"], sin_positivo)

    assert estado == "no confiable"
    assert "no hay resultados" in motivos[0]
