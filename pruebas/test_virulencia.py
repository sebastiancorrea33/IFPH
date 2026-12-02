"""
Pruebas de virulencia y patovar (Paso 10 del PLAN.md).

Los valores esperados salen de la columna "Patovar esperado" de pruebas/RESULTADOS_ESPERADOS.md.
Se corren desde la raíz del proyecto con:  pytest
"""

import pandas as pd

import config
from src.carga import cargar_corrida
from src.controles import evaluar_controles
from src.filogenia import filogenia_por_muestra
from src.identificacion import especie_por_ani, especie_por_genes, identificar_muestras
from src.limpieza import construir_tabla_sinonimos, filtrar_blast, normalizar_blast
from src.virulencia import (
    dibujar_mapa_de_calor,
    filtrar_virulencia,
    jaccard,
    matriz_presencia_ausencia,
    patovar_por_muestra,
)

IDS = ["M01", "M02", "M03", "M04", "CTRL_POS", "CTRL_NEG"]


def datos_e_identificacion():
    datos = cargar_corrida(config.CARPETA_ENTRADA)
    hospedantes = pd.read_csv(config.ARCHIVO_HOSPEDANTES)
    identificacion = identificar_muestras(
        especie_por_ani(datos["ani"], datos["referencias"]),
        especie_por_genes(filtrar_blast(normalizar_blast(datos["blast"], construir_tabla_sinonimos(hospedantes)))),
        filogenia_por_muestra(datos["arbol"], datos["referencias"], IDS),
        IDS,
    )
    return datos, hospedantes, identificacion


def resultado_patovar():
    datos, hospedantes, identificacion = datos_e_identificacion()
    return patovar_por_muestra(datos["virulencia"], hospedantes, identificacion).set_index("muestra")


def test_jaccard_ejemplo_del_flujo():
    # Ejemplo de docs/flujo_programacion.md: 3 / 4 = 0.75
    assert jaccard({"hrpG", "hrpX", "avrBs2"}, {"hrpG", "hrpX", "avrBs2", "xopQ"}) == 0.75


def test_jaccard_conjuntos_vacios():
    assert jaccard(set(), set()) == 0.0


def test_matriz_sin_xoc_4190_de_m03():
    # Xoc_4190 de M03 tiene 42 % de cobertura: se filtra y no debe aparecer
    datos = cargar_corrida(config.CARPETA_ENTRADA)
    matriz = matriz_presencia_ausencia(filtrar_virulencia(datos["virulencia"]))

    assert "Xoc_4190" not in matriz.columns
    assert matriz.loc["M01", "Eadm"] == 1
    assert matriz.loc["M01", "Cor"] == 0


def test_patovar_coincide_con_lo_esperado():
    tabla = resultado_patovar()

    assert tabla.loc["M01", "patovar"] == "perforans"
    assert tabla.loc["M01", "jaccard"] == 1.0
    assert tabla.loc["M02", "patovar"] == "tomato"
    assert tabla.loc["M02", "jaccard"] == 1.0
    assert tabla.loc["CTRL_POS", "patovar"] == "euvesicatoria"


def test_m03_perfil_de_especie_sin_xoc_4190():
    tabla = resultado_patovar()

    assert tabla.loc["M03", "patovar"] is None
    assert tabla.loc["M03", "jaccard"] == 0.8          # 4 de los 5 genes del perfil de X. vesicatoria
    assert tabla.loc["M03", "genes_faltantes"] == "xoc_4190"
    assert tabla.loc["M03", "patovar_determinado"]


def test_m04_patovar_no_determinado():
    tabla = resultado_patovar()

    assert tabla.loc["M04", "jaccard"] == 0.5
    assert not tabla.loc["M04", "patovar_determinado"]


def test_control_positivo_con_patovar_equivocado_da_no_confiable():
    datos, hospedantes, identificacion = datos_e_identificacion()
    patovares = patovar_por_muestra(datos["virulencia"], hospedantes, identificacion)
    con_patovar = identificacion.merge(patovares[["muestra", "patovar"]], on="muestra")

    estado, _ = evaluar_controles(datos["controles"], con_patovar)
    assert estado == "válida"

    controles = datos["controles"].copy()
    controles.loc[controles["id_control"] == "CTRL_POS", "patovar_esperado"] = "perforans"
    estado, motivos = evaluar_controles(controles, con_patovar)
    assert estado == "no confiable"
    assert "el patovar fue euvesicatoria y se esperaba perforans" in motivos[0]


def test_mapa_de_calor_crea_la_figura(tmp_path):
    datos = cargar_corrida(config.CARPETA_ENTRADA)
    ruta = tmp_path / "mapa.png"

    dibujar_mapa_de_calor(matriz_presencia_ausencia(filtrar_virulencia(datos["virulencia"])), ruta)

    assert ruta.exists()
