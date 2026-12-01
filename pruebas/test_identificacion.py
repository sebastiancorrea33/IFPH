"""
Pruebas de la identificación (Pasos 5, 6 y 8 del PLAN.md).

Los valores esperados salen de pruebas/RESULTADOS_ESPERADOS.md.
Se corren desde la raíz del proyecto con:  pytest
"""

import pandas as pd

import config
from src.carga import cargar_corrida
from src.filogenia import filogenia_por_muestra
from src.identificacion import (
    especie_por_ani,
    especie_por_genes,
    identificar_muestras,
    nivel_de_confianza,
)
from src.limpieza import construir_tabla_sinonimos, filtrar_blast, normalizar_blast


def resultado_ani():
    datos = cargar_corrida(config.CARPETA_ENTRADA)
    tabla = especie_por_ani(datos["ani"], datos["referencias"])
    return tabla.set_index("muestra")  # para buscar cada muestra por su ID


def test_especie_por_ani_coincide_con_lo_esperado():
    # Columna "Especie por ANI" de RESULTADOS_ESPERADOS.md
    esperado = {
        "M01": ("Xanthomonas euvesicatoria", 98.94, True),
        "M02": ("Pseudomonas syringae", 99.12, True),
        "M03": ("Xanthomonas vesicatoria", 96.05, True),
        "M04": ("Pseudomonas fluorescens", 91.30, False),
        "CTRL_POS": ("Xanthomonas euvesicatoria", 99.60, True),
    }
    tabla = resultado_ani()

    for muestra, (especie, ani, supera) in esperado.items():
        assert tabla.loc[muestra, "especie"] == especie
        assert round(tabla.loc[muestra, "ani"], 2) == ani
        assert tabla.loc[muestra, "supera_umbral"] == supera


def test_margen_de_m01():
    # 98.94 - 88.10 = 10.84 (contra X. vesicatoria, no contra REF_Xeu_01 que es la misma especie)
    tabla = resultado_ani()

    assert tabla.loc["M01", "siguiente_especie"] == "Xanthomonas vesicatoria"
    assert round(tabla.loc["M01", "margen"], 2) == 10.84


def test_control_negativo_sin_ani():
    assert "CTRL_NEG" not in resultado_ani().index


def resultado_genes():
    datos = cargar_corrida(config.CARPETA_ENTRADA)
    sinonimos = construir_tabla_sinonimos(pd.read_csv(config.ARCHIVO_HOSPEDANTES))
    blast_limpio = filtrar_blast(normalizar_blast(datos["blast"], sinonimos))
    return especie_por_genes(blast_limpio).set_index("muestra")


def test_genes_m01_tres_de_tres():
    # rpoD dice "X. perforans", que se traduce a X. euvesicatoria: por eso son 3 de 3
    tabla = resultado_genes()

    assert tabla.loc["M01", "especie_genes"] == "Xanthomonas euvesicatoria"
    assert tabla.loc["M01", "genes_coinciden"] == 3
    assert tabla.loc["M01", "genes_totales"] == 3


def test_genes_m03_dos_de_tres():
    tabla = resultado_genes()

    assert tabla.loc["M03", "especie_genes"] == "Xanthomonas vesicatoria"
    assert tabla.loc["M03", "genes_coinciden"] == 2
    assert "rpoB: Xanthomonas euvesicatoria" in tabla.loc["M03", "detalle"]


def test_genes_m04_cada_gen_distinto():
    tabla = resultado_genes()

    assert tabla.loc["M04", "especies_distintas"] == 3
    assert tabla.loc["M04", "especie_genes"] is None


def test_genes_control_negativo_sin_resultados():
    # Su único hit (Bacillus) no pasa los filtros del Paso 4
    assert "CTRL_NEG" not in resultado_genes().index


# --- Paso 8: nivel de confianza ---------------------------------------------

def resultado_confianza():
    datos = cargar_corrida(config.CARPETA_ENTRADA)
    sinonimos = construir_tabla_sinonimos(pd.read_csv(config.ARCHIVO_HOSPEDANTES))
    ids = ["M01", "M02", "M03", "M04", "CTRL_POS", "CTRL_NEG"]
    tabla = identificar_muestras(
        especie_por_ani(datos["ani"], datos["referencias"]),
        especie_por_genes(filtrar_blast(normalizar_blast(datos["blast"], sinonimos))),
        filogenia_por_muestra(datos["arbol"], datos["referencias"], ids),
        ids,
    )
    return tabla.set_index("muestra")


def test_confianza_coincide_con_lo_esperado():
    # Columna "Confianza esperada" de RESULTADOS_ESPERADOS.md
    esperado = {"M01": "alta", "M02": "alta", "M03": "media", "M04": "baja", "CTRL_POS": "alta"}
    tabla = resultado_confianza()

    for muestra, confianza in esperado.items():
        assert tabla.loc[muestra, "confianza"] == confianza
        assert tabla.loc[muestra, "motivo"] != ""


def test_m03_motivo_nombra_el_gen_que_discrepa():
    assert "rpoB: Xanthomonas euvesicatoria" in resultado_confianza().loc["M03", "motivo"]


def test_m04_sin_especie_asignada():
    tabla = resultado_confianza()

    assert tabla.loc["M04", "especie_final"] is None
    assert "bajo el umbral" in tabla.loc["M04", "motivo"]


# Casos de la regla que no aparecen en los datos de prueba (evidencias inventadas a mano).
ANI_OK = {"especie": "Especie A", "ani": 98.0, "supera_umbral": True}
GENES_A = {"especie_genes": "Especie A", "genes_coinciden": 3, "genes_totales": 3,
           "especies_distintas": 1, "detalle": "g1: Especie A; g2: Especie A; g3: Especie A"}
GENES_B = {"especie_genes": "Especie B", "genes_coinciden": 3, "genes_totales": 3,
           "especies_distintas": 1, "detalle": "g1: Especie B; g2: Especie B; g3: Especie B"}
ARBOL_A = {"vecino": "REF_A", "especie_vecino": "Especie A", "bootstrap": 99, "soporte_suficiente": True}
ARBOL_B = {"vecino": "REF_B", "especie_vecino": "Especie B", "bootstrap": 99, "soporte_suficiente": True}


def test_sin_ani_pero_genes_y_arbol_coinciden_es_media():
    assert nivel_de_confianza(None, GENES_A, ARBOL_A)[:2] == ("Especie A", "media")


def test_ani_sin_apoyo_de_otras_evidencias_es_baja():
    assert nivel_de_confianza(ANI_OK, GENES_B, ARBOL_B)[:2] == ("Especie A", "baja")


def test_ani_con_arbol_que_discrepa_es_media():
    assert nivel_de_confianza(ANI_OK, GENES_A, ARBOL_B)[:2] == ("Especie A", "media")


def test_una_sola_evidencia_es_baja():
    assert nivel_de_confianza(ANI_OK, None, None)[1] == "baja"
