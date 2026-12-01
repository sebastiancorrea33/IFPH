"""
Pruebas de la estadística de la corrida (Paso 11 del PLAN.md).

Se corren desde la raíz del proyecto con:  pytest
"""

import pandas as pd

import config
from src.carga import cargar_corrida
from src.estadistica import dibujar_ani_vs_umbral, guardar_resumen, resumen_corrida
from src.identificacion import especie_por_ani, mejor_hit_por_gen
from src.limpieza import construir_tabla_sinonimos, filtrar_blast, normalizar_blast


def datos_y_resumen():
    datos = cargar_corrida(config.CARPETA_ENTRADA)
    sinonimos = construir_tabla_sinonimos(pd.read_csv(config.ARCHIVO_HOSPEDANTES))
    mejores_hits = mejor_hit_por_gen(filtrar_blast(normalizar_blast(datos["blast"], sinonimos)))
    tabla_ani = especie_por_ani(datos["ani"], datos["referencias"])
    return datos, resumen_corrida(datos["ani"], tabla_ani, mejores_hits)


def test_resumen_ani_todas_las_comparaciones():
    datos, resumen = datos_y_resumen()
    fila = resumen.iloc[0]

    assert fila["n"] == 17
    assert fila["minimo"] == 82.05   # M02 contra REF_Pfl_01
    assert fila["maximo"] == 99.60   # CTRL_POS contra REF_Xeu_01
    assert fila["media"] == round(datos["ani"]["ani"].mean(), 2)


def test_resumen_mejor_referencia_y_blast():
    _, resumen = datos_y_resumen()

    assert resumen.iloc[1]["n"] == 5          # M01 a M04 y CTRL_POS (CTRL_NEG no tiene ANI)
    assert resumen.iloc[1]["minimo"] == 91.30  # M04, bajo el umbral
    assert resumen.iloc[2]["n"] == 15         # 5 muestras x 3 genes


def test_guardar_resumen_y_figura(tmp_path):
    datos, resumen = datos_y_resumen()
    ruta_csv = tmp_path / "resumen_corrida.csv"
    ruta_png = tmp_path / "ani_vs_umbral.png"

    guardar_resumen(resumen, ruta_csv)
    dibujar_ani_vs_umbral(datos["ani"], ruta_png)

    assert pd.read_csv(ruta_csv).shape == (3, 7)
    assert ruta_png.exists()
