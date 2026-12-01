"""
Pruebas de los ajustes al formato de IFPH (Paso 15, decisiones D38 y D39).

D38: en virulencia.tsv, 'pct_identidad' puede ir vacío (los sistemas de secreción no dan identidad).
D39: el patovar puede venir como "pv. tomato" o "tomato"; se deja siempre como "tomato".
Se corren desde la raíz del proyecto con:  pytest
"""

import shutil

import pandas as pd

import config
from src.carga import cargar_corrida, cargar_corrida_con_problemas, depurar_corrida, validar_corrida
from src.limpieza import limpiar_patovar, normalizar_patovares
from src.reporte import calcular_resultados


def copiar_corrida(tmp_path):
    carpeta = tmp_path / "corrida"
    shutil.copytree(config.CARPETA_ENTRADA, carpeta)
    return carpeta


def vaciar_identidad(carpeta, fila=0):
    """Deja vacía la celda pct_identidad de una fila de virulencia.tsv."""
    ruta = carpeta / "virulencia.tsv"
    tabla = pd.read_csv(ruta, sep="\t")
    tabla["pct_identidad"] = tabla["pct_identidad"].astype(object)
    tabla.loc[fila, "pct_identidad"] = None
    tabla.to_csv(ruta, sep="\t", index=False)
    return tabla.loc[fila, "gen"]


# --- D38: pct_identidad vacío ---

def test_identidad_vacia_pasa_en_modo_estricto(tmp_path):
    carpeta = copiar_corrida(tmp_path)
    vaciar_identidad(carpeta)
    validar_corrida(cargar_corrida(carpeta))  # no debe lanzar error


def test_identidad_vacia_no_se_descarta_en_modo_tolerante(tmp_path):
    carpeta = copiar_corrida(tmp_path)
    gen = vaciar_identidad(carpeta)
    datos, _ = cargar_corrida_con_problemas(carpeta)
    depurados, avisos = depurar_corrida(datos)
    assert gen in set(depurados["virulencia"]["gen"])
    assert not any("pct_identidad" in aviso for aviso in avisos)


def test_cobertura_vacia_si_se_descarta(tmp_path):
    """La cobertura sigue siendo obligatoria: sin ella no se sabe si el gen está completo."""
    carpeta = copiar_corrida(tmp_path)
    ruta = carpeta / "virulencia.tsv"
    tabla = pd.read_csv(ruta, sep="\t")
    tabla["pct_cobertura"] = tabla["pct_cobertura"].astype(object)
    tabla.loc[0, "pct_cobertura"] = None
    tabla.to_csv(ruta, sep="\t", index=False)

    datos, _ = cargar_corrida_con_problemas(carpeta)
    _, avisos = depurar_corrida(datos)
    assert any("pct_cobertura" in aviso for aviso in avisos)


# --- D39: patovar con o sin "pv." ---

def test_limpiar_patovar():
    assert limpiar_patovar("pv. tomato") == "tomato"
    assert limpiar_patovar("pv.tomato") == "tomato"
    assert limpiar_patovar("PV. tomato") == "tomato"
    assert limpiar_patovar("tomato") == "tomato"
    assert limpiar_patovar("") is None
    assert limpiar_patovar(float("nan")) is None


def test_normalizar_patovares_no_cambia_el_original():
    referencias = pd.DataFrame({"id_referencia": ["R1"], "especie": ["Pseudomonas syringae"], "patovar": ["pv. tomato"]})
    datos = {"referencias": referencias}
    nuevos = normalizar_patovares(datos)
    assert nuevos["referencias"]["patovar"].iloc[0] == "tomato"
    assert referencias["patovar"].iloc[0] == "pv. tomato"


def test_corrida_con_pv_da_los_mismos_resultados(tmp_path):
    """Si referencias.csv y controles.csv traen "pv. ...", el resultado no cambia."""
    hospedantes = pd.read_csv(config.ARCHIVO_HOSPEDANTES)
    original = calcular_resultados(cargar_corrida(config.CARPETA_ENTRADA), hospedantes)

    carpeta = copiar_corrida(tmp_path)
    for archivo, columna in [("referencias.csv", "patovar"), ("controles.csv", "patovar_esperado")]:
        tabla = pd.read_csv(carpeta / archivo)
        tabla[columna] = tabla[columna].map(lambda v: v if pd.isna(v) else f"pv. {v}")
        tabla.to_csv(carpeta / archivo, index=False)
    con_pv = calcular_resultados(cargar_corrida(carpeta), hospedantes)

    assert con_pv["estado_corrida"] == original["estado_corrida"]
    pd.testing.assert_frame_equal(con_pv["identificacion"], original["identificacion"])
    pd.testing.assert_frame_equal(con_pv["patovar"], original["patovar"])
