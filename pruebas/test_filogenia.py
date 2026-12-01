"""
Pruebas de la filogenia (Paso 7 del PLAN.md).

Los valores esperados salen de la columna "Vecino en el árbol" de pruebas/RESULTADOS_ESPERADOS.md.
Se corren desde la raíz del proyecto con:  pytest
"""

import config
from src.carga import cargar_corrida
from src.filogenia import dibujar_arbol, filogenia_por_muestra


def resultado_filogenia():
    datos = cargar_corrida(config.CARPETA_ENTRADA)
    muestras = ["M01", "M02", "M03", "M04", "CTRL_POS", "CTRL_NEG"]
    tabla = filogenia_por_muestra(datos["arbol"], datos["referencias"], muestras)
    return tabla.set_index("muestra")


def test_vecinos_coinciden_con_lo_esperado():
    esperado = {
        "M01": ("REF_Xeu_02", 100),
        "M02": ("REF_Pst_01", 100),
        "M03": ("REF_Xve_01", 95),
        "M04": ("REF_Pfl_01", 62),
        "CTRL_POS": ("REF_Xeu_01", 100),   # antes 98; desde D47 cuenta el clado de toda la especie
    }
    tabla = resultado_filogenia()

    for muestra, (vecino, bootstrap) in esperado.items():
        assert tabla.loc[muestra, "vecino"] == vecino
        assert tabla.loc[muestra, "bootstrap"] == bootstrap


def test_m04_tiene_bootstrap_bajo():
    assert not resultado_filogenia().loc["M04", "soporte_suficiente"]


def test_control_negativo_no_esta_en_el_arbol():
    tabla = resultado_filogenia()

    assert tabla.loc["CTRL_NEG", "vecino"] is None
    assert not tabla.loc["CTRL_NEG", "soporte_suficiente"]


def test_dibujar_arbol_crea_la_figura(tmp_path):
    datos = cargar_corrida(config.CARPETA_ENTRADA)
    ruta = tmp_path / "arbol_M01.png"

    dibujar_arbol(datos["arbol"], "M01", ruta)

    assert ruta.exists()
    assert ruta.stat().st_size > 0
