"""
Prueba del programa completo (Paso 13 del PLAN.md).

Corre solanascan.py de punta a punta y compara con pruebas/RESULTADOS_ESPERADOS.md.
Se corre desde la raíz del proyecto con:  pytest
"""

import shutil
from pathlib import Path

import pandas as pd

import config
from solanascan import main

CARPETA_CASOS_ERROR = Path(__file__).parent / "casos_error"


def test_programa_completo_coincide_con_lo_esperado(tmp_path):
    codigo = main(["--salida", str(tmp_path)])
    assert codigo == 0

    # Archivos de la corrida
    for nombre in ["resumen_corrida.csv", "ani_vs_umbral.png", "mapa_virulencia.png", "resultados_muestras.csv"]:
        assert (tmp_path / nombre).exists()
    # Un reporte por muestra
    for muestra in ["M01", "M02", "M03", "M04"]:
        for nombre in ["reporte.html", "reporte.json", "arbol.png"]:
            assert (tmp_path / muestra / nombre).exists()

    # Columnas "Confianza esperada" y "Patovar esperado" de RESULTADOS_ESPERADOS.md
    tabla = pd.read_csv(tmp_path / "resultados_muestras.csv").set_index("muestra")
    esperado = {
        "M01": ("Xanthomonas euvesicatoria", "alta", "perforans"),
        "M02": ("Pseudomonas syringae", "alta", "tomato"),
        "M03": ("Xanthomonas vesicatoria", "media", None),
        "M04": (None, "baja", None),
        "CTRL_POS": ("Xanthomonas euvesicatoria", "alta", "euvesicatoria"),
        "CTRL_NEG": (None, "baja", None),
    }
    for muestra, (especie, confianza, patovar) in esperado.items():
        fila = tabla.loc[muestra]
        # Al leer el CSV, las celdas vacías vuelven como NaN: pd.isna lo maneja.
        assert (fila["especie_final"] == especie) or (especie is None and pd.isna(fila["especie_final"]))
        assert fila["confianza"] == confianza
        assert (fila["patovar"] == patovar) or (patovar is None and pd.isna(fila["patovar"]))


def test_modo_estricto_se_detiene_con_datos_invalidos(tmp_path, capsys):
    corrida = tmp_path / "corrida"
    shutil.copytree(config.CARPETA_ENTRADA, corrida)
    shutil.copy(CARPETA_CASOS_ERROR / "virulencia_vacio.tsv", corrida / "virulencia.tsv")
    salida = tmp_path / "salida"

    codigo = main(["--estricto", "--entrada", str(corrida), "--salida", str(salida)])

    assert codigo == 1
    assert "virulencia.tsv: el archivo está vacío" in capsys.readouterr().out  # lo que se imprimió
    assert not salida.exists()  # no se generó nada


def test_modo_tolerante_sigue_con_datos_incompletos(tmp_path):
    corrida = tmp_path / "corrida"
    shutil.copytree(config.CARPETA_ENTRADA, corrida)
    shutil.copy(CARPETA_CASOS_ERROR / "virulencia_vacio.tsv", corrida / "virulencia.tsv")
    salida = tmp_path / "salida"

    codigo = main(["--entrada", str(corrida), "--salida", str(salida)])

    assert codigo == 0
    assert (salida / "M01" / "reporte.html").exists()
    assert "Reporte con datos incompletos" in (salida / "M01" / "reporte.html").read_text(encoding="utf-8")
    assert not (salida / "mapa_virulencia.png").exists()  # sin virulencia no hay mapa
