"""
Prueba de la interfaz web (Paso 14 del PLAN.md).

Usa el simulador de Streamlit (AppTest): corre app.py sin abrir el navegador.
Se corren desde la raíz del proyecto con:  pytest
"""

from pathlib import Path

from streamlit.testing.v1 import AppTest

# AppTest busca la ruta relativa al archivo de prueba, por eso doy la ruta completa de app.py.
RUTA_APP = str(Path(__file__).parent.parent / "app.py")


def boton(app, etiqueta):
    """Busca un botón por el texto que muestra."""
    return next(b for b in app.button if b.label == etiqueta)


SOLO_SOLANASCAN = "Solo SolanaScan (7 archivos)"


def app_analizada(origen=None, caso=None):
    """Abre la app en el modo "Solo SolanaScan", elige los datos y presiona Analizar."""
    app = AppTest.from_file(RUTA_APP, default_timeout=120).run()
    app.radio(key="modo").set_value(SOLO_SOLANASCAN).run()
    if origen:
        app.radio(key="origen_solanascan").set_value(origen).run()
    if caso:
        app.selectbox[0].set_value(caso).run()
    boton(app, "Analizar").click().run()
    return app


def test_app_con_datos_de_prueba():
    app = app_analizada()

    assert not app.exception
    assert "Corrida válida" in app.success[0].value
    tabla = next(df.value for df in app.dataframe if "Muestra" in df.value.columns).set_index("Muestra")
    assert tabla.loc["M01", "Patovar"] == "perforans"
    assert tabla.loc["M03", "Confianza"] == "media"
    # Una tarjeta (con su botón "Ver reporte") por cada muestra
    assert sum(1 for b in app.button if b.label == "Ver reporte") == 4


def test_boton_ver_reporte_cambia_la_muestra():
    app = app_analizada()
    assert app.selectbox(key="muestra_elegida").value == "M01"

    app.button(key="ver_M04").click().run()

    assert not app.exception
    assert app.selectbox(key="muestra_elegida").value == "M04"


def test_app_cambiar_de_muestra_con_el_selector():
    app = app_analizada()

    app.selectbox(key="muestra_elegida").select("M03").run()

    assert not app.exception
    assert app.selectbox(key="muestra_elegida").value == "M03"


def test_app_pide_subir_los_archivos():
    app = app_analizada(origen="Subir mis archivos")
    assert "Sube los archivos" in app.info[0].value


def test_app_corrida_con_error_de_controles():
    import config
    caso = config.RAIZ / "datos" / "entrada" / "errores" / "7_control_fallido"
    app = app_analizada(origen="Corrida con errores", caso=caso)
    assert not app.exception
    assert any("no confiable" in e.value for e in app.error)


def test_app_flujo_completo_pide_archivos():
    app = AppTest.from_file(RUTA_APP, default_timeout=60).run()
    assert app.radio(key="modo").value == "Flujo completo (FASTA o FASTQ)"
    assert not app.exception
    assert "Sube al menos un archivo" in app.info[0].value
