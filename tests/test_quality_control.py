
from pathlib import Path
import json
import subprocess
import gzip
import pytest
from Bio import SeqIO

from modules.quality_control import (
    validar_fastq,
    validar_pares,
    procesar_pareadas,
    verificar_herramientas,
    _ejecutar_comando,
    _validar_estadisticas_fastp
)


# ======================================================
# CONFIGURACIÓN
# ======================================================

RAIZ_PROYECTO = Path(__file__).resolve().parents[1]

DATOS_REALES = RAIZ_PROYECTO / "tests" / "data"

R1_REAL = DATOS_REALES / "SRR5196181_1.fastq"
R2_REAL = DATOS_REALES / "SRR5196181_2.fastq"


# ======================================================
# 1. PRUEBAS CON DATOS BIOLÓGICOS REALES
# ======================================================

def test_fastq_reales_existen():
    """Comprueba que los archivos biológicos originales estén disponibles."""

    assert R1_REAL.is_file()
    assert R2_REAL.is_file()


def test_validar_fastq_real():
    """Comprueba que las lecturas reales sean FASTQ válidos."""

    assert validar_fastq(R1_REAL) == 10000
    assert validar_fastq(R2_REAL) == 10000


def test_validar_pares_reales():
    """Comprueba cantidad e identidad de los pares biológicos reales."""

    assert validar_pares(R1_REAL, R2_REAL) == 10000

def test_fastq_comprimidos_con_datos_reales(tmp_path):
    """
    Comprueba la lectura y sincronización de FASTQ gzip
    utilizando los datos biológicos reales de SRR5196181.
    """

    r1_gz = tmp_path / "SRR5196181_1.fastq.gz"
    r2_gz = tmp_path / "SRR5196181_2.fastq.gz"

    # Comprimir las lecturas reales.
    for original, comprimido in (
        (R1_REAL, r1_gz),
        (R2_REAL, r2_gz)
    ):
        with original.open("rb") as entrada:
            with gzip.open(comprimido, "wb") as salida:
                salida.write(entrada.read())

    # Validar individualmente los archivos comprimidos.
    assert validar_fastq(r1_gz) == 10000
    assert validar_fastq(r2_gz) == 10000

    # Comprobar que los pares siguen sincronizados.
    assert validar_pares(r1_gz, r2_gz) == 10000

# ======================================================
# 2. PRUEBAS DE ARCHIVOS INVÁLIDOS
# ======================================================

def test_fastq_vacio(tmp_path):
    """Un FASTQ vacío debe generar un error."""

    archivo = tmp_path / "vacio.fastq"
    archivo.write_text("", encoding="utf-8")

    with pytest.raises(ValueError):
        validar_fastq(archivo)


def test_fastq_malformado(tmp_path):
    """Un FASTQ con calidades incompatibles debe generar un error."""

    archivo = tmp_path / "malformado.fastq"

    archivo.write_text(
        "@lectura1\n"
        "ACGTACGT\n"
        "+\n"
        "!!!\n",
        encoding="utf-8"
    )

    with pytest.raises(ValueError):
        validar_fastq(archivo)


def test_fastq_inexistente(tmp_path):
    """Un archivo inexistente debe generar FileNotFoundError."""

    archivo = tmp_path / "no_existe.fastq"

    with pytest.raises(FileNotFoundError):
        validar_fastq(archivo)


# ======================================================
# 3. PRUEBA DE PARES DESINCRONIZADOS
# ======================================================

def test_pares_desincronizados_con_lecturas_reales(tmp_path):
    """
    Utiliza lecturas biológicas reales, pero cambia el orden
    de dos registros de R2 para comprobar la sincronización.
    """

    archivo_r2_modificado = tmp_path / "R2_desincronizado.fastq"

    registros = list(
        SeqIO.parse(R2_REAL, "fastq")
    )

    assert len(registros) == 10000

    # Se intercambian dos lecturas reales.
    registros[0], registros[1] = registros[1], registros[0]

    SeqIO.write(
        registros,
        archivo_r2_modificado,
        "fastq"
    )

    with pytest.raises(ValueError, match="desincronizadas"):
        validar_pares(R1_REAL, archivo_r2_modificado)


# ======================================================
# 4. PRUEBA DE SOBRESCRITURA
# ======================================================

def test_no_sobrescribir_resultados_existentes(tmp_path):
    """
    Comprueba que el programa proteja resultados existentes
    cuando sobrescribir=False.
    """

    directorio_salida = tmp_path / "resultados"

    carpeta_muestra = (
        directorio_salida / "muestra_existente"
    )

    carpeta_muestra.mkdir(parents=True)

    archivo_protegido = carpeta_muestra / "importante.txt"

    archivo_protegido.write_text(
        "Este archivo no debe eliminarse.",
        encoding="utf-8"
    )

    with pytest.raises(FileExistsError):
        procesar_pareadas(
            ruta_r1=R1_REAL,
            ruta_r2=R2_REAL,
            nombre_muestra="muestra_existente",
            directorio_salida=directorio_salida,
            sobrescribir=False
        )

    assert archivo_protegido.exists()


# ======================================================
# 5. PRUEBA DE INTEGRACIÓN CON DATOS REALES
# ======================================================

def test_flujo_completo_con_datos_reales(tmp_path):
    """
    Ejecuta FastQC y fastp sobre los datos biológicos reales.
    Comprueba los resultados y el resumen JSON.
    """

    directorio_salida = tmp_path / "resultados"

    nombre_muestra = "SRR5196181_test_automatizado"

    resultado = procesar_pareadas(
        ruta_r1=R1_REAL,
        ruta_r2=R2_REAL,
        nombre_muestra=nombre_muestra,
        directorio_salida=directorio_salida,
        threads=2,
        calidad_minima=20,
        longitud_minima=50
    )

    assert resultado["pares_iniciales"] == 10000
    assert resultado["pares_finales"] > 0

    assert (
        resultado["pares_finales"]
        <= resultado["pares_iniciales"]
    )

    assert resultado["validacion_paired_end"] == "PASS"

    assert resultado["versiones"]["fastqc"]
    assert resultado["versiones"]["fastp"]

    assert resultado["parametros"]["calidad_minima"] == 20
    assert resultado["parametros"]["longitud_minima"] == 50

    # Comprobar que el resumen JSON exista y sea legible.
    archivo_resumen = (
        directorio_salida
        / nombre_muestra
        / "quality_control_summary.json"
    )

    assert archivo_resumen.is_file()

    with archivo_resumen.open(
        "r",
        encoding="utf-8"
    ) as handle:

        resumen = json.load(handle)

    assert resumen["muestra"] == nombre_muestra
    assert resumen["pares_iniciales"] == 10000
    assert resumen["validacion_paired_end"] == "PASS"

    assert "fecha_ejecucion" in resumen
    assert "versiones" in resumen
    assert "estadisticas_fastp" in resumen

    # Comprobar que los FASTQ limpios existan.
    limpio_r1 = Path(resumen["archivos"]["limpio_R1"])
    limpio_r2 = Path(resumen["archivos"]["limpio_R2"])

    assert limpio_r1.is_file()
    assert limpio_r2.is_file()

    assert validar_pares(limpio_r1, limpio_r2) == (
        resultado["pares_finales"]
    )

    # Comprobar que se generaron los reportes.
    assert Path(
        resumen["archivos"]["reporte_fastp_html"]
    ).is_file()

    assert Path(
        resumen["archivos"]["reporte_fastp_json"]
    ).is_file()

    # Comprobar que una segunda ejecución esté protegida.
    marcador = (
        directorio_salida
        / nombre_muestra
        / "marcador.txt"
    )

    marcador.write_text(
        "Resultado previo.",
        encoding="utf-8"
    )

    with pytest.raises(FileExistsError):
        procesar_pareadas(
            ruta_r1=R1_REAL,
            ruta_r2=R2_REAL,
            nombre_muestra=nombre_muestra,
            directorio_salida=directorio_salida,
            sobrescribir=False
        )

    assert marcador.exists()

    # Comprobar que sobrescribir=True permita una nueva ejecución.
    nuevo_resultado = procesar_pareadas(
        ruta_r1=R1_REAL,
        ruta_r2=R2_REAL,
        nombre_muestra=nombre_muestra,
        directorio_salida=directorio_salida,
        threads=2,
        calidad_minima=20,
        longitud_minima=50,
        sobrescribir=True
    )

    assert nuevo_resultado["pares_iniciales"] == 10000
    assert nuevo_resultado["validacion_paired_end"] == "PASS"

    assert not marcador.exists()
@pytest.mark.parametrize(
    "parametros",
    [
        {"threads": 0},
        {"threads": 2.5},
        {"threads": True},
        {"calidad_minima": -1},
        {"calidad_minima": 41},
        {"calidad_minima": "20"},
        {"longitud_minima": 0},
        {"longitud_minima": 2.5},
        {"longitud_minima": False},
        {"nombre_muestra": ""},
        {"nombre_muestra": "../otra_carpeta"},
    ]
)
def test_parametros_invalidos(parametros):
    from modules.quality_control import procesar_pareadas

    argumentos = {
        "ruta_r1": R1_REAL,
        "ruta_r2": R2_REAL,
        "nombre_muestra": "muestra_prueba",
        "directorio_salida": "results/test_parametros",
    }

    argumentos.update(parametros)

    with pytest.raises(ValueError):
        procesar_pareadas(**argumentos)

def test_proteger_fastq_originales_al_sobrescribir(tmp_path):
    """
    Comprueba que el programa no elimine los FASTQ originales
    cuando están dentro de la carpeta de resultados.
    """

    nombre_muestra = "muestra_protegida"

    carpeta_muestra = tmp_path / nombre_muestra
    carpeta_muestra.mkdir(parents=True)

    # Copiar los datos biológicos reales a la carpeta protegida.
    r1_original = carpeta_muestra / R1_REAL.name
    r2_original = carpeta_muestra / R2_REAL.name

    r1_original.write_bytes(R1_REAL.read_bytes())
    r2_original.write_bytes(R2_REAL.read_bytes())

    # Intentar sobrescribir la carpeta que contiene los originales.
    with pytest.raises(ValueError, match="contiene"):
        procesar_pareadas(
            ruta_r1=r1_original,
            ruta_r2=r2_original,
            nombre_muestra=nombre_muestra,
            directorio_salida=tmp_path,
            sobrescribir=True
        )

    # Comprobar que los archivos originales siguen existiendo.
    assert r1_original.is_file()
    assert r2_original.is_file()

@pytest.mark.parametrize(
    "valor",
    [
        "True",
        "False",
        1,
        0,
        None,
        [],
    ]
)
def test_sobrescribir_debe_ser_booleano(valor):

    argumentos = {
        "ruta_r1": R1_REAL,
        "ruta_r2": R2_REAL,
        "nombre_muestra": "muestra_prueba",
        "directorio_salida": "results/test_parametros",
        "sobrescribir": valor,
    }

    with pytest.raises(
        ValueError,
        match="sobrescribir debe ser un valor booleano"
    ):
        procesar_pareadas(**argumentos)
def test_verificar_herramientas_disponibles(monkeypatch):
    """Comprueba que reconoce las herramientas instaladas."""

    def herramienta_simulada(nombre):
        rutas = {
            "fastqc": "/usr/bin/fastqc",
            "fastp": "/usr/bin/fastp"
        }
        return rutas.get(nombre)

    monkeypatch.setattr(
        "modules.quality_control.shutil.which",
        herramienta_simulada
    )

    resultado = verificar_herramientas()

    assert resultado == {
        "fastqc": "/usr/bin/fastqc",
        "fastp": "/usr/bin/fastp"
    }


@pytest.mark.parametrize(
    "herramienta_faltante",
    ["fastqc", "fastp"]
)
def test_verificar_herramientas_faltantes(
    monkeypatch,
    herramienta_faltante
):
    """Comprueba que informa cuando falta una herramienta."""

    def herramienta_simulada(nombre):
        if nombre == herramienta_faltante:
            return None

        return f"/usr/bin/{nombre}"

    monkeypatch.setattr(
        "modules.quality_control.shutil.which",
        herramienta_simulada
    )

    with pytest.raises(
        RuntimeError,
        match=f"No se encontró {herramienta_faltante}"
    ):
        verificar_herramientas()    

def test_ejecutar_comando_detecta_fallos(monkeypatch):

    def comando_fallido(comando, check):
        raise subprocess.CalledProcessError(
            returncode=1,
            cmd=comando
        )

    monkeypatch.setattr(
        "modules.quality_control.subprocess.run",
        comando_fallido
    )

    with pytest.raises(subprocess.CalledProcessError):
        _ejecutar_comando(["fastqc", "--version"])  

def crear_json_fastp():
    return {
        "summary": {
            "after_filtering": {
                "total_reads": 20000
            }
        },
        "read1_before_filtering": {},
        "read2_before_filtering": {},
        "read1_after_filtering": {},
        "read2_after_filtering": {}
    }


def test_validar_estadisticas_fastp_correctas():
    datos = crear_json_fastp()

    _validar_estadisticas_fastp(datos, 10000)


@pytest.mark.parametrize(
    "modificacion,mensaje",
    [
        ("summary", "resumen estadístico"),
        ("after_filtering", "estadísticas finales"),
        ("read1", "read1_before_filtering"),
        ("total_texto", "número de lecturas"),
        ("total_negativo", "número de lecturas"),
        ("total_booleano", "número de lecturas"),
    ]
)
def test_validar_estadisticas_fastp_invalidas(
    modificacion,
    mensaje
):
    datos = crear_json_fastp()

    if modificacion == "summary":
        datos["summary"] = []

    elif modificacion == "after_filtering":
        datos["summary"]["after_filtering"] = []

    elif modificacion == "read1":
        datos["read1_before_filtering"] = []

    elif modificacion == "total_texto":
        datos["summary"]["after_filtering"]["total_reads"] = "20000"

    elif modificacion == "total_negativo":
        datos["summary"]["after_filtering"]["total_reads"] = -1

    elif modificacion == "total_booleano":
        datos["summary"]["after_filtering"]["total_reads"] = True

    with pytest.raises(RuntimeError, match=mensaje):
        _validar_estadisticas_fastp(datos, 10000)