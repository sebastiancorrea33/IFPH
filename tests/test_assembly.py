
from pathlib import Path
from modules.assembly import guardar_reporte_ensamblaje
import pytest
import subprocess

from modules.assembly import (
    verificar_spades,
    obtener_version_spades,
    ejecutar_spades,
    calcular_n50,
    analizar_ensamblaje
)


# ======================================================
# CONFIGURACIÓN
# ======================================================

RAIZ_PROYECTO = Path(__file__).resolve().parents[1]
DATOS_REALES = RAIZ_PROYECTO / "tests" / "data"

R1_REAL = DATOS_REALES / "SRR5196181_1.fastq"
R2_REAL = DATOS_REALES / "SRR5196181_2.fastq"

ENSAMBLAJE_REAL = (
    RAIZ_PROYECTO
    / "results"
    / "assembly"
    / "SRR5196181_illumina_spades"
)


# ======================================================
# 1. VERIFICACIÓN DE SPADES
# ======================================================

def test_spades_instalado():
    ruta = verificar_spades()

    assert Path(ruta).is_file()


def test_version_spades():
    version = obtener_version_spades()

    assert isinstance(version, str)
    assert "SPAdes" in version


# ======================================================
# 2. CÁLCULO N50
# ======================================================

def test_calcular_n50_datos_reales():
    estadisticas = analizar_ensamblaje(
        ENSAMBLAJE_REAL / "contigs.fasta"
    )

    longitudes = []

    from modules.sequence_reader import leer_secuencias

    for registro in leer_secuencias(
        ENSAMBLAJE_REAL / "contigs.fasta"
    ):
        longitudes.append(len(registro.seq))

    assert calcular_n50(longitudes) == estadisticas["N50"]
    assert estadisticas["N50"] == 518


def test_calcular_n50_lista_vacia():
    assert calcular_n50([]) == 0


def test_calcular_n50_longitudes_conocidas():
    assert calcular_n50([500, 300, 200]) == 500


# ======================================================
# 3. ANÁLISIS DEL ENSAMBLAJE REAL
# ======================================================

def test_analizar_contigs_reales():
    resultado = analizar_ensamblaje(
        ENSAMBLAJE_REAL / "contigs.fasta"
    )

    assert resultado["numero_secuencias"] == 1580
    assert resultado["total_bases"] == 851979
    assert resultado["longitud_maxima"] == 6069
    assert resultado["N50"] == 518
    assert resultado["bases_ambiguas"] == 0


def test_analizar_scaffolds_reales():
    resultado = analizar_ensamblaje(
        ENSAMBLAJE_REAL / "scaffolds.fasta"
    )

    assert resultado["numero_secuencias"] == 1580
    assert resultado["total_bases"] == 851979
    assert resultado["N50"] == 518
def test_calcular_n50_rechaza_entrada_no_lista():
    with pytest.raises(TypeError):
        calcular_n50((500, 300, 200))


@pytest.mark.parametrize(
    "longitudes",
    [
        [500, 0, 200],
        [500, -10, 200],
        [500, 2.5, 200],
        [500, True, 200],
        ["500", 300, 200]
    ]
)
def test_calcular_n50_rechaza_longitudes_invalidas(longitudes):
    with pytest.raises(ValueError):
        calcular_n50(longitudes)
# ======================================================
# 4. VALIDACIÓN DE PARÁMETROS DE SPADES
# ======================================================

@pytest.mark.parametrize(
    "threads",
    [0, -1, 1.5, True, "4", None]
)
def test_ejecutar_spades_rechaza_threads_invalidos(
    tmp_path,
    threads
):
    with pytest.raises(ValueError):
        ejecutar_spades(
            R1_REAL,
            R2_REAL,
            tmp_path / "salida",
            threads=threads
        )


@pytest.mark.parametrize(
    "memoria",
    [0, -1, 1.5, True, "5", None]
)
def test_ejecutar_spades_rechaza_memoria_invalida(
    tmp_path,
    memoria
):
    with pytest.raises(ValueError):
        ejecutar_spades(
            R1_REAL,
            R2_REAL,
            tmp_path / "salida",
            memoria=memoria
        )
# ======================================================
# 5. PROTECCIÓN DE ARCHIVOS Y DIRECTORIOS
# ======================================================

def test_ejecutar_spades_rechaza_salida_igual_a_r1():
    with pytest.raises(ValueError):
        ejecutar_spades(
            R1_REAL,
            R2_REAL,
            R1_REAL
        )


def test_ejecutar_spades_rechaza_salida_igual_a_r2():
    with pytest.raises(ValueError):
        ejecutar_spades(
            R1_REAL,
            R2_REAL,
            R2_REAL
        )


def test_ejecutar_spades_rechaza_directorio_que_contiene_entradas():
    with pytest.raises(ValueError):
        ejecutar_spades(
            R1_REAL,
            R2_REAL,
            DATOS_REALES
        )


def test_ejecutar_spades_rechaza_salida_existente(tmp_path):
    salida = tmp_path / "ensamblaje_existente"
    salida.mkdir()

    with pytest.raises(FileExistsError):
        ejecutar_spades(
            R1_REAL,
            R2_REAL,
            salida
        )
# ======================================================
# 6. EJECUCIÓN CONTROLADA DE SPADES
# ======================================================

def test_ejecutar_spades_completado(monkeypatch, tmp_path):
    salida = tmp_path / "ensamblaje"

    def ejecutar_simulado(*args, **kwargs):
        salida.mkdir(parents=True, exist_ok=True)

        (salida / "contigs.fasta").write_text(
            ">contig1\nATCGATCGATCG\n",
            encoding="utf-8"
        )

        (salida / "scaffolds.fasta").write_text(
            ">scaffold1\nATCGATCGATCG\n",
            encoding="utf-8"
        )

        return subprocess.CompletedProcess(
            args=args,
            returncode=0,
            stdout="Ensamblaje completado",
            stderr=""
        )

    monkeypatch.setattr(
        "modules.assembly.subprocess.run",
        ejecutar_simulado
    )

    monkeypatch.setattr(
        "modules.assembly.verificar_spades",
        lambda: "/usr/bin/spades.py"
    )

    monkeypatch.setattr(
        "modules.assembly.obtener_version_spades",
        lambda: "SPAdes v3.13.1"
    )

    resultado = ejecutar_spades(
        R1_REAL,
        R2_REAL,
        salida
    )

    assert resultado["programa"] == "SPAdes"
    assert resultado["version"] == "SPAdes v3.13.1"
    assert resultado["lecturas_pareadas"] == 10000
    assert resultado["estado"] == "completado"
    assert Path(resultado["contigs"]).is_file()
    assert Path(resultado["scaffolds"]).is_file()


def test_ejecutar_spades_error_proceso(monkeypatch, tmp_path):
    def ejecutar_simulado(*args, **kwargs):
        return subprocess.CompletedProcess(
            args=args,
            returncode=1,
            stdout="",
            stderr="Error simulado de SPAdes"
        )

    monkeypatch.setattr(
        "modules.assembly.subprocess.run",
        ejecutar_simulado
    )

    monkeypatch.setattr(
        "modules.assembly.verificar_spades",
        lambda: "/usr/bin/spades.py"
    )

    with pytest.raises(RuntimeError, match="Error simulado"):
        ejecutar_spades(
            R1_REAL,
            R2_REAL,
            tmp_path / "ensamblaje"
        )


def test_ejecutar_spades_sin_contigs(monkeypatch, tmp_path):
    salida = tmp_path / "ensamblaje"

    def ejecutar_simulado(*args, **kwargs):
        salida.mkdir(parents=True, exist_ok=True)

        (salida / "scaffolds.fasta").write_text(
            ">scaffold1\nATCGATCG\n",
            encoding="utf-8"
        )

        return subprocess.CompletedProcess(
            args=args,
            returncode=0,
            stdout="",
            stderr=""
        )

    monkeypatch.setattr(
        "modules.assembly.subprocess.run",
        ejecutar_simulado
    )

    monkeypatch.setattr(
        "modules.assembly.verificar_spades",
        lambda: "/usr/bin/spades.py"
    )

    with pytest.raises(RuntimeError, match="contigs.fasta"):
        ejecutar_spades(
            R1_REAL,
            R2_REAL,
            salida
        )


def test_ejecutar_spades_sin_scaffolds(monkeypatch, tmp_path):
    salida = tmp_path / "ensamblaje"

    def ejecutar_simulado(*args, **kwargs):
        salida.mkdir(parents=True, exist_ok=True)

        (salida / "contigs.fasta").write_text(
            ">contig1\nATCGATCG\n",
            encoding="utf-8"
        )

        return subprocess.CompletedProcess(
            args=args,
            returncode=0,
            stdout="",
            stderr=""
        )

    monkeypatch.setattr(
        "modules.assembly.subprocess.run",
        ejecutar_simulado
    )

    monkeypatch.setattr(
        "modules.assembly.verificar_spades",
        lambda: "/usr/bin/spades.py"
    )

    with pytest.raises(RuntimeError, match="scaffolds.fasta"):
        ejecutar_spades(
            R1_REAL,
            R2_REAL,
            salida
        )
# ======================================================
# 7. GENERACIÓN DEL REPORTE DE ENSAMBLAJE
# ======================================================

def test_guardar_reporte_ensamblaje_real(monkeypatch, tmp_path):
    monkeypatch.setattr(
        "modules.assembly.obtener_version_spades",
        lambda: "SPAdes v3.13.1"
    )

    reporte = guardar_reporte_ensamblaje(
        ENSAMBLAJE_REAL,
        R1_REAL,
        R2_REAL
    )

    archivo_reporte = ENSAMBLAJE_REAL / "assembly_summary.json"

    assert archivo_reporte.is_file()
    assert reporte["programa"] == "SPAdes"
    assert reporte["version"] == "SPAdes v3.13.1"
    assert reporte["tecnologia"] == "Illumina paired-end"
    assert reporte["lecturas"]["pares"] == 10000
    assert reporte["ensamblaje"]["contigs"]["numero_secuencias"] == 1580
    assert reporte["ensamblaje"]["contigs"]["N50"] == 518

    import json

    datos = json.loads(
        archivo_reporte.read_text(encoding="utf-8")
    )

    assert datos["estado"] == "analizado"


def test_guardar_reporte_rechaza_directorio_inexistente(tmp_path):
    with pytest.raises(NotADirectoryError):
        guardar_reporte_ensamblaje(
            tmp_path / "inexistente",
            R1_REAL,
            R2_REAL
        )


@pytest.mark.parametrize(
    "threads",
    [0, -1, 1.5, True, "4", None]
)
def test_reporte_rechaza_threads_invalidos(threads):
    with pytest.raises(ValueError):
        guardar_reporte_ensamblaje(
            ENSAMBLAJE_REAL,
            R1_REAL,
            R2_REAL,
            threads=threads
        )


@pytest.mark.parametrize(
    "memoria",
    [0, -1, 1.5, True, "5", None]
)
def test_reporte_rechaza_memoria_invalida(memoria):
    with pytest.raises(ValueError):
        guardar_reporte_ensamblaje(
            ENSAMBLAJE_REAL,
            R1_REAL,
            R2_REAL,
            memoria=memoria
        )
# ======================================================
# 8. TRAZABILIDAD DE PARÁMETROS DE EJECUCIÓN
# ======================================================

def test_reporte_usa_parametros_reales_de_spades(monkeypatch):
    resultado_ejecucion = {
        "programa": "SPAdes",
        "version": "SPAdes v3.13.1",
        "lecturas_pareadas": 10000,
        "threads": 8,
        "memoria_gb": 10,
        "directorio_salida": str(ENSAMBLAJE_REAL.resolve()),
        "contigs": str((ENSAMBLAJE_REAL / "contigs.fasta").resolve()),
        "scaffolds": str((ENSAMBLAJE_REAL / "scaffolds.fasta").resolve()),
        "estado": "completado"
    }

    reporte = guardar_reporte_ensamblaje(
        ENSAMBLAJE_REAL,
        R1_REAL,
        R2_REAL,
        resultado_ejecucion=resultado_ejecucion
    )

    assert reporte["parametros"]["threads"] == 8
    assert reporte["parametros"]["memoria_gb"] == 10
    assert reporte["version"] == "SPAdes v3.13.1"


def test_reporte_rechaza_resultado_no_diccionario():
    with pytest.raises(TypeError):
        guardar_reporte_ensamblaje(
            ENSAMBLAJE_REAL,
            R1_REAL,
            R2_REAL,
            resultado_ejecucion="incorrecto"
        )


def test_reporte_rechaza_ejecucion_no_completada():
    with pytest.raises(ValueError, match="no figura como completada"):
        guardar_reporte_ensamblaje(
            ENSAMBLAJE_REAL,
            R1_REAL,
            R2_REAL,
            resultado_ejecucion={"estado": "fallido"}
        )


def test_reporte_rechaza_directorio_ejecucion_diferente():
    resultado_ejecucion = {
        "estado": "completado",
        "threads": 4,
        "memoria_gb": 5,
        "directorio_salida": str(ENSAMBLAJE_REAL.parent / "otro")
    }

    with pytest.raises(ValueError, match="no coincide"):
        guardar_reporte_ensamblaje(
            ENSAMBLAJE_REAL,
            R1_REAL,
            R2_REAL,
            resultado_ejecucion=resultado_ejecucion
        )