
from pathlib import Path
import shutil
import subprocess
from datetime import datetime
import json

from modules.sequence_reader import obtener_resumen
from modules.quality_control import validar_pares


# ======================================================
# 1. VERIFICACIÓN DE SPADES
# ======================================================

def verificar_spades() -> str:
    """Comprueba que SPAdes esté instalado y disponible."""

    ruta = shutil.which("spades.py")

    if ruta is None:
        raise RuntimeError(
            "No se encontró SPAdes. "
            "Comprueba que esté instalado y disponible en PATH."
        )

    return ruta


def obtener_version_spades() -> str:
    """Obtiene la versión instalada de SPAdes."""

    ruta = verificar_spades()

    resultado = subprocess.run(
        [ruta, "--version"],
        capture_output=True,
        text=True,
        check=True
    )

    version = resultado.stdout.strip() or resultado.stderr.strip()

    if not version:
        raise RuntimeError(
            "No fue posible obtener la versión de SPAdes."
        )

    return version

# ======================================================
# 2. ENSAMBLAJE ILLUMINA CON SPADES
# ======================================================

def ejecutar_spades(
    ruta_r1: str | Path,
    ruta_r2: str | Path,
    directorio_salida: str | Path,
    threads: int = 4,
    memoria: int = 5,
) -> dict:
    """Ejecuta el ensamblaje de lecturas Illumina pareadas."""

    archivo_r1 = Path(ruta_r1).resolve()
    archivo_r2 = Path(ruta_r2).resolve()
    salida = Path(directorio_salida).resolve()

    if not isinstance(threads, int) or isinstance(threads, bool) or threads < 1:
        raise ValueError("threads debe ser un entero mayor o igual a 1.")

    if not isinstance(memoria, int) or isinstance(memoria, bool) or memoria < 1:
        raise ValueError("memoria debe ser un entero mayor o igual a 1.")

    cantidad_pares = validar_pares(archivo_r1, archivo_r2)

    if salida == archivo_r1 or salida == archivo_r2:
        raise ValueError("La salida no puede coincidir con un archivo de entrada.")

    if salida in archivo_r1.parents or salida in archivo_r2.parents:
        raise ValueError("La salida no puede contener los archivos originales.")

    if salida.exists():
        raise FileExistsError(
        f"El directorio de salida ya existe: {salida}. "
        "Selecciona una ruta nueva para conservar los resultados anteriores."
        )

    salida.parent.mkdir(parents=True, exist_ok=True)

    spades = verificar_spades()

    comando = [
        spades,
        "-1", str(archivo_r1),
        "-2", str(archivo_r2),
        "-o", str(salida),
        "-t", str(threads),
        "-m", str(memoria),
        "--careful"
    ]

    resultado = subprocess.run(
        comando,
        capture_output=True,
        text=True
    )

    if resultado.returncode != 0:
        raise RuntimeError(
            "SPAdes no pudo completar el ensamblaje.\n"
            f"Error:\n{resultado.stderr}"
        )

    contigs = salida / "contigs.fasta"
    scaffolds = salida / "scaffolds.fasta"

    if not contigs.is_file() or contigs.stat().st_size == 0:
        raise RuntimeError("SPAdes no generó un archivo contigs.fasta válido.")

    if not scaffolds.is_file() or scaffolds.stat().st_size == 0:
        raise RuntimeError("SPAdes no generó un archivo scaffolds.fasta válido.")

    return {
        "programa": "SPAdes",
        "version": obtener_version_spades(),
        "lecturas_pareadas": cantidad_pares,
        "threads": threads,
        "memoria_gb": memoria,
        "directorio_salida": str(salida),
        "contigs": str(contigs),
        "scaffolds": str(scaffolds),
        "estado": "completado"
    }

# ======================================================
# 3. ANÁLISIS DE CONTIGS Y SCAFFOLDS
# ======================================================

def calcular_n50(longitudes: list[int]) -> int:
    """Calcula el valor N50 de un conjunto de secuencias."""

    if not isinstance(longitudes, list):
        raise TypeError("Las longitudes deben proporcionarse como una lista.")

    if any(
        not isinstance(longitud, int)
        or isinstance(longitud, bool)
        or longitud <= 0
        for longitud in longitudes
    ):
        raise ValueError(
            "Todas las longitudes deben ser enteros positivos."
        )

    if not longitudes:
        return 0

    longitudes_ordenadas = sorted(longitudes, reverse=True)
    longitud_total = sum(longitudes_ordenadas)
    acumulado = 0

    for longitud in longitudes_ordenadas:
        acumulado += longitud

        if acumulado >= longitud_total / 2:
            return longitud

    return 0


def analizar_ensamblaje(ruta_fasta: str | Path) -> dict:
    """Calcula estadísticas generales de un ensamblaje FASTA."""

    archivo = Path(ruta_fasta)

    resumen = obtener_resumen(archivo)

    longitudes = []
    bases_ambiguas = 0

    from modules.sequence_reader import leer_secuencias

    for registro in leer_secuencias(archivo):
        secuencia = str(registro.seq).upper()

        longitudes.append(len(secuencia))
        bases_ambiguas += secuencia.count("N")

    return {
        "archivo": resumen["archivo"],
        "numero_secuencias": resumen["numero_secuencias"],
        "total_bases": resumen["total_bases"],
        "longitud_minima": resumen["longitud_minima"],
        "longitud_maxima": resumen["longitud_maxima"],
        "N50": calcular_n50(longitudes),
        "secuencias_mayores_500_pb": sum(
            longitud >= 500 for longitud in longitudes
        ),
        "secuencias_mayores_1000_pb": sum(
            longitud >= 1000 for longitud in longitudes
        ),
        "bases_ambiguas": bases_ambiguas
    }

# ======================================================
# 4. GENERACIÓN DEL REPORTE DE ENSAMBLAJE
# ======================================================

def guardar_reporte_ensamblaje(
    directorio_ensamblaje: str | Path,
    ruta_r1: str | Path,
    ruta_r2: str | Path,
    threads: int = 4,
    memoria: int = 5,
    resultado_ejecucion: dict | None = None
) -> dict:
    """Genera y guarda un reporte JSON del ensamblaje."""

    directorio = Path(directorio_ensamblaje)

    # --------------------------------------------------
    # 1. VALIDACIÓN DE PARÁMETROS
    # --------------------------------------------------

    if not isinstance(threads, int) or isinstance(threads, bool) or threads < 1:
        raise ValueError("threads debe ser un entero mayor o igual a 1.")

    if not isinstance(memoria, int) or isinstance(memoria, bool) or memoria < 1:
        raise ValueError("memoria debe ser un entero mayor o igual a 1.")

    # --------------------------------------------------
    # 2. VALIDACIÓN DEL RESULTADO DE EJECUCIÓN
    # --------------------------------------------------

    if resultado_ejecucion is not None:

        if not isinstance(resultado_ejecucion, dict):
            raise TypeError(
                "resultado_ejecucion debe ser un diccionario."
            )

        if resultado_ejecucion.get("estado") != "completado":
            raise ValueError(
                "La ejecución de SPAdes no figura como completada."
            )

        if "threads" not in resultado_ejecucion:
            raise ValueError(
                "No se encontraron los threads de la ejecución."
            )

        if "memoria_gb" not in resultado_ejecucion:
            raise ValueError(
                "No se encontró la memoria utilizada en la ejecución."
            )

        threads = resultado_ejecucion["threads"]
        memoria = resultado_ejecucion["memoria_gb"]

        if not isinstance(threads, int) or isinstance(threads, bool) or threads < 1:
            raise ValueError("Los threads de ejecución no son válidos.")

        if not isinstance(memoria, int) or isinstance(memoria, bool) or memoria < 1:
            raise ValueError("La memoria de ejecución no es válida.")

        if Path(resultado_ejecucion.get("directorio_salida", "")).resolve() != directorio.resolve():
            raise ValueError(
                "El directorio del resultado de ejecución no coincide "
                "con el directorio del reporte."
            )

    # --------------------------------------------------
    # 3. VALIDACIÓN DEL DIRECTORIO
    # --------------------------------------------------

    if not directorio.is_dir():
        raise NotADirectoryError(
            f"No existe el directorio de ensamblaje: {directorio}"
        )

    archivo_contigs = directorio / "contigs.fasta"
    archivo_scaffolds = directorio / "scaffolds.fasta"
    archivo_advertencias = directorio / "warnings.log"

    if not archivo_contigs.is_file():
        raise FileNotFoundError(
            f"No se encontró: {archivo_contigs}"
        )

    if not archivo_scaffolds.is_file():
        raise FileNotFoundError(
            f"No se encontró: {archivo_scaffolds}"
        )

    # --------------------------------------------------
    # 4. VALIDACIÓN DE LECTURAS
    # --------------------------------------------------

    cantidad_pares = validar_pares(ruta_r1, ruta_r2)

    # --------------------------------------------------
    # 5. ANÁLISIS DEL ENSAMBLAJE
    # --------------------------------------------------

    estadisticas_contigs = analizar_ensamblaje(
        archivo_contigs
    )

    estadisticas_scaffolds = analizar_ensamblaje(
        archivo_scaffolds
    )

    # --------------------------------------------------
    # 6. RECOPILACIÓN DE ADVERTENCIAS
    # --------------------------------------------------

    advertencias = []

    if archivo_advertencias.is_file():
        advertencias = [
            linea.strip()
            for linea in archivo_advertencias.read_text(
                encoding="utf-8"
            ).splitlines()
            if "WARN" in linea
        ]

    # --------------------------------------------------
    # 7. GENERACIÓN DEL REPORTE
    # --------------------------------------------------

    reporte = {
        "fecha_analisis": datetime.now().astimezone().isoformat(),
        "programa": "SPAdes",
        "version": (
            resultado_ejecucion["version"]
            if resultado_ejecucion is not None
            else obtener_version_spades()
        ),
        "tecnologia": "Illumina paired-end",
        "parametros": {
            "threads": threads,
            "memoria_gb": memoria,
            "modo_cuidadoso": True,
            "seleccion_kmers": "automatica"
        },
        "lecturas": {
            "R1": str(Path(ruta_r1).resolve()),
            "R2": str(Path(ruta_r2).resolve()),
            "pares": cantidad_pares
        },
        "ensamblaje": {
            "contigs": estadisticas_contigs,
            "scaffolds": estadisticas_scaffolds
        },
        "advertencias": advertencias,
        "estado": "analizado"
    }

    # --------------------------------------------------
    # 8. GUARDADO DEL REPORTE
    # --------------------------------------------------

    ruta_reporte = directorio / "assembly_summary.json"

    with ruta_reporte.open("w", encoding="utf-8") as archivo:
        json.dump(
            reporte,
            archivo,
            indent=4,
            ensure_ascii=False
        )

    return reporte