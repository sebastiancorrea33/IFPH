
from pathlib import Path
from itertools import zip_longest
from datetime import datetime
import gzip
import json
import shutil
import subprocess

from Bio import SeqIO

from modules.sequence_reader import detectar_formato


# ======================================================
# 1. VERIFICACIÓN DE HERRAMIENTAS
# ======================================================

def verificar_herramientas() -> dict:
    """Comprueba que FastQC y fastp estén disponibles."""

    herramientas = ("fastqc", "fastp")
    rutas = {}

    for herramienta in herramientas:
        ruta = shutil.which(herramienta)

        if ruta is None:
            raise RuntimeError(
                f"No se encontró {herramienta}. "
                "Comprueba que esté instalado y disponible en PATH."
            )

        rutas[herramienta] = ruta

    return rutas


def obtener_versiones() -> dict:
    """Obtiene las versiones de las herramientas externas."""

    herramientas = verificar_herramientas()
    versiones = {}

    for herramienta, ruta in herramientas.items():
        resultado = subprocess.run(
            [ruta, "--version"],
            capture_output=True,
            text=True,
            check=True
        )

        versiones[herramienta] = (
            resultado.stdout.strip()
            or resultado.stderr.strip()
        )

    return versiones


# ======================================================
# 2. LECTURA Y VALIDACIÓN DE FASTQ
# ======================================================

def _abrir_fastq(ruta: Path):
    """Abre un FASTQ normal o comprimido en formato gzip."""

    if ruta.name.lower().endswith(".gz"):
        return gzip.open(ruta, "rt")

    return ruta.open("rt")



def validar_fastq(ruta: str | Path) -> int:
    """Comprueba que un FASTQ sea legible y contenga secuencias."""

    archivo = Path(ruta)

    if not archivo.is_file():
        raise FileNotFoundError(
            f"No existe el archivo: {archivo}"
        )

    if detectar_formato(archivo) != "fastq":
        raise ValueError(
            f"El archivo no es FASTQ: {archivo.name}"
        )

    cantidad = 0

    try:
        with _abrir_fastq(archivo) as handle:
            for registro in SeqIO.parse(handle, "fastq"):
                cantidad += 1

    except (ValueError, OSError, UnicodeDecodeError) as error:
        raise ValueError(
            f"FASTQ inválido ({archivo.name}): {error}"
        ) from error

    if cantidad == 0:
        raise ValueError(
            f"No se encontraron lecturas en {archivo.name}"
        )

    return cantidad

def _normalizar_id(identificador: str) -> str:
    """Normaliza identificadores que terminan en /1 o /2."""

    identificador = identificador.split()[0]

    if identificador.endswith(("/1", "/2")):
        identificador = identificador[:-2]

    return identificador


def validar_pares(
    ruta_r1: str | Path,
    ruta_r2: str | Path
) -> int:
    """Comprueba que dos FASTQ pareados estén sincronizados."""

    archivo_r1 = Path(ruta_r1)
    archivo_r2 = Path(ruta_r2)

    cantidad_r1 = validar_fastq(archivo_r1)
    cantidad_r2 = validar_fastq(archivo_r2)

    if cantidad_r1 != cantidad_r2:
        raise ValueError(
            "Los archivos tienen diferente número de lecturas: "
            f"R1={cantidad_r1}, R2={cantidad_r2}"
        )

    with _abrir_fastq(archivo_r1) as handle_r1, \
         _abrir_fastq(archivo_r2) as handle_r2:

        registros_r1 = SeqIO.parse(handle_r1, "fastq")
        registros_r2 = SeqIO.parse(handle_r2, "fastq")

        for numero, (r1, r2) in enumerate(
            zip_longest(registros_r1, registros_r2),
            start=1
        ):

            if r1 is None or r2 is None:
                raise ValueError(
                    "Los archivos tienen diferente número de lecturas."
                )

            id_r1 = _normalizar_id(r1.id)
            id_r2 = _normalizar_id(r2.id)

            if id_r1 != id_r2:
                raise ValueError(
                    f"Lecturas desincronizadas en el par {numero}: "
                    f"R1={r1.id}, R2={r2.id}"
                )

    return cantidad_r1


# ======================================================
# 3. EJECUCIÓN DE PROGRAMAS EXTERNOS
# ======================================================

def _ejecutar_comando(comando: list[str]) -> None:
    """Ejecuta un programa externo y detiene el proceso si falla."""

    subprocess.run(comando, check=True)



def ejecutar_fastqc(
    archivos: list[Path],
    directorio_salida: Path,
    threads: int,
    ejecutable: str
) -> None:
    """Ejecuta FastQC sobre uno o varios archivos."""

    directorio_salida.mkdir(
        parents=True,
        exist_ok=True
    )

    comando = [
        ejecutable,
        "--threads", str(threads),
        "--outdir", str(directorio_salida),
        *[str(archivo) for archivo in archivos]
    ]

    _ejecutar_comando(comando)

# ======================================================
# 4. PROCESAMIENTO DE LECTURAS PAIRED-END
# ======================================================

def _validar_estadisticas_fastp(
    estadisticas_fastp: dict,
    pares_finales: int
) -> None:
    """Valida la estructura y consistencia del reporte de fastp."""

    if not isinstance(estadisticas_fastp, dict):
        raise RuntimeError(
            "El reporte JSON de fastp no contiene un objeto válido."
        )

    claves_requeridas = (
        "summary",
        "read1_before_filtering",
        "read2_before_filtering",
        "read1_after_filtering",
        "read2_after_filtering"
    )

    if not all(
        clave in estadisticas_fastp
        for clave in claves_requeridas
    ):
        raise RuntimeError(
            "El reporte JSON de fastp no contiene "
            "todas las estadísticas esperadas."
        )

    for clave in claves_requeridas[1:]:
        if not isinstance(estadisticas_fastp[clave], dict):
            raise RuntimeError(
                f"Las estadísticas '{clave}' de fastp no son válidas."
            )

    resumen_fastp = estadisticas_fastp["summary"]

    if not isinstance(resumen_fastp, dict):
        raise RuntimeError(
            "El resumen estadístico de fastp no es válido."
        )

    estadisticas_finales = resumen_fastp.get("after_filtering")

    if not isinstance(estadisticas_finales, dict):
        raise RuntimeError(
            "Las estadísticas finales de fastp no son válidas."
        )

    pares_fastp = estadisticas_finales.get("total_reads")

    if (
        not isinstance(pares_fastp, int)
        or isinstance(pares_fastp, bool)
        or pares_fastp < 0
    ):
        raise RuntimeError(
            "El número de lecturas reportado por fastp no es válido."
        )

    if pares_fastp != pares_finales * 2:
        raise RuntimeError(
            "Las estadísticas de fastp no coinciden con "
            "el número de lecturas pareadas validadas."
        )

def procesar_pareadas(
    ruta_r1: str | Path,
    ruta_r2: str | Path,
    nombre_muestra: str,
    directorio_salida: str | Path = "results/ifph_quality_control",
    threads: int = 2,
    calidad_minima: int = 20,
    longitud_minima: int = 50,
    sobrescribir: bool = False
) -> dict:
    """
    Ejecuta el control de calidad y preprocesamiento de
    lecturas paired-end mediante FastQC y fastp.

    Genera:
    - FastQC antes del procesamiento.
    - Lecturas limpias mediante fastp.
    - FastQC después del procesamiento.
    - Reportes HTML y JSON.
    - Resumen de resultados y parámetros.
    """

  
    # --------------------------------------------------
    # 4.1. Validar parámetros
    # --------------------------------------------------

    if (
        not isinstance(nombre_muestra, str)
        or not nombre_muestra.strip()
        or Path(nombre_muestra).name != nombre_muestra
        or nombre_muestra in (".", "..")
    ):
        raise ValueError("Nombre de muestra no válido.")

    if (
        not isinstance(threads, int)
        or isinstance(threads, bool)
        or threads < 1
    ):
        raise ValueError(
            "threads debe ser un número entero mayor o igual a 1."
        )

    if (
        not isinstance(calidad_minima, int)
        or isinstance(calidad_minima, bool)
        or not 0 <= calidad_minima <= 40
    ):
        raise ValueError(
            "calidad_minima debe ser un entero entre 0 y 40."
        )

    if (
        not isinstance(longitud_minima, int)
        or isinstance(longitud_minima, bool)
        or longitud_minima < 1
    ):
        raise ValueError(
            "longitud_minima debe ser un entero mayor o igual a 1."
        )
    if not isinstance(sobrescribir, bool):
        raise ValueError(
            "sobrescribir debe ser un valor booleano (True o False)."
        )
    # --------------------------------------------------
    # 4.2. Preparar archivos de entrada
    # --------------------------------------------------

    archivo_r1 = Path(ruta_r1).resolve()
    archivo_r2 = Path(ruta_r2).resolve()

    if archivo_r1 == archivo_r2:
        raise ValueError(
            "R1 y R2 deben ser archivos diferentes."
        )

    # --------------------------------------------------
    # 4.3. Verificar herramientas
    # --------------------------------------------------

    herramientas = verificar_herramientas()

    # --------------------------------------------------
    # 4.4. Validar lecturas originales
    # --------------------------------------------------

    pares_iniciales = validar_pares(
        archivo_r1,
        archivo_r2
    )

    
    # --------------------------------------------------
    # 4.5. Preparar directorios de resultados
    # --------------------------------------------------

    raiz = (
        Path(directorio_salida).resolve()
        / nombre_muestra
    ).resolve()

    # Evitar que el directorio de resultados contenga
    # alguno de los archivos FASTQ originales.
    for archivo_entrada in (archivo_r1, archivo_r2):

        try:
            archivo_entrada.relative_to(raiz)

        except ValueError:
            pass

        else:
            raise ValueError(
                "El directorio de resultados contiene "
                f"un archivo FASTQ original: {archivo_entrada}. "
                "Selecciona otra ubicación de salida."
            )

    if raiz.exists():

        if not raiz.is_dir():
            raise NotADirectoryError(
                f"La ruta de salida no es un directorio: {raiz}"
            )

        if any(raiz.iterdir()):

            if not sobrescribir:
                raise FileExistsError(
                    f"Ya existen resultados en {raiz}. "
                    "Utiliza otra carpeta o sobrescribir=True."
                )

            # Elimina únicamente el directorio de esta muestra.
            shutil.rmtree(raiz)

    directorio_fastqc_inicial = raiz / "fastqc_before"
    directorio_fastqc_final = raiz / "fastqc_after"
    directorio_fastp = raiz / "fastp"
    directorio_limpios = raiz / "trimmed"

    for directorio in (
        directorio_fastqc_inicial,
        directorio_fastqc_final,
        directorio_fastp,
        directorio_limpios
    ):
        directorio.mkdir(
            parents=True,
            exist_ok=True
        )

    # --------------------------------------------------
    # 4.6. Definir archivos de salida
    # --------------------------------------------------

    salida_r1 = (
        directorio_limpios
        / f"{nombre_muestra}_R1_clean.fastq"
    )

    salida_r2 = (
        directorio_limpios
        / f"{nombre_muestra}_R2_clean.fastq"
    )

    reporte_html = (
        directorio_fastp / "fastp_report.html"
    )

    reporte_json = (
        directorio_fastp / "fastp_report.json"
    )

    # --------------------------------------------------
    # 4.7. FastQC antes del procesamiento
    # --------------------------------------------------

    ejecutar_fastqc(
        [archivo_r1, archivo_r2],
        directorio_fastqc_inicial,
        threads,
        herramientas["fastqc"]
    )

    # --------------------------------------------------
    # 4.8. Procesamiento con fastp
    # --------------------------------------------------

    comando_fastp = [
        herramientas["fastp"],
        "-i", str(archivo_r1),
        "-I", str(archivo_r2),
        "-o", str(salida_r1),
        "-O", str(salida_r2),
        "--detect_adapter_for_pe",
        "--cut_tail",
        "--cut_tail_window_size", "4",
        "--cut_tail_mean_quality", str(calidad_minima),
        "--qualified_quality_phred", str(calidad_minima),
        "--length_required", str(longitud_minima),
        "--thread", str(threads),
        "--html", str(reporte_html),
        "--json", str(reporte_json),
        "--report_title", f"IFPH - {nombre_muestra}"
    ]

    _ejecutar_comando(comando_fastp)

    # --------------------------------------------------
    # 4.8.1. Verificar archivos generados por fastp
    # --------------------------------------------------

    archivos_generados = (
        salida_r1,
        salida_r2,
        reporte_html,
        reporte_json
    )

    for archivo in archivos_generados:

        if not archivo.is_file():
            raise RuntimeError(
                f"No se generó el archivo esperado: {archivo}"
            )

        if archivo.stat().st_size == 0:
            raise RuntimeError(
                f"El archivo generado está vacío: {archivo}"
            )
        
    # --------------------------------------------------
    # 4.9. Validar lecturas procesadas
    # --------------------------------------------------

    pares_finales = validar_pares(
        salida_r1,
        salida_r2
    )

    if pares_finales > pares_iniciales:
        raise RuntimeError(
            "El número de pares finales supera "
            "al número inicial."
        )

    pares_descartados = (
        pares_iniciales - pares_finales
    )

    porcentaje_retencion = (
        pares_finales / pares_iniciales * 100
        if pares_iniciales > 0 else 0
    )

    # --------------------------------------------------
    # 4.10. FastQC después del procesamiento
    # --------------------------------------------------

    ejecutar_fastqc(
        [salida_r1, salida_r2],
        directorio_fastqc_final,
        threads,
        herramientas["fastqc"]
    )

    # --------------------------------------------------
    # 4.11. Leer y validar estadísticas de fastp
    # --------------------------------------------------

    try:
        with reporte_json.open(
            "r",
            encoding="utf-8"
        ) as handle:

            estadisticas_fastp = json.load(handle)

    except (OSError, json.JSONDecodeError) as error:
        raise RuntimeError(
            f"No fue posible leer el reporte JSON de fastp: {error}"
        ) from error

    _validar_estadisticas_fastp(
     estadisticas_fastp,
     pares_finales
    )
    # --------------------------------------------------
    # 4.12. Obtener versiones de herramientas
    # --------------------------------------------------

    versiones = obtener_versiones()

    # --------------------------------------------------
    # 4.13. Construir resumen
    # --------------------------------------------------

    resumen = {
        "muestra": nombre_muestra,

        "fecha_ejecucion": (
            datetime.now().astimezone().isoformat()
        ),

        "versiones": versiones,

        "parametros": {
            "threads": threads,
            "calidad_minima": calidad_minima,
            "longitud_minima": longitud_minima,
            "deteccion_adaptadores_paired_end": True,
            "recorte_terminal": True,
            "ventana_recorte": 4
        },

        "pares_iniciales": pares_iniciales,
        "pares_finales": pares_finales,
        "pares_descartados": pares_descartados,

        "porcentaje_retencion": round(
            porcentaje_retencion,
            2
        ),

        "validacion_paired_end": "PASS",

        "archivos": {
            "original_R1": str(archivo_r1),
            "original_R2": str(archivo_r2),
            "limpio_R1": str(salida_r1),
            "limpio_R2": str(salida_r2),
            "reporte_fastp_html": str(reporte_html),
            "reporte_fastp_json": str(reporte_json),
            "fastqc_inicial": str(directorio_fastqc_inicial),
            "fastqc_final": str(directorio_fastqc_final)
        },

        "estadisticas_fastp": estadisticas_fastp
    }

    # --------------------------------------------------
    # 4.14. Guardar resumen JSON
    # --------------------------------------------------

    archivo_resumen = (
        raiz / "quality_control_summary.json"
    )

    with archivo_resumen.open(
        "w",
        encoding="utf-8"
    ) as handle:

        json.dump(
            resumen,
            handle,
            indent=4,
            ensure_ascii=False
        )

    return resumen