
import shutil
import subprocess
from pathlib import Path

from modules.sequence_reader import obtener_resumen


MODOS_FLYE = {
    "nanopore_raw": "--nano-raw",
    "nanopore_hq": "--nano-hq",
    "nanopore_corregido": "--nano-corr",
    "pacbio_clr": "--pacbio-raw",
    "pacbio_hifi": "--pacbio-hifi",
    "pacbio_corregido": "--pacbio-corr"
}


def verificar_flye() -> str:
    """Comprueba que Flye esté instalado y disponible."""

    ruta = shutil.which("flye")

    if ruta is None:
        raise RuntimeError(
            "Flye no está instalado o no está disponible en PATH."
        )

    return ruta


def obtener_version_flye() -> str:
    """Obtiene la versión instalada de Flye."""

    ruta = verificar_flye()

    resultado = subprocess.run(
        [ruta, "--version"],
        capture_output=True,
        text=True,
        check=True
    )

    version = resultado.stdout.strip()

    if not version:
        version = resultado.stderr.strip()

    if not version:
        raise RuntimeError(
            "No fue posible obtener la versión de Flye."
        )

    return version


def validar_lecturas_largas(ruta_lecturas: str) -> dict:
    """Valida que el archivo contenga lecturas FASTA o FASTQ."""

    ruta = Path(ruta_lecturas).resolve()

    if not ruta.is_file():
        raise FileNotFoundError(
            f"No existe el archivo de lecturas: {ruta}"
        )

    resumen = obtener_resumen(ruta)

    if resumen["formato"].upper() not in ("FASTQ", "FASTA"):
        raise ValueError(
            "Las lecturas deben estar en formato FASTQ o FASTA."
        )

    if resumen["numero_secuencias"] == 0:
        raise ValueError("El archivo no contiene lecturas.")

    return resumen


def obtener_modo_flye(tecnologia: str) -> str:
    """Obtiene el parámetro de Flye según la tecnología."""

    if not isinstance(tecnologia, str):
        raise TypeError("La tecnología debe ser una cadena de texto.")

    tecnologia = tecnologia.strip().lower()

    if tecnologia not in MODOS_FLYE:
        raise ValueError(
            f"Tecnología no compatible: {tecnologia}. "
            f"Opciones disponibles: {', '.join(MODOS_FLYE)}"
        )

    return MODOS_FLYE[tecnologia]


def validar_parametros_ensamblaje(
    threads: int,
    iteraciones: int
) -> None:
    """Valida los parámetros numéricos de Flye."""

    if not isinstance(threads, int) or isinstance(threads, bool):
        raise TypeError("threads debe ser un número entero.")

    if threads < 1:
        raise ValueError("threads debe ser como mínimo 1.")

    if not isinstance(iteraciones, int) or isinstance(iteraciones, bool):
        raise TypeError("iteraciones debe ser un número entero.")

    if iteraciones < 1:
        raise ValueError("iteraciones debe ser como mínimo 1.")


def ejecutar_flye(
    ruta_lecturas: str,
    tecnologia: str,
    directorio_salida: str,
    threads: int = 4,
    iteraciones: int = 1,
    tamano_genoma: str | None = None,
    asm_coverage: int | None = None
) -> dict:
    """Ejecuta el ensamblaje de lecturas largas con Flye."""

    ruta_lecturas = Path(ruta_lecturas).resolve()
    directorio_salida = Path(directorio_salida).resolve()

    resumen = validar_lecturas_largas(str(ruta_lecturas))
    modo = obtener_modo_flye(tecnologia)

    validar_parametros_ensamblaje(threads, iteraciones)

    if asm_coverage is not None:
        if (
            not isinstance(asm_coverage, int)
            or isinstance(asm_coverage, bool)
        ):
            raise TypeError(
                "asm_coverage debe ser un número entero."
            )

        if asm_coverage < 1:
            raise ValueError(
                "asm_coverage debe ser como mínimo 1."
            )
    
    tecnologia = tecnologia.strip().lower()

    if ruta_lecturas.is_relative_to(directorio_salida):
        raise ValueError(
            "El directorio de salida no puede contener las lecturas originales."
        )

    if directorio_salida.exists():
        raise FileExistsError(
            f"El directorio de salida ya existe: {directorio_salida}"
        )

    ruta_flye = verificar_flye()
    version = obtener_version_flye()

    comando = [
        ruta_flye,
        modo,
        str(ruta_lecturas),
        "--out-dir",
        str(directorio_salida),
        "--threads",
        str(threads),
        "--iterations",
        str(iteraciones)
    ]

    if tamano_genoma is not None:
        comando.extend(["--genome-size", tamano_genoma])

    if asm_coverage is not None:
        comando.extend(["--asm-coverage", str(asm_coverage)])

    directorio_salida.parent.mkdir(parents=True, exist_ok=True)

    resultado = subprocess.run(
        comando,
        capture_output=True,
        text=True
    )

    if resultado.returncode != 0:
        raise RuntimeError(
            f"Flye terminó con error:\n{resultado.stderr}"
        )

    ruta_ensamblaje = directorio_salida / "assembly.fasta"

    if (
        not ruta_ensamblaje.is_file()
        or ruta_ensamblaje.stat().st_size == 0
    ):
        raise RuntimeError(
            "Flye terminó, pero no generó assembly.fasta válido."
        )

    return {
        "programa": "Flye",
        "version": version,
        "tecnologia": tecnologia,
        "modo": modo,
        "lecturas": str(ruta_lecturas),
        "resumen_lecturas": resumen,
        "threads": threads,
        "iteraciones": iteraciones,
        "tamano_genoma_estimado": tamano_genoma,
        "asm_coverage": asm_coverage,
        "directorio_salida": str(directorio_salida),
        "ensamblaje": str(ruta_ensamblaje),
        "estado": "completado"
    }