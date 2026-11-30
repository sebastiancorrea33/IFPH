import json
import shutil
import subprocess
from datetime import datetime
from pathlib import Path


from modules.sequence_reader import obtener_resumen
from modules.quality_control import validar_pares


# ======================================================
# 1. VERIFICACIÓN DE HERRAMIENTAS
# ======================================================

def verificar_herramientas() -> dict:
    herramientas = {
        "bowtie2": "bowtie2",
        "bowtie2-build": "bowtie2-build",
        "minimap2": "minimap2",
        "samtools": "samtools"
    }

    disponibles = {
        nombre: shutil.which(comando)
        for nombre, comando in herramientas.items()
    }

    faltantes = [
        nombre for nombre, ruta in disponibles.items()
        if ruta is None
    ]

    if faltantes:
        raise RuntimeError(
            f"Herramientas no disponibles: {', '.join(faltantes)}"
        )

    return disponibles


def obtener_versiones() -> dict:
    herramientas = verificar_herramientas()

    comandos = {
        "bowtie2": [herramientas["bowtie2"], "--version"],
        "minimap2": [herramientas["minimap2"], "--version"],
        "samtools": [herramientas["samtools"], "--version"]
    }

    versiones = {}

    for nombre, comando in comandos.items():
        resultado = subprocess.run(
            comando,
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            check=True
        )
    
        salida = resultado.stdout.strip() or resultado.stderr.strip()
        versiones[nombre] = salida.splitlines()[0]

    return versiones


# ======================================================
# 2. VALIDACIÓN DE ENTRADAS
# ======================================================

def validar_referencia(ruta_referencia: str) -> dict:
    ruta = Path(ruta_referencia).resolve()

    if not ruta.is_file():
        raise FileNotFoundError(
            f"No existe la referencia: {ruta}"
        )

    resumen = obtener_resumen(str(ruta))

    if resumen["formato"].upper() != "FASTA":
        raise ValueError("La referencia debe estar en formato FASTA.")

    if resumen["numero_secuencias"] == 0:
        raise ValueError("La referencia no contiene secuencias.")

    return resumen


def validar_lecturas(ruta_lecturas: str) -> dict:
    ruta = Path(ruta_lecturas).resolve()

    if not ruta.is_file():
        raise FileNotFoundError(
            f"No existe el archivo de lecturas: {ruta}"
        )

    resumen = obtener_resumen(str(ruta))

    if resumen["formato"].upper() != "FASTQ":
        raise ValueError("Las lecturas deben estar en formato FASTQ.")

    if resumen["numero_secuencias"] == 0:
        raise ValueError("El archivo FASTQ está vacío.")

    return resumen


def _validar_threads(threads: int) -> None:
    if not isinstance(threads, int) or isinstance(threads, bool):
        raise TypeError("threads debe ser un entero.")

    if threads < 1:
        raise ValueError("threads debe ser como mínimo 1.")


# ======================================================
# 3. CONSTRUCCIÓN DEL ÍNDICE BOWTIE2
# ======================================================

def construir_indice_bowtie2(
    ruta_referencia: str,
    prefijo_indice: str,
    sobrescribir: bool = False
) -> str:

    validar_referencia(ruta_referencia)
    herramientas = verificar_herramientas()

    prefijo = Path(prefijo_indice).resolve()
    prefijo.parent.mkdir(parents=True, exist_ok=True)

    extensiones = [
        ".1.bt2", ".2.bt2", ".3.bt2",
        ".4.bt2", ".rev.1.bt2", ".rev.2.bt2",
        ".1.bt2l", ".2.bt2l", ".3.bt2l",
        ".4.bt2l", ".rev.1.bt2l", ".rev.2.bt2l"
    ]

    indices_bt2 = [
    Path(str(prefijo) + extension)
    for extension in extensiones[:6]
    ]

    indices_bt2l = [
        Path(str(prefijo) + extension)
        for extension in extensiones[6:]
    ]

    if not sobrescribir:
        existen_indices = any(
            archivo.exists()
            for archivo in indices_bt2 + indices_bt2l
        )

        if existen_indices:
            indice_bt2_completo = all(
                archivo.is_file() for archivo in indices_bt2
            )

            indice_bt2l_completo = all(
                archivo.is_file() for archivo in indices_bt2l
            )

            if indice_bt2_completo or indice_bt2l_completo:
                return str(prefijo)

            raise FileExistsError(
                "Existe un índice Bowtie2 incompleto. "
                "Usa sobrescribir=True para reconstruirlo."
            )

    if sobrescribir:
        for extension in extensiones:
            archivo = Path(str(prefijo) + extension)
            if archivo.exists():
                archivo.unlink()

    comando = [
        herramientas["bowtie2-build"],
        str(Path(ruta_referencia).resolve()),
        str(prefijo)
    ]

    resultado = subprocess.run(
        comando,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        check=True
    )

    if resultado.returncode != 0:
        raise RuntimeError(
            f"Error construyendo índice Bowtie2:\n{resultado.stderr}"
        )

    if not all(
        Path(str(prefijo) + extension).is_file()
        for extension in extensiones[:6]
    ) and not all(
        Path(str(prefijo) + extension).is_file()
        for extension in extensiones[6:]
    ):
        raise RuntimeError("Bowtie2 no generó un índice completo.")

    return str(prefijo)


# ======================================================
# 4. EXTRACCIÓN DE LECTURAS ILLUMINA NO ALINEADAS
# ======================================================

def filtrar_illumina(
    ruta_r1: str,
    ruta_r2: str,
    ruta_referencia: str,
    directorio_salida: str,
    threads: int = 2,
    sobrescribir: bool = False
) -> dict:

    validar_pares(ruta_r1, ruta_r2)
    resumen_referencia = validar_referencia(ruta_referencia)
    _validar_threads(threads)

    herramientas = verificar_herramientas()
    versiones = obtener_versiones()

    r1 = Path(ruta_r1).resolve()
    r2 = Path(ruta_r2).resolve()
    salida = Path(directorio_salida).resolve()

    if (
        salida in r1.parents
        or salida in r2.parents
        or salida in Path(ruta_referencia).resolve().parents
    ):
        raise ValueError(
            "El directorio de salida no puede contener las lecturas "
            "ni la referencia."
        )

    if salida.exists():
        if not sobrescribir:
            raise FileExistsError(
                f"El directorio de salida ya existe: {salida}"
            )

        shutil.rmtree(salida)

    salida.mkdir(parents=True, exist_ok=True)

    indice = salida / "host_index" / "host"
    construir_indice_bowtie2(
        ruta_referencia,
        str(indice)
    )

    sam = salida / "alineamiento.sam"
    bam = salida / "alineamiento.bam"
    bam_no_alineado = salida / "no_alineados.bam"

    clean_r1 = salida / "clean_R1.fastq"
    clean_r2 = salida / "clean_R2.fastq"

    comando_bowtie = [
        herramientas["bowtie2"],
        "-x", str(indice),
        "-1", str(r1),
        "-2", str(r2),
        "-p", str(threads),
        "-S", str(sam)
    ]

    resultado = subprocess.run(
        comando_bowtie,
        capture_output=True,
        text=True
    )

    if resultado.returncode != 0:
        raise RuntimeError(
            f"Error en Bowtie2:\n{resultado.stderr}"
        )

    with open(salida / "bowtie2.log", "w") as archivo:
        archivo.write(resultado.stderr)

    subprocess.run(
        [
            herramientas["samtools"],
            "view", "-b",
            "-o", str(bam),
            str(sam)
        ],
        capture_output=True,
        text=True,
        check=True
    )

    subprocess.run(
        [
            herramientas["samtools"],
            "view", "-b",
            "-f", "12",
            "-F", "2304",
            "-o", str(bam_no_alineado),
            str(bam)
        ],
        capture_output=True,
        text=True,
        check=True
    )

    subprocess.run(
        [
            herramientas["samtools"],
            "fastq",
            "-n",
            "-1", str(clean_r1),
            "-2", str(clean_r2),
            "-0", "/dev/null",
            "-s", "/dev/null",
            str(bam_no_alineado)
        ],
        capture_output=True,
        text=True,
        check=True
    )

    resumen_r1 = obtener_resumen(str(clean_r1))
    resumen_r2 = obtener_resumen(str(clean_r2))

    if resumen_r1["numero_secuencias"] != resumen_r2["numero_secuencias"]:
        raise RuntimeError(
            "El filtrado produjo cantidades diferentes de lecturas R1 y R2."
        )

    sam.unlink(missing_ok=True)

    informe = {
        "fecha_analisis": datetime.now().astimezone().isoformat(),
        "programa": "Bowtie2 + Samtools",
        "versiones": versiones,
        "tecnologia": "Illumina paired-end",
        "referencia": str(Path(ruta_referencia).resolve()),
        "resumen_referencia": resumen_referencia,
        "lecturas_originales": {
            "R1": str(r1),
            "R2": str(r2)
        },
        "pares_no_alineados": resumen_r1["numero_secuencias"],
        "bases_R1": resumen_r1["total_bases"],
        "bases_R2": resumen_r2["total_bases"],
        "salidas": {
            "R1": str(clean_r1),
            "R2": str(clean_r2),
            "bam": str(bam)
        },
        "estado": "completado"
    }

    with open(salida / "host_filter_summary.json", "w") as archivo:
        json.dump(informe, archivo, indent=4, ensure_ascii=False)

    return informe


# ======================================================
# 5. EXTRACCIÓN DE LECTURAS LARGAS NO ALINEADAS
# ======================================================

def filtrar_lecturas_largas(
    ruta_lecturas: str,
    ruta_referencia: str,
    tecnologia: str,
    directorio_salida: str,
    threads: int = 2,
    sobrescribir: bool = False
) -> dict:

    resumen_lecturas = validar_lecturas(ruta_lecturas)
    resumen_referencia = validar_referencia(ruta_referencia)
    _validar_threads(threads)

    if not isinstance(tecnologia, str):
        raise TypeError("tecnologia debe ser una cadena de texto.")

    tecnologia = tecnologia.strip().lower()

    if not tecnologia:
        raise ValueError("Debe especificarse una tecnología de secuenciación.")

    presets = {
        "nanopore": "map-ont",
        "nanopore_raw": "map-ont",
        "pacbio_clr": "map-pb",
        "pacbio_hifi": "map-hifi"
    }

    if tecnologia not in presets:
        raise ValueError(
            f"Tecnología no compatible: {tecnologia}"
        )

    herramientas = verificar_herramientas()
    versiones = obtener_versiones()

    lecturas = Path(ruta_lecturas).resolve()
    referencia = Path(ruta_referencia).resolve()
    salida = Path(directorio_salida).resolve()

    if (
        salida in lecturas.parents
        or salida in referencia.parents
    ):
        raise ValueError(
            "El directorio de salida no puede contener "
            "las lecturas originales ni la referencia."
    )

    if salida.exists():
        if not sobrescribir:
            raise FileExistsError(
                f"El directorio de salida ya existe: {salida}"
            )

        shutil.rmtree(salida)

    salida.mkdir(parents=True, exist_ok=True)
    bam = salida / "alineamiento.bam"
    clean_fastq = salida / "lecturas_no_hospedante.fastq"

    comando_minimap = [
        herramientas["minimap2"],
        "-ax", presets[tecnologia],
        "-t", str(threads),
        str(referencia),
        str(lecturas)
    ]

    with open(salida / "minimap2.log", "w") as registro_minimap:
        alineamiento = subprocess.Popen(
            comando_minimap,
           stdout=subprocess.PIPE,
            stderr=registro_minimap
        )

        conversion = subprocess.run(
            [
                herramientas["samtools"],
                "view",
                "-b",
                "-o", str(bam),
                "-"
            ],
            stdin=alineamiento.stdout,
            capture_output=True
        )

        alineamiento.stdout.close()
        codigo_minimap = alineamiento.wait()

    if codigo_minimap != 0 or conversion.returncode != 0:
        raise RuntimeError(
            "Error durante el alineamiento minimap2/Samtools:\n"
            f"Revisa el registro: {salida / 'minimap2.log'}\n"
            + conversion.stderr.decode(errors="replace")
        )

    with open(clean_fastq, "w") as archivo_salida:
        subprocess.run(
            [
                herramientas["samtools"],
                "fastq",
                "-f", "4",
                "-F", "2304",
                "-n",
                str(bam)
            ],
            stdout=archivo_salida,
            stderr=subprocess.PIPE,
            text=True,
            check=True
        )
    resumen_filtrado = obtener_resumen(str(clean_fastq))

    informe = {
        "fecha_analisis": datetime.now().astimezone().isoformat(),
        "programa": "minimap2 + Samtools",
        "versiones": versiones,
        "tecnologia": tecnologia,
        "preset": presets[tecnologia],
        "referencia": str(referencia),
        "resumen_referencia": resumen_referencia,
        "lecturas_originales": str(lecturas),
        "resumen_lecturas_originales": resumen_lecturas,
        "lecturas_no_alineadas": resumen_filtrado["numero_secuencias"],
        "bases_no_alineadas": resumen_filtrado["total_bases"],
        "salidas": {
            "fastq": str(clean_fastq),
            "bam": str(bam)
        },
        "estado": "completado"
    }

    with open(salida / "host_filter_summary.json", "w") as archivo:
        json.dump(informe, archivo, indent=4, ensure_ascii=False)

    return informe