"""
IFPH: flujo completo, de la secuencia al reporte.

Une las dos partes del proyecto:
  - IFPH (Sebastián y Valentina): de genomas o lecturas a los 7 archivos del contrato
    (ani.tsv, blast.tsv, virulencia.tsv, arbol.nwk, referencias.csv, controles.csv, metadatos.csv).
  - SolanaScan (Santiago y Valentina): de esos 7 archivos a un reporte por muestra.

Uso (desde la raíz del proyecto, con el entorno activado):
    python ifph.py --muestras datos/prueba_real/muestras.csv --controles datos/prueba_real/controles.csv

muestras.csv tiene una fila por muestra (o control) con estas columnas:
    id_muestra, genoma, lecturas_r1, lecturas_r2, plataforma, fecha, hospedante_origen, municipio
y, si hay lecturas largas, también lecturas_largas y tecnologia_largas (opcionales).
Cada fila trae UNA de tres cosas:
  - un genoma ensamblado (FASTA, de cualquier plataforma),
  - lecturas Illumina pareadas (lecturas_r1 y lecturas_r2; se ensamblan con SPAdes), o
  - lecturas largas Nanopore o PacBio (lecturas_largas, un solo FASTQ; se ensamblan con Flye).
Los controles (CTRL_POS, CTRL_NEG) van en muestras.csv como una muestra más; lo que se espera de
ellos va en controles.csv.

Etapas:
  0. Preparar la carpeta de la corrida y las referencias
  1. Lecturas -> control de calidad (fastp, FastQC) -> ensamblaje (SPAdes)   [solo si hay lecturas Illumina]
     Lecturas largas -> las más largas hasta 40x -> ensamblaje (Flye)         [solo si hay lecturas largas]
  2. ANI (fastANI)                                         -> ani.tsv
  3. Genes marcadores gyrB, rpoD, rpoB (blastn)            -> blast.tsv
  4. Árbol (MLSA: MAFFT + IQ-TREE, o GToTree + IQ-TREE)    -> arbol.nwk
  5. Virulencia (DIAMOND + PHI-base)                       -> virulencia.tsv
  6. Metadatos y controles                                 -> metadatos.csv, controles.csv
  7. Reportes (SolanaScan)                                 -> reportes/<muestra>/reporte.html
"""

import argparse
import json
import os
import shutil
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path

import pandas as pd
from Bio import SeqIO

import config
import solanascan
from modules.identification import cargar_referencias, identificar_varias
from modules.markers import escribir_blast_marcadores, escribir_marcadores, extraer_marcadores
from modules.phylogeny import arbol_mlsa, correr_gtotree, correr_iqtree, enraizar_punto_medio, escribir_arbol
from modules.sequence_reader import calidad_promedio, revisar_genoma, revisar_lecturas
from modules.virulence import buscar_virulencia, preparar_phibase

CONTROLES = {"CTRL_POS", "CTRL_NEG"}
LONGITUD_MIN_CONTIG = 500        # contigs más cortos que esto se descartan después de SPAdes
FASTA_PHIBASE = config.RAIZ / "datos" / "phibase" / "phi-base_v4-19_2026-11-23.fas"
BASE_PHIBASE = config.RAIZ / "datos" / "phibase" / "phibase_pseudomonas_xanthomonas"
PLANTILLAS_MARCADORES = config.RAIZ / "datos" / "referencia" / "marcadores_plantilla.fasta"


# --------------------------------------------------------------------------
# Utilidades
# --------------------------------------------------------------------------

def preparar_path():
    """Agrega al PATH las carpetas de config.CARPETAS_PROGRAMAS_EXTRA (fastANI, datasets)."""
    extra = [str(c) for c in config.CARPETAS_PROGRAMAS_EXTRA if Path(c).is_dir()]
    os.environ["PATH"] = os.pathsep.join(extra + [os.environ.get("PATH", "")])


def elegir_iqtree():
    """Devuelve el primer IQ-TREE que exista (iqtree3, iqtree2 o iqtree)."""
    for nombre in config.EJECUTABLES_IQTREE_POSIBLES:
        if shutil.which(nombre):
            return nombre
    return None


def comando_gtotree():
    """
    Devuelve la orden para correr GToTree (["/ruta/conda", "run", "-n", "gtotree", "GToTree"]) o None.

    GToTree vive en su propio ambiente de conda (necesita otro Python, ver docs/PASO_A_PASO.md, sección 8).
    Se busca conda en el PATH y en config.CONDA_POSIBLES, y se comprueba que exista el ambiente.
    """
    candidatos = [shutil.which("conda")] + [str(c) for c in config.CONDA_POSIBLES]
    for conda in candidatos:
        if not conda or not Path(conda).exists():
            continue
        try:
            ambientes = subprocess.run([conda, "env", "list"], capture_output=True, text=True, check=True).stdout
        except (OSError, subprocess.CalledProcessError):
            continue
        nombres = [linea.split()[0] for linea in ambientes.splitlines() if linea.strip() and not linea.startswith("#")]
        if config.AMBIENTE_GTOTREE in nombres:
            return [conda, "run", "-n", config.AMBIENTE_GTOTREE, "GToTree"]
    return None


def preparar_flye():
    """
    Busca Flye y devuelve su ruta, o None si no está.

    Flye vive en su propio ambiente de conda (config.AMBIENTE_FLYE). Si no está en el PATH, se busca la carpeta
    del ambiente y su bin/ se agrega al FINAL del PATH: así modules/long_read_assembly.py (de IFPH) lo encuentra,
    y los demás programas (python, blastn...) siguen siendo los de siempre.
    """
    if shutil.which("flye"):
        return shutil.which("flye")
    candidatos = [shutil.which("conda")] + [str(c) for c in config.CONDA_POSIBLES]
    for conda in candidatos:
        if not conda or not Path(conda).exists():
            continue
        try:
            ambientes = subprocess.run([conda, "env", "list"], capture_output=True, text=True, check=True).stdout
        except (OSError, subprocess.CalledProcessError):
            continue
        for linea in ambientes.splitlines():
            partes = linea.split()
            if partes and partes[0] == config.AMBIENTE_FLYE and (Path(partes[-1]) / "bin" / "flye").exists():
                carpeta_bin = str(Path(partes[-1]) / "bin")
                os.environ["PATH"] = os.pathsep.join([os.environ.get("PATH", ""), carpeta_bin])
                return str(Path(carpeta_bin) / "flye")
    return None


def revisar_archivos(muestras):
    """
    Revisa que cada genoma sea de verdad un genoma de ADN y que las lecturas sean FASTQ de ADN (D52).
    Detiene el programa si hay errores; imprime los avisos.
    """
    errores, avisos = [], []
    for _, fila in muestras.iterrows():
        if not vacio(fila["genoma"]):
            e, a, _ = revisar_genoma(fila["genoma"])
            errores += [f"{fila['id_muestra']}: {m}" for m in e]
            avisos += [f"{fila['id_muestra']}: {m}" for m in a]
        elif not vacio(fila.get("lecturas_largas")):
            errores += [f"{fila['id_muestra']}: {m}" for m in revisar_lecturas(fila["lecturas_largas"])]
        else:
            for columna in ["lecturas_r1", "lecturas_r2"]:
                errores += [f"{fila['id_muestra']}: {m}" for m in revisar_lecturas(fila[columna])]
    for aviso in avisos:
        print(f"Aviso: {aviso}")
    if errores:
        raise SystemExit("Hay archivos que no sirven:\n - " + "\n - ".join(errores))


def revisar_programas(necesarios):
    """Comprueba que estén todos los programas; si falta alguno, detiene con un mensaje claro."""
    faltan = [p for p in necesarios if shutil.which(p) is None]
    if faltan:
        raise SystemExit(f"Faltan programas: {', '.join(faltan)}. Revisa docs/PASO_A_PASO.md o corre python scripts/revisar_instalacion.py.")


def enlazar(origen, destino):
    """Enlace simbólico; si el sistema no lo permite, copia el archivo (viene del main.py de IFPH)."""
    destino = Path(destino)
    destino.parent.mkdir(parents=True, exist_ok=True)
    if destino.exists() or destino.is_symlink():
        destino.unlink()
    try:
        destino.symlink_to(Path(origen).resolve())
    except OSError:
        shutil.copy2(origen, destino)


def vacio(valor):
    return pd.isna(valor) or not str(valor).strip()


def paso(numero, texto):
    print(f"[{numero}] {texto}", flush=True)


# --------------------------------------------------------------------------
# Etapas
# --------------------------------------------------------------------------

def leer_muestras(ruta):
    """
    Lee muestras.csv y comprueba que cada fila tenga UNA sola fuente: genoma, lecturas Illumina o lecturas largas.

    Las columnas lecturas_largas y tecnologia_largas son opcionales: si no están, se agregan vacías
    (así siguen sirviendo los muestras.csv de antes).
    """
    from modules.long_read_assembly import MODOS_FLYE

    tabla = pd.read_csv(ruta, dtype=str)
    for columna in ["lecturas_largas", "tecnologia_largas"]:
        if columna not in tabla.columns:
            tabla[columna] = pd.NA
    obligatorias = ["id_muestra", "genoma", "lecturas_r1", "lecturas_r2"] + config.COLUMNAS_METADATOS[1:]
    faltantes = set(obligatorias) - set(tabla.columns)
    if faltantes:
        raise SystemExit(f"{ruta}: faltan las columnas {sorted(faltantes)}")
    repetidos = tabla.loc[tabla["id_muestra"].duplicated(), "id_muestra"].tolist()
    if repetidos:
        raise SystemExit(f"{ruta}: hay id_muestra repetidos: {repetidos}")
    for _, fila in tabla.iterrows():
        tiene_genoma = not vacio(fila["genoma"])
        tiene_lecturas = not vacio(fila["lecturas_r1"]) and not vacio(fila["lecturas_r2"])
        tiene_largas = not vacio(fila["lecturas_largas"])
        if tiene_genoma + tiene_lecturas + tiene_largas != 1:
            raise SystemExit(f"{ruta}: {fila['id_muestra']} debe tener UNA de estas: un genoma, dos archivos de "
                             f"lecturas Illumina (lecturas_r1 y lecturas_r2) o un archivo de lecturas largas.")
        tecnologia = fila["tecnologia_largas"]
        if not vacio(tecnologia) and str(tecnologia).strip().lower() not in MODOS_FLYE:
            raise SystemExit(f"{ruta}: {fila['id_muestra']}: tecnologia_largas '{tecnologia}' no existe. "
                             f"Opciones: {', '.join(MODOS_FLYE)} (o vacío para elegirla sola).")
    return tabla


def preparar_referencias(carpeta, ids_referencia=None):
    """Enlaza los genomas de referencia y escribe referencias.csv solo con los que hay."""
    origen = config.CARPETA_GENOMAS_REFERENCIA
    if not any(origen.glob(f"*{config.EXT_FASTA}")):
        print("    No hay genomas de referencia; se descargan con scripts/descargar_referencias.sh")
        subprocess.run(["bash", "scripts/descargar_referencias.sh", str(origen)], cwd=config.RAIZ, check=True)

    referencias = cargar_referencias(config.ARCHIVO_REFERENCIAS_SOLANACEAS)
    disponibles = {p.stem for p in origen.glob(f"*{config.EXT_FASTA}")}
    if ids_referencia:
        disponibles &= set(ids_referencia)
    referencias = referencias[referencias["id_referencia"].isin(disponibles)]
    for id_referencia in referencias["id_referencia"]:
        enlazar(origen / f"{id_referencia}{config.EXT_FASTA}",
                carpeta / config.DIR_REFERENCIAS / f"{id_referencia}{config.EXT_FASTA}")
    referencias.to_csv(carpeta / "referencias.csv", index=False)
    return referencias


def tomar_primeros_pares(r1, r2, max_pares, carpeta, id_muestra):
    """
    Copia solo los primeros `max_pares` pares de lecturas (cada lectura FASTQ ocupa 4 líneas).

    Con 3,7 GB de RAM, SPAdes no puede con millones de pares; 400 000 pares de un genoma de 6 Mb
    dan unas 30x, que alcanzan para ensamblar (D51). Lee .fastq o .fastq.gz y escribe .fastq.gz.
    """
    import gzip
    from itertools import islice

    carpeta.mkdir(parents=True, exist_ok=True)
    salidas = []
    for numero, entrada in [(1, r1), (2, r2)]:
        abrir = gzip.open if str(entrada).endswith(".gz") else open
        salida = carpeta / f"{id_muestra}_R{numero}.fastq.gz"
        # compresslevel=1: comprimir poco es mucho más rápido, y el archivo es temporal.
        with abrir(entrada, "rt") as origen, gzip.open(salida, "wt", compresslevel=1) as destino:
            destino.writelines(islice(origen, 4 * max_pares))
        salidas.append(salida)
    return salidas


def ensamblar(id_muestra, r1, r2, trabajo, hilos, memoria, max_pares=None):
    """Lecturas -> fastp/FastQC -> SPAdes -> contigs de al menos LONGITUD_MIN_CONTIG pb. Devuelve el FASTA."""
    from modules.assembly import analizar_ensamblaje, ejecutar_spades
    from modules.quality_control import procesar_pareadas

    if max_pares:
        r1, r2 = tomar_primeros_pares(r1, r2, max_pares, trabajo / "lecturas", id_muestra)
        print(f"    se usan los primeros {max_pares} pares de lecturas")

    calidad = procesar_pareadas(r1, r2, id_muestra, directorio_salida=trabajo / "calidad",
                                threads=hilos, sobrescribir=True)
    limpio_r1 = calidad["archivos"]["limpio_R1"]
    limpio_r2 = calidad["archivos"]["limpio_R2"]
    print(f"    calidad: {calidad.get('pares_iniciales')} pares iniciales, "
          f"{calidad.get('porcentaje_retencion')} % retenidos")

    carpeta_spades = trabajo / "ensamblaje" / id_muestra
    if carpeta_spades.exists():
        shutil.rmtree(carpeta_spades)
    ejecutar_spades(limpio_r1, limpio_r2, carpeta_spades, threads=hilos, memoria=memoria)

    contigs = [r for r in SeqIO.parse(carpeta_spades / "contigs.fasta", "fasta") if len(r.seq) >= LONGITUD_MIN_CONTIG]
    salida = trabajo / "ensamblaje" / f"{id_muestra}{config.EXT_FASTA}"
    SeqIO.write(contigs, salida, "fasta")
    estadisticas = analizar_ensamblaje(salida)
    (trabajo / "ensamblaje" / f"{id_muestra}_estadisticas.json").write_text(
        json.dumps(estadisticas, indent=2, ensure_ascii=False))
    print(f"    ensamblaje: {len(contigs)} contigs >= {LONGITUD_MIN_CONTIG} pb, estadísticas: {estadisticas}")
    return salida


def construir_arbol_gtotree(carpeta, ids_genomas, hilos, iqtree, bootstrap, gtotree):
    """Árbol con GToTree (necesita conda y el ambiente 'gtotree'), como en el main.py de IFPH."""
    trabajo = carpeta / "trabajo"
    genomas_arbol = trabajo / "genomas_arbol"
    for id_genoma in ids_genomas:
        directorio = config.DIR_REFERENCIAS if id_genoma.startswith("REF_") else config.DIR_GENOMAS
        enlazar(carpeta / directorio / f"{id_genoma}{config.EXT_FASTA}", genomas_arbol / f"{id_genoma}{config.EXT_FASTA}")
    alineamiento = correr_gtotree(genomas_arbol, trabajo / "gtotree", hilos=hilos, gtotree=gtotree)
    arbol = correr_iqtree(alineamiento, trabajo / "iqtree", iqtree=iqtree, hilos=hilos,
                          modelo="MFP", bootstrap=bootstrap, extra=config.OPCIONES_IQTREE_GTOTREE)
    return Path(arbol).read_text()


def escribir_metadatos(muestras, carpeta):
    """metadatos.csv con las columnas del contrato, sin los controles."""
    tabla = muestras[~muestras["id_muestra"].isin(CONTROLES)]
    tabla[config.COLUMNAS_METADATOS].to_csv(carpeta / "metadatos.csv", index=False)


# --------------------------------------------------------------------------
# Programa principal
# --------------------------------------------------------------------------

def submuestrear_largas(entrada, salida, bases_objetivo, largo_min=None, calidad_min=None):
    """
    Guarda solo las lecturas largas más largas hasta juntar `bases_objetivo` bases (como Filtlong, D53).

    Se lee el archivo dos veces para no tenerlo entero en memoria:
      1. se anota el largo y la calidad promedio de cada lectura y se elige el largo de corte;
      2. se copian las lecturas buenas con largo >= ese corte.
    Lee .fastq o .fastq.gz y escribe .fastq.gz. Devuelve un diccionario con los números del filtro.
    """
    import gzip
    from statistics import median

    largo_min = config.LARGO_MIN_LECTURA if largo_min is None else largo_min
    calidad_min = config.CALIDAD_MIN_LECTURA if calidad_min is None else calidad_min
    abrir = gzip.open if str(entrada).endswith(".gz") else open

    def lecturas(archivo):
        """Da (encabezado, secuencia, calidad) de cada lectura; cada lectura FASTQ ocupa 4 líneas."""
        while True:
            encabezado = archivo.readline()
            if not encabezado:
                return
            secuencia = archivo.readline().rstrip("\n")
            archivo.readline()
            calidad = archivo.readline().rstrip("\n")
            yield encabezado, secuencia, calidad

    # Pasada 1: largo y calidad de todas las lecturas
    largos, calidades, buenas = [], [], []
    with abrir(entrada, "rt") as archivo:
        for _, secuencia, calidad in lecturas(archivo):
            q = calidad_promedio(calidad)
            largos.append(len(secuencia))
            calidades.append(q)
            if len(secuencia) >= largo_min and q >= calidad_min:
                buenas.append(len(secuencia))
    if not buenas:
        raise SystemExit(f"{entrada}: ninguna lectura mide >= {largo_min} pb con calidad >= {calidad_min}.")

    # Largo de corte: se suman las lecturas buenas de la más larga a la más corta hasta llegar al objetivo.
    corte, juntadas = largo_min, 0
    for largo in sorted(buenas, reverse=True):
        juntadas += largo
        corte = largo
        if juntadas >= bases_objetivo:
            break

    # Pasada 2: copiar las lecturas elegidas
    guardadas, bases_guardadas = 0, 0
    Path(salida).parent.mkdir(parents=True, exist_ok=True)
    with abrir(entrada, "rt") as archivo, gzip.open(salida, "wt", compresslevel=1) as destino:
        for encabezado, secuencia, calidad in lecturas(archivo):
            if len(secuencia) >= corte and calidad_promedio(calidad) >= calidad_min:
                destino.write(f"{encabezado}{secuencia}\n+\n{calidad}\n")
                guardadas += 1
                bases_guardadas += len(secuencia)
    return {"lecturas_iniciales": len(largos), "bases_iniciales": sum(largos),
            "mediana_largo": int(median(largos)), "mediana_calidad": round(median(calidades), 1),
            "largo_corte": corte, "lecturas_guardadas": guardadas, "bases_guardadas": bases_guardadas}


def elegir_tecnologia(tecnologia, plataforma, mediana_calidad):
    """
    Modo de Flye para unas lecturas largas.

    Si muestras.csv trae tecnologia_largas, se usa esa. Si no, se elige con la plataforma y la calidad:
    PacBio con mediana >= 20 -> pacbio_hifi; otro PacBio -> pacbio_clr;
    Nanopore con mediana >= config.CALIDAD_NANO_HQ -> nanopore_hq; si no -> nanopore_raw.
    """
    if not vacio(tecnologia):
        return str(tecnologia).strip().lower()
    if "pacbio" in str(plataforma).lower():
        return "pacbio_hifi" if mediana_calidad >= 20 else "pacbio_clr"
    return "nanopore_hq" if mediana_calidad >= config.CALIDAD_NANO_HQ else "nanopore_raw"


def calidad_minima_para(tecnologia, plataforma):
    """
    Calidad promedio mínima para el filtro de lecturas largas (T24).

    El filtro de calidad solo se usa con Nanopore. En PacBio la calidad del FASTQ no sirve para filtrar:
    las sub-lecturas de RS II traen valores de Q0 a Q4 en casi todas las bases, y la copia de NCBI (SRA Lite)
    pone Q3 en todas. Con config.CALIDAD_MIN_LECTURA se borrarían todas. Para PacBio solo queda el filtro de largo.
    """
    es_pacbio = "pacbio" in str(plataforma).lower() or str(tecnologia).strip().lower().startswith("pacbio")
    return 0 if es_pacbio else config.CALIDAD_MIN_LECTURA


def correr_flye_por_partes(lecturas, modo, carpeta, hilos):
    """
    Corre Flye en dos partes para que quepa en un equipo de 4 GB (T23):
      1. etapa de ensamblaje (disjointigs) con todos los hilos: --stop-after assembly
      2. el resto (consenso, grafo de repeticiones, contigs, pulido) con config.HILOS_FLYE_CONSENSO hilos: --resume
    Usa las funciones del módulo de IFPH (modules/long_read_assembly.py) para revisar Flye, las lecturas y el modo.
    Devuelve {"version", "modo", "ensamblaje", "segundos_parte_1", "segundos_parte_2"}.
    """
    from modules.long_read_assembly import obtener_modo_flye, obtener_version_flye, validar_lecturas_largas, verificar_flye

    validar_lecturas_largas(str(lecturas))
    Path(carpeta).parent.mkdir(parents=True, exist_ok=True)      # Flye crea la carpeta, pero no la de arriba
    base = [verificar_flye(), obtener_modo_flye(modo), str(Path(lecturas).resolve()),
            "--out-dir", str(Path(carpeta).resolve()), "--iterations", "1"]
    hilos_resto = min(hilos, config.HILOS_FLYE_CONSENSO)
    partes = [(f"parte 1 (ensamblaje, {hilos} hilos)", ["--threads", str(hilos), "--stop-after", "assembly"]),
              (f"parte 2 (consenso y pulido, {hilos_resto} hilos)", ["--threads", str(hilos_resto), "--resume"])]
    segundos = []
    for texto, extra in partes:
        print(f"    Flye en modo {modo}, {texto} (puede tardar)", flush=True)
        t0 = time.time()
        resultado = subprocess.run(base + extra, capture_output=True, text=True)
        segundos.append(round(time.time() - t0))
        if resultado.returncode != 0:
            raise SystemExit(f"Flye terminó con error en la {texto}. Mira {carpeta}/flye.log.\n"
                             f"{resultado.stderr[-1500:]}")
    ensamblaje = Path(carpeta) / "assembly.fasta"
    if not ensamblaje.is_file() or ensamblaje.stat().st_size == 0:
        raise SystemExit(f"Flye terminó, pero no generó {ensamblaje}.")
    return {"version": obtener_version_flye(), "modo": modo, "ensamblaje": str(ensamblaje),
            "segundos_parte_1": segundos[0], "segundos_parte_2": segundos[1]}


def ensamblar_largas(id_muestra, lecturas, tecnologia, plataforma, trabajo, hilos):
    """Lecturas largas -> las más largas hasta 40x -> Flye -> contigs >= LONGITUD_MIN_CONTIG pb. Devuelve el FASTA."""
    from modules.assembly import analizar_ensamblaje

    objetivo = config.COBERTURA_LARGAS * config.TAMANO_GENOMA_PB
    filtradas = trabajo / "lecturas" / f"{id_muestra}_largas.fastq.gz"
    filtro = submuestrear_largas(lecturas, filtradas, objetivo, calidad_min=calidad_minima_para(tecnologia, plataforma))
    print(f"    lecturas: {filtro['lecturas_iniciales']} ({filtro['bases_iniciales'] / 1e6:.0f} Mb), mediana "
          f"{filtro['mediana_largo']} pb y calidad {filtro['mediana_calidad']}; se guardan {filtro['lecturas_guardadas']} "
          f"de >= {filtro['largo_corte']} pb ({filtro['bases_guardadas'] / 1e6:.0f} Mb, "
          f"~{filtro['bases_guardadas'] / config.TAMANO_GENOMA_PB:.0f}x)")

    modo = elegir_tecnologia(tecnologia, plataforma, filtro["mediana_calidad"])
    carpeta_flye = trabajo / "ensamblaje" / id_muestra
    if carpeta_flye.exists():
        shutil.rmtree(carpeta_flye)
    flye = correr_flye_por_partes(filtradas, modo, carpeta_flye, hilos)

    contigs = [r for r in SeqIO.parse(carpeta_flye / "assembly.fasta", "fasta") if len(r.seq) >= LONGITUD_MIN_CONTIG]
    salida = trabajo / "ensamblaje" / f"{id_muestra}{config.EXT_FASTA}"
    SeqIO.write(contigs, salida, "fasta")
    estadisticas = analizar_ensamblaje(salida)
    # assembly_info.txt de Flye dice qué contigs quedaron circulares (cromosoma o plásmido completo).
    info = pd.read_csv(carpeta_flye / "assembly_info.txt", sep="\t")
    circulares = info.loc[info["circ."] == "Y", ["#seq_name", "length", "cov."]].values.tolist()
    resumen = {"filtro_lecturas": filtro, "modo_flye": modo, "version_flye": flye["version"],
               "segundos_flye": [flye["segundos_parte_1"], flye["segundos_parte_2"]],
               "contigs_circulares": circulares, **estadisticas}
    (trabajo / "ensamblaje" / f"{id_muestra}_estadisticas.json").write_text(
        json.dumps(resumen, indent=2, ensure_ascii=False, default=str))
    print(f"    ensamblaje: {len(contigs)} contigs >= {LONGITUD_MIN_CONTIG} pb, {len(circulares)} circulares, "
          f"estadísticas: {estadisticas}")
    return salida


def leer_argumentos(argumentos=None):
    p = argparse.ArgumentParser(description="IFPH: de genomas o lecturas a un reporte por muestra.")
    p.add_argument("--muestras", required=True, help="CSV con una fila por muestra (ver el inicio de ifph.py)")
    p.add_argument("--controles", help="controles.csv (id_control, tipo, especie_esperada, patovar_esperado)")
    p.add_argument("--salida", default=str(config.CARPETA_CORRIDAS), help="Carpeta donde se crea la corrida")
    p.add_argument("--nombre", help="Nombre de la corrida (por defecto corrida_AAAAMMDD_HHMM)")
    p.add_argument("--hilos", type=int, default=4)
    p.add_argument("--memoria", type=int, default=3, help="GB de memoria para SPAdes")
    p.add_argument("--max-pares", type=int, default=None,
                   help="Usar solo los primeros N pares de lecturas (por ejemplo 400000 en un equipo de 4 GB)")
    p.add_argument("--arbol", choices=["mlsa", "gtotree", "ninguno"], default="mlsa")
    p.add_argument("--bootstrap", type=int, default=1000, help="Réplicas de ultrafast bootstrap (IQ-TREE -B)")
    p.add_argument("--referencias", nargs="*", help="Usar solo estas referencias (por defecto, todas)")
    p.add_argument("--sin-reporte", action="store_true", help="Solo la parte bioinformática")
    return p.parse_args(argumentos)


def main(argumentos=None):
    a = leer_argumentos(argumentos)
    inicio = time.time()
    preparar_path()
    muestras = leer_muestras(a.muestras)
    revisar_archivos(muestras)
    hay_lecturas = muestras["lecturas_r1"].notna().any()
    hay_largas = muestras["lecturas_largas"].notna().any()

    iqtree = elegir_iqtree()
    necesarios = ["fastANI", "blastn", "diamond"]
    if a.arbol != "ninguno":
        if a.arbol == "mlsa":
            necesarios += ["mafft"]
        elif comando_gtotree() is None:
            raise SystemExit("GToTree no está disponible: falta conda o el ambiente 'gtotree'. Instálalo "
                             "(docs/GUIA_IFPH.md, sección Instalación) o usa --arbol mlsa.")
        if iqtree is None:
            raise SystemExit("Falta IQ-TREE (iqtree3, iqtree2 o iqtree).")
    if hay_lecturas:
        necesarios += ["fastp", "fastqc", "spades.py"]
    if hay_largas and preparar_flye() is None:
        raise SystemExit("Hay lecturas largas, pero Flye no está disponible: falta conda o el ambiente 'flye'. "
                         "Instálalo (docs/GUIA_IFPH.md, sección Instalación).")
    revisar_programas(necesarios)

    nombre = a.nombre or f"corrida_{datetime.now():%Y%m%d_%H%M}"
    carpeta = Path(a.salida) / nombre
    if carpeta.exists():
        raise SystemExit(f"Ya existe {carpeta}. Usa otro --nombre para no perder resultados anteriores.")
    trabajo = carpeta / "trabajo"
    trabajo.mkdir(parents=True)
    registro = {"inicio": datetime.now().isoformat(timespec="seconds"), "argumentos": vars(a), "etapas": {}}
    print(f"IFPH\nCorrida: {carpeta}\nMuestras: {', '.join(muestras['id_muestra'])}\n")

    def marcar(etapa, t0, **datos):
        registro["etapas"][etapa] = {"segundos": round(time.time() - t0, 1), **datos}

    # 0. Referencias
    t0 = time.time()
    paso(0, "Referencias")
    referencias = preparar_referencias(carpeta, a.referencias)
    print(f"    {len(referencias)} referencias: {', '.join(referencias['id_referencia'])}")
    marcar("referencias", t0, n=len(referencias))

    # 1. Genomas (y ensamblaje si hay lecturas)
    t0 = time.time()
    paso(1, "Genomas de las muestras")
    for _, fila in muestras.iterrows():
        id_muestra = fila["id_muestra"]
        if not vacio(fila["genoma"]):
            genoma = Path(fila["genoma"])
            if not genoma.exists():
                raise SystemExit(f"No existe el genoma de {id_muestra}: {genoma}")
            print(f"    {id_muestra}: genoma {genoma}")
        elif not vacio(fila["lecturas_largas"]):
            print(f"    {id_muestra}: lecturas largas -> filtro y ensamblaje con Flye (puede tardar)")
            genoma = ensamblar_largas(id_muestra, fila["lecturas_largas"], fila["tecnologia_largas"],
                                      fila["plataforma"], trabajo, a.hilos)
        else:
            print(f"    {id_muestra}: lecturas -> control de calidad y ensamblaje (puede tardar)")
            genoma = ensamblar(id_muestra, fila["lecturas_r1"], fila["lecturas_r2"], trabajo, a.hilos, a.memoria,
                               a.max_pares)
        enlazar(genoma, carpeta / config.DIR_GENOMAS / f"{id_muestra}{config.EXT_FASTA}")
    marcar("genomas", t0)
    ids = list(muestras["id_muestra"])

    # 2. ANI
    t0 = time.time()
    paso(2, "ANI con fastANI")
    cercanas = identificar_varias(carpeta, ids, carpeta / "referencias.csv", hilos=a.hilos)
    for id_muestra, refs in cercanas.items():
        print(f"    {id_muestra}: {refs[:3] if refs else 'sin referencias por encima del límite de fastANI'}")
    marcar("ani", t0)

    # 3. Genes marcadores
    t0 = time.time()
    paso(3, f"Genes marcadores ({', '.join(config.GENES_MARCADORES)})")
    genes = {}
    for id_genoma in ids + list(referencias["id_referencia"]):
        directorio = config.DIR_GENOMAS if id_genoma in ids else config.DIR_REFERENCIAS
        genes[id_genoma] = extraer_marcadores(carpeta / directorio / f"{id_genoma}{config.EXT_FASTA}",
                                              PLANTILLAS_MARCADORES, id_genoma)
    for id_muestra in ids:
        print(f"    {id_muestra}: {sorted(genes[id_muestra]) or 'ningún gen encontrado'}")
    fasta_muestras = escribir_marcadores({i: genes[i] for i in ids}, trabajo / "marcadores_muestras.fasta")
    fasta_refs = escribir_marcadores({i: genes[i] for i in referencias["id_referencia"]},
                                     trabajo / "marcadores_referencias.fasta")
    escribir_blast_marcadores(fasta_muestras, fasta_refs, referencias, carpeta / "blast.tsv")
    marcar("marcadores", t0)

    # 4. Árbol
    t0 = time.time()
    if a.arbol == "ninguno":
        paso(4, "Árbol omitido (--arbol ninguno)")
    elif a.arbol == "mlsa":
        paso(4, f"Árbol MLSA (MAFFT + {iqtree}, bootstrap {a.bootstrap})")
        newick, excluidos = arbol_mlsa(genes, trabajo / "mlsa", config.GENES_MARCADORES, hilos=a.hilos,
                                       bootstrap=a.bootstrap, iqtree=iqtree)
        escribir_arbol(enraizar_punto_medio(newick), carpeta / "arbol.nwk")
        if excluidos:
            print(f"    Fuera del árbol (les falta algún gen): {', '.join(excluidos)}")
        registro["arbol_excluidos"] = excluidos
    else:
        paso(4, f"Árbol GToTree + {iqtree}")
        newick = construir_arbol_gtotree(carpeta, ids + list(referencias["id_referencia"]), a.hilos, iqtree, a.bootstrap,
                                         comando_gtotree())
        escribir_arbol(enraizar_punto_medio(newick), carpeta / "arbol.nwk")
    marcar("arbol", t0)

    # 5. Virulencia
    t0 = time.time()
    paso(5, "Virulencia con DIAMOND + PHI-base")
    base = preparar_phibase(FASTA_PHIBASE, BASE_PHIBASE)
    partes = []
    for id_muestra in ids:
        salida = trabajo / "virulencia" / f"{id_muestra}.tsv"
        buscar_virulencia(carpeta / config.DIR_GENOMAS / f"{id_muestra}{config.EXT_FASTA}", base, id_muestra,
                          salida, hilos=a.hilos)
        tabla = pd.read_csv(salida, sep="\t")
        print(f"    {id_muestra}: {len(tabla)} genes candidatos")
        partes.append(tabla)
    pd.concat(partes, ignore_index=True).to_csv(carpeta / "virulencia.tsv", sep="\t", index=False)
    marcar("virulencia", t0)

    # 6. Metadatos y controles
    paso(6, "Metadatos y controles")
    escribir_metadatos(muestras, carpeta)
    if a.controles:
        shutil.copy2(a.controles, carpeta / "controles.csv")
    else:
        print("    Sin --controles: la corrida quedará 'no evaluada'.")

    registro["fin_bioinformatica"] = datetime.now().isoformat(timespec="seconds")
    (carpeta / "registro_ifph.json").write_text(json.dumps(registro, indent=2, ensure_ascii=False, default=str))

    # 7. Reportes
    if a.sin_reporte:
        paso(7, "Reportes omitidos (--sin-reporte)")
        codigo = 0
    else:
        paso(7, "Reportes con SolanaScan\n")
        codigo = solanascan.main(["--entrada", str(carpeta), "--salida", str(carpeta / "reportes")])
    print(f"\nIFPH terminó en {(time.time() - inicio) / 60:.1f} min. Todo quedó en {carpeta}")
    return codigo


if __name__ == "__main__":
    sys.exit(main())
