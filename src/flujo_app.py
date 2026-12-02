"""
Funciones de apoyo de la app para el flujo completo (decisión D51, 2026-12-01).

La app (app.py) usa estas funciones para:
  1. reconocer qué archivos subió la persona (FASTA = genoma; FASTQ en pares R1/R2 = lecturas Illumina;
     FASTQ sin pareja = lecturas largas Nanopore o PacBio, D53),
  2. guardarlos y escribir muestras.csv y controles.csv,
  3. lanzar ifph.py como un proceso aparte (tarda de minutos a casi una hora) y seguir su avance.

Se separaron de app.py para poder probarlas con pytest sin abrir el navegador.
"""

import json
import os
import re
import subprocess
import sys
from datetime import datetime
from pathlib import Path

import pandas as pd

import config

CARPETA_SUBIDAS = config.RAIZ / "datos" / "subidas"         # no se sube a GitHub
EXTENSIONES_FASTA = (".fasta", ".fa", ".fna", ".fas")
EXTENSIONES_FASTQ = (".fastq", ".fq", ".fastq.gz", ".fq.gz")
# "M04_R1.fastq.gz", "M04_1.fq", "M04.R2.fastq" -> base "M04" y lectura 1 o 2
PATRON_PAR = re.compile(r"^(?P<base>.+?)[._-](?:R)?(?P<lectura>[12])(?:_001)?$", re.IGNORECASE)


def tipo_de_archivo(nombre):
    """'M01.fasta' -> 'fasta'; 'M04_R1.fastq.gz' -> 'fastq'; otro -> None."""
    nombre = nombre.lower()
    if nombre.endswith(EXTENSIONES_FASTQ):
        return "fastq"
    if nombre.endswith(EXTENSIONES_FASTA):
        return "fasta"
    return None


def quitar_extension(nombre):
    """'M04_R1.fastq.gz' -> 'M04_R1'."""
    for extension in sorted(EXTENSIONES_FASTQ + EXTENSIONES_FASTA, key=len, reverse=True):
        if nombre.lower().endswith(extension):
            return nombre[: -len(extension)]
    return nombre


def limpiar_id(texto):
    """Deja un ID válido para el contrato: letras, números y _ (sin espacios, |, /, paréntesis...)."""
    limpio = re.sub(r"[^A-Za-z0-9_]", "_", texto).strip("_")
    return limpio or "MUESTRA"


def agrupar_archivos(nombres):
    """
    Agrupa los nombres de archivo en muestras.

    Retorna (muestras, problemas):
    - muestras: lista de diccionarios {id_muestra, genoma, lecturas_r1, lecturas_r2, lecturas_largas, tipo}
      (los valores son los nombres de archivo tal como se subieron).
    - problemas: lista de mensajes (archivo que no es FASTA ni FASTQ, lectura sin su pareja...).

    Un FASTQ cuyo nombre no termina en _R1/_R2 (o _1/_2) se toma como lecturas largas (D53).
    """
    vacia = {"genoma": "", "lecturas_r1": "", "lecturas_r2": "", "lecturas_largas": ""}
    muestras, problemas, pares = [], [], {}
    for nombre in sorted(nombres):
        tipo = tipo_de_archivo(nombre)
        base = quitar_extension(Path(nombre).name)
        if tipo == "fasta":
            muestras.append({"id_muestra": limpiar_id(base), **vacia, "genoma": nombre, "tipo": "genoma"})
        elif tipo == "fastq":
            coincidencia = PATRON_PAR.match(base)
            if not coincidencia:
                muestras.append({"id_muestra": limpiar_id(base), **vacia, "lecturas_largas": nombre,
                                 "tipo": "lecturas largas"})
                continue
            par = pares.setdefault(coincidencia["base"], {})
            par[coincidencia["lectura"]] = nombre
        else:
            problemas.append(f"{nombre}: no es FASTA ni FASTQ; se ignoró")

    for base, par in sorted(pares.items()):
        if "1" in par and "2" in par:
            muestras.append({"id_muestra": limpiar_id(base), **vacia, "lecturas_r1": par["1"],
                             "lecturas_r2": par["2"], "tipo": "lecturas"})
        else:
            falta = "R2" if "1" in par else "R1"
            problemas.append(f"{base}: falta el archivo {falta} de las lecturas. Si son lecturas largas (un solo "
                             f"archivo), quita el _1 o _R1 del nombre.")

    vistos = set()
    for muestra in muestras:
        if muestra["id_muestra"] in vistos:
            problemas.append(f"ID repetido: {muestra['id_muestra']}. Cámbialo en la tabla.")
        vistos.add(muestra["id_muestra"])
    return muestras, problemas


def revisar_subidos(archivos, muestras):
    """
    Revisa que los archivos subidos sirvan antes de lanzar la corrida (D52).

    archivos: {nombre: bytes}; muestras: la lista de agrupar_archivos.
    Devuelve (errores, avisos). Un FASTA debe ser un genoma de ADN (no un gen suelto ni proteínas);
    un FASTQ debe tener lecturas de ADN.
    """
    import tempfile

    from modules.sequence_reader import revisar_genoma, revisar_lecturas

    errores, avisos = [], []
    with tempfile.TemporaryDirectory() as temporal:
        for muestra in muestras:
            if muestra["genoma"]:
                nombres = [muestra["genoma"]]
            elif muestra.get("lecturas_largas"):
                nombres = [muestra["lecturas_largas"]]
            else:
                nombres = [muestra["lecturas_r1"], muestra["lecturas_r2"]]
            for nombre in nombres:
                ruta = Path(temporal) / Path(nombre).name
                ruta.write_bytes(archivos[nombre])
                if muestra["genoma"]:
                    e, a, _ = revisar_genoma(ruta)
                    errores += e
                    avisos += a
                else:
                    errores += revisar_lecturas(ruta)
                ruta.unlink()
    return errores, avisos


def gtotree_disponible():
    """True si hay conda y el ambiente 'gtotree' (ver ifph.comando_gtotree)."""
    import ifph
    return ifph.comando_gtotree() is not None


def flye_disponible():
    """True si Flye está en el PATH o en el ambiente de conda 'flye' (ver ifph.preparar_flye)."""
    import ifph
    return ifph.preparar_flye() is not None


def nombre_de_corrida(texto=None):
    """Nombre seguro para la carpeta de la corrida; por defecto app_AAAAMMDD_HHMMSS."""
    if texto and texto.strip():
        return limpiar_id(texto.strip())
    return f"app_{datetime.now():%Y%m%d_%H%M%S}"


def preparar_entradas(nombre, archivos, tabla_muestras, controles, controles_de_prueba=False):
    """
    Guarda los archivos subidos y escribe muestras.csv y controles.csv en datos/subidas/<nombre>/.

    - archivos: {nombre_de_archivo: bytes}
    - tabla_muestras: DataFrame con id_muestra, genoma, lecturas_r1, lecturas_r2 (nombres de archivo)
      y las columnas de metadatos (plataforma, fecha, hospedante_origen, municipio).
    - controles: DataFrame de controles.csv, o None.
    - controles_de_prueba: agrega CTRL_POS y CTRL_NEG con los genomas de datos/muestras/ (si están).
    Devuelve la carpeta.
    """
    carpeta = CARPETA_SUBIDAS / nombre
    (carpeta / "archivos").mkdir(parents=True, exist_ok=True)
    for nombre_archivo, contenido in archivos.items():
        (carpeta / "archivos" / Path(nombre_archivo).name).write_bytes(contenido)

    def ruta(nombre_archivo):
        return str((carpeta / "archivos" / Path(nombre_archivo).name).resolve()) if nombre_archivo else ""

    filas = []
    for _, fila in tabla_muestras.iterrows():
        filas.append({
            "id_muestra": limpiar_id(str(fila["id_muestra"])),
            "genoma": ruta(fila.get("genoma", "")),
            "lecturas_r1": ruta(fila.get("lecturas_r1", "")),
            "lecturas_r2": ruta(fila.get("lecturas_r2", "")),
            "lecturas_largas": ruta(fila.get("lecturas_largas", "")),
            "tecnologia_largas": "",                  # vacío: ifph.py la elige con la plataforma y la calidad
            **{columna: ("" if pd.isna(fila.get(columna, "")) else fila.get(columna, ""))
               for columna in config.COLUMNAS_METADATOS[1:]},
        })
    if controles_de_prueba:
        for id_control in ["CTRL_POS", "CTRL_NEG"]:
            genoma = config.RAIZ / "datos" / "muestras" / f"{id_control}.fasta"
            if genoma.exists() and id_control not in {f["id_muestra"] for f in filas}:
                filas.append({"id_muestra": id_control, "genoma": str(genoma.resolve()), "lecturas_r1": "",
                              "lecturas_r2": "", "lecturas_largas": "", "tecnologia_largas": "",
                              "plataforma": "Illumina",
                              "fecha": f"{datetime.now():%Y-%m-%d}", "hospedante_origen": "", "municipio": ""})
    pd.DataFrame(filas).to_csv(carpeta / "muestras.csv", index=False)
    if controles is not None and not controles.empty:
        controles.to_csv(carpeta / "controles.csv", index=False)
    return carpeta


def lanzar_ifph(nombre, carpeta_entradas, hilos=4, max_pares=400000, arbol="mlsa", bootstrap=1000):
    """
    Lanza ifph.py en otro proceso y devuelve su número (PID).

    Corre aparte (start_new_session) para que siga aunque la página de la app se recargue.
    Todo lo que imprime queda en datos/subidas/<nombre>/ifph.log. Los datos del proceso se guardan
    en estado.json para que la app pueda retomarlo después.
    """
    carpeta_entradas = Path(carpeta_entradas)
    orden = [sys.executable, str(config.RAIZ / "ifph.py"),
             "--muestras", str(carpeta_entradas / "muestras.csv"),
             "--nombre", nombre, "--hilos", str(hilos), "--arbol", arbol, "--bootstrap", str(bootstrap)]
    if (carpeta_entradas / "controles.csv").exists():
        orden += ["--controles", str(carpeta_entradas / "controles.csv")]
    if max_pares:
        orden += ["--max-pares", str(max_pares)]
    registro = open(carpeta_entradas / "ifph.log", "w", encoding="utf-8")
    proceso = subprocess.Popen(orden, cwd=config.RAIZ, stdout=registro, stderr=subprocess.STDOUT,
                               start_new_session=True, env={**os.environ, "PYTHONUNBUFFERED": "1"})
    estado = {"nombre": nombre, "pid": proceso.pid, "inicio": datetime.now().isoformat(timespec="seconds"),
              "orden": orden}
    (carpeta_entradas / "estado.json").write_text(json.dumps(estado, indent=2, ensure_ascii=False))
    return proceso.pid


def proceso_vivo(pid):
    """True si el proceso sigue corriendo."""
    try:
        os.kill(pid, 0)                          # la señal 0 no hace nada: solo pregunta si existe
    except (ProcessLookupError, PermissionError):
        return False
    try:
        # Un proceso que terminó pero no se ha "recogido" (zombi) también existe; se mira su estado.
        estado = Path(f"/proc/{pid}/stat").read_text().split()[2]
        return estado != "Z"
    except OSError:
        return False


def leer_avance(carpeta_entradas):
    """
    Lee el registro de ifph.py y dice cómo va.

    Retorna {"estado": "corriendo" | "terminado" | "fallo", "etapas": [...], "final": texto, "carpeta": ruta}.
    """
    carpeta_entradas = Path(carpeta_entradas)
    estado_json = json.loads((carpeta_entradas / "estado.json").read_text())
    registro = carpeta_entradas / "ifph.log"
    texto = registro.read_text(encoding="utf-8", errors="replace") if registro.exists() else ""
    lineas = texto.splitlines()
    etapas = [linea for linea in lineas if re.match(r"^\[\d\]", linea)]
    carpeta_corrida = config.CARPETA_CORRIDAS / estado_json["nombre"]
    if "IFPH terminó" in texto:
        estado = "terminado"
    elif proceso_vivo(estado_json["pid"]):
        estado = "corriendo"
    else:
        estado = "fallo"
    # Lo último que imprimió, sin las líneas de avance de FastQC ("Approx 45% complete...").
    final = "\n".join([linea for linea in lineas if not linea.startswith("Approx ")][-25:])
    return {"estado": estado, "etapas": etapas, "final": final, "carpeta": carpeta_corrida,
            "inicio": estado_json["inicio"]}


def corridas_existentes():
    """Carpetas de corridas/ que tienen los 7 archivos del contrato (las más nuevas primero)."""
    if not config.CARPETA_CORRIDAS.exists():
        return []
    listas = [c for c in config.CARPETA_CORRIDAS.iterdir()
              if c.is_dir() and all((c / archivo).exists() for archivo in config.ARCHIVOS_CORRIDA.values()
                                    if archivo != "controles.csv")]
    return sorted(listas, key=lambda c: c.stat().st_mtime, reverse=True)


def corridas_en_proceso():
    """Corridas lanzadas desde la app (datos/subidas/*/estado.json), las más nuevas primero."""
    if not CARPETA_SUBIDAS.exists():
        return []
    return sorted([c for c in CARPETA_SUBIDAS.iterdir() if (c / "estado.json").exists()],
                  key=lambda c: c.stat().st_mtime, reverse=True)
