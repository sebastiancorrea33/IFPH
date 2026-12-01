"""Identificación de especie por ANI."""
import subprocess
from pathlib import Path

import pandas as pd

from config import (COLUMNAS_ANI, COLUMNAS_REFERENCIAS, DIR_GENOMAS,
                    DIR_REFERENCIAS, EXT_FASTA)


def cargar_referencias(ruta_csv):
    """Lee referencias.csv y comprueba que sea válido."""
    df = pd.read_csv(ruta_csv)
    if list(df.columns) != COLUMNAS_REFERENCIAS:
        raise ValueError(
            f"referencias.csv tiene columnas incorrectas.\n"
            f"Se esperaba: {COLUMNAS_REFERENCIAS}\nLlegó:       {list(df.columns)}"
        )
    repetidos = df.loc[df["id_referencia"].duplicated(), "id_referencia"].tolist()
    if repetidos:
        raise ValueError(f"Hay id_referencia repetidos: {repetidos}")
    return df


def id_desde_ruta(ruta):
    """'genomas/M01.fasta' -> 'M01'"""
    return Path(ruta).stem


def leer_ani(ruta_tsv):
    """Lee ani.tsv (5 columnas, sin encabezado). Si está vacío, devuelve una tabla vacía."""
    ruta = Path(ruta_tsv)
    if ruta.stat().st_size == 0:
        return pd.DataFrame(columns=COLUMNAS_ANI)
    df = pd.read_csv(ruta, sep="\t", header=None)
    if df.shape[1] != len(COLUMNAS_ANI):
        raise ValueError(
            f"ani.tsv debe tener {len(COLUMNAS_ANI)} columnas y tiene {df.shape[1]}"
        )
    df.columns = COLUMNAS_ANI
    df["ani"] = df["ani"].astype(float)
    df["fragmentos_mapeados"] = df["fragmentos_mapeados"].astype(int)
    df["fragmentos_totales"] = df["fragmentos_totales"].astype(int)
    return df


def correr_fastani(carpeta_corrida, consulta, lista_referencias, salida="ani.tsv", hilos=4):
    """Ejecuta fastANI dentro de carpeta_corrida y devuelve la ruta del archivo de salida.

    Las rutas se pasan tal cual a fastANI: así quedan en ani.tsv como
    'genomas/M01.fasta', relativas a carpeta_corrida.
    """
    carpeta = Path(carpeta_corrida)
    orden = ["fastANI", "-q", str(consulta), "--rl", str(lista_referencias),
             "-o", str(salida), "-t", str(hilos)]
    try:
        subprocess.run(orden, cwd=carpeta, capture_output=True, text=True, check=True)
    except FileNotFoundError:
        raise RuntimeError("No se encontró fastANI. ¿Activaste el ambiente ifph?")
    except subprocess.CalledProcessError as error:
        raise RuntimeError(f"fastANI falló (código {error.returncode}):\n{error.stderr}") from error
    return carpeta / salida


def escribir_lista_referencias(carpeta_corrida, salida="lista_referencias.txt"):
    """Escribe el archivo que fastANI pide con --rl: una ruta por línea.

    Las rutas son relativas a carpeta_corrida (por ejemplo 'referencias/REF_Pst_01.fasta').
    """
    carpeta = Path(carpeta_corrida)
    archivos = sorted((carpeta / DIR_REFERENCIAS).glob(f"*{EXT_FASTA}"))
    if not archivos:
        raise FileNotFoundError(
            f"No hay archivos {EXT_FASTA} en {carpeta / DIR_REFERENCIAS}"
        )
    lineas = [f"{DIR_REFERENCIAS}/{archivo.name}" for archivo in archivos]
    ruta = carpeta / salida
    ruta.write_text("\n".join(lineas) + "\n", encoding="utf-8")
    return ruta


def comprobar_ids_ani(df_ani, df_referencias, ids_muestras):
    """Comprueba que los IDs de ani.tsv existan en referencias.csv y en la lista de muestras.

    Si todo coincide, no devuelve nada. Si no, lanza ValueError diciendo qué falta.
    """
    if df_ani.empty:
        return
    refs_en_ani = {id_desde_ruta(ruta) for ruta in df_ani["referencia"]}
    muestras_en_ani = {id_desde_ruta(ruta) for ruta in df_ani["query"]}
    refs_desconocidas = sorted(refs_en_ani - set(df_referencias["id_referencia"]))
    muestras_desconocidas = sorted(muestras_en_ani - set(ids_muestras))
    problemas = []
    if refs_desconocidas:
        problemas.append(f"Referencias que no están en referencias.csv: {refs_desconocidas}")
    if muestras_desconocidas:
        problemas.append(f"Muestras que no están en los metadatos: {muestras_desconocidas}")
    if problemas:
        raise ValueError("\n".join(problemas))


def elegir_referencias_cercanas(df_ani, id_muestra, n=10):
    """Devuelve los IDs de las n referencias con mayor ANI para una muestra.

    Desempata por fragmentos mapeados (más es mejor) y después por nombre.
    Si fastANI no devolvió coincidencias, devuelve una lista vacía.
    """
    if df_ani.empty:
        return []
    df = df_ani.copy()
    df["id_muestra"] = df["query"].map(id_desde_ruta)
    df["id_referencia"] = df["referencia"].map(id_desde_ruta)
    df = df[df["id_muestra"] == id_muestra]
    df = df.sort_values(
        by=["ani", "fragmentos_mapeados", "id_referencia"],
        ascending=[False, False, True],
    )
    return df["id_referencia"].head(n).tolist()


def identificar(carpeta_corrida, id_muestra, ruta_referencias_csv, n_cercanas=10, hilos=4):
    """Identifica la especie de una muestra por ANI.

    Espera dentro de carpeta_corrida:
      genomas/<id_muestra>.fasta        la muestra
      referencias/<id_referencia>.fasta las referencias
    Escribe ani.tsv y lista_referencias.txt en carpeta_corrida.
    Devuelve un diccionario con la ruta de ani.tsv y las referencias cercanas.
    """
    carpeta = Path(carpeta_corrida)
    consulta = f"{DIR_GENOMAS}/{id_muestra}{EXT_FASTA}"
    if not (carpeta / consulta).exists():
        raise FileNotFoundError(f"No existe el genoma de la muestra: {carpeta / consulta}")

    df_referencias = cargar_referencias(ruta_referencias_csv)
    lista = escribir_lista_referencias(carpeta)
    ruta_ani = correr_fastani(carpeta, consulta, lista.name, hilos=hilos)
    df_ani = leer_ani(ruta_ani)
    comprobar_ids_ani(df_ani, df_referencias, [id_muestra])
    cercanas = elegir_referencias_cercanas(df_ani, id_muestra, n_cercanas)
    return {"ani": ruta_ani, "referencias_cercanas": cercanas}

def identificar_varias(carpeta_corrida, ids_muestras, ruta_referencias_csv, hilos=4):
    """
    Como identificar, pero con varias muestras a la vez (fastANI --ql).

    Así todas las muestras quedan en un solo ani.tsv y la segunda no pisa a la primera
    (era una de las "decisiones pendientes" del LEEME de la corrida de ejemplo).
    Devuelve {id_muestra: [referencias cercanas]}.
    """
    carpeta = Path(carpeta_corrida)
    consultas = [f"{DIR_GENOMAS}/{id_muestra}{EXT_FASTA}" for id_muestra in ids_muestras]
    for consulta in consultas:
        if not (carpeta / consulta).exists():
            raise FileNotFoundError(f"No existe el genoma de la muestra: {carpeta / consulta}")
    (carpeta / "lista_muestras.txt").write_text("\n".join(consultas) + "\n", encoding="utf-8")

    df_referencias = cargar_referencias(ruta_referencias_csv)
    lista = escribir_lista_referencias(carpeta)
    orden = ["fastANI", "--ql", "lista_muestras.txt", "--rl", lista.name,
             "-o", "ani.tsv", "-t", str(hilos)]
    try:
        subprocess.run(orden, cwd=carpeta, capture_output=True, text=True, check=True)
    except FileNotFoundError:
        raise RuntimeError("No se encontró fastANI. ¿Está instalado y en el PATH?")
    except subprocess.CalledProcessError as error:
        raise RuntimeError(f"fastANI falló (código {error.returncode}):\n{error.stderr}") from error

    df_ani = leer_ani(carpeta / "ani.tsv")
    comprobar_ids_ani(df_ani, df_referencias, ids_muestras)
    return {id_muestra: elegir_referencias_cercanas(df_ani, id_muestra) for id_muestra in ids_muestras}
