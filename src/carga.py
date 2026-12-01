"""
Etapas 1 y 2: carga y validación de los archivos de una corrida.

Se construye en los Pasos 2 y 3 del PLAN.md.
Temas del curso: lectura de archivos, rutas, diccionarios, pandas,
condicionales, conjuntos, excepciones (módulos 1, 2 y 3).

Reparto del trabajo:
- cargar_corrida revisa la ESTRUCTURA (que el archivo exista, no esté vacío y tenga
  las columnas acordadas). Si algo falla, lanza ArchivoInvalidoError y se detiene.
- validar_corrida revisa el CONTENIDO (rangos de valores e ID). Devuelve listas de
  errores y advertencias para mostrarlas todas juntas.
"""

from pathlib import Path

import pandas as pd
from Bio import Phylo

import config


class ArchivoInvalidoError(Exception):
    """Error propio: un archivo de entrada no cumple el contrato de datos."""


# Columnas que espera cada archivo (las del contrato de datos, en config.py).
COLUMNAS_POR_ARCHIVO = {
    "ani": config.COLUMNAS_ANI,
    "blast": config.COLUMNAS_BLAST,
    "virulencia": config.COLUMNAS_VIRULENCIA,
    "referencias": config.COLUMNAS_REFERENCIAS,
    "controles": config.COLUMNAS_CONTROLES,
    "metadatos": config.COLUMNAS_METADATOS,
}

# Columnas que son porcentajes: deben estar entre 0 y 100.
COLUMNAS_PORCENTAJE = {
    "ani": ["ani"],
    "blast": ["pident", "qcovs"],
    "virulencia": ["pct_identidad", "pct_cobertura"],
}

# Porcentajes que pueden ir vacíos (decisión D38, 2026-11-30): los sistemas de secreción
# (por ejemplo, TXSScan) no dan porcentaje de identidad. Una celda vacía aquí no es un error;
# un texto que no es número ("abc") sí lo sigue siendo.
PORCENTAJES_OPCIONALES = {("virulencia", "pct_identidad")}


def leer_tabla_sin_encabezado(ruta, columnas):
    """Lee un TSV sin encabezado y comprueba que tenga el número de columnas acordado."""
    tabla = pd.read_csv(ruta, sep="\t", header=None)

    if tabla.shape[1] != len(columnas):
        raise ArchivoInvalidoError(
            f"{ruta.name}: se esperaban {len(columnas)} columnas y se encontraron {tabla.shape[1]}"
        )

    tabla.columns = columnas
    return tabla


def revisar_columnas(tabla, columnas, nombre_archivo):
    """Comprueba que una tabla con encabezado tenga todas las columnas acordadas."""
    faltantes = set(columnas) - set(tabla.columns)

    if faltantes:
        raise ArchivoInvalidoError(
            f"{nombre_archivo}: faltan las columnas {sorted(faltantes)}"
        )


def leer_archivo(carpeta, clave):
    """
    Lee un archivo de la corrida. Lanza ArchivoInvalidoError si falta, está vacío
    o no tiene las columnas acordadas.
    """
    nombre_archivo = config.ARCHIVOS_CORRIDA[clave]
    ruta = Path(carpeta) / nombre_archivo

    if not ruta.exists():
        # Sin la ruta de la carpeta: en la app sería una carpeta temporal que no le dice nada al usuario.
        raise ArchivoInvalidoError(f"{nombre_archivo}: falta este archivo en la carpeta de la corrida")
    if ruta.stat().st_size == 0:
        raise ArchivoInvalidoError(f"{nombre_archivo}: el archivo está vacío")

    if clave == "arbol":
        return Phylo.read(ruta, "newick")
    if clave in ("ani", "blast"):
        # TSV sin encabezado: primero cuento columnas y después les pongo nombre.
        return leer_tabla_sin_encabezado(ruta, COLUMNAS_POR_ARCHIVO[clave])

    if clave == "virulencia":
        tabla = pd.read_csv(ruta, sep="\t")
    else:
        tabla = pd.read_csv(ruta)
    revisar_columnas(tabla, COLUMNAS_POR_ARCHIVO[clave], nombre_archivo)
    return tabla


def tabla_vacia(clave):
    """Tabla sin filas pero con las columnas acordadas. Reemplaza a un archivo que no se pudo leer."""
    return pd.DataFrame(columns=COLUMNAS_POR_ARCHIVO[clave])


def cargar_corrida(carpeta):
    """
    Lee todos los archivos de una corrida y los devuelve en un diccionario (modo ESTRICTO).

    Parámetros
    ----------
    carpeta : str o Path
        Carpeta con los archivos del contrato (ver config.ARCHIVOS_CORRIDA).

    Retorna
    -------
    dict
        {"ani": DataFrame, "blast": DataFrame, ..., "arbol": árbol de Biopython}

    Lanza ArchivoInvalidoError si un archivo falta, está vacío o no tiene las columnas acordadas.
    """
    datos = {}
    for clave in config.ARCHIVOS_CORRIDA:
        datos[clave] = leer_archivo(carpeta, clave)
    return datos


def cargar_corrida_con_problemas(carpeta):
    """
    Lee lo que se pueda de una corrida (modo TOLERANTE, alternativa A).

    Un archivo que falta, está vacío o no tiene las columnas acordadas no detiene la carga:
    queda como una tabla vacía (o None, si es el árbol) y su problema se anota.

    Retorna (datos, problemas). `problemas` es un diccionario {clave: mensaje} con los
    archivos que no se pudieron usar.
    """
    datos = {}
    problemas = {}

    for clave in config.ARCHIVOS_CORRIDA:
        try:
            datos[clave] = leer_archivo(carpeta, clave)
        except ArchivoInvalidoError as error:
            problemas[clave] = str(error)
            datos[clave] = None if clave == "arbol" else tabla_vacia(clave)

    return datos, problemas


def porcentaje_valido(valor_original, opcional):
    """
    Dice si un valor de una columna de porcentaje es aceptable.

    - Un número entre 0 y 100: válido.
    - Una celda vacía: válida solo si la columna es opcional (PORCENTAJES_OPCIONALES).
    - Un texto que no es número, o un número fuera de 0 a 100: no válido.

    Ojo: una celda vacía es NaN, y NaN < 0 y NaN > 100 dan False los dos. Por eso
    hay que preguntar por NaN aparte con pd.isna (ver T10 en la bitácora).
    """
    if pd.isna(valor_original):
        return opcional
    numero = pd.to_numeric(valor_original, errors="coerce")  # "abc" -> NaN
    if pd.isna(numero):
        return False
    return 0 <= numero <= 100


def revisar_porcentajes(datos, errores):
    """Agrega a `errores` cada valor de porcentaje vacío, que no sea número o esté fuera de 0 a 100."""
    for clave, columnas in COLUMNAS_PORCENTAJE.items():
        tabla = datos[clave]
        nombre_archivo = config.ARCHIVOS_CORRIDA[clave]

        for columna in columnas:
            opcional = (clave, columna) in PORCENTAJES_OPCIONALES
            for indice in tabla.index:
                valor = tabla.loc[indice, columna]
                if not porcentaje_valido(valor, opcional):
                    errores.append(
                        f"{nombre_archivo}: fila {indice + 1}, la columna '{columna}' vale "
                        f"{valor} (debe estar entre 0 y 100)"
                    )


def ids_en_analisis(datos):
    """Devuelve el conjunto de ID de muestra que aparecen en los archivos de análisis."""
    ids = set()

    # ani.tsv: "genomas/M01.fasta" -> "M01"
    for ruta in datos["ani"]["query"]:
        nombre = ruta.split("/")[-1]
        ids.add(nombre.replace(".fasta", ""))

    # blast.tsv: "M01|gyrB" -> "M01"
    for qseqid in datos["blast"]["qseqid"]:
        ids.add(qseqid.split("|")[0])

    # virulencia.tsv ya trae el ID limpio
    ids.update(datos["virulencia"]["muestra"])

    # árbol: nombres de las hojas (si el árbol se pudo leer)
    if datos["arbol"] is not None:
        for hoja in datos["arbol"].get_terminals():
            ids.add(hoja.name)

    return ids


def revisar_metadatos(datos, errores, advertencias):
    """Revisa que cada muestra de metadatos.csv exista en los análisis y que la plataforma sea conocida."""
    ids_analisis = ids_en_analisis(datos)
    metadatos = datos["metadatos"]

    for id_muestra in metadatos["id_muestra"]:
        if id_muestra not in ids_analisis:
            errores.append(f"metadatos.csv: la muestra {id_muestra} no aparece en los otros archivos")

    for plataforma in metadatos["plataforma"]:
        if plataforma not in config.PLATAFORMAS_CONOCIDAS:
            advertencias.append(f"metadatos.csv: plataforma no reconocida '{plataforma}'")


def validar_corrida(datos):
    """
    Revisa que los datos cumplan el contrato.

    Retorna una tupla (errores, advertencias): dos listas de textos.
    Los errores detienen la corrida; las advertencias van al reporte.
    """
    errores = []
    advertencias = []

    revisar_porcentajes(datos, errores)
    revisar_metadatos(datos, errores, advertencias)

    return errores, advertencias


def depurar_corrida(datos):
    """
    Quita solo las filas con problemas, en vez de detener la corrida (modo TOLERANTE, alternativa B).

    - Porcentajes que no son números o están fuera de 0 a 100: se descarta esa fila.
    - Muestras de metadatos.csv que no aparecen en los otros archivos: se descarta esa fila.
    - Plataformas no reconocidas: solo se avisa.

    Retorna (datos_depurados, avisos). No modifica el diccionario original.
    """
    datos = dict(datos)  # copia del diccionario, para no cambiar el original
    avisos = []

    for clave, columnas in COLUMNAS_PORCENTAJE.items():
        tabla = datos[clave].copy()
        nombre_archivo = config.ARCHIVOS_CORRIDA[clave]
        filas_malas = set()

        for columna in columnas:
            opcional = (clave, columna) in PORCENTAJES_OPCIONALES
            # to_numeric con errors="coerce" convierte en NaN lo que no sea un número (por ejemplo "abc").
            valores = pd.to_numeric(tabla[columna], errors="coerce")
            for indice in tabla.index:
                if not porcentaje_valido(tabla.loc[indice, columna], opcional):
                    filas_malas.add(indice)
                    avisos.append(
                        f"{nombre_archivo}: se descartó la fila {indice + 1} porque '{columna}' vale "
                        f"{tabla.loc[indice, columna]} (debe ser un número entre 0 y 100)"
                    )
            tabla[columna] = valores

        datos[clave] = tabla.drop(index=sorted(filas_malas))

    ids_analisis = ids_en_analisis(datos)
    metadatos = datos["metadatos"]
    sin_analisis = ~metadatos["id_muestra"].isin(ids_analisis)
    for id_muestra in metadatos.loc[sin_analisis, "id_muestra"]:
        avisos.append(f"metadatos.csv: la muestra {id_muestra} no aparece en los otros archivos; se ignoró")
    datos["metadatos"] = metadatos[~sin_analisis]

    for plataforma in datos["metadatos"]["plataforma"]:
        if plataforma not in config.PLATAFORMAS_CONOCIDAS:
            avisos.append(f"metadatos.csv: plataforma no reconocida '{plataforma}'")

    return datos, avisos


def ids_de_muestras(datos):
    """
    Lista de muestras a reportar: las de metadatos.csv y, además, las que aparecen en los
    archivos de análisis sin estar en metadatos.csv (no son referencias ni controles).
    """
    muestras = list(datos["metadatos"]["id_muestra"])
    excluir = set(datos["referencias"]["id_referencia"]) | set(datos["controles"]["id_control"])

    for id_muestra in sorted(ids_en_analisis(datos)):
        if id_muestra not in muestras and id_muestra not in excluir:
            muestras.append(id_muestra)

    return muestras


# Prueba rápida. Se corre desde la raíz del proyecto con:  python -m src.carga
if __name__ == "__main__":
    datos = cargar_corrida(config.CARPETA_ENTRADA)
    print("Elementos:", len(datos))
    for clave, valor in datos.items():
        if clave == "arbol":
            print(clave, "->", len(valor.get_terminals()), "hojas")
        else:
            print(clave, "->", valor.shape)

    errores, advertencias = validar_corrida(datos)
    print("Errores:", errores)
    print("Advertencias:", advertencias)
