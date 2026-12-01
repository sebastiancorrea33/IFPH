"""
Etapa 3: limpieza y normalización.

Se construye en el Paso 4 del PLAN.md.
Temas del curso: expresiones regulares, pandas (filtrado, duplicados,
datos faltantes), diccionarios (módulos 2 y 3).
"""

import re

import pandas as pd

import config

# Patrón para leer un nombre de BLAST como "Pseudomonas syringae pv. tomato str. SIM-3000":
#   ^             desde el inicio del texto
#   (\w+ [\w.]+)  grupo 1: género y especie, dos palabras ("Pseudomonas syringae", "Pseudomonas sp.")
#   (?: pv\. (\w+))?  opcional: " pv. " seguido del patovar (grupo 2)
# Lo que viene después (la cepa, "str. SIM-3000") no se captura y se descarta.
PATRON_NOMBRE = re.compile(r"^(\w+ [\w.]+)(?: pv\. (\w+))?")


def normalizar_nombre(nombre_crudo):
    """
    Limpia un nombre científico y separa el patovar.

    Ejemplo: "Xanthomonas perforans str. SIM-91" -> ("Xanthomonas perforans", None)
             "Pseudomonas syringae pv. tomato str. SIM-3000" -> ("Pseudomonas syringae", "tomato")
    """
    coincidencia = PATRON_NOMBRE.match(nombre_crudo.strip())

    if coincidencia is None:
        # No tiene la forma "Género especie": se devuelve tal cual.
        return nombre_crudo.strip(), None

    especie = coincidencia.group(1)
    patovar = coincidencia.group(2)  # None si el nombre no trae "pv."
    return especie, patovar


def construir_tabla_sinonimos(df_hospedantes):
    """Devuelve un diccionario {sinónimo: (especie_aceptada, patovar)}."""
    sinonimos = {}

    for _, fila in df_hospedantes.iterrows():
        if pd.isna(fila["sinonimos"]):
            continue  # esta especie no tiene sinónimos

        patovar = None if pd.isna(fila["patovar"]) else fila["patovar"]

        for sinonimo in fila["sinonimos"].split(";"):
            sinonimos[sinonimo.strip()] = (fila["especie"], patovar)

    return sinonimos


def traducir_sinonimo(especie, patovar, sinonimos):
    """
    Si el nombre es un sinónimo antiguo, devuelve el nombre aceptado.
    Si no, devuelve el mismo nombre.

    Ejemplo: ("Xanthomonas perforans", None) -> ("Xanthomonas euvesicatoria", "perforans")
    """
    # El sinónimo puede venir con patovar ("Xanthomonas cynarae pv. gardneri") o sin él.
    if patovar is None:
        nombre = especie
    else:
        nombre = f"{especie} pv. {patovar}"

    if nombre in sinonimos:
        return sinonimos[nombre]
    return especie, patovar


def normalizar_blast(df_blast, sinonimos):
    """
    Agrega a la tabla de BLAST las columnas `especie` y `patovar`, ya limpias y traducidas.
    No modifica la tabla original: devuelve una copia.
    """
    tabla = df_blast.copy()
    especies = []
    patovares = []

    for nombre_crudo in tabla["sscinames"]:
        especie, patovar = normalizar_nombre(nombre_crudo)
        especie, patovar = traducir_sinonimo(especie, patovar, sinonimos)
        especies.append(especie)
        patovares.append(patovar)

    tabla["especie"] = especies
    tabla["patovar"] = patovares
    return tabla


# Patrón para quitar el prefijo "pv." de un patovar (decisión D39, 2026-11-30):
#   ^pv\.?\s*   "pv." o "pv" al inicio, con o sin espacios después. No distingue mayúsculas.
PATRON_PREFIJO_PV = re.compile(r"^pv\.?\s*", re.IGNORECASE)


def limpiar_patovar(valor):
    """
    Deja el patovar sin el prefijo "pv.", como está en hospedantes.csv.

    Ejemplos: "pv. tomato" -> "tomato";  "tomato" -> "tomato";  "" o NaN -> None
    """
    if pd.isna(valor):
        return None
    texto = PATRON_PREFIJO_PV.sub("", str(valor).strip())
    return texto if texto else None


def normalizar_patovares(datos):
    """
    Aplica limpiar_patovar a las columnas de patovar de referencias.csv y controles.csv.

    IFPH escribe "pv. tomato" y nosotros "tomato": así las dos formas valen.
    Retorna un diccionario nuevo; no cambia el original.
    """
    datos = dict(datos)
    for clave, columna in [("referencias", "patovar"), ("controles", "patovar_esperado")]:
        tabla = datos.get(clave)
        if tabla is not None and columna in tabla.columns:
            tabla = tabla.copy()
            tabla[columna] = tabla[columna].map(limpiar_patovar)
            datos[clave] = tabla
    return datos


def filtrar_blast(df_blast):
    """Aplica los umbrales de config.py (identidad, cobertura, e-value)."""
    pasa_identidad = df_blast["pident"] >= config.MIN_PIDENT
    pasa_cobertura = df_blast["qcovs"] >= config.MIN_QCOV
    pasa_evalue = df_blast["evalue"] <= config.MAX_EVALUE

    return df_blast[pasa_identidad & pasa_cobertura & pasa_evalue]


# Prueba rápida. Se corre desde la raíz del proyecto con:  python -m src.limpieza
if __name__ == "__main__":
    from src.carga import cargar_corrida

    print(normalizar_nombre("Xanthomonas perforans str. SIM-91"))
    print(normalizar_nombre("Pseudomonas syringae pv. tomato str. SIM-3000"))

    hospedantes = pd.read_csv(config.ARCHIVO_HOSPEDANTES)
    sinonimos = construir_tabla_sinonimos(hospedantes)
    print("Sinónimos:", sinonimos)

    blast = cargar_corrida(config.CARPETA_ENTRADA)["blast"]
    blast_limpio = filtrar_blast(normalizar_blast(blast, sinonimos))
    print("Filas antes del filtro:", len(blast), "| después:", len(blast_limpio))
