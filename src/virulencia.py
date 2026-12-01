"""
Etapa 9: virulencia y patovar.

Se construye en el Paso 10 del PLAN.md.
Temas del curso: pivot_table, conjuntos, índice de Jaccard (módulo 6),
Seaborn (mapa de calor) (módulos 3 y 6).
"""

import re
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

import config


def filtrar_virulencia(df_virulencia):
    """Quita los genes con cobertura baja (pueden estar incompletos)."""
    return df_virulencia[df_virulencia["pct_cobertura"] >= config.MIN_COBERTURA_VIRULENCIA]


def matriz_presencia_ausencia(df_virulencia):
    """DataFrame muestras x genes con 1 (presente) y 0 (ausente)."""
    tabla = df_virulencia.copy()
    tabla["presente"] = 1

    matriz = tabla.pivot_table(
        index="muestra",       # una fila por muestra
        columns="gen",         # una columna por gen
        values="presente",
        aggfunc="max",         # si un gen aparece dos veces en la misma muestra, sigue siendo 1
        fill_value=0,          # las combinaciones que no existen son 0 (ausente)
    )
    return matriz


def jaccard(conjunto_a, conjunto_b):
    """Índice de Jaccard = |A ∩ B| / |A ∪ B|."""
    union = conjunto_a | conjunto_b
    if not union:
        return 0.0  # los dos conjuntos están vacíos: no hay nada que comparar
    return len(conjunto_a & conjunto_b) / len(union)


def nombres_de_gen(nombre):
    """
    Devuelve el conjunto de nombres (en minúsculas) con que se conoce un gen.

    PHI-base escribe los genes con su propia capitalización y con alias separados por "__",
    a veces con un identificador entre paréntesis (decisión D41):
        "Hopab2__Avrptob"        -> {"hopab2", "avrptob"}
        "Alda_(pspto_0092)"      -> {"alda"}
        "hrpG"                   -> {"hrpg"}
    Así "avrPtoB" de hospedantes.csv y "Avrptob" de PHI-base cuentan como el mismo gen.
    """
    nombres = set()
    for alias in str(nombre).split("__"):
        alias = re.sub(r"_?\(.*?\)", "", alias).strip().lower()   # quita "(pspto_0092)"
        if alias:
            nombres.add(alias)
    return nombres


def genes_por_muestra(df_virulencia):
    """Devuelve un diccionario {muestra: conjunto de nombres de genes en minúsculas, con sus alias}."""
    genes = {}
    for muestra, grupo in df_virulencia.groupby("muestra"):
        genes[muestra] = set()
        for gen in grupo["gen"]:
            genes[muestra] |= nombres_de_gen(gen)
    return genes


def genes_de_perfiles(df_hospedantes):
    """Todos los genes que aparecen en algún perfil de hospedantes.csv (en minúsculas)."""
    universo = set()
    for perfil in df_hospedantes["genes_esperados"].dropna():
        universo |= {gen.strip().lower() for gen in perfil.split(";")}
    return universo


def patovar_probable(genes_muestra, df_hospedantes, especie):
    """
    Devuelve (patovar, similitud, genes_faltantes) para la especie dada.

    Compara los genes de la muestra con el perfil (`genes_esperados`) de cada fila de
    hospedantes.csv de esa especie. Si la especie es None o no está en hospedantes.csv,
    compara con todos los perfiles.

    - patovar: el del perfil más parecido. Es None si la similitud está bajo
      config.MIN_JACCARD (no determinado) o si el mejor perfil es de la especie sin patovar.
    - similitud: el índice de Jaccard con el mejor perfil.
    - genes_faltantes: genes del mejor perfil que la muestra no tiene (conjunto).
    """
    perfiles = df_hospedantes[df_hospedantes["especie"] == especie]
    if perfiles.empty:
        perfiles = df_hospedantes

    # Solo cuentan los genes que aparecen en algún perfil (D41). Con datos reales, DIAMOND
    # encuentra cientos de genes (reguladores, metabolismo...); si entraran todos en la unión,
    # el Jaccard nunca pasaría de unas centésimas aunque estén todos los genes del perfil.
    # Y solo los de los perfiles con los que se compara (los de la especie): un perfil de otra especie
    # puede traer genes muy comunes que inflan la unión (D46).
    genes_muestra = {gen.lower() for gen in genes_muestra} & genes_de_perfiles(perfiles)

    mejor_patovar = None
    mejor_similitud = -1.0
    mejores_faltantes = set()

    for _, perfil in perfiles.iterrows():
        nombres_perfil = [gen.strip() for gen in perfil["genes_esperados"].split(";")]
        genes_perfil = {gen.lower() for gen in nombres_perfil}
        similitud = jaccard(genes_muestra, genes_perfil)

        if similitud > mejor_similitud:
            mejor_similitud = similitud
            mejor_patovar = None if pd.isna(perfil["patovar"]) else perfil["patovar"]
            # Los faltantes se muestran con el nombre de hospedantes.csv ("avrPtoB", no "avrptob").
            mejores_faltantes = {gen for gen in nombres_perfil if gen.lower() not in genes_muestra}

    if mejor_similitud < config.MIN_JACCARD:
        mejor_patovar = None

    return mejor_patovar, mejor_similitud, mejores_faltantes


def patovar_por_muestra(df_virulencia, df_hospedantes, resultados_identificacion):
    """
    Aplica patovar_probable a cada muestra de la identificación.

    Usa la especie final de cada muestra (Paso 8). Retorna un DataFrame con:
    muestra, patovar, jaccard, genes_faltantes, patovar_determinado.
    `patovar_determinado` es False si la similitud está bajo config.MIN_JACCARD.
    """
    genes = genes_por_muestra(filtrar_virulencia(df_virulencia))
    filas = []

    for _, fila in resultados_identificacion.iterrows():
        genes_muestra = genes.get(fila["muestra"], set())  # vacío si no tiene genes
        patovar, similitud, faltantes = patovar_probable(genes_muestra, df_hospedantes, fila["especie_final"])
        filas.append({
            "muestra": fila["muestra"],
            "patovar": patovar,
            "jaccard": similitud,
            "genes_faltantes": ", ".join(sorted(faltantes)),
            "patovar_determinado": similitud >= config.MIN_JACCARD,
        })

    return pd.DataFrame(filas)


def matriz_para_mapa(matriz, df_hospedantes, max_genes=40):
    """
    Si hay demasiados genes para un mapa legible, deja solo los que están en algún perfil
    de hospedantes.csv (con datos reales DIAMOND encuentra cientos). Con pocos genes no cambia nada.
    """
    if matriz.shape[1] <= max_genes:
        return matriz
    universo = genes_de_perfiles(df_hospedantes)
    columnas = [gen for gen in matriz.columns if nombres_de_gen(gen) & universo]
    return matriz[columnas]


def dibujar_mapa_de_calor(matriz, ruta_salida):
    """Guarda un mapa de calor de la matriz de presencia/ausencia."""
    ruta_salida = Path(ruta_salida)
    ruta_salida.parent.mkdir(parents=True, exist_ok=True)

    # El ancho crece con el número de genes y el alto con el de muestras.
    figura, ejes = plt.subplots(figsize=(max(9, 0.5 * matriz.shape[1]), max(4, 0.5 * matriz.shape[0] + 1.5)))
    sns.heatmap(
        matriz,
        ax=ejes,
        cmap="Greens",        # 0 = blanco, 1 = verde
        cbar=False,           # no hace falta barra de color: solo hay 0 y 1
        linewidths=0.5,       # líneas grises entre celdas
        linecolor="lightgray",
        annot=True,           # escribe el 0 o el 1 dentro de cada celda
    )
    ejes.set_title("Genes de virulencia por muestra (1 = presente)")
    ejes.set_xlabel("Gen")
    ejes.set_ylabel("Muestra")
    ejes.tick_params(axis="y", rotation=0)  # nombres de las muestras en horizontal
    figura.tight_layout()
    figura.savefig(ruta_salida, dpi=150)
    plt.close(figura)


# Prueba rápida. Se corre desde la raíz del proyecto con:  python -m src.virulencia
if __name__ == "__main__":
    from src.carga import cargar_corrida
    from src.filogenia import filogenia_por_muestra
    from src.identificacion import especie_por_ani, especie_por_genes, identificar_muestras
    from src.limpieza import construir_tabla_sinonimos, filtrar_blast, normalizar_blast

    pd.set_option("display.width", 200)
    pd.set_option("display.max_columns", None)  # mostrar todas las columnas, sin "..."

    datos = cargar_corrida(config.CARPETA_ENTRADA)
    hospedantes = pd.read_csv(config.ARCHIVO_HOSPEDANTES)
    sinonimos = construir_tabla_sinonimos(hospedantes)
    ids = list(datos["metadatos"]["id_muestra"]) + list(datos["controles"]["id_control"])
    identificacion = identificar_muestras(
        especie_por_ani(datos["ani"], datos["referencias"]),
        especie_por_genes(filtrar_blast(normalizar_blast(datos["blast"], sinonimos))),
        filogenia_por_muestra(datos["arbol"], datos["referencias"], ids),
        ids,
    )

    matriz = matriz_presencia_ausencia(filtrar_virulencia(datos["virulencia"]))
    print("=== Matriz de presencia/ausencia ===")
    print(matriz)

    print("\n=== Patovar probable ===")
    print(patovar_por_muestra(datos["virulencia"], hospedantes, identificacion).round(2))

    ruta = config.CARPETA_RESULTADOS / "mapa_virulencia.png"
    dibujar_mapa_de_calor(matriz, ruta)
    print("\nFigura guardada en", ruta)
