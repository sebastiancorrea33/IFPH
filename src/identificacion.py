"""
Etapas 5, 6 y 8: especie por ANI, especie por genes marcadores y nivel de confianza.

Se construye en los Pasos 5, 6 y 8 del PLAN.md.
Temas del curso: groupby, sort_values, idxmax, Counter, condicionales,
funciones con varios parámetros, estadística descriptiva (módulos 2, 3 y 4).
"""

from collections import Counter

import pandas as pd

import config

# Saca el ID de una ruta de fastANI: "referencias/REF_Xeu_02.fasta" -> "REF_Xeu_02"
#   ([^/]+)   grupo: uno o más caracteres que no sean "/" (el nombre del archivo sin carpeta)
#   \.fasta$  seguido de ".fasta" al final del texto
PATRON_ID_RUTA = r"([^/]+)\.fasta$"


def especie_por_ani(df_ani, df_referencias):
    """
    Por muestra: especie de la mejor referencia, ANI, margen y si supera el umbral.

    Retorna un DataFrame con una fila por muestra y las columnas:
    muestra, id_referencia, especie, patovar_referencia, ani, fraccion_mapeada,
    siguiente_especie, ani_siguiente, margen, supera_umbral.
    Las muestras que no están en ani.tsv (por ejemplo CTRL_NEG) no aparecen.
    """
    tabla = df_ani.copy()

    # 1. Sacar los ID de las rutas con la expresión regular.
    tabla["muestra"] = tabla["query"].str.extract(PATRON_ID_RUTA, expand=False)
    tabla["id_referencia"] = tabla["referencia"].str.extract(PATRON_ID_RUTA, expand=False)

    # 2. Unir con referencias.csv para saber la especie de cada referencia.
    tabla = tabla.merge(df_referencias, on="id_referencia", how="left")
    tabla = tabla.rename(columns={"patovar": "patovar_referencia"})

    # 3. Qué fracción del genoma se usó para calcular el ANI.
    tabla["fraccion_mapeada"] = tabla["fragmentos_mapeados"] / tabla["fragmentos_totales"]

    # 4. Mejor referencia de cada muestra: la fila con el ANI más alto.
    indices_mejores = tabla.groupby("muestra")["ani"].idxmax()
    mejores = tabla.loc[indices_mejores].copy()

    # 5. Margen: diferencia con la mejor referencia de OTRA especie.
    siguientes_especies = []
    anis_siguientes = []
    for _, mejor in mejores.iterrows():
        otras = tabla[(tabla["muestra"] == mejor["muestra"]) & (tabla["especie"] != mejor["especie"])]
        if otras.empty:
            siguientes_especies.append(None)
            anis_siguientes.append(None)
        else:
            siguiente = otras.loc[otras["ani"].idxmax()]
            siguientes_especies.append(siguiente["especie"])
            anis_siguientes.append(siguiente["ani"])

    mejores["siguiente_especie"] = siguientes_especies
    mejores["ani_siguiente"] = anis_siguientes
    mejores["margen"] = mejores["ani"] - mejores["ani_siguiente"]

    # 6. Supera el umbral si el ANI es alto Y se calculó sobre suficiente genoma.
    mejores["supera_umbral"] = (mejores["ani"] >= config.UMBRAL_ANI) & (
        mejores["fraccion_mapeada"] >= config.MIN_FRACCION_MAPEADA
    )

    columnas = [
        "muestra", "id_referencia", "especie", "patovar_referencia", "ani", "fraccion_mapeada",
        "siguiente_especie", "ani_siguiente", "margen", "supera_umbral",
    ]
    return mejores[columnas].reset_index(drop=True)


def mejor_hit_por_gen(df_blast_limpio):
    """
    Devuelve el mejor hit (bitscore más alto) de cada gen de cada muestra.

    Recibe la tabla de BLAST ya normalizada y filtrada (Paso 4), con la columna `especie`.
    Agrega las columnas `muestra` y `gen`, sacadas de `qseqid` ("M01|gyrB").
    """
    tabla = df_blast_limpio.copy()
    if tabla.empty:
        # Sin hits (por ejemplo, blast.tsv no se pudo leer): tabla vacía con las columnas nuevas.
        return tabla.assign(muestra=pd.Series(dtype=object), gen=pd.Series(dtype=object))

    # "M01|gyrB" -> muestra "M01", gen "gyrB"
    partes = tabla["qseqid"].str.split("|", expand=True)
    tabla["muestra"] = partes[0]
    tabla["gen"] = partes[1]

    # Ordeno de mayor a menor bitscore y me quedo con la primera fila de cada (muestra, gen).
    tabla = tabla.sort_values("bitscore", ascending=False)
    mejores = tabla.drop_duplicates(subset=["muestra", "gen"], keep="first")

    return mejores.sort_index().reset_index(drop=True)  # vuelvo al orden original del archivo


def nombre_de_referencia(id_referencia, df_referencias):
    """'REF_Pst_01' -> 'Pseudomonas syringae pv. tomato (REF_Pst_01)'. Si no está en la tabla, el ID tal cual."""
    if df_referencias is None or id_referencia not in set(df_referencias["id_referencia"]):
        return id_referencia
    fila = df_referencias[df_referencias["id_referencia"] == id_referencia].iloc[0]
    nombre = fila["especie"]
    if not pd.isna(fila["patovar"]) and str(fila["patovar"]).strip():
        patovar = str(fila["patovar"]).strip()
        nombre += f" {patovar}" if patovar.lower().startswith("pv") else f" pv. {patovar}"
    return f"{nombre} ({id_referencia})"


def referencia_del_hit(fila, ids_referencia):
    """
    De qué referencia es un resultado de BLAST.

    Con los archivos de IFPH, sseqid es 'REF_Pst_01|gyrB' y la referencia es 'REF_Pst_01'.
    Si no (por ejemplo, los datos simulados 'sim|SIM_000101'), se usa el nombre de sscinames.
    """
    posible = str(fila["sseqid"]).split("|")[0]
    return posible if posible in ids_referencia else str(fila["sscinames"])


def unir_con_y(palabras):
    """['gyrB', 'rpoD', 'rpoB'] -> 'gyrB, rpoD y rpoB'."""
    palabras = list(palabras)
    if len(palabras) <= 1:
        return "".join(palabras)
    return ", ".join(palabras[:-1]) + " y " + palabras[-1]


def especie_por_genes(df_blast_limpio, df_referencias=None, genes_buscados=None):
    """
    Por muestra: especie según cada gen marcador, con qué referencia encajan y qué genes faltan.

    Retorna un DataFrame con una fila por muestra y las columnas:
    muestra, especie_genes, genes_coinciden, genes_totales, especies_distintas, detalle,
    genes_encajan, referencia_genes, genes_faltantes.

    - `especie_genes`: la especie de la mayoría de los genes (más de la mitad); None si no hay mayoría.
    - `genes_encajan`: los genes cuyo mejor resultado es esa especie ("gyrB, rpoD, rpoB").
    - `referencia_genes`: la referencia con la que más encajan ("Pseudomonas syringae pv. tomato (REF_Pst_01)").
    - `genes_faltantes` (decisión D49): genes que se buscaron en la corrida y la muestra no tiene. Las
      referencias tienen todos los genes buscados, así que si a la muestra le falta uno, no encaja del todo
      con la referencia y la confianza baja. `genes_buscados` es la lista de genes de la corrida; si no se da,
      se usan los que aparecen en la tabla.
    """
    mejores = mejor_hit_por_gen(df_blast_limpio)
    if genes_buscados is None:
        genes_buscados = sorted(set(mejores["gen"])) if not mejores.empty else []
    ids_referencia = set(df_referencias["id_referencia"]) if df_referencias is not None else set()
    filas = []

    for muestra, grupo in mejores.groupby("muestra", sort=False):
        conteo = Counter(grupo["especie"])               # {especie: cuántos genes la dan}
        especie_comun, coinciden = conteo.most_common(1)[0]
        genes_totales = len(grupo)

        if coinciden > genes_totales / 2:
            especie_genes = especie_comun
        else:
            especie_genes = None                         # ninguna especie tiene mayoría

        detalle = "; ".join(f"{gen}: {especie}" for gen, especie in zip(grupo["gen"], grupo["especie"]))

        # Genes que encajan con la especie de la mayoría y la referencia que más se repite entre ellos.
        encajan = grupo[grupo["especie"] == especie_comun]
        referencias = Counter(referencia_del_hit(fila, ids_referencia) for _, fila in encajan.iterrows())
        referencia = referencias.most_common(1)[0][0]
        faltantes = [gen for gen in genes_buscados if gen not in set(grupo["gen"])]

        filas.append({
            "muestra": muestra,
            "especie_genes": especie_genes,
            "genes_coinciden": coinciden,
            "genes_totales": genes_totales,
            "especies_distintas": len(conteo),
            "detalle": detalle,
            "genes_encajan": ", ".join(encajan["gen"]),
            "referencia_genes": nombre_de_referencia(referencia, df_referencias),
            "genes_faltantes": ", ".join(faltantes),
        })

    # columns=... asegura las columnas aunque no haya ninguna fila
    return pd.DataFrame(filas, columns=["muestra", "especie_genes", "genes_coinciden",
                                        "genes_totales", "especies_distintas", "detalle",
                                        "genes_encajan", "referencia_genes", "genes_faltantes"])


def numero_con_coma(valor):
    """98.9412 -> "98,94" (dos decimales, con coma decimal)."""
    return f"{valor:.2f}".replace(".", ",")


def nivel_de_confianza(evidencia_ani, evidencia_genes, evidencia_arbol):
    """
    Combina las tres evidencias y devuelve (especie_final, confianza, motivo).
    confianza es "alta", "media" o "baja".

    Cada evidencia es un diccionario (una fila de especie_por_ani, especie_por_genes o
    filogenia_por_muestra) o None si la muestra no tiene esa evidencia.
    Regla: docs/flujo_programacion.md. El ANI pesa más porque compara el genoma completo.
    """
    motivos = []

    # --- 1. Qué especie apoya cada evidencia (None = no apoya ninguna) ---
    especie_ani = None
    if evidencia_ani is None:
        motivos.append("sin datos de ANI")
    elif evidencia_ani["supera_umbral"]:
        especie_ani = evidencia_ani["especie"]
        motivos.append(f"ANI {numero_con_coma(evidencia_ani['ani'])} % con {especie_ani}")
    else:
        motivos.append(
            f"ANI {numero_con_coma(evidencia_ani['ani'])} % con {evidencia_ani['especie']}, "
            f"bajo el umbral de {config.UMBRAL_ANI:g} %"  # :g quita los ceros sobrantes (95.0 -> 95)
        )

    especie_genes = None
    genes_completos = False
    if evidencia_genes is None:
        motivos.append("sin resultados de genes marcadores")
    elif evidencia_genes["especie_genes"] is None:
        motivos.append(
            f"los genes marcadores no coinciden entre sí "
            f"({evidencia_genes['especies_distintas']} especies distintas)"
        )
    else:
        especie_genes = evidencia_genes["especie_genes"]
        faltantes = [g for g in str(evidencia_genes.get("genes_faltantes") or "").split(", ") if g]
        encajan = [g for g in str(evidencia_genes.get("genes_encajan") or "").split(", ") if g]
        referencia = evidencia_genes.get("referencia_genes") or especie_genes
        # Completos: todos los genes encontrados dan la misma especie Y no falta ninguno de los buscados (D49).
        genes_completos = (evidencia_genes["genes_coinciden"] == evidencia_genes["genes_totales"]) and not faltantes
        if encajan:
            texto = f"los genes marcadores {unir_con_y(encajan)} encajan con {referencia}"
        else:
            texto = (f"{evidencia_genes['genes_coinciden']} de {evidencia_genes['genes_totales']} "
                     f"genes marcadores dan {especie_genes}")
        if evidencia_genes["genes_coinciden"] != evidencia_genes["genes_totales"]:
            # El detalle viene como "gyrB: especie; rpoD: especie; ..."; busco los genes que dan otra especie.
            discrepan = [parte for parte in evidencia_genes["detalle"].split("; ")
                         if parte.split(": ", 1)[1] != especie_genes]
            texto += f" ({', '.join(discrepan)})"
        if faltantes:
            texto += f"; la muestra no tiene {unir_con_y(faltantes)}, que la referencia sí tiene"
        motivos.append(texto)

    especie_arbol = None
    if evidencia_arbol is None or evidencia_arbol["vecino"] is None:
        motivos.append("no está en el árbol")
    elif evidencia_arbol["soporte_suficiente"]:
        especie_arbol = evidencia_arbol["especie_vecino"]
        motivos.append(
            f"vecino en el árbol: {evidencia_arbol['vecino']} ({especie_arbol}), "
            f"bootstrap {evidencia_arbol['bootstrap']:.0f}"
        )
    else:
        motivos.append(
            f"vecino en el árbol: {evidencia_arbol['vecino']} ({evidencia_arbol['especie_vecino']}), "
            f"pero el bootstrap {evidencia_arbol['bootstrap']:.0f} está bajo el mínimo de {config.MIN_BOOTSTRAP}"
        )

    motivo = "; ".join(motivos)

    # --- 2. Aplicar la regla ---
    if especie_ani is not None:
        genes_de_acuerdo = especie_genes == especie_ani
        arbol_de_acuerdo = especie_arbol == especie_ani

        if genes_de_acuerdo and genes_completos and arbol_de_acuerdo:
            return especie_ani, "alta", motivo
        if genes_de_acuerdo or arbol_de_acuerdo:
            return especie_ani, "media", motivo
        # El ANI no tiene apoyo de ninguna otra evidencia.
        return especie_ani, "baja", motivo

    hay_datos_de_ani = evidencia_ani is not None
    if not hay_datos_de_ani and especie_genes is not None and especie_genes == especie_arbol:
        # No hay ANI, pero genes y árbol coinciden.
        return especie_genes, "media", motivo

    # ANI bajo el umbral, evidencias distintas o falta de evidencia: no se asigna especie.
    return None, "baja", motivo


def identificar_muestras(tabla_ani, tabla_genes, tabla_arbol, ids_muestras):
    """
    Aplica nivel_de_confianza a cada muestra.

    Recibe las tablas de especie_por_ani, especie_por_genes y filogenia_por_muestra.
    Retorna un DataFrame con: muestra, especie_final, confianza, motivo.
    """
    # Convierto cada tabla en un diccionario {muestra: fila como diccionario}.
    por_ani = tabla_ani.set_index("muestra").to_dict("index")
    por_genes = tabla_genes.set_index("muestra").to_dict("index")
    por_arbol = tabla_arbol.set_index("muestra").to_dict("index")

    filas = []
    for id_muestra in ids_muestras:
        especie, confianza, motivo = nivel_de_confianza(
            por_ani.get(id_muestra),     # .get devuelve None si la muestra no está
            por_genes.get(id_muestra),
            por_arbol.get(id_muestra),
        )
        filas.append({
            "muestra": id_muestra,
            "especie_final": especie,
            "confianza": confianza,
            "motivo": motivo,
        })

    return pd.DataFrame(filas)


# Prueba rápida. Se corre desde la raíz del proyecto con:  python -m src.identificacion
if __name__ == "__main__":
    from src.carga import cargar_corrida
    from src.filogenia import filogenia_por_muestra
    from src.limpieza import construir_tabla_sinonimos, filtrar_blast, normalizar_blast

    pd.set_option("display.width", 200)  # que las tablas no se partan en varias líneas

    datos = cargar_corrida(config.CARPETA_ENTRADA)
    sinonimos = construir_tabla_sinonimos(pd.read_csv(config.ARCHIVO_HOSPEDANTES))
    blast_limpio = filtrar_blast(normalizar_blast(datos["blast"], sinonimos))
    ids = list(datos["metadatos"]["id_muestra"]) + list(datos["controles"]["id_control"])

    tabla_ani = especie_por_ani(datos["ani"], datos["referencias"])
    tabla_genes = especie_por_genes(blast_limpio)
    tabla_arbol = filogenia_por_muestra(datos["arbol"], datos["referencias"], ids)

    print("=== Paso 5: especie por ANI ===")
    print(tabla_ani[["muestra", "especie", "ani", "margen", "supera_umbral"]].round(2))
    print("\n=== Paso 6: especie por genes marcadores ===")
    print(tabla_genes[["muestra", "especie_genes", "genes_coinciden", "genes_totales"]])
    print("\n=== Paso 8: nivel de confianza ===")
    for _, fila in identificar_muestras(tabla_ani, tabla_genes, tabla_arbol, ids).iterrows():
        print(f"{fila['muestra']}: {fila['especie_final']} | confianza {fila['confianza']}")
        print(f"   motivo: {fila['motivo']}")
