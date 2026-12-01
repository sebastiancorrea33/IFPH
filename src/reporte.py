"""
Etapa 10: cruce con la base de conocimiento y generación del reporte.

Se construye en el Paso 12 del PLAN.md.
Temas del curso: merge, diccionarios, JSON, escritura de archivos,
plantillas (Jinja2) (módulos 2 y 3).
"""

import base64
import json
from datetime import date
from pathlib import Path

import pandas as pd
from jinja2 import Environment, FileSystemLoader

import config
from src.carga import ids_de_muestras
from src.controles import evaluar_controles
from src.filogenia import dibujar_arbol, filogenia_por_muestra, nombre_corto
from src.identificacion import especie_por_ani, especie_por_genes, identificar_muestras, nombre_de_referencia
from src.limpieza import construir_tabla_sinonimos, filtrar_blast, normalizar_blast, normalizar_patovares
from src.virulencia import filtrar_virulencia, genes_de_perfiles, nombres_de_gen, patovar_por_muestra


def calcular_resultados(datos, df_hospedantes, problemas=None, avisos=None):
    """
    Corre las etapas de identificación, controles y virulencia sobre una corrida ya cargada.

    `problemas` ({clave: mensaje}) y `avisos` (lista) vienen del modo tolerante
    (cargar_corrida_con_problemas y depurar_corrida). Si no se pasan, se asume que no hubo.

    Retorna un diccionario con las tablas que necesita armar_reporte:
    "ani", "genes", "arbol", "identificacion", "patovar", "virulencia" (filtrada),
    "estado_corrida", "motivos_controles", "muestras", "no_disponibles" y "datos_incompletos".
    """
    problemas = problemas or {}
    datos_incompletos = list(problemas.values()) + list(avisos or [])

    # "pv. tomato" y "tomato" son lo mismo (D39): se deja siempre sin "pv.".
    datos = normalizar_patovares(datos)

    # Sin referencias.csv no se sabe de qué especie es cada referencia: el ANI y el árbol no sirven.
    if "referencias" in problemas:
        datos = dict(datos)
        datos["ani"] = datos["ani"].iloc[0:0]   # misma tabla, sin filas
        datos["arbol"] = None
        datos_incompletos.append("Sin referencias.csv no se puede saber la especie del ANI ni del árbol: "
                                 "solo se usan los genes marcadores.")

    sinonimos = construir_tabla_sinonimos(df_hospedantes)
    blast_limpio = filtrar_blast(normalizar_blast(datos["blast"], sinonimos))
    muestras = ids_de_muestras(datos)
    ids = muestras + list(datos["controles"]["id_control"])

    tabla_ani = especie_por_ani(datos["ani"], datos["referencias"])
    # Genes que se buscaron en la corrida: los que aparecen en blast.tsv antes de filtrar (D49).
    genes_buscados = sorted(set(datos["blast"]["qseqid"].astype(str).str.split("|").str[1].dropna()))
    tabla_genes = especie_por_genes(blast_limpio, datos["referencias"], genes_buscados)
    tabla_arbol = filogenia_por_muestra(datos["arbol"], datos["referencias"], ids)
    identificacion = identificar_muestras(tabla_ani, tabla_genes, tabla_arbol, ids)
    patovares = patovar_por_muestra(datos["virulencia"], df_hospedantes, identificacion)

    # Los controles se revisan con la especie Y el patovar.
    if datos["controles"].empty:
        estado = "no evaluada"
        motivos = ["No hay controles: la corrida no se pudo evaluar."]
    else:
        # El control se juzga solo con lo que se pudo medir en esta corrida:
        # - sin virulencia no hay patovar, así que no se le pide el patovar esperado;
        # - si faltó una evidencia de especie, ninguna muestra puede dar "alta", así que no se le exige.
        if "virulencia" in problemas:
            para_controles = identificacion
        else:
            para_controles = identificacion.merge(patovares[["muestra", "patovar"]], on="muestra")
        falta_evidencia = any(clave in problemas for clave in ["ani", "blast", "arbol", "referencias"])
        estado, motivos = evaluar_controles(datos["controles"], para_controles, exigir_alta=not falta_evidencia)

    # Nombre corto de lo que se identificó en cada muestra, para las etiquetas de los árboles (D50).
    nombres_muestras = {}
    for _, fila in identificacion.merge(patovares[["muestra", "patovar"]], on="muestra", how="left").iterrows():
        if fila["especie_final"] is not None and not pd.isna(fila["especie_final"]):
            nombres_muestras[fila["muestra"]] = nombre_corto(fila["especie_final"], fila["patovar"])

    return {
        "cercanas": referencias_cercanas(datos["ani"], datos["referencias"], datos["arbol"], ids),
        "nombres_muestras": nombres_muestras,
        "ani": tabla_ani,
        "genes": tabla_genes,
        "arbol": tabla_arbol,
        "identificacion": identificacion,
        "patovar": patovares,
        "virulencia": filtrar_virulencia(datos["virulencia"]),
        "estado_corrida": estado,
        "motivos_controles": motivos,
        "muestras": muestras,
        "no_disponibles": set(problemas),
        "datos_incompletos": datos_incompletos,
    }


def referencias_cercanas(df_ani, df_referencias, arbol, ids, cuantas=3):
    """
    {muestra: [hasta 3 referencias más cercanas por ANI]}, cada una con nombre, ANI y distancia en el árbol.

    Sirve para la tabla "Referencias más cercanas" del reporte (D50): dice con palabras a qué especies
    se parece la muestra, en vez de solo un ID como REF_Pst_01.
    """
    cercanas = {}
    if df_ani is None or df_ani.empty:
        return cercanas
    tabla = df_ani.copy()
    tabla["muestra"] = tabla["query"].astype(str).str.split("/").str[-1].str.replace(".fasta", "", regex=False)
    tabla["id_referencia"] = tabla["referencia"].astype(str).str.split("/").str[-1].str.replace(".fasta", "", regex=False)
    for muestra in ids:
        filas = tabla[tabla["muestra"] == muestra].sort_values("ani", ascending=False).head(cuantas)
        lista = []
        for _, fila in filas.iterrows():
            distancia = None
            if arbol is not None and arbol.find_any(name=muestra) and arbol.find_any(name=fila["id_referencia"]):
                distancia = arbol.distance(muestra, fila["id_referencia"])
            lista.append({"referencia": nombre_de_referencia(fila["id_referencia"], df_referencias),
                          "ani": float(fila["ani"]), "distancia": distancia})
        cercanas[muestra] = lista
    return cercanas


def a_python(valor):
    """
    Convierte un valor de pandas/numpy a un tipo normal de Python, para poder guardarlo en JSON.
    NaN pasa a None; los números de numpy pasan a int, float o bool.
    """
    if valor is None:
        return None
    if isinstance(valor, float) and pd.isna(valor):
        return None
    if hasattr(valor, "item"):        # números de numpy (np.float64, np.int64, np.bool_)
        valor = valor.item()
        if isinstance(valor, float) and pd.isna(valor):
            return None
    return valor


def fila_de(tabla, id_muestra, columna_id="muestra"):
    """Devuelve la fila de una muestra como diccionario (con tipos de Python), o None si no está."""
    filas = tabla[tabla[columna_id] == id_muestra]
    if filas.empty:
        return None
    return {clave: a_python(valor) for clave, valor in filas.iloc[0].items()}


def buscar_conocimiento(df_hospedantes, especie, patovar):
    """Busca en hospedantes.csv la fila de esa especie y patovar. Devuelve un diccionario o None."""
    if especie is None:
        return None

    if patovar is None:
        filas = df_hospedantes[(df_hospedantes["especie"] == especie) & df_hospedantes["patovar"].isna()]
    else:
        filas = df_hospedantes[(df_hospedantes["especie"] == especie) & (df_hospedantes["patovar"] == patovar)]

    if filas.empty:
        return None

    fila = filas.iloc[0]
    return {
        "enfermedad": fila["enfermedad"],
        "hospedantes": fila["hospedantes"].split(";"),
        "sintomas": fila["sintomas"],
        "manejo": fila["manejo"].split(";"),
        "foto": a_python(fila["foto"]),
        "licencia_foto": a_python(fila["licencia_foto"]),
        "fuente": fila["fuente"],
    }


def armar_reporte(id_muestra, resultados, df_hospedantes, metadatos):
    """Reúne todo en un diccionario con la estructura del reporte."""
    identificacion = fila_de(resultados["identificacion"], id_muestra)
    patovar = fila_de(resultados["patovar"], id_muestra)
    meta = fila_de(metadatos, id_muestra, columna_id="id_muestra")

    especie = identificacion["especie_final"] if identificacion else None
    patovar_nombre = patovar["patovar"] if patovar else None
    conocimiento = buscar_conocimiento(df_hospedantes, especie, patovar_nombre)

    genes_virulencia = sorted(
        resultados["virulencia"].loc[resultados["virulencia"]["muestra"] == id_muestra, "gen"]
    )
    # Los genes que aparecen en algún perfil de patovar son los que importan para el reporte (D41).
    universo = genes_de_perfiles(df_hospedantes)
    genes_clave = [gen for gen in genes_virulencia if nombres_de_gen(gen) & universo]

    # --- Advertencias para quien lee el reporte ---
    advertencias = []
    no_disponibles = resultados.get("no_disponibles", set())
    if resultados["estado_corrida"] == "no confiable":
        advertencias.append("Los controles de la corrida no dieron lo esperado: los resultados no son confiables.")
    elif resultados["estado_corrida"] == "no evaluada":
        advertencias.append("No hay controles: no se pudo comprobar que la corrida sea confiable.")
    if meta is None and resultados.get("datos_incompletos"):
        advertencias.append(f"La muestra {id_muestra} no tiene datos en metadatos.csv (origen y plataforma desconocidos).")
    if especie is None:
        advertencias.append("No se pudo asignar una especie con suficiente evidencia.")
    elif conocimiento is None:
        advertencias.append(f"{especie} no está en la base de conocimiento: no hay información de enfermedad ni manejo.")
    if "virulencia" in no_disponibles:
        advertencias.append("No hay datos de virulencia: no se pudo estimar el patovar.")
    elif patovar and not patovar["patovar_determinado"]:
        advertencias.append("El patovar no se pudo determinar (ningún perfil de genes se parece lo suficiente).")
    todos_los_hospedantes = set(";".join(df_hospedantes["hospedantes"]).split(";"))
    if meta and meta["hospedante_origen"] not in todos_los_hospedantes:
        advertencias.append(
            f"El hospedante de origen ({meta['hospedante_origen']}) no aparece para ninguna bacteria "
            f"de la base de conocimiento."
        )
    elif meta and conocimiento and meta["hospedante_origen"] not in conocimiento["hospedantes"]:
        advertencias.append(
            f"El hospedante de origen ({meta['hospedante_origen']}) no está registrado para esta bacteria "
            f"en la base de conocimiento."
        )
    if conocimiento and conocimiento["fuente"].upper().startswith("ILUSTRATIVO"):
        advertencias.append("La información de enfermedad y manejo es ilustrativa: falta verificarla con literatura.")

    reporte = {
        "muestra": id_muestra,
        "fecha_reporte": date.today().isoformat(),
        "metadatos": meta,
        "corrida": {
            "estado": resultados["estado_corrida"],
            "motivos": resultados["motivos_controles"],
        },
        "identificacion": {
            "especie": especie,
            "confianza": identificacion["confianza"] if identificacion else "baja",
            "motivo": identificacion["motivo"] if identificacion else "sin resultados",
        },
        "evidencias": {
            "ani": fila_de(resultados["ani"], id_muestra),
            "genes": fila_de(resultados["genes"], id_muestra),
            "arbol": fila_de(resultados["arbol"], id_muestra),
        },
        "virulencia": {
            "genes": genes_virulencia,
            "genes_clave": genes_clave,
            "patovar": patovar_nombre,
            "jaccard": patovar["jaccard"] if patovar else None,
            "patovar_determinado": patovar["patovar_determinado"] if patovar else False,
            "genes_faltantes": patovar["genes_faltantes"] if patovar else "",
        },
        "conocimiento": conocimiento,
        "advertencias": advertencias,
        "datos_incompletos": resultados.get("datos_incompletos", []),
        "cercanas": resultados.get("cercanas", {}).get(id_muestra, []),
        "umbrales": {
            "ani": config.UMBRAL_ANI,
            "bootstrap": config.MIN_BOOTSTRAP,
            "jaccard": config.MIN_JACCARD,
        },
        "figura_arbol": None,
    }
    reporte["tarjetas"] = tarjetas_resumen(reporte)
    reporte["frase"] = frase_resumen(reporte)
    return reporte


def posicion(valor, minimo, maximo):
    """Convierte un valor en un porcentaje (0 a 100) de una barra que va de `minimo` a `maximo`."""
    if valor is None:
        return 0
    porcentaje = (valor - minimo) / (maximo - minimo) * 100
    return max(0, min(100, round(porcentaje, 1)))  # recortado para que no se salga de la barra


def tarjetas_resumen(reporte):
    """
    Resume cada evidencia en una tarjeta para la parte de arriba del reporte.

    Cada tarjeta tiene: estado ("ok", "aviso", "mal" o "sin_datos"), un valor corto, un texto
    y la posición de la barra (y de la marca del umbral) en porcentaje.
    """
    especie = reporte["identificacion"]["especie"]
    ani = reporte["evidencias"]["ani"]
    genes = reporte["evidencias"]["genes"]
    arbol = reporte["evidencias"]["arbol"]
    virulencia = reporte["virulencia"]
    tarjetas = {}

    # ANI: la barra va de 80 % a 100 %; el umbral (95 %) queda en el 75 % de la barra.
    if ani is None:
        tarjetas["ani"] = {"estado": "sin_datos", "valor": "—", "texto": "Sin datos de ANI"}
    else:
        estado = "ok" if ani["supera_umbral"] and ani["especie"] == especie else "mal"
        texto = "Supera el umbral de especie" if ani["supera_umbral"] else "Bajo el umbral de especie"
        tarjetas["ani"] = {"estado": estado, "valor": f"{con_coma(ani['ani'])} %", "texto": texto}
    tarjetas["ani"]["barra"] = posicion(ani["ani"] if ani else None, 80, 100)
    tarjetas["ani"]["umbral"] = posicion(config.UMBRAL_ANI, 80, 100)

    # Genes marcadores: un punto por gen, relleno si coincide con la especie de la mayoría.
    if genes is None:
        tarjetas["genes"] = {"estado": "sin_datos", "valor": "—", "texto": "Sin resultados", "puntos": []}
    else:
        # D49: la tarjeta dice qué genes tiene la muestra y con qué referencia encajan.
        # Un punto por gen buscado: relleno si encaja, vacío si da otra especie o si la muestra no lo tiene.
        coinciden, totales = genes["genes_coinciden"], genes["genes_totales"]
        encajan = [g for g in str(genes.get("genes_encajan") or "").split(", ") if g]
        faltantes = [g for g in str(genes.get("genes_faltantes") or "").split(", ") if g]
        discrepan = [parte.split(": ")[0] for parte in genes["detalle"].split("; ")
                     if parte.split(": ", 1)[1] != genes["especie_genes"]]
        if genes["especie_genes"] is None or genes["especie_genes"] != especie:
            estado, texto = "mal", "Los genes no apuntan a la misma especie"
        else:
            texto = f"Encajan con {genes['referencia_genes']}"
            avisos = []
            if discrepan:
                avisos.append(f"{', '.join(discrepan)} apunta a otra especie")
            if faltantes:
                avisos.append(f"le falta {', '.join(faltantes)} (la referencia sí lo tiene)")
            estado = "aviso" if avisos else "ok"
            if avisos:
                texto += ". " + "; ".join(avisos).capitalize()
        tarjetas["genes"] = {
            "estado": estado,
            "valor": " · ".join(encajan) if encajan else f"{coinciden} de {totales}",
            "texto": texto,
            "puntos": [True] * len(encajan) + [False] * (len(discrepan) + len(faltantes)),
        }

    # Árbol: barra de bootstrap de 0 a 100, umbral en 70.
    if arbol is None or arbol["vecino"] is None:
        tarjetas["arbol"] = {"estado": "sin_datos", "valor": "—", "texto": "No está en el árbol"}
    elif not arbol["soporte_suficiente"]:
        # El bootstrap puede faltar (por ejemplo, el nodo raíz de un árbol no tiene apoyo): T12.
        valor = "—" if pd.isna(arbol["bootstrap"]) else f"{arbol['bootstrap']:.0f}"
        tarjetas["arbol"] = {"estado": "aviso", "valor": valor,
                             "texto": f"Junto a {arbol['vecino']}, soporte bajo"}
    else:
        estado = "ok" if arbol["especie_vecino"] == especie else "mal"
        tarjetas["arbol"] = {"estado": estado, "valor": f"{arbol['bootstrap']:.0f}",
                             "texto": f"Junto a {arbol['vecino']}"}
    hay_bootstrap = arbol and arbol["vecino"] and not pd.isna(arbol["bootstrap"])
    tarjetas["arbol"]["barra"] = posicion(arbol["bootstrap"] if hay_bootstrap else None, 0, 100)
    tarjetas["arbol"]["umbral"] = posicion(config.MIN_BOOTSTRAP, 0, 100)

    # Patovar: barra del índice de Jaccard de 0 a 1, umbral en 0,6.
    if not virulencia["genes"]:
        tarjetas["patovar"] = {"estado": "sin_datos", "valor": "—", "texto": "Sin genes de virulencia"}
    elif not virulencia["patovar_determinado"]:
        tarjetas["patovar"] = {"estado": "mal", "valor": con_coma(virulencia["jaccard"]),
                               "texto": "Patovar no determinado"}
    elif virulencia["patovar"] is None:
        tarjetas["patovar"] = {"estado": "ok", "valor": con_coma(virulencia["jaccard"]),
                               "texto": "Coincide con el perfil de la especie"}
    else:
        tarjetas["patovar"] = {"estado": "ok", "valor": con_coma(virulencia["jaccard"]),
                               "texto": f"Perfil de pv. {virulencia['patovar']}"}
    tarjetas["patovar"]["barra"] = posicion(virulencia["jaccard"], 0, 1)
    tarjetas["patovar"]["umbral"] = posicion(config.MIN_JACCARD, 0, 1)

    return tarjetas


def frase_resumen(reporte):
    """Una frase en lenguaje sencillo con el resultado principal, para el inicio del reporte."""
    especie = reporte["identificacion"]["especie"]
    confianza = reporte["identificacion"]["confianza"]
    patovar = reporte["virulencia"]["patovar"]
    meta = reporte["metadatos"]
    conocimiento = reporte["conocimiento"]

    origen = f" ({meta['hospedante_origen']}, {meta['municipio']})" if meta else ""
    if especie is None:
        return (f"La muestra {reporte['muestra']}{origen} no se pudo identificar con suficiente evidencia. "
                f"Revisa los detalles más abajo para ver qué tan cerca estuvo de cada especie.")

    nombre = especie + (f" pv. {patovar}" if patovar else "")
    frase = f"La muestra {reporte['muestra']}{origen} corresponde, con confianza {confianza}, a {nombre}"
    if conocimiento:
        frase += f", que causa {conocimiento['enfermedad'].lower()}"
    return frase + "."


def con_coma(valor, decimales=2):
    """Filtro para la plantilla: 98.9412 -> "98,94"."""
    if valor is None:
        return "—"
    return f"{valor:.{decimales}f}".replace(".", ",")


def guardar_reporte(reporte, carpeta_salida, arbol=None, df_referencias=None, nombres_muestras=None):
    """
    Escribe reporte.json y reporte.html (plantilla Jinja2).

    Si se pasa el árbol y la muestra está en él, también guarda arbol.png en la misma carpeta
    y lo muestra en el reporte. Devuelve el texto del HTML.
    """
    carpeta_salida = Path(carpeta_salida)
    carpeta_salida.mkdir(parents=True, exist_ok=True)

    imagen_arbol = None
    if arbol is not None and reporte["evidencias"]["arbol"] and reporte["evidencias"]["arbol"]["vecino"]:
        dibujar_arbol(arbol, reporte["muestra"], carpeta_salida / "arbol.png", df_referencias, nombres_muestras)
        reporte["figura_arbol"] = "arbol.png"
        # La imagen va DENTRO del HTML (codificada en base64), así el reporte funciona solo,
        # aunque se descargue o se abra en otra parte sin el archivo arbol.png al lado.
        contenido = (carpeta_salida / "arbol.png").read_bytes()
        imagen_arbol = "data:image/png;base64," + base64.b64encode(contenido).decode("ascii")

    # 1. JSON: el mismo diccionario, para que otro programa lo pueda leer.
    with open(carpeta_salida / "reporte.json", "w", encoding="utf-8") as archivo:
        json.dump(reporte, archivo, ensure_ascii=False, indent=2)

    # 2. HTML: se llena la plantilla con los datos del diccionario.
    entorno = Environment(loader=FileSystemLoader(config.CARPETA_PLANTILLAS), autoescape=True)
    entorno.filters["coma"] = con_coma
    plantilla = entorno.get_template("reporte.html")
    html = plantilla.render(r=reporte, imagen_arbol=imagen_arbol)

    with open(carpeta_salida / "reporte.html", "w", encoding="utf-8") as archivo:
        archivo.write(html)

    return html


# Prueba rápida. Se corre desde la raíz del proyecto con:  python -m src.reporte
if __name__ == "__main__":
    from src.carga import cargar_corrida

    datos = cargar_corrida(config.CARPETA_ENTRADA)
    hospedantes = pd.read_csv(config.ARCHIVO_HOSPEDANTES)
    resultados = calcular_resultados(datos, hospedantes)

    for id_muestra in datos["metadatos"]["id_muestra"]:
        reporte = armar_reporte(id_muestra, resultados, hospedantes, datos["metadatos"])
        carpeta = config.CARPETA_RESULTADOS / id_muestra
        guardar_reporte(reporte, carpeta, arbol=datos["arbol"])
        print(f"{id_muestra}: {reporte['identificacion']['especie']} "
              f"({reporte['identificacion']['confianza']}) -> {carpeta / 'reporte.html'}")
