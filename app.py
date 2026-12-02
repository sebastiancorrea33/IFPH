"""
IFPH · SolanaScan: interfaz web (Paso 14 del PLAN.md; flujo completo desde el 2026-12-01, D51).

Se abre desde la raíz del proyecto, con el entorno activado:
    streamlit run app.py

Tres modos:
  1. Flujo completo: se suben genomas (FASTA) o lecturas (FASTQ) y se corre ifph.py hasta el reporte.
  2. Solo SolanaScan: se usan los 7 archivos de una corrida (de prueba, de ejemplo, con errores o subidos).
  3. Ver una corrida ya hecha (carpeta corridas/).
Temas del curso: módulo 7 (aplicaciones).
"""

import os
import tempfile
from datetime import date
from pathlib import Path

import pandas as pd
import streamlit as st

import config
from src.carga import cargar_corrida_con_problemas, depurar_corrida
from src.estadistica import dibujar_ani_vs_umbral, resumen_corrida
from src.identificacion import mejor_hit_por_gen
from src.limpieza import construir_tabla_sinonimos, filtrar_blast, normalizar_blast
from src import flujo_app
from src.filogenia import dibujar_arbol_muestras
from src.reporte import armar_reporte, calcular_resultados, guardar_reporte
from src.virulencia import dibujar_mapa_de_calor, matriz_para_mapa, matriz_presencia_ausencia

# Cómo se muestra cada nivel de confianza: color de la etiqueta e ícono (nunca solo el color).
ESTILO_CONFIANZA = {
    "alta": ("green", ":material/check_circle:"),
    "media": ("orange", ":material/error:"),
    "baja": ("red", ":material/cancel:"),
}


def guardar_archivos_subidos(archivos, carpeta):
    """Copia los archivos subidos a una carpeta temporal, para que cargar_corrida los lea como siempre."""
    for archivo in archivos:
        nombre = Path(archivo.name).name  # solo el nombre, sin las carpetas de donde venía
        (carpeta / nombre).write_bytes(archivo.getvalue())


def elegir_muestra(id_muestra):
    """Se llama al presionar "Ver reporte" en una tarjeta: cambia la muestra del selector."""
    st.session_state["muestra_elegida"] = id_muestra


def tarjeta_muestra(fila, metadatos):
    """Dibuja la tarjeta de una muestra en la cuadrícula del resumen."""
    color, icono = ESTILO_CONFIANZA[fila["confianza"]]
    meta = metadatos[metadatos["id_muestra"] == fila["muestra"]]

    with st.container(border=True):
        st.markdown(f"#### {fila['muestra']}")
        if not meta.empty:
            st.caption(f"{meta.iloc[0]['hospedante_origen']} · {meta.iloc[0]['municipio']}")
        st.badge(f"Confianza {fila['confianza']}", icon=icono, color=color)

        if fila["especie_final"]:
            st.markdown(f"***{fila['especie_final']}***")
        else:
            st.markdown("**Especie no determinada**")

        if fila["patovar"]:
            st.markdown(f"pv. **{fila['patovar']}**")
        else:
            st.markdown("Sin patovar asignado")

        st.button("Ver reporte", key=f"ver_{fila['muestra']}", on_click=elegir_muestra,
                  args=(fila["muestra"],), width="stretch")


def analizar(carpeta_entrada, carpeta_salida, archivo_hospedantes=None):
    """
    Corre el flujo completo y muestra todo en la página.
    Es lo mismo que hace solanascan.py, pero mostrando en pantalla en vez de imprimir.
    """
    # --- Carga en modo tolerante: sigue con lo que haya y avisa lo que faltó ---
    datos, problemas = cargar_corrida_con_problemas(carpeta_entrada)
    datos, avisos = depurar_corrida(datos)

    # Datos de prueba (simulados) -> perfiles ilustrativos; una corrida subida -> perfiles de PHI-base.
    hospedantes = pd.read_csv(archivo_hospedantes or config.hospedantes_para(carpeta_entrada))
    resultados = calcular_resultados(datos, hospedantes, problemas, avisos)
    muestras = resultados["muestras"]

    if resultados["datos_incompletos"]:
        st.warning("**Datos incompletos.** El análisis siguió con la información disponible; "
                   "la confianza tiene en cuenta lo que faltó.\n\n"
                   + "\n".join(f"- {mensaje}" for mensaje in resultados["datos_incompletos"]),
                   icon=":material/warning:")
    if not muestras:
        st.error("No hay ninguna muestra que analizar con los archivos disponibles.", icon=":material/report:")
        return

    tabla = resultados["identificacion"].merge(
        resultados["patovar"][["muestra", "patovar", "jaccard"]], on="muestra"
    )

    # --- 1. Estado de la corrida ---
    texto_controles = "\n".join(f"- {motivo}" for motivo in resultados["motivos_controles"])
    if resultados["estado_corrida"] == "válida":
        st.success(f"**Corrida válida**: los controles dieron lo esperado.\n\n{texto_controles}",
                   icon=":material/verified:")
    elif resultados["estado_corrida"] == "no evaluada":
        st.warning(f"**Corrida no evaluada**: no hay controles, así que no se pudo comprobar que la corrida "
                   f"sea confiable.\n\n{texto_controles}", icon=":material/help:")
    else:
        st.error(f"**Corrida no confiable**: los controles fallaron. Los resultados se muestran, "
                 f"pero tómalos con cuidado.\n\n{texto_controles}", icon=":material/gpp_bad:")

    # --- 2. Una tarjeta por muestra (lo primero que se ve) ---
    st.subheader("Resultado de cada muestra")
    columnas = st.columns(min(len(muestras), 4))
    for posicion, (_, fila) in enumerate(tabla[tabla["muestra"].isin(muestras)].iterrows()):
        with columnas[posicion % len(columnas)]:
            tarjeta_muestra(fila, datos["metadatos"])

    # --- 3. El detalle, en pestañas ---
    pestana_reporte, pestana_tabla, pestana_estadistica, pestana_ayuda = st.tabs(
        [":material/description: Reporte por muestra", ":material/table: Tabla completa",
         ":material/bar_chart: Estadística de la corrida", ":material/help: Cómo leer los resultados"]
    )

    with pestana_reporte:
        if st.session_state.get("muestra_elegida") not in muestras:
            st.session_state["muestra_elegida"] = muestras[0]
        id_muestra = st.selectbox("Muestra", muestras, key="muestra_elegida")

        reporte = armar_reporte(id_muestra, resultados, hospedantes, datos["metadatos"])
        html = guardar_reporte(reporte, carpeta_salida / id_muestra, arbol=datos["arbol"],
                               df_referencias=datos["referencias"], nombres_muestras=resultados["nombres_muestras"])

        columna_1, columna_2 = st.columns(2)
        columna_1.download_button("Descargar reporte (HTML)", html, file_name=f"reporte_{id_muestra}.html",
                                  mime="text/html", icon=":material/download:", width="stretch")
        columna_2.download_button("Descargar datos (JSON)",
                                  (carpeta_salida / id_muestra / "reporte.json").read_text(encoding="utf-8"),
                                  file_name=f"reporte_{id_muestra}.json", mime="application/json",
                                  icon=":material/data_object:", width="stretch")
        # El HTML sale de nuestra plantilla; Jinja2 escapa los valores de los archivos (autoescape=True).
        st.iframe(html, height=1150)

    with pestana_tabla:
        st.caption("Todas las muestras y los controles. El motivo explica cómo se decidió la confianza.")
        tabla_vista = tabla.rename(columns={
            "muestra": "Muestra", "especie_final": "Especie", "confianza": "Confianza",
            "patovar": "Patovar", "jaccard": "Jaccard", "motivo": "Motivo",
        })
        st.dataframe(
            tabla_vista[["Muestra", "Especie", "Patovar", "Confianza", "Jaccard", "Motivo"]],
            hide_index=True, width="stretch",
            column_config={"Jaccard": st.column_config.ProgressColumn(
                "Jaccard", min_value=0.0, max_value=1.0, format="%.2f",
                help="Parecido con el perfil de genes de virulencia (0 a 1)")},
        )

    with pestana_estadistica:
        mejores_ani = resultados["ani"]
        con_especie = tabla[tabla["muestra"].isin(muestras)]["especie_final"].notna().sum()
        m1, m2, m3 = st.columns(3)
        m1.metric("Muestras analizadas", len(muestras), border=True)
        m2.metric("Con especie asignada", f"{con_especie} de {len(muestras)}", border=True)
        m3.metric(f"ANI ≥ {config.UMBRAL_ANI:g} %", f"{int(mejores_ani['supera_umbral'].sum())} de {len(mejores_ani)}",
                  border=True, help="Mejor referencia de cada muestra y del control positivo")

        sinonimos = construir_tabla_sinonimos(hospedantes)
        mejores_hits = mejor_hit_por_gen(filtrar_blast(normalizar_blast(datos["blast"], sinonimos)))
        st.dataframe(resumen_corrida(datos["ani"], resultados["ani"], mejores_hits), hide_index=True,
                     width="stretch")

        dibujar_ani_vs_umbral(datos["ani"], carpeta_salida / "ani_vs_umbral.png")
        figura_1, figura_2 = st.columns(2)
        figura_1.image(str(carpeta_salida / "ani_vs_umbral.png"), caption="ANI de todas las comparaciones")
        # Con datos reales hay cientos de genes: el mapa muestra solo los de los perfiles de patovar.
        matriz = matriz_para_mapa(matriz_presencia_ausencia(resultados["virulencia"]), hospedantes)
        if matriz.empty or matriz.shape[1] == 0:
            figura_2.info("No hay datos de virulencia para dibujar el mapa de calor.")
        else:
            dibujar_mapa_de_calor(matriz, carpeta_salida / "mapa_virulencia.png")
            figura_2.image(str(carpeta_salida / "mapa_virulencia.png"), caption="Genes de virulencia por muestra")
        if dibujar_arbol_muestras(datos["arbol"], muestras, carpeta_salida / "arbol_muestras.png",
                                  resultados["nombres_muestras"]):
            st.image(str(carpeta_salida / "arbol_muestras.png"),
                     caption="Las muestras comparadas entre sí (sin referencias). Azul: Pseudomonas; naranja: Xanthomonas; "
                             "negro: sin especie. Sale del árbol de la corrida, quitando las referencias.")

    with pestana_ayuda:
        st.markdown(
            f"""
**Colores de confianza**
- :green-badge[:material/check_circle: Alta] las tres evidencias (ANI, genes y árbol) coinciden.
- :orange-badge[:material/error: Media] el ANI pasa el umbral, pero un gen o el árbol discrepan.
- :red-badge[:material/cancel: Baja] el ANI no pasa el umbral o las evidencias no coinciden.

**Las evidencias**
- **ANI:** porcentaje de bases idénticas entre el genoma de la muestra y el de una referencia.
  Desde {config.UMBRAL_ANI:g} % se considera la misma especie (Jain et al., 2018, *Nature Communications* 9:5114).
- **Genes marcadores (BLAST):** se compara un gen a la vez (*gyrB*, *rpoD*, *rpoB*) y se dice con qué referencia encajan.
  Si a la muestra le falta un gen que la referencia sí tiene, la confianza no puede ser alta.
- **Árbol filogenético:** con qué referencia se agrupa la muestra. El bootstrap (0 a 100) dice qué tan seguro es ese grupo;
  desde {config.MIN_BOOTSTRAP} se considera confiable.
- **Patovar (índice de Jaccard):** compara los genes de virulencia con perfiles conocidos, de 0 (nada en común) a 1 (idénticos).
  Desde {config.MIN_JACCARD:g} se propone un patovar.
"""
        )


# ---------------------------------------------------------------------------
# Modo 1: flujo completo (FASTA o FASTQ -> ifph.py -> reporte)
# ---------------------------------------------------------------------------
HOSPEDANTES_COMUNES = ["", "tomate", "pimentón", "ají", "papa", "tomate de árbol", "otro"]


def mostrar_resultados(carpeta_corrida):
    """Muestra los resultados de una carpeta con los 7 archivos (en una carpeta temporal para las figuras)."""
    with tempfile.TemporaryDirectory() as temporal:
        analizar(Path(carpeta_corrida), Path(temporal) / "salida")


def formulario_flujo_completo():
    """Subir archivos, completar la tabla de muestras y lanzar ifph.py."""
    st.header("Flujo completo: de la secuencia al reporte")
    st.markdown(
        "Sube **genomas ensamblados** (`.fasta`, `.fa`, `.fna`), **lecturas Illumina pareadas** "
        "(`.fastq` / `.fastq.gz`, dos archivos por muestra que terminen en `_R1` y `_R2`) o **lecturas largas** "
        "Nanopore o PacBio (un solo `.fastq.gz` por muestra, sin `_R1` ni `_1` en el nombre). "
        "Cada archivo FASTA es una muestra. Guía completa: `docs/GUIA_IFPH.md`."
    )
    archivos = st.file_uploader("Archivos de las muestras", accept_multiple_files=True,
                                type=["fasta", "fa", "fna", "fas", "fastq", "fq", "gz"])
    if not archivos:
        st.info("Sube al menos un archivo para empezar.", icon=":material/upload:")
        return

    muestras, problemas = flujo_app.agrupar_archivos([a.name for a in archivos])
    for problema in problemas:
        st.warning(problema, icon=":material/warning:")
    if not muestras:
        return

    # ¿Los archivos sirven? (un FASTA debe ser un genoma de ADN, no un gen ni proteínas). Se guarda el resultado
    # por nombre y tamaño para no volver a revisar en cada clic (Streamlit repite el script en cada interacción).
    clave = tuple(sorted((a.name, a.size) for a in archivos))
    if st.session_state.get("revision_clave") != clave:
        with st.spinner("Revisando los archivos..."):
            st.session_state["revision"] = flujo_app.revisar_subidos({a.name: a.getvalue() for a in archivos}, muestras)
        st.session_state["revision_clave"] = clave
    errores_archivos, avisos_archivos = st.session_state["revision"]
    for aviso in avisos_archivos:
        st.warning(aviso, icon=":material/warning:")
    for error in errores_archivos:
        st.error(error, icon=":material/block:")
    if errores_archivos:
        st.info("Quita esos archivos y sube genomas bacterianos completos (FASTA de ADN, de millones de pb) "
                "o lecturas FASTQ.", icon=":material/info:")
        return

    st.subheader("1. Las muestras")
    st.caption("Puedes cambiar el ID (solo letras, números y _), el hospedante y los demás datos. "
               "Si una muestra es un control, ponle de ID CTRL_POS o CTRL_NEG.")
    hoy = date.today().isoformat()
    tabla = pd.DataFrame([{**m, "plataforma": "Nanopore" if m["tipo"] == "lecturas largas" else "Illumina",
                           "fecha": hoy, "hospedante_origen": "", "municipio": ""} for m in muestras])
    tabla = st.data_editor(
        tabla, hide_index=True, width="stretch", key="tabla_muestras",
        disabled=["tipo", "genoma", "lecturas_r1", "lecturas_r2", "lecturas_largas"],
        column_config={
            "id_muestra": st.column_config.TextColumn("ID", required=True),
            "tipo": st.column_config.TextColumn("Tipo"),
            "genoma": st.column_config.TextColumn("Genoma (FASTA)"),
            "lecturas_r1": st.column_config.TextColumn("Lecturas R1"),
            "lecturas_r2": st.column_config.TextColumn("Lecturas R2"),
            "lecturas_largas": st.column_config.TextColumn("Lecturas largas"),
            "plataforma": st.column_config.SelectboxColumn("Plataforma", options=config.PLATAFORMAS_CONOCIDAS),
            "hospedante_origen": st.column_config.SelectboxColumn("Hospedante", options=HOSPEDANTES_COMUNES),
            "fecha": st.column_config.TextColumn("Fecha"),
            "municipio": st.column_config.TextColumn("Municipio"),
        },
    )

    st.subheader("2. Los controles")
    hay_de_prueba = all((config.RAIZ / "datos" / "muestras" / f"{c}.fasta").exists() for c in ["CTRL_POS", "CTRL_NEG"])
    controles_de_prueba = st.checkbox(
        "Agregar los controles de prueba (CTRL_POS: P. syringae pv. tomato GM 113; CTRL_NEG: E. coli K-12)",
        value=hay_de_prueba, disabled=not hay_de_prueba,
        help="Están en datos/muestras/ después de correr bash scripts/descargar_muestras_prueba.sh")
    controles = pd.read_csv(config.RAIZ / "datos" / "prueba_real" / "controles.csv", dtype=str).fillna("")
    controles = st.data_editor(controles, hide_index=True, width="stretch", key="tabla_controles",
                               disabled=["id_control", "tipo"])
    ids = set(tabla["id_muestra"])
    if not controles_de_prueba and not ({"CTRL_POS", "CTRL_NEG"} & ids):
        st.warning("Sin controles, la corrida saldrá **no evaluada**.", icon=":material/help:")

    st.subheader("3. Opciones")
    columna_1, columna_2, columna_3 = st.columns(3)
    nucleos = os.cpu_count() or 4
    hilos = columna_1.slider("Hilos (núcleos)", 1, nucleos, min(6, nucleos))
    max_pares = columna_2.number_input("Máximo de pares de lecturas (0 = todas)", 0, 10_000_000, 400_000, step=100_000,
                                       help="Con 4 GB de RAM, unos 400 000 pares. Solo cuenta para las muestras con lecturas.")
    if "gtotree_disponible" not in st.session_state:
        st.session_state["gtotree_disponible"] = flujo_app.gtotree_disponible()
    arbol = columna_3.radio("Árbol", ["mlsa", "gtotree", "ninguno"], horizontal=True,
                            help="mlsa: gyrB, rpoD y rpoB (rápido). gtotree: ~170 genes, necesita conda y el ambiente 'gtotree'.")
    if arbol == "gtotree" and not st.session_state["gtotree_disponible"]:
        columna_3.error("GToTree no está instalado en este equipo (falta conda o el ambiente 'gtotree').",
                        icon=":material/block:")
    nombre = st.text_input("Nombre de la corrida (opcional)", placeholder="por ejemplo lote_diciembre")
    if any(m["tipo"] == "lecturas" for m in muestras):
        st.caption("Hay lecturas: el ensamblaje puede tardar unos 45 minutos por muestra en un equipo de 4 GB.")
    hay_largas = any(m["tipo"] == "lecturas largas" for m in muestras)
    if hay_largas:
        if "flye_disponible" not in st.session_state:
            st.session_state["flye_disponible"] = flujo_app.flye_disponible()
        if st.session_state["flye_disponible"]:
            st.caption("Hay lecturas largas: se guardan las más largas hasta unas 40x y se ensamblan con Flye "
                       "(en la prueba, entre 15 y 30 minutos por muestra en un equipo de 4 GB).")
        else:
            st.error("Hay lecturas largas, pero Flye no está instalado (falta conda o el ambiente 'flye'). "
                     "Ver docs/GUIA_IFPH.md, sección Instalación.", icon=":material/block:")

    if st.button("Correr el flujo completo", type="primary", icon=":material/play_arrow:"):
        if tabla["id_muestra"].duplicated().any():
            st.error("Hay IDs repetidos en la tabla.")
            return
        if arbol == "gtotree" and not st.session_state["gtotree_disponible"]:
            st.error("Elige otro árbol: GToTree no está instalado.")
            return
        if hay_largas and not st.session_state["flye_disponible"]:
            st.error("No se puede correr: Flye no está instalado.")
            return
        nombre = flujo_app.nombre_de_corrida(nombre)
        if (config.CARPETA_CORRIDAS / nombre).exists():
            st.error(f"Ya existe la corrida {nombre}. Usa otro nombre.")
            return
        contenido = {a.name: a.getvalue() for a in archivos}
        carpeta = flujo_app.preparar_entradas(nombre, contenido, tabla, controles, controles_de_prueba)
        flujo_app.lanzar_ifph(nombre, carpeta, hilos=hilos, max_pares=max_pares or None, arbol=arbol)
        st.session_state["corrida_app"] = str(carpeta)
        st.rerun()


@st.fragment(run_every=5)
def seguir_corrida(carpeta_entradas):
    """Se vuelve a dibujar cada 5 segundos mientras ifph.py corre."""
    avance = flujo_app.leer_avance(carpeta_entradas)
    if avance["estado"] == "corriendo":
        st.info(f"Corriendo desde {avance['inicio']}. Puedes cerrar esta página: la corrida sigue y la puedes "
                f"retomar en **Ver una corrida ya hecha**.", icon=":material/hourglass_top:")
    elif avance["estado"] == "terminado":
        st.success("¡Terminó! Abajo están los resultados.", icon=":material/task_alt:")
    else:
        st.error("La corrida se detuvo con un error. Mira el final del registro.", icon=":material/error:")
    etapas = ["Referencias", "Genomas (y ensamblaje si hay lecturas)", "ANI (fastANI)", "Genes marcadores (blastn)",
              "Árbol", "Virulencia (DIAMOND + PHI-base)", "Metadatos y controles", "Reportes (SolanaScan)"]
    hechas = len(avance["etapas"])
    for numero, etapa in enumerate(etapas):
        if numero < hechas - 1 or avance["estado"] == "terminado":
            st.markdown(f":green[:material/check_circle:] {numero}. {etapa}")
        elif numero == hechas - 1 and avance["estado"] == "corriendo":
            st.markdown(f":orange[:material/pending:] **{numero}. {etapa}** (en curso)")
        elif numero == hechas - 1:
            st.markdown(f":red[:material/cancel:] **{numero}. {etapa}**")
        else:
            st.markdown(f":gray[:material/radio_button_unchecked:] {numero}. {etapa}")
    with st.expander("Registro (lo último que imprimió ifph.py)", expanded=avance["estado"] == "fallo"):
        st.code(avance["final"] or "(todavía nada)", language=None)
    if avance["estado"] != "corriendo" and not st.session_state.get(f"listo_{carpeta_entradas}"):
        st.session_state[f"listo_{carpeta_entradas}"] = True
        st.rerun(scope="app")      # sale del fragmento para mostrar los resultados una sola vez


def pagina_flujo_completo():
    carpeta = st.session_state.get("corrida_app")
    if not carpeta:
        formulario_flujo_completo()
        return
    nombre = Path(carpeta).name
    st.header(f"Corrida {nombre}")
    if st.button("Empezar otra corrida", icon=":material/add:"):
        del st.session_state["corrida_app"]
        st.rerun()
    seguir_corrida(carpeta)
    avance = flujo_app.leer_avance(carpeta)
    if avance["estado"] == "terminado":
        st.caption(f"Reportes guardados en `{avance['carpeta'] / 'reportes'}`")
        mostrar_resultados(avance["carpeta"])


# ---------------------------------------------------------------------------
# Modo 2: solo SolanaScan (los 7 archivos)
# ---------------------------------------------------------------------------
def pagina_solanascan():
    st.header("Solo SolanaScan: de los 7 archivos al reporte")
    origenes = ["Datos de prueba (simulados)", "Corrida real de ejemplo", "Corrida con errores", "Subir mis archivos"]
    origen = st.radio("¿Qué datos?", origenes, horizontal=True, key="origen_solanascan")
    carpeta = None
    archivos = None
    if origen == origenes[0]:
        carpeta = config.CARPETA_ENTRADA
        st.caption("6 casos simulados para probar cada camino del programa (`datos/entrada/corrida_prueba/`).")
    elif origen == origenes[1]:
        opciones = sorted((config.RAIZ / "datos" / "entrada").glob("corrida_*_muestras"))
        carpeta = st.selectbox("Corrida", opciones, format_func=lambda c: c.name)
    elif origen == origenes[2]:
        opciones = sorted((config.RAIZ / "datos" / "entrada" / "errores").glob("[0-9]_*"))
        carpeta = st.selectbox("Caso", opciones, format_func=lambda c: c.name)
        if carpeta and (carpeta / "ERROR.txt").exists():
            st.caption(f"Error de esta carpeta: {(carpeta / 'ERROR.txt').read_text(encoding='utf-8').strip()}. "
                       f"Qué debe salir: `datos/entrada/errores/LEEME.md`.")
    else:
        forma = st.radio("¿Cómo los subes?", ["Una carpeta", "Archivos sueltos"], horizontal=True)
        archivos = st.file_uploader("Los 7 archivos de la corrida",
                                    accept_multiple_files="directory" if forma == "Una carpeta" else True)
        with st.expander("¿Qué archivos necesito?"):
            st.markdown("\n".join(f"- `{nombre}`" for nombre in config.ARCHIVOS_CORRIDA.values())
                        + "\n\nDetalle de las columnas: `docs/contrato_datos.md`.")

    if st.button("Analizar", type="primary", icon=":material/biotech:"):
        st.session_state["analizar_solanascan"] = True
    if not st.session_state.get("analizar_solanascan"):
        return
    with tempfile.TemporaryDirectory() as temporal:
        temporal = Path(temporal)
        if archivos is not None:
            if not archivos:
                st.info("Sube los archivos y vuelve a presionar **Analizar**.", icon=":material/upload:")
                return
            carpeta = temporal / "entrada"
            carpeta.mkdir()
            guardar_archivos_subidos(archivos, carpeta)
        analizar(Path(carpeta), temporal / "salida")


# ---------------------------------------------------------------------------
# Modo 3: ver una corrida ya hecha
# ---------------------------------------------------------------------------
def pagina_corridas():
    st.header("Corridas ya hechas")
    en_proceso = [c for c in flujo_app.corridas_en_proceso() if flujo_app.leer_avance(c)["estado"] == "corriendo"]
    if en_proceso:
        st.subheader("En curso")
        for carpeta in en_proceso:
            if st.button(f"Seguir {carpeta.name}", key=f"seguir_{carpeta.name}"):
                st.session_state["corrida_app"] = str(carpeta)
                st.session_state["modo"] = MODOS[0]
                st.rerun()
    corridas = flujo_app.corridas_existentes()
    if not corridas:
        st.info("Todavía no hay corridas en `corridas/`.")
        return
    carpeta = st.selectbox("Corrida", corridas, format_func=lambda c: c.name)
    st.caption(f"Carpeta: `{carpeta}`. Los reportes de ifph.py están en `{carpeta / 'reportes'}`.")
    mostrar_resultados(carpeta)


# ---------------------------------------------------------------------------
# Página principal
# ---------------------------------------------------------------------------
st.set_page_config(page_title="IFPH · SolanaScan", page_icon="🍅", layout="wide")
MODOS = ["Flujo completo (FASTA o FASTQ)", "Solo SolanaScan (7 archivos)", "Ver una corrida ya hecha"]

with st.sidebar:
    st.title("🍅 IFPH · SolanaScan")
    st.caption("Identificación de *Pseudomonas* y *Xanthomonas* en solanáceas, de la secuencia al reporte.")
    modo = st.radio("¿Qué quieres hacer?", MODOS, key="modo")
    st.markdown(
        "- **Flujo completo:** subes genomas o lecturas; corre calidad, ensamblaje, ANI, genes, árbol, "
        "virulencia y el reporte.\n"
        "- **Solo SolanaScan:** ya tienes los 7 archivos (o quieres probar los de ejemplo o con errores).\n"
        "- **Ver una corrida:** abre una de `corridas/`."
    )
    st.caption("Apoya, pero no reemplaza, el diagnóstico de un laboratorio de fitopatología.")

if modo == MODOS[0]:
    pagina_flujo_completo()
elif modo == MODOS[1]:
    pagina_solanascan()
else:
    pagina_corridas()
