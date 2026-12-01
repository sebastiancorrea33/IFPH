"""
Estadística de la corrida: resumen descriptivo e histograma del ANI.

Se construye en el Paso 11 del PLAN.md.
Temas del curso: estadística descriptiva y distribuciones (módulo 4), Matplotlib (módulo 3).
"""

from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

import config

# Colores de la figura (paleta de referencia de la guía de visualización).
COLOR_BARRAS = "#2a78d6"      # azul: la única serie
COLOR_UMBRAL = "#52514e"      # tinta secundaria: la línea del umbral no es una serie de datos
COLOR_TEXTO_SUAVE = "#898781" # ejes y etiquetas
COLOR_REJILLA = "#e1e0d9"     # líneas de fondo muy suaves
COLOR_FONDO = "#fcfcfb"


def describir(valores, nombre_medida):
    """Devuelve un diccionario con n, media, desviación estándar, mínimo, mediana y máximo."""
    return {
        "medida": nombre_medida,
        "n": valores.count(),
        "media": valores.mean(),
        "desviacion_estandar": valores.std(),  # pandas usa n - 1 (desviación muestral)
        "minimo": valores.min(),
        "mediana": valores.median(),
        "maximo": valores.max(),
    }


def resumen_corrida(df_ani, tabla_ani, mejores_hits):
    """
    Resumen descriptivo de la corrida.

    df_ani: ani.tsv completo (todas las comparaciones muestra-referencia).
    tabla_ani: resultado de especie_por_ani (la mejor referencia de cada muestra).
    mejores_hits: resultado de mejor_hit_por_gen (el mejor hit de cada gen, BLAST ya filtrado).
    Retorna un DataFrame con una fila por medida.
    """
    filas = [
        describir(df_ani["ani"], "ANI, todas las comparaciones (%)"),
        describir(tabla_ani["ani"], "ANI, mejor referencia por muestra (%)"),
        describir(mejores_hits["pident"], "Identidad BLAST, mejor hit por gen (%)"),
    ]
    return pd.DataFrame(filas).round(2)


def guardar_resumen(tabla_resumen, ruta_salida):
    """Guarda el resumen como CSV."""
    ruta_salida = Path(ruta_salida)
    ruta_salida.parent.mkdir(parents=True, exist_ok=True)
    tabla_resumen.to_csv(ruta_salida, index=False)


def dibujar_ani_vs_umbral(df_ani, ruta_salida):
    """Histograma de todos los valores de ANI con una línea vertical en el umbral."""
    ruta_salida = Path(ruta_salida)
    ruta_salida.parent.mkdir(parents=True, exist_ok=True)

    figura, ejes = plt.subplots(figsize=(8, 4.5))
    figura.patch.set_facecolor(COLOR_FONDO)
    ejes.set_facecolor(COLOR_FONDO)

    # Barras de 1 punto de ANI, de 80 % a 100 %. El borde del color del fondo deja un espacio entre barras.
    intervalos = range(80, 101)
    ejes.hist(df_ani["ani"], bins=intervalos, color=COLOR_BARRAS,
              edgecolor=COLOR_FONDO, linewidth=1.5, zorder=2)

    # Línea del umbral, con su etiqueta escrita al lado (no hace falta leyenda: hay una sola serie).
    ejes.axvline(config.UMBRAL_ANI, color=COLOR_UMBRAL, linewidth=1.5, linestyle="--", zorder=3)
    ejes.text(config.UMBRAL_ANI - 0.3, ejes.get_ylim()[1] * 0.95,
              f"Umbral de especie: {config.UMBRAL_ANI:g} %",
              ha="right", va="top", color=COLOR_UMBRAL, fontsize=9)

    ejes.set_title("ANI de todas las comparaciones muestra–referencia", loc="left", fontsize=12)
    ejes.set_xlabel("ANI (%)", color=COLOR_TEXTO_SUAVE)
    ejes.set_ylabel("Número de comparaciones", color=COLOR_TEXTO_SUAVE)
    ejes.yaxis.get_major_locator().set_params(integer=True)  # solo números enteros en el eje y
    ejes.set_xticks(range(80, 101, 2))                         # 80, 82, ..., 100 (sin ".0")

    # Ejes y rejilla discretos.
    ejes.grid(axis="y", color=COLOR_REJILLA, linewidth=0.8, zorder=0)
    for lado in ["top", "right", "left"]:
        ejes.spines[lado].set_visible(False)
    ejes.spines["bottom"].set_color(COLOR_REJILLA)
    ejes.tick_params(colors=COLOR_TEXTO_SUAVE, length=0)

    figura.tight_layout()
    figura.savefig(ruta_salida, dpi=150, facecolor=COLOR_FONDO)
    plt.close(figura)


# Prueba rápida. Se corre desde la raíz del proyecto con:  python -m src.estadistica
if __name__ == "__main__":
    from src.carga import cargar_corrida
    from src.identificacion import especie_por_ani, mejor_hit_por_gen
    from src.limpieza import construir_tabla_sinonimos, filtrar_blast, normalizar_blast

    pd.set_option("display.width", 200)
    pd.set_option("display.max_columns", None)

    datos = cargar_corrida(config.CARPETA_ENTRADA)
    sinonimos = construir_tabla_sinonimos(pd.read_csv(config.ARCHIVO_HOSPEDANTES))
    mejores_hits = mejor_hit_por_gen(filtrar_blast(normalizar_blast(datos["blast"], sinonimos)))
    tabla_ani = especie_por_ani(datos["ani"], datos["referencias"])

    resumen = resumen_corrida(datos["ani"], tabla_ani, mejores_hits)
    print(resumen)

    ruta_csv = config.CARPETA_RESULTADOS / "resumen_corrida.csv"
    ruta_png = config.CARPETA_RESULTADOS / "ani_vs_umbral.png"
    guardar_resumen(resumen, ruta_csv)
    dibujar_ani_vs_umbral(datos["ani"], ruta_png)
    print("\nGuardados:", ruta_csv, "y", ruta_png)
