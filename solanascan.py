"""
SolanaScan: script principal.

Uso (desde la terminal, con el entorno virtual activado):
    python solanascan.py
    python solanascan.py --entrada datos/entrada/corrida_prueba --salida resultados/
    python solanascan.py --estricto      # se detiene ante cualquier error en los datos

Llama a las etapas del flujo en orden (ver docs/flujo_programacion.md).
Se completó en el Paso 13 del PLAN.md.

Hay dos modos:
- Tolerante (el normal): si un archivo falta o tiene problemas, sigue con lo que haya y lo
  avisa en los reportes ("Reporte con datos incompletos"). Las filas con valores imposibles se descartan.
- Estricto (--estricto): se detiene ante el primer archivo malo o ante cualquier error de contenido.
"""

import argparse
import sys
from pathlib import Path

import pandas as pd

import config
from src.carga import (
    ArchivoInvalidoError,
    cargar_corrida,
    cargar_corrida_con_problemas,
    depurar_corrida,
    validar_corrida,
)
from src.filogenia import dibujar_arbol_muestras
from src.estadistica import dibujar_ani_vs_umbral, guardar_resumen, resumen_corrida
from src.identificacion import mejor_hit_por_gen
from src.limpieza import construir_tabla_sinonimos, filtrar_blast, normalizar_blast
from src.reporte import armar_reporte, calcular_resultados, guardar_reporte
from src.virulencia import dibujar_mapa_de_calor, matriz_para_mapa, matriz_presencia_ausencia


def leer_argumentos(argumentos=None):
    """Lee --entrada y --salida. `argumentos` permite pasarlos desde las pruebas (None = terminal)."""
    parser = argparse.ArgumentParser(description="Convierte resultados bioinformáticos en reportes.")
    parser.add_argument("--entrada", default=str(config.CARPETA_ENTRADA),
                        help="Carpeta con los archivos de una corrida")
    parser.add_argument("--salida", default=str(config.CARPETA_RESULTADOS),
                        help="Carpeta donde se guardan los reportes")
    parser.add_argument("--hospedantes", default=None,
                        help="Base de conocimiento (por defecto: hospedantes_simulado.csv para corrida_prueba, "
                             "hospedantes.csv para todo lo demás)")
    parser.add_argument("--estricto", action="store_true",
                        help="Detenerse ante cualquier error en los datos (por defecto sigue con lo que haya)")
    return parser.parse_args(argumentos)


def cargar_estricto(entrada):
    """Modo estricto: devuelve los datos, o None si hay que detener la corrida."""
    try:
        datos = cargar_corrida(entrada)
    except ArchivoInvalidoError as error:
        print(f"ERROR en los datos de entrada: {error}")
        print("La corrida se detuvo (modo estricto). Corrige el archivo y vuelve a correr el programa.")
        return None

    errores, advertencias = validar_corrida(datos)
    for advertencia in advertencias:
        print(f"Advertencia: {advertencia}")
    if errores:
        print("ERRORES en los datos de entrada:")
        for error in errores:
            print(f" - {error}")
        print("La corrida se detuvo (modo estricto). Corrige los archivos y vuelve a correr el programa.")
        return None
    return datos


def main(argumentos=None):
    """
    Corre todo el flujo. Devuelve 0 si terminó bien y 1 si se detuvo.
    """
    args = leer_argumentos(argumentos)
    entrada = Path(args.entrada)
    salida = Path(args.salida)
    modo = "estricto" if args.estricto else "tolerante"
    print(f"SolanaScan (modo {modo})\nEntrada: {entrada}\nSalida:  {salida}\n")

    # --- Etapas 1 y 2: carga y validación -------------------------------------
    problemas, avisos = {}, []
    if args.estricto:
        datos = cargar_estricto(entrada)
        if datos is None:
            return 1
    else:
        datos, problemas = cargar_corrida_con_problemas(entrada)
        datos, avisos = depurar_corrida(datos)
        for mensaje in list(problemas.values()) + avisos:
            print(f"Aviso: {mensaje}")
    print("[1-2] Archivos cargados y validados.")

    # --- Etapas 3 a 9: limpieza, controles, identificación y virulencia --------
    archivo_hospedantes = Path(args.hospedantes) if args.hospedantes else config.hospedantes_para(entrada)
    print(f"      Base de conocimiento: {archivo_hospedantes.name}")
    hospedantes = pd.read_csv(archivo_hospedantes)
    resultados = calcular_resultados(datos, hospedantes, problemas, avisos)
    if not resultados["muestras"]:
        print("No hay ninguna muestra que analizar con los archivos disponibles. La corrida se detuvo.")
        return 1
    print(f"[3-9] Identificación lista. Estado de la corrida: {resultados['estado_corrida']}")
    for motivo in resultados["motivos_controles"]:
        print(f"      {motivo}")
    if resultados["estado_corrida"] != "válida":
        print("      AVISO: la corrida no es válida. Se generan los reportes, pero con advertencia.")

    # --- Estadística y figuras de la corrida ----------------------------------
    sinonimos = construir_tabla_sinonimos(hospedantes)
    mejores_hits = mejor_hit_por_gen(filtrar_blast(normalizar_blast(datos["blast"], sinonimos)))
    guardar_resumen(resumen_corrida(datos["ani"], resultados["ani"], mejores_hits),
                    salida / "resumen_corrida.csv")
    dibujar_ani_vs_umbral(datos["ani"], salida / "ani_vs_umbral.png")
    matriz = matriz_para_mapa(matriz_presencia_ausencia(resultados["virulencia"]), hospedantes)
    if not matriz.empty and matriz.shape[1] > 0:  # sin datos de virulencia no hay mapa que dibujar
        dibujar_mapa_de_calor(matriz, salida / "mapa_virulencia.png")
    # Árbol solo con las muestras (sin referencias ni controles), para compararlas entre sí (D50).
    dibujar_arbol_muestras(datos["arbol"], resultados["muestras"], salida / "arbol_muestras.png",
                           resultados["nombres_muestras"])
    print("[est] Resumen estadístico y figuras de la corrida guardados.")

    # --- Etapa 10: un reporte por muestra -------------------------------------
    print("[10]  Reportes:")
    tabla_final = resultados["identificacion"].merge(
        resultados["patovar"][["muestra", "patovar", "jaccard"]], on="muestra"
    )
    for id_muestra in resultados["muestras"]:
        reporte = armar_reporte(id_muestra, resultados, hospedantes, datos["metadatos"])
        guardar_reporte(reporte, salida / id_muestra, arbol=datos["arbol"], df_referencias=datos["referencias"],
                        nombres_muestras=resultados["nombres_muestras"])
        print(f"      {id_muestra}: {salida / id_muestra / 'reporte.html'}")

    # Tabla con el resultado de todas las muestras y controles.
    tabla_final.to_csv(salida / "resultados_muestras.csv", index=False)

    print("\nResumen:")
    for _, fila in tabla_final.iterrows():
        especie = fila["especie_final"] or "especie no determinada"
        patovar = f" pv. {fila['patovar']}" if fila["patovar"] else ""
        print(f"  {fila['muestra']:9} {especie}{patovar} — confianza {fila['confianza']}")
    print(f"\nListo. Todo quedó en {salida}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
