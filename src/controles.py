"""
Etapa 4: control de la corrida.

Se construye en el Paso 9 del PLAN.md (después de tener la identificación,
porque reutiliza esas mismas funciones con las cepas control).
Temas del curso: reutilización de funciones, condicionales (módulo 2).
"""

import pandas as pd


def evaluar_un_control(control, resultado, exigir_alta=True):
    """
    Revisa un control. Devuelve (paso, motivo): paso es True o False.

    control: fila de controles.csv (id_control, tipo, especie_esperada, ...).
    resultado: fila de identificar_muestras para ese control, o None si no hay resultado.
    exigir_alta: si es False (porque faltó una evidencia de especie en la corrida), al control
    positivo solo se le pide la especie correcta, no la confianza alta.
    """
    id_control = control["id_control"]

    if control["tipo"] == "positivo":
        if resultado is None:
            return False, f"{id_control} (positivo): no hay resultados para este control"

        esperada = control["especie_esperada"]
        obtenida = resultado["especie_final"]

        if obtenida != esperada:
            return False, f"{id_control} (positivo): se esperaba {esperada} y se obtuvo {obtenida}"
        if exigir_alta and resultado["confianza"] != "alta":
            return False, (
                f"{id_control} (positivo): dio {obtenida}, pero con confianza "
                f"{resultado['confianza']} (se esperaba alta)"
            )
        if not exigir_alta and resultado["confianza"] != "alta":
            return True, (
                f"{id_control} (positivo): dio {obtenida} (confianza {resultado['confianza']}; "
                f"no se exigió alta porque faltó una evidencia en la corrida)"
            )

        # El patovar solo se revisa si la tabla trae la columna "patovar" (Paso 10)
        # y si controles.csv dice qué patovar se espera.
        patovar_esperado = control["patovar_esperado"]
        if "patovar" in resultado and not pd.isna(patovar_esperado):
            if resultado["patovar"] != patovar_esperado:
                return False, (
                    f"{id_control} (positivo): dio {obtenida}, pero el patovar fue "
                    f"{resultado['patovar']} y se esperaba {patovar_esperado}"
                )
            return True, (
                f"{id_control} (positivo): dio {obtenida} pv. {patovar_esperado} "
                f"con confianza alta, como se esperaba"
            )

        return True, f"{id_control} (positivo): dio {obtenida} con confianza alta, como se esperaba"

    if control["tipo"] == "negativo":
        if resultado is None or resultado["especie_final"] is None:
            return True, f"{id_control} (negativo): no se identificó ninguna especie, como se esperaba"
        return False, f"{id_control} (negativo): se identificó {resultado['especie_final']} y no debía dar nada"

    return False, f"{id_control}: tipo de control desconocido '{control['tipo']}'"


def evaluar_controles(df_controles, resultados_identificacion, exigir_alta=True):
    """
    Devuelve ("válida" o "no confiable", lista de motivos).

    resultados_identificacion: tabla de identificar_muestras (debe incluir los controles).
    Si además trae la columna `patovar` (unida desde virulencia.patovar_por_muestra),
    también se revisa el patovar esperado del control positivo.
    exigir_alta: ver evaluar_un_control.
    La corrida es válida solo si TODOS los controles pasan.
    """
    por_muestra = resultados_identificacion.set_index("muestra").to_dict("index")
    motivos = []
    todos_pasan = True

    for _, control in df_controles.iterrows():
        paso, motivo = evaluar_un_control(control, por_muestra.get(control["id_control"]), exigir_alta)
        motivos.append(motivo)
        if not paso:
            todos_pasan = False

    estado = "válida" if todos_pasan else "no confiable"
    return estado, motivos


# Prueba rápida. Se corre desde la raíz del proyecto con:  python -m src.controles
if __name__ == "__main__":
    import config
    from src.carga import cargar_corrida
    from src.filogenia import filogenia_por_muestra
    from src.identificacion import especie_por_ani, especie_por_genes, identificar_muestras
    from src.limpieza import construir_tabla_sinonimos, filtrar_blast, normalizar_blast

    datos = cargar_corrida(config.CARPETA_ENTRADA)
    sinonimos = construir_tabla_sinonimos(pd.read_csv(config.ARCHIVO_HOSPEDANTES))
    ids = list(datos["controles"]["id_control"])
    resultados = identificar_muestras(
        especie_por_ani(datos["ani"], datos["referencias"]),
        especie_por_genes(filtrar_blast(normalizar_blast(datos["blast"], sinonimos))),
        filogenia_por_muestra(datos["arbol"], datos["referencias"], ids),
        ids,
    )
    estado, motivos = evaluar_controles(datos["controles"], resultados)
    print("Corrida:", estado)
    for motivo in motivos:
        print(" -", motivo)
