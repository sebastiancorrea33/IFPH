"""
Etapa 7: filogenia.

Se construye en el Paso 7 del PLAN.md.
Temas del curso: estructuras de datos (el árbol como objeto),
Biopython (Bio.Phylo), Matplotlib (módulos 2, 3 y 7).
"""

from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from Bio import Phylo

import config


def vecino_mas_cercano(arbol, id_muestra, ids_referencia, especie_de=None):
    """
    Devuelve (id_vecino, distancia, bootstrap_del_clado).

    Sube por el árbol desde la muestra hasta el primer grupo (clado) que contiene
    alguna referencia. Dentro de ese clado, el vecino es la referencia más cercana
    (menor suma de largos de rama).

    El bootstrap (decisión D47, 2026-11-30): si se da `especie_de` ({referencia: especie}),
    se sigue subiendo mientras todas las referencias del clado sean de la misma especie, y se
    usa el apoyo del clado más grande de esa especie. Con 3 genes, las cepas de una misma especie
    son casi idénticas y el clado pequeño tiene poco apoyo o ninguno (secuencias idénticas), aunque
    la muestra caiga, con apoyo 100, dentro del grupo de su especie.
    Sin `especie_de`, se usa el apoyo del primer clado (como antes).
    Si la muestra no está en el árbol, o no hay árbol, devuelve (None, None, None).
    """
    if arbol is None:
        return None, None, None
    hoja = arbol.find_any(name=id_muestra)
    if hoja is None:
        return None, None, None

    # get_path da los clados desde la raíz hasta la hoja (sin incluir la raíz).
    # Los recorro al revés (de la hoja hacia arriba), sin la hoja, y al final la raíz.
    ancestros = arbol.get_path(hoja)[:-1][::-1] + [arbol.root]

    for clado in ancestros:
        referencias_en_clado = [h.name for h in clado.get_terminals() if h.name in ids_referencia]

        if referencias_en_clado:
            distancias = {ref: arbol.distance(id_muestra, ref) for ref in referencias_en_clado}
            id_vecino = min(distancias, key=distancias.get)  # la clave con la menor distancia
            if especie_de is None:
                return id_vecino, distancias[id_vecino], clado.confidence

            # Subir mientras el clado tenga referencias de una sola especie (la del vecino).
            especie = especie_de.get(id_vecino)
            apoyo = clado.confidence
            for mayor in ancestros[ancestros.index(clado) + 1:]:
                especies = {especie_de.get(h.name) for h in mayor.get_terminals() if h.name in ids_referencia}
                if especies != {especie}:
                    break
                if mayor.confidence is not None:
                    apoyo = mayor.confidence
            return id_vecino, distancias[id_vecino], apoyo

    return None, None, None  # el árbol no tiene ninguna referencia


def filogenia_por_muestra(arbol, df_referencias, ids_muestras):
    """
    Aplica vecino_mas_cercano a varias muestras.

    Retorna un DataFrame con: muestra, vecino, especie_vecino, distancia, bootstrap, soporte_suficiente.
    `soporte_suficiente` es True si el bootstrap es >= config.MIN_BOOTSTRAP.
    """
    ids_referencia = set(df_referencias["id_referencia"])
    especie_de = dict(zip(df_referencias["id_referencia"], df_referencias["especie"]))
    filas = []

    for id_muestra in ids_muestras:
        vecino, distancia, bootstrap = vecino_mas_cercano(arbol, id_muestra, ids_referencia, especie_de)
        filas.append({
            "muestra": id_muestra,
            "vecino": vecino,
            "especie_vecino": especie_de.get(vecino),  # None si no hay vecino
            "distancia": distancia,
            "bootstrap": bootstrap,
            "soporte_suficiente": bootstrap is not None and bootstrap >= config.MIN_BOOTSTRAP,
        })

    return pd.DataFrame(filas)


def nombre_corto(especie, patovar=None):
    """('Pseudomonas syringae', 'tomato') -> 'P. syringae pv. tomato' (para las etiquetas del árbol)."""
    if especie is None or pd.isna(especie):
        return "especie no determinada"
    partes = str(especie).split()
    nombre = f"{partes[0][0]}. {' '.join(partes[1:])}" if len(partes) > 1 else str(especie)
    if patovar is not None and not pd.isna(patovar) and str(patovar).strip():
        patovar = str(patovar).strip()
        nombre += f" {patovar}" if patovar.lower().startswith("pv") else f" pv. {patovar}"
    return nombre


def subarbol_del_genero(arbol, id_muestra, df_referencias):
    """
    Devuelve el grupo del árbol (un árbol nuevo) con la muestra y todas las referencias de su género.

    El género sale de la referencia más cercana a la muestra. Si la muestra no está en el árbol,
    devuelve None. Así la figura muestra solo lo que importa para esa muestra (decisión D50).
    """
    import copy
    from Bio.Phylo.BaseTree import Tree

    if arbol is None or arbol.find_any(name=id_muestra) is None:
        return None
    especie_de = dict(zip(df_referencias["id_referencia"], df_referencias["especie"]))
    ids_referencia = set(especie_de)
    vecino, _, _ = vecino_mas_cercano(arbol, id_muestra, ids_referencia)
    if vecino is None:
        return None
    genero = str(especie_de[vecino]).split()[0]
    del_genero = [h.name for h in arbol.get_terminals()
                  if h.name in ids_referencia and str(especie_de[h.name]).split()[0] == genero]
    clado = copy.deepcopy(arbol.common_ancestor([id_muestra] + del_genero))
    clado.branch_length = 0   # la rama que lo une al resto del árbol (el otro género) no se dibuja
    return Tree(root=clado, rooted=True)


def _guardar_figura_arbol(arbol, etiquetas, colores, titulo, ruta_salida, con_apoyo=True):
    """Dibuja un árbol con etiquetas y colores dados (diccionarios por nombre de hoja) y lo guarda."""
    ruta_salida = Path(ruta_salida)
    ruta_salida.parent.mkdir(parents=True, exist_ok=True)
    n_hojas = len(arbol.get_terminals())
    figura, ejes = plt.subplots(figsize=(10, max(3, 0.38 * n_hojas + 1.2)))

    def apoyo(clado):
        # El bootstrap sobre cada rama interna (solo si existe y si se pidió).
        if con_apoyo and not clado.is_terminal() and clado.confidence is not None:
            return f"{clado.confidence:.0f}"
        return None

    Phylo.draw(
        arbol,
        axes=ejes,
        do_show=False,
        label_func=lambda clado: etiquetas.get(clado.name, "") if clado.is_terminal() else "",
        label_colors=lambda texto: colores.get(texto, "black"),
        branch_labels=apoyo,
    )
    ejes.set_title(titulo)
    ejes.set_xlabel("Distancia (sustituciones por sitio)")
    ejes.set_ylabel("")
    ejes.set_yticks([])
    for lado in ["top", "right", "left"]:
        ejes.spines[lado].set_visible(False)
    figura.tight_layout()
    figura.savefig(ruta_salida, dpi=150)
    plt.close(figura)


def dibujar_arbol(arbol, id_muestra, ruta_salida, df_referencias=None, nombres_muestras=None):
    """
    Guarda la figura del árbol de una muestra.

    Si se pasa `df_referencias` (decisión D50): solo el grupo del género de la muestra, con las
    referencias escritas con su especie ("P. syringae pv. tomato · REF_Pst_01"), la muestra en
    rojo y las demás muestras en gris. `nombres_muestras` ({ID: especie}) agrega a las otras
    muestras lo que se identificó. Sin `df_referencias`, dibuja el árbol completo como antes.
    """
    if df_referencias is None:
        subarbol = arbol
        etiquetas = {h.name: h.name for h in arbol.get_terminals()}
        titulo = f"Árbol filogenético — muestra {id_muestra} resaltada en rojo"
    else:
        subarbol = subarbol_del_genero(arbol, id_muestra, df_referencias) or arbol
        refs = df_referencias.set_index("id_referencia")
        etiquetas = {}
        for hoja in subarbol.get_terminals():
            if hoja.name in refs.index:
                fila = refs.loc[hoja.name]
                etiquetas[hoja.name] = f"{nombre_corto(fila['especie'], fila['patovar'])} · {hoja.name}"
            elif nombres_muestras and nombres_muestras.get(hoja.name):
                etiquetas[hoja.name] = f"{hoja.name} ({nombres_muestras[hoja.name]})"
            else:
                etiquetas[hoja.name] = hoja.name
        titulo = f"Muestra {id_muestra} (en rojo) entre las referencias de su género"
    colores = {}
    for nombre, texto in etiquetas.items():
        if nombre == id_muestra:
            colores[texto] = "red"
        elif df_referencias is not None and nombre not in set(df_referencias["id_referencia"]):
            colores[texto] = "gray"      # otras muestras
    _guardar_figura_arbol(subarbol, etiquetas, colores, titulo, ruta_salida)


def dibujar_arbol_muestras(arbol, ids_muestras, ruta_salida, nombres_muestras=None):
    """
    Árbol solo con las muestras de la corrida, sin las referencias (decisión D50).

    Se hace podando las referencias del árbol completo (Bio.Phylo `prune`). Al podar se unen ramas,
    así que los bootstrap ya no corresponden a los grupos que quedan: por eso esta figura no los muestra.
    Sirve para ver qué muestras se parecen entre sí. Devuelve False si quedan menos de 2 muestras.
    """
    import copy

    if arbol is None:
        return False
    podado = copy.deepcopy(arbol)
    presentes = [h.name for h in podado.get_terminals() if h.name in set(ids_muestras)]
    if len(presentes) < 2:
        return False
    for hoja in list(podado.get_terminals()):
        if hoja.name not in presentes:
            podado.prune(hoja)
    etiquetas = {nombre: (f"{nombre} · {nombres_muestras[nombre]}" if nombres_muestras and nombres_muestras.get(nombre)
                          else nombre) for nombre in presentes}
    # Color por género: así se ve de un vistazo qué muestras son Pseudomonas y cuáles Xanthomonas.
    paleta = {"P.": "#1f6fb2", "X.": "#b35c00"}
    colores = {}
    for nombre, texto in etiquetas.items():
        especie = (nombres_muestras or {}).get(nombre) or ""
        colores[texto] = paleta.get(especie[:2], "black")
    _guardar_figura_arbol(podado, etiquetas, colores, "Muestras de la corrida comparadas entre sí (sin referencias)",
                          ruta_salida, con_apoyo=False)
    return True


# Prueba rápida. Se corre desde la raíz del proyecto con:  python -m src.filogenia
if __name__ == "__main__":
    from src.carga import cargar_corrida

    datos = cargar_corrida(config.CARPETA_ENTRADA)
    muestras = list(datos["metadatos"]["id_muestra"]) + list(datos["controles"]["id_control"])
    print(filogenia_por_muestra(datos["arbol"], datos["referencias"], muestras))

    ruta = config.CARPETA_RESULTADOS / "arbol_M01.png"
    dibujar_arbol(datos["arbol"], "M01", ruta)
    print("Figura guardada en", ruta)
