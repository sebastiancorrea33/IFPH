"""
Calcula los perfiles de genes de virulencia de hospedantes.csv con PHI-base (decisión D46).

Idea: un buen perfil de un patovar tiene genes que están en (casi) todos sus genomas y en
(casi) ningún genoma de los otros patovares con los que se puede confundir.

1. Lee datos/perfiles/genomas_entrenamiento.csv (genomas de NCBI con su especie y patovar).
2. Corre DIAMOND + PHI-base (la misma búsqueda de ifph.py) en cada genoma.
3. Para cada fila de hospedantes.csv:
     - grupo     = genomas de esa especie y ese patovar (columna uso = perfil)
     - comparar  = si la fila tiene patovar: los demás genomas de la MISMA especie
                   si no tiene patovar: los genomas de las OTRAS especies del mismo género
   Un gen entra al perfil si está en >= 80 % del grupo y en <= 20 % de "comparar".
   Se ordenan por (frecuencia en el grupo - frecuencia en comparar) y se toman hasta 8.
4. Escribe datos/perfiles/perfiles_calculados.csv y docs/perfiles_virulencia.md.
   Con --escribir, reemplaza la columna genes_esperados de hospedantes.csv.

Uso (desde la raíz del proyecto):
    python scripts/calcular_perfiles.py              # calcula y muestra
    python scripts/calcular_perfiles.py --escribir   # además actualiza hospedantes.csv
"""

import argparse
import os
import sys
from pathlib import Path

import pandas as pd

RAIZ = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(RAIZ))
import config  # noqa: E402
from modules.virulence import buscar_virulencia, preparar_phibase  # noqa: E402
from src.virulencia import nombres_de_gen  # noqa: E402

CARPETA = RAIZ / "datos" / "perfiles"
FASTA_PHIBASE = RAIZ / "datos" / "phibase" / "phi-base_v4-19_2026-11-23.fas"
BASE_PHIBASE = RAIZ / "datos" / "phibase" / "phibase_pseudomonas_xanthomonas"
MIN_EN_GRUPO = 0.80
MAX_EN_COMPARAR = 0.20
MAX_GENES = 8


def genes_de_genoma(accesion, hilos):
    """Corre DIAMOND en un genoma (si no se ha corrido) y devuelve la lista de nombres de PHI-base."""
    salida = CARPETA / "virulencia" / f"{accesion}.tsv"
    if not salida.exists():
        base = preparar_phibase(FASTA_PHIBASE, BASE_PHIBASE)
        buscar_virulencia(CARPETA / "genomas" / f"{accesion}.fasta", base, accesion, salida, hilos=hilos)
    tabla = pd.read_csv(salida, sep="\t")
    tabla = tabla[tabla["pct_cobertura"] >= config.MIN_COBERTURA_VIRULENCIA]   # el mismo filtro de SolanaScan
    return list(tabla["gen"])


def frecuencias(genes_por_genoma, accesiones):
    """{nombre: fracción de los genomas de `accesiones` que lo tienen} (nombres en minúsculas, con alias)."""
    conteo = {}
    for accesion in accesiones:
        nombres = set()
        for gen in genes_por_genoma[accesion]:
            nombres |= nombres_de_gen(gen)
        for nombre in nombres:
            conteo[nombre] = conteo.get(nombre, 0) + 1
    return {nombre: n / len(accesiones) for nombre, n in conteo.items()}


def alias_de(genes_por_genoma):
    """{nombre: primer alias de su entrada en PHI-base}, para no contar dos veces el mismo gen."""
    principal = {}
    for genes in genes_por_genoma.values():
        for gen in genes:
            nombres = sorted(nombres_de_gen(gen), key=lambda n: str(gen).lower().find(n))
            for nombre in nombres:
                principal.setdefault(nombre, nombres[0])
    return principal


def calcular_perfil(entrenamiento, genes_por_genoma, especie, patovar, solo_patovares=None):
    """
    Devuelve (genes, tabla_detalle, n_grupo, n_comparar) para una fila de hospedantes.csv.

    solo_patovares: si se da, "comparar" son solo los genomas de esos patovares de la misma especie
    (regla de respaldo, ver main).
    """
    genero = especie.split()[0]
    misma_especie = entrenamiento["especie"] == especie
    if pd.isna(patovar):
        grupo = entrenamiento[misma_especie & entrenamiento["patovar"].isna() & (entrenamiento["uso"] == "perfil")]
        comparar = entrenamiento[(entrenamiento["especie"].str.split().str[0] == genero) & ~misma_especie]
    else:
        grupo = entrenamiento[misma_especie & (entrenamiento["patovar"] == patovar) & (entrenamiento["uso"] == "perfil")]
        comparar = entrenamiento[misma_especie & (entrenamiento["patovar"] != patovar)]
        if solo_patovares is not None:
            comparar = comparar[comparar["patovar"].isin(solo_patovares)]
    if grupo.empty or comparar.empty:
        return [], pd.DataFrame(), len(grupo), len(comparar)

    f_grupo = frecuencias(genes_por_genoma, grupo["accesion"])
    f_comparar = frecuencias(genes_por_genoma, comparar["accesion"])
    principal = alias_de(genes_por_genoma)
    filas = []
    for nombre, f in f_grupo.items():
        fc = f_comparar.get(nombre, 0.0)
        if f >= MIN_EN_GRUPO and fc <= MAX_EN_COMPARAR:
            filas.append({"gen": nombre, "principal": principal.get(nombre, nombre),
                          "en_grupo": f, "en_comparar": fc, "puntaje": f - fc})
    detalle = pd.DataFrame(filas, columns=["gen", "principal", "en_grupo", "en_comparar", "puntaje"])
    if detalle.empty:
        return [], detalle, len(grupo), len(comparar)
    detalle["es_principal"] = detalle["gen"] == detalle["principal"]
    detalle = (detalle.sort_values(["puntaje", "es_principal", "gen"], ascending=[False, False, True])
               .drop_duplicates("principal")            # un solo alias por gen de PHI-base, el principal
               .drop(columns="es_principal"))
    return list(detalle["gen"].head(MAX_GENES)), detalle, len(grupo), len(comparar)


def main():
    p = argparse.ArgumentParser(description="Calcula los perfiles de genes de hospedantes.csv con PHI-base.")
    p.add_argument("--escribir", action="store_true", help="Actualiza genes_esperados en hospedantes.csv")
    p.add_argument("--hilos", type=int, default=6)
    a = p.parse_args()

    extra = [str(c) for c in config.CARPETAS_PROGRAMAS_EXTRA if Path(c).is_dir()]
    os.environ["PATH"] = os.pathsep.join(extra + [os.environ.get("PATH", "")])
    entrenamiento = pd.read_csv(CARPETA / "genomas_entrenamiento.csv", dtype=str)
    genes_por_genoma = {}
    for i, accesion in enumerate(entrenamiento["accesion"], start=1):
        genes_por_genoma[accesion] = genes_de_genoma(accesion, a.hilos)
        print(f"  [{i}/{len(entrenamiento)}] {accesion}: {len(genes_por_genoma[accesion])} genes", flush=True)

    hospedantes = pd.read_csv(config.ARCHIVO_HOSPEDANTES)
    filas, partes_md = [], []
    for indice, fila in hospedantes.iterrows():
        genes, detalle, n_grupo, n_comparar = calcular_perfil(entrenamiento, genes_por_genoma,
                                                              fila["especie"], fila["patovar"])
        regla = "general"
        if not genes and not pd.isna(fila["patovar"]):
            # Regla de respaldo: comparar solo con los patovares de la misma especie que están en
            # hospedantes.csv, que son con los que SolanaScan puede confundir la muestra.
            otros = hospedantes[(hospedantes["especie"] == fila["especie"]) & (hospedantes["patovar"] != fila["patovar"])]
            genes, detalle, n_grupo, n_comparar = calcular_perfil(entrenamiento, genes_por_genoma, fila["especie"],
                                                                  fila["patovar"], list(otros["patovar"].dropna()))
            regla = "respaldo"
        nombre = fila["especie"] + ("" if pd.isna(fila["patovar"]) else f" pv. {fila['patovar']}")
        filas.append({"especie": fila["especie"], "patovar": fila["patovar"], "genes_anteriores": fila["genes_esperados"],
                      "genes_nuevos": ";".join(genes), "n_grupo": n_grupo, "n_comparar": n_comparar,
                      "regla": regla})
        print(f"{nombre}: {genes or 'SIN GENES'} (grupo {n_grupo}, comparar {n_comparar})")
        nota = (" **Regla de respaldo:** con todos los demás patovares no salió ningún gen; se comparó solo con los "
                "patovares de la misma especie que están en hospedantes.csv." if regla == "respaldo" else "")
        partes_md.append(f"### {nombre}\n\nGenomas del grupo: {n_grupo}. Genomas para comparar: {n_comparar}.{nota}\n")
        if detalle.empty:
            partes_md.append("Ningún gen cumple las dos condiciones.\n")
        else:
            partes_md.append("| Gen (PHI-base) | En el grupo | En los de comparar | Entra |\n| --- | --- | --- | --- |")
            for _, d in detalle.head(15).iterrows():
                partes_md.append(f"| {d['gen']} | {d['en_grupo']:.0%} | {d['en_comparar']:.0%} | {'sí' if d['gen'] in genes else 'no'} |")
            partes_md.append("")
        if a.escribir and genes:
            hospedantes.loc[indice, "genes_esperados"] = ";".join(genes)

    pd.DataFrame(filas).to_csv(CARPETA / "perfiles_calculados.csv", index=False)
    encabezado = (
        "# Perfiles de genes de virulencia (calculados con PHI-base)\n\n"
        "Generado por `scripts/calcular_perfiles.py` (decisión D46 de la bitácora). No editar a mano.\n\n"
        f"- Base: PHI-base 4.19, solo *Pseudomonas* y *Xanthomonas*; búsqueda DIAMOND blastx (identidad ≥ 40 %, "
        f"cobertura ≥ 70 %) y luego cobertura ≥ {config.MIN_COBERTURA_VIRULENCIA:.0f} % (el filtro de SolanaScan).\n"
        f"- Genomas: `datos/perfiles/genomas_entrenamiento.csv` ({len(entrenamiento)} genomas de NCBI).\n"
        f"- Regla: el gen está en ≥ {MIN_EN_GRUPO:.0%} de los genomas del grupo y en ≤ {MAX_EN_COMPARAR:.0%} de los genomas "
        f"para comparar (otros patovares de la misma especie; o, si la fila no tiene patovar, otras especies del mismo género). "
        f"Hasta {MAX_GENES} genes, los de mayor diferencia. Si no sale ninguno, regla de respaldo: comparar solo con los "
        "otros patovares de la misma especie que están en hospedantes.csv.\n"
        "- Los nombres son los de PHI-base en minúsculas; SolanaScan los compara con los alias de cada gen.\n"
        "- Limitación: pocos genomas por grupo y etiquetas de NCBI/BioSample sin verificar con literatura.\n\n"
    )
    (RAIZ / "docs" / "perfiles_virulencia.md").write_text(encabezado + "\n".join(partes_md) + "\n", encoding="utf-8")
    if a.escribir:
        hospedantes.to_csv(config.ARCHIVO_HOSPEDANTES, index=False)
        print(f"Actualizado {config.ARCHIVO_HOSPEDANTES}")


if __name__ == "__main__":
    main()
