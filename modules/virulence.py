import subprocess
from pathlib import Path

import pandas as pd

from config import COLUMNAS_VIRULENCIA
from modules.output_writer import escribir_tabla


def escribir_virulencia(hallazgos, ruta):
    """Guarda los hallazgos de virulencia en virulencia.tsv (tabulador, con encabezado).

    hallazgos: lista de filas con el orden de COLUMNAS_VIRULENCIA.
    Un valor ausente (por ejemplo pct_identidad de un sistema de secreción) queda como celda vacía.
    """
    df = pd.DataFrame(hallazgos, columns=COLUMNAS_VIRULENCIA)
    escribir_tabla(df, COLUMNAS_VIRULENCIA, ruta, sep="\t", encabezado=True)


FORMATO_DIAMOND = ["qseqid", "qstart", "qend", "sseqid", "pident", "length",
                   "scovhsp", "evalue", "bitscore", "stitle"]


def _separar_titulo(titulo, sseqid):
    """'Q9I157#PHI:6991#Pvdl#287#Pseudomonas_aeruginosa#reduced_virulence' -> (gen, fenotipo)."""
    partes = [p.strip() for p in str(titulo).split("#")]
    if len(partes) > 2 and partes[2]:
        gen = partes[2]
    else:
        gen = str(sseqid).split("#")[0].strip()
    fenotipo = partes[5].replace("__", "; ") if len(partes) > 5 else ""
    return gen, fenotipo


def buscar_virulencia(genoma, base_diamond, id_muestra, salida, hilos=2,
                      id_min=40, cobertura_min=70, diamond="diamond",
                      nombre_base="PHI-base 4.19"):
    """Busca genes de PHI-base en un genoma (DIAMOND blastx) y escribe virulencia.tsv.

    Une las coincidencias que se solapan en el genoma y deja la de mayor bitscore.
    Los umbrales id_min y cobertura_min son provisionales, sin calibrar.
    El archivo crudo de DIAMOND queda junto a la salida (<nombre>_diamond.tsv).
    Los resultados son genes candidatos, no prueba de virulencia.
    """
    genoma = Path(genoma)
    if not genoma.exists():
        raise FileNotFoundError(f"No existe el genoma: {genoma}")
    salida = Path(salida)
    salida.parent.mkdir(parents=True, exist_ok=True)
    crudo = salida.parent / f"{salida.stem}_diamond.tsv"
    base = list(diamond) if isinstance(diamond, (list, tuple)) else [diamond]
    orden = base + ["blastx", "-d", str(base_diamond), "-q", str(genoma),
                    "-o", str(crudo), "--outfmt", "6"] + FORMATO_DIAMOND + [
                    "-p", str(hilos), "--id", str(id_min),
                    "--subject-cover", str(cobertura_min),
                    "--max-hsps", "1", "-k", "0"]
    try:
        subprocess.run(orden, capture_output=True, text=True, check=True)
    except FileNotFoundError:
        raise RuntimeError(f"No se encontró {base[0]}. ¿Activaste el ambiente ifph?")
    except subprocess.CalledProcessError as error:
        raise RuntimeError(f"DIAMOND falló (código {error.returncode}):\n{error.stderr}") from error

    hallazgos = []
    if crudo.exists() and crudo.stat().st_size > 0:
        tabla = pd.read_csv(crudo, sep="\t", header=None, names=FORMATO_DIAMOND)
        tabla = tabla[(tabla.pident >= id_min) & (tabla.scovhsp >= cobertura_min)].copy()
        tabla["ini"] = tabla[["qstart", "qend"]].min(axis=1)
        tabla["fin"] = tabla[["qstart", "qend"]].max(axis=1)
        tabla = tabla.sort_values(["qseqid", "ini"])
        regiones, grupo, fin_previo, q_previo = [], 0, -1, None
        for fila in tabla.itertuples():
            if fila.qseqid != q_previo or fila.ini > fin_previo:
                grupo += 1
                fin_previo, q_previo = fila.fin, fila.qseqid
            else:
                fin_previo = max(fin_previo, fila.fin)
            regiones.append(grupo)
        tabla["region"] = regiones
        mejores = (tabla.sort_values("bitscore", ascending=False)
                   .drop_duplicates("region").sort_values(["qseqid", "ini"]))
        for fila in mejores.itertuples():
            gen, fenotipo = _separar_titulo(fila.stitle, fila.sseqid)
            valores = {"muestra": id_muestra, "gen": gen,
                       "pct_identidad": fila.pident, "pct_cobertura": fila.scovhsp,
                       "producto": fenotipo, "base_datos": nombre_base}
            hallazgos.append([valores[c] for c in COLUMNAS_VIRULENCIA])
    escribir_virulencia(hallazgos, salida)
    return salida
