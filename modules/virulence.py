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


def partir_genoma(genoma, salida, tamano=50000, solape=10000):
    """
    Parte cada contig en trozos de `tamano` pb que se solapan `solape` pb.

    Cada trozo se llama '<contig>__<inicio>' (inicio en base 0), para poder devolver
    las coordenadas al contig original. Se hace porque DIAMOND blastx con un genoma
    completo en una sola secuencia se queda sin memoria en un equipo de 4 GB (T11).
    El solape evita perder un gen que caiga en el borde entre dos trozos.
    """
    from Bio import SeqIO

    salida = Path(salida)
    paso = tamano - solape
    with open(salida, "w") as archivo:
        for registro in SeqIO.parse(genoma, "fasta"):
            secuencia = str(registro.seq)
            inicio = 0
            while True:
                archivo.write(f">{registro.id}__{inicio}\n{secuencia[inicio:inicio + tamano]}\n")
                if inicio + tamano >= len(secuencia):
                    break
                inicio += paso
    return salida


def buscar_virulencia(genoma, base_diamond, id_muestra, salida, hilos=2,
                      id_min=40, cobertura_min=70, diamond="diamond",
                      nombre_base="PHI-base 4.19", trozo=50000, solape=10000):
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
    consulta = genoma
    if trozo:
        consulta = partir_genoma(genoma, salida.parent / f"{salida.stem}_trozos.fasta", trozo, solape)
    base = list(diamond) if isinstance(diamond, (list, tuple)) else [diamond]
    orden = base + ["blastx", "-d", str(base_diamond), "-q", str(consulta),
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
        # 'contig__20000' -> contig 'contig' y se suma 20000 a las coordenadas.
        # Un nombre sin "__<número>" (genoma sin partir) se deja igual.
        partes = tabla["qseqid"].astype(str).str.extract(r"^(.*)__(\d+)$")
        con_trozo = partes[0].notna()
        desplazamiento = partes[1].fillna(0).astype(int)
        tabla.loc[con_trozo, "qseqid"] = partes.loc[con_trozo, 0]
        tabla["qstart"] = tabla["qstart"] + desplazamiento
        tabla["qend"] = tabla["qend"] + desplazamiento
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


def preparar_phibase(fasta_phibase, salida_base, generos=("Pseudomonas", "Xanthomonas"), diamond="diamond"):
    """
    Filtra PHI-base a los géneros pedidos y crea la base de DIAMOND (salida_base.dmnd).

    El encabezado de PHI-base trae la especie en el 5.º campo ('...#Pseudomonas_syringae#...').
    Si la base ya existe, no se rehace. Devuelve la ruta sin extensión (lo que pide -d).
    """
    from Bio import SeqIO

    salida_base = Path(salida_base)
    if salida_base.with_suffix(".dmnd").exists():
        return salida_base
    salida_base.parent.mkdir(parents=True, exist_ok=True)
    filtrado = salida_base.with_suffix(".faa")
    registros = []
    for registro in SeqIO.parse(fasta_phibase, "fasta"):
        partes = registro.description.split("#")
        especie = partes[4] if len(partes) > 4 else ""
        if especie.split("_")[0] in generos:
            registros.append(registro)
    SeqIO.write(registros, filtrado, "fasta")
    orden = [diamond, "makedb", "--in", str(filtrado), "-d", str(salida_base)]
    try:
        subprocess.run(orden, capture_output=True, text=True, check=True)
    except FileNotFoundError:
        raise RuntimeError(f"No se encontró {diamond}.")
    except subprocess.CalledProcessError as error:
        raise RuntimeError(f"DIAMOND makedb falló (código {error.returncode}):\n{error.stderr}") from error
    return salida_base
