"""
Pruebas de las piezas nuevas de la integración IFPH + SolanaScan (2026-11-30).

Las que usan blastn de verdad se saltan si blastn no está instalado.
Se corren desde la raíz del proyecto con:  pytest
"""

import random
import shutil

import pandas as pd
import pytest
from Bio import SeqIO
from Bio.Seq import Seq

import ifph
from modules.markers import (escribir_blast_marcadores, escribir_marcadores,
                             extraer_marcadores, nombre_cientifico)
from modules.virulence import partir_genoma
from src.virulencia import genes_por_muestra, nombres_de_gen, patovar_probable

hay_blastn = pytest.mark.skipif(shutil.which("blastn") is None, reason="blastn no está instalado")


def secuencia_azar(n, semilla):
    azar = random.Random(semilla)
    return "".join(azar.choice("ACGT") for _ in range(n))


# --- partir_genoma (virulencia por trozos, T11) ---

def test_partir_genoma_trozos_y_solape(tmp_path):
    genoma = tmp_path / "g.fasta"
    genoma.write_text(">c1\n" + "A" * 120 + "\n>c2\n" + "C" * 30 + "\n")
    salida = partir_genoma(genoma, tmp_path / "trozos.fasta", tamano=50, solape=10)
    trozos = {r.id: str(r.seq) for r in SeqIO.parse(salida, "fasta")}
    # c1 (120 pb): trozos que empiezan en 0, 40 y 80; el último llega al final
    assert list(trozos) == ["c1__0", "c1__40", "c1__80", "c2__0"]
    assert len(trozos["c1__0"]) == 50 and len(trozos["c1__80"]) == 40
    assert trozos["c2__0"] == "C" * 30


# --- nombres de gen (D41) ---

def test_nombres_de_gen_alias_y_parentesis():
    assert nombres_de_gen("Hopab2__Avrptob") == {"hopab2", "avrptob"}
    assert nombres_de_gen("Alda_(pspto_0092)") == {"alda"}
    assert nombres_de_gen("hrpG") == {"hrpg"}


def test_jaccard_solo_con_genes_de_los_perfiles():
    """Muchos genes extra no deben bajar la similitud (con datos reales DIAMOND da cientos)."""
    hospedantes = pd.DataFrame({
        "especie": ["Pseudomonas syringae"], "patovar": ["tomato"],
        "genes_esperados": ["hrpL;avrPto;avrPtoB;hopM1"],
    })
    virulencia = pd.DataFrame({
        "muestra": "M01",
        "gen": ["Hrpl", "Avrpto1__Avrpto", "Hopab2__Avrptob", "Hopm1__Cel"] + [f"Gen{i}" for i in range(300)],
    })
    genes = genes_por_muestra(virulencia)["M01"]
    patovar, similitud, faltantes = patovar_probable(genes, hospedantes, "Pseudomonas syringae")
    assert patovar == "tomato"
    assert similitud == 1.0
    assert faltantes == set()


# --- marcadores ---

def test_nombre_cientifico():
    assert nombre_cientifico({"especie": "Pseudomonas syringae", "patovar": "pv. tomato"}) == "Pseudomonas syringae pv. tomato"
    assert nombre_cientifico({"especie": "Pseudomonas syringae", "patovar": "tomato"}) == "Pseudomonas syringae pv. tomato"
    assert nombre_cientifico({"especie": "Xanthomonas vesicatoria", "patovar": float("nan")}) == "Xanthomonas vesicatoria"


def test_escribir_marcadores(tmp_path):
    ruta = escribir_marcadores({"M01": {"rpoD": "AC", "gyrB": "GT"}}, tmp_path / "m.fasta")
    assert ruta.read_text() == ">M01|gyrB\nGT\n>M01|rpoD\nAC\n"


@hay_blastn
def test_extraer_marcadores_en_la_hebra_contraria(tmp_path):
    gen = secuencia_azar(900, 1)
    (tmp_path / "plantillas.fasta").write_text(f">gyrB|prueba\n{gen}\n")
    # El genoma lleva el gen al revés (complemento reverso) entre secuencia al azar.
    contig = secuencia_azar(3000, 2) + str(Seq(gen).reverse_complement()) + secuencia_azar(3000, 3)
    (tmp_path / "genoma.fasta").write_text(f">contig1\n{contig}\n")
    genes = extraer_marcadores(tmp_path / "genoma.fasta", tmp_path / "plantillas.fasta", "M01")
    assert genes == {"gyrB": gen}


@hay_blastn
def test_extraer_marcadores_sin_el_gen(tmp_path):
    (tmp_path / "plantillas.fasta").write_text(f">gyrB|prueba\n{secuencia_azar(900, 1)}\n")
    (tmp_path / "genoma.fasta").write_text(f">contig1\n{secuencia_azar(5000, 9)}\n")
    assert extraer_marcadores(tmp_path / "genoma.fasta", tmp_path / "plantillas.fasta", "M01") == {}


@hay_blastn
def test_escribir_blast_marcadores_formato_del_contrato(tmp_path):
    gen = secuencia_azar(900, 4)
    parecido = gen[:450] + ("A" if gen[450] != "A" else "C") + gen[451:]   # un cambio
    escribir_marcadores({"M01": {"gyrB": gen}}, tmp_path / "muestras.fasta")
    escribir_marcadores({"REF_A": {"gyrB": gen}, "REF_B": {"gyrB": parecido}}, tmp_path / "refs.fasta")
    referencias = pd.DataFrame({"id_referencia": ["REF_A", "REF_B"],
                                "especie": ["Especie a", "Especie b"], "patovar": ["pv. uno", None]})
    salida = escribir_blast_marcadores(tmp_path / "muestras.fasta", tmp_path / "refs.fasta",
                                       referencias, tmp_path / "blast.tsv")
    tabla = pd.read_csv(salida, sep="\t", header=None)
    assert tabla.shape[1] == 8                       # 8 columnas, sin encabezado
    assert tabla.iloc[0, 0] == "M01|gyrB"
    assert tabla.iloc[0, 1] == "REF_A|gyrB"          # el idéntico va primero
    assert tabla.iloc[0, 7] == "Especie a pv. uno"
    assert tabla.iloc[1, 7] == "Especie b"


# --- ifph.leer_muestras ---

def test_leer_muestras_exige_genoma_o_lecturas(tmp_path):
    ruta = tmp_path / "muestras.csv"
    ruta.write_text("id_muestra,genoma,lecturas_r1,lecturas_r2,plataforma,fecha,hospedante_origen,municipio\n"
                    "M01,,,,Illumina,2026-01-01,tomate,\n")
    with pytest.raises(SystemExit, match="UNA de estas"):
        ifph.leer_muestras(ruta)


def test_leer_muestras_rechaza_repetidos(tmp_path):
    ruta = tmp_path / "muestras.csv"
    ruta.write_text("id_muestra,genoma,lecturas_r1,lecturas_r2,plataforma,fecha,hospedante_origen,municipio\n"
                    "M01,a.fasta,,,Illumina,2026-01-01,tomate,\n"
                    "M01,b.fasta,,,Illumina,2026-01-01,tomate,\n")
    with pytest.raises(SystemExit, match="repetidos"):
        ifph.leer_muestras(ruta)


def test_escribir_metadatos_sin_controles(tmp_path):
    muestras = pd.DataFrame({
        "id_muestra": ["M01", "CTRL_POS"], "genoma": ["a", "b"], "lecturas_r1": [None, None], "lecturas_r2": [None, None],
        "plataforma": ["Illumina"] * 2, "fecha": ["2026-01-01"] * 2, "hospedante_origen": ["tomate"] * 2, "municipio": ["", ""],
    })
    ifph.escribir_metadatos(muestras, tmp_path)
    tabla = pd.read_csv(tmp_path / "metadatos.csv")
    assert list(tabla["id_muestra"]) == ["M01"]
    assert list(tabla.columns) == ["id_muestra", "plataforma", "fecha", "hospedante_origen", "municipio"]


def test_buscar_virulencia_devuelve_coordenadas_del_contig(tmp_path, monkeypatch):
    """Un gen que aparece en dos trozos que se solapan queda una sola vez, en coordenadas del contig."""
    import stat
    from modules.virulence import buscar_virulencia

    genoma = tmp_path / "g.fasta"
    genoma.write_text(">c1\n" + "A" * 120 + "\n")
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    falso = bin_dir / "diamond"
    # DIAMOND falso: el mismo gen en c1__0 (posiciones 45-50) y en c1__40 (posiciones 5-10) = 45-50 del contig
    falso.write_text("#!/bin/sh\nwhile [ \"$1\" != \"-o\" ]; do shift; done\n"
                     "printf 'c1__0\\t45\\t50\\tP1\\t90\\t2\\t100\\t1e-10\\t50\\tP1#PHI:1#Hrpl#1#Pseudomonas_syringae#x\\n"
                     "c1__40\\t5\\t10\\tP1\\t90\\t2\\t100\\t1e-10\\t60\\tP1#PHI:1#Hrpl#1#Pseudomonas_syringae#x\\n' > \"$2\"\n")
    falso.chmod(falso.stat().st_mode | stat.S_IEXEC)
    monkeypatch.setenv("PATH", str(bin_dir) + ":/usr/bin:/bin")
    salida = buscar_virulencia(genoma, "base", "M01", tmp_path / "v.tsv", trozo=50, solape=10)
    tabla = pd.read_csv(salida, sep="\t")
    assert list(tabla["gen"]) == ["Hrpl"]


# --- Perfiles calculados con PHI-base (D46) ---

def test_calcular_perfil_escoge_genes_propios_del_patovar():
    import sys
    sys.path.insert(0, "scripts")
    # scripts/calcular_perfiles.py solo está en el repositorio del curso (no en el de IFPH, D57): sin él, la prueba se salta.
    calcular_perfil = pytest.importorskip("calcular_perfiles", reason="scripts/calcular_perfiles.py no está "
                                          "(solo en el repositorio del curso)").calcular_perfil

    entrenamiento = pd.DataFrame({
        "accesion": ["A1", "A2", "B1", "B2"],
        "especie": ["Especie x"] * 4,
        "patovar": ["uno", "uno", "dos", "dos"],
        "uso": ["perfil", "perfil", "comparacion", "comparacion"],
    })
    genes = {"A1": ["Comun", "Propio1", "Propio2__Alias"], "A2": ["Comun", "Propio1", "Propio2__Alias"],
             "B1": ["Comun"], "B2": ["Comun", "Otro"]}
    perfil, _, n_grupo, n_comparar = calcular_perfil(entrenamiento, genes, "Especie x", "uno")
    assert set(perfil) == {"propio1", "propio2"}     # "comun" no separa; el alias no se cuenta dos veces
    assert (n_grupo, n_comparar) == (2, 2)


# --- Apoyo del clado de la especie (D47) ---

def test_bootstrap_del_clado_mas_grande_de_la_especie():
    from io import StringIO
    from Bio import Phylo
    from src.filogenia import vecino_mas_cercano

    arbol = Phylo.read(StringIO("(((M01:0.001,R1:0.001)30:0.001,R2:0.002)100:0.1,R3:0.1);"), "newick")
    especie_de = {"R1": "Especie a", "R2": "Especie a", "R3": "Especie b"}
    # Sin especies: el apoyo del primer clado (30). Con especies: el del clado de toda la especie a (100).
    assert vecino_mas_cercano(arbol, "M01", set(especie_de))[2] == 30
    assert vecino_mas_cercano(arbol, "M01", set(especie_de), especie_de)[2] == 100


# --- Genes marcadores: con qué referencia encajan y cuáles faltan (D49) ---

def _blast(filas):
    columnas = ["qseqid", "sseqid", "pident", "length", "qcovs", "evalue", "bitscore", "sscinames", "especie", "patovar"]
    return pd.DataFrame(filas, columns=columnas)


def test_genes_encajan_con_la_referencia_y_falta_uno():
    from src.identificacion import especie_por_genes, nivel_de_confianza

    referencias = pd.DataFrame({"id_referencia": ["REF_A"], "especie": ["Especie a"], "patovar": ["pv. uno"]})
    blast = _blast([
        ["M01|gyrB", "REF_A|gyrB", 99, 1000, 100, 0.0, 1800, "Especie a pv. uno", "Especie a", "uno"],
        ["M01|rpoD", "REF_A|rpoD", 99, 1000, 100, 0.0, 1800, "Especie a pv. uno", "Especie a", "uno"],
    ])
    tabla = especie_por_genes(blast, referencias, ["gyrB", "rpoB", "rpoD"]).set_index("muestra")
    fila = tabla.loc["M01"]
    assert fila["genes_encajan"] == "gyrB, rpoD"
    assert fila["referencia_genes"] == "Especie a pv. uno (REF_A)"
    assert fila["genes_faltantes"] == "rpoB"

    ani = {"especie": "Especie a", "ani": 99.0, "supera_umbral": True}
    arbol = {"vecino": "REF_A", "especie_vecino": "Especie a", "bootstrap": 100, "soporte_suficiente": True}
    especie, confianza, motivo = nivel_de_confianza(ani, fila.to_dict(), arbol)
    assert (especie, confianza) == ("Especie a", "media")     # le falta rpoB: no puede ser alta
    assert "no tiene rpoB" in motivo


# --- Árboles nuevos (D50) ---

ARBOL_PRUEBA = "(((M01:0.01,R1:0.01)100:0.01,(M02:0.01,R2:0.01)90:0.01)100:0.5,(R3:0.01,M03:0.01)100:0.5);"


def test_subarbol_del_genero_solo_trae_ese_genero():
    from io import StringIO
    from Bio import Phylo
    from src.filogenia import subarbol_del_genero

    arbol = Phylo.read(StringIO(ARBOL_PRUEBA), "newick")
    referencias = pd.DataFrame({"id_referencia": ["R1", "R2", "R3"],
                                "especie": ["Genero1 a", "Genero1 b", "Genero2 c"], "patovar": [None] * 3})
    sub = subarbol_del_genero(arbol, "M01", referencias)
    assert sorted(h.name for h in sub.get_terminals()) == ["M01", "M02", "R1", "R2"]


def test_arbol_de_muestras_sin_referencias(tmp_path):
    from io import StringIO
    from Bio import Phylo
    from src.filogenia import dibujar_arbol_muestras

    arbol = Phylo.read(StringIO(ARBOL_PRUEBA), "newick")
    ruta = tmp_path / "arbol_muestras.png"
    assert dibujar_arbol_muestras(arbol, ["M01", "M02", "M03"], ruta, {"M01": "G. a"})
    assert ruta.exists() and ruta.stat().st_size > 0
    assert len(arbol.get_terminals()) == 6        # el árbol original no se toca


# --- GToTree y revisión de archivos (D52) ---

def test_comando_gtotree_sin_conda(monkeypatch, tmp_path):
    import config
    monkeypatch.setattr(config, "CONDA_POSIBLES", [tmp_path / "no_existe" / "conda"])
    monkeypatch.setenv("PATH", str(tmp_path))
    assert ifph.comando_gtotree() is None


def test_ifph_rechaza_un_gen_suelto(tmp_path):
    import pytest
    (tmp_path / "lacZ.fasta").write_text(">lacZ\n" + "ATGACTATGATTACAGATTCACTGGCC" * 100 + "\n")
    muestras = pd.DataFrame([{"id_muestra": "lacZ", "genoma": str(tmp_path / "lacZ.fasta"),
                              "lecturas_r1": "", "lecturas_r2": ""}])
    with pytest.raises(SystemExit, match="no un genoma"):
        ifph.revisar_archivos(muestras)


# --- Lecturas largas con Flye (D53) ---

def escribir_fastq(ruta, lecturas):
    """lecturas: lista de (largo, letra de calidad). '5' = Q20, '+' = Q10, '&' = Q5."""
    with open(ruta, "w") as f:
        for numero, (largo, letra) in enumerate(lecturas):
            f.write(f"@l{numero}\n{secuencia_azar(largo, numero)}\n+\n{letra * largo}\n")


def test_calidad_promedio():
    from modules.sequence_reader import calidad_promedio
    assert calidad_promedio("5555") == 20
    assert calidad_promedio("+5") == 15
    assert calidad_promedio("") == 0


def test_submuestrear_largas_guarda_las_mas_largas(tmp_path):
    entrada = tmp_path / "largas.fastq"
    # 5000 y 4000 pb buenas; 3000 pb buena; 6000 pb de mala calidad (Q5); 500 pb muy corta
    escribir_fastq(entrada, [(3000, "5"), (5000, "5"), (6000, "&"), (500, "5"), (4000, "5")])
    filtro = ifph.submuestrear_largas(entrada, tmp_path / "salida.fastq.gz", bases_objetivo=8000,
                                      largo_min=1000, calidad_min=8)
    # Para llegar a 8000 pb bastan las de 5000 y 4000: el corte queda en 4000
    assert filtro["largo_corte"] == 4000
    assert filtro["lecturas_guardadas"] == 2 and filtro["bases_guardadas"] == 9000
    assert filtro["lecturas_iniciales"] == 5
    import gzip
    largos = sorted(len(r.seq) for r in SeqIO.parse(gzip.open(tmp_path / "salida.fastq.gz", "rt"), "fastq"))
    assert largos == [4000, 5000]


def test_submuestrear_largas_sin_lecturas_buenas(tmp_path):
    entrada = tmp_path / "largas.fastq"
    escribir_fastq(entrada, [(500, "5"), (800, "5")])
    with pytest.raises(SystemExit, match="ninguna lectura"):
        ifph.submuestrear_largas(entrada, tmp_path / "s.fastq.gz", 1000, largo_min=1000, calidad_min=8)


def test_calidad_minima_solo_para_nanopore():
    import config
    # PacBio RS II trae calidades de Q0 a Q4 (T24): no se filtra por calidad, solo por largo
    assert ifph.calidad_minima_para("", "PacBio") == 0
    assert ifph.calidad_minima_para("pacbio_clr", "") == 0
    assert ifph.calidad_minima_para("", "Nanopore") == config.CALIDAD_MIN_LECTURA
    assert ifph.calidad_minima_para(None, "Nanopore") == config.CALIDAD_MIN_LECTURA


def test_submuestrear_largas_pacbio_con_calidad_baja(tmp_path):
    entrada = tmp_path / "pacbio.fastq"
    escribir_fastq(entrada, [(3000, "$"), (5000, "$"), (500, "$")])     # Q3 en todo, como la copia de NCBI
    filtro = ifph.submuestrear_largas(entrada, tmp_path / "s.fastq.gz", 6000, largo_min=1000,
                                      calidad_min=ifph.calidad_minima_para("", "PacBio"))
    assert filtro["lecturas_guardadas"] == 2 and filtro["mediana_calidad"] == 3
    assert ifph.elegir_tecnologia("", "PacBio", filtro["mediana_calidad"]) == "pacbio_clr"


def test_elegir_tecnologia():
    assert ifph.elegir_tecnologia("pacbio_hifi", "Nanopore", 10) == "pacbio_hifi"     # lo que diga muestras.csv
    assert ifph.elegir_tecnologia("", "Nanopore", 18) == "nanopore_hq"
    assert ifph.elegir_tecnologia(None, "Nanopore", 11) == "nanopore_raw"
    assert ifph.elegir_tecnologia("", "PacBio", 30) == "pacbio_hifi"
    assert ifph.elegir_tecnologia("", "PacBio", 9) == "pacbio_clr"


def test_leer_muestras_con_lecturas_largas(tmp_path):
    ruta = tmp_path / "muestras.csv"
    ruta.write_text("id_muestra,genoma,lecturas_r1,lecturas_r2,lecturas_largas,tecnologia_largas,plataforma,fecha,"
                    "hospedante_origen,municipio\n"
                    "M21,,,,M21.fastq.gz,,Nanopore,2026-01-01,tomate,\n"
                    "M01,M01.fasta,,,,,Illumina,2026-01-01,tomate,\n")
    tabla = ifph.leer_muestras(ruta)
    assert list(tabla["lecturas_largas"].fillna("")) == ["M21.fastq.gz", ""]


def test_leer_muestras_sin_columnas_de_largas_sigue_sirviendo(tmp_path):
    ruta = tmp_path / "muestras.csv"
    ruta.write_text("id_muestra,genoma,lecturas_r1,lecturas_r2,plataforma,fecha,hospedante_origen,municipio\n"
                    "M01,M01.fasta,,,Illumina,2026-01-01,tomate,\n")
    assert "lecturas_largas" in ifph.leer_muestras(ruta).columns


def test_leer_muestras_rechaza_genoma_y_largas_a_la_vez(tmp_path):
    ruta = tmp_path / "muestras.csv"
    ruta.write_text("id_muestra,genoma,lecturas_r1,lecturas_r2,lecturas_largas,plataforma,fecha,hospedante_origen,municipio\n"
                    "M21,M21.fasta,,,M21.fastq.gz,Nanopore,2026-01-01,tomate,\n")
    with pytest.raises(SystemExit, match="UNA de estas"):
        ifph.leer_muestras(ruta)


def test_leer_muestras_rechaza_tecnologia_desconocida(tmp_path):
    ruta = tmp_path / "muestras.csv"
    ruta.write_text("id_muestra,genoma,lecturas_r1,lecturas_r2,lecturas_largas,tecnologia_largas,plataforma,fecha,"
                    "hospedante_origen,municipio\n"
                    "M21,,,,M21.fastq.gz,minion,Nanopore,2026-01-01,tomate,\n")
    with pytest.raises(SystemExit, match="no existe"):
        ifph.leer_muestras(ruta)


def test_preparar_flye_sin_conda(monkeypatch, tmp_path):
    import config
    monkeypatch.setattr(config, "CONDA_POSIBLES", [tmp_path / "no_existe" / "conda"])
    monkeypatch.setenv("PATH", str(tmp_path))
    assert ifph.preparar_flye() is None


def test_correr_flye_por_partes_con_un_flye_de_mentira(tmp_path, monkeypatch):
    """Un 'flye' falso anota con qué opciones lo llamaron y escribe un assembly.fasta (no hace falta Flye de verdad)."""
    import config
    falso = tmp_path / "bin" / "flye"
    falso.parent.mkdir()
    falso.write_text("#!/usr/bin/env bash\n"
                     "if [ \"$1\" = \"--version\" ]; then echo 2.9-falso; exit 0; fi\n"
                     f"echo \"$*\" >> {tmp_path}/llamadas.txt\n"
                     "while [ $# -gt 0 ]; do case $1 in --out-dir) d=$2; shift;; esac; shift; done\n"
                     "mkdir -p \"$d\"; printf '>c1\\nACGT\\n' > \"$d/assembly.fasta\"\n")
    falso.chmod(0o755)
    monkeypatch.setenv("PATH", f"{falso.parent}:{__import__('os').environ['PATH']}")
    monkeypatch.setattr(config, "HILOS_FLYE_CONSENSO", 2)
    lecturas = tmp_path / "l.fastq"
    escribir_fastq(lecturas, [(1500, "5")])
    carpeta = tmp_path / "trabajo" / "ensamblaje" / "M21"          # trabajo/ensamblaje/ todavía no existe
    resultado = ifph.correr_flye_por_partes(lecturas, "nanopore_hq", carpeta, hilos=8)
    assert resultado["version"] == "2.9-falso"
    assert (carpeta / "assembly.fasta").exists()
    parte_1, parte_2 = (tmp_path / "llamadas.txt").read_text().splitlines()
    assert "--nano-hq" in parte_1 and "--threads 8" in parte_1 and "--stop-after assembly" in parte_1
    assert "--threads 2" in parte_2 and "--resume" in parte_2
