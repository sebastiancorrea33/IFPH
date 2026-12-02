import re
import subprocess
from io import StringIO
from pathlib import Path

from Bio import Phylo
from config import EJECUTABLE_IQTREE


def validar_newick(texto):
    """Comprueba lo mínimo de un árbol Newick: termina en ';' y los paréntesis cuadran.

    Devuelve el texto sin espacios sobrantes. Si algo falla, lanza ValueError.
    """
    texto = texto.strip()
    if not texto.endswith(";"):
        raise ValueError("El árbol Newick debe terminar en ';'.")
    abiertos = 0
    for caracter in texto:
        if caracter == "(":
            abiertos += 1
        elif caracter == ")":
            abiertos -= 1
            if abiertos < 0:
                raise ValueError("Hay un ')' sin su '(' correspondiente.")
    if abiertos != 0:
        raise ValueError("Los paréntesis del árbol no están balanceados.")
    return texto


def escribir_arbol(newick, ruta):
    """Guarda el árbol en arbol.nwk, después de validarlo."""
    texto = validar_newick(newick)
    ruta = Path(ruta)
    ruta.parent.mkdir(parents=True, exist_ok=True)
    ruta.write_text(texto + "\n")


def concatenar_alineamientos(alineamientos):
    """Une varios alineamientos (uno por gen) en una secuencia por muestra.

    alineamientos: lista de diccionarios {id_muestra: secuencia alineada}.
    Todas las muestras deben estar en todos los genes y cada gen debe tener
    secuencias de la misma longitud. Si no, lanza ValueError.
    """
    if not alineamientos:
        raise ValueError("No hay alineamientos para concatenar.")
    muestras = set(alineamientos[0])
    for numero, aln in enumerate(alineamientos, start=1):
        if set(aln) != muestras:
            raise ValueError(f"El gen {numero} no tiene las mismas muestras que el primero.")
        if len({len(secuencia) for secuencia in aln.values()}) != 1:
            raise ValueError(f"El gen {numero} tiene secuencias de distinta longitud.")
    return {m: "".join(aln[m] for aln in alineamientos) for m in sorted(muestras)}


def leer_fasta(ruta):
    """Lee un FASTA y devuelve {id: secuencia} (el id es la primera palabra del encabezado)."""
    secuencias = {}
    actual = None
    for linea in Path(ruta).read_text().splitlines():
        if linea.startswith(">"):
            actual = linea[1:].split()[0]
            secuencias[actual] = ""
        elif actual is not None:
            secuencias[actual] += linea.strip()
    return secuencias


def escribir_fasta(secuencias, ruta):
    """Escribe {id: secuencia} como FASTA."""
    ruta = Path(ruta)
    ruta.parent.mkdir(parents=True, exist_ok=True)
    lineas = []
    for nombre, secuencia in secuencias.items():
        lineas += [f">{nombre}", secuencia]
    ruta.write_text("\n".join(lineas) + "\n")
    return ruta


def correr_mafft(entrada, salida, mafft="mafft"):
    """Alinea el FASTA de entrada con MAFFT y guarda el alineamiento en salida."""
    entrada = Path(entrada)
    if not entrada.exists():
        raise FileNotFoundError(f"No existe el archivo: {entrada}")
    try:
        resultado = subprocess.run([mafft, "--auto", str(entrada)],
                                   capture_output=True, text=True, check=True)
    except FileNotFoundError:
        raise RuntimeError("No se encontró MAFFT. ¿Activaste el ambiente ifph?")
    except subprocess.CalledProcessError as error:
        raise RuntimeError(f"MAFFT falló (código {error.returncode}):\n{error.stderr}") from error
    salida = Path(salida)
    salida.parent.mkdir(parents=True, exist_ok=True)
    salida.write_text(resultado.stdout)
    return salida


def correr_iqtree(alineamiento, prefijo, iqtree=EJECUTABLE_IQTREE, hilos=1,
                  modelo=None, bootstrap=None, extra=None):
    """
    Corre IQ-TREE sobre un alineamiento y devuelve la ruta del árbol (prefijo.treefile).

    extra: opciones adicionales de IQ-TREE, por ejemplo ["-mset", "LG", "-mrate", "G4,R4"]
    para que ModelFinder pruebe pocos modelos (se agregó para GToTree, D52).
    """
    alineamiento = Path(alineamiento)
    if not alineamiento.exists():
        raise FileNotFoundError(f"No existe el alineamiento: {alineamiento}")
    orden = [iqtree, "-s", str(alineamiento), "--prefix", str(prefijo),
             "-T", str(hilos), "--redo", "--quiet"]
    if modelo:
        orden += ["-m", str(modelo)]
    if bootstrap:
        orden += ["-B", str(bootstrap)]
    if extra:
        orden += list(extra)
    try:
        subprocess.run(orden, capture_output=True, text=True, check=True)
    except FileNotFoundError:
        raise RuntimeError(f"No se encontró {iqtree}. ¿Activaste el ambiente ifph?")
    except subprocess.CalledProcessError as error:
        raise RuntimeError(f"IQ-TREE falló (código {error.returncode}):\n{error.stderr}") from error
    return Path(f"{prefijo}.treefile")


def renombrar_hojas(newick, mapa):
    """Devuelve el árbol Newick con las hojas renombradas según mapa {viejo: nuevo}.

    Cambia solo los nombres: longitudes de rama y apoyos quedan tal cual.
    Si alguna hoja no está en el mapa, lanza ValueError.
    """
    arbol = Phylo.read(StringIO(newick), "newick")
    hojas = [hoja.name for hoja in arbol.get_terminals()]
    faltan = sorted(set(hojas) - set(mapa))
    if faltan:
        raise ValueError(f"Hojas sin nombre nuevo en el mapa: {faltan}")
    resultado = newick
    for viejo in hojas:
        # Una hoja va precedida de "(" o "," y seguida de ":"
        resultado = re.sub(rf"(?<=[(,]){re.escape(viejo)}(?=:)", mapa[viejo], resultado)
    return resultado


GTOTREE_COMANDO = ["conda", "run", "-n", "gtotree", "GToTree"]


def correr_gtotree(carpeta_genomas, carpeta_salida, conjunto="Gammaproteobacteria",
                   hilos=2, gtotree=GTOTREE_COMANDO, extension=".fasta"):
    """Corre GToTree solo hasta el alineamiento (-N) y devuelve la ruta de Aligned_SCGs.faa.

    Cada archivo de carpeta_genomas es un genoma; el nombre sin extensión es su etiqueta.
    """
    carpeta_genomas = Path(carpeta_genomas)
    genomas = sorted(carpeta_genomas.glob(f"*{extension}"))
    if not genomas:
        raise FileNotFoundError(f"No hay archivos {extension} en {carpeta_genomas}")
    salida = Path(carpeta_salida)
    lista = salida.parent / f"{salida.name}_lista_fasta.txt"
    salida.parent.mkdir(parents=True, exist_ok=True)
    lista.write_text("".join(f"{g.absolute()}\n" for g in genomas))
    orden = list(gtotree) + ["-f", str(lista), "-H", conjunto,
                             "-o", str(salida), "-N", "-j", str(hilos)]
    registro = salida.parent / f"{salida.name}_registro.txt"

    def _final_del_registro():
        if not registro.exists():
            return ""
        return "\n".join(registro.read_text(errors="replace").splitlines()[-15:])

    try:
        with open(registro, "w") as archivo:
            subprocess.run(orden, stdout=archivo, stderr=subprocess.STDOUT,
                           stdin=subprocess.DEVNULL, text=True, check=True)
    except FileNotFoundError:
        raise RuntimeError(f"No se encontró {gtotree[0]}. ¿Está instalado conda?")
    except subprocess.CalledProcessError as error:
        raise RuntimeError(f"GToTree falló (código {error.returncode}). Final de {registro}:\n{_final_del_registro()}") from error
    alineamiento = salida / "Aligned_SCGs.faa"
    if not alineamiento.exists():
        raise RuntimeError(f"GToTree terminó pero no dejó {alineamiento}. Final de {registro}:\n{_final_del_registro()}")
    return alineamiento


def arbol_mlsa(genes_por_genoma, carpeta_trabajo, genes, hilos=1, bootstrap=1000,
               iqtree=EJECUTABLE_IQTREE, mafft="mafft", modelo="MFP"):
    """
    Árbol MLSA: alinea cada gen marcador con MAFFT, concatena y corre IQ-TREE.

    genes_por_genoma: {id_genoma: {gen: secuencia}}. Solo entran los genomas que tienen
    TODOS los genes (concatenar_alineamientos lo exige). Devuelve (newick, excluidos).
    """
    carpeta = Path(carpeta_trabajo)
    carpeta.mkdir(parents=True, exist_ok=True)
    completos = {g: s for g, s in genes_por_genoma.items() if all(gen in s for gen in genes)}
    excluidos = sorted(set(genes_por_genoma) - set(completos))
    if len(completos) < 4:
        raise ValueError(f"El árbol necesita al menos 4 genomas con los {len(genes)} genes; hay {len(completos)}.")

    alineamientos = []
    for gen in genes:
        entrada = escribir_fasta({g: s[gen] for g, s in completos.items()}, carpeta / f"{gen}.fasta")
        alineado = correr_mafft(entrada, carpeta / f"{gen}.aln", mafft=mafft)
        alineamientos.append(leer_fasta(alineado))
    concatenado = escribir_fasta(concatenar_alineamientos(alineamientos), carpeta / "mlsa.aln")
    arbol = correr_iqtree(concatenado, carpeta / "mlsa", iqtree=iqtree, hilos=hilos,
                          modelo=modelo, bootstrap=bootstrap)
    return Path(arbol).read_text(), excluidos


def enraizar_punto_medio(newick):
    """
    Enraiza el árbol en el punto medio y conserva los valores de apoyo en su lugar.

    IQ-TREE entrega un árbol SIN raíz y lo escribe colgado del primer taxón. Así, el clado
    de ese taxón queda en la raíz, sin valor de bootstrap, y el "vecino" de las muestras
    cercanas sale mal (T12). El punto medio pone la raíz a mitad del camino más largo entre
    dos hojas (aquí, entre Pseudomonas y Xanthomonas).

    Biopython mueve los largos de rama al reenraizar, pero no los apoyos. Por eso se guarda
    el apoyo de cada bipartición (las dos mitades de hojas que separa una rama) y después
    se devuelve a la rama que separa las mismas hojas.
    """
    arbol = Phylo.read(StringIO(newick), "newick")
    todas = frozenset(hoja.name for hoja in arbol.get_terminals())
    apoyos = {}
    for clado in arbol.get_nonterminals():
        if clado.confidence is not None:
            hojas = frozenset(hoja.name for hoja in clado.get_terminals())
            apoyos[hojas] = clado.confidence
            apoyos[todas - hojas] = clado.confidence   # la misma rama vista desde el otro lado

    arbol.root_at_midpoint()
    for clado in arbol.get_nonterminals():
        hojas = frozenset(hoja.name for hoja in clado.get_terminals())
        clado.confidence = apoyos.get(hojas)          # la raíz (todas las hojas) queda sin apoyo

    salida = StringIO()
    Phylo.write(arbol, salida, "newick", format_confidence="%.0f")
    return salida.getvalue().strip()
