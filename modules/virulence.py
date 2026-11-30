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
