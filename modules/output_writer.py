from pathlib import Path


def escribir_tabla(df, columnas, ruta, sep="\t", encabezado=False):
    """Guarda df en un archivo, comprobando antes que las columnas sean las esperadas."""
    if list(df.columns) != list(columnas):
        raise ValueError(
            f"Columnas incorrectas.\nSe esperaba: {list(columnas)}\nLlegó:       {list(df.columns)}"
        )
    ruta = Path(ruta)
    ruta.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(ruta, sep=sep, header=encabezado, index=False)