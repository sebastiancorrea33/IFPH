from pathlib import Path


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
