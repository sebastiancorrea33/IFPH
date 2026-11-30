import pytest

from modules.identification import escribir_lista_referencias


def crear_referencias(tmp_path, nombres):
    carpeta = tmp_path / "referencias"
    carpeta.mkdir()
    for nombre in nombres:
        (carpeta / nombre).write_text(">x\nACGT\n")


def test_lista_ordenada_y_relativa(tmp_path):
    crear_referencias(tmp_path, ["REF_B.fasta", "REF_A.fasta"])
    ruta = escribir_lista_referencias(tmp_path)
    assert ruta == tmp_path / "lista_referencias.txt"
    assert ruta.read_text().splitlines() == [
        "referencias/REF_A.fasta",
        "referencias/REF_B.fasta",
    ]


def test_ignora_archivos_que_no_son_fasta(tmp_path):
    crear_referencias(tmp_path, ["REF_A.fasta", "notas.txt"])
    ruta = escribir_lista_referencias(tmp_path)
    assert ruta.read_text().splitlines() == ["referencias/REF_A.fasta"]


def test_sin_referencias(tmp_path):
    (tmp_path / "referencias").mkdir()
    with pytest.raises(FileNotFoundError):
        escribir_lista_referencias(tmp_path)


def comprobar_ids_ani(df_ani, df_referencias, ids_muestras):
    """Comprueba que los IDs de ani.tsv existan en referencias.csv y en la lista de muestras.

    Si todo coincide, no devuelve nada. Si no, lanza ValueError diciendo qué falta.
    """
    if df_ani.empty:
        return
    refs_en_ani = {id_desde_ruta(ruta) for ruta in df_ani["referencia"]}
    muestras_en_ani = {id_desde_ruta(ruta) for ruta in df_ani["query"]}
    refs_desconocidas = sorted(refs_en_ani - set(df_referencias["id_referencia"]))
    muestras_desconocidas = sorted(muestras_en_ani - set(ids_muestras))
    problemas = []
    if refs_desconocidas:
        problemas.append(f"Referencias que no están en referencias.csv: {refs_desconocidas}")
    if muestras_desconocidas:
        problemas.append(f"Muestras que no están en los metadatos: {muestras_desconocidas}")
    if problemas:
        raise ValueError("\n".join(problemas))