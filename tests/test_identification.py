import pytest

from modules.identification import cargar_referencias


def escribir_csv(tmp_path, texto):
    ruta = tmp_path / "referencias.csv"
    ruta.write_text(texto, encoding="utf-8")
    return ruta


def test_carga_referencias_validas(tmp_path):
    ruta = escribir_csv(
        tmp_path,
        "id_referencia,especie,patovar\n"
        "REF_Xeu_02,Xanthomonas euvesicatoria,\n"
        "REF_Pst_01,Pseudomonas syringae,pv. tomato\n",
    )
    df = cargar_referencias(ruta)
    assert df.shape == (2, 3)
    assert df.loc[0, "id_referencia"] == "REF_Xeu_02"


def test_patovar_vacio_es_valido(tmp_path):
    ruta = escribir_csv(
        tmp_path,
        "id_referencia,especie,patovar\nREF_Xeu_02,Xanthomonas euvesicatoria,\n",
    )
    df = cargar_referencias(ruta)
    assert df["patovar"].isna().iloc[0]


def test_falta_una_columna(tmp_path):
    ruta = escribir_csv(tmp_path, "id_referencia,especie\nREF_Xeu_02,Xanthomonas euvesicatoria\n")
    with pytest.raises(ValueError):
        cargar_referencias(ruta)


def test_ids_repetidos(tmp_path):
    ruta = escribir_csv(
        tmp_path,
        "id_referencia,especie,patovar\n"
        "REF_Xeu_02,Xanthomonas euvesicatoria,\n"
        "REF_Xeu_02,Xanthomonas vesicatoria,\n",
    )
    with pytest.raises(ValueError):
        cargar_referencias(ruta)