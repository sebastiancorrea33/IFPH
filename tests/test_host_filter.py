import pytest

from modules.host_filter import (
    verificar_herramientas,
    obtener_versiones,
    validar_referencia,
    validar_lecturas,
    _validar_threads
)


def test_verificar_herramientas():
    herramientas = verificar_herramientas()

    assert "bowtie2" in herramientas
    assert "minimap2" in herramientas
    assert "samtools" in herramientas


def test_obtener_versiones():
    versiones = obtener_versiones()

    assert "bowtie2" in versiones
    assert "minimap2" in versiones
    assert "samtools" in versiones


def test_validar_referencia_real():
    resumen = validar_referencia(
        "references/ICMP11292_reference/ncbi_dataset/data/"
        "GCF_001467365.2/GCF_001467365.2_PsICMP11292_genomic.fna"
    )

    assert resumen["formato"].upper() == "FASTA"
    assert resumen["numero_secuencias"] > 0


def test_validar_lecturas_reales():
    resumen = validar_lecturas("tests/data/SRR5196181_1.fastq")

    assert resumen["formato"].upper() == "FASTQ"
    assert resumen["numero_secuencias"] > 0


def test_threads_validos():
    _validar_threads(2)


@pytest.mark.parametrize("threads", [0, -1])
def test_threads_invalidos(threads):
    with pytest.raises(ValueError):
        _validar_threads(threads)


def test_threads_tipo_invalido():
    with pytest.raises(TypeError):
        _validar_threads("2")