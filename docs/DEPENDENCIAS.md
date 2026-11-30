# Dependencias de IFPH

## 1. Requisitos de Python

IFPH utiliza Python 3.10 o superior.

Las dependencias de Python se encuentran registradas en `requirements.txt`:

- Biopython 1.88
- Pytest 9.2.0

Para instalarlas, ejecutar desde la raíz del proyecto:

```bashx
python -m pip install -r requirements.txt
```

## 2. Herramientas externas

El módulo de control de calidad utiliza las siguientes herramientas:

| Herramienta | Función |
|---|---|
| FastQC 0.11.9 | Evaluación de la calidad de las lecturas de secuenciación. |
| fastp 0.20.1 | Filtrado, limpieza y procesamiento de lecturas FASTQ. |

Estas herramientas deben estar instaladas en el sistema operativo y disponibles desde la terminal mediante la variable PATH.

## 3. Comprobación de instalación

Ejecutar:

```bash
fastqc --version
fastp --version
```

Las versiones utilizadas durante el desarrollo fueron:

- FastQC v0.11.9
- fastp 0.20.1

## 4. Pruebas automatizadas

Para ejecutar las pruebas del módulo de control de calidad:

```bash
python -m pytest tests/test_quality_control.py -v
```

Las pruebas incluyen datos biológicos reales de acceso público, además de casos complementarios para validar el comportamiento ante archivos inválidos y situaciones de error.
