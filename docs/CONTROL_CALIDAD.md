# Módulo de control de calidad – IFPH

## 1. Objetivo

El módulo de control de calidad permite verificar, evaluar y preprocesar lecturas de secuenciación de ADN en formato FASTQ, tanto individuales como pareadas (*paired-end*).

Para ello integra dos herramientas bioinformáticas externas:

- **FastQC:** evaluación de la calidad de las lecturas antes y después del procesamiento.
- **fastp:** filtrado y preprocesamiento de las lecturas, incluyendo recorte terminal, control de calidad y detección de adaptadores para datos paired-end.

## 2. Funcionalidades implementadas

El módulo `modules/quality_control.py` incorpora las siguientes funciones:

- Verificación de la disponibilidad de FastQC y fastp.
- Consulta de las versiones de las herramientas.
- Lectura de archivos FASTQ normales y comprimidos mediante gzip.
- Validación de la integridad y legibilidad de archivos FASTQ.
- Comprobación de la sincronización entre lecturas R1 y R2.
- Evaluación inicial mediante FastQC.
- Filtrado y preprocesamiento mediante fastp.
- Validación de los archivos procesados.
- Evaluación final mediante FastQC.
- Validación de las estadísticas generadas por fastp.
- Generación de un resumen de resultados en formato JSON.

## 3. Parámetros de procesamiento

El flujo permite configurar:

| Parámetro | Valor predeterminado | Descripción |
|---|---:|---|
| `threads` | 2 | Número de hilos de procesamiento |
| `calidad_minima` | 20 | Calidad mínima de las bases |
| `longitud_minima` | 50 | Longitud mínima de las lecturas |
| `sobrescribir` | False | Permite reemplazar resultados anteriores |

También se implementan validaciones para evitar parámetros incorrectos y proteger los archivos FASTQ originales.

## 4. Validación con datos biológicos reales

Para evaluar el funcionamiento del módulo se utilizaron lecturas paired-end de acceso público, correspondientes al identificador de secuenciación **SRR5196181**, asociado a *Pseudomonas syringae* pv. *actinidiae*.

Se trabajó con un subconjunto de 10.000 pares de lecturas.

### 4.1. Resultados del procesamiento

| Indicador | Resultado |
|---|---:|
| Pares iniciales | 10.000 |
| Pares finales | 8.490 |
| Pares descartados | 1.510 |
| Retención | 84,9 % |
| Validación paired-end | PASS |

### 4.2. Evaluación de calidad

La evaluación inicial mediante FastQC identificó advertencias en diferentes indicadores de calidad, particularmente en el contenido por posición de las bases y la distribución de GC. El archivo R2 también presentó un resultado desfavorable en calidad por posición.

Después del procesamiento con fastp, ambos archivos presentaron resultados PASS en calidad por posición.

Se mantuvieron algunas advertencias en indicadores como contenido de bases, GC y distribución de longitudes. Por tanto, el procesamiento mejoró determinados indicadores, pero no implica que todas las características de las lecturas sean perfectas.

### 4.3. Resultados de calidad por Phred

| Indicador | R1 inicial | R2 inicial | R1 final | R2 final |
|---|---:|---:|---:|---:|
| Q20 (%) | 89,76 | 80,78 | 93,22 | 87,36 |
| Q30 (%) | 84,66 | 72,48 | 89,45 | 80,90 |

Los resultados muestran una mejora en los porcentajes de bases con calidad Q20 y Q30 para ambas lecturas.

## 5. Pruebas automatizadas

El módulo cuenta con una suite de pruebas implementada mediante pytest.

Se verificaron, entre otros aspectos:

- Existencia y lectura de datos biológicos reales.
- Validación de archivos FASTQ.
- Sincronización de lecturas pareadas.
- Manejo de archivos comprimidos.
- Detección de archivos vacíos o malformados.
- Validación de parámetros.
- Protección de archivos originales.
- Disponibilidad de herramientas externas.
- Ejecución del flujo completo con datos reales.
- Validación de la estructura y consistencia del reporte JSON de fastp.

**Resultado de ejecución: 39 pruebas superadas.**

## 6. Archivos generados

El procesamiento produce una estructura de resultados por muestra que incluye:

- `fastqc_before/`: reportes de calidad inicial.
- `fastqc_after/`: reportes de calidad posterior al procesamiento.
- `fastp/`: reportes HTML y JSON de fastp.
- `trimmed/`: lecturas FASTQ procesadas.
- `quality_control_summary.json`: resumen general del procesamiento.

## 7. Estado del módulo

El módulo de control de calidad se encuentra implementado y validado mediante pruebas automatizadas y un flujo de integración con datos biológicos reales.

Su salida proporciona las lecturas preprocesadas y los reportes necesarios para continuar con las siguientes etapas del flujo bioinformático de IFPH.