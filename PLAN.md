# PLAN.md — Hoja de ruta paso a paso

Cada paso es una sesión de trabajo corta. Al terminar un paso: probar, marcar la casilla `[x]`
y hacer commit. Claude Code debe seguir este orden y no adelantarse.

Formato de cada paso: **objetivo**, temas del curso, entregable y cómo saber que quedó listo.

---

## Fase A — Preparación

- [x] **Paso 0. Entorno listo** (se hace con `docs/GUIA_INICIO.md`, antes de abrir Claude Code)
  - Ubuntu (WSL), Python con `.venv`, git, repositorio en GitHub y Claude Code instalados.
  - Listo cuando: `python solanascan.py` imprime las rutas y el repositorio aparece en GitHub.

- [x] **Paso 1. Conocer los datos**
  - Objetivo: abrir cada archivo de `corrida_prueba` en un notebook y entender qué contiene.
  - Curso: módulo 1 (archivos y rutas), módulo 3 (CSV, TSV, Newick, pandas: `head`, `shape`, `dtypes`).
  - Entregable: `notebooks/01_exploracion.ipynb` con una celda por archivo y una nota de qué significa cada columna.
  - Listo cuando: puedo explicar con mis palabras qué es el ANI, qué es un resultado BLAST y qué es un patovar.
  - Commit sugerido: `Exploración inicial de los datos de prueba`

## Fase B — Leer y limpiar

- [x] **Paso 2. Cargar una corrida** (`src/carga.py` → `cargar_corrida`)
  - Objetivo: una función que lea los 7 archivos y devuelva un diccionario de DataFrames + el árbol.
  - Curso: módulo 2 (funciones, diccionarios, ciclos `for`), módulo 3 (`pd.read_csv` con `sep` y `names`).
  - Listo cuando: `cargar_corrida(config.CARPETA_ENTRADA)` devuelve 7 elementos sin errores.
  - Commit sugerido: `Carga de archivos de una corrida`

- [x] **Paso 3. Validar** (`src/carga.py` → `validar_corrida`, primeras pruebas con `pytest`)
  - Objetivo: detectar archivos vacíos, columnas faltantes, valores fuera de rango e ID inconsistentes.
  - Curso: módulo 2 (condicionales, conjuntos, `try/except`, excepciones propias).
  - Entregable: `pruebas/test_carga.py` que use los archivos de `pruebas/casos_error/`.
  - Listo cuando: cada caso de error da el mensaje descrito en `pruebas/casos_error/README.md`.
  - Commit sugerido: `Validación del contrato de datos`

- [x] **Paso 4. Limpiar y normalizar** (`src/limpieza.py`)
  - Objetivo: limpiar nombres con expresiones regulares, separar el patovar, traducir sinónimos y filtrar BLAST.
  - Curso: módulo 3 (expresiones regulares, filtrado, `dropna`, `drop_duplicates`).
  - Listo cuando: `"Xanthomonas perforans str. SIM-91"` se convierte en *X. euvesicatoria* pv. perforans,
    y el resultado de M04 con 40 % de cobertura queda filtrado.
  - Commit sugerido: `Normalización de nombres y filtros de BLAST`

## Fase C — Identificar

- [x] **Paso 5. Especie por ANI** (`src/identificacion.py` → `especie_por_ani`)
  - Objetivo: mejor referencia por muestra, margen frente a la siguiente especie y comparación con el umbral.
  - Curso: módulo 3 (`groupby`, `idxmax`, `merge` con `referencias.csv`), regex para sacar el ID de la ruta.
  - Listo cuando: los valores coinciden con la columna "Especie por ANI" de `RESULTADOS_ESPERADOS.md`.
  - Commit sugerido: `Identificación por ANI`

- [x] **Paso 6. Especie por genes marcadores** (`especie_por_genes`)
  - Objetivo: mejor resultado BLAST por gen y conteo de coincidencias.
  - Curso: módulo 2 (`split`, comprensiones de listas, `Counter`), módulo 3 (`sort_values`, `groupby`).
  - Listo cuando: M01 da 3 de 3, M03 da 2 de 3 y en M04 cada gen apunta a una especie distinta.
  - Commit sugerido: `Identificación por genes marcadores`

- [x] **Paso 7. Filogenia** (`src/filogenia.py`)
  - Objetivo: vecino más cercano de cada muestra, soporte bootstrap y figura del árbol con la muestra resaltada.
  - Curso: módulo 3 (Matplotlib), módulo 7 (Biopython: `Bio.Phylo`).
  - Listo cuando: los vecinos coinciden con la tabla esperada y se genera `resultados/arbol_M01.png`.
  - Commit sugerido: `Análisis del árbol filogenético`

- [x] **Paso 8. Nivel de confianza** (`nivel_de_confianza`)
  - Objetivo: combinar las tres evidencias con la regla de `docs/flujo_programacion.md`.
  - Curso: módulo 2 (condicionales anidados, funciones con varios parámetros y retorno múltiple).
  - Listo cuando: M01 y M02 = alta, M03 = media, M04 = baja, cada una con su motivo en texto.
  - Commit sugerido: `Regla de nivel de confianza`

- [x] **Paso 9. Controles** (`src/controles.py`)
  - Objetivo: aplicar las mismas funciones a CTRL_POS y CTRL_NEG y decidir si la corrida es válida.
  - Curso: módulo 2 (reutilizar funciones).
  - Listo cuando: la corrida de prueba sale "válida"; si cambio la especie esperada de CTRL_POS, sale "no confiable".
  - Commit sugerido: `Evaluación de controles`

## Fase D — Interpretar

- [x] **Paso 10. Virulencia y patovar** (`src/virulencia.py`)
  - Objetivo: matriz presencia/ausencia, índice de Jaccard contra los perfiles de `hospedantes.csv`, mapa de calor.
  - Curso: módulo 3 (`pivot_table`, Seaborn), módulo 6 (medidas de similitud).
  - Listo cuando: M01 = perforans (1.0), M02 = tomato (1.0), M03 = 0.75 sin xopQ.
  - Commit sugerido: `Virulencia y patovar probable`

- [x] **Paso 11. Estadística de la corrida**
  - Objetivo: resumen descriptivo (media, mínimo, máximo de ANI e identidad), histograma del ANI con la línea del umbral.
  - Curso: módulo 4 (estadística descriptiva, distribuciones), módulo 3 (Matplotlib).
  - Listo cuando: se genera `resultados/resumen_corrida.csv` y `resultados/ani_vs_umbral.png`.
  - Commit sugerido: `Resumen estadístico de la corrida`

## Fase E — Reportar

- [x] **Paso 12. Reporte por muestra** (`src/reporte.py` + `plantillas/reporte.html`)
  - Objetivo: unir todo con `hospedantes.csv` y `metadatos.csv`, guardar `reporte.json` y `reporte.html`.
  - Curso: módulo 2 (diccionarios, escritura de archivos, JSON), módulo 3 (`merge`), Jinja2.
  - Listo cuando: abro `resultados/M01/reporte.html` en el navegador y se lee como un reporte formal.
  - Commit sugerido: `Generación de reportes HTML`

- [x] **Paso 13. Programa completo** (`solanascan.py`)
  - Objetivo: un solo comando que corra las etapas 1 a 10 en orden.
  - Curso: módulo 1 (terminal, argumentos), módulo 2 (organización y reutilización de código).
  - Listo cuando: `python solanascan.py` produce todos los reportes y coincide con `RESULTADOS_ESPERADOS.md`.
  - Commit sugerido: `Flujo completo de SolanaScan`

## Fase F — Publicar y conectar

- [x] **Paso 14. Interfaz web**
  - Objetivo: una página para subir la carpeta de una corrida y ver el reporte (Streamlit o PyScript; decidir aquí).
  - Curso: módulo 7 (GitHub, aplicaciones).
  - Commit sugerido: `Interfaz web`

- [ ] **Paso 15. Datos reales**
  - Objetivo: correr el programa con los archivos de bioinformática en `datos/entrada/real/` y ajustar lo que no cuadre.
  - Listo cuando: los reportes reales se generan sin errores y Sebastián y Valentina revisan los resultados.
  - Avance (2026-11-30): formato de IFPH ajustado (D38, D39) y rama `ifph` con el flujo completo, probado con 6 muestras públicas (R23).
    Falta la revisión de Sebastián y Valentina.

- [ ] **Paso 16. Documentación final**
  - Objetivo: `README.md` completo, capturas, instrucciones de uso y presentación para el profesor.
