# Casos de error

Archivos con errores a propósito para probar la validación (Paso 3 del PLAN.md).
Para usarlos, se copia la carpeta `corrida_prueba` y se reemplaza el archivo correcto por uno de estos.

Desde el 2026-11-28 el programa tiene **dos modos** (decisión D37 de la bitácora del repositorio del curso):

- **Tolerante** (el normal, y el único de la app web): sigue con la información disponible y lo avisa en un
  recuadro "Reporte con datos incompletos". Un archivo que no sirve queda como evidencia "sin datos";
  una fila con un valor imposible se descarta.
- **Estricto** (`python solanascan.py --estricto`): se detiene ante cualquier error, como al principio.

| Archivo | Error que contiene | Modo estricto | Modo tolerante |
| --- | --- | --- | --- |
| `ani_valor_invalido.tsv` | Un ANI de 150.20 (debe estar entre 0 y 100) | Se detiene con un mensaje que dice el archivo, la fila y el valor | Descarta esa fila y avisa |
| `blast_columnas_faltantes.tsv` | Solo 5 de las 8 columnas acordadas | Se detiene e indica cuántas columnas esperaba y cuántas encontró | Sigue sin genes marcadores; la confianza baja (M01 y M02 quedan en "media") |
| `virulencia_vacio.tsv` | Archivo vacío | Se detiene con "el archivo está vacío" | Sigue sin patovar; al control positivo no se le pide el patovar |
| `metadatos_id_inconsistente.csv` | `M-01` en vez de `M01` y `Ilumina` en vez de `Illumina` | Error: la muestra M-01 no aparece en los otros archivos. Advertencia: plataforma no reconocida | Ignora la fila de M-01; M01 sale sin datos de origen. Advierte la plataforma |

Las pruebas automáticas están en `pruebas/test_carga.py` (modo estricto) y `pruebas/test_tolerante.py` (modo tolerante).
