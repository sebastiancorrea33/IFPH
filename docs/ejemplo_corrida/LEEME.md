# Corrida de ejemplo

Esta carpeta es **un ejemplo del formato** de los archivos que IFPH entrega a SolanaScan.
No contiene resultados científicos: sirve para probar que la lectura de los archivos funciona.

## Qué es real y qué es inventado

| Archivo | Origen | Notas |
|---|---|---|
| `ani.tsv` | **REAL** | Salida de fastANI 1.34 ejecutada por la función `identificar`. Compara el genoma de *Pseudomonas syringae* pv. *tomato* DC3000 contra sí mismo, por eso el ANI es 100. Es una comprobación de que el flujo funciona, no un hallazgo |
| `referencias.csv` | Escrito a mano | Las especies salen de los nombres que NCBI da a los tres genomas de prueba |
| `blast.tsv` | **INVENTADO** | Solo el formato es real: 8 columnas, sin encabezado. Los valores no vienen de ningún BLAST |
| `virulencia.tsv` | **INVENTADO** | Solo el formato es real. Los genes no se han buscado en ninguna base de datos |
| `arbol.nwk` | **INVENTADO** | Las longitudes de rama y el apoyo no vienen de ningún análisis |
| `controles.csv` | **INVENTADO** | Valores esperados de ejemplo |
| `metadatos.csv` | **INVENTADO** | Fecha y municipio son de relleno |

## De dónde salen los códigos de referencia

| Código | Acceso de NCBI | Organismo según NCBI |
|---|---|---|
| `REF_Pst_01` | GCF_000007805.1 | *Pseudomonas syringae* pv. *tomato* str. DC3000 |
| `REF_Pad_01` | GCF_004124255.1 | *Candidatus* Pseudomonas adelgestsugas |
| `REF_Xal_01` | GCF_009931595.1 | *Xanthomonas albilineans* |

La muestra `M01` es el mismo genoma que `REF_Pst_01` (GCF_000007805.1).
Los códigos cortos son provisionales: no se conoce la regla definitiva de nombres.

## Decisiones pendientes con SolanaScan

- Si `virulencia.tsv` lleva encabezado (aquí se supone que sí).
- Cómo se escribe un valor ausente en `pct_identidad` (aquí, celda vacía). Los sistemas de secreción no dan porcentaje de identidad.
- Cómo se escribe el patovar: `pv. tomato` o `tomato`.
- Que `ani.tsv` trae rutas de archivo (`genomas/M01.fasta`) y no solo identificadores.
- Una sola muestra por corrida: si hay varias, la segunda pisaría `ani.tsv`.

## Cómo se comprueba

Desde la carpeta del proyecto, con el ambiente `ifph` activo:

    python -m pytest tests/test_ejemplo_corrida.py
