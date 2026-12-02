# Resultados esperados con los datos de prueba

Los datos de `datos/entrada/corrida_prueba/` son **simulados**: los diseñamos para que cada muestra
pruebe un camino distinto del programa. Los ID de secuencia (`SIM_...`) y de cepa no existen en NCBI,
y los perfiles de genes son ilustrativos. No sirven como referencia biológica.

Cuando el programa esté terminado, su salida debe coincidir con esta tabla.

| Muestra | Especie por ANI | Genes marcadores | Vecino en el árbol | Confianza esperada | Patovar esperado | Qué pone a prueba |
| --- | --- | --- | --- | --- | --- | --- |
| M01 | *X. euvesicatoria* (98.94 %) | 3 de 3 (rpoD dice *X. perforans*, sinónimo) | REF_Xeu_02, bootstrap 100 | Alta | perforans (Jaccard 1.0) | Sinónimos y limpieza de nombres con regex |
| M02 | *P. syringae* (99.12 %) | 3 de 3 | REF_Pst_01, bootstrap 100 | Alta | tomato (Jaccard 1.0) | Caso limpio de *Pseudomonas* |
| M03 | *X. vesicatoria* (96.05 %) | 2 de 3 (rpoB apunta a *X. euvesicatoria*) | REF_Xve_01, bootstrap 95 | Media | sin patovar; perfil de la especie con Jaccard 0.8 (4 de 5 genes) | Discrepancia entre evidencias y un gen de virulencia con baja cobertura (Xoc_4190, 42 %) que se descarta |
| M04 | *P. fluorescens* (91.30 %, bajo el umbral) | Ninguno coincide: cada gen apunta a una especie distinta | REF_Pfl_01, bootstrap 62 (bajo) | Baja | no determinado (mejor Jaccard 0.5: 4 de los 8 genes del perfil de *P. cichorii*, bajo el mínimo de 0.6) | Umbral de ANI, especie que no está en la base de conocimiento, hospedante (papa) no registrado |
| CTRL_POS | *X. euvesicatoria* (99.60 %) | 3 de 3 | REF_Xeu_01, bootstrap 100 (98 en el par; desde D47 cuenta el clado de toda la especie) | Control positivo correcto | euvesicatoria | Control positivo |
| CTRL_NEG | sin resultados de ANI | un solo resultado, *Bacillus*, que no pasa los filtros | no está en el árbol | Control negativo correcto | — | Control negativo y muestras ausentes en algunos archivos |

Estado esperado de la corrida: **válida** (los dos controles dan lo esperado).

Detalles útiles para comprobar a mano:

- Genes de virulencia simulados (desde el 2026-12-01, D56): son genes reales de PHI-base, los de los perfiles de
  `datos/referencia/hospedantes.csv`. M01 trae los 6 de pv. *perforans*, M02 los 8 de pv. *tomato*, M03 4 de los 5 de
  *X. vesicatoria* (más Xoc_4190 con 42 % de cobertura, que se descarta), M04 4 de los 8 de *P. cichorii* y CTRL_POS los 8 de
  pv. *euvesicatoria*.

- Margen de ANI de M01 entre la mejor especie y la siguiente especie distinta: 98.94 − 88.10 = 10.84 puntos.
  REF_Xeu_01 y REF_Xeu_02 son la misma especie (distinto patovar): el ANI no separa patovares.
- En BLAST, M04 tiene un resultado con 82.15 % de identidad y 40 % de cobertura que debe quedar filtrado.
