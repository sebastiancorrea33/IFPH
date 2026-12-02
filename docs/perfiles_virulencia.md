# Perfiles de genes de virulencia (calculados con PHI-base)

Generado por `scripts/calcular_perfiles.py` (decisión D46 de la bitácora; el script, los genomas de `datos/perfiles/` y la bitácora están en el repositorio del curso (`sciencegalliart/solanascan`)). No editar a mano.

- Base: PHI-base 4.19, solo *Pseudomonas* y *Xanthomonas*; búsqueda DIAMOND blastx (identidad ≥ 40 %, cobertura ≥ 70 %) y luego cobertura ≥ 80 % (el filtro de SolanaScan).
- Genomas: `datos/perfiles/genomas_entrenamiento.csv` (37 genomas de NCBI).
- Regla: el gen está en ≥ 80% de los genomas del grupo y en ≤ 20% de los genomas para comparar (otros patovares de la misma especie; o, si la fila no tiene patovar, otras especies del mismo género). Hasta 8 genes, los de mayor diferencia. Si no sale ninguno, regla de respaldo: comparar solo con los otros patovares de la misma especie que están en hospedantes.csv.
- Los nombres son los de PHI-base en minúsculas; SolanaScan los compara con los alias de cada gen.
- Limitación: pocos genomas por grupo y etiquetas de NCBI/BioSample sin verificar con literatura.

### Xanthomonas euvesicatoria pv. euvesicatoria

Genomas del grupo: 5. Genomas para comparar: 5.

| Gen (PHI-base) | En el grupo | En los de comparar | Entra |
| --- | --- | --- | --- |
| avrrxo1 | 100% | 0% | sí |
| pgla | 100% | 0% | sí |
| wxcb | 100% | 0% | sí |
| xopo | 100% | 0% | sí |
| avrrxv | 100% | 20% | sí |
| xopak | 100% | 20% | sí |
| xope2 | 100% | 20% | sí |
| xopj | 100% | 20% | sí |
| xrp2 | 100% | 20% | no |

### Xanthomonas euvesicatoria pv. perforans

Genomas del grupo: 2. Genomas para comparar: 5. **Regla de respaldo:** con todos los demás patovares no salió ningún gen; se comparó solo con los patovares de la misma especie que están en hospedantes.csv.

| Gen (PHI-base) | En el grupo | En los de comparar | Entra |
| --- | --- | --- | --- |
| amya | 100% | 0% | sí |
| eadm | 100% | 0% | sí |
| gigx7 | 100% | 0% | sí |
| hrpe3 | 100% | 0% | sí |
| pmt | 100% | 0% | sí |
| stos | 100% | 20% | sí |

### Xanthomonas vesicatoria

Genomas del grupo: 5. Genomas para comparar: 18.

| Gen (PHI-base) | En el grupo | En los de comparar | Entra |
| --- | --- | --- | --- |
| cbsa | 100% | 6% | sí |
| hopg1 | 100% | 6% | sí |
| prop | 100% | 11% | sí |
| rcsa | 100% | 17% | sí |
| xoc_4190 | 80% | 6% | sí |

### Xanthomonas hortorum pv. gardneri

Genomas del grupo: 5. Genomas para comparar: 3.

| Gen (PHI-base) | En el grupo | En los de comparar | Entra |
| --- | --- | --- | --- |
| avra | 100% | 0% | sí |
| avrrpm1 | 100% | 0% | sí |
| fha1 | 100% | 0% | sí |
| xopj | 100% | 0% | sí |
| xrp2 | 100% | 0% | sí |

### Pseudomonas syringae pv. tomato

Genomas del grupo: 5. Genomas para comparar: 4.

| Gen (PHI-base) | En el grupo | En los de comparar | Entra |
| --- | --- | --- | --- |
| cor | 100% | 0% | sí |
| hopab2 | 100% | 0% | sí |
| hopo1-1 | 100% | 0% | sí |
| hopo1-3 | 100% | 0% | sí |
| hops1 | 100% | 0% | sí |
| hopt1-2 | 100% | 0% | sí |
| pxo_rs02690 | 100% | 0% | sí |
| raxr | 100% | 0% | sí |
| cel | 100% | 0% | no |
| avra | 80% | 0% | no |
| avrrps4 | 80% | 0% | no |

### Pseudomonas cichorii

Genomas del grupo: 5. Genomas para comparar: 9.

| Gen (PHI-base) | En el grupo | En los de comparar | Entra |
| --- | --- | --- | --- |
| ccon2 | 100% | 0% | sí |
| fiua | 100% | 0% | sí |
| kdpe | 100% | 0% | sí |
| pa14_66100 | 100% | 0% | sí |
| pa4429 | 100% | 0% | sí |
| pa4430 | 100% | 0% | sí |
| pa4431 | 100% | 0% | sí |
| phor | 100% | 0% | sí |
| xc_2466 | 100% | 0% | no |
| pa2077 | 80% | 0% | no |
| rfbc | 80% | 0% | no |
| cifb | 80% | 11% | no |

