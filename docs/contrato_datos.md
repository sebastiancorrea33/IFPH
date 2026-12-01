# Contrato de datos

Este es el acuerdo entre bioinformática (Sebastián y Valentina) y programación sobre **qué archivos
llegan, con qué nombre y con qué columnas**. Si algo de aquí cambia, se actualiza este documento y
`config.py` al mismo tiempo.

Estado: **propuesta**. Pendiente de confirmar con bioinformática (ver lista al final).

## Archivos de una corrida

Van todos juntos en una carpeta, por ejemplo `datos/entrada/corrida_prueba/`.

| Archivo | Formato | Lo genera | Columnas |
| --- | --- | --- | --- |
| `arbol.nwk` | Newick | Bioinformática (p. ej. IQ-TREE) | Hojas = ID de muestra o de referencia; bootstrap en nodos internos |
| `ani.tsv` | TSV **sin encabezado** (fastANI) | Bioinformática | `query`, `referencia`, `ani`, `fragmentos_mapeados`, `fragmentos_totales` |
| `blast.tsv` | TSV **sin encabezado** (BLAST `-outfmt "6 qseqid sseqid pident length qcovs evalue bitscore sscinames"`) | Bioinformática | `qseqid` (formato `MUESTRA\|gen`), `sseqid`, `pident`, `length`, `qcovs`, `evalue`, `bitscore`, `sscinames` |
| `virulencia.tsv` | TSV con encabezado | Bioinformática | `muestra`, `gen`, `pct_identidad`, `pct_cobertura`, `producto`, `base_datos` |
| `referencias.csv` | CSV | Bioinformática | `id_referencia`, `especie`, `patovar` |
| `controles.csv` | CSV | Laboratorio | `id_control`, `tipo` (positivo/negativo), `especie_esperada`, `patovar_esperado` |
| `metadatos.csv` | CSV | Laboratorio | `id_muestra`, `plataforma`, `fecha`, `hospedante_origen`, `municipio` |

Y fuera de la corrida, mantenida por nosotros:

| Archivo | Columnas |
| --- | --- |
| `datos/referencia/hospedantes.csv` | `especie`, `patovar`, `sinonimos`, `enfermedad`, `hospedantes`, `sintomas`, `manejo`, `genes_esperados`, `foto`, `licencia_foto`, `fuente` |

Notas acordadas con IFPH (2026-11-30):
- En `virulencia.tsv`, `pct_identidad` puede ir **vacío** (los sistemas de secreción no dan identidad). `pct_cobertura` es obligatoria.
- El patovar (`referencias.csv` → `patovar`, `controles.csv` → `patovar_esperado`) puede escribirse `pv. tomato` o `tomato`.
  SolanaScan quita el `pv.`.
- Una corrida puede traer **varias muestras** en los mismos archivos (las filas se juntan).
- Los controles CTRL_POS y CTRL_NEG deben aparecer en `ani.tsv`, `blast.tsv` y el árbol, como una muestra más.

Cómo los genera `ifph.py` en la rama `ifph` (integración del 2026-11-30):

| Archivo | Herramienta | Nota |
| --- | --- | --- |
| `ani.tsv` | fastANI 1.34 (`--ql`, todas las muestras a la vez) | rutas `genomas/M01.fasta` y `referencias/REF_xxx.fasta` |
| `blast.tsv` | blastn | genes de la muestra (`M01\|gyrB`) contra los mismos genes de las 14 referencias (`REF_Pst_01\|gyrB`). `sscinames` se llena con `referencias.csv`, porque blastn sin base de datos de NCBI no sabe el nombre |
| `arbol.nwk` | MAFFT + IQ-TREE (MLSA de gyrB, rpoD, rpoB), o GToTree + IQ-TREE | hojas = ID; apoyo = ultrafast bootstrap |
| `virulencia.tsv` | DIAMOND blastx + PHI-base 4.19 (solo *Pseudomonas* y *Xanthomonas*) | nombres de gen de PHI-base (`Hopab2__Avrptob`); SolanaScan los compara sin mayúsculas y con alias |
| `referencias.csv` | copia de `docs/referencias_solanaceas.csv` | solo las referencias usadas |
| `metadatos.csv` | sale de `muestras.csv` | sin los controles |
| `controles.csv` | copia del que se pasa con `--controles` | |

En `hospedantes.csv`, las listas (sinónimos, hospedantes, manejo, genes) se separan con `;`.

## Por qué existe `referencias.csv`

fastANI solo devuelve rutas de archivos (`referencias/REF_Xeu_01.fasta`), no nombres de especie.
Sin una tabla que diga "REF_Xeu_01 = *Xanthomonas euvesicatoria* pv. euvesicatoria", el programa
no puede saber qué especie es la mejor coincidencia. La misma tabla sirve para las hojas del árbol.

## Reglas

1. **Un mismo ID en todo.** `M01` se escribe igual en el Newick, en las rutas de ANI, en `qseqid`,
   en `virulencia.tsv` y en `metadatos.csv`.
2. **Columnas fijas.** El programa solo lee las columnas acordadas.
3. **Una carpeta por corrida.**
4. **Los datos reales no se suben a GitHub** (`datos/entrada/real/` está en `.gitignore`).

## Pendiente de confirmar con bioinformática

- [ ] Nombre de las hojas en el Newick y si IQ-TREE entrega bootstrap.
- [ ] Genes marcadores (propuesta: *gyrB*, *rpoD*, *rpoB*) y los campos exactos de `-outfmt`.
- [ ] Herramienta y base de datos de virulencia, y su formato de salida.
- [ ] Umbrales definitivos (ANI, identidad, cobertura, e-value).
- [ ] Contenido real de `controles.csv`.
- [x] Si una corrida trae una muestra o varias (varias; 2026-11-30).
- [ ] Que generen `referencias.csv` y `metadatos.csv`.
