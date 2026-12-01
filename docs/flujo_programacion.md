# Flujo del trabajo de programación

Versión completa y editable: https://claude.ai/artifact/59M24QwcFaVsUonwXAoE3d

El programa toma los archivos de una corrida y los pasa por 10 etapas. Las etapas 5, 6 y 7 son
independientes y se juntan en la 8, donde se decide la especie.

```
Entradas (contrato de datos)
   │
   ▼
1-2. Carga y validación ──► (archivo inválido: mensaje y se detiene)
   │
   ▼
3. Limpieza y normalización (regex, sinónimos, filtros BLAST)
   │
   ▼
4. Control de la corrida ──► (control fallido: sigue, con aviso en el reporte)
   │
   ├──────────────┬──────────────┐
   ▼              ▼              ▼
5. ANI      6. Genes BLAST   7. Filogenia
   └──────────────┴──────────────┘
                  ▼
        8. Nivel de confianza
                  ▼
        9. Virulencia y patovar
                  ▼
        10. Cruce con hospedantes y reporte
                  ▼
   reporte.html · reporte.json · figuras · resumen_corrida.csv
```

| Etapa | Módulo | Qué hace |
| --- | --- | --- |
| 1-2 | `carga.py` | Lee los archivos y revisa columnas, rangos e ID |
| 3 | `limpieza.py` | Limpia nombres con regex, separa patovar, traduce sinónimos, filtra BLAST |
| 4 | `controles.py` | Comprueba que las cepas control den lo esperado |
| 5 | `identificacion.py` | Mejor referencia por ANI y margen frente a la siguiente especie |
| 6 | `identificacion.py` | Mejor resultado BLAST por gen y cuántos genes coinciden |
| 7 | `filogenia.py` | Vecino más cercano en el árbol y su bootstrap |
| 8 | `identificacion.py` | Combina las tres evidencias en un nivel de confianza |
| 9 | `virulencia.py` | Matriz de genes y patovar probable por índice de Jaccard |
| 10 | `reporte.py` | Une todo con `hospedantes.csv` y genera el reporte |

## Regla del nivel de confianza (propuesta)

El ANI pesa más porque compara el genoma completo.

| Nivel | Regla |
| --- | --- |
| Alta | ANI ≥ 95 % con la especie, los genes marcadores coinciden y el vecino del árbol es de la misma especie |
| Media | ANI ≥ 95 % pero un gen o el árbol discrepan; o no hay ANI y la mayoría de genes coincide con el árbol |
| Baja | ANI bajo el umbral, evidencias que apuntan a especies distintas, o una sola evidencia disponible |

## Índice de Jaccard

Mide qué tanto se parecen dos conjuntos de genes:

```
Jaccard(A, B) = |A ∩ B| / |A ∪ B|
```

Ejemplo: muestra = {hrpG, hrpX, avrBs2} y perfil = {hrpG, hrpX, avrBs2, xopQ} → 3 / 4 = 0.75.
