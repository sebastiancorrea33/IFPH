# Corridas con errores a propósito

Cada carpeta es la corrida real de 22 muestras (`datos/entrada/corrida_22_muestras/`) con **un** error.
El archivo `ERROR.txt` de cada carpeta dice cuál. Se crean (o se vuelven a crear) con:

    python scripts/crear_corridas_con_error.py

(El script está en el repositorio del curso (`sciencegalliart/solanascan`); las 7 carpetas ya vienen hechas.)

Para probar una:

    python solanascan.py --entrada datos/entrada/errores/2_archivo_vacio --salida resultados/errores/2_archivo_vacio
    python solanascan.py --entrada datos/entrada/errores/2_archivo_vacio --salida resultados/errores/2_archivo_vacio --estricto

También se pueden subir a la app (`streamlit run app.py` → "Subir la carpeta de una corrida").

## Qué sale (comprobado el 2026-12-01 corriendo `solanascan.py` con cada carpeta)

| Carpeta | Error | Modo tolerante (aviso) | Estado de la corrida | Qué cambia frente a la corrida buena | Modo estricto |
| --- | --- | --- | --- | --- | --- |
| `1_falta_archivo` | falta `controles.csv` | "falta este archivo" | no evaluada | nada; CTRL_POS y CTRL_NEG salen como muestras | se detiene (código 1) |
| `2_archivo_vacio` | `virulencia.tsv` vacío | "el archivo está vacío" | válida | ninguna muestra tiene patovar (13 cambios) | se detiene (código 1) |
| `3_columnas_faltantes` | `blast.tsv` con 5 columnas | "se esperaban 8 columnas y se encontraron 5" | válida | las 18 muestras con especie bajan de alta a media (falta una evidencia) | se detiene (código 1) |
| `4_ani_fuera_de_rango` | ANI = 150.2 en la fila 1 | "se descartó la fila 1" | válida | M01 pierde su mejor referencia (REF_Pst_01); la siguiente es *P. viridiflava* con 84 %, así que el ANI ya no apoya la especie y M01 queda **sin especie, confianza baja** | se detiene (código 1) |
| `5_id_inconsistente` | `M-01` en metadatos y plataforma "Ilumina" | "la muestra M-01 no aparece en los otros archivos; se ignoró" | válida | nada en la identificación; M01 sale sin datos de origen | se detiene (código 1) |
| `6_solo_advertencia` | plataforma "Ilumina" | "plataforma no reconocida" | válida | nada | sigue, con advertencia (código 0) |
| `7_control_fallido` | se espera *X. vesicatoria* en CTRL_POS | — | **no confiable** | nada en las muestras; cada reporte lleva la advertencia | sigue (código 0): el control fallido no es un error de formato |

Diferencia con los datos simulados (R21 de la bitácora del repositorio del curso): en el caso 4, con los datos simulados M01 seguía igual porque tenía otra
referencia de su especie con 98,71 %. Con los datos reales solo hay una referencia de *P. syringae*, así que perder esa fila deja a M01 sin especie.
