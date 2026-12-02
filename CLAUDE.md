# CLAUDE.md — Contexto del proyecto SolanaScan

Claude Code lee este archivo al empezar cada sesión. Aquí está todo lo que necesitas saber
para ayudar en este proyecto.

## Quién soy y qué estamos haciendo

- Soy Santiago, estudiante de Ingeniería Biológica (Universidad Nacional de Colombia).
- Este es mi proyecto de semestre del curso **Fundamentos de programación para ciencias biológicas**.
  El temario está en `docs/contenido_curso.md`.
- Estoy aprendiendo a programar **desde cero**. Quiero entender cada línea, no solo tener el código.
- Trabajo con Valentina Mariño en la parte de programación. Sebastián Correa y Valentina hacen la
  parte bioinformática (proyecto IFPH), que nos entrega los archivos de entrada.

## El proyecto

**SolanaScan** recibe los resultados ya procesados de un análisis bioinformático de bacterias
*Pseudomonas* y *Xanthomonas* que afectan solanáceas (tomate, pimentón, ají, papa, tomate de árbol)
y genera un reporte por muestra: especie, nivel de confianza, patovar probable, hospedantes y
recomendaciones de manejo.

- **No** ensambla, no alinea y no corre BLAST: eso lo hace bioinformática antes.
- **No** diagnostica por imagen: las fotos son solo referencia visual.
- Flujo completo: `docs/flujo_programacion.md`.
- Archivos de entrada y sus columnas: `docs/contrato_datos.md`.
- Umbrales: `config.py`.

## Rama `ifph` (desde el 2026-11-30)

En la rama `ifph` el proyecto se llama **IFPH** y une las dos partes: `ifph.py` va de genomas o lecturas
al reporte (`modules/` = bioinformática de IFPH, `src/` = SolanaScan). En esa rama SolanaScan ya no está
solo: el flujo sí ensambla, alinea y corre BLAST (ver `README.md`). Desde el 2026-12-01 `main` también tiene el proyecto unido (pull request #1; lo de GToTree va en el #2).

## Datos

- `datos/entrada/corrida_prueba/` tiene **datos simulados** que diseñamos para probar cada camino
  del programa. Lo que debe salir con cada muestra está en `pruebas/RESULTADOS_ESPERADOS.md`.
  Úsalo para comprobar que el código funciona.
- `pruebas/casos_error/` tiene archivos con errores a propósito.
- Los datos reales de bioinformática irán en `datos/entrada/real/` (ignorada por git: no se suben).
- `datos/referencia/hospedantes.csv` es nuestra base de conocimiento. Desde el 2026-12-01 sus textos tienen fuente
  (`docs/fuentes_hospedantes.md`) y sus perfiles de genes salen de PHI-base (`docs/perfiles_virulencia.md`).
  `hospedantes_simulado.csv` sigue siendo ilustrativo (lo usan las pruebas). No inventes datos biológicos:
  si falta algo, pregúntame o márcalo como pendiente.

## Cómo quiero que me ayudes (muy importante)

1. **Habla en español.** Comentarios, docstrings, mensajes de error y nombres de variables en español
   (sin tildes ni ñ en los nombres de variables).
2. **Sigue `PLAN.md` en orden.** Al empezar una sesión, lee `PLAN.md`, dime en qué paso vamos y qué
   haremos hoy. No te adelantes a pasos siguientes.
3. **Un paso pequeño a la vez.** Antes de escribir código, explícame el concepto en pocas líneas y
   con qué tema del curso se relaciona.
4. **Tú escribes, yo reviso.** Claude escribe el código y las notas en bloques cortos y explica qué hace
   cada parte importante y por qué. Sin preguntas de repaso. Yo reviso y ajusto la redacción a mi estilo.
   (Cambiado el 2026-11-28; antes decía "Déjame participar".)
5. **Usa lo que se ve en el curso.** Python básico, pandas, Matplotlib/Seaborn, Biopython, Jinja2.
   Evita soluciones avanzadas o librerías extra sin preguntarme. Prefiere funciones simples a clases.
6. **Prueba siempre.** Al terminar cada pieza, ejecútala con los datos de prueba, muéstrame el
   resultado y compáralo con `pruebas/RESULTADOS_ESPERADOS.md`.
7. **Cierra cada paso** marcando la casilla en `PLAN.md` y haciendo el commit y el push.
   No me pidas permiso para commits ni push, pero avísame qué subiste y con qué mensaje.
8. **Pregunta antes de** instalar paquetes, borrar archivos o cambiar el contrato de datos.
9. Si me equivoco en algo, dímelo con claridad y explica por qué.

## Reglas de trabajo (agregadas el 2026-11-28)

### Mi forma de aprender y trabajar
- Háblame en español.
- Vamos **paso a paso**, con pasos pequeños. Dime siempre en qué fase del trabajo vamos y qué sigue.
- **Dime qué hacer, por qué hacerlo y cómo.** Aprendo más así que experimentando con lo poco que sé.
  Si escribes código, explica qué hace cada parte importante y por qué se hace así.
- Puedes ejecutar código y comandos para probar, pero muéstrame qué corriste y qué salió, y explícame
  el resultado. Cuando algo falle, explícame la causa (por ejemplo, cómo leer el error) y luego la solución.
- **Pregúntame antes de** instalar paquetes, borrar archivos o cambiar algo que ya estaba decidido.
  Los commits y el push hazlos sin preguntar, pero avísame (cambiado el 2026-11-28).
- Cuando haya que decidir algo importante (qué datos usar, qué método, qué estructura), dame opciones
  con sus ventajas y desventajas y tu recomendación. **Yo decido.**
- Nombres de variables en español, sin tildes ni ñ (por ejemplo, `anio`, no `ano`).

### Reglas sobre los resultados
- **No inventes resultados.** Los números salen de código que se ejecutó de verdad. Si algo no se ha
  ejecutado, escribe "Resultado esperado" o "Pendiente".
- Si propones una explicación, compruébala con datos antes de darla por cierta.
- Los datos externos (taxonomía, literatura, normas…) búscalos y cítalos, y no los des de memoria.
- Si yo escribo un texto y te pido revisarlo, corrige solo la ortografía y la puntuación, sin cambiar
  mis palabras. Si algo te parece impreciso, dímelo aparte.
- Cuando escribas por mí (en un cuaderno, un informe o un README), usa mi estilo: frases cortas, en
  primera persona, sencillo. Si un dato o una revisión lo hiciste tú y no sale de mi trabajo, márcalo,
  por ejemplo "(lo revisó Claude)".

### La bitácora
Lleva el archivo `bitacora.md` en la raíz del proyecto. **Tú lo editas a medida que avanzamos.** Al final
de **cada** respuesta pon una sección **"Cambios en la bitácora"** que diga qué partes editaste o agregaste,
o "Esta vez ninguno".

Secciones:
1. **Elección y contexto:** qué fuentes, datos o enfoques consideré, de dónde salen (fuente, licencia,
   fecha), cuál elegí y por qué descarté los otros.
2. **Problemas técnicos y cómo los resolví:** una entrada por problema (T1, T2, …) con **Qué pasó**,
   **Causa**, **Solución** y **Aprendizaje**. Si la solución no está confirmada, márcala como *pendiente*
   y ciérrala cuando se confirme. Los errores van solo descritos, sin capturas.
3. **Decisiones:** cada decisión con su justificación y los números que la respaldan. Tablas cuando ayuden.
4. **Resultados y hallazgos:** numerados, cada uno con la figura, tabla o archivo que lo respalda, más
   las limitaciones.
5. **Declaración de uso de IA:** tabla *Fecha | Qué le pedí | Qué usé y qué hice yo*. Honesta: qué hizo
   Claude y qué hice yo.
6. **Entrega:** qué se entrega, cómo está organizado y las decisiones sobre el formato o el repositorio.

## Entorno

- Windows con WSL2 (Ubuntu 22.04). El proyecto vive en `~/bioinformatica/proyecto/solanascan` dentro de Ubuntu.
- Editor: VS Code (conectado a WSL).
- Python 3 con entorno virtual en `.venv` (`source .venv/bin/activate`).
- Dependencias en `requirements.txt`.
- Repositorio en GitHub (privado por ahora).

## Comandos útiles

```bash
source .venv/bin/activate                 # activar el entorno
python solanascan.py                      # correr el programa con los datos de prueba
pytest                                    # correr las pruebas (desde el Paso 3)
jupyter notebook notebooks/               # abrir notebooks de exploración
```
