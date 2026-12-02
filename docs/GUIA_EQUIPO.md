# Guía para el equipo: cómo usar y trabajar SolanaScan

Hola. Esta guía es para que puedan correr todo lo que llevamos: el programa, la app web, los reportes y las pruebas con errores.
Está pensada para Ubuntu en WSL (Windows), igual que mi computador.

> Guía escrita por Claude a partir del proyecto; yo (Santiago) la revisé. Fecha: 2026-11-28.

---

## 1. Qué es SolanaScan, en un minuto

SolanaScan recibe los resultados que ya produce bioinformática y arma un reporte por muestra:

- **Especie** de la bacteria (*Pseudomonas* o *Xanthomonas*), con un **nivel de confianza** (alta, media o baja).
- **Patovar** probable, según los genes de virulencia.
- **Enfermedad, hospedantes y manejo**, desde nuestra base de conocimiento (`datos/referencia/hospedantes.csv`).

No ensambla ni corre BLAST. Eso ya viene hecho. Usa tres evidencias para la especie:

| Evidencia | Archivo | Qué mira |
| --- | --- | --- |
| ANI | `ani.tsv` | parecido del genoma completo con cada referencia (≥ 95 % = misma especie) |
| Genes marcadores | `blast.tsv` | a qué especie apuntan *gyrB*, *rpoD* y *rpoB* |
| Árbol | `arbol.nwk` | con qué referencia se agrupa la muestra y con qué bootstrap |

Y una para el patovar: `virulencia.tsv`.

**Importante:** los datos de `datos/entrada/corrida_prueba/` son **simulados**. Los hice para probar cada caso.
Los textos de `hospedantes.csv` tienen fuente desde el 2026-12-01 (`docs/fuentes_hospedantes.md`); los de `hospedantes_simulado.csv`
(los que usan los datos simulados) siguen siendo ilustrativos.

---

## 2. Conseguir el proyecto

### 2.1 Pedir acceso
El repositorio es privado: `https://github.com/sciencegalliart/solanascan`.
Pásenme su usuario de GitHub y los agrego como colaboradores. Les llega una invitación al correo; hay que aceptarla.

### 2.2 Lo que necesitan instalado
- Ubuntu en WSL, Python 3, git y VS Code.
- Si les falta algo, los pasos están en `docs/GUIA_INICIO.md` (secciones 1 y 2).

### 2.3 Clonar y preparar el entorno
En la terminal de Ubuntu:

```bash
mkdir -p ~/bioinformatica/proyecto
cd ~/bioinformatica/proyecto
git clone https://github.com/sciencegalliart/solanascan.git
cd solanascan

python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

`git clone` puede pedir usuario y contraseña. La "contraseña" de GitHub es un *token*, no la clave normal
(se crea en GitHub → Settings → Developer settings → Personal access tokens).

**Cada vez** que abran una terminal nueva para trabajar:

```bash
cd ~/bioinformatica/proyecto/solanascan
source .venv/bin/activate
```

La terminal debe mostrar `(.venv)` al inicio. Si no, el programa usa otro Python y puede fallar.

### 2.4 Comprobar que todo funciona

```bash
pytest
```

Debe terminar con algo como `62 passed`. Si pasa, todo está bien instalado.

---

## 3. Correr el programa (terminal)

```bash
python solanascan.py
```

Usa los datos de prueba y guarda todo en `resultados/`:

| Archivo | Qué es |
| --- | --- |
| `resultados/M01/reporte.html` (y M02, M03, M04) | el reporte de cada muestra; se abre en el navegador |
| `resultados/M01/reporte.json` | los mismos datos, para otros programas |
| `resultados/resultados_muestras.csv` | una fila por muestra y control |
| `resultados/resumen_corrida.csv` | estadística de la corrida |
| `resultados/ani_vs_umbral.png`, `mapa_virulencia.png` | figuras de la corrida |

Para abrir un reporte desde la terminal:

```bash
explorer.exe "$(wslpath -w resultados/M01/reporte.html)"
```

Opciones:

```bash
python solanascan.py --entrada otra/carpeta --salida otra/salida
python solanascan.py --estricto        # se detiene ante cualquier error (ver sección 6)
```

`resultados/` no se sube a GitHub. Se vuelve a crear cada vez que corren el programa.

### Lo que debe salir con los datos de prueba

| Muestra | Especie | Patovar | Confianza |
| --- | --- | --- | --- |
| M01 | *X. euvesicatoria* | perforans | alta |
| M02 | *P. syringae* | tomato | alta |
| M03 | *X. vesicatoria* | — (perfil de la especie) | media |
| M04 | no determinada | no determinado | baja |

Estado de la corrida: **válida**. La tabla completa está en `pruebas/RESULTADOS_ESPERADOS.md`.

---

## 4. La app web

### 4.1 Abrirla

```bash
streamlit run app.py
```

En unos segundos sale `Local URL: http://localhost:8501`. Ábranlo en el navegador de Windows.
La terminal tiene que quedar abierta. Para cerrar la app: **Ctrl+C** en esa terminal.

### 4.2 Usarla
1. En la barra de la izquierda elijan **"Usar los datos de prueba"** y presionen **Analizar**.
2. Arriba aparece el estado de la corrida y **una tarjeta por muestra** con su color de confianza.
3. **"Ver reporte"** en una tarjeta abre el reporte de esa muestra en la pestaña de abajo.
4. Las pestañas tienen: el reporte (con botones para descargar HTML y JSON), la tabla completa, la estadística y una ayuda para leer los resultados.

### 4.3 Subir una carpeta propia
1. Elijan **"Subir la carpeta de una corrida"** → **Browse files**.
2. En la ventana de Windows, escriban la ruta en la barra de direcciones. Las carpetas de Ubuntu se ven así:
   ```
   \\wsl.localhost\Ubuntu-22.04\home\SU_USUARIO\bioinformatica\proyecto\solanascan\datos\entrada
   ```
3. Seleccionen la carpeta (por ejemplo `corrida_prueba`) y acepten el aviso del navegador ("Subir").
4. Presionen **Analizar**.

Antes de subir otra carpeta, **recarguen la página con F5**. El recuadro acumula archivos y se mezclarían dos carpetas.

---

## 5. Cómo leer un reporte

De arriba hacia abajo:

1. **Tarjeta principal:** especie, patovar, enfermedad y el medidor de confianza.
   El color dice el nivel: 🟩 alta, 🟨 media, 🟥 baja (siempre con ícono y texto).
2. **Recuadros de aviso:** por ejemplo, "Reporte con datos incompletos" o "información ilustrativa".
3. **¿En qué se basa?:** cuatro tarjetas (ANI, genes, árbol, virulencia). Cada barra tiene una marca negra en el umbral.
4. **¿Qué hacer?:** manejo, síntomas y hospedantes (el de la muestra va resaltado).
5. **Para revisar en detalle:** secciones plegables (se abren con +): motivo, evidencias con el árbol, genes, datos de la muestra, controles y un glosario.

Regla de confianza:

| Nivel | Cuándo |
| --- | --- |
| Alta | ANI ≥ 95 %, todos los genes coinciden y el árbol agrupa con la misma especie (bootstrap ≥ 70) |
| Media | el ANI pasa, pero un gen o el árbol no coinciden; o no hay ANI y genes y árbol coinciden |
| Baja | el ANI no pasa, las evidencias no coinciden o solo hay una evidencia (en ese caso no se asigna especie) |

---

## 6. Qué pasa cuando los datos vienen con errores

El programa tiene **dos modos**:

- **Tolerante** (el normal, y el de la app): sigue con lo que haya y lo avisa en el recuadro **"Reporte con datos incompletos"**.
  Un archivo que no sirve queda como evidencia "sin datos". Una fila con un valor imposible se descarta.
  La confianza baja sola cuando falta una evidencia.
- **Estricto** (`python solanascan.py --estricto`): se detiene ante cualquier error y dice cuál es.

| Problema | Modo tolerante | Modo estricto |
| --- | --- | --- |
| Falta `controles.csv` | sigue; corrida **"no evaluada"** | se detiene |
| `virulencia.tsv` vacío | sigue sin patovar | se detiene |
| `blast.tsv` con columnas de menos | sigue sin genes; la confianza baja a media | se detiene |
| ANI fuera de 0–100 (o un valor que no es número) | descarta esa fila | se detiene |
| ID de `metadatos.csv` que no existe (M-01) | ignora esa fila; la muestra sale sin datos de origen | se detiene |
| Plataforma desconocida ("Ilumina") | solo avisa | solo avisa |
| Falta `referencias.csv` | sigue solo con los genes (sin especie asignada) | se detiene |
| El control positivo no da lo esperado | corrida **"no confiable"**, aviso en cada reporte | igual |

### Probarlo ustedes mismos
Este bloque crea 7 carpetas con un error distinto cada una en `~/corridas_con_error/` (fuera del proyecto):

```bash
cd ~/bioinformatica/proyecto/solanascan
B=~/corridas_con_error; O=datos/entrada/corrida_prueba; E=pruebas/casos_error
mkdir -p $B
for c in 1_falta_archivo 2_archivo_vacio 3_columnas_faltantes 4_ani_fuera_de_rango 5_id_inconsistente 6_solo_advertencia 7_control_fallido; do cp -r $O $B/$c; done
rm $B/1_falta_archivo/controles.csv
cp $E/virulencia_vacio.tsv $B/2_archivo_vacio/virulencia.tsv
cp $E/blast_columnas_faltantes.tsv $B/3_columnas_faltantes/blast.tsv
sed -i '1s/98.9412/150.2000/' $B/4_ani_fuera_de_rango/ani.tsv
cp $E/metadatos_id_inconsistente.csv $B/5_id_inconsistente/metadatos.csv
sed -i 's/^M04,Illumina,/M04,Ilumina,/' $B/6_solo_advertencia/metadatos.csv
sed -i 's/^CTRL_POS,positivo,Xanthomonas euvesicatoria,euvesicatoria/CTRL_POS,positivo,Pseudomonas syringae,tomato/' $B/7_control_fallido/controles.csv
```

Después pueden:
- Subir cada carpeta en la app (ruta `\\wsl.localhost\Ubuntu-22.04\home\SU_USUARIO\corridas_con_error`), o
- Correrla en la terminal: `python solanascan.py --entrada ~/corridas_con_error/3_columnas_faltantes --salida /tmp/prueba3`
- Comparar con `--estricto` para ver la diferencia.

Lo que debe salir en cada una está en `bitacora.md` (resultado R21). Para borrarlas: `rm -r ~/corridas_con_error`.

---

## 7. Para bioinformática: qué archivos necesita una corrida

Una carpeta con estos 7 archivos (detalle de columnas en `docs/contrato_datos.md`):

| Archivo | Formato | Ojo con |
| --- | --- | --- |
| `ani.tsv` | TSV **sin encabezado** (salida de fastANI) | 5 columnas; las rutas deben terminar en `.fasta` |
| `blast.tsv` | TSV **sin encabezado** | `-outfmt "6 qseqid sseqid pident length qcovs evalue bitscore sscinames"`; `qseqid` = `MUESTRA\|gen` |
| `virulencia.tsv` | TSV con encabezado | `muestra, gen, pct_identidad, pct_cobertura, producto, base_datos` |
| `arbol.nwk` | Newick | hojas con los mismos ID; bootstrap en los nodos |
| `referencias.csv` | CSV | `id_referencia, especie, patovar` |
| `controles.csv` | CSV | `id_control, tipo (positivo/negativo), especie_esperada, patovar_esperado` |
| `metadatos.csv` | CSV | `id_muestra, plataforma, fecha, hospedante_origen, municipio` |

**Regla de oro:** el mismo ID (por ejemplo `M01`) escrito igual en todos los archivos.

Cosas que necesito que me confirmen (están marcadas como pendientes en `bitacora.md`):
- Si las rutas de fastANI terminan en `.fasta`, `.fna` o `.fa`.
- Cómo enraízan el árbol y si IQ-TREE entrega el bootstrap.
- La lista de plataformas de secuenciación (hoy: Illumina, Nanopore, PacBio).
- Los umbrales definitivos (en `config.py`).
- Que estén de acuerdo con el **modo tolerante** (sección 6): cambió lo que decía `pruebas/casos_error/README.md`.

Los datos reales van en `datos/entrada/real/`. Esa carpeta **no se sube** a GitHub (está en `.gitignore`).

---

## 8. Cómo está organizado el código

```
solanascan/
├── solanascan.py        # programa completo (terminal)
├── app.py               # app web (Streamlit)
├── config.py            # rutas, columnas y umbrales: si cambia un umbral, se cambia aquí
├── src/
│   ├── carga.py         # leer y validar archivos; modo tolerante y estricto
│   ├── limpieza.py      # limpiar nombres (regex), sinónimos y filtros de BLAST
│   ├── identificacion.py# especie por ANI, por genes y nivel de confianza
│   ├── filogenia.py     # vecino en el árbol y figura
│   ├── controles.py     # decidir si la corrida es válida
│   ├── virulencia.py    # matriz de genes, Jaccard y patovar
│   ├── estadistica.py   # resumen e histograma de la corrida
│   └── reporte.py       # arma el reporte (JSON y HTML)
├── plantillas/reporte.html  # diseño del reporte (Jinja2)
├── pruebas/             # pruebas automáticas (pytest), casos de error y resultados esperados
├── datos/               # entrada (prueba y real) y base de conocimiento
├── notebooks/           # exploración inicial de los datos
├── docs/                # flujo, contrato de datos, guías
├── bitacora.md          # qué hicimos, problemas, decisiones, resultados y uso de IA
└── PLAN.md              # hoja de ruta por pasos
```

Cada archivo de `src/` se puede probar solo, desde la raíz del proyecto:

```bash
python -m src.identificacion     # imprime especie por ANI, por genes y confianza
python -m src.virulencia         # matriz de genes y patovar
```

Se corren con `python -m src.nombre` (con punto y sin `.py`). Con `python src/nombre.py` sale `ModuleNotFoundError: No module named 'config'`.

---

## 9. Si quieren cambiar algo

1. Antes de empezar: `git pull` (para tener lo último).
2. Hagan el cambio.
3. Corran `pytest`. Si algo falla, no lo suban todavía.
4. Suban el cambio:
   ```bash
   git add <archivos>
   git commit -m "Qué cambié, en una frase"
   git push
   ```
5. Si es una decisión o un problema importante, anótenlo en `bitacora.md`.

---

## 10. Problemas comunes

| Síntoma | Causa | Solución |
| --- | --- | --- |
| `ModuleNotFoundError: No module named 'config'` | corrieron un archivo de `src/` directamente | desde la raíz: `python -m src.carga` |
| Un archivo de `src/` corre pero no muestra nada | ese archivo solo define funciones | usar `python -m src.nombre` (todos tienen una prueba rápida al final) |
| `streamlit: command not found` o librerías que faltan | el entorno no está activado | `source .venv/bin/activate` |
| La app se queda en "Cargando..." | Streamlit intentaba abrir un navegador de texto en la terminal | ya está resuelto con `.streamlit/config.toml`; corran `streamlit run app.py` desde la raíz del proyecto |
| `localhost:8501` no abre | el puerto está ocupado | miren en la terminal qué puerto dio (8502, …) |
| Jupyter usa otro Python | se abrió sin activar `.venv` | activar el entorno, o elegir el kernel `.venv` en VS Code |
| La ventana de Windows no encuentra `\\wsl.localhost\...` | versión antigua de Windows | probar con `\\wsl$\Ubuntu-22.04\...` |

Cualquier duda, me escriben.
