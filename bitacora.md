# Bitácora — SolanaScan

Proyecto de semestre de *Fundamentos de programación para ciencias biológicas*.
Trabajo con Valentina Mariño en la programación. Sebastián Correa y Valentina hacen la parte bioinformática (proyecto IFPH).

**Fase actual:** Fase F (Publicar y conectar). Pasos 0 a 14 terminados. Sigue el Paso 15: datos reales (cuando bioinformática los entregue).

---

## 1. Elección y contexto

- **Qué hace SolanaScan.** Lee los resultados ya procesados por bioinformática (ANI, BLAST, virulencia, árbol)
  de bacterias *Pseudomonas* y *Xanthomonas* en solanáceas. Genera un reporte por muestra. No ensambla ni corre BLAST.
- **Autoría.** El proyecto, la idea y el objetivo son míos y de mi compañera.
- **Datos de prueba.** Uso `datos/entrada/corrida_prueba/`. Son datos **simulados**, hechos para probar cada camino
  del programa (casos M01 a M04 y dos controles). Lo que debe salir está en `pruebas/RESULTADOS_ESPERADOS.md`.
  - Fuente: **los creó Claude** junto con la estructura inicial (commit `62c58c4`, 2026-11-19). No son datos biológicos reales.
  - Sirven solo para probar el código. Después trabajaremos con los datos reales de bioinformática.
- **Datos reales.** Los entrega bioinformática. Irán en `datos/entrada/real/`, que no se sube a GitHub. Todavía no han llegado.
  - 2026-11-30: llegó `IFPH-main.zip` (proyecto IFPH de Sebastián y Valentina). Trae una **corrida de ejemplo** en
    `docs/ejemplo_corrida/`. Según su `LEEME.md`, solo `ani.tsv` es real (fastANI 1.34, DC3000 contra sí mismo, ANI 100);
    `blast.tsv`, `virulencia.tsv`, `arbol.nwk`, `controles.csv` y `metadatos.csv` son inventados. Sirve para probar el formato,
    no como resultado científico. La copié en `datos/entrada/real/ifph_ejemplo/`.
- **Base de conocimiento.** `datos/referencia/hospedantes.csv`. También vino en la estructura inicial que armó Claude.
  Sus textos y perfiles de genes son **ilustrativos**. *Pendiente:* verificarlos con literatura.
  Desde el Paso 4 también uso su columna `sinonimos` para traducir nombres antiguos (por ejemplo *X. perforans* →
  *X. euvesicatoria* pv. perforans). *Pendiente:* citar la fuente de cada sinónimo.
- **Contrato de datos.** Está en `docs/contrato_datos.md`, en estado de *propuesta*. Falta confirmarlo con bioinformática.
- **Herramientas.** Las del curso: Python, pandas, Biopython, Matplotlib/Seaborn, Jinja2. No consideré otras.
  La interfaz web (Streamlit o PyScript) se decide en el Paso 14.
- **Integración IFPH + SolanaScan (rama `ifph`, 2026-11-30).** Le pedí a Claude unir los dos proyectos en una rama de GitHub
  con el nombre IFPH, que funcione completo, y probarlo con secuencias públicas. Datos que usó (los buscó y descargó Claude):
  - **Referencias:** los 14 genomas de `docs/referencias_accesiones.csv` (lista de IFPH), bajados de NCBI con `datasets` 18.41.1.
  - **Muestras de prueba** (NCBI, cepas que no están entre las referencias): M01 = *P. syringae* pv. *tomato* B13-200 (GCF_002966555.1),
    M02 = *X. euvesicatoria* 91-118 (GCF_000192045.2; según Torelli et al. 2015 es *X. perforans* 91-118, [doi:10.1093/femsle/fnv001](https://doi.org/10.1093/femsle/fnv001), lo buscó Claude en PubMed), M03 = *X. hortorum* pv. *gardneri* ICMP 7383
    (GCF_001908775.1), CTRL_POS = *P. syringae* pv. *tomato* GM 113 (GCF_041379965.2), CTRL_NEG = *E. coli* K-12 MG1655 (GCF_000005845.2).
  - **Lecturas:** M04 = SRR5196181 (ENA), *P. syringae* pv. *actinidiae* NZ43, Illumina MiSeq, 1,5 millones de pares. Es la misma corrida que
    usó IFPH en sus pruebas de calidad. Se toman 400 000 pares para que SPAdes quepa en la memoria. Es un patógeno del kiwi: sirve para ver
    qué hace el programa con una bacteria que no es de solanáceas.
  - **Virulencia:** PHI-base 4.19 (archivo `phi-base_v4-19_2026-11-23.fas`, GitHub PHI-base/data, licencia CC BY 4.0).
  - **Plantillas de genes marcadores:** gyrB, rpoD y rpoB de DC3000 (GCF_000007805.1) y de 85-10 (GCF_000009165.1), sacados de la anotación de NCBI.
  - Los genomas, las lecturas y las corridas no se suben (`.gitignore`); se vuelven a bajar con los scripts de `scripts/`.
- **Perfiles de patovar y corrida de 22 muestras (2026-12-01).** Le pedí rehacer los perfiles de `hospedantes.csv` con genes de PHI-base
  y armar carpetas de SolanaScan con muchas muestras. Claude usó:
  - **37 genomas de entrenamiento** (`datos/perfiles/genomas_entrenamiento.csv`): 5 por grupo (pv. *tomato*, pv. *euvesicatoria*,
    *X. vesicatoria*, pv. *gardneri*, *P. cichorii*), 2 de *perforans*, y otros patovares de las mismas especies para comparar
    (pv. *syringae*, pv. *actinidiae*, pv. *alfalfae*, pv. *citrumelonis*, pv. *allii*, pv. *pelargonii*, pv. *vitians*, pv. *hederae*).
    La etiqueta sale del taxón de NCBI o, cuando NCBI no separa el patovar (perforans, citrumelonis, allii), del BioSample.
  - **22 muestras de prueba** (`datos/prueba_muchas/`): 21 genomas de NCBI distintos de los de entrenamiento, más M04 ensamblado.
    El hospedante de origen sale del atributo `host` del BioSample (sin dato = vacío).
  - Descartado: usar genes de memoria o de un artículo para los perfiles. No hay una lista publicada con nombres de PHI-base, y la regla
    de CLAUDE.md es no inventar datos biológicos.
- **Fuentes citadas.**
  - Umbral de ANI de 95 % para "misma especie": Jain C. et al. (2018). *High throughput ANI analysis of 90K prokaryotic
    genomes reveals clear species boundaries.* Nat Commun 9:5114. [doi:10.1038/s41467-018-07641-9](https://doi.org/10.1038/s41467-018-07641-9).
    Analizaron unos 8 000 millones de pares de genomas: el 99,8 % dio > 95 % dentro de una especie y < 83 % entre especies.
    Es también el artículo de fastANI, la herramienta que genera `ani.tsv`. (Lo buscó Claude en PubMed.)

## 2. Problemas técnicos y cómo los resolví

**T1. Archivos `Zone.Identifier` en todo el proyecto** (2026-11-19)
- **Qué pasó:** había 37 archivos terminados en `:Zone.Identifier` junto a cada archivo real.
- **Causa:** Windows los crea al copiar archivos descargados de internet. En Linux no sirven.
- **Solución:** Claude los borró con mi permiso. `.gitignore` ya tenía la regla `*:Zone.Identifier`, así que nunca entraron a git.
- **Aprendizaje:** al pasar archivos de Windows a WSL aparecen estos archivos. Se pueden borrar.

**T2. Ruta del proyecto equivocada en la documentación** (2026-11-19)
- **Qué pasó:** `CLAUDE.md` y `docs/GUIA_INICIO.md` decían `~/proyectos/solanascan`.
- **Causa:** el proyecto en realidad está en `~/bioinformatica/proyecto/solanascan`.
- **Solución:** Claude cambió la ruta en los dos archivos (commit `f4e85c0`).
- **Aprendizaje:** la documentación tiene que coincidir con dónde está el proyecto de verdad.

**T3. `FileNotFoundError` al leer `referencias.csv`** (2026-11-19)
- **Qué pasó:** escribí `pd.read_csv("/datos/entrada/corrida_prueba/referencias.csv")` y salió `FileNotFoundError`.
- **Causa:** una ruta que empieza con `/` es absoluta: Python buscó `datos` en la raíz del disco.
- **Solución:** usar la ruta relativa `../datos/entrada/corrida_prueba/referencias.csv`. El notebook corre dentro de `notebooks/`, y `..` sube un nivel.
- **Aprendizaje:** leer la última línea del error, que dice qué ruta buscó. Si no sé dónde estoy, uso `os.getcwd()`.

**T4. Jupyter no usaba el entorno `.venv`** (2026-11-19)
- **Qué pasó:** en el mensaje de error de T3, pandas venía de `~/.local/lib/python3.10/`, no de `.venv`.
- **Causa:** abrí Jupyter sin activar el entorno. Hay dos `jupyter` instalados (el de `~/.local/bin` y el de `.venv`), y se abrió el del sistema.
- **Solución:** en VS Code elegí el kernel `.venv`. Confirmado: el notebook guarda el kernel `.venv (3.10.12)`.
- **Aprendizaje:** revisar el kernel arriba a la derecha en VS Code, o correr `import sys; print(sys.executable)`.

**T5. El notebook estaba vacío en el disco** (2026-11-19)
- **Qué pasó:** el código funcionaba en VS Code, pero `01_exploracion.ipynb` pesaba 0 bytes.
- **Causa:** no lo había guardado.
- **Solución:** guardar con Ctrl+S. Confirmado: después pesaba 3,5 KB.
- **Aprendizaje:** lo que se ve en el editor no está en el disco hasta guardar.

**T6. Celdas ejecutadas en desorden** (2026-11-19)
- **Qué pasó:** la celda de `referencias` tenía el número de ejecución 4 y la de `ani` el 2.
- **Causa:** las corrí en distinto orden mientras probaba.
- **Solución:** el 2026-11-28 Claude corrió el notebook completo de arriba abajo (`jupyter nbconvert --execute`). Las 7 celdas corrieron en orden (1 a 7) y sin errores.
- **Aprendizaje:** antes de un commit, hacer *Restart* + *Run All* para comprobar que el notebook funciona solo.

**T7. `ModuleNotFoundError: No module named 'config'` al correr `carga.py`** (2026-11-28)
- **Qué pasó:** corrí `python src/carga.py` (con el botón de VS Code) y falló en la línea `import config`.
- **Causa:** cuando Python corre un archivo, busca los módulos en la carpeta **de ese archivo** (`src/`). `config.py` está en la raíz del proyecto, así que no lo encuentra.
- **Solución:** correrlo como módulo desde la raíz: `python -m src.carga`. Con `-m`, Python busca desde la carpeta actual (la raíz). Claude agregó a `carga.py` un bloque `if __name__ == "__main__":` que hace una prueba rápida. Confirmado: imprime los 7 elementos.
- **Aprendizaje:** los archivos de `src/` son módulos, no programas. Se corren con `python -m src.nombre` desde la raíz. El botón ▶ de VS Code no sirve para ellos.

**T8. `identificacion.py` no mostraba nada al correrlo** (2026-11-28)
- **Qué pasó:** corrí `identificacion.py` y terminó sin error, pero sin imprimir nada.
- **Causa:** el archivo solo **define** funciones y no las llama. Los otros módulos (`carga`, `limpieza`, `filogenia`, `controles`) tienen al final un bloque `if __name__ == "__main__":` con una prueba rápida, pero a `identificacion.py` no se lo habíamos puesto. Claude lo comprobó: con `python -m src.identificacion` salía vacío y sin error.
- **Solución:** Claude agregó el bloque. Ahora `python -m src.identificacion` imprime las tablas de los Pasos 5 y 6 y el nivel de confianza con su motivo (Paso 8). Confirmado.
- **Aprendizaje:** que no salga nada no es un error: es que nadie llamó a las funciones. `virulencia.py` y `reporte.py` llevarán su bloque cuando los escribamos (Pasos 10 y 12).

**T9. La app de Streamlit se quedaba "Cargando..." para siempre** (2026-11-28)
- **Qué pasó:** corrí `streamlit run app.py`. El navegador se quedó cargando `localhost:8501` varios minutos, y en la terminal solo salía
  "HTTP request sent; waiting for response."
- **Causa:** al arrancar, Streamlit intenta abrir un navegador solo. En WSL no hay navegador gráfico, así que Python usó `www-browser`,
  que en Ubuntu es **lynx**, un navegador de texto. Lynx se abrió dentro de la terminal (ese mensaje era de lynx) y se quedó esperando
  la página. Mientras tanto Streamlit esperaba a que lynx terminara, y por eso no le respondía a nadie: cada uno esperaba al otro.
  Claude lo comprobó: el proceso de Streamlit tenía un proceso hijo `www-browser http://localhost:8501` y estaba en espera (`do_wait`).
- **Solución:** Claude creó `.streamlit/config.toml` con `headless = true`, para que Streamlit no intente abrir ningún navegador.
  Confirmado: con ese archivo el servidor arranca y responde "ok" en unos segundos. El navegador se abre a mano en Windows.
  También apagó el envío de estadísticas de uso (`gatherUsageStats = false`).
- **Aprendizaje:** si un programa no responde, hay que ver qué está esperando. Un mensaje raro en la terminal puede venir de otro programa.

**T10. El modo estricto y el tolerante tratan distinto una celda vacía** (2026-11-30)
- **Qué pasó:** en la corrida de ejemplo de IFPH, `virulencia.tsv` trae `hrcC` con `pct_identidad` vacío. El modo estricto lo aceptó sin aviso.
  El modo tolerante descartó la fila ("'pct_identidad' vale nan").
- **Causa:** `validar_corrida` busca valores `< 0` o `> 100`. Una celda vacía es `NaN`, y cualquier comparación con `NaN` da `False`,
  así que pasa. `depurar_corrida` sí revisa `pd.isna(valor)` y la descarta. (Lo encontró Claude leyendo `src/carga.py`, líneas 153 y 239.)
- **Solución:** (cerrado el 2026-11-30) Claude escribió `porcentaje_valido` en `src/carga.py`, que usan los dos modos. Pregunta por `NaN` aparte.
  Una celda vacía solo se acepta en `virulencia.tsv` → `pct_identidad` (D38). En las demás columnas, ahora el modo estricto también la rechaza.
  Confirmado con `pruebas/test_formato_ifph.py` y con la corrida de IFPH: los dos modos conservan `hrcC`.
- **Aprendizaje:** `NaN` no es menor ni mayor que nada. Hay que preguntar por él aparte con `isna`.

**T11. DIAMOND se quedaba sin memoria** (2026-11-30)
- **Qué pasó:** la primera corrida de `ifph.py` se cortó en la virulencia de M01, en "Computing alignments". Corrido a mano, `time -v` dijo
  "Command terminated by signal 9" con 2,8 GB de memoria usada.
- **Causa:** el sistema mató el proceso por falta de memoria (WSL tiene 3,7 GB). blastx traduce cada secuencia en 6 marcos; un genoma completo
  es una sola secuencia de 6,5 Mb.
- **Solución:** Claude escribió `partir_genoma` (en `modules/virulence.py`): trozos de 50 kb que se solapan 10 kb. Las coordenadas se devuelven al
  contig, así que la unión de regiones de IFPH sigue igual y un gen que cae en el borde no se pierde ni se cuenta dos veces. Confirmado: M01 tardó
  28 s y usó 430 MB. Prueba: `tests/test_integracion.py`.
- **Aprendizaje:** "signal 9" casi siempre es falta de memoria. Partir el problema en pedazos es una forma de que quepa.

**T12. El árbol de IQ-TREE no tiene raíz** (2026-11-30)
- **Qué pasó:** SolanaScan se detuvo con `TypeError: unsupported format string passed to NoneType.__format__` al armar los reportes. Además,
  CTRL_POS salía con confianza media y el vecino de M04 era REF_Pvi_01.
- **Causa:** IQ-TREE entrega un árbol sin raíz, escrito "colgado" del primer taxón (CTRL_POS). El grupo de M01, CTRL_POS y REF_Pst_01 quedó en la
  raíz, que no tiene bootstrap (NaN). La tarjeta del árbol intentaba escribir ese NaN como número. Claude lo comprobó leyendo `arbol.nwk`.
- **Solución:** (1) `enraizar_punto_medio` en `modules/phylogeny.py`: enraíza en el punto medio y devuelve cada bootstrap a su bipartición, porque
  Biopython solo mueve los largos de rama (Claude lo revisó en el código de `root_with_outgroup`). (2) La tarjeta del árbol en `src/reporte.py`
  acepta un bootstrap vacío y muestra "—". Confirmado: con el árbol enraizado, CTRL_POS = alta, M04 junto a REF_Pst_01 (bootstrap 100) y la
  corrida sale válida.
- **Aprendizaje:** un árbol sin raíz se puede dibujar de muchas formas; "el grupo más cercano" depende de dónde esté la raíz.

**T13. No se pudo editar `~/.bashrc`** (2026-11-30)
- **Qué pasó:** Claude quiso agregar las carpetas de fastANI y `datasets` al `PATH` en `~/.bashrc` y el permiso fue denegado.
- **Causa:** es un archivo de configuración de mi usuario, fuera del proyecto.
- **Solución:** `config.CARPETAS_PROGRAMAS_EXTRA` y `preparar_path()` en `ifph.py`: el programa busca ahí aunque no estén en el `PATH`.
  Si quiero usarlos desde la terminal, agrego yo las dos líneas (están en el README).
- **Aprendizaje:** es mejor que el programa diga dónde buscar sus herramientas que depender de la configuración de cada equipo.

**T14. Pruebas de IFPH que dependen de datos que no venían en el zip** (2026-11-30, *pendiente*)
- **Qué pasó:** al unir los proyectos, 25 pruebas de IFPH fallaban.
- **Causa:** piden `tests/data/SRR5196181_*.fastq`, un ensamblaje en `results/assembly/` y la referencia GCF_001467365.2, que IFPH no sube
  (su `.gitignore`), y `minimap2`, que no está instalado.
- **Solución:** Claude escribió `scripts/preparar_datos_tests.sh`. Con eso pasan 19 de las 25. Quedan 6: 2 necesitan `minimap2` (solo para lecturas
  largas) y 4 comparan con el ensamblaje que IFPH hizo en su equipo (1580 contigs, N50 518). Con los primeros 10 000 pares de ENA y el mismo
  SPAdes 3.13.1 salen 1917 contigs y N50 525. *Pendiente:* preguntarle a IFPH con qué lecturas hicieron ese ensamblaje (¿las limpias de fastp?).
  No cambié sus valores esperados.
- **Aprendizaje:** una prueba con datos reales debe decir cómo se obtienen esos datos, o nadie más la puede repetir.

**T15. La búsqueda "pv. perforans" en NCBI devolvía otra cosa** (2026-12-01)
- **Qué pasó:** buscando genomas de entrenamiento, `datasets summary genome taxon "Xanthomonas euvesicatoria pv. perforans"` devolvió 1105
  genomas, casi todos *X. campestris* de otros patovares.
- **Causa:** NCBI no tiene el taxón "pv. perforans"; `datasets` lo resolvió a la especie entera (taxid 456327, *X. euvesicatoria*, con
  *X. perforans* como sinónimo). Claude lo comprobó con `datasets summary taxonomy`. Por eso, en R23 "M02 apareció en la búsqueda de
  perforans" no era una prueba de que M02 fuera perforans.
- **Solución:** las etiquetas de perforans salen del BioSample (6 genomas dicen "perforans") y, para 91-118, de Torelli et al. 2015.
  Corregí R23.
- **Aprendizaje:** que una búsqueda devuelva algo no quiere decir que haya encontrado exactamente lo que pedí.

**T16. El cálculo de perfiles escogía un alias raro** (2026-12-01)
- **Qué pasó:** la prueba `test_calcular_perfil_escoge_genes_propios_del_patovar` falló: para `Propio2__Alias` salía `alias`.
- **Causa:** de los alias de un gen se quedaba con el primero en orden alfabético.
- **Solución:** ahora prefiere el nombre principal de PHI-base (el primero). Se recalcularon los perfiles: cambiaron algunos nombres
  (por ejemplo `avrptob` → `hopab2`, que es la misma entrada de PHI-base) y 3 genes. Los resultados de la corrida de 22 no cambiaron.
- **Aprendizaje:** la prueba encontró el error antes de que llegara a los reportes.

**T17. Tomar los primeros pares de lecturas era lento** (2026-12-01)
- **Qué pasó:** en la prueba de la app con lecturas, copiar 250 000 pares tardó más de un minuto antes de empezar el control de calidad.
- **Causa:** `gzip.open` comprime por defecto al nivel máximo (9), y ese archivo es solo temporal.
- **Solución:** `compresslevel=1` en `tomar_primeros_pares` (`ifph.py`). La corrida de prueba ya iba con la versión lenta y terminó bien.
- **Aprendizaje:** las opciones por defecto no siempre son las que convienen; vale la pena mirarlas cuando algo va lento.

**T18. Faltaban 3 archivos de prueba de IFPH en la rama** (2026-12-01)
- **Qué pasó:** al preparar la copia para el repositorio de Sebastián, Claude vio que `tests/data/fastani_real.tsv`, `fastani_vacio.tsv` y
  `gtotree_arbol_real.treefile` (de IFPH) nunca se habían subido a la rama `ifph`.
- **Causa:** el `.gitignore` que se escribió en la integración ignoraba toda la carpeta `tests/data/`. En mi equipo las pruebas pasaban porque
  los archivos estaban en el disco; en un clon nuevo, `test_ani.py`, `test_cercanas.py` y `test_renombrar_hojas.py` habrían fallado.
- **Solución:** se quitó esa línea (las lecturas `.fastq` siguen ignoradas por la regla `*.fastq`) y se subieron los 3 archivos. Claude clonó la
  rama desde cero y corrió `pytest`: fallan 25, todas por datos que se bajan con `scripts/preparar_datos_tests.sh` o por `minimap2`.
- Error de Claude en el arreglo: usó `git stash` / `git stash pop` para clonar, y eso dejó el cambio del `.gitignore` fuera del commit `4e38865`.
  Lo vio al armar la rama de IFPH y lo subió en `f720cf4`. También devolvió los permisos de ejecución de los scripts como estaban en IFPH
  (`18bbc84`, `72c3e96`).
- **Aprendizaje:** probar en un clon limpio, no solo en la carpeta de trabajo, porque ahí siempre hay archivos que git no ve.

**T19. La corrida con GToTree no arrancaba** (2026-12-01)
- **Qué pasó:** lancé desde la app una corrida (`prueba_fasta_raro`) con el árbol GToTree. El registro decía `Faltan programas: conda`.
- **Causa:** GToTree corre en su propio ambiente de conda, y en mi equipo nunca se instaló conda. Además, la app me dejó elegir GToTree sin avisar.
- **Solución:** con mi permiso, Claude instaló Miniforge en `~/miniforge3` (sin sudo, sin tocar el `.bashrc`) y el ambiente `gtotree`
  (GToTree 1.8.19, desde bioconda; 2,1 GB en total). `ifph.py` busca conda también en `~/miniforge3` (`comando_gtotree`) y comprueba que
  exista el ambiente. Si no está, `ifph.py` lo dice antes de empezar y la app no deja lanzar la corrida. Confirmado con R27.
- **Aprendizaje:** un programa debe revisar sus requisitos antes de empezar, no a mitad del camino.

**T20. En esa misma corrida subí archivos que no eran genomas** (2026-12-01)
- **Qué pasó:** subí `lacZ.fasta` (un solo gen de *E. coli*, 3075 pb) y un FASTA de proteínas humanas de UniProt. La app los aceptó como genomas.
- **Causa:** la app solo miraba la extensión del archivo, no su contenido.
- **Solución:** `revisar_genoma` y `revisar_lecturas` (en `modules/sequence_reader.py`). Un FASTA debe ser ADN (≥ 90 % de A, C, G, T o N) y medir
  ≥ 100 000 pb; menos de 2 Mb o más de 15 Mb da un aviso. Las usan `ifph.py` (`revisar_archivos`) y la app (antes del botón). Con mis dos archivos:
  "lacZ.fasta: mide 3.075 pb ... Parece un gen o un fragmento, no un genoma" y "no parece ADN (solo 25 % ...). ¿Es un FASTA de proteínas?".
- **Aprendizaje:** revisar el contenido, no solo el nombre del archivo.

**T21. IQ-TREE tardaba horas con el alineamiento de GToTree** (2026-12-01)
- **Qué pasó:** con GToTree, IQ-TREE iba a un modelo por minuto.
- **Causa:** GToTree entrega un alineamiento de proteínas grande (20 secuencias, 38 573 columnas) y ModelFinder completo prueba unos 200 modelos
  de proteínas: unas 3 horas solo eligiendo el modelo.
- **Solución:** para GToTree, ModelFinder solo prueba la matriz LG con G4 o R4 (`config.OPCIONES_IQTREE_GTOTREE`). Antes de detenerla, la corrida
  completa ya mostraba LG+R4 entre los mejores por BIC. Con el cambio eligió LG+F+R4 y toda la corrida tardó 47,6 min.
- **Aprendizaje:** medir cuánto tarda cada paso antes de decidir si hay que cambiar el método.

**T22. Las lecturas Nanopore bajaban muy lento desde ENA** (2026-12-01)
- **Qué pasó:** los dos archivos de lecturas largas (~650 MB cada uno) bajaban de ENA a 70-300 KB/s: entre 40 minutos y más de 2 horas por archivo.
- **Causa:** la velocidad del servidor de ENA hacia este equipo (por HTTPS y por FTP fue igual de lenta: 25 KB/s en una prueba de 12 s).
- **Solución:** NCBI tiene un servicio que entrega el FASTQ directo (`trace.ncbi.nlm.nih.gov/Traces/sra-reads-be/fastq`): ~2 MB/s y con las
  calidades reales (no las simplificadas de "SRA Lite"). Como no es el mismo archivo que el de ENA, el MD5 de ENA no sirve. Por eso
  `scripts/descargar_lecturas_largas.sh` comprueba que lleguen las lecturas y las bases que publica ENA. La otra opción, AWS (18 MB/s),
  entrega formato SRA y pedía instalar sra-tools.
- **Aprendizaje:** medir la velocidad de cada fuente unos segundos antes de una descarga grande.

**T23. Flye se quedó sin memoria en la etapa de consenso** (2026-12-01)
- **Qué pasó:** primera corrida con lecturas largas (`corridas/prueba_lecturas_largas/`, 8 hilos). La etapa 1 de Flye (disjointigs) terminó
  en 33 min y usó como máximo 1,25 GB. A los 2 min de la etapa 2 (consenso) Flye se detuvo: "Looks like the system ran out of memory".
- **Causa:** en el consenso, Flye abre **un proceso por hilo** y cada uno carga sus datos ("One of the processes exited with code: -9", es decir,
  el sistema lo mató por falta de memoria). Además, VS Code y Claude Code ocupaban ~1,5 GB de RAM y el swap de 1 GB estaba lleno.
- **Cómo se confirmó:** se retomó Flye donde quedó (`--resume`, sin repetir los 33 min de la etapa 1): con 4 hilos también se quedó sin memoria
  (a los 7 min); con 2 hilos pasó y terminó en 5,7 min, máximo 1,26 GB.
- **Solución:** `correr_flye_por_partes` en `ifph.py`. La etapa de ensamblaje va con todos los hilos (`--stop-after assembly`) y el resto con
  `config.HILOS_FLYE_CONSENSO = 2` (`--resume`). Confirmado con R28: 37,8 min y máximo 1,26 GB para la corrida entera.
- **Otro error mío en el camino:** la primera versión de `correr_flye_por_partes` no creaba la carpeta `trabajo/ensamblaje/` y Flye falló al
  arrancar (el módulo de IFPH sí la creaba). Se arregló y se agregó una prueba con un Flye de mentira que revisa las opciones de cada parte.
- **Aprendizaje:** que una etapa quepa en memoria no quiere decir que quepan las siguientes; hay que medir el pico de todo el programa.

## 3. Decisiones

**D1. Cómo leer `ani.tsv` y `blast.tsv`** (2026-11-19)
Vienen separados por tabulaciones y sin encabezado. Los leo con `sep="\t"`, `header=None` y `names=[...]`.
Claude probó las tres formas con `ani.tsv`, que tiene 17 líneas:

| Cómo se lee | Forma | Problema |
| --- | --- | --- |
| `pd.read_csv(ruta)` | (16, 1) | todo queda en una columna |
| `pd.read_csv(ruta, sep="\t")` | (16, 5) | la primera fila se vuelve encabezado y se pierde un dato |
| con `sep`, `header=None` y `names` | (17, 5) | correcto |

Lo peligroso del segundo caso es que no da error. Por eso siempre reviso `shape`.

**D2. Listas de columnas escritas en el notebook** (2026-11-19)
Escribí las listas de columnas en el notebook y no las importé de `config.py`. Importar `config` desde `notebooks/` necesita un truco con rutas. En el Paso 2, dentro de `src/`, usaré las de `config.py`.

**D3. `controles.csv` y `metadatos.csv` se muestran completos** (2026-11-28)
Tienen 2 y 4 filas. Los muestro enteros en vez de usar `head()`.

**D4. El árbol se lee con `Bio.Phylo`** (2026-11-28)
El Newick no es una tabla, así que pandas no sirve. Uso Biopython (módulo 7 del curso).

**D5. Commits separados** (2026-11-19)
Hago un commit para cambios de documentación y otro para cada paso de `PLAN.md`.

**D6. Ritmo de trabajo** (2026-11-28)
Para avanzar más rápido, Claude escribe el código y las notas y me explica qué hacen. Yo corrijo la redacción.

**D7. Cambiar la regla 4 de `CLAUDE.md`** (2026-11-28)
La regla 4 decía "Déjame participar: propón que yo escriba una parte". Chocaba con D6 y con mis reglas nuevas
("dime qué hacer, por qué y cómo"). Claude me dio dos opciones:

| Opción | Ventaja | Desventaja |
| --- | --- | --- |
| A. Reemplazar la regla 4: Claude escribe y explica, yo reviso | `CLAUDE.md` no se contradice; avanzo más rápido | practico menos escribiendo código desde cero |
| B. Dejar las dos reglas | practico de vez en cuando | el archivo se contradice |

Elegí la A.

**D8. Commits sin pedir permiso** (2026-11-28)
Claude hace los commits y el push sin preguntarme, pero me avisa qué subió y con qué mensaje.
Así no se frena el trabajo. Sigue preguntando antes de instalar paquetes, borrar archivos o cambiar algo ya decidido.
Claude cambió la línea en "Reglas de trabajo" de `CLAUDE.md`. El sistema de permisos de Claude Code no le dejó editar
la regla 7, que decía "Hago yo el commit o te pido que lo hagas". Yo edité la regla 7 a mano el mismo día.

**D9. Notas del notebook en mi estilo** (2026-11-28)
Las notas que Claude ya escribió en `01_exploracion.ipynb` se quedan como están. Las notas nuevas las escribe en mi estilo:
primera persona y frases cortas.

**D10. Cómo decide `cargar_corrida` la forma de leer cada archivo** (2026-11-28)
Recorro `config.ARCHIVOS_CORRIDA` con un `for` y uso `if/elif` según la clave del archivo.
Claude escribió el código. Consideró otra opción: guardar en `config.py` un diccionario con el separador y las columnas de cada archivo.

| Opción | Ventaja | Desventaja |
| --- | --- | --- |
| `if/elif` por archivo (la que usé) | se lee fácil; usa lo del módulo 2 | si llega un archivo nuevo hay que agregar otra rama |
| diccionario de opciones en `config.py` | más corto y fácil de extender | más difícil de entender al empezar |

Los nombres de columnas sí salen de `config.py` (`COLUMNAS_ANI`, `COLUMNAS_BLAST`), como planeé en D2.

**D11. Qué revisa la carga y qué revisa la validación** (Paso 3, 2026-11-28)
- `cargar_corrida` revisa la **estructura**: que el archivo exista, no esté vacío y tenga las columnas acordadas.
  Si algo falla, lanza `ArchivoInvalidoError` y se detiene. Sin estructura correcta no se puede armar la tabla.
- `validar_corrida` revisa el **contenido**: porcentajes entre 0 y 100, e ID y plataformas de `metadatos.csv`.
  Devuelve todos los errores y advertencias juntos, para verlos de una vez.

Claude propuso este reparto. Sale de lo que pide `pruebas/casos_error/README.md`: el archivo vacío y las columnas faltantes detienen la corrida.

**D12. Contar las columnas antes de ponerles nombre** (Paso 3, 2026-11-28)
En los TSV sin encabezado primero cuento las columnas y después les pongo nombre. Claude lo comprobó con `blast_columnas_faltantes.tsv`:

| Cómo se lee | Forma | Qué pasa |
| --- | --- | --- |
| con `names` (8 nombres) | (2, 8) | pandas rellena las 3 columnas que faltan con `NaN`, sin avisar |
| sin `names` | (2, 5) | se ve que faltan columnas |

**D13. Lista de plataformas conocidas en `config.py`** (Paso 3, 2026-11-28)
Agregué `PLATAFORMAS_CONOCIDAS = ["Illumina", "Nanopore", "PacBio"]`. Salen de los datos de prueba.
Una plataforma distinta da advertencia, no error. *Pendiente:* confirmar la lista con bioinformática.

**D14. `pytest.ini` en la raíz** (Paso 3, 2026-11-28)
Sin él, `pytest` no encuentra `config.py` (el mismo problema de T7). El archivo le dice que las pruebas están en `pruebas/`
y que busque los módulos desde la raíz (`pythonpath = .`).

**D15. Cómo limpio los nombres de BLAST** (Paso 4, 2026-11-28)
Uso una expresión regular que toma las **dos primeras palabras** (género y especie) y, si aparece, el patovar después de `pv.`.
Lo demás (la cepa, `str. SIM-85`) se descarta. Claude escribió el patrón: `^(\w+ [\w.]+)(?: pv\. (\w+))?`.
- `[\w.]+` acepta el punto, para que `Pseudomonas sp. SIM-X7` quede como `Pseudomonas sp.`.
- Otra opción era borrar todo desde `str.` en adelante. La descarté: `Pseudomonas sp. SIM-X7` no trae `str.` y la cepa se quedaba pegada.

**D16. Dos funciones más en `limpieza.py`** (Paso 4, 2026-11-28)
El esqueleto tenía 3 funciones. Claude agregó dos:
- `traducir_sinonimo`: busca el nombre en la tabla de sinónimos, con o sin patovar.
- `normalizar_blast`: agrega a la tabla de BLAST las columnas `especie` y `patovar`, ya limpias. Devuelve una copia y no cambia la tabla original.

Separar `muestra` y `gen` de `qseqid` lo dejo para el Paso 6, como dice `PLAN.md`.

**D17. El margen se mide contra otra especie, no contra la segunda referencia** (Paso 5, 2026-11-28)
En M01 la segunda referencia (REF_Xeu_01, 98,71 %) es la misma especie que la primera. Si comparara con ella, el margen sería
0,23 y parecería una identificación dudosa. Por eso comparo con la mejor referencia de **otra** especie
(*X. vesicatoria*, 88,10 %): margen de 10,84. Así lo pide también `RESULTADOS_ESPERADOS.md`.

**D18. "Supera el umbral" exige dos cosas** (Paso 5, 2026-11-28)
ANI ≥ 95 % (`UMBRAL_ANI`) **y** fracción mapeada ≥ 0,50 (`MIN_FRACCION_MAPEADA`). Un ANI alto sobre poco genoma no es confiable.
Con los datos de prueba la fracción mínima es 0,71 (M04), así que esta segunda condición no cambia ningún resultado todavía.

**D19. El mejor hit de cada gen es el de mayor `bitscore`** (Paso 6, 2026-11-28)
Ordeno por `bitscore` de mayor a menor y me quedo con la primera fila de cada (muestra, gen) con `drop_duplicates`.
Uso el `bitscore` y no el `pident`, porque también tiene en cuenta el largo del alineamiento.
En M03 *rpoB* los dos primeros hits están muy cerca: *X. euvesicatoria* (7290) y *X. vesicatoria* (7262).
Gana *X. euvesicatoria* por 28 puntos.

**D20. Hay "especie por genes" solo si más de la mitad de los genes coincide** (Paso 6, 2026-11-28)
Si ninguna especie tiene mayoría, `especie_genes` queda vacía (`None`). Claude lo propuso por M04: sus tres genes dan tres
especies distintas (1 de 3 cada una). `Counter.most_common` elegiría una de ellas solo por el orden, y eso daría una especie sin respaldo.
Con 3 genes, la mayoría es 2 de 3.

**D21. Cómo encuentro el vecino más cercano en el árbol** (Paso 7, 2026-11-28)
Subo por el árbol desde la muestra hasta el primer clado que contiene alguna referencia. Dentro de ese clado, el vecino es
la referencia con menor distancia (suma de largos de rama), y el bootstrap es el de ese clado. Claude escribió el código.

| Opción | Ventaja | Desventaja |
| --- | --- | --- |
| Primer clado con referencias (la que usé) | respeta la forma del árbol: el vecino es del grupo hermano | un poco más larga de programar |
| Solo la referencia con menor distancia en todo el árbol | más corta | una referencia de otro grupo con ramas cortas podría ganar |

Con los datos de prueba las dos dan el mismo vecino para las 5 muestras.

**D22. La figura del árbol** (Paso 7, 2026-11-28)
Uso `Phylo.draw` con la muestra en rojo (`label_colors`). Muestra el bootstrap en cada clado. Quité los números del eje
vertical porque solo son posiciones de dibujo. Las figuras van a `resultados/`, que no se sube a GitHub (se regeneran).

**D23. Cómo interpreto la regla del nivel de confianza** (Paso 8, 2026-11-28)
La regla de `docs/flujo_programacion.md` deja tres huecos. Claude los llenó así y me lo explicó. El 2026-11-28 decidí dejarlos como Claude recomendó.

| Hueco | Cómo quedó | Otra opción | Cambia algún resultado de prueba |
| --- | --- | --- | --- |
| Árbol con bootstrap < 70 | no cuenta como evidencia (ni a favor ni en contra) | contarlo como discrepancia | no (M04 ya es baja por el ANI) |
| Especie cuando la confianza es baja y el ANI no pasa | sin especie (`None`); el motivo dice la más cercana | dar la especie más cercana (*P. fluorescens* en M04) | no cambia el nivel, sí lo que diría el reporte |
| ANI bajo el umbral pero genes y árbol coinciden | baja (la regla dice "ANI bajo el umbral" → baja) | media, como cuando no hay ANI | no ocurre en los datos de prueba |

Si el ANI pasa, la especie final siempre es la del ANI, porque el ANI pesa más.

**D24. El motivo se escribe en texto** (Paso 8, 2026-11-28)
Cada muestra lleva un motivo con las tres evidencias separadas por `;`. Si un gen discrepa, el motivo lo nombra
(M03: "rpoB: *X. euvesicatoria*"). Los números van con coma decimal (98,94 %) porque el reporte es en español.

**D25. Cuándo pasa cada control** (Paso 9, 2026-11-28)
La corrida es **válida** solo si pasan todos los controles. Claude propuso estas condiciones:

| Control | Pasa si | Por qué |
| --- | --- | --- |
| Positivo | da la especie esperada **y** con confianza alta | es una cepa conocida y limpia: con menos de alta, algo falló en la corrida |
| Negativo | no se identifica ninguna especie | no debería haber bacteria |

Si falta el resultado de un control positivo, no pasa. Reutilizo `identificar_muestras` del Paso 8: los controles pasan por las mismas funciones que las muestras.
El patovar esperado del control todavía no se revisa, porque el patovar se calcula en el Paso 10. Resuelto en el Paso 10:
si la tabla de resultados trae la columna `patovar`, el control positivo también tiene que dar el patovar esperado.

**D26. Con qué perfiles comparo los genes de virulencia** (Paso 10, 2026-11-28)
- Antes de comparar quito los genes con cobertura < 80 % (`MIN_COBERTURA_VIRULENCIA`). Por eso *xopQ* de M03 (42 %) no cuenta.
- Comparo solo con los perfiles de la especie que dio el Paso 8. Si la muestra no tiene especie (M04, CTRL_NEG) o su especie
  no está en `hospedantes.csv`, comparo con **todos** los perfiles. Claude lo propuso así porque la tabla esperada dice que el mejor
  Jaccard de M04 es 0,5, y ese valor sale de compararla con el perfil de *P. cichorii*, que no es su especie.
- Si el mejor Jaccard es < 0,6 (`MIN_JACCARD`), el patovar queda "no determinado".

**D27. Qué significa un patovar vacío** (Paso 10, 2026-11-28)
`patovar` vacío (`None`) puede significar dos cosas. Las distingo con la columna `patovar_determinado`:

| `patovar` | `patovar_determinado` | Significado | Ejemplo |
| --- | --- | --- | --- |
| vacío | sí (Jaccard ≥ 0,6) | el perfil más parecido es el de la especie, que no tiene patovar | M03 (0,75) |
| vacío | no (Jaccard < 0,6) | ningún perfil se parece lo suficiente: no determinado | M04 (0,5) |

**D28. Qué valores resumo en la estadística de la corrida** (Paso 11, 2026-11-28)
`PLAN.md` pide media, mínimo y máximo del ANI y de la identidad. Claude armó tres filas y agregó desviación estándar y mediana (módulo 4):

| Medida | Qué valores entran | Por qué |
| --- | --- | --- |
| ANI, todas las comparaciones | las 17 filas de `ani.tsv` | muestra cómo se reparten los ANI de la corrida (es la del histograma) |
| ANI, mejor referencia por muestra | 5 valores, uno por muestra | es el ANI que se usa para decidir la especie |
| Identidad BLAST, mejor hit por gen | 15 valores (5 muestras × 3 genes), después del filtro | es la identidad que se usa en el Paso 6 |

Los controles entran en el resumen porque son parte de la corrida. El código va en un módulo nuevo, `src/estadistica.py`
(`PLAN.md` no decía en qué archivo ponerlo).

**D29. Cómo dibujo el histograma** (Paso 11, 2026-11-28)
Claude siguió una guía de visualización: una sola serie en azul, barras de 1 punto de ANI (80 a 100 %), una línea punteada
en el umbral con su etiqueta escrita al lado (sin leyenda, porque hay una sola serie) y rejilla y ejes muy suaves.

**D30. Qué lleva el reporte y dónde se guarda** (Paso 12, 2026-11-28)
Un reporte por cada muestra de `metadatos.csv` (M01 a M04), en `resultados/<muestra>/`: `reporte.json`, `reporte.html` y `arbol.png`.
Los controles no llevan reporte propio: su resultado aparece en la sección "Controles de la corrida" de cada reporte.
Secciones del HTML: avisos, resultado (especie, patovar, confianza y motivo), datos de la muestra, evidencias (ANI, genes, árbol, con la figura),
genes de virulencia, enfermedad y manejo (de `hospedantes.csv`), controles y una nota final de que el reporte no reemplaza el diagnóstico de laboratorio.
Claude diseñó la plantilla (`plantillas/reporte.html`) con estilo de documento formal y la revisó con capturas de M01 y M04.

**D31. Avisos que muestra el reporte** (Paso 12, 2026-11-28)

| Aviso | Cuándo sale | En los datos de prueba |
| --- | --- | --- |
| Resultados no confiables | la corrida no es válida | nunca (la corrida es válida) |
| No se pudo asignar especie | `especie_final` vacía | M04 |
| Especie fuera de la base de conocimiento | hay especie pero no está en `hospedantes.csv` | nunca |
| Patovar no determinado | Jaccard < 0,6 | M04 |
| Hospedante no registrado | el hospedante de origen no aparece en `hospedantes.csv` | M04 (papa) |
| Información ilustrativa | la fuente de `hospedantes.csv` dice "ILUSTRATIVO" | M01, M02, M03 |

El aviso de papa cubre lo que pide `RESULTADOS_ESPERADOS.md` para M04 ("hospedante (papa) no registrado").

**D32. `calcular_resultados` en `reporte.py`** (Paso 12, 2026-11-28)
El reporte necesita los resultados de todas las etapas. Claude agregó `calcular_resultados`, que corre identificación, controles
(con especie y patovar) y virulencia sobre una corrida ya cargada. En el Paso 13, `solanascan.py` la va a reutilizar.

**D33. Cómo se comporta `solanascan.py` ante problemas** (Paso 13, 2026-11-28)

| Situación | Qué hace | Por qué |
| --- | --- | --- |
| Archivo que falta, vacío o con columnas de menos | imprime el error, **se detiene** y devuelve código 1, sin crear nada | sin estructura correcta no se puede leer la corrida (D11) |
| Errores de contenido (valores fuera de rango, ID que no existe) | imprime todos los errores, **se detiene** y devuelve código 1 | un reporte con datos malos sería engañoso |
| Advertencias (plataforma no reconocida) | las imprime y **sigue** | no cambian la identificación |
| Controles que fallan | **sigue** y genera los reportes con un aviso | así lo dice `docs/flujo_programacion.md` ("control fallido: sigue, con aviso en el reporte") |

Uso `try/except ArchivoInvalidoError` para atrapar solo los errores de datos; otros errores (un fallo del programa) se ven completos.
`main` recibe los argumentos como lista para poder probarlo con `pytest`. Además de los reportes, Claude agregó
`resultados_muestras.csv`, con una fila por muestra y control (especie, confianza, motivo, patovar y Jaccard).

**D34. Interfaz web con Streamlit** (Paso 14, 2026-11-28)
`PLAN.md` pedía decidir entre Streamlit y PyScript. Claude me dio las opciones:

| | Streamlit | PyScript |
| --- | --- | --- |
| Ventajas | reutiliza el código de `src/` casi sin cambios; trae botones para subir archivos y tablas | se publica gratis como página estática |
| Desventajas | hay que instalar un paquete nuevo; para publicarla se necesita un servidor | Biopython y Jinja2 en el navegador son difíciles; leer carpetas locales es limitado |

Elegí **Streamlit** (la recomendación de Claude). Le di permiso para instalarla: versión 1.65.0 en `.venv`, agregada a `requirements.txt`.

**D35. Cómo funciona la app** (Paso 14, 2026-11-28)
- Se puede usar con los datos de prueba o **subiendo la carpeta** de una corrida (`accept_multiple_files="directory"`).
- Los archivos subidos se copian a una carpeta temporal y se leen con las mismas funciones de `src/`. La carpeta se borra sola al terminar.
- Muestra el estado de la corrida, la tabla de resultados, el reporte de la muestra elegida (con botones para descargar el HTML y el JSON) y la estadística con las dos figuras.
- La figura del árbol ahora va **dentro** del HTML del reporte (base64). Así el reporte descargado funciona solo, sin el archivo `arbol.png` al lado.
- El reporte se muestra con `st.iframe`. La documentación advierte no pasarle HTML no confiable. Aquí el HTML sale de nuestra plantilla y
  Jinja2 escapa los valores de los archivos (`autoescape=True`), así que un texto raro en un CSV no se vuelve código.

**D36. Rediseño del reporte y de la app: primero el resultado** (2026-11-28)
Le pedí a Claude que el reporte y la app fueran más amigables, coloridos y didácticos, que el resultado se viera desde el inicio
sin bajar mucho, y que toda la información siguiera ahí para quien quiera revisarla. Claude hizo esto:

| Parte | Antes | Ahora |
| --- | --- | --- |
| Inicio del reporte | título y tabla | tarjeta grande con especie, patovar, enfermedad, medidor de confianza de 3 segmentos y una frase resumen en lenguaje sencillo |
| Evidencias | una tabla de texto | 4 tarjetas de color (ANI, genes, árbol, virulencia) con barras que muestran dónde queda el umbral, y un ícono y texto de estado |
| Manejo | tabla | sección "¿Qué hacer?" con lista de pasos, síntomas y hospedantes (resaltado el de la muestra) |
| Detalle técnico | todo abierto | secciones plegables (motivo, evidencias con el árbol, genes, datos de la muestra, controles y un glosario) |
| App | todo en una columna | controles en la barra lateral; arriba, una tarjeta por muestra con su color de confianza y un botón "Ver reporte"; el detalle en 4 pestañas |

Los colores de estado (verde, ámbar, rojo) siempre van con ícono y texto, para que no dependan solo del color.
Para las barras y tarjetas, Claude agregó a `reporte.py` las funciones `tarjetas_resumen` y `frase_resumen`.
*Pendiente:* fotos de síntomas. La columna `foto` de `hospedantes.csv` está vacía, y las fotos necesitan fuente y licencia; no se inventan.

**D37. Modo tolerante: seguir con lo que haya (alternativas A + B)** (2026-11-28)
Quería que el usuario reciba información aunque esté incompleta, en vez de solo un error. Claude me dio 4 alternativas:

| Opción | Qué hace |
| --- | --- |
| A. Evidencia faltante = "sin datos" | un archivo que falta, está vacío o tiene columnas de menos no detiene; esa evidencia queda vacía |
| B. Descartar solo la fila mala | un valor imposible o que no es número quita esa fila; un ID que no coincide quita esa fila de metadatos |
| C. Sugerir correcciones | proponer "¿quisiste decir M01?" (más complejo; corregir sin preguntar sería peligroso) |
| D. Detenerse, con mejor guía | como antes |

Elegí **A + B**. Así quedó:
- El modo tolerante es el normal en `solanascan.py` y el único en la app. `python solanascan.py --estricto` hace lo de antes (D33).
- Cada reporte muestra un recuadro **"Reporte con datos incompletos"** con lo que faltó o se descartó.
- La confianza no se fuerza: la regla del Paso 8 ya baja el nivel cuando falta una evidencia.
- Sin `referencias.csv` no se sabe la especie del ANI ni del árbol, así que solo quedan los genes.
- Sin `controles.csv` la corrida queda **"no evaluada"** (un estado nuevo, además de "válida" y "no confiable").
  Las muestras de control se tratan como muestras normales, porque sin ese archivo no hay cómo saber que son controles.
- Si una muestra está en los análisis pero no en `metadatos.csv`, igual sale su reporte, con el aviso de que no tiene datos de origen.

Al probar aparecieron dos efectos que Claude no había previsto: sin virulencia, el control positivo fallaba por no tener patovar; y sin BLAST,
fallaba por no llegar a confianza alta. Claude cambió los controles para que se juzguen **solo con lo que se pudo medir**: sin virulencia no se
les pide el patovar, y si falta una evidencia de especie no se les exige "alta" (sí la especie correcta). El motivo del control lo dice.
*Pendiente:* avisar a Sebastián y Valentina, porque cambia lo que decía `pruebas/casos_error/README.md` (ya actualizado con los dos modos).

**D38. `pct_identidad` puede ir vacío en `virulencia.tsv`** (Paso 15, 2026-11-30)
IFPH lo pidió: los sistemas de secreción (TXSScan) no dan porcentaje de identidad. Claude me dio dos opciones:
aceptarlo solo en esa columna, o exigir un número. Elegí **aceptarlo solo en esa columna** (la recomendación de Claude).
Exigir un número obligaría a IFPH a inventar un valor. `pct_cobertura` sigue siendo obligatoria, porque sin ella no se sabe si el gen está completo.
Un texto que no es número ("abc") sigue siendo un error. Con la corrida de IFPH, M01 pasa de 1 gen (Jaccard 0,20) a 2 genes (Jaccard 0,17).

**D39. El patovar se acepta con o sin "pv."** (Paso 15, 2026-11-30)
IFPH escribe `pv. tomato` y nosotros `tomato`. Elegí **aceptar las dos y quitar el "pv." al limpiar** (la recomendación de Claude),
en vez de pedirle a IFPH que cambie. Así no se rompe si a alguien se le olvida. `limpiar_patovar` y `normalizar_patovares` (en `src/limpieza.py`)
se aplican a `referencias.csv` (patovar) y `controles.csv` (patovar_esperado) al empezar `calcular_resultados`.
Prueba: con "pv." en los dos archivos, la corrida de prueba da exactamente lo mismo.

**D40. Respuestas a IFPH sobre los otros dos puntos** (2026-11-30)
- Controles: IFPH va a cambiar su flujo para correr CTRL_POS y CTRL_NEG con las muestras.
- Varias muestras: SolanaScan ya las acepta en los mismos archivos. Listo, sin cambios.

**D41. Genes de virulencia: nombres sin mayúsculas y Jaccard solo con los genes de los perfiles** (2026-11-30)
Con PHI-base aparecieron dos problemas en SolanaScan:
- Los nombres no coinciden: PHI-base escribe `Hopab2__Avrptob` (alias separados por `__`) y `hospedantes.csv` escribe `avrPtoB`.
  `nombres_de_gen` los pasa a minúsculas, separa los alias y quita lo que va entre paréntesis.
- DIAMOND encuentra unos 380 genes por muestra (reguladores, metabolismo...). Jaccard divide por la unión, así que con 380 genes y un perfil
  de 5 nunca pasaría de 0,02, aunque estén los 5. Ahora se cuentan solo los genes que aparecen en algún perfil de `hospedantes.csv`.
Con los datos simulados no cambia nada (las 68 pruebas siguen pasando). El reporte muestra primero los genes de los perfiles y deja la lista
completa en un desplegable; el mapa de calor también se limita a esos genes si hay más de 40. (Lo decidió Claude; lo pongo a mi revisión.)

**D42. Cómo se unieron los proyectos** (2026-11-30)
- **Dónde:** rama `ifph` en mi repositorio `solanascan`. El repositorio de IFPH (`sebastiancorrea33/IFPH`) responde 404 con mi cuenta
  (es privado y no soy colaborador), así que ahí no se podía.
- **Nombre:** el proyecto unido se llama IFPH (README, `ifph.py`), como pedí.
- **Un solo `config.py`:** los dos tenían las mismas columnas del contrato; se agregó la parte de IFPH abajo.
- **Carpetas:** `modules/` y `tests/` (IFPH) junto a `src/` y `pruebas/` (SolanaScan). `pytest` corre las dos.
- **Programa principal:** `ifph.py` reemplaza al `main.py` de IFPH y llama a `solanascan.py` al final. `solanascan.py` sigue funcionando solo.
- **Entrada:** un `muestras.csv` con genoma **o** lecturas por muestra, que también da `metadatos.csv`. Los controles van como una muestra más.
- **Varias muestras:** fastANI con `--ql`, todas en un solo `ani.tsv` (era un pendiente del LEEME de IFPH).
- **Programas:** autoricé descargar fastANI 1.34 y `datasets` (ejecutables sueltos en `~/bioinformatica/software/`). Lo demás ya estaba instalado
  con `apt` (blastn 2.12, MAFFT 7.490, IQ-TREE 2.0.7, DIAMOND 2.0.14, SPAdes 3.13.1, fastp 0.20.1, FastQC). No se instaló conda.

**D43. Árbol: MLSA por defecto y GToTree opcional** (2026-11-30)
Claude me dio a elegir entre MLSA (gyrB, rpoD y rpoB con MAFFT + IQ-TREE, todo ya instalado), GToTree (172 genes, necesita conda), o los dos.
Elegí **los dos**: MLSA por defecto y `--arbol gtotree` si hay conda. El árbol se enraíza en el punto medio (T12).

**D44. De dónde salen los genes marcadores de `blast.tsv`** (2026-11-30)
El `correr_blastn` de IFPH buscaba marcadores en el genoma, pero el `qseqid` salía con el nombre del marcador, no `M01|gyrB` como pide el contrato.
Claude hizo esto: (1) busca gyrB, rpoD y rpoB en cada genoma con blastn (dc-megablast), usando como plantillas los de DC3000 y 85-10, y recorta
la región; (2) compara los genes de cada muestra con los de las 14 referencias. `sscinames` se llena con `referencias.csv`. Los mismos genes sirven
para el árbol MLSA. Limitación: las referencias son las mismas del ANI, así que las dos evidencias no son del todo independientes.

**D45. PHI-base solo con *Pseudomonas* y *Xanthomonas*** (2026-11-30)
El `main.py` de IFPH pedía una base "phibase_bacterias", pero no venía cómo hacerla. Claude la filtró a los dos géneros del proyecto
(875 de 10 011 proteínas) con `preparar_phibase`. Se puede cambiar en una línea.

**D46. Perfiles de patovar calculados con PHI-base** (2026-12-01)
Lo pedí yo. Claude escribió `scripts/calcular_perfiles.py`:
1. DIAMOND + PHI-base (la misma búsqueda de `ifph.py`) en los 37 genomas de entrenamiento.
2. Para cada fila de `hospedantes.csv`: un gen entra si está en ≥ 80 % de los genomas del grupo y en ≤ 20 % de los genomas para comparar
   (otros patovares de la misma especie; para *X. vesicatoria* y *P. cichorii*, otras especies del mismo género). Hasta 8 genes.
3. Si no sale ninguno: regla de respaldo, comparar solo con los patovares de esa especie que están en `hospedantes.csv`. Solo hizo falta para
   perforans, que tiene 2 genomas.

| Fila | Antes (ilustrativo) | Ahora (PHI-base) |
| --- | --- | --- |
| *X. euvesicatoria* pv. euvesicatoria | hrpG;hrpX;xopD;avrBs1;avrBs2 | avrrxo1;pgla;wxcb;xopo;avrrxv;xopak;xope2;xopj |
| *X. euvesicatoria* pv. perforans | hrpG;hrpX;xopD;avrXv3;xopJ4 | amya;eadm;gigx7;hrpe3;pmt;stos |
| *X. vesicatoria* | hrpG;hrpX;avrBs2;xopQ | cbsa;hopg1;prop;rcsa;xoc_4190 |
| *X. hortorum* pv. gardneri | hrpG;hrpX;avrHah1;xopQ | avra;avrrpm1;fha1;xopj;xrp2 |
| *P. syringae* pv. tomato | hrpL;avrPto;avrPtoB;hopM1;cfa6 | cor;hopab2;hopo1-1;hopo1-3;hops1;hopt1-2;pxo_rs02690;raxr |
| *P. cichorii* | hrpL;hopM1 | ccon2;fiua;kdpe;pa14_66100;pa4429;pa4430;pa4431;phor |

Detalle, gen por gen: `docs/perfiles_virulencia.md`. Los textos de enfermedad y manejo siguen siendo ilustrativos; la columna `fuente` lo dice.
Limitaciones: pocos genomas por grupo (2 a 5); varios de gardneri son del mismo estudio; las etiquetas no están verificadas con literatura;
el perfil de *P. cichorii* tiene genes comunes (metabolismo), no de virulencia, porque lo que lo separa de otras *Pseudomonas* no son efectores.

Dos ajustes en SolanaScan que hicieron falta (los decidió Claude; los pongo a mi revisión):
- El Jaccard usa solo los genes de los perfiles **de la especie** de la muestra (antes, de todos). El perfil de *P. cichorii* tiene genes que casi
  todas las bacterias tienen y bajaba el Jaccard de todas las *Xanthomonas*: M09 tenía los 8 genes de su perfil y daba 0,53.
- Los datos simulados se diseñaron con los perfiles viejos: quedaron en `datos/referencia/hospedantes_simulado.csv`. `solanascan.py` lo usa
  solo con `corrida_prueba` (o con `--hospedantes`); las pruebas lo usan con `pruebas/conftest.py`. Así `RESULTADOS_ESPERADOS.md` sigue valiendo.

**D47. Bootstrap del clado de la especie** (2026-12-01)
Con 3 genes, las cepas de una misma especie son casi idénticas. El clado pequeño (muestra + referencia más cercana) tenía apoyo 33, 20 o
ninguno (M13 y M14 son idénticas: IQ-TREE no da apoyo a esa rama), aunque la muestra estuviera, con apoyo 100, dentro del grupo de su especie.
Eso bajaba M09, M10, M11, M13 y M15 a confianza media. Ahora `vecino_mas_cercano` sube por el árbol mientras las referencias del clado sean de una
sola especie y usa el apoyo del clado más grande. El vecino sigue siendo la referencia más cercana. En los datos simulados solo cambia CTRL_POS:
de 98 a 100 (sigue en alta); actualicé `test_filogenia.py` y `RESULTADOS_ESPERADOS.md`. (Lo decidió Claude; a mi revisión.)

**D48. Carpetas para correr solo SolanaScan** (2026-12-01)
En `datos/entrada/`: `corrida_prueba/` (simulada), `corrida_6_muestras/` y `corrida_22_muestras/` (los 7 archivos de las corridas reales;
son datos públicos, por eso sí se suben) y `errores/` (7 carpetas hechas con `scripts/crear_corridas_con_error.py` sobre la de 22, con `LEEME.md`).
Las carpetas de `~/corridas_con_error/` (del 2026-11-28, con datos simulados) quedan donde estaban.

**D49. Tarjeta de genes marcadores: con qué referencia encajan** (2026-12-01)
Lo pedí yo: en vez de "3 de 3", el reporte dice qué genes tiene la muestra y con qué referencia encajan
("gyrB · rpoB · rpoD — Encajan con Pseudomonas syringae pv. tomato (REF_Pst_01)"). Y si la referencia tiene un gen que la muestra no,
baja la certeza. Cómo lo hizo Claude (`especie_por_genes` en `src/identificacion.py`): guarda `genes_encajan`, `referencia_genes`
(de `sseqid` = `REF_Pst_01|gyrB`; con los datos simulados, el nombre de `sscinames`) y `genes_faltantes` (genes que se buscaron en la
corrida, según `blast.tsv`, y que la muestra no tiene). Si hay faltantes, los genes ya no cuentan como completos y la confianza no
puede ser alta. Los datos simulados no cambian (ninguna muestra tiene faltantes). Las referencias de IFPH tienen los tres genes, por eso
"los genes buscados en la corrida" es lo mismo que "los genes que tiene la referencia". Prueba: `tests/test_integracion.py`.

**D50. Árbol legible: el género de la muestra, nombres de especie y árbol de muestras** (2026-12-01)
Lo pedí yo: "REF_..." no dice nada. Ahora:
- la figura de cada reporte muestra solo el grupo del género de la muestra (`subarbol_del_genero`), con las referencias como
  "P. syringae pv. tomato · REF_Pst_01", la muestra en rojo y las otras muestras en gris (con su especie);
- debajo, la tabla "Referencias más cercanas": las 3 de mayor ANI, con su especie, ANI y distancia en el árbol (`referencias_cercanas`);
- `reportes/arbol_muestras.png`: solo las muestras (se podan referencias y controles), coloreadas por género. No lleva bootstrap porque
  al podar los grupos cambian. También está en la pestaña de estadística de la app.

**D51. App del flujo completo** (2026-12-01)
Lo pedí yo antes del pull request. `app.py` tiene tres modos: flujo completo (subir FASTA o FASTQ), solo SolanaScan (prueba, ejemplos,
errores o subir) y ver corridas. Decisiones de Claude:
- `ifph.py` corre como **proceso aparte** (`subprocess.Popen`, `start_new_session`) y la página lee su registro cada 5 s
  (`st.fragment(run_every=5)`), porque el flujo tarda de 1 minuto a casi una hora y Streamlit vuelve a correr el script en cada clic.
- Las funciones de apoyo van en `src/flujo_app.py` para probarlas sin navegador (`tests/test_flujo_app.py`).
- Nueva opción `ifph.py --max-pares` (400 000 en la app) para que SPAdes quepa en 4 GB.
- `maxUploadSize = 2000` MB en `.streamlit/config.toml` (las lecturas pesan cientos de MB).
- La guía para usarla está en la carpeta de la presentación (`~/bioinformatica/presentacion/USO_APP.md`) y en `docs/GUIA_IFPH.md` (7b).

**D52. GToTree instalado, revisión de archivos y búsqueda de modelos limitada** (2026-12-01)
Yo elegí instalar Miniforge y el ambiente `gtotree` (la otra opción era solo desactivar GToTree en la app). Claude agregó la revisión del contenido
de los archivos (T20) y limitó ModelFinder para GToTree (T21). Para la búsqueda completa: `OPCIONES_IQTREE_GTOTREE = []` en `config.py`.

**D53. Lecturas largas con Flye, pensadas para un equipo de 4 GB** (2026-12-01)
Le pedí a Claude instalar Flye, conectarlo al flujo y buscar la forma más eficaz de que corra en este equipo (3,7 GB de RAM).
- **Instalación:** Flye 2.9.7 en su propio ambiente de conda (`flye`, ~280 MB), con el Miniforge de D52. `ifph.py` lo encuentra solo
  (`preparar_flye`) y agrega su carpeta al final del `PATH`, para no cambiar los demás programas.
- **Se usa el módulo de IFPH** (`modules/long_read_assembly.py`, de Sebastián y Valentina), sin cambiarlo.
- **`muestras.csv`:** dos columnas opcionales, `lecturas_largas` y `tecnologia_largas`. Los `muestras.csv` de antes siguen sirviendo.
  No cambia el contrato de datos (los 7 archivos).
- **Para que quepa en poca memoria:** antes de Flye se guardan solo las lecturas más largas (≥ 1000 pb, calidad ≥ Q8) hasta ~40x de un genoma
  de 6 Mb (240 Mb), como hace Filtlong. Opciones que se descartaron:

  | Opción | Ventaja | Desventaja |
  | --- | --- | --- |
  | Todas las lecturas | nada se pierde | más memoria y tiempo; con 140x no aporta más (lo que limita es el largo, no la cantidad) |
  | Las primeras N lecturas (como con Illumina) | simple | se pierden las lecturas largas que estén al final del archivo |
  | `--asm-coverage` de Flye | ya viene en Flye | Flye igual lee todo el archivo |
  | Instalar Filtlong | es el estándar | otro programa más; hace lo mismo que 60 líneas de Python |
  | **Las más largas hasta 40x (elegida)** | menos memoria, lecturas largas cierran el genoma | se pierden lecturas cortas, que casi no ayudan |

- **Modo de Flye:** si no se dice, se elige con la plataforma y la mediana de calidad (Nanopore ≥ Q13 → `--nano-hq`; si no, `--nano-raw`).
- **App:** un FASTQ que no termina en `_R1`/`_R2` se toma como lecturas largas, con plataforma Nanopore. Si Flye no está, la app no deja correr.
- **Sin pulido con medaka:** pide más memoria y otro ambiente. Queda como limitación (ver R28: algunos genes de virulencia salen cortados).
- **Flye en dos partes** (agregado después de T23): ensamblaje con todos los hilos y consenso y pulido con 2.

**D54. `environment.yml` y `requirements.txt` con todo lo que usa el flujo** (2026-12-01)
Le pedí a Claude revisar que estos dos archivos tuvieran todos los programas. Claude buscó en el código qué librerías se importan y qué
programas se llaman:
- **`requirements.txt`** ya tenía las 7 librerías que se usan (pandas, biopython, matplotlib, seaborn, jinja2, streamlit, pytest) y jupyter
  para los cuadernos. Solo se agregaron comentarios con la versión probada y `streamlit>=1.65`, porque `app.py` usa `st.fragment` y
  `width="stretch"`, que no existen en versiones viejas.
- **`environment.yml`** era el original de IFPH y no servía para el flujo completo:

  | Antes | Ahora | Por qué |
  | --- | --- | --- |
  | sin SPAdes, fastp ni FastQC | agregados | se usan para ensamblar lecturas Illumina |
  | sin bowtie2, samtools ni minimap2 | agregados | los usa el filtro de hospedante de IFPH y sus pruebas |
  | bakta, macsyfinder | quitados (anotados al final, con cómo instalarlos aparte) | `ifph.py` no anota; Bakta además pide una base de datos aparte |
  | sin librerías de Python | pandas<3, biopython, matplotlib, seaborn, jinja2, pytest, streamlit>=1.65 | un solo comando deja todo listo |
  | — | `environment_flye.yml` y `environment_gtotree.yml` | van en ambientes aparte (otro Python); `ifph.py` los busca por nombre |

- **Valentina hizo casi lo mismo** en el `main` de IFPH (commit `3e6750a`, 22:25): quitó Bakta y MacSyFinder y agregó SPAdes, fastp, FastQC
  y las librerías, con `pandas<3`. Claude usó el archivo de ella como base y le agregó bowtie2, samtools, minimap2, `streamlit>=1.65` y los
  comentarios. También puso `pandas<3` en `requirements.txt`: con Python 3.11 o más, pip ya instalaría pandas 3, con el que el código no
  se ha probado. Con Python 3.10, el de este equipo, pip solo llega a 2.3.3.
- **Cómo se comprobó:** `conda env create --dry-run` (resuelve sin instalar) para Linux, Mac Intel y Mac Apple Silicon: los tres archivos
  se resuelven en las tres plataformas. No se instaló el ambiente completo ni se hizo una corrida con él. Con conda llegan versiones más
  nuevas que las probadas con `apt` (IQ-TREE 3.1.4, SPAdes 4.3, BLAST 2.17).

**D55. Los textos de `hospedantes.csv` con fuente (ya no "ilustrativos")** (2026-12-01)
Le pedí a Claude revisar en literatura las recomendaciones de manejo y citarlas todas. Claude revisó también la enfermedad, los
hospedantes y los síntomas, porque son parte del mismo aviso de "ilustrativo".
- **Fuentes (12):** 11 artículos de PubMed y la guía de NC State Extension (Scherer et al. 2019). De Jibrin et al. 2022 y de Scherer et al.
  2019 se leyó el texto completo; de los demás, el resumen. Detalle, frases textuales y qué dato sale de cuál: `docs/fuentes_hospedantes.md`.
- **Cómo quedó:** cada recomendación de manejo lleva su cita entre paréntesis, así el reporte la muestra en cada viñeta. La columna `fuente`
  lista las referencias con su DOI, y como ya no empieza con "ILUSTRATIVO", el reporte deja de mostrar el aviso. No cambió el formato del archivo.
- **Lo que se corrigió porque no tenía fuente:**
  - "manchas grandes" en *X. gardneri* y "halo clorótico" en *X. vesicatoria*: no se encontraron síntomas propios de esas especies, así que
    se usan los de la mancha bacteriana;
  - los síntomas de *P. cichorii*.
- **Lo que se agregó porque las fuentes lo dicen:**
  - tratamiento de semilla, malezas solanáceas, no manipular plantas mojadas;
  - cobre con mancozeb solo preventivo, vigilar la resistencia al cobre, acibenzolar-S-metilo;
  - variedades resistentes de pimentón;
  - lechuga como hospedante de *P. cichorii*.
- **Decisiones de Claude que se pueden cambiar:**
  - no poner la estreptomicina que menciona Preston 2000: es un antibiótico, y hay cepas tolerantes (Adhikari et al. 2019);
  - el manejo de *P. cichorii* es **por analogía** con la peca bacteriana, porque no se encontró una guía propia, y así se dice en el archivo.
- **Límites:** fuentes de EE. UU. y África, no de Colombia; no se revisó el registro de productos ante el ICA; sin dosis.
- `hospedantes_simulado.csv` (el de los datos simulados) sigue siendo ilustrativo: lo usan las pruebas. Pasan las 106 pruebas de SolanaScan
  y de la integración.

## 4. Resultados y hallazgos

Todos salen de `notebooks/01_exploracion.ipynb` (ejecutado completo el 2026-11-28) y de los archivos de `corrida_prueba`.
Por ahora son observaciones de los datos. Los cálculos vienen en los Pasos 4 a 10.

**R1. Tamaño de cada archivo** (salida de `shape` en el notebook)

| Archivo | Filas | Columnas | Encabezado |
| --- | --- | --- | --- |
| `referencias.csv` | 7 | 3 | sí |
| `ani.tsv` | 17 | 5 | no |
| `blast.tsv` | 30 | 8 | no |
| `virulencia.tsv` | 20 | 6 | sí |
| `controles.csv` | 2 | 4 | sí |
| `metadatos.csv` | 4 | 5 | sí |
| `arbol.nwk` | 12 hojas | — | — |

**R2. M01 por ANI.** La mejor referencia es REF_Xeu_02 (*X. euvesicatoria* pv. perforans) con 98,9412 %. Supera el 95 %.
La segunda, REF_Xeu_01, es la misma especie con otro patovar y da 98,7105 %. Por eso el ANI sirve para la especie, pero no separa patovares. (`ani.tsv`)

**R3. M04 por ANI.** Su mejor ANI es 91,3040 % (REF_Pfl_01). No llega al 95 %. (`ani.tsv`)

**R4. BLAST.** En `M01|rpoD` el mejor hit dice *Xanthomonas perforans*, un nombre antiguo que no está en `referencias.csv`.
El hit `M04|rpoB` de *P. cichorii* cubre solo el 40 % del gen. (`blast.tsv`)

**R5. Virulencia.** `xopQ` en M03 tiene 42 % de cobertura, menos que el mínimo de 80 %. `CTRL_NEG` no aparece. (`virulencia.tsv`)

**R6. Árbol.** M01 queda junto a REF_Xeu_02 (bootstrap 100). M04 queda junto a REF_Pfl_01 con bootstrap 62, menos que el mínimo de 70.
`CTRL_NEG` no está en el árbol. (`arbol.nwk`, celda del árbol en el notebook)

**R7. `cargar_corrida` lee la corrida completa** (Paso 2, 2026-11-28)
`cargar_corrida(config.CARPETA_ENTRADA)` devuelve un diccionario con 7 elementos y no da errores.
Las formas coinciden con R1: ani (17, 5), blast (30, 8), virulencia (20, 6), referencias (7, 3), controles (2, 4),
metadatos (4, 5) y el árbol con 12 hojas. (Prueba corrida por Claude desde la terminal; código en `src/carga.py`.)
Limitación: todavía no revisa archivos vacíos, columnas faltantes ni valores raros. Eso es el Paso 3.

**R8. La validación detecta los cuatro casos de error** (Paso 3, 2026-11-28)
`pytest` corre 6 pruebas en `pruebas/test_carga.py` y pasan las 6 (0,63 s). (Corrida por Claude.)

| Caso | Mensaje del programa |
| --- | --- |
| corrida de prueba | sin errores ni advertencias |
| `ani_valor_invalido.tsv` | error: `ani.tsv: fila 1, la columna 'ani' vale 150.2 (debe estar entre 0 y 100)` |
| `blast_columnas_faltantes.tsv` | se detiene: `blast.tsv: se esperaban 8 columnas y se encontraron 5` |
| `virulencia_vacio.tsv` | se detiene: `virulencia.tsv: el archivo está vacío` |
| `metadatos_id_inconsistente.csv` | error: `la muestra M-01 no aparece en los otros archivos`; advertencia: `plataforma no reconocida 'Ilumina'` |
| falta `controles.csv` (prueba extra) | se detiene: `controles.csv: no se encontró el archivo` |

Limitaciones: si una columna numérica trae texto, la revisión de rangos no lo detecta bien. No reviso muestras que estén
en los análisis pero no en `metadatos.csv` (los controles no están ahí a propósito).

**R9. Limpieza de nombres y filtro de BLAST** (Paso 4, 2026-11-28)
`pytest` corre 12 pruebas (6 de carga y 6 de limpieza) y pasan las 12 (2,27 s). (Corrida por Claude.)
- `Xanthomonas perforans str. SIM-91` → *Xanthomonas euvesicatoria* pv. perforans. Es el criterio de `PLAN.md`.
- Los 11 nombres distintos de `blast.tsv` quedan sin cepa. Ejemplos: `Pseudomonas syringae pv. tomato str. SIM-3000` →
  (*P. syringae*, tomato); `Pseudomonas sp. SIM-X7` → *Pseudomonas sp.*
- El filtro deja 28 de 30 filas. Quita estas dos:

| Fila | `qseqid` | `pident` | `qcovs` | `evalue` | Organismo | Por qué sale |
| --- | --- | --- | --- | --- | --- | --- |
| 25 | M04\|rpoB | 82,15 | 40 | 3e-150 | *P. cichorii* | identidad < 85 y cobertura < 70 |
| 29 | CTRL_NEG\|gyrB | 78,40 | 35 | 2e-45 | *Bacillus subtilis* | identidad < 85 y cobertura < 70 |

Coincide con `RESULTADOS_ESPERADOS.md`: el hit de M04 con 40 % de cobertura se filtra y el de *Bacillus* del control negativo no pasa los filtros.

Limitaciones: el patrón supone nombres de la forma "Género especie". Nombres como `Candidatus ...` o con `subsp.` no
se limpiarían bien. La tabla de sinónimos solo tiene los 4 de `hospedantes.csv`, que son ilustrativos.

**R10. Especie por ANI** (Paso 5, 2026-11-28)
Salida de `especie_por_ani` con la corrida de prueba (corrida por Claude; valores redondeados):

| Muestra | Mejor referencia | Especie | ANI (%) | Fracción mapeada | Siguiente especie (ANI) | Margen | Supera umbral |
| --- | --- | --- | --- | --- | --- | --- | --- |
| M01 | REF_Xeu_02 | *X. euvesicatoria* | 98,94 | 0,97 | *X. vesicatoria* (88,10) | 10,84 | sí |
| M02 | REF_Pst_01 | *P. syringae* | 99,12 | 0,97 | *P. cichorii* (84,33) | 14,79 | sí |
| M03 | REF_Xve_01 | *X. vesicatoria* | 96,05 | 0,88 | *X. euvesicatoria* (89,22) | 6,83 | sí |
| M04 | REF_Pfl_01 | *P. fluorescens* | 91,30 | 0,71 | *P. cichorii* (85,70) | 5,60 | **no** |
| CTRL_POS | REF_Xeu_01 | *X. euvesicatoria* | 99,60 | 0,99 | *X. vesicatoria* (88,05) | 11,56 | sí |

Coincide con la columna "Especie por ANI" de `RESULTADOS_ESPERADOS.md`, incluido el margen de M01 (10,84).
`CTRL_NEG` no aparece porque no tiene filas en `ani.tsv`. `pytest`: 15 pruebas, pasan las 15.

Limitación: los ID se sacan de rutas que terminan en `.fasta`. Si bioinformática usa otra extensión (`.fna`, `.fa`), hay que cambiar el patrón.

**R11. Especie por genes marcadores** (Paso 6, 2026-11-28)
Salida de `especie_por_genes` sobre el BLAST limpio y filtrado (corrida por Claude):

| Muestra | gyrB | rpoD | rpoB | Especie por genes | Coinciden | Esperado |
| --- | --- | --- | --- | --- | --- | --- |
| M01 | *X. euvesicatoria* | *X. euvesicatoria* (era *X. perforans*) | *X. euvesicatoria* | *X. euvesicatoria* | 3 de 3 | 3 de 3 |
| M02 | *P. syringae* | *P. syringae* | *P. syringae* | *P. syringae* | 3 de 3 | 3 de 3 |
| M03 | *X. vesicatoria* | *X. vesicatoria* | *X. euvesicatoria* | *X. vesicatoria* | 2 de 3 | 2 de 3, rpoB apunta a *X. euvesicatoria* |
| M04 | *P. fluorescens* | *Pseudomonas sp.* | *P. putida* | sin mayoría | 1 de 3 | ninguno coincide |
| CTRL_POS | *X. euvesicatoria* | *X. euvesicatoria* | *X. euvesicatoria* | *X. euvesicatoria* | 3 de 3 | 3 de 3 |

Coincide con la columna "Genes marcadores" de `RESULTADOS_ESPERADOS.md`. `CTRL_NEG` no aparece porque su único hit no pasó el filtro.
`pytest`: 19 pruebas, pasan las 19.

Limitaciones: "coinciden" quiere decir que los genes coinciden **entre ellos**, todavía no con el ANI. La comparación con el ANI y el árbol es el Paso 8.
En M04, *rpoD* da *Pseudomonas sp.* (sin especie). Cuenta como una especie distinta más.

**R12. Vecino más cercano en el árbol** (Paso 7, 2026-11-28)
Salida de `filogenia_por_muestra` (corrida por Claude):

| Muestra | Vecino | Especie del vecino | Distancia | Bootstrap | Soporte ≥ 70 | Esperado |
| --- | --- | --- | --- | --- | --- | --- |
| M01 | REF_Xeu_02 | *X. euvesicatoria* | 0,003 | 100 | sí | REF_Xeu_02, 100 |
| M02 | REF_Pst_01 | *P. syringae* | 0,003 | 100 | sí | REF_Pst_01, 100 |
| M03 | REF_Xve_01 | *X. vesicatoria* | 0,007 | 95 | sí | REF_Xve_01, 95 |
| M04 | REF_Pfl_01 | *P. fluorescens* | 0,090 | 62 | **no** | REF_Pfl_01, 62 (bajo) |
| CTRL_POS | REF_Xeu_01 | *X. euvesicatoria* | 0,002 | 98 | sí | REF_Xeu_01, 98 |
| CTRL_NEG | — | — | — | — | no | no está en el árbol |

Coincide con la columna "Vecino en el árbol" de `RESULTADOS_ESPERADOS.md`. La figura es `resultados/arbol_M01.png`
(se genera con `python -m src.filogenia`). `pytest`: 23 pruebas, pasan las 23.

Limitación: el árbol de prueba es pequeño y ya viene enraizado. Si el árbol real viene sin raíz, "subir hacia la raíz" depende
de dónde quedó la raíz. *Pendiente:* preguntar a bioinformática cómo enraízan el árbol.

**R13. Nivel de confianza** (Paso 8, 2026-11-28)
Salida de `identificar_muestras` (corrida por Claude):

| Muestra | Especie final | Confianza | Esperado | Motivo (resumido) |
| --- | --- | --- | --- | --- |
| M01 | *X. euvesicatoria* | alta | Alta | ANI 98,94 %; 3 de 3 genes; vecino REF_Xeu_02, bootstrap 100 |
| M02 | *P. syringae* | alta | Alta | ANI 99,12 %; 3 de 3 genes; vecino REF_Pst_01, bootstrap 100 |
| M03 | *X. vesicatoria* | media | Media | ANI 96,05 %; 2 de 3 genes (rpoB: *X. euvesicatoria*); vecino REF_Xve_01, bootstrap 95 |
| M04 | sin especie | baja | Baja | ANI 91,30 % bajo el umbral; genes en 3 especies distintas; bootstrap 62 bajo el mínimo |
| CTRL_POS | *X. euvesicatoria* | alta | control positivo correcto | ANI 99,60 %; 3 de 3 genes; vecino REF_Xeu_01, bootstrap 98 |
| CTRL_NEG | sin especie | baja | control negativo correcto | sin ANI, sin genes, no está en el árbol |

Coincide con la columna "Confianza esperada" de `RESULTADOS_ESPERADOS.md`. Los controles se evalúan en el Paso 9.
`pytest`: 30 pruebas, pasan las 30. Cuatro de ellas prueban casos de la regla con evidencias inventadas a mano
(sin ANI con genes y árbol de acuerdo → media; ANI sin apoyo → baja; árbol que discrepa → media; una sola evidencia → baja).

Limitación: ver los huecos de la regla en D23.

**R14. Evaluación de controles** (Paso 9, 2026-11-28)
Con la corrida de prueba, `evaluar_controles` da **válida** (corrida por Claude):
- CTRL_POS (positivo): dio *Xanthomonas euvesicatoria* con confianza alta, como se esperaba.
- CTRL_NEG (negativo): no se identificó ninguna especie, como se esperaba.

Coincide con "Estado esperado de la corrida: válida" de `RESULTADOS_ESPERADOS.md`.
Si cambio la especie esperada de CTRL_POS a *Pseudomonas syringae*, da **no confiable**: "se esperaba Pseudomonas syringae y se obtuvo
Xanthomonas euvesicatoria". Es el criterio de `PLAN.md`. `pytest`: 34 pruebas, pasan las 34.

Limitación: todavía no revisa el patovar esperado del control positivo (ver D25). Resuelto en el Paso 10 (ver R15).

**R15. Virulencia y patovar probable** (Paso 10, 2026-11-28)
Salida de `patovar_por_muestra` (corrida por Claude):

| Muestra | Patovar | Jaccard | Genes del perfil que faltan | Esperado |
| --- | --- | --- | --- | --- |
| M01 | perforans | 1,00 | — | perforans (1,0) |
| M02 | tomato | 1,00 | — | tomato (1,0) |
| M03 | sin patovar (perfil de *X. vesicatoria*) | 0,75 | *xopQ* | sin patovar, 0,75 |
| M04 | no determinado | 0,50 | *hopM1* | no determinado (0,5 < 0,6) |
| CTRL_POS | euvesicatoria | 1,00 | — | euvesicatoria |
| CTRL_NEG | no determinado | 0,00 | — | — |

Coincide con la columna "Patovar esperado" de `RESULTADOS_ESPERADOS.md`. La matriz de presencia/ausencia tiene 5 muestras × 12 genes,
y *xopQ* no aparece porque se filtró. El mapa de calor es `resultados/mapa_virulencia.png` (se genera con `python -m src.virulencia`).
El control positivo también da el patovar esperado (euvesicatoria), así que la corrida sigue siendo válida. Si cambio su patovar
esperado a perforans, da "no confiable". `pytest`: 42 pruebas, pasan las 42.

Limitaciones: los perfiles de genes de `hospedantes.csv` son **ilustrativos** (ver sección 1). Con datos reales, los resultados
de patovar solo valen después de verificar esos perfiles con literatura.

**R16. Estadística de la corrida** (Paso 11, 2026-11-28)
`resultados/resumen_corrida.csv` (corrida por Claude con `python -m src.estadistica`):

| Medida | n | Media | Desv. estándar | Mínimo | Mediana | Máximo |
| --- | --- | --- | --- | --- | --- | --- |
| ANI, todas las comparaciones (%) | 17 | 91,14 | 6,04 | 82,05 | 89,01 | 99,60 |
| ANI, mejor referencia por muestra (%) | 5 | 97,00 | 3,48 | 91,30 | 98,94 | 99,60 |
| Identidad BLAST, mejor hit por gen (%) | 15 | 97,98 | 3,45 | 90,23 | 99,71 | 99,93 |

`resultados/ani_vs_umbral.png`: de las 17 comparaciones, 6 quedan en 95 % o más y 11 por debajo (10 bajo 90 % y 1 entre 90 y 95 %, la de M04).
Claude lo comprobó contando los valores aparte. Entre 92 % y 96 % no hay ningún valor: los ANI se separan en dos grupos.
Ese patrón se parece al que describen Jain et al. (2018) (sección 1), pero aquí los datos son **simulados**, así que no lo confirma.
En la mejor referencia por muestra, la mediana (98,94) es mayor que la media (97,00) porque M04 (91,30) baja el promedio.
`pytest`: 45 pruebas, pasan las 45.

Limitación: con 5 muestras, la media y la desviación estándar cambian mucho con un solo valor. Con datos reales y más muestras serán más estables.

**R17. Reportes por muestra** (Paso 12, 2026-11-28)
`python -m src.reporte` genera `resultados/M01/` a `resultados/M04/`, cada una con `reporte.json`, `reporte.html` y `arbol.png` (corrida por Claude):

| Muestra | Especie | Confianza | Patovar | Avisos |
| --- | --- | --- | --- | --- |
| M01 | *X. euvesicatoria* | alta | perforans | información ilustrativa |
| M02 | *P. syringae* | alta | tomato | información ilustrativa |
| M03 | *X. vesicatoria* | media | sin patovar (perfil de la especie) | información ilustrativa |
| M04 | no determinada | baja | no determinado | sin especie; patovar no determinado; papa no registrada |

Claude abrió `resultados/M01/reporte.html` y `resultados/M04/reporte.html` en Edge (modo sin ventana) y revisó las capturas:
se leen como un reporte formal, con el árbol y las tablas en su lugar. Es el criterio de `PLAN.md`. `pytest`: 48 pruebas, pasan las 48.

Limitaciones: la información de enfermedad y manejo es ilustrativa. `hospedantes.csv` todavía no tiene fotos (`foto` vacía), así que el reporte no muestra imágenes de síntomas.

**R18. Programa completo** (Paso 13, 2026-11-28)
Claude borró los resultados viejos y corrió `python solanascan.py` desde cero. Terminó con código 0 y generó en `resultados/`:
`resumen_corrida.csv`, `ani_vs_umbral.png`, `mapa_virulencia.png`, `resultados_muestras.csv` y, para M01 a M04, `reporte.html`, `reporte.json` y `arbol.png`.

Comparación con toda la tabla de `RESULTADOS_ESPERADOS.md`:

| Muestra | Especie por ANI | Genes | Vecino (bootstrap) | Confianza | Patovar | ¿Coincide? |
| --- | --- | --- | --- | --- | --- | --- |
| M01 | *X. euvesicatoria* 98,94 % | 3 de 3 | REF_Xeu_02 (100) | alta | perforans (1,0) | sí |
| M02 | *P. syringae* 99,12 % | 3 de 3 | REF_Pst_01 (100) | alta | tomato (1,0) | sí |
| M03 | *X. vesicatoria* 96,05 % | 2 de 3 | REF_Xve_01 (95) | media | sin patovar (0,75) | sí |
| M04 | *P. fluorescens* 91,30 % (bajo) | ninguno coincide | REF_Pfl_01 (62) | baja | no determinado (0,5) | sí |
| CTRL_POS | *X. euvesicatoria* 99,60 % | 3 de 3 | REF_Xeu_01 (98) | alta | euvesicatoria | sí |
| CTRL_NEG | sin ANI | su hit no pasa el filtro | no está | baja | — | sí |

Estado de la corrida: **válida**, como se esperaba. Con datos inválidos el programa se detiene: con `metadatos_id_inconsistente.csv`
imprime el error de M-01 y la advertencia de "Ilumina"; con `virulencia_vacio.tsv` imprime "el archivo está vacío". En los dos casos
devuelve código 1 y no crea la carpeta de salida. `pytest`: 50 pruebas, pasan las 50.

**R19. Interfaz web** (Paso 14, 2026-11-28)
`streamlit run app.py` abre la página. Claude la probó de dos formas:
- Con el simulador de Streamlit (`AppTest`, en `pruebas/test_app.py`): con los datos de prueba sale "Corrida válida", la tabla tiene las 6 filas
  con los mismos resultados de R18, se puede cambiar a M04 sin errores, y si eliges "Subir la carpeta" sin subir nada pide la carpeta.
- Levantó el servidor real por unos segundos: respondió "ok" en `/_stcore/health`.

`pytest`: 53 pruebas, pasan las 53.

La subida de una carpeta real desde el navegador no la cubre el simulador. El 2026-11-28, después de arreglar T9, yo abrí la app,
subí `datos/entrada/corrida_prueba/` y todo salió bien.

Limitación: la app no está publicada en internet; corre en mi computador.

**Prueba con datos erróneos (preparación)** (2026-11-28)
Claude armó 7 carpetas en `~/corridas_con_error/` (fuera del proyecto, no se suben a GitHub). Cada una es una copia de `corrida_prueba`
con un solo problema. Corrió `solanascan.py` con cada una para saber qué debe salir:

| Carpeta | Qué cambia | Resultado del programa |
| --- | --- | --- |
| `1_falta_archivo` | se borró `controles.csv` | se detiene: `controles.csv: no se encontró el archivo` |
| `2_archivo_vacio` | `virulencia.tsv` vacío | se detiene: `virulencia.tsv: el archivo está vacío` |
| `3_columnas_faltantes` | `blast.tsv` con 5 de 8 columnas | se detiene: `blast.tsv: se esperaban 8 columnas y se encontraron 5` |
| `4_ani_fuera_de_rango` | ANI de M01 = 150,2 | se detiene: `ani.tsv: fila 1, la columna 'ani' vale 150.2` |
| `5_id_inconsistente` | `M-01` en vez de `M01` e `Ilumina` | se detiene por M-01, con advertencia de plataforma |
| `6_solo_advertencia` | `Ilumina` en M04 | advertencia y **sigue**; mismos resultados de R18 |
| `7_control_fallido` | CTRL_POS espera *P. syringae* pv. tomato | **sigue**, corrida "no confiable" y aviso en cada reporte |

Probé las 7 carpetas en la app y todas dieron lo mismo que la tabla.
Después, Claude cambió el mensaje de archivo faltante: decía la ruta de la carpeta temporal de la app (`/tmp/…/entrada`), que no le dice nada
al usuario. Ahora dice: `controles.csv: falta este archivo en la carpeta de la corrida`.

**R20. Reporte y app rediseñados** (2026-11-28)
Claude regeneró los reportes y revisó capturas de M01, M03 y M04 en Edge: la tarjeta principal sale en verde (M01, alta), ámbar (M03, media)
y rojo (M04, baja). En M03 la tarjeta de genes dice "Discrepa: rpoB". En la primera captura, los avisos amarillos y la tarjeta del árbol de M04
salían deformados: el nombre de clase `aviso` se usaba para dos cosas distintas en el CSS. Claude renombró una a `alerta` y se arregló.
La app se probó con el simulador (`pytest`: 54 pruebas, pasan las 54, incluida una nueva para el botón "Ver reporte").
Limitación: Claude no pudo capturar la app en Edge sin ventana (se queda en la pantalla de carga de Streamlit). *Pendiente:* que yo la mire y diga si me gusta.

**R21. Modo tolerante con las 7 carpetas con error** (2026-11-28)
Claude corrió `solanascan.py` (modo tolerante) con cada carpeta de `~/corridas_con_error/`. Ninguna se detuvo:

| Carpeta | Aviso | Estado de la corrida | Cambio en los resultados |
| --- | --- | --- | --- |
| `1_falta_archivo` | falta `controles.csv` | no evaluada | iguales; CTRL_POS y CTRL_NEG salen como muestras |
| `2_archivo_vacio` | `virulencia.tsv` vacío | válida | sin patovar en ninguna muestra |
| `3_columnas_faltantes` | `blast.tsv` con 5 columnas | válida | M01, M02 y CTRL_POS bajan de alta a media |
| `4_ani_fuera_de_rango` | se descartó la fila 1 de `ani.tsv` | válida | iguales (M01 sigue alta con REF_Xeu_01, 98,71 %) |
| `5_id_inconsistente` | M-01 ignorada; plataforma "Ilumina" | válida | iguales; M01 sale sin datos de origen |
| `6_solo_advertencia` | plataforma "Ilumina" | válida | iguales |
| `7_control_fallido` | — | no confiable | iguales, con aviso en cada reporte |

Con los datos buenos, los resultados no cambiaron (R18). Con `--estricto` sigue deteniéndose (probado con la carpeta 2, código 1).
Claude revisó una captura del reporte de M01 con la carpeta 3: recuadro "Reporte con datos incompletos", tarjeta de genes en gris y confianza media.
`pytest`: 62 pruebas, pasan las 62 (8 nuevas en `pruebas/test_tolerante.py` y `pruebas/test_solanascan.py`).
Al escribir las pruebas, una falló porque Claude esperaba mal el resultado: sin `referencias.csv`, M01 queda **sin especie** (una sola evidencia y la regla de D23).
El programa estaba bien y se corrigió la prueba.

Limitación: la columna `foto` sigue vacía y el modo tolerante no corrige errores de escritura (eso sería la opción C).

**R22. Primera corrida con el formato de IFPH** (2026-11-30)
Claude corrió `python solanascan.py --entrada datos/entrada/real/ifph_ejemplo` en los dos modos. Ninguno se detuvo.

| Qué | Resultado |
| --- | --- |
| Lectura de los 7 archivos | sin errores; las rutas de `ani.tsv` (`genomas/M01.fasta`) se leen bien |
| M01 | *Pseudomonas syringae*, confianza **alta** (ANI 100 % con REF_Pst_01; 3 de 3 genes; vecino REF_Pst_01, bootstrap 100) |
| Corrida | **no confiable**: CTRL_POS no aparece en `ani.tsv`, `blast.tsv` ni en el árbol |
| Virulencia | modo tolerante: se descartó `hrcC` (celda vacía, ver T10). Solo queda `avrPto`: Jaccard 0,2, sin patovar |
| Base de conocimiento | sin enfermedad ni manejo: la búsqueda pide especie **y** patovar, y el patovar quedó vacío |

La especie coincide con lo que dice IFPH (M01 es el mismo genoma que REF_Pst_01).
Lo que no cuadra no es un error del programa, sino del contrato:
1. `pct_identidad` vacío (T10).
2. El patovar viene como `pv. tomato`; nosotros usamos `tomato`. Hoy no rompe nada, pero no cruzaría con `hospedantes.csv`.
3. La corrida no trae datos de los controles, así que siempre saldrá "no confiable".
4. IFPH dice "una sola muestra por corrida". SolanaScan ya acepta varias en los mismos archivos.

Limitación: casi todo el ejemplo es inventado. El Paso 15 no se cierra hasta tener datos reales y la revisión de Sebastián y Valentina.

**R23. Primera corrida completa con datos públicos** (2026-11-30)
Claude corrió `python ifph.py --muestras datos/prueba_real/muestras.csv --controles datos/prueba_real/controles.csv` (6 hilos, 3 GB para SPAdes).
Carpeta: `corridas/prueba_real_2026-11-30/` (no se sube). Tiempos: calidad y ensamblaje de M04 unos 45 min. Una segunda corrida con M04 ya ensamblado (`corridas/verificacion_final`, mismos resultados) tardó 1,9 min en total.

M04 (lecturas): fastp retuvo el 87,18 % de 400 000 pares; SPAdes dio 292 contigs ≥ 500 pb, 6 215 675 pb, N50 48 470.

| Muestra | Qué es (NCBI) | ANI (mejor referencia) | Genes | Árbol | Resultado | Patovar (Jaccard) |
| --- | --- | --- | --- | --- | --- | --- |
| M01 | *P. syringae* pv. *tomato* B13-200 | 98,65 % REF_Pst_01 | 3 de 3 | REF_Pst_01, 100 | *P. syringae*, alta | tomato (0,67) |
| M02 | *X. euvesicatoria* 91-118 | 99,995 % REF_Xeu_03 | 3 de 3 | REF_Xeu_03, 100 | *X. euvesicatoria*, alta | euvesicatoria (0,67) |
| M03 | *X. hortorum* pv. *gardneri* ICMP 7383 | 98,03 % REF_Xho_01 | 3 de 3 | REF_Xho_01, 98 | *X. hortorum*, alta | no determinado (0,20) |
| M04 | *P. syringae* pv. *actinidiae* NZ43 (kiwi) | 95,27 % REF_Pst_01 | 3 de 3 | REF_Pst_01, 100 | *P. syringae*, alta | no determinado (0,33) |
| CTRL_POS | *P. syringae* pv. *tomato* GM 113 | 98,65 % REF_Pst_01 | 3 de 3 | REF_Pst_01, 100 | *P. syringae*, alta | tomato (0,67) |
| CTRL_NEG | *E. coli* K-12 | ninguna | 0 | fuera | sin especie | — |

Corrida: **válida** (los dos controles dieron lo esperado). Archivos: `reportes/resultados_muestras.csv` y un reporte por muestra.

Hallazgos (los revisó Claude; *pendiente* que IFPH los mire):
1. La especie salió bien en las 5 bacterias, y el control negativo no se confundió con nada.
2. M04 (patógeno del kiwi) sale *P. syringae* con 95,27 %, apenas sobre el umbral de 95 %, y sin patovar. Está bien que no diga "tomato".
   El reporte avisa que el kiwi no está en la base de conocimiento.
3. *(Corregido el 2026-12-01: el "apareció en la búsqueda de pv. perforans" no era una prueba, ver T15. Que 91-118 es perforans sale de Torelli et al. 2015.)*
   **M02 salió pv. euvesicatoria, pero 91-118 es *X. perforans*** y su mejor referencia es REF_Xeu_03, que
   `referencias_solanaceas.csv` marca como perforans. La causa: el perfil de perforans (`avrXv3`, `xopJ4`) y otros genes de los perfiles
   (`avrBs1`, `avrHah1`, `cfa6`) **no están en PHI-base**, así que esos perfiles nunca pueden coincidir completos. Los perfiles de
   `hospedantes.csv` son ilustrativos: hay que rehacerlos con genes que sí estén en la base de virulencia que use IFPH (o cambiar de base).
   → Se rehicieron (D46). Con los perfiles nuevos, M02 sale pv. perforans (R24).
4. M02 tiene 99,995 % de ANI con REF_Xeu_03 (DSM 18975): seguramente es la misma cepa con otro nombre. *Pendiente:* confirmarlo. Si es así,
   M02 no es una prueba independiente. → Confirmado en parte (2026-12-01): M02 tiene 99,985 % con CFBP 7293 y 99,995 % con ICMP 16690,
   que BioSample marca como perforans. Es casi seguro la misma cepa con varios nombres de colección.
5. M03: no se encontró `hrpG` ni `xopQ` con los umbrales de DIAMOND (identidad ≥ 40 %, cobertura ≥ 70 %), por eso no hay patovar.

Limitaciones: una sola corrida; los umbrales y los perfiles no están calibrados; 14 referencias.

**R24. Corrida de 22 muestras con los perfiles de PHI-base** (2026-12-01)
`python ifph.py --muestras datos/prueba_muchas/muestras.csv --controles datos/prueba_muchas/controles.csv --nombre prueba_22_muestras --hilos 8`
tardó 26,1 min (código 0). Reportes en `corridas/prueba_22_muestras/reportes/` (no se suben); los 7 archivos, en `datos/entrada/corrida_22_muestras/`.
Corrida **válida**. "Indep." = menos de 99,98 % de ANI con todos los genomas de entrenamiento (lo calculó Claude con fastANI).

| Muestra | Qué es | Resultado | Patovar (Jaccard) | ¿Coincide? | Indep. |
| --- | --- | --- | --- | --- | --- |
| M01, M06, M07, M08 | *P. syringae* pv. tomato | *P. syringae*, alta | tomato (1,00; 1,00; 0,88; 1,00) | sí | sí |
| M05 | *P. syringae* pv. tomato | *P. syringae*, alta | tomato (1,00) | sí | no |
| M02 | *X. perforans* 91-118 | *X. euvesicatoria*, alta | perforans (0,86) | sí | no |
| M12 | NI38, BioSample dice perforans | *X. euvesicatoria*, alta | euvesicatoria (0,89) | no (ver 2) | sí |
| M09, M10 | pv. euvesicatoria | *X. euvesicatoria*, alta | euvesicatoria (0,89; 0,78) | sí | sí |
| M11 | pv. euvesicatoria | *X. euvesicatoria*, alta | euvesicatoria (0,89) | sí | no |
| M13, M14 | *X. vesicatoria* | *X. vesicatoria*, alta | perfil de la especie (1,00) | sí | no |
| M15, M16 | pv. gardneri | *X. hortorum*, alta | gardneri (1,00) | sí | no |
| M03 | pv. gardneri ICMP 7383 | *X. hortorum*, alta | no determinado (0,00) | no (ver 3) | sí |
| M04, M19 | pv. actinidiae (kiwi) | *P. syringae*, alta | no determinado (0,00) | sí: no dice tomato | M19 sí |
| M17, M18 | *P. cichorii* | sin especie, baja | — (0,80 con el perfil de *P. cichorii*) | sí: no hay referencia | sí |
| M20 | pv. syringae (de *Pyrus*) | sin especie, baja | — | sí: ANI 87 % | sí |
| CTRL_POS / CTRL_NEG | pv. tomato / *E. coli* | alta, tomato / sin especie | | sí | sí |

Hallazgos:
1. La especie salió bien en las 17 bacterias que tienen referencia, y las 3 sin referencia quedaron sin especie (no se confundieron).
2. M12 (NI38) sale euvesicatoria. Su ANI también la pone con pv. euvesicatoria (99,83 % con 85-10) más que con perforans (98,49 % con DSM 18975),
   igual que M09. O la etiqueta "perforans" de su BioSample está mal, o perforans es más diverso que los 2 genomas de entrenamiento. *Pendiente.*
3. M03 (ICMP 7383, de 1980) es de un linaje distinto de los gardneri de entrenamiento (98,03 % de ANI con REF_Xho_01, frente a 99,86 % de M15 y
   M16) y no tiene ninguno de los 5 genes del perfil. El perfil de gardneri sale de 5 cepas de un mismo estudio (2010): le falta diversidad.
4. Los perfiles de perforans, gardneri y *X. vesicatoria* todavía no tienen una prueba independiente que salga bien. Los de pv. tomato
   (5 de 5 independientes) y pv. euvesicatoria (2 de 2) sí.
5. M17 y M18 (*P. cichorii*) no tienen especie porque no hay referencia de *P. cichorii*, pero su virulencia coincide en 0,80 con ese perfil.
   Agregar una referencia de *P. cichorii* a `docs/referencias_accesiones.csv` es decisión de IFPH.

Limitaciones: una sola corrida; los umbrales (80 %, 20 %, Jaccard 0,6) no están calibrados; pocos genomas por patovar.

**R25. Las 7 corridas con errores, con datos reales** (2026-12-01)
Claude corrió `solanascan.py` en los dos modos con cada carpeta de `datos/entrada/errores/`. Tabla completa en `datos/entrada/errores/LEEME.md`.
Igual que con los datos simulados (R21), salvo el caso 4: con datos reales, al descartar la fila del ANI de M01 con REF_Pst_01, M01 queda sin
especie, porque es la única referencia de *P. syringae* (la siguiente es *P. viridiflava*, 84 %).

**R26. La app, probada de punta a punta** (2026-12-01)
- Simulador de Streamlit (`pruebas/test_app.py`): los tres modos abren sin errores; "Solo SolanaScan" con los datos de prueba y con
  `7_control_fallido` muestra lo esperado.
- El servidor real arranca y responde (`/_stcore/health` = ok).
- Flujo completo lanzado con las mismas funciones de la app: 3 genomas (M01, M09, M15) + controles de prueba → 1,0 min, corrida válida,
  M01 pv. tomato, M09 pv. euvesicatoria, M15 pv. gardneri, todas alta (`corridas/prueba_app_2026-12-01`).
- Con lecturas (M04, 250 000 pares): fastp retuvo el 87,31 %; SPAdes dio 399 contigs ≥ 500 pb, 6 206 749 pb, N50 = 32 714; total 19,0 min;
  M04 *P. syringae*, alta, sin patovar; corrida válida (`corridas/prueba_app_lecturas`). Con 400 000 pares (R23) el N50 había sido 48 470.
- Pruebas: 272 en total; pasan 266. Fallan las 6 de siempre (T14).
Limitación: el simulador de Streamlit no puede subir archivos, así que la subida de archivos en el navegador no se probó. *Pendiente:* que yo la pruebe.

**R27. Primera corrida con GToTree** (2026-12-01)
`python ifph.py --muestras <las 6 de la prueba real, M04 ya ensamblado> --arbol gtotree` → `corridas/prueba_gtotree/` (no se sube). 47,6 min en total
(GToTree unos 5 min, IQ-TREE con LG+F+R4 y 1000 UFBoot unos 25 min). Con MLSA, la misma corrida tarda ~2 min.
- Mismos resultados que con MLSA: M01 pv. tomato, M02 pv. perforans, M03 *X. hortorum*, M04 *P. syringae*, todas alta; corrida válida.
- Más apoyo en *Xanthomonas*: con GToTree todos sus grupos tienen bootstrap 99 o 100 (con MLSA había grupos con 44 y 79).
- Diferencia: CTRL_NEG (*E. coli*) entra al árbol, porque GToTree usa genes de toda Gammaproteobacteria. Igual queda sin especie (no tiene ANI ni
  genes marcadores) y el control negativo pasa.
Limitación: una sola corrida y pocas muestras; GToTree es lento en este equipo.

**R28. Primera corrida con lecturas largas Nanopore** (2026-12-01)
`python ifph.py --muestras datos/prueba_largas/muestras.csv --controles datos/prueba_largas/controles.csv --nombre lecturas_largas --hilos 8`
→ `corridas/lecturas_largas/` (no se sube). Los 7 archivos están en `datos/entrada/corrida_nanopore_4_muestras/` y una copia de los reportes
en `~/bioinformatica/presentacion/resultados_lecturas_largas/`. Datos: SRR26415500 (M21, *X. euvesicatoria* T0319-01, tomate, Taiwán, GridION)
y SRR30293567 (M22, *X. vesicatoria* WHRI 8302, tomate, Argentina, PromethION), bajados de NCBI (T22).

| | M21 | M22 |
| --- | --- | --- |
| Lecturas (mediana de largo y calidad) | 60 538, 10 238 pb, Q24,3 | 109 946, 2 752 pb, Q36,3 |
| Guardadas (40x) | 8 967 de ≥ 20 368 pb | 8 603 de ≥ 20 075 pb |
| Modo de Flye | `nanopore_hq` | `nanopore_hq` |
| Tiempo de Flye (parte 1 + parte 2) | 8,8 + 9,2 = 18,0 min | 9,4 + 6,7 = 16,1 min |
| Ensamblaje | 4 contigs circulares, 5 407 343 pb | 2 contigs circulares, 5 057 601 pb |
| Genoma publicado | GCF_033122725.1: 4 contigs, 5 407 166 pb (solo Nanopore) | GCF_040202575.2: 2 contigs, 5 057 587 pb (Illumina + Nanopore) |
| ANI Flye vs. publicado (fastANI) | 99,98 % | 99,997 % |
| Resultado | *X. euvesicatoria* pv. perforans, alta (ANI 98,79 %, bootstrap 100, Jaccard 0,71) | *X. vesicatoria*, alta (ANI 98,84 %, bootstrap 100), sin patovar |

- Corrida válida (CTRL_POS *P. syringae* pv. tomato; CTRL_NEG sin especie). Total 37,8 min (36 de ellos ensamblando); máximo 1,26 GB de RAM.
- Las especies coinciden con NCBI. El patovar de M21 no se puede comprobar: NCBI no lo dice y el BioProject (PRJNA1029321) habla de
  "a new lineage of *Xanthomonas euvesicatoria*".
- **Control:** el mismo flujo con los genomas publicados da las mismas especies, patovares y confianzas
  (`corridas/lecturas_largas_genomas_publicados/`, 0,9 min). Solo cambia el Jaccard de M21 (0,83 contra 0,71). Con Flye faltan, por ejemplo,
  `Xopap`, `Phob` y `Spot`: genes cortados por errores de una base que no se pulieron. Con M22 el Jaccard es igual (0,80).
Limitaciones: solo dos muestras, las dos *Xanthomonas* y con lecturas de buena calidad (química nueva); no se probó con lecturas viejas
(R9, menor calidad) ni con PacBio.

**Limitaciones:** los datos son simulados. El contrato de datos y los umbrales de `config.py` son propuestas sin confirmar con bioinformática.

## 5. Declaración de uso de IA

Uso Claude Code (modelo Claude Opus 5.5) dentro de VS Code y la terminal de WSL.

| Fecha | Qué le pedí | Qué usé y qué hice yo |
| --- | --- | --- |
| 2026-11-19 (fecha del commit `62c58c4`) | Armar la estructura inicial del proyecto | La idea, el proyecto y el objetivo son míos y de mi compañera. Claude armó la estructura: carpetas, `CLAUDE.md`, `PLAN.md`, `README.md`, `config.py`, los documentos de `docs/` (menos `docs/contenido_curso.md`: el temario lo dio el profesor), los esqueletos de `src/`, los **datos simulados**, `hospedantes.csv` (ilustrativo), `RESULTADOS_ESPERADOS.md` y los casos de error. Yo hice el Paso 0 (instalar el entorno) con `docs/GUIA_INICIO.md`. |
| 2026-11-19 | Explicar cada archivo de datos | Claude explicó los 7 archivos y qué son el ANI, BLAST y un patovar. Yo lo leí y lo usé para mis notas. |
| 2026-11-19 | Borrar los `Zone.Identifier`, corregir la ruta en la documentación, commit y push | Claude lo hizo todo (commit `f4e85c0`). Yo lo aprobé. |
| 2026-11-19 | Revisar mi celda de `referencias.csv` | Yo escribí el primer intento, que tenía el error de ruta (T3). Claude explicó el error y después me dio el código completo de la celda. Yo lo corrí. |
| 2026-11-19 | Revisar mi nota de `referencias.csv` | Yo la escribí. Claude la revisó dos veces y me dio una plantilla con la primera viñeta escrita y una frase para los `NaN`. Yo completé y corregí. |
| 2026-11-19 | Darme la celda de `ani.tsv` y las respuestas a dos preguntas | Claude dio el código y las respuestas. Yo escribí la nota con mis palabras y la corregí después de dos revisiones. |
| 2026-11-28 | Avanzar más rápido con el resto del Paso 1 | Claude escribió las celdas y las notas de `blast`, `virulencia`, `controles`, `metadatos` y `arbol`, y corrió el notebook. Yo ajusté la redacción. |
| 2026-11-28 | Cerrar el Paso 1, commit y push | Claude marcó la casilla en `PLAN.md` e hizo el commit `8bf8496`. |
| 2026-11-28 | Guardar mis reglas de trabajo en `CLAUDE.md` y armar esta bitácora | Claude escribió las dos cosas a partir de lo que hicimos y del historial de git. Claude buscó la cita del umbral de ANI en PubMed. Yo: *pendiente* revisar la bitácora. |
| 2026-11-28 | Resolver el choque con la regla 4 y completar los pendientes de la bitácora | Claude me dio dos opciones; yo elegí la A (D7). Yo le confirmé quién hizo la estructura y los datos simulados, y la causa de T4. Claude actualizó `CLAUDE.md` y la bitácora. |
| 2026-11-28 | Hacer commits sin pedirme permiso y escribir las notas nuevas en mi estilo | Yo tomé las decisiones D8 y D9. Claude actualizó `CLAUDE.md` y la bitácora, e hizo el commit. |
| 2026-11-28 | Paso 2: función `cargar_corrida` | Claude escribió la función, la probó con los datos de prueba, marcó la casilla e hizo el commit. Yo: *pendiente* revisar el código. |
| 2026-11-28 | Explicar el `ModuleNotFoundError` al correr `carga.py` | Yo corrí el archivo y encontré el error. Claude explicó la causa y agregó el bloque de prueba (T7). Yo edité la regla 7 de `CLAUDE.md` a mano. |
| 2026-11-28 | Paso 3: validación y pruebas con `pytest` | Claude escribió `validar_corrida`, las revisiones de `cargar_corrida`, `pruebas/test_carga.py` y `pytest.ini`, agregó `PLATAFORMAS_CONOCIDAS` a `config.py`, corrió las pruebas e hizo el commit. Yo: *pendiente* revisar el código. |
| 2026-11-28 | Paso 4: limpieza de nombres, sinónimos y filtro de BLAST | Claude escribió `src/limpieza.py` y `pruebas/test_limpieza.py`, corrió las pruebas e hizo el commit. Yo: *pendiente* revisar el código. |
| 2026-11-28 | Paso 5: especie por ANI | Claude escribió `especie_por_ani` y `pruebas/test_identificacion.py`, corrió las pruebas e hizo el commit. Yo: *pendiente* revisar el código. |
| 2026-11-28 | Paso 6: especie por genes marcadores | Claude escribió `mejor_hit_por_gen`, `especie_por_genes` y 4 pruebas nuevas, corrió las pruebas e hizo el commit. Yo: *pendiente* revisar el código. |
| 2026-11-28 | Paso 7: filogenia | Claude escribió `src/filogenia.py` y `pruebas/test_filogenia.py`, generó y revisó la figura del árbol, corrió las pruebas e hizo el commit. Yo: *pendiente* revisar el código y la figura. |
| 2026-11-28 | Paso 8: nivel de confianza | Claude escribió `nivel_de_confianza`, `identificar_muestras` y 7 pruebas nuevas, interpretó los huecos de la regla (D23), corrió las pruebas e hizo el commit. Yo confirmé D23 tal como lo recomendó. Yo: *pendiente* revisar el código. |
| 2026-11-28 | Paso 9: controles | Claude escribió `src/controles.py` y `pruebas/test_controles.py`, propuso cuándo pasa cada control (D25), corrió las pruebas e hizo el commit. Yo: *pendiente* revisar el código. |
| 2026-11-28 | Explicar por qué `identificacion.py` no mostraba nada | Yo corrí el archivo y noté que no salía nada. Claude encontró la causa y agregó el bloque de prueba (T8). |
| 2026-11-28 | Paso 10: virulencia y patovar | Claude escribió `src/virulencia.py` y `pruebas/test_virulencia.py`, agregó la revisión del patovar del control positivo en `src/controles.py`, generó y revisó el mapa de calor, corrió las pruebas e hizo el commit. Yo: *pendiente* revisar el código y la figura. |
| 2026-11-28 | Explicar cómo generar las figuras | Claude me explicó los comandos y comprobó que regeneran las figuras desde cero. |
| 2026-11-28 | Paso 11: estadística de la corrida | Claude escribió `src/estadistica.py` y `pruebas/test_estadistica.py`, generó y revisó el histograma, corrió las pruebas e hizo el commit. Yo: *pendiente* revisar el código y la figura. |
| 2026-11-28 | Paso 12: reporte por muestra | Claude escribió `src/reporte.py`, `plantillas/reporte.html` y `pruebas/test_reporte.py`, generó los 4 reportes, los revisó con capturas en Edge, corrió las pruebas e hizo el commit. Yo: *pendiente* abrir los reportes y revisarlos. |
| 2026-11-28 | Paso 13: programa completo | Claude escribió `solanascan.py` y `pruebas/test_solanascan.py`, corrió el programa desde cero y con datos inválidos, comparó con `RESULTADOS_ESPERADOS.md` e hizo el commit. Yo: *pendiente* correr `python solanascan.py` yo mismo. |
| 2026-11-28 | Paso 14: interfaz web | Yo elegí Streamlit y di permiso para instalarla. Claude la instaló, escribió `app.py` y `pruebas/test_app.py`, metió la figura del árbol dentro del HTML del reporte, probó la app con el simulador y con el servidor, e hizo el commit. Yo: *pendiente* probar la app subiendo una carpeta. |
| 2026-11-28 | Explicar por qué la app se quedaba cargando | Yo intenté la prueba y la app no cargaba; le mandé capturas. Claude encontró la causa (lynx) y creó `.streamlit/config.toml` (T9). |
| 2026-11-28 | Probar la app subiendo una carpeta | Yo hice la prueba con `corrida_prueba` siguiendo la guía de Claude y todo salió bien. |
| 2026-11-28 | Armar datos erróneos para probar la app | Claude creó 7 carpetas con un error distinto cada una y corrió el programa con todas para saber qué debe salir. Yo las probé en la app y todas dieron lo esperado. |
| 2026-11-28 | Cambiar el mensaje de la ruta, rediseñar el reporte y la app, y buscar alternativas para los errores | Claude cambió el mensaje, rediseñó la plantilla del reporte y `app.py` (D36), revisó capturas del reporte, actualizó las pruebas e hizo el commit. Las alternativas para los errores me las presentó para que yo decida. Yo: *pendiente* mirar la app y decidir sobre los errores. |
| 2026-11-28 | Implementar A + B para los errores | Yo elegí A + B. Claude escribió el modo tolerante (`cargar_corrida_con_problemas`, `depurar_corrida`, `ids_de_muestras`), ajustó controles, reporte, plantilla, app y `solanascan.py` (con `--estricto`), escribió las pruebas, actualizó `pruebas/casos_error/README.md` e hizo el commit. |
| 2026-11-28 | Una guía para que mis compañeros trabajen con todo lo que hicimos | Claude escribió `docs/GUIA_EQUIPO.md` en mi estilo (con la nota de que la escribió Claude), comprobó que el bloque de comandos de la guía funciona, actualizó el `README.md` e hizo el commit. Yo: *pendiente* revisarla antes de mandarla. |
| 2026-11-30 | Continuar (Paso 15) con la corrida de ejemplo de IFPH | Claude copió el ejemplo a `datos/entrada/real/ifph_ejemplo/`, corrió SolanaScan en los dos modos, revisó el reporte de M01, encontró T10 y anotó R22. No cambió código. Yo: *pendiente* decidir los puntos del contrato. |
| 2026-11-30 | Hacer lo que me recomendó en los puntos 1 y 2 | Claude escribió `porcentaje_valido` (carga.py), `limpiar_patovar` y `normalizar_patovares` (limpieza.py), las llamó en `reporte.py`, escribió `pruebas/test_formato_ifph.py` (6 pruebas), actualizó `docs/contrato_datos.md` y cerró T10. Yo elegí las opciones. |
| 2026-11-30 | Unir SolanaScan e IFPH en una rama de GitHub con el nombre IFPH, que funcione completo, y probar con secuencias de la web | Yo elegí descargar fastANI y `datasets` y tener los dos árboles. Claude creó la rama `ifph`, unió los `config.py`, escribió `ifph.py`, las funciones nuevas de `modules/` (marcadores, ANI de varias muestras, MLSA, raíz en punto medio, PHI-base, virulencia por trozos), cambió la comparación de genes de SolanaScan (D41), escribió 3 scripts de descarga y `tests/test_integracion.py`, buscó y bajó los datos públicos, corrió el flujo completo y resolvió T11 a T13. Yo: *pendiente* revisar los reportes y llevarle los hallazgos de R23 a IFPH. |
| 2026-12-01 | Un resumen del programa completo; poder correr solo SolanaScan con carpetas de muchas muestras y de errores; rehacer los perfiles de `hospedantes.csv` con PHI-base | Claude escribió `docs/GUIA_IFPH.md`, `scripts/descargar_genomas.py`, `scripts/crear_corridas_con_error.py` y `scripts/calcular_perfiles.py`; eligió y bajó 37 genomas de entrenamiento y 21 de prueba; calculó los perfiles (D46); cambió el Jaccard y el bootstrap de SolanaScan (D46, D47); separó la base simulada; corrió la corrida de 22 y los 7 errores; corrigió R23 (T15). Yo: *pendiente* revisar los perfiles y los cambios D46-D47. |
| 2026-12-01 | Árbol entendible (género + árbol de muestras), tarjeta de genes "encajan con la referencia X", app del flujo completo y dos documentos para la presentación | Yo decidí: árbol solo del género y otro solo de muestras; no ampliar los genes marcadores sino cambiar la tarjeta; la app con los dos modos. Claude escribió D49 a D51 (`identificacion.py`, `filogenia.py`, `reporte.py`, plantilla, `app.py`, `src/flujo_app.py`, `ifph.py --max-pares`), las pruebas, corrió las pruebas de la app (R26) y escribió `CONTEXTO_PROYECTO.md` y `USO_APP.md` en `~/bioinformatica/presentacion/`, con referencias buscadas en PubMed. Claude corrigió algo que me había dicho: que el gen `cor` del perfil de tomato es la coronatina no estaba verificado. Yo: *pendiente* probar la app en el navegador. |
| 2026-12-01 | Hacer el pull request y subir el proyecto también al repositorio de Sebastián, aparte | Claude creó el PR #1 en mi repositorio, armó la rama `integracion-solanascan` en el de IFPH sobre su `main` y la subió, comprobó las dos con un clon limpio y encontró y corrigió que faltaban 3 archivos de prueba (T18). Yo: *pendiente* revisar y fusionar el PR, y avisarle a Sebastián de la rama. |
| 2026-12-01 | Que me ayudara a resolver por qué no pude correr con GToTree | Claude encontró dos problemas (faltaba conda; los archivos que subí no eran genomas). Yo elegí instalar Miniforge. Claude lo instaló con el ambiente `gtotree`, agregó la revisión de archivos en `ifph.py` y en la app, limitó ModelFinder, escribió pruebas y corrió el flujo con GToTree (R27). |
| 2026-12-01 | Que instalara Flye, lo conectara al flujo de la forma más eficaz para este equipo, probara con lecturas largas de la web y dejara los resultados | Claude instaló Flye, agregó las lecturas largas a `ifph.py` y a la app (filtro a 40x y Flye en dos partes, D53), buscó y bajó dos secuenciaciones Nanopore públicas, resolvió la falta de memoria (T23) y la descarga lenta (T22), corrió el flujo (R28) y lo comparó con los genomas publicados. |
| 2026-12-01 | Que corrigiera el README y escribiera un paso a paso muy completo para un usuario nuevo | Claude escribió `docs/PASO_A_PASO.md` (Windows con WSL, Ubuntu, otros Linux y Mac; qué descargar, cómo instalar, primera corrida, app y problemas) y `scripts/revisar_instalacion.py`, y corrigió el README (el `environment.yml` original no sirve para el flujo completo). El camino con conda para Mac no está probado. |
| 2026-12-01 | Que borrara las dos corridas fallidas y revisara `environment.yml` y `requirements.txt` | Claude borró `corridas/prueba_lecturas_largas` y `corridas/lecturas_largas_intento_1` (~515 MB), revisó qué usa el código y rehízo `environment.yml` (más `environment_flye.yml` y `environment_gtotree.yml`), comprobado con `--dry-run` en Linux y Mac (D54). |
| 2026-12-01 | Que revisara en literatura las recomendaciones de manejo de `hospedantes.csv` y las citara todas, para quitar el "ilustrativo" | Claude buscó en PubMed y en guías de extensión, reescribió enfermedad, hospedantes, síntomas y manejo con una cita en cada recomendación, escribió `docs/fuentes_hospedantes.md` con frases textuales y marcó lo que es por analogía (*P. cichorii*) (D55). Me falta revisar las fuentes y si sirven para Colombia. |

## 6. Entrega

- **Repositorio:** GitHub, privado por ahora, rama `main`.
- **Organización:** `src/` (código), `notebooks/` (exploración), `datos/` (entrada y referencia), `pruebas/`, `plantillas/`, `resultados/`, `docs/`.
- **Datos reales:** no se suben (`datos/entrada/real/` está en `.gitignore`).
- **Commits hasta ahora:**
  - `62c58c4` Estructura inicial del proyecto SolanaScan
  - `f4e85c0` Marcar Paso 0 y corregir la ruta del proyecto en la documentación
  - `8bf8496` Exploración inicial de los datos de prueba
  - `c906a27` Agregar reglas de trabajo y bitácora del proyecto
  - `3f57d58` Carga de archivos de una corrida (Paso 2)
  - `e6d04d2` Agregar prueba rápida a carga.py y actualizar bitácora
  - `351fe07` Validación del contrato de datos (Paso 3)
  - `3ed1184` Bitácora: agregar commits a la sección de entrega
  - `2322faf` Normalización de nombres y filtros de BLAST (Paso 4)
  - `18f7dc1` Bitácora: agregar commit del Paso 4
  - `25afe6e` Identificación por ANI (Paso 5)
  - `b528f9a` Bitácora: agregar commit del Paso 5
  - `28745b0` Identificación por genes marcadores (Paso 6)
  - `85e60c0` Bitácora: agregar commit del Paso 6
  - `cc686a9` Análisis del árbol filogenético (Paso 7)
  - `246c463` Bitácora: agregar commit del Paso 7
  - `e3bd4b4` Regla de nivel de confianza (Paso 8)
  - `0ee0c6d` Bitácora: agregar commit del Paso 8
  - `05b2e7b` Evaluación de controles (Paso 9)
  - `2d3bbf3` Bitácora: agregar commit del Paso 9
  - `7641778` Agregar prueba rápida a identificacion.py
  - `61960b9` Bitácora: agregar commit de la prueba rápida
  - `0b2532e` Virulencia y patovar probable (Paso 10)
  - `ece5839` Bitácora: agregar commit del Paso 10
  - `e68e7b8` Resumen estadístico de la corrida (Paso 11)
  - `8649224` Bitácora: agregar commit del Paso 11
  - `f1e092b` Generación de reportes HTML (Paso 12)
  - `d28264c` Bitácora: agregar commit del Paso 12
  - `a34cc39` Flujo completo de SolanaScan (Paso 13)
  - `1423c92` Bitácora: agregar commit del Paso 13
  - `539a196` Interfaz web (Paso 14)
  - `fb76936` Bitácora: agregar commit del Paso 14
  - `6a2c230` Configurar Streamlit sin abrir navegador
  - `cad0bba` Bitácora: agregar commit de la configuración de Streamlit
  - `126e8a7` Bitácora: prueba de la app con carpeta y datos erróneos
  - `109d742` Rediseño del reporte y de la app
  - `311bc51` Bitácora: agregar commit del rediseño
  - `49bb6f1` Modo tolerante (A + B) y opción `--estricto`
  - `3542a99` Guía para el equipo y README actualizado
  - `4a4b1f8` Bitácora: primera corrida con el formato de IFPH (Paso 15)
  - `d7d6f07` Formato de IFPH: pct_identidad opcional y patovar con o sin 'pv.' (Paso 15)
  - `ee464d2` (rama `ifph`) IFPH: unir SolanaScan y la bioinformática de IFPH en un solo flujo
  - `236147c` (rama `ifph`) Perfiles de patovar con PHI-base, guía de IFPH y carpetas para SolanaScan
  - `653e6c7` (rama `ifph`) App del flujo completo, árbol legible y tarjeta de genes por referencia
  - `ca3b87e` (rama `ifph`) GToTree funcionando y revisión de los archivos de entrada
  - `c78254a` (rama `ifph`) Bitácora: main y la rama de IFPH al día con GToTree
  - `ae67f07` (rama `ifph`) Lecturas largas con Flye: filtro a 40x, Flye en dos partes y prueba con Nanopore
  - `f410e17` (rama `ifph`) Guía paso a paso para un usuario nuevo y README corregido
  - `b9dbfba` (rama `ifph`) environment.yml con todo el flujo, ambientes de Flye y GToTree, requirements comentado
  - `25a5cc8` (rama `ifph`) environment.yml sobre la versión de Valentina; pandas<3 también en requirements
  - `a3aabbf` (rama `ifph`) README: el mismo cambio que hizo Valentina en IFPH (67e68d5)
  - `f570244` (rama `ifph`) hospedantes.csv con fuentes: manejo, síntomas y hospedantes citados
  - pull request #2 (`ifph` → `main`, sin fusionar): GToTree y revisión de los archivos de entrada
- **Guía para el equipo** (2026-11-28): `docs/GUIA_EQUIPO.md`, para que Sebastián y Valentina puedan clonar el proyecto, correr el programa
  y la app, leer los reportes y probar los errores. Incluye qué necesito que bioinformática me confirme. Está en el repositorio
  (no aparte) porque ellos van a trabajar con el código. El `README.md` ahora la enlaza y explica la app y los dos modos.
  Para que puedan entrar, tengo que agregarlos como colaboradores en GitHub (el repositorio es privado).
- **Rama `ifph`** (2026-11-30): el proyecto unido IFPH + SolanaScan. `main` sigue siendo SolanaScan solo. La rama está en mi repositorio porque
  el de IFPH no es accesible con mi cuenta (D42). *Pendiente:* decidir con Sebastián y Valentina si se pasa a su repositorio o se hace un
  pull request a `main`.
- **Presentación** (2026-12-03, Fundamentos, 20 min, con Valentina): `~/bioinformatica/presentacion/CONTEXTO_PROYECTO.md` (contexto completo
  para otra sesión de Claude que me ayuda con las diapositivas) y `USO_APP.md` (cómo usar la app). Están fuera del repositorio.
- **Pull request** (2026-12-01): [sciencegalliart/solanascan#1](https://github.com/sciencegalliart/solanascan/pull/1), de `ifph` a `main`.
  Lo fusioné el 2026-12-01 a las 19:09 UTC. Los commits de GToTree (`ca3b87e`, `3c63475`) se subieron a `ifph` después, así que
  quedaron fuera de `main`. A mi pedido ("sube y actualiza todo en github, en los 3 sitios") Claude abrió el
  [pull request #2](https://github.com/sciencegalliart/solanascan/pull/2). *Pendiente:* que yo lo fusione (a Claude no se lo permitió
  el sistema de permisos).
  Ese mismo día Claude subió los commits de GToTree a la rama `integracion-solanascan` del repositorio de IFPH (commit `0795400`) y abrió allá el [pull request #15](https://github.com/sebastiancorrea33/IFPH/pull/15) a su `main`.
  Yo fusioné el #15 el 2026-12-01 (20:06). Después, Claude subió a la misma rama las lecturas largas y la guía paso a paso (commit `086475e`)
  y abrió el [pull request #16](https://github.com/sebastiancorrea33/IFPH/pull/16). También actualizó la descripción del #2 de mi repositorio,
  que ahora lleva GToTree, la revisión de archivos, las lecturas largas y la guía.
  - Fusioné el #2 en `c3b1d63`, antes de que subiera las lecturas largas, y `vals09` fusionó el #16 con las lecturas largas y la guía.
    Lo de `environment.yml` llegó a las ramas después.
  - En el `main` de IFPH, Valentina corrigió `environment.yml` (`3e6750a`) y quitó una línea del README (`67e68d5`).
    - Claude unió su `main` con la rama `integracion-solanascan` sin forzar nada.
    - Primero dejó el README como estaba en `ifph`, lo que deshacía el cambio de Valentina (error de Claude). Lo corrigió aplicando el
      mismo cambio en `ifph` antes de abrir el pull request; ese commit no llegó a ningún `main`.
  - Claude abrió el pull request #3 en mi repositorio y el #17 en IFPH con lo que falta (lecturas largas en `main` de solanascan,
    `environment.yml`). *Pendiente:* fusionarlos.
  Clonada desde GitHub: 251 pruebas pasan; las 25 que fallan son las mismas de antes (faltan datos de prueba o `minimap2`).
- **Repositorio de IFPH** (2026-12-01): ya soy colaborador de `sebastiancorrea33/IFPH`. Claude subió el proyecto unido **aparte**, en la rama
  `integracion-solanascan` (commit `a3b6e45`), construida sobre su `main` (`e977fb0`) para que se pueda revisar como un pull request normal.
  Después Sebastián la fusionó en su `main` (su pull request #14, commit `a66f79c`). Antes se comprobó que su `main` era idéntico al zip que se integró.
  Clonada desde GitHub: 247 pruebas pasan; las 25 que fallan necesitan `scripts/preparar_datos_tests.sh` o `minimap2`.
  La rama incluye `CLAUDE.md`, `PLAN.md` y `bitacora.md` (mis archivos del curso).
- **Formato de la entrega final:** *pendiente* (Paso 16: README, capturas, instrucciones y presentación).
