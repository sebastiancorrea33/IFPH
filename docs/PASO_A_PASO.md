# IFPH paso a paso: desde un computador vacío hasta el primer reporte

> Escrito por Claude el 2026-12-01 a pedido de Santiago, para alguien que nunca ha usado este proyecto ni flujos de
> bioinformática. Todo lo marcado como **probado** se hizo en el equipo de Santiago: Windows con WSL 2, Ubuntu 22.04,
> 3,7 GB de RAM para Ubuntu y 12 núcleos. Lo marcado como **no probado** se comprobó solo hasta donde se dice
> (por ejemplo, que los programas existen para ese sistema), no con una corrida completa.

Cada paso dice **qué** se hace, **por qué** y **cómo**. Los comandos van en recuadros: se copian y se pegan en la
terminal tal cual, uno por uno, y se espera a que termine cada uno antes de pegar el siguiente.

---

## Índice

0. [Qué es IFPH y qué vas a poder hacer](#0-qué-es-ifph-y-qué-vas-a-poder-hacer)
1. [Qué computador necesitas](#1-qué-computador-necesitas)
2. [¿Cuál es tu caso? (Windows, Linux o Mac)](#2-cuál-es-tu-caso)
3. [Windows: instalar WSL y Ubuntu](#3-windows-instalar-wsl-y-ubuntu)
4. [Lo mínimo de la terminal](#4-lo-mínimo-de-la-terminal)
5. [Bajar el proyecto desde GitHub](#5-bajar-el-proyecto-desde-github)
6. [Instalar los programas, camino A: Ubuntu o WSL (probado)](#6-instalar-los-programas-camino-a-ubuntu-o-wsl-probado)
7. [Instalar los programas, camino B: conda (Mac y otros Linux)](#7-instalar-los-programas-camino-b-conda-mac-y-otros-linux)
8. [Opcional: GToTree y Flye](#8-opcional-gtotree-y-flye)
9. [Comprobar que todo quedó bien](#9-comprobar-que-todo-quedó-bien)
10. [Bajar los datos de prueba](#10-bajar-los-datos-de-prueba)
11. [Primera corrida por terminal](#11-primera-corrida-por-terminal)
12. [Usar la app web](#12-usar-la-app-web)
13. [Correr tus propias muestras](#13-correr-tus-propias-muestras)
14. [Dónde quedan los resultados y cómo leerlos](#14-dónde-quedan-los-resultados-y-cómo-leerlos)
15. [Cada vez que vuelvas a usarlo](#15-cada-vez-que-vuelvas-a-usarlo)
16. [Problemas comunes](#16-problemas-comunes)
17. [Glosario](#17-glosario)

---

## 0. Qué es IFPH y qué vas a poder hacer

IFPH recibe la **secuencia de ADN de una bacteria** y entrega un **reporte** que dice:
- qué especie es (*Pseudomonas* o *Xanthomonas* de solanáceas: tomate, pimentón, ají, papa, tomate de árbol);
- con qué confianza (alta, media o baja) y por qué;
- qué patovar es probablemente (por ejemplo, *P. syringae* pv. *tomato*);
- qué plantas puede afectar y qué manejo se recomienda.

La secuencia puede llegar de tres formas:

| Lo que tienes | Qué es | Ejemplo de archivo |
| --- | --- | --- |
| Un **genoma ensamblado** | el ADN ya armado, en uno o varios trozos (contigs) | `M01.fasta` |
| **Lecturas Illumina** | millones de trozos cortos (~150 letras), en dos archivos | `M04_R1.fastq.gz` y `M04_R2.fastq.gz` |
| **Lecturas largas** Nanopore o PacBio | miles de trozos largos (miles de letras), en un archivo | `M21_nanopore.fastq.gz` |

Hay dos formas de usarlo: la **app web**, en el navegador, con botones, y la **terminal**, escribiendo comandos.
Las dos hacen lo mismo. Para instalarlo sí hace falta la terminal (esta guía te lleva paso a paso).

---

## 1. Qué computador necesitas

| | Mínimo (probado) | Recomendado |
| --- | --- | --- |
| Memoria RAM | 4 GB para Ubuntu (en Windows: un portátil de 8 GB) | 8 GB o más para Ubuntu |
| Disco libre | 10 GB (programas ~3 GB, referencias ~0,1 GB, datos de prueba ~2 GB) | 20 GB |
| Procesador | 4 núcleos | 8 o más |
| Internet | sí, para instalar y para bajar referencias y muestras | — |
| Sistema | Windows 10 (versión 2004 o más nueva) u 11; Ubuntu 22.04; macOS (no probado) | — |

**Cuánto tarda** (medido con 3,7 GB de RAM):
- 3 genomas: ~1 minuto.
- 1 muestra de lecturas Illumina (250 000 pares): ~20 minutos.
- 1 muestra de lecturas largas: ~20 minutos.

---

## 2. ¿Cuál es tu caso?

| Tu computador | ¿Funciona? | Qué camino seguir |
| --- | --- | --- |
| **Windows 10 u 11** | Sí, dentro de WSL (un Ubuntu que corre dentro de Windows). **Probado.** | Sección 3, luego 4, 5 y **6** |
| **Ubuntu 22.04 o 24.04, o Debian** (instalado directamente) | Sí. Son los mismos comandos que en WSL. Probado en Ubuntu 22.04 dentro de WSL; en Ubuntu nativo no se probó, pero los paquetes son los mismos. | Secciones 4, 5 y **6** |
| **Otro Linux** (Fedora, Arch, etc.) | Debería funcionar con conda. **No probado.** | Secciones 4, 5 y **7** |
| **Mac** (Intel o Apple M1/M2/M3) | Todos los programas existen para Mac en bioconda (revisado el 2026-12-01), pero el flujo completo **no se ha probado** en un Mac. | Secciones 4, 5 y **7** |
| **Windows sin WSL** | **No.** SPAdes, fastANI, MAFFT, IQ-TREE y DIAMOND no tienen versión para Windows. | Instala WSL (sección 3) |
| Chromebook, tablet, celular | No | — |

¿Por qué Linux? Casi todos los programas de bioinformática se escriben para Linux. WSL permite tener un Ubuntu dentro
de Windows sin borrar nada.

---

## 3. Windows: instalar WSL y Ubuntu

*(Si usas Linux o Mac, salta a la sección 4.)*

### 3.1 Instalar WSL con Ubuntu 22.04

1. Abre el menú Inicio, escribe **PowerShell**, haz clic derecho → **Ejecutar como administrador**.
2. Pega esto y presiona Enter:

   ```powershell
   wsl --install -d Ubuntu-22.04
   ```

3. **Reinicia** el computador cuando lo pida.
4. Al volver a entrar se abre una ventana negra de Ubuntu (si no se abre, búscala en el menú Inicio como **Ubuntu 22.04**).
   Te pide un **nombre de usuario** (en minúsculas, sin espacios, por ejemplo `ana`) y una **contraseña**.
   - Al escribir la contraseña **no aparece nada** en la pantalla: es normal. Escríbela y presiona Enter.
   - Anótala: la vas a necesitar cada vez que un comando empiece con `sudo`.

Si `wsl --install` dice que la virtualización está desactivada, hay que activarla en la BIOS del computador
("Intel VT-x" o "AMD-V"). Busca en internet "activar virtualización" con la marca de tu computador.

### 3.2 (Recomendado) Darle más memoria a Ubuntu

**Por qué:** WSL le da a Ubuntu, por defecto, solo la mitad de la RAM de Windows. Con un portátil de 8 GB quedan unos
3,7 GB, que es lo mínimo con lo que se probó. Si tu computador tiene 16 GB o más, darle más memoria hace todo más
cómodo.

**Cómo:**
1. En Windows, abre el Bloc de notas.
2. Pega esto (cambia los números según tu RAM: deja al menos 4 GB para Windows):

   ```ini
   [wsl2]
   memory=8GB
   swap=8GB
   ```

3. Guárdalo como `C:\Users\<tu usuario de Windows>\.wslconfig`. En "Tipo", elige **Todos los archivos** para que no
   quede como `.wslconfig.txt`.
4. En PowerShell: `wsl --shutdown`. Vuelve a abrir Ubuntu.
5. En Ubuntu, `free -h` muestra la memoria nueva (fila `Mem:`, columna `total`).

**Lecturas largas crudas** (PacBio CLR o Nanopore viejas, modos `pacbio_clr` y `nanopore_raw`): Flye pide 8 GiB de memoria de
una vez. Necesitas unos 8 GB de RAM para Ubuntu (`memory=8GB`, o sea un computador de 16 GB). Con menos RAM y mucho swap Flye
arranca, pero no termina: se probó con 3,7 GB de RAM + 10 GB de swap y pasó 1 hora en el primer paso. Para Illumina, Nanopore nuevas
y PacBio HiFi bastan los 3,7 GB.

### 3.3 Dónde quedan los archivos

- **Para ver los archivos de Ubuntu desde Windows:** en el Explorador de archivos, escribe en la barra de direcciones
  `\\wsl$\Ubuntu-22.04\home\<tu usuario de Ubuntu>`. Ahí vas a encontrar la carpeta del proyecto y los reportes,
  que puedes abrir con doble clic.
- **Para usar archivos de Windows desde Ubuntu:** el disco `C:` está en `/mnt/c/`. Por ejemplo, tus Descargas están en
  `/mnt/c/Users/<tu usuario de Windows>/Downloads/`.
- **Consejo:** trabaja dentro de Ubuntu (`/home/...`), no en `/mnt/c/...`. Allá los programas corren mucho más lento.

### 3.4 (Opcional) Un editor

[VS Code](https://code.visualstudio.com/) con la extensión **WSL** permite abrir la carpeta del proyecto y ver los
archivos con comodidad. Para usar IFPH no hace falta.

---

## 4. Lo mínimo de la terminal

La terminal es la ventana donde se escriben comandos. En Windows es la ventana de **Ubuntu**; en Mac, la aplicación
**Terminal**; en Linux, la **Terminal**.

| Para | Escribe | Ejemplo |
| --- | --- | --- |
| Saber en qué carpeta estás | `pwd` | `/home/ana` |
| Ver qué hay en la carpeta | `ls` | |
| Entrar a una carpeta | `cd nombre` | `cd bioinformatica` |
| Subir una carpeta | `cd ..` | |
| Volver a tu carpeta personal | `cd ~` | (`~` es tu carpeta personal) |
| Detener un programa que está corriendo | `Ctrl + C` | |
| Pegar en la terminal de Ubuntu (Windows) | clic derecho, o `Ctrl + Shift + V` | |
| Repetir un comando anterior | flecha ↑ | |

- Un comando que empieza con `sudo` pide tu contraseña de Ubuntu (la del paso 3.1).
- Cuando un comando termina, vuelve a aparecer el símbolo `$` al final de la línea. Mientras no aparezca, el comando
  sigue trabajando: espera.
- Si algo sale en inglés con la palabra `error`, copia el mensaje completo: casi siempre dice qué falta.

---

## 5. Bajar el proyecto desde GitHub

**Qué:** copiar el código del proyecto a tu computador.
**Por qué:** el repositorio es **privado**. Necesitas una cuenta de GitHub y que el dueño (`sciencegalliart`) te agregue
como colaborador.

### 5.1 Instalar git y la herramienta de GitHub

En Ubuntu o WSL:

```bash
sudo apt update
sudo apt install -y git gh
```

En Mac: instala [Homebrew](https://brew.sh) y luego `brew install git gh`.

### 5.2 Iniciar sesión en GitHub

```bash
gh auth login
```

Responde así (con las flechas y Enter):
1. `GitHub.com`
2. `HTTPS`
3. `Yes` (usar las credenciales de GitHub para git)
4. `Login with a web browser`

Te muestra un código de 8 letras. Ábrelo en el navegador como te indica (en WSL, copia la dirección en el navegador de
Windows), pega el código y autoriza.

### 5.3 Clonar el proyecto

```bash
mkdir -p ~/bioinformatica/proyecto
cd ~/bioinformatica/proyecto
gh repo clone sciencegalliart/solanascan
cd solanascan
git checkout ifph
```

- `git checkout ifph`: la rama `ifph` tiene el proyecto completo (IFPH + SolanaScan, GToTree, lecturas largas).
  Cuando se fusione el pull request #2, `main` tendrá lo mismo.
- Desde ahora, **todos los comandos se escriben dentro de esta carpeta** (`~/bioinformatica/proyecto/solanascan`).
  Si cierras la terminal, al volver escribe primero `cd ~/bioinformatica/proyecto/solanascan`.

---

## 6. Instalar los programas, camino A: Ubuntu o WSL (probado)

Así está instalado el equipo donde se probó. Son tres partes: los programas de bioinformática, dos programas sueltos y
Python con sus librerías.

### 6.1 Programas de bioinformática (con `apt`, el instalador de Ubuntu)

```bash
sudo apt update
sudo apt install -y python3-venv python3-pip curl unzip \
    ncbi-blast+ mafft iqtree diamond-aligner spades fastp fastqc
```

Tarda de 2 a 10 minutos. Qué es cada uno:

| Programa | Para qué lo usa IFPH | Versión probada |
| --- | --- | --- |
| `ncbi-blast+` | buscar los genes marcadores (gyrB, rpoD, rpoB) | 2.12.0 |
| `mafft` | alinear esos genes | 7.490 |
| `iqtree` | construir el árbol filogenético | 2.0.7 |
| `diamond-aligner` | buscar genes de virulencia contra PHI-base | 2.0.14 |
| `spades` | ensamblar lecturas Illumina | 3.13.1 |
| `fastp`, `fastqc` | revisar y limpiar la calidad de las lecturas Illumina | 0.20.1 y 0.11.9 |

### 6.2 fastANI y `datasets` (no están en `apt`)

**Qué:** fastANI calcula el ANI (la similitud de un genoma con las referencias). `datasets` baja genomas de NCBI.
**Dónde:** van en `~/bioinformatica/software/`. `ifph.py` los busca ahí aunque no estén en el `PATH`
(`config.CARPETAS_PROGRAMAS_EXTRA`).

```bash
mkdir -p ~/bioinformatica/software/fastani ~/bioinformatica/software/ncbi

# fastANI 1.34 (GitHub: ParBLiSS/FastANI)
cd ~/bioinformatica/software/fastani
curl -L -o fastani.zip https://github.com/ParBLiSS/FastANI/releases/download/v1.34/fastANI-linux64-v1.34.zip
unzip -o fastani.zip
chmod +x fastANI

# datasets (NCBI)
cd ~/bioinformatica/software/ncbi
curl -L -o datasets https://ftp.ncbi.nlm.nih.gov/pub/datasets/command-line/v2/linux-amd64/datasets
chmod +x datasets

# Volver al proyecto
cd ~/bioinformatica/proyecto/solanascan
```

### 6.3 Python y sus librerías (en un entorno virtual)

**Qué:** un entorno virtual (`.venv`) es una carpeta con un Python propio del proyecto y sus librerías (pandas,
Biopython, Streamlit...).
**Por qué:** así no se mezclan con el Python del sistema ni con otros proyectos.

```bash
cd ~/bioinformatica/proyecto/solanascan
python3 -m venv .venv
source .venv/bin/activate
pip install --upgrade pip
pip install -r requirements.txt
```

- Después de `source .venv/bin/activate`, el comienzo de la línea dice `(.venv)`: el entorno está activo.
- **Cada vez** que abras una terminal nueva para usar IFPH hay que activarlo de nuevo (sección 15).

Sigue con la sección 8 (opcional) o salta a la 9.

---

## 7. Instalar los programas, camino B: conda (Mac y otros Linux)

> **No probado de punta a punta.** El 2026-12-01 se comprobó que todos estos programas existen en bioconda para Linux,
> Mac Intel (`osx-64`) y Mac Apple Silicon (`osx-arm64`). En Mac las versiones son más nuevas que las probadas
> (por ejemplo, IQ-TREE 3 y SPAdes 4); `ifph.py` acepta `iqtree3`, `iqtree2` o `iqtree`.

**Qué es conda:** un instalador de programas científicos que funciona igual en Linux y en Mac. Se usa Miniforge, una
versión libre de conda.

### 7.1 Instalar Miniforge

Linux (procesador Intel/AMD):

```bash
cd ~
curl -L -O https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3-Linux-x86_64.sh -b -p ~/miniforge3
```

Mac con Apple M1/M2/M3 (en el menú  → "Acerca de este Mac" dice "Chip Apple"):

```bash
cd ~
curl -L -O https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-MacOSX-arm64.sh
bash Miniforge3-MacOSX-arm64.sh -b -p ~/miniforge3
```

Mac con Intel: igual, pero con `Miniforge3-MacOSX-x86_64.sh`.

La opción `-b` instala sin preguntas y sin cambiar la configuración de tu terminal. `ifph.py` busca conda en
`~/miniforge3` (`config.CONDA_POSIBLES`), así que no hay que tocar nada más.

### 7.2 Crear el ambiente `ifph` con todo

El archivo `environment.yml` del proyecto trae la lista de programas y de librerías de Python (las mismas de `requirements.txt`):

```bash
cd ~/bioinformatica/proyecto/solanascan
~/miniforge3/bin/conda env create -f environment.yml
source ~/miniforge3/bin/activate ifph
```

Tarda de 5 a 15 minutos. El 2026-12-01 se comprobó que conda puede resolver este archivo (sin instalarlo, con `--dry-run`) para
Linux, Mac Intel y Mac Apple Silicon. Instala versiones más nuevas que las probadas con `apt`: IQ-TREE 3.1.4, SPAdes 4.3,
BLAST 2.17, DIAMOND 2.2. Si algo cambia por eso, avisa al equipo.

**Cada vez** que abras una terminal nueva: `source ~/miniforge3/bin/activate ifph` (en vez del `.venv` del camino A).

---

## 8. Opcional: GToTree y Flye

Solo hacen falta si los vas a usar. Sin ellos funciona todo lo demás.

| Programa | Para qué | Cuándo lo necesitas |
| --- | --- | --- |
| **GToTree** | un árbol con ~170 genes (más resolución que los 3 genes de MLSA, pero ~48 min en vez de ~2) | si eliges `--arbol gtotree` o "gtotree" en la app |
| **Flye** | ensamblar lecturas largas (Nanopore o PacBio) | si vas a subir lecturas largas |

Los dos se instalan con conda, cada uno en su propio ambiente (necesitan otras versiones de Python).
Si hiciste el camino A, primero instala Miniforge (sección 7.1, solo esa parte).

```bash
cd ~/bioinformatica/proyecto/solanascan

# GToTree (~2,1 GB; probado, versión 1.8.19)
~/miniforge3/bin/conda env create -f environment_gtotree.yml

# Flye (~280 MB; probado, versión 2.9.7)
~/miniforge3/bin/conda env create -f environment_flye.yml
```

(Es lo mismo que `conda create -n gtotree -c conda-forge -c bioconda gtotree`, como se instalaron en el equipo de prueba.)

**No hay que activarlos.** `ifph.py` los encuentra solo si se llaman exactamente `gtotree` y `flye`.

---

## 9. Comprobar que todo quedó bien

Con el entorno activo (verás `(.venv)` o `(ifph)` al comienzo de la línea):

```bash
cd ~/bioinformatica/proyecto/solanascan
python scripts/revisar_instalacion.py
```

Este script revisa cada programa y librería y dice cuál falta y en qué sección de esta guía se instala.
Algo así es lo que debe salir:

```
OK  fastANI          1.33  (para el ANI)
OK  blastn           2.12.0+
...
--  GToTree          no está (opcional: sección 8)
Todo lo necesario está instalado.
```

(fastANI 1.34 dice "1.33" al preguntarle la versión: es un error del propio programa, no un problema.)

Después, las pruebas automáticas de la parte de SolanaScan (~1 minuto):

```bash
pytest pruebas -q
```

Al final debe decir `passed` y ningún `failed`.

---

## 10. Bajar los datos de prueba

Los genomas y las lecturas **no** vienen con el proyecto: pesan mucho para GitHub. Se bajan de NCBI y de ENA, que son
bases de datos públicas, con estos scripts:

| Qué baja | Comando | Pesa | Tarda |
| --- | --- | --- | --- |
| 3 genomas de muestra, los 2 controles y lecturas Illumina de una muestra (M04) | `bash scripts/descargar_muestras_prueba.sh` | ~700 MB | 5-15 min |
| 20 genomas públicos (M01 a M20 de la prueba grande; los controles los baja el script anterior) | `python scripts/descargar_genomas.py --tabla datos/prueba_muchas/accesiones.csv --destino datos/muestras` | ~130 MB | 3-5 min |
| Lecturas largas Nanopore de 2 muestras (M21 y M22) | `bash scripts/descargar_lecturas_largas.sh` | ~1,3 GB | ~10 min |
| Las 14 referencias | se bajan solas en la primera corrida | ~70 MB | 2-3 min |

Para empezar basta con el primero:

```bash
cd ~/bioinformatica/proyecto/solanascan
bash scripts/descargar_muestras_prueba.sh
python scripts/descargar_genomas.py --tabla datos/prueba_muchas/accesiones.csv --destino datos/muestras
```

Quedan en `datos/muestras/`.

---

## 11. Primera corrida por terminal

**Qué:** 3 genomas (uno de *Pseudomonas* y dos de *Xanthomonas*) más los dos controles.
**Por qué:** es lo más rápido (~1-2 min, más 2-3 min la primera vez para bajar las referencias), y sirve para ver que
todo funciona.

```bash
cd ~/bioinformatica/proyecto/solanascan
source .venv/bin/activate          # o: source ~/miniforge3/bin/activate ifph
cat > /tmp/mi_primera_prueba.csv <<'EOF'
id_muestra,genoma,lecturas_r1,lecturas_r2,plataforma,fecha,hospedante_origen,municipio
M01,datos/muestras/M01.fasta,,,Illumina,2026-12-01,tomate,
M09,datos/muestras/M09.fasta,,,Illumina,2026-12-01,pimentón,
M15,datos/muestras/M15.fasta,,,Illumina,2026-12-01,tomate,
CTRL_POS,datos/muestras/CTRL_POS.fasta,,,Illumina,2026-12-01,,
CTRL_NEG,datos/muestras/CTRL_NEG.fasta,,,Illumina,2026-12-01,,
EOF
python ifph.py --muestras /tmp/mi_primera_prueba.csv --controles datos/prueba_real/controles.csv --nombre mi_primera_prueba
```

Verás las etapas `[0]` a `[7]`. Al final debe decir **"IFPH terminó"**. Lo que salió en el equipo de prueba:
- M01: *P. syringae* pv. *tomato*;
- M09: *X. euvesicatoria* pv. *euvesicatoria*;
- M15: *X. hortorum* pv. *gardneri*;

las tres con confianza alta, y la corrida válida.

Otras pruebas listas:

```bash
# 6 muestras; una llega como lecturas Illumina y se ensambla (~20-45 min)
python ifph.py --muestras datos/prueba_real/muestras.csv --controles datos/prueba_real/controles.csv --nombre prueba_6 --max-pares 250000

# 20 muestras y 2 controles, todos genomas (~25 min con 8 hilos)
python ifph.py --muestras datos/prueba_muchas/muestras.csv --controles datos/prueba_muchas/controles.csv --nombre prueba_22 --hilos 8

# 2 muestras de lecturas largas Nanopore (necesita Flye, sección 8; ~45 min)
python ifph.py --muestras datos/prueba_largas/muestras.csv --controles datos/prueba_largas/controles.csv --nombre prueba_largas --hilos 8
```

---

## 12. Usar la app web

### 12.1 Abrirla

```bash
cd ~/bioinformatica/proyecto/solanascan
source .venv/bin/activate          # o: source ~/miniforge3/bin/activate ifph
streamlit run app.py
```

La terminal muestra `Local URL: http://localhost:8501`. Abre esa dirección en el navegador (en Windows: Edge o Chrome
de Windows, funciona aunque la app corra en WSL).
**No cierres la terminal** mientras uses la app. Para apagarla: `Ctrl + C` en la terminal.

### 12.2 Los tres modos (barra de la izquierda)

| Modo | Para qué | Qué subes |
| --- | --- | --- |
| **Flujo completo** | de la secuencia al reporte | genomas `.fasta`, lecturas Illumina `_R1`/`_R2.fastq.gz` o lecturas largas `.fastq.gz` |
| **Solo SolanaScan** | ver el reporte de resultados que ya existen | los 7 archivos de una corrida, o los ejemplos que trae |
| **Ver una corrida ya hecha** | abrir corridas anteriores o seguir una que está corriendo | nada |

### 12.3 Flujo completo, paso a paso

1. **Sube los archivos.** Arrástralos al recuadro; puedes subir varios a la vez (para probar: `M01.fasta`,
   `M09.fasta` y `M15.fasta` de `datos/muestras/`; en Windows están en `\\wsl$\Ubuntu-22.04\home\<usuario>\bioinformatica\proyecto\solanascan\datos\muestras`).
   La app revisa que cada archivo sea de verdad ADN y un genoma: un gen suelto o un archivo de proteínas da error.
2. **Revisa la tabla de muestras.** Puedes cambiar el ID (solo letras, números y `_`), el hospedante, la fecha y el
   municipio.
3. **Controles.** Deja marcada la casilla de los controles de prueba (necesitan `descargar_muestras_prueba.sh`).
   Sin controles, la corrida sale "no evaluada".
4. **Opciones.** Hilos, máximo de pares de lecturas (déjalo en 400 000 si tienes 4 GB de RAM) y tipo de árbol
   (`mlsa` es el rápido).
5. **"Correr el flujo completo".** La página muestra el avance de las 8 etapas. Puedes cerrar el navegador: la corrida
   sigue. Para volver a verla: **Ver una corrida ya hecha**.
6. **Resultados.** Al terminar aparecen en la misma página: una tarjeta por muestra, el reporte completo y los botones
   para descargarlo.

### 12.4 Solo SolanaScan

Elige **"Corrida real de ejemplo"** para ver en segundos un reporte con resultados reales, sin correr nada.
Están las corridas de 6 y de 22 muestras, la de lecturas largas y siete corridas con errores a propósito.

---

## 13. Correr tus propias muestras

### 13.1 Si tienes genomas o lecturas propias

- Cópialos a `datos/muestras/` (en Windows, arrástralos con el Explorador a
  `\\wsl$\Ubuntu-22.04\home\<usuario>\bioinformatica\proyecto\solanascan\datos\muestras`).
- **Nombres:** usa el ID de la muestra (`M30.fasta`). Para Illumina, los dos archivos terminan en `_R1` y `_R2`
  (`M30_R1.fastq.gz`, `M30_R2.fastq.gz`). Para lecturas largas, un archivo sin `_R1` ni `_1` (`M31_nanopore.fastq.gz`).
- **Con la app:** súbelos y listo.
- **Por terminal:** escribe un `muestras.csv` (una fila por muestra) como los de `datos/prueba_real/` (Illumina y
  genomas) o `datos/prueba_largas/` (lecturas largas), y córrelo con `python ifph.py --muestras <tu archivo> ...`.

### 13.2 Si quieres bajar muestras públicas

- **Genomas:** búscalos en <https://www.ncbi.nlm.nih.gov/datasets/genome/> (por ejemplo, "Xanthomonas perforans").
  Copia el número de acceso (empieza con `GCF_` o `GCA_`) y bájalo así:

  ```bash
  ~/bioinformatica/software/ncbi/datasets download genome accession GCF_002966555.1 --include genome --filename M30.zip
  unzip M30.zip -d M30_tmp && cp M30_tmp/ncbi_dataset/data/*/*.fna datos/muestras/M30.fasta && rm -r M30.zip M30_tmp
  ```

- **Lecturas:** búscalas en ENA (<https://www.ebi.ac.uk/ena/browser/>). Empiezan con `SRR` o `ERR`. Los enlaces para
  bajarlas están en la pestaña "Read Files". Detalle y ejemplos: `docs/GUIA_IFPH.md`, sección 4.

### 13.3 Qué organismos sirven

Puedes subir cualquier bacteria, pero solo se identifican las especies que tienen referencia: las 14 de
`docs/referencias_solanaceas.csv`. Otra especie sale como "especie no determinada", y eso no es un error del programa.

---

## 14. Dónde quedan los resultados y cómo leerlos

Cada corrida crea `corridas/<nombre>/`:

| Archivo o carpeta | Qué es |
| --- | --- |
| `reportes/<muestra>/reporte.html` | **el reporte de cada muestra**: ábrelo con doble clic (en Windows, por `\\wsl$\...`) |
| `reportes/resultados_muestras.csv` | una fila por muestra: especie, patovar, confianza y motivo |
| `reportes/resumen_corrida.csv` | estado de la corrida (según los controles) y conteos |
| `reportes/arbol_muestras.png`, `ani_vs_umbral.png`, `mapa_virulencia.png` | árbol solo con las muestras, ANI de cada muestra frente al umbral y genes de virulencia por muestra |
| `ani.tsv`, `blast.tsv`, `virulencia.tsv`, `arbol.nwk`, `referencias.csv`, `controles.csv`, `metadatos.csv` | los 7 archivos de la corrida (qué trae cada uno: `docs/GUIA_IFPH.md`, sección 7) |
| `registro_ifph.json` | cuánto tardó cada etapa y con qué opciones se corrió |
| `trabajo/` | archivos intermedios (ensamblajes, alineamientos...) |

**Cómo leer un reporte:**
- **Estado de la corrida:** verde = válida (los controles dieron lo esperado); rojo = no confiable; gris = sin controles.
- **Confianza** de la especie: junta tres evidencias.
  - ANI ≥ 95 % con una referencia.
  - Genes marcadores que coinciden con esa referencia.
  - Vecino más cercano en el árbol, con bootstrap ≥ 70.

  Si coinciden las tres, la confianza es alta.
- **Patovar:** se compara con los genes de virulencia típicos de cada patovar (índice de Jaccard ≥ 0,6). Es una
  sugerencia, no un diagnóstico.
- La pestaña **"Cómo leer los resultados"** de la app lo explica con más detalle.

---

## 15. Cada vez que vuelvas a usarlo

```bash
cd ~/bioinformatica/proyecto/solanascan
git pull                           # trae los cambios nuevos de GitHub (si los hay)
source .venv/bin/activate          # camino A   (o: source ~/miniforge3/bin/activate ifph  en el camino B)
streamlit run app.py               # o python ifph.py ...
```

En Windows, primero abre **Ubuntu 22.04** desde el menú Inicio.

---

## 16. Problemas comunes

| Qué ves | Qué pasa | Qué hacer |
| --- | --- | --- |
| `command not found: python` | en Ubuntu se llama `python3`; o el entorno no está activo | `source .venv/bin/activate` y vuelve a intentar |
| `No module named pandas` (o streamlit, Bio...) | el entorno no está activo, o faltó el `pip install` | `source .venv/bin/activate && pip install -r requirements.txt` |
| `Faltan programas: fastANI` | fastANI no está en `~/bioinformatica/software/fastani/` | repite la sección 6.2 |
| `Faltan programas: spades.py` (u otro) | faltó un paquete de `apt` | repite la sección 6.1 |
| `GToTree no está disponible` o `Flye no está disponible` | falta el ambiente de conda | sección 8 |
| `Hay archivos que no sirven: ... no un genoma` | subiste un gen suelto, un archivo de proteínas o algo que no es ADN | usa el genoma completo (millones de pb) en FASTA de ADN |
| `Ya existe corridas/...` | ya hay una corrida con ese nombre | usa otro `--nombre` |
| La corrida se detiene con "signal 9" o "ran out of memory" | falta memoria | menos `--hilos`, menos `--max-pares`, o más memoria para WSL (sección 3.2); cierra otros programas |
| La app se queda en "cargando" | el navegador no conectó | abre a mano `http://localhost:8501`; revisa que la terminal siga abierta |
| `Permission denied` al correr un script | el archivo perdió el permiso de ejecutarse | córrelo con `bash scripts/<nombre>.sh` |
| `gh repo clone` dice "not found" | no tienes acceso al repositorio privado | pide que te agreguen como colaborador y repite `gh auth login` |
| Las descargas son muy lentas | el servidor está lento desde tu red | espera, o pruébalo más tarde; `descargar_lecturas_largas.sh` ya usa el servidor más rápido de los probados |
| `pytest` muestra fallos en `tests/test_assembly.py` o `tests/test_host_filter.py` | son 6 pruebas originales de IFPH que necesitan datos o `minimap2` | es conocido (problema T14 de la bitácora del repositorio del curso); no afecta el flujo |

Si nada de esto sirve, copia el mensaje de error completo y el comando que escribiste, y escríbele al equipo.

---

## 17. Glosario

| Palabra | Qué es |
| --- | --- |
| **FASTA** | archivo de texto con secuencias: una línea que empieza con `>` (el nombre) y debajo las letras A, C, G, T |
| **FASTQ** | como FASTA, pero cada letra trae su calidad; es lo que entrega el secuenciador |
| **Lectura** (*read*) | un trozo de ADN leído por el secuenciador |
| **Illumina** | secuenciador de lecturas cortas (~150 letras), muy exactas, en pares (R1 y R2) |
| **Nanopore / PacBio** | secuenciadores de lecturas largas (miles de letras) |
| **Ensamblar** | unir las lecturas para reconstruir el genoma (SPAdes para Illumina, Flye para lecturas largas) |
| **Contig** | un trozo continuo del genoma ensamblado; si es **circular**, está completo (cromosoma o plásmido) |
| **pb** | pares de bases; un genoma de *Xanthomonas* tiene ~5 millones (5 Mb) |
| **Cobertura (40x)** | cuántas veces, en promedio, se leyó cada letra del genoma |
| **ANI** | identidad promedio de nucleótidos entre dos genomas; ≥ 95 % = misma especie |
| **Genes marcadores** | genes que todas las bacterias tienen y que cambian poco (gyrB, rpoD, rpoB); sirven para comparar especies |
| **Árbol filogenético** | dibujo de qué tan emparentados están los genomas; el **bootstrap** dice cuánto apoyo tiene cada rama (0-100) |
| **Patovar** (pv.) | grupo dentro de una especie que ataca a ciertas plantas |
| **PHI-base** | base de datos de genes de virulencia de patógenos |
| **Referencia** | genoma conocido con el que se compara la muestra |
| **Control positivo / negativo** | muestras de resultado conocido para comprobar que la corrida salió bien |
| **WSL** | Windows Subsystem for Linux: un Ubuntu dentro de Windows |
| **conda / Miniforge** | instalador de programas científicos |
| **Entorno virtual** (`.venv`) | carpeta con el Python del proyecto y sus librerías |
| **Terminal** | ventana donde se escriben comandos |
