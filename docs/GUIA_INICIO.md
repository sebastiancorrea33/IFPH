# Guía de inicio: de cero a trabajar con Claude Code

Esta guía es el **Paso 0** del `PLAN.md`. Se hace una sola vez. Todos los comandos van en la
terminal de **Ubuntu (WSL)**, no en PowerShell.

> Consejo: trabaja dentro de Ubuntu (`~/bioinformatica/proyecto/...`) y no en `/mnt/c/...`.
> Es mucho más rápido y evita problemas de permisos.

---

## 1. Instalar las herramientas básicas

Abre **Ubuntu** desde el menú de inicio de Windows y ejecuta:

```bash
sudo apt update
sudo apt install -y git python3-venv python3-pip unzip gh
```

- `git`: control de versiones.
- `python3-venv`: para crear entornos virtuales.
- `gh`: la herramienta de GitHub para la terminal.

Comprueba que quedaron instaladas:

```bash
git --version
python3 --version
gh --version
```

## 2. Configurar git (una sola vez)

Usa el mismo correo de tu cuenta de GitHub:

```bash
git config --global user.name "Tu Nombre"
git config --global user.email "tu_correo@unal.edu.co"
git config --global init.defaultBranch main
```

## 3. Poner el kit en su carpeta

Descarga `solanascan.zip`. Queda en la carpeta Descargas de Windows. Cópialo a Ubuntu y descomprímelo
(cambia `TU_USUARIO_WINDOWS` por tu usuario de Windows):

```bash
mkdir -p ~/bioinformatica/proyecto
cp /mnt/c/Users/TU_USUARIO_WINDOWS/Downloads/solanascan.zip ~/bioinformatica/proyecto/
cd ~/bioinformatica/proyecto
unzip solanascan.zip
cd solanascan
ls
```

Debes ver `CLAUDE.md`, `PLAN.md`, `config.py`, `solanascan.py` y las carpetas `datos`, `src`, `docs`...

## 4. Crear el entorno virtual e instalar librerías

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

Cuando el entorno está activo, la terminal muestra `(.venv)` al inicio de la línea.
**Cada vez** que abras una terminal nueva para trabajar, entra a la carpeta y vuelve a activarlo:

```bash
cd ~/bioinformatica/proyecto/solanascan
source .venv/bin/activate
```

Prueba que todo funciona:

```bash
python solanascan.py
```

Debe imprimir las rutas de entrada y salida.

## 5. Crear el repositorio en GitHub

### 5.1 Primer commit local

```bash
git init
git add .
git commit -m "Estructura inicial del proyecto SolanaScan"
```

### 5.2 Conectar con tu cuenta de GitHub

```bash
gh auth login
```

Responde: `GitHub.com` → `HTTPS` → `Yes` (autenticar git) → `Login with a web browser`.
Copia el código que aparece, ábrelo en el navegador y autoriza.

### 5.3 Crear el repositorio y subir el código

```bash
gh repo create solanascan --private --source=. --remote=origin --push
```

Abre https://github.com y verifica que aparece el repositorio `solanascan` con tus archivos.

> Si `gh` te da problemas: crea el repositorio vacío desde la página de GitHub (botón **New**,
> sin README) y luego ejecuta los dos comandos que GitHub te muestra en "push an existing repository".

### 5.4 Agregar a Valentina

En GitHub: repositorio → **Settings** → **Collaborators** → **Add people** → usuario de Valentina.

**¿Privado o público?** Privado por ahora. Para publicar la página con GitHub Pages al final (Paso 14),
lo más simple es volverlo público. Los datos de prueba son simulados y los datos reales nunca se
suben (`datos/entrada/real/` está en `.gitignore`).

## 6. Instalar Claude Code

Dentro de Ubuntu:

```bash
curl -fsSL https://claude.ai/install.sh | bash
```

El instalador no muestra progreso mientras descarga; espera a que termine. Luego **cierra la terminal
y abre una nueva**, y comprueba:

```bash
claude --version
```

Si dice que `claude` no existe, revisa la sección "Fix your PATH" de la documentación oficial:
https://code.claude.com/docs/en/troubleshoot-install

## 7. Primera sesión con Claude Code

```bash
cd ~/bioinformatica/proyecto/solanascan
source .venv/bin/activate
claude
```

La primera vez te pedirá iniciar sesión con tu cuenta de Claude. Claude Code lee `CLAUDE.md`
automáticamente, así que ya conoce el proyecto, el plan y cómo quieres trabajar.

Escribe como primer mensaje:

```
/siguiente-paso
```

o, en palabras:

```
Lee CLAUDE.md y PLAN.md. Ya terminé el Paso 0. Empecemos el Paso 1 explicándome cada archivo de datos.
```

## 8. Rutina de cada sesión

1. `cd ~/bioinformatica/proyecto/solanascan && source .venv/bin/activate && claude`
2. `/siguiente-paso` → Claude te dice en qué paso vas y qué harán hoy.
3. Trabajan el paso, prueban con los datos de prueba.
4. Commit y subida:

```bash
git add .
git commit -m "Mensaje que sugirió Claude"
git push
```

## 9. (Opcional) Editor visual

Si usas VS Code en Windows, instala la extensión **WSL**. Desde la carpeta del proyecto en Ubuntu:

```bash
code .
```

Se abre VS Code conectado a Ubuntu y puedes ver los archivos mientras trabajas con Claude Code en la terminal.
