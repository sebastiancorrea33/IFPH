"""Ejecuta identificar sobre la corrida de ejemplo preparada por preparar_datos_prueba.sh."""
import sys
from pathlib import Path

RAIZ = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(RAIZ))

from modules.identification import identificar  # noqa: E402

corrida = RAIZ / "datos_prueba" / "corrida_ejemplo"
print(identificar(corrida, "M01", corrida / "referencias.csv"))
