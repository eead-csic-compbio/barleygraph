import os
import subprocess

def _git(*args):
    """Ejecuta un comando git en el directorio del repo; devuelve None si falla."""
    try:
        return subprocess.check_output(
            ["git", *args],
            cwd=os.path.dirname(os.path.abspath(__file__)),
            stderr=subprocess.DEVNULL,
            text=True,
        ).strip()
    except Exception:
        return None

__version__ = _git("describe", "--tags", "--always", "--dirty") or "unknown"
__versiondate__ = _git("log", "-1", "--format=%cs") or "unknown"   # YYYY-MM-DD
