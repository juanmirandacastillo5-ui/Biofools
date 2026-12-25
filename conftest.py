import sys
from pathlib import Path

# permite `import core`, `import ui` desde los tests y desde las páginas
sys.path.insert(0, str(Path(__file__).parent))
