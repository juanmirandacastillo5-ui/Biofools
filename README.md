# Biofools

Caja de herramientas web para estudiantes, docentes e investigadores de bioquímica y biotecnología.
Cada herramienta tiene tres pestañas: **¿Para qué sirve?**, **Fundamento** y **Calculadora**.

## Herramientas del prototipo

| Módulo | Herramienta | Qué hace |
|---|---|---|
| Bioquímica | Soluciones y diluciones | Masa a pesar, molaridad, C1·V1 = C2·V2, diluciones seriadas |
| Bioquímica | Cinética enzimática | Michaelis-Menten (Km, Vmax, IC 95 %), Lineweaver-Burk, inhibición reversible con comparación de modelos (AICc) |
| Biología molecular | Secuencias y ORF | Limpieza de FASTA, complementaria inversa, %GC, traducción en 6 marcos, búsqueda de ORF |
| Microbiología | Curvas de crecimiento | µ, tiempo de generación, detección automática o manual de la fase exponencial |

## Cómo ejecutarlo en tu ordenador

Necesitas Python 3.10 o superior.

```bash
cd biofools
python -m venv .venv
source .venv/bin/activate        # en Windows: .venv\Scripts\activate
pip install -r requirements-dev.txt   # o requirements.txt si no vas a ejecutar las pruebas
streamlit run app.py
```

Se abrirá en tu navegador (normalmente http://localhost:8501).

## Pruebas

```bash
python -m pytest
```

Las pruebas comprueban los cálculos con casos de resultado conocido (p. ej. 500 mL de Tris 50 mM = 3,0285 g;
una población que duplica cada hora tiene µ = ln 2) y que todas las páginas se ejecutan sin errores.

## Estructura

```
app.py            navegación entre páginas
ui.py             elementos de interfaz comunes
core/             lógica científica (sin Streamlit, fácil de probar)
views/            una página por herramienta
tests/            pruebas automáticas
```

Para añadir una herramienta: lógica en `core/`, sus pruebas en `tests/`, la página en `views/` y registrarla en `app.py`.

## Aviso

Proyecto educativo en fase de prototipo. Verifica los resultados importantes con software validado.
