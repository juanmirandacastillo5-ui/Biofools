from pathlib import Path

import streamlit as st

import ui

st.image(str(Path(__file__).parent.parent / "assets" / "biofools_logo.svg"), width=380)
st.markdown(
    "**Caja de herramientas para estudiantes, docentes e investigadores de bioquímica y biotecnología.** "
    "Cada herramienta explica para qué sirve, el fundamento científico y te deja calcular con tus propios datos."
)
st.caption("Biofools: *bio-fools* somos quienes la usamos y *bio-tools* son las herramientas. Mira bien la «f»: lleva una «t» dentro.")

st.subheader("Herramientas disponibles")

tools = [
    ("views/soluciones.py", "Soluciones y diluciones", "Bioquímica", "Básico",
     "Gramos a pesar para una molaridad dada, diluciones C₁·V₁ = C₂·V₂ y diluciones seriadas.", ":material/water_drop:"),
    ("views/cinetica.py", "Cinética enzimática", "Bioquímica", "Intermedio",
     "Ajuste de Michaelis-Menten (Km, Vmax con intervalos de confianza) y análisis de inhibición reversible.", ":material/show_chart:"),
    ("views/secuencias.py", "Secuencias y ORF", "Biología molecular", "Básico",
     "Complementaria inversa, traducción en los seis marcos y búsqueda de ORF en ambas hebras.", ":material/biotech:"),
    ("views/crecimiento.py", "Curvas de crecimiento", "Microbiología", "Intermedio",
     "Velocidad específica de crecimiento (µ), tiempo de generación y detección de la fase exponencial.", ":material/trending_up:"),
]

cols = st.columns(2)
for idx, (path, title, area, level, desc, icon) in enumerate(tools):
    with cols[idx % 2]:
        with st.container(border=True):
            st.markdown(f"#### {title}")
            st.markdown(f":blue-badge[{area}] :{ui.LEVEL_COLORS[level]}-badge[{level}]")
            st.write(desc)
            st.page_link(path, label="Abrir herramienta", icon=icon)

st.subheader("Cómo funciona cada herramienta")
c1, c2, c3 = st.columns(3)
c1.markdown("**1. ¿Para qué sirve?**  \nCuándo usarla y qué problema resuelve.")
c2.markdown("**2. Fundamento**  \nLas ecuaciones y las ideas detrás, explicadas con calma.")
c3.markdown("**3. Calculadora**  \nTus datos, tus resultados, con avisos si algo no cuadra.")

st.info(
    "Tus datos se procesan en la sesión y no se guardan. Los cálculos están comprobados con casos de resultado "
    "conocido, pero esto es un prototipo educativo: no sustituye a software validado."
)
