"""Biofools: caja de herramientas para bioquímica y biotecnología."""

from pathlib import Path

import streamlit as st

LOGO = str(Path(__file__).parent / "assets" / "biofools_logo.svg")

st.set_page_config(page_title="Biofools · Herramientas de bioquímica", page_icon=":material/science:", layout="wide")
st.logo(LOGO, size="large")

pages = {
    "Inicio": [
        st.Page("views/home.py", title="Inicio", icon=":material/home:", default=True),
    ],
    "Bioquímica": [
        st.Page("views/soluciones.py", title="Soluciones y diluciones", icon=":material/water_drop:", url_path="soluciones"),
        st.Page("views/cinetica.py", title="Cinética enzimática", icon=":material/show_chart:", url_path="cinetica"),
    ],
    "Biología molecular": [
        st.Page("views/secuencias.py", title="Secuencias y ORF", icon=":material/biotech:", url_path="secuencias"),
    ],
    "Microbiología": [
        st.Page("views/crecimiento.py", title="Curvas de crecimiento", icon=":material/trending_up:", url_path="crecimiento"),
    ],
}

st.navigation(pages).run()
