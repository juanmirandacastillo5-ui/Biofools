"""Elementos de interfaz comunes a todas las herramientas."""

from __future__ import annotations

import pandas as pd
import streamlit as st

DISCLAIMER = (
    "Herramienta educativa en fase de prototipo. Comprueba los resultados importantes "
    "con software validado antes de usarlos en un trabajo o una publicación."
)

LEVEL_COLORS = {"Básico": "green", "Intermedio": "orange", "Avanzado": "red"}


def header(title: str, subtitle: str, area: str, level: str, audience: str) -> None:
    st.title(title)
    st.caption(subtitle)
    badges = f":blue-badge[{area}] :{LEVEL_COLORS.get(level, 'gray')}-badge[{level}] :gray-badge[{audience}]"
    st.markdown(badges)


def footer() -> None:
    st.divider()
    st.caption(DISCLAIMER)


def load_table(uploaded) -> pd.DataFrame:
    """Lee un CSV/TSV/Excel subido por el usuario. Acepta coma decimal y separador ; o tabulador."""
    name = uploaded.name.lower()
    if name.endswith((".xlsx", ".xls")):
        df = pd.read_excel(uploaded)
    else:
        df = pd.read_csv(uploaded, sep=None, engine="python", dtype=str)
        for col in df.columns:
            df[col] = pd.to_numeric(df[col].astype(str).str.strip().str.replace(",", ".", regex=False), errors="coerce")
    return df.apply(pd.to_numeric, errors="coerce")


def fmt(x: float, digits: int = 4) -> str:
    """Formato legible con cifras significativas, sin notación científica innecesaria."""
    if x is None or x != x:
        return "—"
    if x == 0:
        return "0"
    if abs(x) >= 1e5 or abs(x) < 1e-3:
        return f"{x:.{digits - 1}e}"
    return f"{x:.{digits}g}"
