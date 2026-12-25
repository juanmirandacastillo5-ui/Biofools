import pandas as pd
import streamlit as st

import ui
from core import solutions as sol

ui.header(
    "Soluciones y diluciones",
    "Cuánto pesar, cuánto pipetear y cuánto diluyente añadir.",
    "Bioquímica", "Básico", "Estudiantes · Laboratorio",
)

COMMON = {
    "— elegir un reactivo —": None,
    "NaCl": 58.44,
    "KCl": 74.55,
    "Tris base": 121.14,
    "Tris-HCl": 157.60,
    "Glucosa": 180.16,
    "Glicina": 75.07,
    "SDS": 288.38,
    "EDTA disódico dihidrato (Na₂EDTA·2H₂O)": 372.24,
    "MgCl₂·6H₂O": 203.30,
    "CaCl₂·2H₂O": 147.01,
    "NaOH": 40.00,
}

tab_use, tab_theory, tab_calc = st.tabs(["¿Para qué sirve?", "Fundamento", "Calculadora"])

with tab_use:
    st.markdown(
        """
Casi todo experimento de laboratorio empieza preparando soluciones. Esta herramienta resuelve tres tareas habituales:

- **Pesar un soluto:** cuántos gramos necesitas para preparar un volumen dado a una concentración molar dada (y el camino inverso).
- **Diluir un stock:** cuánto stock y cuánto diluyente mezclar para obtener la concentración y el volumen que quieres.
- **Dilución seriada:** la concentración de cada tubo de una serie, por ejemplo para curvas patrón o recuentos de UFC.

Úsala para comprobar tus cuentas antes de ir al laboratorio, no para dejar de entenderlas.
"""
    )

with tab_theory:
    st.markdown("**Molaridad.** Es la cantidad de sustancia (mol) de soluto por litro de solución:")
    st.latex(r"M = \frac{n}{V} = \frac{m / PM}{V}")
    st.markdown("De ahí, la masa que hay que pesar para un volumen $V$ y una molaridad $M$ es:")
    st.latex(r"m = M \cdot V \cdot PM")
    st.markdown(
        "con $m$ en gramos, $M$ en mol/L, $V$ en litros y $PM$ en g/mol. "
        "**Ejemplo:** 500 mL de Tris 50 mM (PM 121,14) → 0,050 × 0,500 × 121,14 = 3,03 g."
    )
    st.markdown("**Dilución.** Al diluir se añade disolvente, pero la cantidad de soluto no cambia. Por eso:")
    st.latex(r"C_1 \cdot V_1 = C_2 \cdot V_2")
    st.markdown(
        "donde 1 es el stock y 2 la solución final. Las unidades deben ser las mismas a ambos lados "
        "(mM con mM, mL con mL). El volumen de diluyente es $V_2 - V_1$, y el **factor de dilución** es $C_1/C_2$."
    )
    st.markdown("**Dilución seriada.** Si cada paso diluye por un factor $f$, tras $n$ pasos la concentración es:")
    st.latex(r"C_n = \frac{C_0}{f^{\,n}}")
    st.warning(
        "El peso molecular depende de la forma del reactivo (sal anhidra o hidratada, base o clorhidrato). "
        "Usa siempre el PM que figura en la etiqueta del frasco."
    )

with tab_calc:
    mode = st.radio(
        "¿Qué quieres hacer?",
        ["Pesar un soluto", "Diluir un stock (C₁V₁ = C₂V₂)", "Dilución seriada"],
        horizontal=True,
    )

    if mode == "Pesar un soluto":
        direction = st.radio("Calcular", ["Masa a pesar", "Molaridad a partir de la masa"], horizontal=True)
        choice = st.selectbox("Reactivo habitual (rellena el PM; puedes cambiarlo)", list(COMMON))
        pm_default = COMMON[choice] or 58.44
        c1, c2, c3 = st.columns(3)
        pm = c1.number_input("Peso molecular (g/mol)", min_value=0.0001, value=float(pm_default), format="%.4f", key=f"pm_{choice}")
        vol_val = c2.number_input("Volumen", min_value=0.0, value=500.0, format="%.4g")
        vol_unit = c3.selectbox("Unidad de volumen", list(sol.VOL_UNITS), index=1)
        vol_l = vol_val * sol.VOL_UNITS[vol_unit]

        try:
            if direction == "Masa a pesar":
                d1, d2 = st.columns(2)
                conc_val = d1.number_input("Concentración deseada", min_value=0.0, value=50.0, format="%.4g")
                conc_unit = d2.selectbox("Unidad de concentración", list(sol.CONC_UNITS), index=1)
                grams = sol.mass_needed(pm, conc_val * sol.CONC_UNITS[conc_unit], vol_l)
                unit = "g" if grams >= 1 else ("mg" if grams >= 1e-3 else "µg")
                st.metric("Masa a pesar", f"{ui.fmt(grams / sol.MASS_UNITS[unit])} {unit}")
                st.markdown(
                    f"Pesa **{ui.fmt(grams / sol.MASS_UNITS[unit])} {unit}**, disuélvelos en algo menos del volumen final "
                    f"y enrasa hasta **{ui.fmt(vol_val)} {vol_unit}**."
                )
                st.caption(f"Cuenta: m = {ui.fmt(conc_val * sol.CONC_UNITS[conc_unit])} mol/L × {ui.fmt(vol_l)} L × {ui.fmt(pm)} g/mol")
            else:
                d1, d2 = st.columns(2)
                mass_val = d1.number_input("Masa pesada", min_value=0.0, value=3.0285, format="%.5g")
                mass_unit = d2.selectbox("Unidad de masa", list(sol.MASS_UNITS), index=0)
                m = sol.molarity_from_mass(pm, mass_val * sol.MASS_UNITS[mass_unit], vol_l)
                st.metric("Molaridad", f"{ui.fmt(m)} M", help="mol/L")
                st.write(f"Equivale a **{ui.fmt(m * 1e3)} mM** o **{ui.fmt(m * 1e6)} µM**.")
        except ValueError as e:
            st.error(str(e))

    elif mode.startswith("Diluir"):
        target_label = st.radio(
            "¿Qué quieres calcular?",
            ["Volumen de stock (V₁)", "Concentración final (C₂)", "Concentración del stock (C₁)", "Volumen final (V₂)"],
            horizontal=True,
        )
        target = {"Volumen de stock (V₁)": "v1", "Concentración final (C₂)": "c2",
                  "Concentración del stock (C₁)": "c1", "Volumen final (V₂)": "v2"}[target_label]
        u1, u2 = st.columns(2)
        cu = u1.selectbox("Unidad de concentración", list(sol.CONC_UNITS), index=1)
        vu = u2.selectbox("Unidad de volumen", list(sol.VOL_UNITS), index=1)

        defaults = {"c1": 1000.0, "v1": 1.0, "c2": 50.0, "v2": 100.0}
        labels = {"c1": f"C₁ · concentración del stock ({cu})", "v1": f"V₁ · volumen de stock ({vu})",
                  "c2": f"C₂ · concentración final ({cu})", "v2": f"V₂ · volumen final ({vu})"}
        inputs = {}
        cols = st.columns(3)
        k = 0
        for key in ("c1", "v1", "c2", "v2"):
            if key == target:
                inputs[key] = None
            else:
                inputs[key] = cols[k % 3].number_input(labels[key], min_value=0.0, value=defaults[key], format="%.6g", key=f"dil_{key}_{target}")
                k += 1
        try:
            r = sol.dilution_solve(**inputs)
            unit_of = {"c1": cu, "c2": cu, "v1": vu, "v2": vu}
            st.metric(labels[target].split(" (")[0], f"{ui.fmt(r[target])} {unit_of[target]}")
            for w in r["avisos"]:
                st.warning(w)
            if not r["avisos"]:
                st.success(
                    f"Mezcla **{ui.fmt(r['v1'])} {vu}** de stock con **{ui.fmt(r['diluyente'])} {vu}** de diluyente "
                    f"para obtener **{ui.fmt(r['v2'])} {vu}** a **{ui.fmt(r['c2'])} {cu}** "
                    f"(factor de dilución 1:{ui.fmt(r['factor'])})."
                )
        except ValueError as e:
            st.error(str(e))

    else:
        a, b, c, d = st.columns(4)
        c0 = a.number_input("Concentración inicial", min_value=0.0, value=1.0, format="%.6g")
        unit = b.text_input("Unidad", value="M")
        factor = c.number_input("Factor de dilución por paso", min_value=1.01, value=10.0, format="%.4g")
        steps = int(d.number_input("Número de pasos", min_value=1, max_value=20, value=6, step=1))
        try:
            concs = sol.serial_dilution(c0, factor, steps)
            df = pd.DataFrame(
                {
                    "Tubo": ["Stock"] + [f"Tubo {i}" for i in range(1, steps + 1)],
                    "Factor acumulado": [f"1:{ui.fmt(factor ** i)}" for i in range(steps + 1)],
                    f"Concentración ({unit})": [ui.fmt(x) for x in concs],
                }
            )
            st.dataframe(df, hide_index=True, width="stretch")
            st.caption(
                f"Cada paso: 1 parte de la dilución anterior + {ui.fmt(factor - 1)} partes de diluyente "
                f"(p. ej. 100 µL + {ui.fmt(100 * (factor - 1))} µL)."
            )
        except ValueError as e:
            st.error(str(e))

ui.footer()
