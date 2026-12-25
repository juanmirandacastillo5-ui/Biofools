import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

import ui
from core import kinetics as kin

ui.header(
    "Cinética enzimática",
    "Km, Vmax y tipo de inhibición a partir de velocidades iniciales.",
    "Bioquímica", "Intermedio", "Estudiantes · Docentes · Investigación",
)

# --- datos de ejemplo (sintéticos, con ruido fijo) ---------------------------------
_rng = np.random.default_rng(7)
_S = np.array([0.5, 1, 2, 5, 10, 20, 50, 100], dtype=float)
EXAMPLE_MM = pd.DataFrame({"[S]": _S, "v": np.round(kin.michaelis_menten(_S, 100.0, 8.0) * (1 + _rng.normal(0, 0.03, _S.size)), 2)})

_rows = []
_func, _ = kin.INHIBITION_MODELS["Competitiva"]
for _i in (0.0, 5.0, 20.0):
    for _s in (1, 2, 5, 10, 20, 50, 100):
        _v = float(_func(np.array([[_s], [_i]]), 100.0, 8.0, 6.0)[0]) * (1 + _rng.normal(0, 0.03))
        _rows.append({"[S]": float(_s), "[I]": _i, "v": round(_v, 2)})
EXAMPLE_INH = pd.DataFrame(_rows)

tab_use, tab_theory, tab_calc = st.tabs(["¿Para qué sirve?", "Fundamento", "Calculadora"])

with tab_use:
    st.markdown(
        """
Cuando mides la **velocidad inicial** de una reacción enzimática a distintas concentraciones de sustrato, la curva
suele ser una hipérbola. Esta herramienta:

- **Ajusta Michaelis-Menten** a tus datos y te da **Km** y **Vmax** con su intervalo de confianza al 95 %.
- Te muestra el **gráfico de Lineweaver-Burk** (doble recíproco) para entender qué es y por qué no conviene ajustar con él.
- Analiza datos con **inhibidor**: ajusta los cuatro modelos de inhibición reversible a todas las curvas a la vez y los
  compara, para ayudarte a decidir si el inhibidor es competitivo, no competitivo, acompetitivo o mixto.

Sirve para informes de prácticas, para preparar clases y para un primer análisis rápido de datos reales.
"""
    )

with tab_theory:
    st.markdown("**Michaelis-Menten.** Para una enzima con un solo sustrato, la velocidad inicial es:")
    st.latex(r"v = \frac{V_{max}\,[S]}{K_m + [S]}")
    st.markdown(
        """
- **Vmax** es la velocidad cuando la enzima está saturada de sustrato. Depende de cuánta enzima hay: $V_{max} = k_{cat}\\,[E]_t$.
- **Km** es la concentración de sustrato a la que $v = V_{max}/2$. Es una medida de la afinidad aparente: cuanto menor Km, menos sustrato hace falta para llegar a media velocidad.
- A $[S] \\ll K_m$ la velocidad crece casi linealmente con $[S]$; a $[S] \\gg K_m$ se aplana en $V_{max}$.
"""
    )
    st.markdown("**Lineweaver-Burk.** Invirtiendo la ecuación se obtiene una recta:")
    st.latex(r"\frac{1}{v} = \frac{K_m}{V_{max}}\cdot\frac{1}{[S]} + \frac{1}{V_{max}}")
    st.markdown(
        "Es útil para *ver* el tipo de inhibición, pero deforma el error experimental (los puntos a baja $[S]$ pesan "
        "demasiado), por eso los parámetros se estiman con el **ajuste no lineal** directo."
    )
    st.markdown("**Inhibición reversible.** Con inhibidor a concentración $[I]$:")
    st.latex(r"\text{Competitiva: } v=\frac{V_{max}[S]}{K_m(1+[I]/K_i)+[S]}")
    st.latex(r"\text{No competitiva: } v=\frac{V_{max}}{1+[I]/K_i}\cdot\frac{[S]}{K_m+[S]}")
    st.latex(r"\text{Acompetitiva: } v=\frac{V_{max}[S]}{K_m+[S](1+[I]/K_i)}")
    st.latex(r"\text{Mixta: } v=\frac{V_{max}[S]}{K_m(1+[I]/K_i)+[S](1+[I]/K_i')}")
    st.markdown(
        """
| Inhibición | Efecto en Vmax | Efecto en Km | Lineweaver-Burk |
|---|---|---|---|
| Competitiva | no cambia | aumenta | rectas que se cortan en el eje y |
| No competitiva | disminuye | no cambia | rectas que se cortan en el eje x |
| Acompetitiva | disminuye | disminuye | rectas paralelas |
| Mixta | disminuye | varía | rectas que se cortan fuera de los ejes |
"""
    )
    st.markdown(
        "**Comparar modelos.** Se usa el criterio **AICc**: valora lo bien que ajusta cada modelo penalizando los que "
        "tienen más parámetros. Menor AICc es mejor, y una diferencia (ΔAICc) menor que 2 significa que los datos "
        "no permiten distinguir entre esos modelos."
    )

with tab_calc:
    sub_mm, sub_inh = st.tabs(["Michaelis-Menten", "Inhibición"])

    # ------------------------------------------------------------- Michaelis-Menten
    with sub_mm:
        c1, c2, c3 = st.columns([1, 1, 1])
        s_unit = c1.text_input("Unidad de [S]", value="mM")
        v_unit = c2.text_input("Unidad de v", value="µmol/min")
        e_total = c3.number_input("[E] total (opcional, mismas unidades de [S]; 0 = no calcular kcat)", min_value=0.0, value=0.0, format="%.6g")

        up = st.file_uploader("Sube tus datos (CSV o Excel, dos columnas: [S] y v) o edita la tabla de ejemplo", type=["csv", "tsv", "txt", "xlsx"], key="mm_up")
        if up is not None:
            try:
                df0 = ui.load_table(up).iloc[:, :2]
                df0.columns = ["[S]", "v"]
            except Exception as e:  # noqa: BLE001
                st.error(f"No se pudo leer el archivo: {e}")
                df0 = EXAMPLE_MM.copy()
        else:
            df0 = EXAMPLE_MM.copy()
        data = st.data_editor(df0, num_rows="dynamic", width="stretch", key=f"mm_editor_{up.name if up else 'ej'}")
        data = data.dropna()

        try:
            fit = kin.fit_michaelis_menten(data["[S]"], data["v"])
            m1, m2, m3 = st.columns(3)
            vmax, km = fit.params["Vmax"], fit.params["Km"]
            m1.metric(f"Vmax ({v_unit})", ui.fmt(vmax), help=f"IC 95 %: {ui.fmt(fit.ci95['Vmax'][0])} – {ui.fmt(fit.ci95['Vmax'][1])}")
            m2.metric(f"Km ({s_unit})", ui.fmt(km), help=f"IC 95 %: {ui.fmt(fit.ci95['Km'][0])} – {ui.fmt(fit.ci95['Km'][1])}")
            m3.metric("R²", f"{fit.r2:.4f}")
            st.caption(
                f"Vmax = {ui.fmt(vmax)} ± {ui.fmt(fit.stderr['Vmax'])} (IC 95 %: {ui.fmt(fit.ci95['Vmax'][0])} – {ui.fmt(fit.ci95['Vmax'][1])}) · "
                f"Km = {ui.fmt(km)} ± {ui.fmt(fit.stderr['Km'])} (IC 95 %: {ui.fmt(fit.ci95['Km'][0])} – {ui.fmt(fit.ci95['Km'][1])})"
            )
            if e_total > 0:
                kcat = vmax / e_total
                st.metric("kcat = Vmax / [E]", f"{ui.fmt(kcat)}", help="Las unidades dependen de las de v y [E]; revísalas.")
                st.caption(f"kcat/Km = {ui.fmt(kcat / km)} (eficiencia catalítica)")
            for w in fit.warnings:
                st.warning(w)

            s_arr, v_arr = data["[S]"].to_numpy(float), data["v"].to_numpy(float)
            xs = np.linspace(0, s_arr.max() * 1.1, 300)
            fig = go.Figure()
            fig.add_scatter(x=s_arr, y=v_arr, mode="markers", name="Datos", marker=dict(size=9))
            fig.add_scatter(x=xs, y=kin.michaelis_menten(xs, vmax, km), mode="lines", name="Ajuste MM")
            fig.add_hline(y=vmax, line_dash="dot", annotation_text="Vmax", opacity=0.5)
            fig.add_hline(y=vmax / 2, line_dash="dot", annotation_text="Vmax/2", opacity=0.5)
            fig.add_vline(x=km, line_dash="dot", annotation_text="Km", opacity=0.5)
            fig.update_layout(xaxis_title=f"[S] ({s_unit})", yaxis_title=f"v ({v_unit})", height=420, margin=dict(t=20))
            st.plotly_chart(fig, width="stretch")

            with st.expander("Gráfico de Lineweaver-Burk (solo para visualizar)"):
                try:
                    lb = kin.lineweaver_burk(s_arr, v_arr)
                    fig2 = go.Figure()
                    fig2.add_scatter(x=lb["x"], y=lb["y"], mode="markers", name="Datos")
                    xr = np.linspace(0, lb["x"].max() * 1.05, 50)
                    fig2.add_scatter(x=xr, y=lb["pendiente"] * xr + lb["ordenada"], mode="lines", name="Recta")
                    fig2.update_layout(xaxis_title=f"1/[S] (1/{s_unit})", yaxis_title=f"1/v (1/{v_unit})", height=360, margin=dict(t=20))
                    st.plotly_chart(fig2, width="stretch")
                    st.write(
                        f"Con la recta saldrían Vmax = {ui.fmt(lb['Vmax'])} y Km = {ui.fmt(lb['Km'])}. "
                        f"Compáralo con el ajuste no lineal: si difieren, fíate del no lineal."
                    )
                except ValueError as e:
                    st.info(str(e))

            with st.expander("¿Cómo interpretar estos resultados?"):
                st.markdown(
                    f"- A **{ui.fmt(km)} {s_unit}** de sustrato la enzima trabaja a la mitad de su velocidad máxima "
                    f"({ui.fmt(vmax / 2)} {v_unit}).\n"
                    f"- Si tu [S] máxima ({ui.fmt(s_arr.max())} {s_unit}) es mucho mayor que Km, la curva llega a saturar y Vmax es fiable; "
                    f"si no, Vmax se extrapola.\n"
                    f"- Un intervalo de confianza ancho indica que los datos no determinan bien ese parámetro: añade réplicas o puntos."
                )
        except ValueError as e:
            st.error(str(e))
        except RuntimeError:
            st.error("El ajuste no ha convergido. Revisa los datos (¿hay valores atípicos o unidades mezcladas?).")

    # ------------------------------------------------------------------- Inhibición
    with sub_inh:
        st.markdown("Introduce todas las curvas juntas: una fila por medida, con su [S], su [I] (0 para la curva sin inhibidor) y su velocidad.")
        d1, d2, d3 = st.columns(3)
        s_unit_i = d1.text_input("Unidad de [S]", value="mM", key="si")
        i_unit = d2.text_input("Unidad de [I]", value="µM", key="ii")
        v_unit_i = d3.text_input("Unidad de v", value="µmol/min", key="vi")
        up2 = st.file_uploader("Sube tus datos (3 columnas: [S], [I], v) o edita el ejemplo", type=["csv", "tsv", "txt", "xlsx"], key="inh_up")
        if up2 is not None:
            try:
                df1 = ui.load_table(up2).iloc[:, :3]
                df1.columns = ["[S]", "[I]", "v"]
            except Exception as e:  # noqa: BLE001
                st.error(f"No se pudo leer el archivo: {e}")
                df1 = EXAMPLE_INH.copy()
        else:
            df1 = EXAMPLE_INH.copy()
        data_i = st.data_editor(df1, num_rows="dynamic", width="stretch", key=f"inh_editor_{up2.name if up2 else 'ej'}").dropna()

        try:
            results = kin.compare_inhibition_models(data_i["[S]"], data_i["[I]"], data_i["v"])
            if not results:
                st.error("Ningún modelo ha podido ajustarse a estos datos.")
            else:
                best = results[0]
                i_scale = float(data_i["[I]"].max()) or 1.0

                def show_param(name, val):
                    # una Ki enorme frente a las [I] ensayadas equivale a "sin efecto": no es identificable
                    if name.startswith("Ki") and val > 1e4 * i_scale:
                        return "≫ [I] (no identificable)"
                    return ui.fmt(val)

                rows = []
                for r in results:
                    rows.append(
                        {
                            "Modelo": r.model,
                            "ΔAICc": round(r.aicc - best.aicc, 2),
                            "R²": round(r.r2, 4),
                            **{k: show_param(k, val) for k, val in r.params.items()},
                        }
                    )
                st.subheader("Comparación de modelos")
                st.dataframe(pd.DataFrame(rows).fillna("—"), hide_index=True, width="stretch")

                close = [r.model for r in results[1:] if r.aicc - best.aicc < 2]
                if close:
                    st.warning(
                        f"Con estos datos **{best.model}** es el mejor modelo, pero **{', '.join(close)}** "
                        "no se pueden descartar (ΔAICc < 2). Añade más concentraciones de inhibidor o de sustrato para distinguirlos."
                    )
                else:
                    st.success(f"El mejor modelo es **{best.model}** y los demás quedan claramente peor (ΔAICc ≥ 2).")
                st.caption(
                    "Ki es la constante de disociación del complejo enzima-inhibidor; en la inhibición mixta, Ki′ es la del complejo enzima-sustrato-inhibidor."
                )

                chosen = st.selectbox("Ver el ajuste de", [r.model for r in results], index=0)
                r_sel = next(r for r in results if r.model == chosen)
                func, names = kin.INHIBITION_MODELS[chosen]
                pars = [r_sel.params[n] for n in names]

                tab_p, tab_lb = st.tabs(["v frente a [S]", "Doble recíproco"])
                inhibitor_levels = sorted(data_i["[I]"].unique())
                with tab_p:
                    fig = go.Figure()
                    smax = data_i["[S]"].max() * 1.1
                    xs = np.linspace(0, smax, 250)
                    for lvl in inhibitor_levels:
                        sub = data_i[data_i["[I]"] == lvl]
                        fig.add_scatter(x=sub["[S]"], y=sub["v"], mode="markers", name=f"[I] = {ui.fmt(lvl)} {i_unit}", legendgroup=str(lvl))
                        fig.add_scatter(x=xs, y=func(np.vstack([xs, np.full_like(xs, lvl)]), *pars), mode="lines", showlegend=False, legendgroup=str(lvl))
                    fig.update_layout(xaxis_title=f"[S] ({s_unit_i})", yaxis_title=f"v ({v_unit_i})", height=420, margin=dict(t=20))
                    st.plotly_chart(fig, width="stretch")
                with tab_lb:
                    fig2 = go.Figure()
                    pos = data_i[(data_i["[S]"] > 0) & (data_i["v"] > 0)]
                    xs2 = np.linspace(1 / (data_i["[S]"].max() * 1.1), 1 / max(data_i[data_i["[S]"] > 0]["[S]"].min() * 0.9, 1e-9), 200)
                    for lvl in inhibitor_levels:
                        sub = pos[pos["[I]"] == lvl]
                        fig2.add_scatter(x=1 / sub["[S]"], y=1 / sub["v"], mode="markers", name=f"[I] = {ui.fmt(lvl)} {i_unit}", legendgroup=str(lvl))
                        s_line = 1 / xs2
                        fig2.add_scatter(x=xs2, y=1 / func(np.vstack([s_line, np.full_like(s_line, lvl)]), *pars), mode="lines", showlegend=False, legendgroup=str(lvl))
                    fig2.update_layout(xaxis_title=f"1/[S] (1/{s_unit_i})", yaxis_title=f"1/v (1/{v_unit_i})", height=420, margin=dict(t=20))
                    st.plotly_chart(fig2, width="stretch")
                    st.caption("Mira dónde se cortan las rectas: en el eje y → competitiva; en el eje x → no competitiva; paralelas → acompetitiva; fuera de los ejes → mixta.")
        except ValueError as e:
            st.error(str(e))
        except RuntimeError:
            st.error("El ajuste no ha convergido. Revisa los datos.")

ui.footer()
