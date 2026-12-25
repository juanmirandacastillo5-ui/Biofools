import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

import ui
from core import growth as gr

ui.header(
    "Curvas de crecimiento",
    "Velocidad específica de crecimiento (µ), tiempo de generación y fase exponencial.",
    "Microbiología", "Intermedio", "Estudiantes · Docentes · Investigación",
)

# --- ejemplo: dos cultivos tipo cianobacteria (OD750), logísticos con ruido fijo -----------------
_rng = np.random.default_rng(11)
_t = np.arange(0, 126, 6, dtype=float)


def _logistic(t, r, k, n0):
    return k / (1 + ((k - n0) / n0) * np.exp(-r * t))


EXAMPLE = pd.DataFrame(
    {
        "t (h)": _t,
        "Cepa A": np.round(_logistic(_t, 0.070, 2.2, 0.05) * (1 + _rng.normal(0, 0.02, _t.size)), 4),
        "Cepa B": np.round(_logistic(_t, 0.045, 1.8, 0.05) * (1 + _rng.normal(0, 0.02, _t.size)), 4),
    }
)

tab_use, tab_theory, tab_calc = st.tabs(["¿Para qué sirve?", "Fundamento", "Calculadora"])

with tab_use:
    st.markdown(
        """
Un cultivo microbiano en medio líquido crece en fases. Con las medidas de densidad óptica (OD) a lo largo del tiempo, esta
herramienta calcula:

- La **velocidad específica de crecimiento (µ)** en la fase exponencial.
- El **tiempo de generación** (o de duplicación).
- La **fase exponencial**: la detecta sola o la eliges tú a mano.
- Una estimación aproximada de la **fase de latencia** y la OD máxima.

Puedes analizar varias curvas a la vez (columnas) y compararlas: cepas, condiciones, réplicas.
"""
    )

with tab_theory:
    st.markdown("**Fases de una curva de crecimiento:** latencia, exponencial, estacionaria y, a veces, muerte.")
    st.markdown("**Fase exponencial.** Cada célula se divide a ritmo constante, así que la población crece proporcionalmente a sí misma:")
    st.latex(r"\frac{dN}{dt} = \mu N \;\Longrightarrow\; N(t) = N_0\, e^{\mu t} \;\Longrightarrow\; \ln N = \ln N_0 + \mu t")
    st.markdown(
        "Por eso, representando **ln(OD) frente al tiempo**, la fase exponencial es una **recta** y su pendiente es µ. "
        "(Mientras la OD sea proporcional al número de células.) Entre dos puntos:"
    )
    st.latex(r"\mu = \frac{\ln(OD_2) - \ln(OD_1)}{t_2 - t_1}")
    st.markdown("**Tiempo de generación (duplicación):** el tiempo que tarda la población en doblarse.")
    st.latex(r"t_d = \frac{\ln 2}{\mu} \approx \frac{0{,}693}{\mu}")
    st.markdown(
        """
**Cómo busca la herramienta la fase exponencial:** prueba todas las ventanas de puntos consecutivos, se queda con las
que se ajustan muy bien a una recta (R² alto) y elige la de mayor pendiente. Siempre conviene mirar el gráfico y, si no
te convence, fijar la ventana a mano.

**Latencia (aproximada):** instante en que la recta de la fase exponencial, extrapolada hacia atrás, alcanza la OD inicial.
"""
    )
    st.warning(
        "A OD altas la medida deja de ser proporcional al número de células (luz dispersada que no llega al detector, "
        "autosombreado en cianobacterias). Si tu espectrofotómetro pierde linealidad por encima de ~0,3–0,5, diluye "
        "la muestra antes de medir o restringe el análisis a la parte baja de la curva."
    )

with tab_calc:
    cfg1, cfg2, cfg3 = st.columns(3)
    t_unit = cfg1.selectbox("Unidad de tiempo", ["h", "min", "días"], index=0)
    blank = cfg2.number_input("OD del blanco (se resta)", min_value=0.0, value=0.0, format="%.4f")
    r2_min = cfg3.slider("R² mínimo de la fase exponencial", 0.90, 0.999, 0.98, step=0.001)

    up = st.file_uploader(
        "Sube tus datos (CSV o Excel: 1.ª columna = tiempo, el resto = OD de cada curva) o edita el ejemplo",
        type=["csv", "tsv", "txt", "xlsx"],
    )
    if up is not None:
        try:
            df0 = ui.load_table(up)
        except Exception as e:  # noqa: BLE001
            st.error(f"No se pudo leer el archivo: {e}")
            df0 = EXAMPLE.copy()
    else:
        df0 = EXAMPLE.copy()
    data = st.data_editor(df0, num_rows="dynamic", width="stretch", key=f"gr_editor_{up.name if up else 'ej'}")
    data = data.dropna(how="all")

    if data.shape[1] < 2:
        st.error("Hace falta al menos una columna de tiempo y una de OD.")
        st.stop()

    tcol = data.columns[0]
    curves = list(data.columns[1:])
    chosen = st.multiselect("Curvas a analizar", curves, default=curves)
    manual = st.checkbox("Fijar la ventana de la fase exponencial a mano")
    window = None
    if manual:
        t_all = data[tcol].dropna()
        lo, hi = float(t_all.min()), float(t_all.max())
        window = st.slider(f"Ventana ({t_unit})", lo, hi, (lo + (hi - lo) * 0.1, lo + (hi - lo) * 0.5))

    results = {}
    for name in chosen:
        sub = data[[tcol, name]].dropna()
        try:
            if window:
                results[name] = gr.fit_window(sub[tcol], sub[name], window[0], window[1], blank)
            else:
                results[name] = gr.auto_exponential_phase(sub[tcol], sub[name], blank, r2_min=r2_min)
        except ValueError as e:
            st.warning(f"**{name}:** {e}")

    if results:
        rows = []
        for name, f in results.items():
            rows.append(
                {
                    "Curva": name,
                    f"µ (1/{t_unit})": ui.fmt(f.mu),
                    "± error est.": ui.fmt(f.mu_stderr),
                    f"t. generación ({t_unit})": ui.fmt(f.doubling_time),
                    "R²": f"{f.r2:.4f}",
                    f"Ventana ({t_unit})": f"{ui.fmt(f.t_start)} – {ui.fmt(f.t_end)} ({f.n_points} pts)",
                    f"Latencia aprox. ({t_unit})": ui.fmt(f.lag) if f.lag is not None else "—",
                    "OD máx.": ui.fmt(f.od_max),
                }
            )
        st.subheader("Resultados")
        st.dataframe(pd.DataFrame(rows), hide_index=True, width="stretch")
        for name, f in results.items():
            if f.n_points <= 4:
                st.caption(f"⚠️ {name}: la ventana tiene solo {f.n_points} puntos; el valor de µ es poco robusto.")
            if f.r2 < r2_min:
                st.caption(f"⚠️ {name}: ninguna ventana alcanza R² ≥ {r2_min}; se ha usado la mejor disponible. Revisa la curva.")

        log_y = st.radio("Escala del eje y", ["Logarítmica (ln OD)", "Lineal"], horizontal=True)
        fig = go.Figure()
        for name, f in results.items():
            sub = data[[tcol, name]].dropna()
            od = sub[name].to_numpy(float) - blank
            tt = sub[tcol].to_numpy(float)
            ok = od > 0
            fig.add_scatter(x=tt[ok], y=od[ok], mode="markers", name=name, legendgroup=name)
            tw = np.linspace(f.t_start, f.t_end, 30)
            fig.add_scatter(x=tw, y=gr.fitted_line(f, tw), mode="lines", line=dict(width=4), name=f"{name} (ajuste)", legendgroup=name, showlegend=False)
        fig.update_layout(
            xaxis_title=f"Tiempo ({t_unit})", yaxis_title="OD" + (" − blanco" if blank else ""), height=440, margin=dict(t=20),
            yaxis_type="log" if log_y.startswith("Log") else "linear",
        )
        st.plotly_chart(fig, width="stretch")
        st.caption("Los trazos gruesos son la fase exponencial ajustada. En escala logarítmica, la fase exponencial se ve como una recta.")

        with st.expander("¿Cómo interpretar estos resultados?"):
            best = min(results.items(), key=lambda kv: kv[1].doubling_time)
            st.markdown(
                f"- µ es la fracción de población que aumenta por unidad de tiempo: µ = {ui.fmt(best[1].mu)} 1/{t_unit} significa "
                f"un crecimiento de ≈ {100 * (np.exp(best[1].mu) - 1):.1f} % por {t_unit} en fase exponencial.\n"
                f"- La curva más rápida es **{best[0]}** con un tiempo de generación de {ui.fmt(best[1].doubling_time)} {t_unit}.\n"
                "- Para comparar condiciones, compara µ con su error, no solo el valor. Si hay réplicas, analiza cada una por separado y calcula la media y la desviación de sus µ."
            )

ui.footer()
