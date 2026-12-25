import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

import ui
from core import sequences as sq

ui.header(
    "Secuencias y ORF",
    "Complementaria inversa, traducción en seis marcos y búsqueda de marcos abiertos de lectura.",
    "Biología molecular", "Básico", "Estudiantes · Docentes · Laboratorio",
)


def _example_sequence() -> str:
    """Secuencia sintética: ruido + un gen de 120 codones (hebra directa) + ruido + un gen más corto en la inversa."""
    rng = np.random.default_rng(3)
    sense = [c for c in (a + b + d for a in "ACGT" for b in "ACGT" for d in "ACGT") if c not in ("TAA", "TAG", "TGA", "ATG")]

    def gene(n):
        return "ATG" + "".join(rng.choice(sense, n)) + "TAA"

    def noise(n):
        # relleno sin ATG, para que el gen empiece donde esperamos
        return "".join(rng.choice(list("ACGT"), n)).replace("ATG", "ACG")

    return noise(60) + gene(120) + noise(50) + sq.reverse_complement(gene(70)) + noise(40)


EXAMPLE = _example_sequence()


def wrap(text: str, width: int = 60) -> str:
    return "\n".join(text[i : i + width] for i in range(0, len(text), width))


tab_use, tab_theory, tab_calc = st.tabs(["¿Para qué sirve?", "Fundamento", "Calculadora"])

with tab_use:
    st.markdown(
        """
Tres operaciones básicas con una secuencia de ADN:

- **Limpiar y complementar:** pega una secuencia (con o sin formato FASTA, con espacios o números) y obtén la complementaria, la complementaria inversa y el %GC.
- **Traducir:** a proteína en cualquiera de los tres marcos de lectura de cada hebra (los seis marcos), con el código genético que elijas.
- **Buscar ORF:** localiza los marcos abiertos de lectura (de un codón de inicio a un codón de parada) en ambas hebras. Es el primer paso para ver dónde puede haber un gen.

Úsala para comprobar un inserto antes de clonar, para revisar que un marco de lectura es el que esperas o para practicar.
"""
    )

with tab_theory:
    st.markdown(
        """
**Complementaria inversa.** Las dos hebras del ADN son antiparalelas: una se lee 5′→3′ y la otra 3′→5′. La hebra
complementaria se escribe, por convenio, también de 5′ a 3′, por eso hay que **complementar y además invertir**:
la complementaria inversa de `5′-ATGC-3′` es `5′-GCAT-3′`.

**Marcos de lectura.** Los codones son tripletes, así que una secuencia se puede leer en 3 posiciones de partida
distintas por hebra: **6 marcos** en total (+1, +2, +3 en la hebra directa; −1, −2, −3 en la inversa).

**ORF.** Un marco abierto de lectura empieza en un codón de inicio (normalmente ATG, que codifica metionina) y sigue
en marco hasta el primer codón de parada (TAA, TAG o TGA en el código estándar). En secuencias aleatorias aparece un
codón de parada cada ~21 codones de media, así que **un ORF largo es una señal de que probablemente codifica una proteína**.
"""
    )
    st.latex(r"P(\text{no stop en } n \text{ codones}) \approx \left(\tfrac{61}{64}\right)^{n}")
    st.markdown(
        """
**Código genético.** En bacterias (y cianobacterias) se usa la **tabla 11**: las mismas asignaciones de aminoácidos
que el código estándar, pero admite más codones de inicio (GTG y TTG, además de ATG). Estos inicios alternativos
siempre se traducen como metionina cuando están al comienzo de la proteína.
"""
    )
    st.warning("Un ORF no demuestra que haya un gen: confirma con homología (BLAST), señales de transcripción o datos de expresión.")

with tab_calc:
    c_top1, c_top2 = st.columns([3, 1])
    raw = c_top1.text_area(
        "Secuencia de ADN (admite FASTA, espacios y números)", value=wrap(EXAMPLE), height=180,
        help="Por defecto, una secuencia sintética con un gen en la hebra + (~120 aa) y otro en la − (~70 aa). "
             "Puede aparecer algún ORF extra por puro azar: es lo normal en secuencias aleatorias.",
    )
    c_top2.markdown("&nbsp;")
    if c_top2.button("Usar el ejemplo de nuevo"):
        st.rerun()

    try:
        seq = sq.clean_sequence(raw)
    except ValueError as e:
        st.error(str(e))
        st.stop()

    k1, k2, k3 = st.columns(3)
    k1.metric("Longitud", f"{len(seq)} pb")
    k2.metric("%GC", f"{sq.gc_content(seq):.1f} %")
    k3.metric("Bases ambiguas (N, R, Y…)", sum(1 for b in seq if b not in "ACGT"))

    t1, t2, t3 = st.tabs(["Complementaria", "Traducir", "Buscar ORF"])

    with t1:
        st.markdown("**Secuencia limpia (5′→3′)**")
        st.code(wrap(seq), language=None)
        st.markdown("**Complementaria (3′→5′)**")
        st.code(wrap(sq.complement(seq)), language=None)
        st.markdown("**Complementaria inversa (5′→3′)**")
        st.code(wrap(sq.reverse_complement(seq)), language=None)

    with t2:
        table = st.selectbox("Código genético", list(sq.GENETIC_CODES), index=1, format_func=lambda k: f"{k} · {sq.GENETIC_CODES[k]}")
        mode = st.radio("Marcos", ["Un marco", "Los seis marcos"], horizontal=True)
        if mode == "Un marco":
            frame = st.radio("Marco de lectura (hebra directa)", [1, 2, 3], horizontal=True)
            prot = sq.translate(seq, frame, table)
            st.code(wrap(prot), language=None)
            st.caption("* = codón de parada")
        else:
            for name, prot in sq.translate_six_frames(seq, table).items():
                st.markdown(f"**Marco {name}**")
                st.code(wrap(prot), language=None)
            st.caption("* = codón de parada. Marcos − : se lee la complementaria inversa.")

    with t3:
        o1, o2, o3, o4 = st.columns(4)
        table_o = o1.selectbox("Código genético ", list(sq.GENETIC_CODES), index=1, format_func=lambda k: f"{k} · {sq.GENETIC_CODES[k]}", key="orf_table")
        min_aa = int(o2.number_input("Longitud mínima (aminoácidos)", min_value=1, value=50, step=10))
        both = o3.checkbox("Buscar en ambas hebras", value=True)
        alt = o4.checkbox("Permitir inicios alternativos (GTG, TTG…)", value=False)
        orfs = sq.find_orfs(seq, min_aa=min_aa, table=table_o, use_table_starts=alt, both_strands=both)

        if not orfs:
            st.info("No se han encontrado ORF completos con esos criterios. Prueba a bajar la longitud mínima.")
        else:
            df = pd.DataFrame(
                [
                    {
                        "#": i + 1,
                        "Hebra": o.strand,
                        "Marco": o.frame,
                        "Inicio": o.start,
                        "Fin": o.end,
                        "Long. (nt)": o.length_nt,
                        "Long. (aa)": o.length_aa,
                        "Codón inicio": o.start_codon,
                    }
                    for i, o in enumerate(orfs)
                ]
            )
            st.dataframe(df, hide_index=True, width="stretch")
            st.caption("Coordenadas respecto a la hebra directa (1 = primera base). Los ORF de la hebra − se leen al revés.")

            fig = go.Figure()
            labels = ["+1", "+2", "+3", "-1", "-2", "-3"]
            for i, o in enumerate(orfs):
                lab = f"{o.strand}{o.frame}"
                fig.add_bar(
                    y=[lab], x=[o.length_nt], base=[o.start], orientation="h",
                    name=f"ORF {i + 1}", showlegend=False,
                    hovertemplate=f"ORF {i + 1}<br>{o.start}–{o.end} ({o.length_aa} aa)<extra></extra>",
                    marker=dict(color="#1f77b4" if o.strand == "+" else "#d62728"),
                )
            fig.update_yaxes(categoryorder="array", categoryarray=labels[::-1])
            fig.update_layout(height=320, xaxis_title="Posición (pb)", xaxis_range=[0, len(seq)], margin=dict(t=10), barmode="overlay")
            st.plotly_chart(fig, width="stretch")

            pick = st.number_input("Ver la proteína del ORF nº", min_value=1, max_value=len(orfs), value=1, step=1)
            o = orfs[pick - 1]
            st.markdown(f"**ORF {pick}** · hebra {o.strand} · {o.start}–{o.end} · {o.length_aa} aa")
            st.code(wrap(o.protein), language=None)
            st.download_button("Descargar en FASTA", f">ORF{pick}_{o.strand}_{o.start}-{o.end}\n{wrap(o.protein)}\n", file_name=f"ORF{pick}.fasta")

ui.footer()
