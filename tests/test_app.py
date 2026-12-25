"""Pruebas de humo: cada página se ejecuta sin excepciones con los datos de ejemplo."""
from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

ROOT = Path(__file__).resolve().parent.parent

PAGES = ["views/soluciones.py", "views/cinetica.py", "views/secuencias.py", "views/crecimiento.py"]


@pytest.mark.parametrize("page", PAGES)
def test_page_runs(page):
    at = AppTest.from_file(str(ROOT / page), default_timeout=60).run()
    assert not at.exception, [e.value for e in at.exception]
    assert not at.error, [e.value for e in at.error]


def test_full_app_navigation():
    """El router (app.py) arranca en Inicio y se puede navegar a cada herramienta."""
    at = AppTest.from_file(str(ROOT / "app.py"), default_timeout=60).run()
    assert not at.exception, [e.value for e in at.exception]
    for page in ["views/soluciones.py", "views/cinetica.py", "views/secuencias.py", "views/crecimiento.py"]:
        at.switch_page(page).run()
        assert not at.exception, (page, [e.value for e in at.exception])


def test_kinetics_example_gives_sensible_km():
    at = AppTest.from_file(str(ROOT / "views/cinetica.py"), default_timeout=60).run()
    metrics = {m.label: m.value for m in at.metric}
    km = float(next(v for k, v in metrics.items() if k.startswith("Km")))
    vmax = float(next(v for k, v in metrics.items() if k.startswith("Vmax")))
    assert 6.5 < km < 9.5      # dato generado con Km = 8
    assert 90 < vmax < 110     # dato generado con Vmax = 100


def test_growth_example_gives_sensible_mu():
    at = AppTest.from_file(str(ROOT / "views/crecimiento.py"), default_timeout=60).run()
    assert not at.exception
    df = next(d.value for d in at.dataframe if "Curva" in d.value.columns)
    mu_a = float(df.loc[df["Curva"] == "Cepa A", "µ (1/h)"].iloc[0])
    assert 0.055 < mu_a < 0.075  # generado con r = 0,070
