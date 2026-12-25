import numpy as np
import pytest
from core import kinetics as kin

S = np.array([0.1, 0.25, 0.5, 1, 2, 4, 8, 16, 32])


def test_mm_noise_free_recovers_params():
    v = kin.michaelis_menten(S, 10.0, 2.0)
    fit = kin.fit_michaelis_menten(S, v)
    assert fit.params["Vmax"] == pytest.approx(10.0, rel=1e-6)
    assert fit.params["Km"] == pytest.approx(2.0, rel=1e-6)
    assert fit.r2 == pytest.approx(1.0)


def test_mm_noisy_true_value_inside_ci():
    rng = np.random.default_rng(42)
    v = kin.michaelis_menten(S, 10.0, 2.0) * (1 + rng.normal(0, 0.03, S.size))
    fit = kin.fit_michaelis_menten(S, v)
    lo, hi = fit.ci95["Km"]
    assert lo < 2.0 < hi
    lo, hi = fit.ci95["Vmax"]
    assert lo < 10.0 < hi


def test_mm_warns_when_not_saturating():
    s = np.array([0.1, 0.2, 0.4, 0.8])
    v = kin.michaelis_menten(s, 10.0, 5.0)
    fit = kin.fit_michaelis_menten(s, v)
    assert any("saturar" in w for w in fit.warnings)


def test_textbook_value_half_vmax_at_km():
    # Por definición, v = Vmax/2 cuando [S] = Km
    assert kin.michaelis_menten(2.0, 10.0, 2.0) == pytest.approx(5.0)


def test_lineweaver_burk_noise_free():
    v = kin.michaelis_menten(S, 10.0, 2.0)
    lb = kin.lineweaver_burk(S, v)
    assert lb["Vmax"] == pytest.approx(10.0, rel=1e-9)
    assert lb["Km"] == pytest.approx(2.0, rel=1e-9)
    assert lb["r2"] == pytest.approx(1.0)


def test_mm_requires_three_points():
    with pytest.raises(ValueError):
        kin.fit_michaelis_menten([1, 2], [1, 2])


def _inhib_data(func, params, noise=0.02, seed=1):
    rng = np.random.default_rng(seed)
    s_list, i_list = [], []
    for inh in (0.0, 1.0, 3.0):
        for s in (0.25, 0.5, 1, 2, 4, 8, 16):
            s_list.append(s)
            i_list.append(inh)
    s_arr, i_arr = np.array(s_list), np.array(i_list)
    v = func(np.vstack([s_arr, i_arr]), *params)
    v = v * (1 + rng.normal(0, noise, v.size))
    return s_arr, i_arr, v


def test_competitive_inhibition_recovers_ki_and_ranks_first():
    func, _ = kin.INHIBITION_MODELS["Competitiva"]
    s, i, v = _inhib_data(func, (10.0, 2.0, 1.5))
    fit = kin.fit_inhibition(s, i, v, "Competitiva")
    assert fit.params["Ki"] == pytest.approx(1.5, rel=0.15)
    assert fit.params["Vmax"] == pytest.approx(10.0, rel=0.05)
    ranking = [r.model for r in kin.compare_inhibition_models(s, i, v)]
    assert ranking.index("Competitiva") < ranking.index("No competitiva")
    assert ranking.index("Competitiva") < ranking.index("Acompetitiva")


def test_noncompetitive_ranks_above_competitive():
    func, _ = kin.INHIBITION_MODELS["No competitiva"]
    s, i, v = _inhib_data(func, (10.0, 2.0, 1.5))
    ranking = [r.model for r in kin.compare_inhibition_models(s, i, v)]
    assert ranking.index("No competitiva") < ranking.index("Competitiva")


def test_inhibition_needs_two_inhibitor_levels():
    with pytest.raises(ValueError):
        kin.fit_inhibition(S, np.zeros_like(S), kin.michaelis_menten(S, 10, 2), "Competitiva")
