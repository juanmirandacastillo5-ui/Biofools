import numpy as np
import pytest
from core import growth as gr


def test_pure_exponential():
    t = np.arange(0, 11, 1.0)
    od = 0.05 * np.exp(0.3 * t)
    fit = gr.auto_exponential_phase(t, od)
    assert fit.mu == pytest.approx(0.3, rel=1e-9)
    assert fit.doubling_time == pytest.approx(np.log(2) / 0.3, rel=1e-9)
    assert fit.r2 == pytest.approx(1.0)


def test_doubling_time_textbook():
    # Una población que se duplica cada hora: µ = ln2 ≈ 0,693 h⁻¹
    t = np.arange(0, 6, 1.0)
    od = 0.1 * 2.0**t
    fit = gr.auto_exponential_phase(t, od)
    assert fit.mu == pytest.approx(np.log(2), rel=1e-9)
    assert fit.doubling_time == pytest.approx(1.0, rel=1e-9)


def test_blank_subtraction():
    t = np.arange(0, 8, 1.0)
    od_true = 0.05 * np.exp(0.25 * t)
    fit_blank = gr.auto_exponential_phase(t, od_true + 0.04, blank=0.04)
    fit_wrong = gr.auto_exponential_phase(t, od_true + 0.04)
    assert fit_blank.mu == pytest.approx(0.25, rel=1e-9)
    assert fit_wrong.mu < 0.25  # sin restar el blanco se subestima µ


def test_logistic_with_plateau_finds_exponential_phase():
    r, K, N0 = 0.4, 2.0, 0.02
    t = np.arange(0, 40, 1.0)
    od = K / (1 + ((K - N0) / N0) * np.exp(-r * t))
    fit = gr.auto_exponential_phase(t, od, min_points=4, r2_min=0.995)
    assert 0.85 * r < fit.mu <= 1.02 * r
    assert fit.t_end < 25  # no se mete en la fase estacionaria
    assert fit.od_max == pytest.approx(od.max())


def test_lag_estimate_for_lag_then_exponential():
    lag, mu = 5.0, 0.35
    t = np.arange(0, 20, 1.0)
    od = np.where(t < lag, 0.05, 0.05 * np.exp(mu * (t - lag)))
    fit = gr.auto_exponential_phase(t, od, r2_min=0.999)
    assert fit.mu == pytest.approx(mu, rel=1e-6)
    assert fit.lag == pytest.approx(lag, abs=1e-6)


def test_manual_window():
    t = np.arange(0, 10, 1.0)
    od = 0.1 * np.exp(0.2 * t)
    fit = gr.fit_window(t, od, 2, 7)
    assert fit.mu == pytest.approx(0.2, rel=1e-9)
    assert fit.t_start == 2 and fit.t_end == 7


def test_errors():
    with pytest.raises(ValueError):
        gr.auto_exponential_phase([0, 1, 2], [0.1, 0.2, 0.3])
    with pytest.raises(ValueError):
        gr.fit_window(np.arange(6.0), 0.1 * np.exp(0.1 * np.arange(6.0)), 0, 0.5)
    t = np.arange(6.0)
    with pytest.raises(ValueError):  # curva decreciente
        gr.fit_window(t, np.exp(-0.2 * t), 0, 5)
