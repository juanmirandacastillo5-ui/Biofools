"""Curvas de crecimiento: velocidad específica de crecimiento (µ), tiempo de generación y fase exponencial."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import stats


@dataclass
class GrowthFit:
    mu: float  # velocidad específica de crecimiento (1 / unidad de tiempo)
    mu_stderr: float
    doubling_time: float  # ln2 / µ, en la misma unidad de tiempo
    r2: float
    t_start: float
    t_end: float
    n_points: int
    intercept: float  # ln(OD) extrapolado a t = 0
    lag: float | None  # aproximación por el método de la tangente
    od_max: float


def _prepare(t, od, blank: float = 0.0):
    t = np.asarray(t, dtype=float)
    od = np.asarray(od, dtype=float) - blank
    if t.shape != od.shape:
        raise ValueError("t y OD deben tener el mismo número de datos.")
    mask = np.isfinite(t) & np.isfinite(od) & (od > 0)
    t, od = t[mask], od[mask]
    if len(t) < 4:
        raise ValueError("Hacen falta al menos 4 puntos con OD > 0 (tras restar el blanco).")
    order = np.argsort(t)
    return t[order], od[order]


def _fit_window(t, ln_od):
    reg = stats.linregress(t, ln_od)
    return reg


def fit_window(t, od, t_start: float, t_end: float, blank: float = 0.0) -> GrowthFit:
    """Ajusta ln(OD) = ln(OD0) + µ·t dentro de la ventana [t_start, t_end] indicada a mano."""
    t, od = _prepare(t, od, blank)
    mask = (t >= t_start) & (t <= t_end)
    if mask.sum() < 3:
        raise ValueError("La ventana seleccionada contiene menos de 3 puntos.")
    return _build(t, od, mask)


def auto_exponential_phase(
    t, od, blank: float = 0.0, min_points: int = 4, r2_min: float = 0.98
) -> GrowthFit:
    """Busca la ventana de `min_points` o más puntos consecutivos con mayor pendiente de ln(OD)
    entre las que cumplen R² ≥ r2_min. Si ninguna lo cumple, usa la de mejor R².
    """
    t, od = _prepare(t, od, blank)
    ln_od = np.log(od)
    n = len(t)
    if n < min_points:
        raise ValueError(f"Hacen falta al menos {min_points} puntos.")
    best_ok = None  # (mu, i, j)
    best_any = None  # (r2, i, j)
    for i in range(n - min_points + 1):
        for j in range(i + min_points, n + 1):
            reg = _fit_window(t[i:j], ln_od[i:j])
            if reg.slope <= 0:
                continue
            r2 = reg.rvalue**2
            if r2 >= r2_min and (best_ok is None or reg.slope > best_ok[0]):
                best_ok = (reg.slope, i, j)
            if best_any is None or r2 > best_any[0]:
                best_any = (r2, i, j)
    choice = best_ok or best_any
    if choice is None:
        raise ValueError("No se encontró ninguna ventana con crecimiento positivo.")
    _, i, j = choice
    mask = np.zeros(n, dtype=bool)
    mask[i:j] = True
    return _build(t, od, mask)


def _build(t, od, mask) -> GrowthFit:
    ln_od = np.log(od)
    reg = _fit_window(t[mask], ln_od[mask])
    mu = float(reg.slope)
    if mu <= 0:
        raise ValueError("La pendiente en la ventana es ≤ 0: no hay crecimiento exponencial ahí.")
    lag = None
    # tangente: instante en que la recta alcanza ln(OD inicial)
    ln_od0 = ln_od[0]
    lag_val = (ln_od0 - reg.intercept) / mu
    if lag_val >= 0:
        lag = float(lag_val)
    return GrowthFit(
        mu=mu,
        mu_stderr=float(reg.stderr),
        doubling_time=float(np.log(2) / mu),
        r2=float(reg.rvalue**2),
        t_start=float(t[mask][0]),
        t_end=float(t[mask][-1]),
        n_points=int(mask.sum()),
        intercept=float(reg.intercept),
        lag=lag,
        od_max=float(np.max(od)),
    )


def fitted_line(fit: GrowthFit, t):
    """OD predicha por la recta ajustada (escala lineal) para trazarla sobre los datos."""
    t = np.asarray(t, dtype=float)
    return np.exp(fit.intercept + fit.mu * t)
