"""Cinética enzimática: Michaelis-Menten, Lineweaver-Burk e inhibición reversible."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy import stats
from scipy.optimize import curve_fit


@dataclass
class FitResult:
    model: str
    params: dict[str, float]
    stderr: dict[str, float]
    ci95: dict[str, tuple[float, float]]
    r2: float
    rss: float
    n: int
    aicc: float
    warnings: list[str] = field(default_factory=list)


def michaelis_menten(s, vmax, km):
    s = np.asarray(s, dtype=float)
    return vmax * s / (km + s)


def _validate(s, v, min_points=3):
    s = np.asarray(s, dtype=float)
    v = np.asarray(v, dtype=float)
    if s.shape != v.shape:
        raise ValueError("S y v deben tener el mismo número de datos.")
    mask = np.isfinite(s) & np.isfinite(v)
    s, v = s[mask], v[mask]
    if len(s) < min_points:
        raise ValueError(f"Hacen falta al menos {min_points} puntos válidos.")
    if np.any(s < 0) or np.any(v < 0):
        raise ValueError("Concentraciones y velocidades no pueden ser negativas.")
    return s, v


def _aicc(rss: float, n: int, k: int) -> float:
    if rss <= 0:
        return float("-inf")
    aic = n * np.log(rss / n) + 2 * k
    if n - k - 1 > 0:
        aic += 2 * k * (k + 1) / (n - k - 1)
    return float(aic)


def _summarize(model, names, popt, pcov, y, yhat, n):
    k = len(popt)
    rss = float(np.sum((y - yhat) ** 2))
    tss = float(np.sum((y - np.mean(y)) ** 2))
    r2 = 1 - rss / tss if tss > 0 else float("nan")
    se = np.sqrt(np.diag(pcov)) if pcov is not None else np.full(k, np.nan)
    dof = max(n - k, 1)
    tcrit = stats.t.ppf(0.975, dof)
    params = dict(zip(names, map(float, popt)))
    stderr = dict(zip(names, map(float, se)))
    ci = {nm: (float(p - tcrit * e), float(p + tcrit * e)) for nm, p, e in zip(names, popt, se)}
    return FitResult(model, params, stderr, ci, float(r2), rss, n, _aicc(rss, n, k))


def fit_michaelis_menten(s, v) -> FitResult:
    """Ajuste no lineal de v = Vmax·[S]/(Km + [S]) con IC 95 %."""
    s, v = _validate(s, v)
    p0 = [float(np.max(v)) * 1.2, float(np.median(s[s > 0])) if np.any(s > 0) else 1.0]
    popt, pcov = curve_fit(michaelis_menten, s, v, p0=p0, bounds=(0, np.inf), maxfev=20000)
    res = _summarize("Michaelis-Menten", ["Vmax", "Km"], popt, pcov, v, michaelis_menten(s, *popt), len(s))

    km, vmax = res.params["Km"], res.params["Vmax"]
    if np.max(s) < 2 * km:
        res.warnings.append(
            "La [S] máxima ensayada es menor que 2·Km: no llegas a saturar la enzima, "
            "así que Vmax (y Km) están mal determinados. Añade puntos a [S] más altas."
        )
    s_pos = s[s > 0]
    if s_pos.size and np.min(s_pos) > km / 2:
        res.warnings.append("No hay puntos por debajo de Km/2: falta la zona de baja saturación.")
    lo, hi = res.ci95["Km"]
    if km > 0 and (hi - lo) / km > 1.0:
        res.warnings.append("El intervalo de confianza de Km es muy ancho (>100 % del valor). El ajuste es poco fiable.")
    if res.r2 < 0.95:
        res.warnings.append(f"R² = {res.r2:.3f}: el modelo no describe bien los datos. Revisa errores o inhibición por sustrato.")
    return res


def lineweaver_burk(s, v) -> dict:
    """Regresión lineal de 1/v frente a 1/[S]. Solo con fines didácticos.

    Devuelve Vmax, Km, pendiente, ordenada y R². Los puntos con S=0 o v=0 se descartan.
    """
    s, v = _validate(s, v)
    mask = (s > 0) & (v > 0)
    if mask.sum() < 3:
        raise ValueError("Se necesitan al menos 3 puntos con S>0 y v>0.")
    x, y = 1 / s[mask], 1 / v[mask]
    reg = stats.linregress(x, y)
    vmax = 1 / reg.intercept
    km = reg.slope * vmax
    return {
        "Vmax": float(vmax),
        "Km": float(km),
        "pendiente": float(reg.slope),
        "ordenada": float(reg.intercept),
        "r2": float(reg.rvalue**2),
        "x": x,
        "y": y,
    }


# ---------------------------------------------------------------- inhibición

def _competitive(X, vmax, km, ki):
    s, i = X
    return vmax * s / (km * (1 + i / ki) + s)


def _uncompetitive(X, vmax, km, ki):
    s, i = X
    return vmax * s / (km + s * (1 + i / ki))


def _noncompetitive(X, vmax, km, ki):
    s, i = X
    return (vmax / (1 + i / ki)) * s / (km + s)


def _mixed(X, vmax, km, ki, kip):
    s, i = X
    return vmax * s / (km * (1 + i / ki) + s * (1 + i / kip))


INHIBITION_MODELS = {
    "Competitiva": (_competitive, ["Vmax", "Km", "Ki"]),
    "No competitiva": (_noncompetitive, ["Vmax", "Km", "Ki"]),
    "Acompetitiva": (_uncompetitive, ["Vmax", "Km", "Ki"]),
    "Mixta": (_mixed, ["Vmax", "Km", "Ki", "Ki'"]),
}


def fit_inhibition(s, i, v, model: str) -> FitResult:
    """Ajuste global de todas las curvas (varias [I]) a un modelo de inhibición reversible."""
    if model not in INHIBITION_MODELS:
        raise ValueError(f"Modelo desconocido: {model}")
    s = np.asarray(s, dtype=float)
    i = np.asarray(i, dtype=float)
    v = np.asarray(v, dtype=float)
    if not (s.shape == i.shape == v.shape):
        raise ValueError("S, I y v deben tener el mismo número de datos.")
    mask = np.isfinite(s) & np.isfinite(i) & np.isfinite(v)
    s, i, v = s[mask], i[mask], v[mask]
    if len(s) < 5:
        raise ValueError("Hacen falta al menos 5 puntos válidos para ajustar un modelo de inhibición.")
    if np.any(s < 0) or np.any(i < 0) or np.any(v < 0):
        raise ValueError("[S], [I] y v no pueden ser negativas.")
    if len(np.unique(i)) < 2:
        raise ValueError("Necesitas al menos dos concentraciones de inhibidor distintas (incluye I = 0).")

    func, names = INHIBITION_MODELS[model]
    imax = float(np.max(i))
    p0 = [float(np.max(v)) * 1.2, float(np.median(s[s > 0]))] + [imax if imax > 0 else 1.0] * (len(names) - 2)
    X = np.vstack([s, i])
    popt, pcov = curve_fit(func, X, v, p0=p0, bounds=(1e-12, np.inf), maxfev=50000)
    return _summarize(model, names, popt, pcov, v, func(X, *popt), len(s))


def compare_inhibition_models(s, i, v) -> list[FitResult]:
    """Ajusta los cuatro modelos y los ordena por AICc (menor = mejor)."""
    results = []
    for name in INHIBITION_MODELS:
        try:
            results.append(fit_inhibition(s, i, v, name))
        except (RuntimeError, ValueError):
            continue
    results.sort(key=lambda r: r.aicc)
    return results
