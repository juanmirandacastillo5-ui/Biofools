"""Cálculos de soluciones: molaridad, masa a pesar y diluciones (C1·V1 = C2·V2)."""

from __future__ import annotations

CONC_UNITS = {"M": 1.0, "mM": 1e-3, "µM": 1e-6, "nM": 1e-9}
VOL_UNITS = {"L": 1.0, "mL": 1e-3, "µL": 1e-6}
MASS_UNITS = {"g": 1.0, "mg": 1e-3, "µg": 1e-6}


def mass_needed(mw: float, conc_m: float, vol_l: float) -> float:
    """Masa (g) de soluto para preparar `vol_l` litros a `conc_m` mol/L.

    masa = M · V · PM
    """
    if mw <= 0 or conc_m < 0 or vol_l < 0:
        raise ValueError("El peso molecular debe ser > 0; concentración y volumen no pueden ser negativos.")
    return conc_m * vol_l * mw


def molarity_from_mass(mw: float, mass_g: float, vol_l: float) -> float:
    """Molaridad (mol/L) de una solución con `mass_g` gramos en `vol_l` litros."""
    if mw <= 0 or vol_l <= 0 or mass_g < 0:
        raise ValueError("Peso molecular y volumen deben ser > 0; la masa no puede ser negativa.")
    return mass_g / mw / vol_l


def dilution_solve(c1=None, v1=None, c2=None, v2=None) -> dict:
    """Resuelve C1·V1 = C2·V2 para la única variable que sea None.

    Las unidades deben ser coherentes entre C1/C2 y entre V1/V2.
    Devuelve un diccionario con los cuatro valores y el volumen de diluyente
    (V2 − V1) cuando tiene sentido físico.
    """
    values = {"c1": c1, "v1": v1, "c2": c2, "v2": v2}
    missing = [k for k, v in values.items() if v is None]
    if len(missing) != 1:
        raise ValueError("Deja exactamente una de las cuatro variables sin rellenar.")
    known = {k: v for k, v in values.items() if v is not None}
    if any(v <= 0 for v in known.values()):
        raise ValueError("Los valores conocidos deben ser mayores que cero.")

    target = missing[0]
    if target == "c1":
        values["c1"] = c2 * v2 / v1
    elif target == "v1":
        values["v1"] = c2 * v2 / c1
    elif target == "c2":
        values["c2"] = c1 * v1 / v2
    else:
        values["v2"] = c1 * v1 / c2

    warnings = []
    if values["c2"] > values["c1"] * (1 + 1e-12):
        warnings.append("C2 es mayor que C1: eso es una concentración, no una dilución.")
    if values["v1"] > values["v2"] * (1 + 1e-12):
        warnings.append("V1 es mayor que V2: necesitarías más volumen de stock del que quieres preparar.")
    values["diluyente"] = values["v2"] - values["v1"] if not warnings else None
    values["factor"] = values["c1"] / values["c2"]
    values["resuelto"] = target
    values["avisos"] = warnings
    return values


def serial_dilution(c0: float, factor: float, steps: int) -> list[float]:
    """Concentraciones de una dilución seriada: c0, c0/f, c0/f², ..."""
    if c0 <= 0 or factor <= 1 or steps < 1:
        raise ValueError("c0 > 0, factor > 1 y al menos 1 paso.")
    return [c0 / factor**i for i in range(steps + 1)]
