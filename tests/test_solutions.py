import pytest
from core import solutions as sol


def test_mass_nacl_1m_1l():
    # NaCl PM 58.44 g/mol -> 58.44 g para 1 L 1 M
    assert sol.mass_needed(58.44, 1.0, 1.0) == pytest.approx(58.44)


def test_mass_tris_50mm_500ml():
    # Tris PM 121.14: 0.05 mol/L * 0.5 L * 121.14 = 3.0285 g
    assert sol.mass_needed(121.14, 0.050, 0.500) == pytest.approx(3.0285)


def test_molarity_roundtrip():
    m = sol.molarity_from_mass(180.16, 18.016, 0.5)  # glucosa
    assert m == pytest.approx(0.2)


def test_dilution_solve_v1():
    r = sol.dilution_solve(c1=1.0, c2=0.1, v2=100)  # stock 1 M -> 100 mL de 0,1 M
    assert r["v1"] == pytest.approx(10.0)
    assert r["diluyente"] == pytest.approx(90.0)
    assert r["factor"] == pytest.approx(10.0)
    assert r["avisos"] == []


def test_dilution_solve_c2():
    r = sol.dilution_solve(c1=10, v1=1, v2=100)
    assert r["c2"] == pytest.approx(0.1)


def test_dilution_needs_exactly_one_unknown():
    with pytest.raises(ValueError):
        sol.dilution_solve(c1=1, v1=1)
    with pytest.raises(ValueError):
        sol.dilution_solve(c1=1, v1=1, c2=1, v2=1)


def test_dilution_warns_if_concentrating():
    r = sol.dilution_solve(c1=1, c2=5, v2=10)
    assert r["avisos"]
    assert r["diluyente"] is None


def test_serial_dilution():
    assert sol.serial_dilution(1.0, 10, 3) == pytest.approx([1, 0.1, 0.01, 0.001])


def test_invalid_inputs():
    with pytest.raises(ValueError):
        sol.mass_needed(0, 1, 1)
    with pytest.raises(ValueError):
        sol.dilution_solve(c1=-1, v1=1, c2=1)
