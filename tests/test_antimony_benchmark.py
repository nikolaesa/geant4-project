import pytest

from pvspace.cli import _mass_niel_coefficient


def test_mass_niel_coefficient_uses_areal_density_not_geometry_area():
    # rho*t = 4.64 g/cm3 * 500 nm = 2.32e-4 g/cm2.
    # A run-integrated NIEL of 7.308e-3 MeV for 100 primaries therefore
    # corresponds to 0.315 MeV cm2/g.
    value = _mass_niel_coefficient(7.308e-3, 100, 4.64, 500)
    assert value == pytest.approx(0.315)


def test_mass_niel_coefficient_rejects_zero_events():
    with pytest.raises(ValueError):
        _mass_niel_coefficient(1.0, 0, 4.64, 500)
