import dataclasses

import pytest

from farquhar.equations.appendix import *
from farquhar.units import *


@pytest.mark.parametrize(
    "Z, expected_J",
    [(0, 210), (10, 200), (20, 190), (50, 170)],
)
def test_eqA2(Z: int, expected_J: float) -> None:
    """Check irradiance_dependence_of_potential_electron_transport() with the four values of Z shown in Figure 11."""
    result = irradiance_dependence_of_potential_electron_transport(
        f=Q_(0.23, DIMENSIONLESS),
        I=Q_(1000, MICROMOLE_PHOTON_FLUX),
        Jmax=Q_(210, ELECTRON_FLUX_AREA),
        Z=Q_(Z, ELECTRON_FLUX_AREA),
    )

    assert result.to(ELECTRON_FLUX_AREA).magnitude == pytest.approx(expected_J, abs=1)
    assert result.check(ELECTRON_FLUX_AREA)
