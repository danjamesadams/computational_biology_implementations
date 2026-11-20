import dataclasses

import pytest

from farquhar.equations.model import *
from farquhar.units import *


@pytest.mark.parametrize(
    "phi, f, expected",
    [
        (0.0, 0.0, 0.125),
        (2.0, 0.23, 0.0),
        (0.27, 1.0, 0.0),
        (0.27, 0.23, 0.0656)
    ],
)
def test_eq37(phi: float, f: float, expected: float) -> None:
    """
    Check quantum_yield() with four different scenarios:

    φ = 0, f = 0 gives 1/8 = 0.125 - the theoretical maximum quantum yield (eight photons per molecule of CO2).
    φ = 2 gives zero, because Vc - 0.5 * Vo = 0 and photorespiration cancels all net carbon gain.
    f = 1 gives zero, because no light is usable.
    A mid-range case: φ = 0.27, f = 0.23 gives 0.865 / 10.16 × 0.77 ≈ 0.0656.
    """
    result = quantum_yield(phi=Q_(phi, DIMENSIONLESS), f=Q_(f, DIMENSIONLESS))

    assert result.to(QUANTUM_YIELD).magnitude == pytest.approx(expected, abs=1e-4)
    assert result.check(QUANTUM_YIELD)


def test_eq38() -> None:
    """Check co2_compensation_point_no_dark_respiration()."""
    # All values taken from the table on pages 88-89
    result = co2_compensation_point_no_dark_respiration(
        Kc=Q_(460, MICROBAR),
        O=Q_(210, MILLIBAR),
        ko=Q_((0.21 * 2.5), PER_SECOND),
        Ko=Q_(330, MILLIBAR),
        kc=Q_(2.5, PER_SECOND)
    )

    # 'Answer' also from table on p88
    Gamma_star = Q_(31, MICROBAR)

    assert result.to(MICROBAR).magnitude == pytest.approx(Gamma_star, abs=0.5)
    assert result.check(MICROBAR)


def test_eq39() -> None:
    """Check co2_compensation_point()."""
    # All values taken from the table on pages 88-89
    result = co2_compensation_point(
        Gamma_star=Q_(31, MICROBAR),
        Kc=Q_(460, MICROBAR),
        O=Q_(210, MILLIBAR),
        Ko=Q_(330, MILLIBAR),
        Rd=Q_(1.1, MICROMOLE_FLUX),
        Vcmax=Q_(98, MICROMOLE_FLUX),
    )

    # 'Answer' also from table on p88
    Gamma = Q_(40, MICROBAR)

    assert result.to(MICROBAR).magnitude == pytest.approx(Gamma, abs=0.5)
    assert result.check(MICROBAR)


def test_eq40() -> None:
    """Check rate_of_assimilation_at_saturated_ribulose_bisphosphate()."""
    # All values taken from the table on pages 88-89
    result = rate_of_assimilation_at_saturated_ribulose_bisphosphate(
        Vcmax=Q_(98, MICROMOLE_FLUX),
        C=Q_(230, MICROBAR),
        Gamma_star=Q_(31, MICROBAR),
        Kc=Q_(460, MICROBAR),
        O=Q_(210, MILLIBAR),
        Ko=Q_(330, MILLIBAR),
        Rd=Q_(1.1, MICROMOLE_FLUX),
    )

    assert result.to(MICROMOLE_FLUX).magnitude == pytest.approx(18.75, abs=0.5)
    assert result.check(MICROMOLE_FLUX)
