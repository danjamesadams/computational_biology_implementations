import pytest
from pint import DimensionalityError

from farquhar.equations import *
from farquhar.parameters import *
from farquhar.units import *


# Equation 1
def test_net_co2_assimilation_with_arbitrary_values():
    """Check that the equation returns appropriate results and units."""
    rates = AssimilationRates(
        Vc=Q_(25, MICROMOLE_FLUX),
        Vo=Q_(10, MICROMOLE_FLUX),
        Rd=Q_(5, MICROMOLE_FLUX)
    )
    result = net_assimilation_rate(rates)

    assert result == Q_(15, MICROMOLE_FLUX)
    assert result != Q_(10, MICROMOLE_FLUX)
    assert result.check(f"{MICROMOLE} / {METER} ** 2 / {SECOND}")


def test_incompatible_units_raise_error_in_net_co2_assimilation_equation():
    """Check that confounding units will cause Pint to raise an exception."""
    rates = AssimilationRates(
        Vc=Q_(25, MICROMOLE_FLUX),
        Vo=Q_(10, JOULE),
        Rd=Q_(5, MICROMOLE_FLUX)
    )

    with pytest.raises(DimensionalityError):
        net_assimilation_rate(rates)


if __name__ == '__main__':
    pytest.main([__file__])
