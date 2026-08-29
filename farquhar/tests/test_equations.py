import pytest
from pint import DimensionalityError

from farquhar.equations import *
from farquhar.parameters import *
from farquhar.units import *


# Equation 1
def test_net_co2_assimilation_with_arbitrary_values() -> None:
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


# I will assume that this holds true for all future equations rather than implement this check ~40 times!
def test_incompatible_units_raise_error_in_net_co2_assimilation_equation() -> None:
    """Check that confounding units will cause Pint to raise an exception."""
    rates = AssimilationRates(
        Vc=Q_(25, MICROMOLE_FLUX),
        Vo=Q_(10, JOULE),
        Rd=Q_(5, MICROMOLE_FLUX)
    )

    with pytest.raises(DimensionalityError):
        net_assimilation_rate(rates)


# Equation 2
def test_carboxylase_velocity_with_arbitrary_values() -> None:
    """Check that the carboxylase velocity equation returns appropriate results and units."""
    conditions = Conditions(
        C=Q_(10, MICROBAR),
        O=Q_(10, MILLIBAR),
        R=Q_(10, DIMENSIONLESS),
        f=None,  # Not used here
        I=None,  # Not used here
    )
    enzyme = EnzymeParameters(
        Kc=Q_(10, MICROBAR),
        Ko=Q_(10, MILLIBAR),
        Kprimer=Q_(10, DIMENSIONLESS),
        Vcmax=Q_(15, MICROMOLE_FLUX),
        Vomax=None,  # Not used here
    )

    result = carboxylation_velocity(conditions, enzyme)

    assert result == Q_(2.5, MICROMOLE_FLUX)
    assert result != Q_(10, MICROMOLE_FLUX)
    assert result.check(f"{MICROMOLE} / {METER} ** 2 / {SECOND}")


# Equation 3
def test_oxygenase_velocity_with_arbitrary_values() -> None:
    """Check that the oxygenase velocity equation returns appropriate results and units."""
    conditions = Conditions(
        C=Q_(5, MICROBAR),
        O=Q_(5, MILLIBAR),
        R=Q_(5, DIMENSIONLESS),
        f=None,  # Not used here
        I=None,  # Not used here
    )
    enzyme = EnzymeParameters(
        Kc=Q_(5, MICROBAR),
        Ko=Q_(5, MILLIBAR),
        Kprimer=Q_(5, DIMENSIONLESS),
        Vcmax=None,  # Not used here
        Vomax=Q_(6, MICROMOLE_FLUX),
    )

    result = oxygenation_velocity(conditions, enzyme)

    assert result == Q_(1, MICROMOLE_FLUX)
    assert result != Q_(5, MICROMOLE_FLUX)
    assert result.check(f"{MICROMOLE} / {METER} ** 2 / {SECOND}")


# Equation 4
def test_ratio_with_arbitrary_values() -> None:
    """Check that dividing an oxygenation velocity by carboxylation velocity returns a (dimensionless) ratio."""
    conditions = Conditions(
        C=Q_(5, MICROBAR),
        O=Q_(2.5, MILLIBAR),
        R=Q_(5, DIMENSIONLESS),
        f=None,  # Not used here
        I=None,  # Not used here
    )
    enzyme = EnzymeParameters(
        Kc=Q_(5, MICROBAR),
        Ko=Q_(5, MILLIBAR),
        Kprimer=Q_(5, DIMENSIONLESS),
        Vcmax=Q_(6, MICROMOLE_FLUX),
        Vomax=Q_(6, MICROMOLE_FLUX),
    )

    result = oxygenation_to_carboxylation_ratio(conditions, enzyme)

    assert result == 0.5
    assert result.check(DIMENSIONLESS)

    # Also check that the actual ratio function works by manually recreating
    oxygenation = oxygenation_velocity(conditions, enzyme)
    carboxylation = carboxylation_velocity(conditions, enzyme)
    manual_ratio = oxygenation / carboxylation

    assert ratio == manual_ratio
    assert result == manual_ratio


if __name__ == '__main__':
    pytest.main([__file__])
