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

    assert result == manual_ratio


def test_rate_of_pga_production_with_arbitrary_values() -> None:
    """Check that the rate of PGA production equation returns appropriate results and units."""
    conditions = Conditions(
        C=Q_(5, MICROBAR),
        O=Q_(2, MILLIBAR),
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

    result = rate_of_pga_production(conditions, enzyme)

    assert result == Q_(3.25, MICROMOLE_FLUX)
    assert result.check(f"{MICROMOLE} / {METER} ** 2 / {SECOND}")


def test_rate_of_napdh_consumption_with_arbitrary_values() -> None:
    """Check that the rate of NAPDH consumption equation returns appropriate results and units."""
    conditions = Conditions(
        C=Q_(5, MICROBAR),
        O=Q_(2, MILLIBAR),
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

    result = rate_of_napdh_consumption(conditions, enzyme)

    assert result == Q_(3.5, MICROMOLE_FLUX)
    assert result.check(f"{MICROMOLE} / {METER} ** 2 / {SECOND}")


def test_rate_of_atp_consumption_with_arbitrary_values() -> None:
    """Check that the rate of ATP consumption equation returns appropriate results and units."""
    conditions = Conditions(
        C=Q_(5, MICROBAR),
        O=Q_(2, MILLIBAR),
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

    result = rate_of_atp_consumption(conditions, enzyme)

    assert result == Q_(5.5, MICROMOLE_FLUX)
    assert result.check(f"{MICROMOLE} / {METER} ** 2 / {SECOND}")


def test_potential_rate_of_electron_transport_with_arbitrary_values() -> None:
    """Check that the potential rate of electron transport equation returns appropriate results and units."""
    conditions = Conditions(
        C=None,  # Not used here
        O=None,  # Not used here
        R=None,  # Not used here
        f=Q_(0.25, DIMENSIONLESS),
        I=Q_(0.1, MICROMOLE_PHOTON_FLUX),
    )

    result = potential_rate_of_electron_transport(conditions)

    # The paper uses different units for I and J respectively, so this SHOULD fail
    with pytest.raises(AssertionError):
        assert result == Q_(0.0375, ELECTRON_FLUX_AREA)

    # One micromole of photons can theoretically generate UP TO one micromole electron equivalents [Stark-Einstein law]
    assert result.check(MICROMOLE_PHOTON_FLUX)


def test_that_carboxylation_velocity_at_rubp_saturation_works_with_arbitrary_values() -> None:
    """Check that carboxylation velocity at RuBP saturation works with arbitrary values."""
    conditions = Conditions(
        C=Q_(5, MICROBAR),
        O=Q_(2, MILLIBAR),
        R=Q_(5, DIMENSIONLESS),  # Keeping this for extra test
        f=None,  # Not used here
        I=None,  # Not used here
    )
    enzyme = EnzymeParameters(
        Kc=Q_(5, MICROBAR),
        Ko=Q_(5, MILLIBAR),
        Kprimer=Q_(5, DIMENSIONLESS),  # Keeping this for extra test
        Vcmax=Q_(6, MICROMOLE_FLUX),
        Vomax=None,  # Not used here
    )

    result = carboxylation_velocity_at_rubp_saturation(conditions, enzyme)

    assert result == Q_(2.5, MICROMOLE_FLUX)
    assert result.check(MICROMOLE_FLUX)

    # Check that adding the RuBisCo limitation returns the same result as equation 2
    rubisco = conditions.R / (conditions.R + enzyme.Kprimer)
    carboxylation = carboxylation_velocity(conditions, enzyme)

    assert (result * rubisco) == carboxylation


def test_maximum_rate_allowed_by_electron_transport_chain_with_arbitrary_values() -> None:
    """Check that the maximum rate of electron transport equation returns appropriate results and units."""
    conditions = Conditions(
        C=Q_(5, MICROBAR),
        O=Q_(5, MILLIBAR),
        R=Q_(5, DIMENSIONLESS),
        f=Q_(0.25, DIMENSIONLESS),
        I=Q_(0.8, MICROMOLE_PHOTON_FLUX),
    )
    enzyme = EnzymeParameters(
        Kc=Q_(5, MICROBAR),
        Ko=Q_(5, MILLIBAR),
        Kprimer=Q_(5, DIMENSIONLESS),
        Vcmax=Q_(5, MICROMOLE_FLUX),
        Vomax=Q_(5, MICROMOLE_FLUX),
    )

    result = maximum_carboxylation_velocity_by_etc(conditions, enzyme)

    # A little messy, probably better to use nice numbers
    assert pytest.approx(result, 0.0001) == Q_(0.0375, MICROMOLE_PHOTON_FLUX)
    assert result.check(f"{ureg.micromole_photons} / {METER} ** 2 / {SECOND}")


# TODO: Probably best to use pytest parameters here and feed them in. Might actually be better across the WHOLE thing
def test_carboxylation_velocity_as_min_of_rubp_or_etc_rates_returns_correct_rate_with_arbitrary_values() -> None:
    """Check that the minimum rate of electron transport equation returns appropriate results and units."""
    # TODO: Situation with both sides being the limiting factor
    pass


if __name__ == '__main__':
    pytest.main([__file__])
