import pytest
from pint import DimensionalityError

from farquhar.equations import *
from farquhar.parameters import *
from farquhar.units import *


@pytest.fixture
def standard_limits() -> AssimilationLimits:
    """Values here are taken from the table provided across pages 88 and 89 of the paper (unless otherwise stated)."""
    return AssimilationLimits(
        Vcmax=Q_(98, MICROMOLE_FLUX),
        Vomax=Q_(20.58, MICROMOLE_FLUX),
        C=Q_(230, MICROBAR),
        O=Q_(210, MILLIBAR),
        Kc=Q_(460, MICROBAR),
        Ko=Q_(330, MILLIBAR),
        R=Q_(100, MICROMOLAR),  # Value chosen to be near saturation based on K'r below
        Kprimer=Q_(20, MICROMOLAR),  # Value from von Caemmerer S (2000)
        f=Q_(0.23, DIMENSIONLESS),
        I=Q_(1000, MICROMOLE_PHOTON_FLUX),
    )


def test_eq1(standard_limits) -> None:
    """Check net_assimilation_rate()."""
    # Values for Vc and Vo taken from standard inputs to equations 2 and 3.
    result = net_assimilation_rate(Vc=Q_(19.11, MICROMOLE_FLUX), Vo=Q_(5.11, MICROMOLE_FLUX), Rd=Q_(1.1, MICROMOLE_FLUX))

    assert result.to(MICROMOLE_FLUX).magnitude == pytest.approx(15.46, abs=0.01)
    assert result.check(f"{MICROMOLE} / {METER} ** 2 / {SECOND}")


# I will assume that this Pint logic holds true for all future equations rather than implement this check ~40 times!
def test_incompatible_units_raise_error_in_eq1() -> None:
    """Check net_assimilation_rate() with incompatible units."""
    with pytest.raises(DimensionalityError):
        net_assimilation_rate(Vc=Q_(19.11, MICROMOLE_FLUX), Vo=Q_(5.11, JOULE), Rd=Q_(1.1, MICROMOLE_FLUX))


def test_eq2(standard_limits: AssimilationLimits) -> None:
    """Check carboxylase_velocity()."""
    result = carboxylation_velocity(standard_limits)

    assert result.to(MICROMOLE_FLUX).magnitude == pytest.approx(19.11, abs=0.01)
    assert result.check(f"{MICROMOLE} / {METER} ** 2 / {SECOND}")


def test_eq3(standard_limits: AssimilationLimits) -> None:
    """Check oxygenase_velocity()."""
    result = oxygenation_velocity(standard_limits)

    assert result.to(MICROMOLE_FLUX).magnitude == pytest.approx(5.11, abs=0.01)
    assert result.check(f"{MICROMOLE} / {METER} ** 2 / {SECOND}")


def test_eq4(standard_limits: AssimilationLimits) -> None:
    """Check oxygenation_to_carboxylation_ratio()."""
    result = oxygenation_to_carboxylation_ratio(standard_limits)

    assert result == pytest.approx(0.27, abs=0.01)
    assert result.check(DIMENSIONLESS)

    # Also check that the actual ratio function works by manually recreating
    oxygenation = oxygenation_velocity(standard_limits)
    carboxylation = carboxylation_velocity(standard_limits)
    manual_ratio = oxygenation / carboxylation

    assert result == manual_ratio


def test_eq5(standard_limits: AssimilationLimits) -> None:
    """Check rate_of_pga_production()."""
    result = rate_of_pga_production(standard_limits)

    assert result.to(MICROMOLE_FLUX).magnitude == pytest.approx(45.88, abs=0.01)
    assert result.check(f"{MICROMOLE} / {METER} ** 2 / {SECOND}")


def test_eq6(standard_limits: AssimilationLimits) -> None:
    """Check rate_of_nadph_consumption()."""
    result = rate_of_nadph_consumption(standard_limits)

    assert result.to(MICROMOLE_FLUX).magnitude == pytest.approx(48.44, abs=0.01)
    assert result.check(f"{MICROMOLE} / {METER} ** 2 / {SECOND}")


def test_eq7(standard_limits: AssimilationLimits) -> None:
    """Check rate_of_atp_consumption()."""
    result = rate_of_atp_consumption(standard_limits)

    assert result.to(MICROMOLE_FLUX).magnitude == pytest.approx(75.22, abs=0.01)
    assert result.check(f"{MICROMOLE} / {METER} ** 2 / {SECOND}")


def test_eq8(standard_limits: AssimilationLimits) -> None:
    """Check potential_rate_of_electron_transport()."""
    result = potential_rate_of_electron_transport(f=standard_limits.f, I=standard_limits.I)

    # The paper uses different units for I and J respectively, so this SHOULD fail
    with pytest.raises(DimensionalityError):
        result.to(ELECTRON_FLUX_AREA)

    # With the Stark-Einstein: x moles of photons theoretically generates x moles of electron equivalents
    with ureg.context("stark_einstein"):
        converted = result.to(ELECTRON_FLUX_AREA)  # This would throw an error if the units were not transducible
        assert converted.magnitude == pytest.approx(385, abs=0.01)

    assert result.check(MICROMOLE_PHOTON_FLUX)


def test_stark_einstein_conversion_handles_different_magnitudes() -> None:
    """Check the context normalises magnitude correctly regardless of input prefix."""
    with ureg.context("stark_einstein"):
        result = Q_(0.001, "mole_photons / meter ** 2 / second").to(ELECTRON_FLUX_AREA)
        assert result.magnitude == 1000


def test_eq9(standard_limits: AssimilationLimits) -> None:
    """Check carboxylation_velocity_at_rubp_saturation()."""
    result = carboxylation_velocity_at_rubp_saturation(
        Vcmax=standard_limits.Vcmax,
        C=standard_limits.C,
        Kc=standard_limits.Kc,
        O=standard_limits.O,
        Ko=standard_limits.Ko,
    )

    assert result.to(MICROMOLE_FLUX).magnitude == pytest.approx(22.94, abs=0.01)
    assert result.check(f"{MICROMOLE} / {METER} ** 2 / {SECOND}")

    # Now check that adding in the RuBisCo 'constant' gives the same value as equation 2
    result_with_rubisco = result * (standard_limits.R / (standard_limits.R + standard_limits.Kprimer))
    carboxylation = carboxylation_velocity(standard_limits)

    assert result_with_rubisco == carboxylation


def test_eq10(standard_limits: AssimilationLimits) -> None:
    """Check maximum_carboxylation_rate_by_electron_transport()."""
    result = maximum_carboxylation_rate_by_electron_transport(
        f=standard_limits.f,
        I=standard_limits.I,
        k=standard_limits
    )

    assert result.to(MICROMOLE_PHOTON_FLUX).magnitude == pytest.approx(75.95, abs=0.01)
    assert result.check(MICROMOLE_PHOTON_FLUX)


# TODO: Can I somehow use the outputs of tests for eqs 9 and 10 here? Would also apply to the end segment of test 9
def test_eq11(standard_limits: AssimilationLimits) -> None:
    """Check carboxylation_rate_as_min_of_rubp_or_etc()."""
    # We know this to be ~22.94
    rubp_saturation = carboxylation_velocity_at_rubp_saturation(
        Vcmax=standard_limits.Vcmax,
        C=standard_limits.C,
        Kc=standard_limits.Kc,
        O=standard_limits.O,
        Ko=standard_limits.Ko,
    )

    # We know this to be ~75.95
    etc_limit = maximum_carboxylation_rate_by_electron_transport(
        f=standard_limits.f,
        I=standard_limits.I,
        k=standard_limits
    )

    result = carboxylation_rate_as_min_of_rubp_or_etc(Wc=rubp_saturation, Jprime=etc_limit)

    assert result == pytest.approx(22.94, abs=0.01)


if __name__ == '__main__':
    pytest.main([__file__])
