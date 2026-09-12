import dataclasses

import pytest

from farquhar.equations.chloroplast import *
from farquhar.parameters import *
from farquhar.units import *


@pytest.fixture
def standard_limits() -> AssimilationLimitsChloroplast:
    """Values here are taken from the table provided across pages 88 and 89 of the paper (unless otherwise stated)."""
    return AssimilationLimitsChloroplast(
        C=Q_(230, MICROBAR),
        O=Q_(210, MILLIBAR),
        Kc=Q_(460, MICROBAR),
        Ko=Q_(330, MILLIBAR),
        Rt=Q_(175, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),  # Arbitrarily chosen initial concentration of total RuBP
        kc=Q_(2.5, PER_SECOND),
        Et=Q_(87, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
        ko=Q_(0.525, PER_SECOND),
        Rp=Q_(300, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
        m=Q_(436, MICROMOLE_CHLOROPHYLL_FLUX),
    )


def test_limits_chosen_match_calculation_listed_on_p81(standard_limits: AssimilationLimitsChloroplast) -> None:
    """Page 81 gives values of Et and kc that correspond to kc * Et of 218. Check that we obtain this value."""
    result = standard_limits.kc * standard_limits.Et

    # The paper rounds this value to the nearest integer, so I have done the same for completeness
    assert result.magnitude == pytest.approx(218, abs=0.5)
    assert result.check(f"{MICROMOLE} / {ureg.gram_chlorophyll} / {SECOND}")
    assert result.check(MICROMOLE_CHLOROPHYLL_FLUX)


# It makes sense to test equation 13 first as equation 12 depends on it directly.
def test_eq13(standard_limits: AssimilationLimitsChloroplast) -> None:
    """Check turnover_number_at_carboxylation_site()."""
    result = turnover_number_at_carboxylation_site(standard_limits)

    assert result.magnitude == pytest.approx(0.59, abs=0.01)
    assert result.check(PER_SECOND)


def test_eq12(standard_limits: AssimilationLimitsChloroplast) -> None:
    """Check carboxylation_rate_at_in_vivo_enzyme_concentration()."""
    # First generate k'c to feed into the actual equation of interest.
    kprimec = turnover_number_at_carboxylation_site(standard_limits)

    result = carboxylation_rate(kprimec=kprimec, Rt=standard_limits.Rt)

    assert result.to(MICROMOLE_CHLOROPHYLL_FLUX).magnitude == pytest.approx(102.39, abs=0.01)
    assert result.check(MICROMOLE_CHLOROPHYLL_FLUX)


def test_eq14(standard_limits: AssimilationLimitsChloroplast) -> None:
    """Check carboxylation_rate_as_minimum()."""
    # First generate k'c to feed into the actual equation of interest.
    kprimec = turnover_number_at_carboxylation_site(standard_limits)

    result = carboxylation_rate_as_minimum(kprimec=kprimec, c=standard_limits)

    assert result.to(MICROMOLE_CHLOROPHYLL_FLUX).magnitude == pytest.approx(50.9, abs=0.01)
    assert result.check(MICROMOLE_CHLOROPHYLL_FLUX)


def test_eq15(standard_limits: AssimilationLimitsChloroplast) -> None:
    """Check maximum_carboxylation_rate_at_saturating_pCO2()."""
    result = maximum_carboxylation_rate_at_saturating_pCO2(standard_limits)

    assert result.to(MICROMOLE_CHLOROPHYLL_FLUX).magnitude == pytest.approx(217.5, abs=0.01)
    assert result.check(MICROMOLE_CHLOROPHYLL_FLUX)

    # If we change the value of Rt to be significantly lower, this should then select kc * Rt instead of kc * Et:
    low_RuBP = dataclasses.replace(standard_limits, Rt=Q_(10, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL))
    result_low_RuBP = maximum_carboxylation_rate_at_saturating_pCO2(low_RuBP)

    assert result_low_RuBP.to(MICROMOLE_CHLOROPHYLL_FLUX).magnitude < result.to(MICROMOLE_CHLOROPHYLL_FLUX).magnitude


# Vomax and Vcmax are not used again after equation 16, so I have not included them in the standard fixture.
def test_eq16_with_all_four_values(standard_limits: AssimilationLimitsChloroplast) -> None:
    """Check turnover_ratio() validates or refutes equation 16."""
    # First check that the equation holds true (no error)
    result = turnover_ratio(
        Vomax=Q_(20.58, MICROMOLE_FLUX),
        Vcmax=Q_(98, MICROMOLE_FLUX),
        kc=standard_limits.kc,
        ko=standard_limits.ko
    )

    assert isinstance(result, TurnoverRatioValues)

    # Next check that an incorrect value raises an issue
    with pytest.raises(ValueError):
        turnover_ratio(
            Vomax=Q_(40, MICROMOLE_FLUX),
            Vcmax=Q_(98, MICROMOLE_FLUX),
            kc=standard_limits.kc,
            ko=standard_limits.ko
        )


def test_eq16_with_three_values(standard_limits: AssimilationLimitsChloroplast) -> None:
    """Check turnover_ratio() returns final value when three are given."""
    result = turnover_ratio(
        Vomax=Q_(20.58, MICROMOLE_FLUX), Vcmax=None, kc=standard_limits.kc, ko=standard_limits.ko
    )

    assert result.Vcmax.to(MICROMOLE_FLUX).magnitude == pytest.approx(98, abs=0.01)
    assert result.Vcmax.check(MICROMOLE_FLUX)


def test_eq16_raises_exception_with_fewer_than_three_values(standard_limits: AssimilationLimitsChloroplast) -> None:
    """Check turnover_ratio() raises exception with too few inputs."""
    with pytest.raises(ValueError):
        turnover_ratio(Vomax=None, Vcmax=None, kc=standard_limits.kc, ko=standard_limits.ko)


def test_eq17(standard_limits: AssimilationLimitsChloroplast) -> None:
    """Check oxygenation_to_carboxylation_ratio()."""
    result = oxygenation_to_carboxylation_ratio(standard_limits)

    assert result.to(DIMENSIONLESS).magnitude == pytest.approx(0.27, abs=0.01)
    assert result.check(DIMENSIONLESS)


def test_eq18(standard_limits: AssimilationLimitsChloroplast) -> None:
    """Check oxygenation_velocity()."""
    # First generate phi using equation 17.
    phi = oxygenation_to_carboxylation_ratio(standard_limits)

    # Next generate vc using equation 12.
    kprimec = turnover_number_at_carboxylation_site(standard_limits)
    vc = carboxylation_rate(kprimec=kprimec, Rt=standard_limits.Rt)

    result = oxygenation_velocity(phi=phi, vc=vc)

    assert result.to(MICROMOLE_CHLOROPHYLL_FLUX).magnitude == pytest.approx(27.37, abs=0.01)
    assert result.check(MICROMOLE_CHLOROPHYLL_FLUX)


def test_eq19(standard_limits: AssimilationLimitsChloroplast) -> None:
    """Check phosphoglycerate_pool()."""
    result = PGA_pool(Rt=standard_limits.Rt, Rp=standard_limits.Rp)

    assert result.to(MICROMOLE_PER_GRAM_OF_CHLOROPHYLL).magnitude == 250
    assert result.check(MICROMOLE_PER_GRAM_OF_CHLOROPHYLL)


def test_eq20_with_all_three_values() -> None:
    """Check pyridine_nucleotide_pool() validates or refutes equation 20."""
    # First check that the equation holds true (no error)
    result = pyridine_nucleotide_pool(
        NADPH=Q_(37.5, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
        NADP=Q_(12.5, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
        Nt=Q_(50, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
    )

    assert isinstance(result, dict)

    # Next check that an incorrect value raises an issue
    with pytest.raises(ValueError):
        pyridine_nucleotide_pool(
            NADPH=Q_(25, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
            NADP=Q_(12.5, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
            Nt=Q_(50, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
        )


def test_eq20_with_two_values(standard_limits: AssimilationLimitsChloroplast) -> None:
    """Check pyridine_nucleotide_pool() returns the missing value when provided with Rt and one of NADP+/NADPH."""
    NADP_result = pyridine_nucleotide_pool(
        NADPH=Q_(37.5, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
        NADP=None,
        Nt=Q_(50, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
    )

    NADPH_result = pyridine_nucleotide_pool(
        NADPH=None,
        NADP=Q_(12.5, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
        Nt=Q_(50, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
    )

    assert isinstance(NADP_result, dict)
    assert NADP_result["NADP"] == Q_(12.5, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL)
    assert isinstance(NADPH_result, dict)
    assert NADPH_result["NADPH"] == Q_(37.5, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL)


def test_eq20_raises_exception_with_fewer_than_two_values(standard_limits: AssimilationLimitsChloroplast) -> None:
    """Check pyridine_nucleotide_pool() raises an exception with too few inputs."""
    with pytest.raises(ValueError):
        pyridine_nucleotide_pool(NADPH=None, NADP=None, Nt=Q_(50, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL))


def test_eq21() -> None:
    """Check rate_of_NADPH_production()."""
    # Values chosen to match equation 20
    result = rate_of_NADPH_production(
        j=Q_(235, ELECTRON_FLUX_PER_GRAM_CHLOROPHYLL),  # Value chosen to be roughly half of jmax
        NADP=Q_(12.5, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
        Nt=Q_(50, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL)
    )

    assert result.to(ELECTRON_FLUX_PER_GRAM_CHLOROPHYLL).magnitude == 29.375
    assert result.check(ELECTRON_FLUX_PER_GRAM_CHLOROPHYLL)


def test_eq22() -> None:
    """Check rate_of_NADPH_consumption()."""
    # Values taken from those derived by equation 18 (depending on equations 12 and 17)
    result = rate_of_NADPH_consumption(phi=Q_(0.27, DIMENSIONLESS), vc=Q_(102.4, MICROMOLE_CHLOROPHYLL_FLUX))

    assert result.to(MICROMOLE_CHLOROPHYLL_FLUX).magnitude == 260.096
    assert result.check(MICROMOLE_CHLOROPHYLL_FLUX)


def test_eq23() -> None:
    """Check pyridine_nucleotide_equilibrium_identity()."""
    # First check that the equation holds true with appropriate values
    result = pyridine_nucleotide_equilibrium_identity(
        NADPH=Q_(37.5, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
        Nt=Q_(50, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
        phi=Q_(0.27, DIMENSIONLESS),  # Value used from paper
        vc=Q_(50.9, MICROMOLE_CHLOROPHYLL_FLUX),  # Value used from equation 14 test
        j=Q_(1037, ELECTRON_FLUX_PER_GRAM_CHLOROPHYLL)
    )

    assert result

    # Next check that the equation returns false when the equivalence does not hold
    with pytest.raises(ValueError):
        pyridine_nucleotide_equilibrium_identity(
            NADPH=Q_(50, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
            Nt=Q_(50, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
            phi=Q_(0.27, DIMENSIONLESS),
            vc=Q_(102.39, MICROMOLE_CHLOROPHYLL_FLUX),
            j=Q_(1037, ELECTRON_FLUX_PER_GRAM_CHLOROPHYLL)
        )


def test_eq24() -> None:
    """Check rate_of_PGA_production()."""
    result = rate_of_PGA_production(phi=Q_(0.27, DIMENSIONLESS), vc=Q_(102.39, MICROMOLE_CHLOROPHYLL_FLUX))

    assert result.to(MICROMOLE_CHLOROPHYLL_FLUX).magnitude == pytest.approx(246.25, abs=0.01)
    assert result.check(MICROMOLE_CHLOROPHYLL_FLUX)


def test_eq25(standard_limits: AssimilationLimitsChloroplast) -> None:
    """Check rate_of_PGA_reduction()."""
    result = rate_of_PGA_reduction(
        PGA=Q_(25, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
        Rp=standard_limits.Rp,
        NADPH=Q_(37.5, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
        Nt=Q_(50, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
        m=standard_limits.m,
    )

    assert result.to(MICROMOLE_CHLOROPHYLL_FLUX).magnitude == 13.625
    assert result.check(MICROMOLE_CHLOROPHYLL_FLUX)


def test_eq26(standard_limits) -> None:
    """Check PGA_equilibrium_identity()."""
    # First check that the equation holds true with appropriate values
    result = PGA_equilibrium_identity(
        phi=Q_(0.27, DIMENSIONLESS),
        vc=Q_(50.9, MICROMOLE_CHLOROPHYLL_FLUX),
        Rt=standard_limits.Rt,
        Rp=standard_limits.Rp,
        NADPH=Q_(33.72, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
        Nt=Q_(50, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
        m=standard_limits.m,
    )

    assert result

    # Next check that the equation returns false when the equivalence does not hold
    with pytest.raises(ValueError):
        PGA_equilibrium_identity(
            phi=Q_(0.27, DIMENSIONLESS),
            vc=Q_(50.9, MICROMOLE_CHLOROPHYLL_FLUX),
            Rt=standard_limits.Rt,
            Rp=standard_limits.Rp,
            NADPH=Q_(50, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
            Nt=Q_(50, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
            m=standard_limits.m,
        )


# As equation 27 depends directly on equations 28 and 29, it makes sense to test those first
def test_eq28() -> None:
    """Check maximum_carboxylation_rate()."""
    result = maximum_carboxylation_rate(
        j=Q_(235, ELECTRON_FLUX_PER_GRAM_CHLOROPHYLL),  # Value chosen to be half of jmax
        phi=Q_(0.27, DIMENSIONLESS),
    )

    assert result.to(MICROMOLE_CHLOROPHYLL_FLUX).magnitude == pytest.approx(46.26, abs=0.01)
    assert result.check(MICROMOLE_CHLOROPHYLL_FLUX)


def test_eq29(standard_limits) -> None:
    """Check maximum_allowed_rate_of_PGA_reduction()"""
    result = maximum_allowed_rate_of_PGA_reduction(
        m=standard_limits.m,
        phi=Q_(0.27, DIMENSIONLESS),
    )

    assert result.to(MICROMOLE_CHLOROPHYLL_FLUX).magnitude == pytest.approx(181.29, abs=0.01)
    assert result.check(MICROMOLE_CHLOROPHYLL_FLUX)


def test_eq27(standard_limits) -> None:
    """Check total_RuBP_concentration()."""
    # Values used in test for equation 28
    jprime = maximum_carboxylation_rate(
        j=Q_(235, ELECTRON_FLUX_PER_GRAM_CHLOROPHYLL),  # Value chosen to be half of jmax
        phi=Q_(0.27, DIMENSIONLESS),
    )

    # Values used in test for equation 29
    mprime = maximum_allowed_rate_of_PGA_reduction(
        m=standard_limits.m,
        phi=Q_(0.27, DIMENSIONLESS),
    )

    result = total_RuBP_concentration(
        Rp=standard_limits.Rp,
        vc=Q_(50.9, MICROMOLE_CHLOROPHYLL_FLUX),
        jprime=jprime,
        mprime=mprime,
    )

    assert result.to(MICROMOLE_PER_GRAM_OF_CHLOROPHYLL).magnitude == pytest.approx(1139.73, abs=0.01)


def test_eq31(standard_limits) -> None:
    """Check carboxylation_rate_if_acceptors_were_only_limitation()."""
    # First generate k'c to feed into the actual equation of interest (as in eqs 12-14 and 18).
    kprimec = turnover_number_at_carboxylation_site(standard_limits)

    result = carboxylation_rate_if_acceptors_were_only_limitation(
        kprimec=kprimec,
        Rp=standard_limits.Rp,
    )

    assert result.to(MICROMOLE_CHLOROPHYLL_FLUX).magnitude == pytest.approx(175.53, abs=0.01)
    assert result.check(MICROMOLE_CHLOROPHYLL_FLUX)


def test_eq30(standard_limits) -> None:
    """Check carboxylation_rate_from_RuBP_pool_balance()."""
    # Values used in tests for equation 27 and 28.
    jprime = maximum_carboxylation_rate(
        j=Q_(235, ELECTRON_FLUX_PER_GRAM_CHLOROPHYLL),  # Value chosen to be half of jmax
        phi=Q_(0.27, DIMENSIONLESS),
    )

    # Values used in tests for equation 27 and 29.
    mprime = maximum_allowed_rate_of_PGA_reduction(
        m=standard_limits.m,
        phi=Q_(0.27, DIMENSIONLESS),
    )

    # Values used in tests for eqs 12-14, 18 and 31.
    kprimec = turnover_number_at_carboxylation_site(standard_limits)
    p = carboxylation_rate_if_acceptors_were_only_limitation(
        kprimec=kprimec,
        Rp=standard_limits.Rp,
    )

    result = carboxylation_rate_from_RuBP_pool_balance(jprime=jprime, mprime=mprime, p=p)

    assert result.to(MICROMOLE_CHLOROPHYLL_FLUX).magnitude == pytest.approx(35.07, abs=0.01)
    assert result.check(MICROMOLE_CHLOROPHYLL_FLUX)

    # Increasing the value of any parameter should increase the carboxylation rate
    larger_j = carboxylation_rate_from_RuBP_pool_balance(jprime=Q_(50, MICROMOLE_CHLOROPHYLL_FLUX), mprime=mprime, p=p)
    larger_m = carboxylation_rate_from_RuBP_pool_balance(jprime=jprime, mprime=Q_(200, MICROMOLE_CHLOROPHYLL_FLUX), p=p)
    larger_p = carboxylation_rate_from_RuBP_pool_balance(
        jprime=jprime, mprime=mprime, p=Q_(200, MICROMOLE_CHLOROPHYLL_FLUX)
    )

    assert all(increased_parameter > result for increased_parameter in (larger_j, larger_m, larger_p))


# def test_eq34() -> None:
#     """Check """
#     raise NotImplementedError
#
#
# def test_eq35() -> None:
#     """Check """
#     raise NotImplementedError
#
#
# def test_eq36() -> None:
#     """Check """
#     raise NotImplementedError
