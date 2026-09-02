import dataclasses

import pytest

from farquhar.equations import *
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
    )


def test_limits_chosen_match_calculation_listed_on_p81(standard_limits: AssimilationLimitsChloroplast) -> None:
    """Page 81 gives values of Et and kc that correspond to kc * Et of 218. Check that we obtain this value."""
    result = standard_limits.kc * standard_limits.Et

    # The paper rounds this value to the nearest integer, so I have done the same for completeness
    assert result.magnitude == pytest.approx(218, abs=0.5)
    assert result.check(f"{MICROMOLE} / {ureg.gram_chlorophyll} / {SECOND}")


# It makes sense to test equation 13 first as equation 12 depends on it directly.
def test_eq13(standard_limits: AssimilationLimitsChloroplast) -> None:
    """Check chloroplast_turnover_number_at_carboxylation_site()."""
    result = chloroplast_turnover_number_at_carboxylation_site(standard_limits)

    assert result.magnitude == pytest.approx(0.59, abs=0.01)
    assert result.check(PER_SECOND)


def test_eq12(standard_limits: AssimilationLimitsChloroplast) -> None:
    """Check chloroplast_carboxylation_rate_at_in_vivo_enzyme_concentration()."""
    # First generate k'c to feed into the actual equation of interest.
    kprimec = chloroplast_turnover_number_at_carboxylation_site(standard_limits)

    result = chloroplast_carboxylation_rate_at_in_vivo_enzyme_concentration(kprimec=kprimec, Rt=standard_limits.Rt)

    assert result.to(MICROMOLE_CHLOROPHYLL_FLUX).magnitude == pytest.approx(102.39, abs=0.01)
    assert result.check(MICROMOLE_CHLOROPHYLL_FLUX)


def test_eq14(standard_limits: AssimilationLimitsChloroplast) -> None:
    """Check chloroplast_carboxylation_rate_at_in_vivo_enzyme_concentration_as_minimum()."""
    # First generate k'c to feed into the actual equation of interest.
    kprimec = chloroplast_turnover_number_at_carboxylation_site(standard_limits)

    result = chloroplast_carboxylation_rate_at_in_vivo_enzyme_concentration_as_minimum(
        kprimec=kprimec, c=standard_limits
    )

    assert result.to(MICROMOLE_CHLOROPHYLL_FLUX).magnitude == pytest.approx(50.9, abs=0.01)
    assert result.check(MICROMOLE_CHLOROPHYLL_FLUX)


def test_eq15(standard_limits: AssimilationLimitsChloroplast) -> None:
    """Check chloroplast_carboxylation_rate_at_in_vivo_enzyme_concentration_as_minimum_at_saturating_pco2()."""
    result = chloroplast_carboxylation_rate_at_in_vivo_enzyme_concentration_as_minimum_at_saturating_pco2(
        standard_limits
    )

    assert result.to(MICROMOLE_CHLOROPHYLL_FLUX).magnitude == pytest.approx(217.5, abs=0.01)
    assert result.check(MICROMOLE_CHLOROPHYLL_FLUX)

    # If we change the value of Rt to be significantly lower, this should then select kc * Rt instead of kc * Et:
    low_rubp = dataclasses.replace(standard_limits, Rt=Q_(10, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL))
    result_low_rubp = chloroplast_carboxylation_rate_at_in_vivo_enzyme_concentration_as_minimum_at_saturating_pco2(
        low_rubp
    )

    assert result_low_rubp.to(MICROMOLE_CHLOROPHYLL_FLUX).magnitude < result.to(MICROMOLE_CHLOROPHYLL_FLUX).magnitude


# Vomax and Vcmax are not used again after equation 16, so I have not included them in the standard fixture.
def test_eq16_with_all_four_values(standard_limits: AssimilationLimitsChloroplast) -> None:
    """Check chloroplast_turnover_ratio() validates or refutes equation 16."""
    # First check that the equation holds true (no error)
    result = chloroplast_turnover_ratio(
        Vomax=Q_(20.58, MICROMOLE_FLUX),
        Vcmax=Q_(98, MICROMOLE_FLUX),
        kc=standard_limits.kc,
        ko=standard_limits.ko
    )

    assert isinstance(result, ChloroplastTurnoverRatioValues)

    # Next check that an incorrect value raises an issue
    with pytest.raises(ValueError):
        chloroplast_turnover_ratio(
            Vomax=Q_(40, MICROMOLE_FLUX),
            Vcmax=Q_(98, MICROMOLE_FLUX),
            kc=standard_limits.kc,
            ko=standard_limits.ko
        )


def test_eq16_with_three_values(standard_limits: AssimilationLimitsChloroplast) -> None:
    """Check chloroplast_turnover_ratio() returns final value when three are given."""
    result = chloroplast_turnover_ratio(
        Vomax=Q_(20.58, MICROMOLE_FLUX), Vcmax=None, kc=standard_limits.kc, ko=standard_limits.ko
    )

    assert result.Vcmax.to(MICROMOLE_FLUX).magnitude == pytest.approx(98, abs=0.01)
    assert result.Vcmax.check(MICROMOLE_FLUX)


def test_eq16_raises_exception_with_fewer_than_three_values(standard_limits: AssimilationLimitsChloroplast) -> None:
    """Check chloroplast_turnover_ratio() raises exception with too few inputs."""
    with pytest.raises(ValueError):
        chloroplast_turnover_ratio(Vomax=None, Vcmax=None, kc=standard_limits.kc, ko=standard_limits.ko)


def test_eq17(standard_limits: AssimilationLimitsChloroplast) -> None:
    """Check chloroplast_oxygenation_to_carboxylation_ratio()."""
    result = chloroplast_oxygenation_to_carboxylation_ratio(standard_limits)

    assert result.to(DIMENSIONLESS).magnitude == pytest.approx(0.27, abs=0.01)
    assert result.check(DIMENSIONLESS)


def test_eq18(standard_limits: AssimilationLimitsChloroplast) -> None:
    """Check chloroplast_oxygenation_velocity()."""
    # First generate phi using equation 17.
    phi = chloroplast_oxygenation_to_carboxylation_ratio(standard_limits)

    # Next generate vc using equation 12.
    kprimec = chloroplast_turnover_number_at_carboxylation_site(standard_limits)
    vc = chloroplast_carboxylation_rate_at_in_vivo_enzyme_concentration(kprimec=kprimec, Rt=standard_limits.Rt)

    result = chloroplast_oxygenation_velocity(phi=phi, vc=vc)

    assert result.to(MICROMOLE_CHLOROPHYLL_FLUX).magnitude == pytest.approx(27.37, abs=0.01)
    assert result.check(MICROMOLE_CHLOROPHYLL_FLUX)


def test_eq19(standard_limits: AssimilationLimitsChloroplast) -> None:
    """Check phosphoglycerate_pool()."""
    result = phosphoglycerate_pool(Rt=standard_limits.Rt, Rp=standard_limits.Rp)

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
    """Check pyridine_nucleotide_pool() returns the missing value when provided with Rt and one of NADP/NADPH."""
    nadp_result = pyridine_nucleotide_pool(
        NADPH=Q_(37.5, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
        NADP=None,
        Nt=Q_(50, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
    )

    nadph_result = pyridine_nucleotide_pool(
        NADPH=None,
        NADP=Q_(12.5, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
        Nt=Q_(50, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
    )

    assert isinstance(nadp_result, dict)
    assert nadp_result["NADP"] == Q_(12.5, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL)
    assert isinstance(nadph_result, dict)
    assert nadp_result["NADPH"] == Q_(37.5, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL)


def test_eq20_raises_exception_with_fewer_than_two_values(standard_limits: AssimilationLimitsChloroplast) -> None:
    """Check pyridine_nucleotide_pool() raises an exception with too few inputs."""
    with pytest.raises(ValueError):
        pyridine_nucleotide_pool(NADPH=None, NADP=None, Nt=Q_(50, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL))
