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
        Rt=Q_(200, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),  # Arbitrarily chosen initial concentration of total RuBP
        kc=Q_(2.5, PER_SECOND),
        Et=Q_(87, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
    )


def test_limits_chosen_match_calculation_listed_on_p81(standard_limits: AssimilationLimitsChloroplast) -> None:
    """Page 81 gives values of Et and kc that correspond to kc * Et of 218. Check that we obtain this value."""
    result = standard_limits.kc * standard_limits.Et

    # The paper rounds this value to the nearest integer, so I have done the same for completeness
    assert result.magnitude == pytest.approx(218, abs=0.5)
    assert result.check(f"{MICROMOLE} / {ureg.gram_chlorophyll} / {SECOND}")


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

    result = carboxylation_rate_at_in_vivo_enzyme_concentration(kprimec=kprimec, Rt=standard_limits.Rt)

    assert result.to(MICROMOLE_CHLOROPHYLL_FLUX).magnitude == pytest.approx(117.02, abs=0.01)
    assert result.check(MICROMOLE_CHLOROPHYLL_FLUX)


def test_eq14(standard_limits: AssimilationLimitsChloroplast) -> None:
    """Check carboxylation_rate_at_in_vivo_enzyme_concentration_as_minimum()."""
    # First generate k'c to feed into the actual equation of interest.
    kprimec = turnover_number_at_carboxylation_site(standard_limits)

    result = carboxylation_rate_at_in_vivo_enzyme_concentration_as_minimum(kprimec=kprimec, c=standard_limits)

    assert result.to(MICROMOLE_CHLOROPHYLL_FLUX).magnitude == pytest.approx(50.9, abs=0.01)
    assert result.check(MICROMOLE_CHLOROPHYLL_FLUX)


def test_eq15(standard_limits: AssimilationLimitsChloroplast) -> None:
    """Check carboxylation_rate_at_in_vivo_enzyme_concentration_as_minimum_at_saturating_pco2()."""
    result = carboxylation_rate_at_in_vivo_enzyme_concentration_as_minimum_at_saturating_pco2(standard_limits)

    assert result.to(MICROMOLE_CHLOROPHYLL_FLUX).magnitude == pytest.approx(217.5, abs=0.01)
    assert result.check(MICROMOLE_CHLOROPHYLL_FLUX)

    # If we change the value of Rt to be significantly lower, this should then select kc * Rt instead of kc * Et:
    low_rubp = dataclasses.replace(standard_limits, Rt=Q_(10, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL))
    result_low_rubp = carboxylation_rate_at_in_vivo_enzyme_concentration_as_minimum_at_saturating_pco2(low_rubp)

    assert result_low_rubp.to(MICROMOLE_CHLOROPHYLL_FLUX).magnitude < result.to(MICROMOLE_CHLOROPHYLL_FLUX).magnitude
