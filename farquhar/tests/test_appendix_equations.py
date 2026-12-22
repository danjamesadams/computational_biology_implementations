import dataclasses

import pytest

from farquhar.equations.appendix import *
from farquhar.equations.leaf import carboxylation_velocity_at_RuBP_saturation
from farquhar.parameters import AssimilationLimitsLeaf
from farquhar.units import *


@pytest.mark.parametrize(
    "Z, expected_J",
    [(0, 210), (10, 200), (20, 190), (50, 170)],
)
def test_eqA2(*, Z: int, expected_J: float) -> None:
    """Check irradiance_dependence_of_potential_electron_transport() with the four values of Z shown in Figure 11."""
    result = irradiance_dependence_of_potential_electron_transport(
        f=Q_(0.23, DIMENSIONLESS),
        I=Q_(1000, MICROMOLE_PHOTON_FLUX),
        Jmax=Q_(210, ELECTRON_FLUX_AREA),
        Z=Q_(Z, ELECTRON_FLUX_AREA),
    )

    assert result.to(ELECTRON_FLUX_AREA).magnitude == pytest.approx(expected_J, abs=1)
    assert result.check(ELECTRON_FLUX_AREA)


# Before we can test A3, we need to also test that equation 9 divided by ρ is the same as k'c * Et
def test_wc_matches_leaf_level_eq9_divided_by_rho() -> None:
    """
    Check that wc = Wc / ρ (p84): chloroplast-level saturated rate is Equation 9 on an area basis divided by chlorophyll
    density.

    Could actually do a tighter test where e.g. Vcmax = rho * Et * kc, then calculate k'c using Equation 13, but this is
    overkill considering the maths checks out.
    """
    # Values taken from the table on p88-89
    standard_limits = AssimilationLimitsLeaf(
        Vcmax=Q_(98, MICROMOLE_FLUX),
        Vomax=None,
        C=Q_(230, MICROBAR),
        O=Q_(210, MILLIBAR),
        Kc=Q_(460, MICROBAR),
        Ko=Q_(330, MILLIBAR),
        R=None,
        Kprimer=None,
        f=None,
        I=None,
    )

    kprimec = Q_(0.585, PER_SECOND)
    Et = Q_(87, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL)

    # Superficial density of chlorophyll
    rho = Q_(0.45, GRAMS_PER_SQUARED_METRE)

    # Compute Wc using the quantities above
    Wc = carboxylation_velocity_at_RuBP_saturation(k=standard_limits)

    # Divide Wc by rho to get the chloroplast-level RuBP-saturated rate of carboxylation
    expected = (Wc / rho).to(MICROMOLE_PER_GRAM_OF_CHLOROPHYLL / SECOND)

    # Check that the algebraic substitution matches up
    actual = kprimec * Et

    assert actual.to(expected.units).magnitude == pytest.approx(expected.magnitude, rel=1E-2)


def test_conversion_of_Kprimer_to_micromoles_per_gram_chlorophyll():
    """Check the unit conversion on p89 (as this is used in equation A3)."""
    # Standard Michaelis constant for K'r used throughout the paper
    Kprimer = Q_(20, MICROMOLAR)

    # Superficial density of chlorophyll, provided on p89
    STROMAL_VOLUME = Q_(25, MILLILITRE / ureg.gram_chlorophyll)  # Paper takes this from Jensen and Bahr (1977)
    result = (Kprimer * STROMAL_VOLUME).to(MICROMOLE_PER_GRAM_OF_CHLOROPHYLL)

    expected = Q_(0.5, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL)

    assert result == expected


# Tests no RuBP (ergo no carboxylation), a medium amount, then a nearly saturated amount (where Rt decouples from vc)
@pytest.mark.parametrize("Rt, expected_vc", [(0, 0), (87, 47.2), (300, 50.8)])
def test_eqA3(Rt, expected_vc) -> None:
    """Check relationship_between_carboxylase_rate_and_RuBP_concentration()."""
    result = relationship_between_carboxylase_rate_and_RuBP_concentration(
        kprimec=Q_(0.585, PER_SECOND),  # Value p89 table
        Et=Q_(87, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
        Kprimer=Q_(20, MICROMOLAR),
        Rt=Q_(Rt, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
    )

    assert result.to(MICROMOLE_CHLOROPHYLL_FLUX).magnitude == pytest.approx(expected_vc, rel=1E-2)
    assert result.check(MICROMOLE_CHLOROPHYLL_FLUX)


def test_eqA3_accepts_Kprimer_in_either_unit() -> None:
    """Check that K'r passed in as either acceptable format gives the same result."""
    common = dict(
        kprimec=Q_(0.585, PER_SECOND),
        Et=Q_(87, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
        Rt=Q_(87, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL),
    )

    from_concentration = {**common, "Kprimer": Q_(20, MICROMOLAR)}
    from_per_chlorophyll = {**common, "Kprimer": Q_(0.5, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL)}

    result_chlorophyll = relationship_between_carboxylase_rate_and_RuBP_concentration(**from_per_chlorophyll)
    result_concentration = relationship_between_carboxylase_rate_and_RuBP_concentration(**from_concentration)

    assert result_chlorophyll.to(MICROMOLE_CHLOROPHYLL_FLUX).magnitude == pytest.approx(
        result_concentration.to(MICROMOLE_CHLOROPHYLL_FLUX).magnitude
    )
