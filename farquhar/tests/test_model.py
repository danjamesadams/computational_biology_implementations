import pytest
from pint import DimensionalityError

from farquhar.model import run_model
from farquhar.parameters import *
from farquhar.units import *


# This is quite messy at the moment but will be cleaned up as we go along
def test_net_co2_assimilation_model_with_arbitrary_values() -> None:
    """Check that the model returns appropriate results and units."""
    assimilation = AssimilationRates(
        Vc=0,  # We compute this in equation 2
        Vo=0,  # We compute this in equation 3
        Rd=Q_(1, MICROMOLE_FLUX)
    )

    conditions = Conditions(
        C=Q_(6.5, MICROBAR),
        O=Q_(4, MILLIBAR),
        R=Q_(2, DIMENSIONLESS),
    )

    enzyme = EnzymeParameters(
        Kc=Q_(3, MICROBAR),
        Ko=Q_(5, MILLIBAR),
        Kprimer=Q_(1.25, DIMENSIONLESS),
        Vcmax=Q_(7, MICROMOLE_FLUX),
        Vomax=Q_(7, MICROMOLE_FLUX),
    )

    result = run_model(
        assimilation=assimilation,
        conditions=conditions,
        enzyme=enzyme,
    )

    print(dir(result))

    assert result.magnitude == pytest.approx(0.919, 0.01)
    assert result != Q_(10, MICROMOLE_FLUX)
    assert result.check(f"{MICROMOLE} / {METER} ** 2 / {SECOND}")


def test_incompatible_units_in_model_raise_error() -> None:
    """Check that confounding units will cause Pint to raise an exception."""
    assimilation = AssimilationRates(
        Vc=0,  # We compute this in equation 2
        Vo=0,  # We compute this in equation 3
        Rd=Q_(5, MICROMOLE_FLUX)
    )

    conditions = Conditions(
        C=Q_(2, MICROBAR),
        O=Q_(5, JOULE),
        R=Q_(7, DIMENSIONLESS),
    )

    enzyme = EnzymeParameters(
        Kc=Q_(3, MICROBAR),
        Ko=Q_(6, MILLIBAR),
        Kprimer=Q_(4, DIMENSIONLESS),
        Vcmax=Q_(10, MICROMOLE_FLUX),
        Vomax=Q_(12, MICROMOLE_FLUX),
    )

    with pytest.raises(DimensionalityError):
        run_model(assimilation=assimilation, conditions=conditions, enzyme=enzyme)


if __name__ == '__main__':
    pytest.main([__file__])
