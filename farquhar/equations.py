from dataclasses import dataclass
from math import isclose

from pint import Quantity

from farquhar.parameters import AssimilationLimits, AssimilationLimitsChloroplast


# Equation 1
def net_assimilation_rate(*, Vc: Quantity, Vo: Quantity, Rd: Quantity) -> Quantity:
    """Equation 1, Farquhar et al. (1980)"""
    return Vc - 0.5 * Vo - Rd


# Equation 2
def carboxylation_velocity(k: AssimilationLimits) -> Quantity:
    """Equation 2, Farquhar et al. (1980)"""
    Vc = (
            k.Vcmax *
            (k.C / (k.C + (k.Kc * (1 + k.O / k.Ko)))) *
            (k.R / (k.R + k.Kprimer))
    )

    return Vc


# Equation 3
def oxygenation_velocity(k: AssimilationLimits) -> Quantity:
    """Equation 3, Farquhar et al. (1980)"""
    Vo = (
            k.Vomax *
            (k.O / (k.O + (k.Ko * (1 + k.C / k.Kc)))) *
            (k.R / (k.R + k.Kprimer))
    )

    return Vo


# Equation 4
def oxygenation_to_carboxylation_ratio(k: AssimilationLimits) -> Quantity:
    """Equation 4, Farquhar et al. (1980)"""
    phi = oxygenation_velocity(k) / carboxylation_velocity(k)

    return phi


# Equation 5
def rate_of_pga_production(k: AssimilationLimits) -> Quantity:
    """Equation 5, Farquhar et al. (1980)"""
    return (2 * carboxylation_velocity(k)) + (1.5 * oxygenation_velocity(k))


# Equation 6
def rate_of_nadph_consumption(k: AssimilationLimits) -> Quantity:
    """Equation 6, Farquhar et al. (1980)"""
    return (2 + (2 * oxygenation_to_carboxylation_ratio(k))) * carboxylation_velocity(k)


# Equation 7
def rate_of_atp_consumption(k: AssimilationLimits) -> Quantity:
    """Equation 7, Farquhar et al. (1980)"""
    return (3 + (3.5 * oxygenation_to_carboxylation_ratio(k))) * carboxylation_velocity(k)


# Equation 8
def potential_rate_of_electron_transport(*, f: Quantity, I: Quantity) -> Quantity:
    """Equation 8, Farquhar et al. (1980)"""
    J = 0.5 * (1 - f) * I

    return J


# Equation 9
def carboxylation_velocity_at_rubp_saturation(k: AssimilationLimits) -> Quantity:
    """Equation 9, Farquhar et al. (1980)"""
    Wc = k.Vcmax * (k.C / (k.C + (k.Kc * (1 + k.O / k.Ko))))

    return Wc


# Equation 10
def maximum_carboxylation_rate_by_electron_transport(*, f: Quantity, I: Quantity, k: AssimilationLimits) -> Quantity:
    """Equation 10, Farquhar et al. (1980)"""
    J = potential_rate_of_electron_transport(f=f, I=I)
    # Denominator is equivalent to original form in the paper: '2 * (2 + (2 * oxygenation_to_carboxylation_ratio(k)))'
    Jprime = J / (4 + (4 * oxygenation_to_carboxylation_ratio(k)))

    return Jprime


# Equation 11
def carboxylation_rate_as_min_of_rubp_or_etc(*, Wc: Quantity, Jprime: Quantity) -> Quantity:
    """Equation 11, Farquhar et al. (1980)"""
    Vc = min(Wc.magnitude, Jprime.magnitude)

    return Vc


# Equation 12
def chloroplast_carboxylation_rate_at_in_vivo_enzyme_concentration(*, kprimec: Quantity, Rt: Quantity) -> Quantity:
    """Equation 12, Farquhar et al. (1980)"""
    vc = kprimec * Rt

    return vc


# Equation 13
def chloroplast_turnover_number_at_carboxylation_site(c: AssimilationLimitsChloroplast) -> Quantity:
    """Equation 13, Farquhar et al. (1980)"""
    kprimec = (c.kc * c.C) / (c.C + (c.Kc * (1 + c.O/c.Ko)))

    return kprimec


# Equation 14
def chloroplast_carboxylation_rate_at_in_vivo_enzyme_concentration_as_minimum(
        *, kprimec: Quantity, c: AssimilationLimitsChloroplast
) -> Quantity:
    """Equation 14, Farquhar et al. (1980)"""
    vc = min(kprimec * c.Rt, kprimec * c.Et)

    return vc


# TODO: This is just a specialised version of equation 14 - could refactor
# Equation 15
def chloroplast_carboxylation_rate_at_in_vivo_enzyme_concentration_as_minimum_at_saturating_pco2(
        c: AssimilationLimitsChloroplast
) -> Quantity:
    """Equation 15, Farquhar et al. (1980)"""
    vcmax = min(c.kc * c.Rt, c.kc * c.Et)

    return vcmax


# Equation 16
@dataclass(frozen=True)
class ChloroplastTurnoverRatioValues:
    """The four variables used in equation 16, grouped together to return consistently."""
    Vomax: Quantity
    Vcmax: Quantity
    ko: Quantity
    kc: Quantity


def chloroplast_turnover_ratio(
        *,
        Vomax: Quantity | None = None,
        Vcmax: Quantity | None = None,
        ko: Quantity | None = None,
        kc: Quantity | None = None
) -> ChloroplastTurnoverRatioValues:
    """
    Equation 16, Farquhar et al. (1980)

    This equation is different from the rest so far in that it is proving an identity rather than producing an output
    from various inputs. I've decided to implement it so that, given three of the values, it computes the fourth OR
    given all four of the values, it validates the equation.
    """
    input_values = {"Vomax": Vomax, "Vcmax": Vcmax, "ko": ko, "kc": kc}
    missing_values = [name for name, value in input_values.items() if value is None]

    # Too many unknown variables
    if len(missing_values) > 1:
        raise ValueError(f"At least three values must be provided. Missing values supplied were: {missing_values}")


    # All four variables provided, so validate equation
    if not missing_values:

        left_fraction = Vomax / Vcmax
        right_fraction = ko / kc

        if not isclose(left_fraction, right_fraction, rel_tol=1E-3):
            raise ValueError(f"Equation not true: {Vomax}/{Vcmax} ({left_fraction}) != ({right_fraction}) {ko}/{kc}")

        # Provided the equations are approximately equal, return the values as they are without raising an exception
        return ChloroplastTurnoverRatioValues(Vomax=Vomax, Vcmax=Vcmax, ko=ko, kc=kc)

    # If here, only one missing value left: solve algebraically
    if missing_values[0] == "Vomax":
        Vomax = Vcmax * (ko / kc)
    elif missing_values[0] == "Vcmax":
        Vcmax = Vomax * (kc / ko)
    elif missing_values[0] == "ko":
        ko = kc * (Vomax / Vcmax)
    else:  # kc is the only one left
        kc = ko * (Vcmax / Vomax)

    return ChloroplastTurnoverRatioValues(Vomax=Vomax, Vcmax=Vcmax, ko=ko, kc=kc)


# Equation 17
def chloroplast_oxygenation_to_carboxylation_ratio(c: AssimilationLimitsChloroplast) -> Quantity:
    """Equation 17, Farquhar et al. (1980)"""
    phi = (c.ko / c.kc) * ((c.O / c.Ko) / (c.C / c.Kc))

    return phi


# Equation 18
def chloroplast_oxygenation_velocity(*, phi: Quantity, vc: Quantity) -> Quantity:
    """Equation 18, Farquhar et al. (1980)"""
    vo = phi * vc

    return vo


# Equation 19
def phosphoglycerate_pool(*, Rt: Quantity, Rp: Quantity) -> Quantity:
    """Equation 19, Farquhar et al. (1980)"""
    pga = 2 * (Rp - Rt)  # Refactored to avoid unnecessary computation

    return pga


# Equation 20
def pyridine_nucleotide_pool(*, NADPH: Quantity | None = None, NADP: Quantity | None = None, Nt: Quantity) -> dict:
    """
    Equation 20, Farquhar et al. (1980)

    This equation is not used at all by the final model, but I will implement it in a similar way as for equation 16.
    """
    if NADPH is None and NADP is None:
        raise ValueError("At least one of NADPH or NADP+ is required as an input.")

    # When both are provided, verify the equation and return the values
    if NADPH is not None and NADP is not None:
        total = NADP + NADPH
        if not isclose(total.magnitude, Nt.magnitude, rel_tol=1E-3):
            raise ValueError(f"Equation not true: {NADPH} + {NADP} ({total}) != {Nt}")

        return {
            "NADPH": NADPH,
            "NADP": NADP,
            "Nt": Nt,
        }

    # Final case is when only one is provided - work out which and return
    if NADPH is None:
        return {
            "NADPH": Nt - NADP,
            "NADP": NADP,
            "Nt": Nt,
        }

    return {
            "NADPH": NADPH,
            "NADP": Nt - NADPH,
            "Nt": Nt,
        }


# Equation 21
# Note: if needed in final model, we can retrieve Nt or NADP from equation 20
def chloroplast_rate_of_nadph_production(*, j: Quantity, NADP: Quantity, Nt: Quantity) -> Quantity:
    """Equation 21, Farquhar et al. (1980)"""
    NADPH_production_rate = 0.5 * j * (NADP / Nt)

    return NADPH_production_rate


# Equation 22
def chloroplast_rate_of_nadph_consumption(*, phi: Quantity, vc: Quantity) -> Quantity:
    """Equation 22, Farquhar et al. (1980)"""
    NADPH_consumption_rate = (2 * (1 + phi)) * vc

    return NADPH_consumption_rate
