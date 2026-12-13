from dataclasses import dataclass
from numpy import exp, isclose, minimum

from pint import Quantity

from farquhar.parameters import AssimilationLimitsChloroplast
from farquhar.units import ELECTRON_FLUX_PER_GRAM_CHLOROPHYLL, ELECTRONS_PER_CARBOXYLATION, KELVIN, Q_


# Equation 12
def carboxylation_rate(*, kprimec: Quantity, Rt: Quantity) -> Quantity:
    """Equation 12, Farquhar et al. (1980)"""
    vc = kprimec * Rt

    return vc


# Equation 13
def turnover_number_at_carboxylation_site(c: AssimilationLimitsChloroplast) -> Quantity:
    """Equation 13, Farquhar et al. (1980)"""
    kprimec = (c.kc * c.C) / (c.C + (c.Kc * (1 + c.O/c.Ko)))

    return kprimec


# Equation 14
def carboxylation_rate_as_minimum(*, kprimec: Quantity, c: AssimilationLimitsChloroplast) -> Quantity:
    """Equation 14, Farquhar et al. (1980)"""
    vc = minimum(kprimec * c.Rt, kprimec * c.Et)

    return vc


# Equation 15
def maximum_carboxylation_rate_at_saturating_pCO2(c: AssimilationLimitsChloroplast) -> Quantity:
    """Equation 15, Farquhar et al. (1980)"""
    vcmax = minimum(c.kc * c.Rt, c.kc * c.Et)

    return vcmax


# Equation 16
@dataclass(frozen=True)
class TurnoverRatioValues:
    """The four variables used in equation 16, grouped together to return consistently."""
    Vomax: Quantity
    Vcmax: Quantity
    ko: Quantity
    kc: Quantity


def turnover_ratio(
        *,
        Vomax: Quantity | None = None,
        Vcmax: Quantity | None = None,
        ko: Quantity | None = None,
        kc: Quantity | None = None
) -> TurnoverRatioValues:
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

        if not isclose(left_fraction, right_fraction, rtol=1E-3):
            raise ValueError(f"Equation not true: {Vomax}/{Vcmax} ({left_fraction}) != ({right_fraction}) {ko}/{kc}")

        # Provided the equations are approximately equal, return the values as they are without raising an exception
        return TurnoverRatioValues(Vomax=Vomax, Vcmax=Vcmax, ko=ko, kc=kc)

    # If here, only one missing value left: solve algebraically
    if missing_values[0] == "Vomax":
        Vomax = Vcmax * (ko / kc)
    elif missing_values[0] == "Vcmax":
        Vcmax = Vomax * (kc / ko)
    elif missing_values[0] == "ko":
        ko = kc * (Vomax / Vcmax)
    else:  # kc is the only one left
        kc = ko * (Vcmax / Vomax)

    return TurnoverRatioValues(Vomax=Vomax, Vcmax=Vcmax, ko=ko, kc=kc)


# Equation 17
def oxygenation_to_carboxylation_ratio(c: AssimilationLimitsChloroplast) -> Quantity:
    """Equation 17, Farquhar et al. (1980)"""
    phi = (c.ko / c.kc) * ((c.O / c.Ko) / (c.C / c.Kc))

    return phi


# Equation 18
def oxygenation_velocity(*, phi: Quantity, vc: Quantity) -> Quantity:
    """Equation 18, Farquhar et al. (1980)"""
    vo = phi * vc

    return vo


# Equation 19
def PGA_pool(*, Rt: Quantity, Rp: Quantity) -> Quantity:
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
        if not isclose(total.magnitude, Nt.magnitude, rtol=1E-3):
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
# Note: if needed in final model, we can retrieve Nt or NADP+ from equation 20
def rate_of_NADPH_production(*, j: Quantity, NADP: Quantity, Nt: Quantity) -> Quantity:
    """Equation 21, Farquhar et al. (1980)"""
    NADPH_production_rate = 0.5 * j * (NADP / Nt)

    return NADPH_production_rate


# Equation 22
def rate_of_NADPH_consumption(*, phi: Quantity, vc: Quantity) -> Quantity:
    """Equation 22, Farquhar et al. (1980)"""
    NADPH_consumption_rate = (2 * (1 + phi)) * vc

    return NADPH_consumption_rate


# Equation 23
def pyridine_nucleotide_equilibrium_identity(
        *, NADPH: Quantity, Nt: Quantity, phi: Quantity, vc: Quantity, j: Quantity
) -> bool:
    """Equation 23, Farquhar et al. (1980)"""
    left_fraction = NADPH / Nt

    # Implicit in the paper is that the coefficient of 4 is actually a stoichiometric constant of four electron-
    #  equivalents required per CO2 carboxylated, as opposed to the dimensionless numbers that appear on page. This
    #  will have also been the case with the leaf equations, but it works out there due to the other input units.
    electron_demand_per_carboxylation = Q_(4, ELECTRONS_PER_CARBOXYLATION) * (1 + phi)
    right_fraction = 1 - ((electron_demand_per_carboxylation * vc) / j)

    # Worth noting here that there are many ways we can balance this - as j tends to infinity (light becomes no issue),
    #  the right-hand side of the equation will approach 1, (Nt is almost all NADPH and no NADP+). However, it is
    #  interesting that if j is sufficiently small that the rest of the right-hand side is >1, then we are left with a
    #  negative number, which does not make any sense.

    if not isclose(left_fraction.magnitude, right_fraction.magnitude, rtol=1E-3):
        raise ValueError(f"{NADPH}/{Nt} ({left_fraction}) != ({right_fraction}) 1 - (4 + 4({phi}))({vc}/{j})")

    return True


# Equation 24
def rate_of_PGA_production(*, phi: Quantity, vc: Quantity) -> Quantity:
    """Equation 24, Farquhar et al. (1980)"""
    PGA_production_rate = (2 + (1.5 * phi)) * vc

    return PGA_production_rate


# Equation 25
def rate_of_PGA_reduction(*, PGA: Quantity, Rp: Quantity, NADPH: Quantity, Nt: Quantity, m: Quantity) -> Quantity:
    """Equation 25, Farquhar et al. (1980)"""
    PGA_reduction_rate = (PGA / (2 * Rp)) * (NADPH / Nt) * m

    return PGA_reduction_rate


# Equation 26
def PGA_equilibrium_identity(
        *, phi: Quantity, vc: Quantity, Rt: Quantity, Rp: Quantity, NADPH: Quantity, Nt: Quantity, m: Quantity
) -> bool:
    """Equation 26, Farquhar et al. (1980)"""
    left_fraction = rate_of_PGA_production(phi=phi, vc=vc)
    right_fraction = (1 - (Rt / Rp)) * (NADPH / Nt) * m

    if not isclose(left_fraction.magnitude, right_fraction.magnitude, rtol=1E-3):
        raise ValueError(
            f"(2 + 1.5({phi}))({vc}) ({left_fraction}) != ({right_fraction}) (1 - {Rt}/{Rp})({NADPH}/{Nt})({m})"
        )

    return True


# Equation 28
def maximum_carboxylation_rate(*, j: Quantity, phi: Quantity) -> Quantity:
    """Equation 28, Farquhar et al. (1980)"""
    electrons_per_carboxylation = Q_(4, ELECTRONS_PER_CARBOXYLATION) * (1 + phi)
    jprime = j / electrons_per_carboxylation

    return jprime


# Equation 29
def maximum_allowed_rate_of_PGA_reduction(*, m: Quantity, phi: Quantity) -> Quantity:
    """Equation 29, Farquhar et al. (1980)"""
    mprime = m / (2 + (1.5 * phi))


    return mprime


# Equation 27
def total_RuBP_concentration(*, Rp: Quantity, vc: Quantity, jprime: Quantity, mprime: Quantity) -> Quantity:
    """Equation 27, Farquhar et al. (1980)"""
    Rt = (1 - ((vc / (1 - vc / jprime)) * (1 / mprime))) * Rp

    return Rt


# Equation 31
def carboxylation_rate_if_acceptors_were_only_limitation(*, kprimec: Quantity, Rp: Quantity) -> Quantity:
    """Equation 31, Farquhar et al. (1980)"""
    p = kprimec * Rp

    return p


# Equations 30, 32 and 33
def carboxylation_rate_from_RuBP_pool_balance(*, jprime: Quantity, mprime: Quantity, p: Quantity) -> Quantity:
    """
    Equations 30, 32 and 33, Farquhar et al. (1980)

    This equation takes the form of a quadratic and will thus return (at most) two possible solutions. Plugging it into
    the quadratic formula will allow us to solve for vc, though that means this function is the only one (so far) to
    differ meaningfully from the equation denoted in the paper.

    This function integrates the three equations into a single one that takes in the input values and returns the
    solution as the minimum of the two solutions.
    """
    # Equation (for reference):
    # (v_c)^2 - (j' + p + (j'p / m'))v_c + j'p = 0

    a = 1  # Coefficient on the squared component (unused but here for completeness)
    b = -(jprime + p + jprime * (p / mprime))  # Coefficient on the component to the first
    c = jprime * p  # The constant

    discriminant = b ** 2 - 4 * c   # a = 1, so we can simplify
    sqrt_discriminant = discriminant ** 0.5

    # Again as a = 1 we can simplify the denominator
    negative = (-b - sqrt_discriminant) / 2
    positive = (-b + sqrt_discriminant) / 2

    vc = minimum(negative, positive)

    return vc


# Equation 34
def carboxylation_rate_at_perfect_coupling(*, jprime: Quantity, p: Quantity) -> Quantity:
    """
    Equation 34, Farquhar et al. (1980)

    As a simplified version of the function for equations 30, 32 and 33, this equation once again takes the form of a
    quadratic and will thus return (at most) two possible solutions. Plugging it into the quadratic formula will allow
    us to solve for vc, though that means this function is the second to differ meaningfully from the equation denoted
    in the paper.
    """
    # Equation provided for reference: (v_c - j')(v_c - p) = 0
    # Expands to: v_c^2 -v_c(j' + p) - j'p = 0

    a = 1  # Coefficient on the squared component (unused but here for completeness)
    b = -(jprime + p)  # Coefficient on the component to the first
    c = jprime * p  # The constant

    discriminant = b ** 2 - 4 * c   # a = 1, so we can simplify
    sqrt_discriminant = discriminant ** 0.5

    # Again as a = 1 we can simplify the denominator
    negative = (-b - sqrt_discriminant) / 2
    positive = (-b + sqrt_discriminant) / 2

    vc = minimum(negative, positive)

    return vc


# Equation 35
def arrhenius(*, parameter: Quantity, E: Quantity, Ru: Quantity, T: Quantity) -> Quantity:
    """Equation 35, Farquhar et al. (1980)"""
    REFERENCE_TEMPERATURE = Q_(298, KELVIN)

    return parameter * exp((((T - REFERENCE_TEMPERATURE) * E)/(REFERENCE_TEMPERATURE * Ru * T)))


# Equation 36
def light_saturated_potential_rate_of_electron_transport(
        *, E: Quantity, Ru: Quantity, T: Quantity, S: Quantity, H: Quantity
) -> Quantity:
    """Equation 36, Farquhar et al. (1980)"""
    numerator = arrhenius(parameter=Q_(483, ELECTRON_FLUX_PER_GRAM_CHLOROPHYLL), E=E, Ru=Ru, T=T)
    denominator = 1 + exp(((S * T) - H) / (Ru * T))

    # Obviously programmatically redundant to do it like this, but it keeps the variables clear
    jmax = numerator / denominator

    return jmax
