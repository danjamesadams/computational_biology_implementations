from numpy import minimum
from pint import Quantity

from farquhar.parameters import AssimilationLimitsLeaf


# Equation 1
def net_assimilation_rate(*, Vc: Quantity, Vo: Quantity, Rd: Quantity) -> Quantity:
    """Equation 1, Farquhar et al. (1980)"""
    return Vc - 0.5 * Vo - Rd


# Equation 2
def carboxylation_velocity(k: AssimilationLimitsLeaf) -> Quantity:
    """Equation 2, Farquhar et al. (1980)"""
    Vc = (
            k.Vcmax *
            (k.C / (k.C + (k.Kc * (1 + k.O / k.Ko)))) *
            (k.R / (k.R + k.Kprimer))
    )

    return Vc


# Equation 3
def oxygenation_velocity(k: AssimilationLimitsLeaf) -> Quantity:
    """Equation 3, Farquhar et al. (1980)"""
    Vo = (
            k.Vomax *
            (k.O / (k.O + (k.Ko * (1 + k.C / k.Kc)))) *
            (k.R / (k.R + k.Kprimer))
    )

    return Vo


# Equation 4
def oxygenation_to_carboxylation_ratio(k: AssimilationLimitsLeaf) -> Quantity:
    """Equation 4, Farquhar et al. (1980)"""
    phi = oxygenation_velocity(k) / carboxylation_velocity(k)

    return phi


# Equation 5
def rate_of_PGA_production(k: AssimilationLimitsLeaf) -> Quantity:
    """Equation 5, Farquhar et al. (1980)"""
    return (2 * carboxylation_velocity(k)) + (1.5 * oxygenation_velocity(k))


# Equation 6
def rate_of_NADPH_consumption(k: AssimilationLimitsLeaf) -> Quantity:
    """Equation 6, Farquhar et al. (1980)"""
    return (2 + (2 * oxygenation_to_carboxylation_ratio(k))) * carboxylation_velocity(k)


# Equation 7
def rate_of_ATP_consumption(k: AssimilationLimitsLeaf) -> Quantity:
    """Equation 7, Farquhar et al. (1980)"""
    return (3 + (3.5 * oxygenation_to_carboxylation_ratio(k))) * carboxylation_velocity(k)


# Equation 8
def potential_rate_of_electron_transport(*, f: Quantity, I: Quantity) -> Quantity:
    """Equation 8, Farquhar et al. (1980)"""
    J = 0.5 * (1 - f) * I

    return J


# Equation 9
def carboxylation_velocity_at_RuBP_saturation(k: AssimilationLimitsLeaf) -> Quantity:
    """Equation 9, Farquhar et al. (1980)"""
    Wc = k.Vcmax * (k.C / (k.C + (k.Kc * (1 + k.O / k.Ko))))

    return Wc


# Equation 10
def maximum_carboxylation_rate_by_electron_transport(*, f: Quantity, I: Quantity, k: AssimilationLimitsLeaf) -> Quantity:
    """Equation 10, Farquhar et al. (1980)"""
    J = potential_rate_of_electron_transport(f=f, I=I)
    # Denominator is equivalent to original form in the paper: '2 * (2 + (2 * oxygenation_to_carboxylation_ratio(k)))'
    Jprime = J / (4 + (4 * oxygenation_to_carboxylation_ratio(k)))

    return Jprime


# Equation 11
def carboxylation_rate_as_min_of_RuBP_or_ETC(*, Wc: Quantity, Jprime: Quantity) -> Quantity:
    """Equation 11, Farquhar et al. (1980)"""
    Vc = minimum(Wc.magnitude, Jprime.magnitude)

    return Vc
