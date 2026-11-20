from pint import Quantity

from farquhar.units import PHOTONS_PER_CARBOXYLATION, Q_


# Equation 37
def quantum_yield(*, phi: Quantity, f: Quantity) -> Quantity:
    """
    Equation 37, Farquhar et al. (1980): dA/dI as I -> 0.

    Initial slope of the relationship between assimilation rate (A) and irradiance (I). Eight photons are required per
    molecule of CO2 fixed, hence the units of 'photons per carboxylation'.
    """
    photons_per_carboxylation = Q_(8, PHOTONS_PER_CARBOXYLATION) * (1 + phi)
    return (1 - 0.5 * phi) * (1 - f) / photons_per_carboxylation


# Equation 38
def co2_compensation_point_no_dark_respiration(
        *, Kc: Quantity, O: Quantity, ko: Quantity, Ko: Quantity, kc: Quantity
) -> Quantity:
    """Equation 38, Farquhar et al. (1980)."""
    Gamma_prime = (Kc * O * ko) / (2 * Ko * kc)

    return Gamma_prime


# Equation 39
def co2_compensation_point(
        *, Gamma_prime: Quantity, Kc: Quantity, O: Quantity, Ko: Quantity, Rd: Quantity, Vcmax: Quantity
) -> Quantity:
    """Equation 39, Farquhar et al. (1980)."""
    # Comes up twice, so might as well compute it once
    Rd_over_Vcmax = Rd / Vcmax

    numerator = Gamma_prime + ((Kc * (1 + (O / Ko))) * Rd_over_Vcmax)
    denominator = 1 - Rd_over_Vcmax

    Gamma = numerator / denominator

    return Gamma


# Equation 40
def rate_of_assimilation_at_saturated_ribulose_bisphosphate(
        *, Vcmax: Quantity, C: Quantity, Gamma_prime: Quantity, Kc: Quantity, O: Quantity, Ko: Quantity, Rd: Quantity
) -> Quantity:
    """Equation 40, Farquhar et al. (1980)."""
    numerator = C - Gamma_prime
    denominator = C + (Kc * (1 + (O / Ko)))

    A = (Vcmax * (numerator / denominator)) - Rd

    return A


# Equation 41
def dependence_of_assimilation_rate_on_intercellular_CO2(
        Vcmax: Quantity, Gamma_prime: Quantity, Kc: Quantity, O: Quantity, Ko: Quantity, C: Quantity
) -> Quantity:
    """Equation 41, Farquhar et al. (1980)."""
    numerator = Gamma_prime + (Kc * (1 + (O / Ko)))
    denominator = (C + (Kc * (1 + (O / Ko)))) ** 2

    dependence = Vcmax * (numerator / denominator)

    return dependence


# Equation 42
def mesophyll_conductance(
        *, Vcmax: Quantity, Gamma_prime: Quantity, Kc: Quantity, O: Quantity, Ko: Quantity
) -> Quantity:
    """Equation 42, Farquhar et al. (1980)."""
    mesophyll_conductance_value = Vcmax / (Gamma_prime + (Kc * (1 + (O / Ko))))

    return mesophyll_conductance_value
