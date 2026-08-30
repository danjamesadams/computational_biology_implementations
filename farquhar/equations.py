from farquhar.parameters import AssimilationRates, Conditions, EnzymeParameters


# Equation 1
def net_assimilation_rate(rates: AssimilationRates) -> float:
    """Equation 1, Farquhar et al. (1980)"""
    return rates.Vc - 0.5 * rates.Vo - rates.Rd


# Equation 2
def carboxylation_velocity(conditions: Conditions, enzyme: EnzymeParameters) -> float:
    """Equation 2, Farquhar et al. (1980)"""
    return (
            enzyme.Vcmax *
            (conditions.C / (conditions.C + (enzyme.Kc * (1 + conditions.O / enzyme.Ko)))) *
            (conditions.R / (conditions.R + enzyme.Kprimer))  # Could pull this out for eqs 2 and 3 if useful?
    )


# Equation 3
def oxygenation_velocity(conditions: Conditions, enzyme: EnzymeParameters) -> float:
    """Equation 3, Farquhar et al. (1980)"""
    return (
            enzyme.Vomax *
            (conditions.O / (conditions.O + (enzyme.Ko * (1 + conditions.C / enzyme.Kc)))) *
            (conditions.R / (conditions.R + enzyme.Kprimer))
    )


# Equation 4
def oxygenation_to_carboxylation_ratio(conditions: Conditions, enzyme: EnzymeParameters) -> float:
    """Equation 3, Farquhar et al. (1980)"""
    return oxygenation_velocity(conditions, enzyme) / carboxylation_velocity(conditions, enzyme)


# Equation 5
def rate_of_pga_production(conditions: Conditions, enzyme: EnzymeParameters) -> float:
    """Equation 5, Farquhar et al. (1980)"""
    return (2 * carboxylation_velocity(conditions, enzyme)) + (1.5 * oxygenation_velocity(conditions, enzyme))


# Equation 6
def rate_of_napdh_consumption(conditions: Conditions, enzyme: EnzymeParameters) -> float:
    """Equation 6, Farquhar et al. (1980)"""
    return (2 + (2 * oxygenation_to_carboxylation_ratio(conditions, enzyme))) * carboxylation_velocity(conditions, enzyme)


# Equation 7
def rate_of_atp_consumption(conditions: Conditions, enzyme: EnzymeParameters) -> float:
    """Equation 7, Farquhar et al. (1980)"""
    return (3 + (3.5 * oxygenation_to_carboxylation_ratio(conditions, enzyme))) * carboxylation_velocity(conditions, enzyme)


# Equation 8
def potential_rate_of_electron_transport(conditions: Conditions) -> float:
    """Equation 8, Farquhar et al. (1980)"""
    return 0.5 * (1 - conditions.f) * conditions.I


# TODO: Refactor equation 2, 3 and 9 together
# Equation 9
def carboxylation_velocity_at_rubp_saturation(conditions: Conditions, enzyme: EnzymeParameters) -> float:
    """Equation 9, Farquhar et al. (1980)"""
    return (
            enzyme.Vcmax *
            (conditions.C / (conditions.C + (enzyme.Kc * (1 + conditions.O / enzyme.Ko))))
    )


# Equation 10
def maximum_carboxylation_velocity_by_etc(conditions: Conditions, enzyme: EnzymeParameters) -> float:
    """Equation 10, Farquhar et al. (1980)"""
    return (
        potential_rate_of_electron_transport(conditions) /
        4 + (4 * oxygenation_to_carboxylation_ratio(conditions, enzyme))
    )
# The original form of the denominator is '2 * (2 + (2 * oxygenation_to_carboxylation_ratio(conditions, enzyme)))'
def carboxylation_velocity_limited_by_etc2(conditions: Conditions, enzyme: EnzymeParameters) -> float:
    return (
        potential_rate_of_electron_transport(conditions) /
        4 + (4 * oxygenation_to_carboxylation_ratio(conditions, enzyme))
    )

# Equation 11
def carboxylation_velocity_as_min_of_rubp_or_etc_rates(conditions: Conditions, enzyme: EnzymeParameters) -> float:
    """Equation 11, Farquhar et al. (1980)"""
    return min(
        carboxylation_velocity_at_rubp_saturation(conditions, enzyme),
        carboxylation_velocity_limited_by_etc(conditions, enzyme)
    )
