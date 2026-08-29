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
