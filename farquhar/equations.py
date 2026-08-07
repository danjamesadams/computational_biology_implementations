from farquhar.parameters import AssimilationRates


# Equation 1
def net_assimilation_rate(rates: AssimilationRates):
    """Equation 1, Farquhar et al. (1980)"""
    return rates.Vc - 0.5 * rates.Vo - rates.Rd