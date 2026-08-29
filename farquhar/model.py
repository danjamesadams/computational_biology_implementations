from farquhar.equations import carboxylation_velocity, net_assimilation_rate, oxygenation_velocity
from farquhar.parameters import AssimilationRates, Conditions, EnzymeParameters


# Probably better to have this as a class later, but a function works while we have few equations
def run_model(assimilation: AssimilationRates, conditions: Conditions, enzyme: EnzymeParameters) -> float:
    """Model that ties together the equations in Farquhar (1980) to determine photosynthetic CO2 assimilation."""
    Vc: float = carboxylation_velocity(conditions=conditions, enzyme=enzyme)
    Vo: float = oxygenation_velocity(conditions=conditions, enzyme=enzyme)

    phi: float = Vo/Vc  # Parameter when this is made into a class

    # Kind of gross, but we need to do this while we do not have all the variables
    assimilation_rates = AssimilationRates(
        Vc=Vc,
        Vo=Vo,
        Rd=assimilation.Rd,
    )

    return net_assimilation_rate(assimilation_rates)
