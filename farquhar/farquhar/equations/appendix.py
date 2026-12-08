from pint import Quantity

from farquhar.units import ELECTRON_FLUX_AREA


# Equation A2
def irradiance_dependence_of_potential_electron_transport(
        *, f: Quantity, I: Quantity, Jmax: Quantity, Z: Quantity
) -> Quantity:
    """
    Equation A2, Farquhar et al. (1980)

    This equation takes the form of a quadratic and will thus return (at most) two possible solutions. Plugging it into
    the quadratic formula will allow us to solve for J. The paper explicitly states to take the smaller root to solve
    the equation.

    Setting Z=0 also returns the equation A1.
    """
    # 1:1 Stark-Einstein conversion from photon flux to quanta absorbed as electron-equivalent flux
    I_equivalent = I.to(ELECTRON_FLUX_AREA, "stark_einstein")

    # Equation (for reference):
    # J^2 - [0.5(1-f)I+J_max+Z]J + 0.5(1-f)IJ_max = 0

    a = 1  # Coefficient on the squared component (unused but here for completeness)
    b = -((0.5 * (1 - f) * I_equivalent) + Jmax + Z)  # Coefficient on the component to the first
    c = 0.5 * (1 - f) * I_equivalent * Jmax   # The constant

    discriminant = b ** 2 - 4 * c   # a = 1, so we can simplify
    sqrt_discriminant = discriminant ** 0.5

    # Again as a = 1 we can simplify the denominator
    negative = (-b - sqrt_discriminant) / 2
    positive = (-b + sqrt_discriminant) / 2

    J = min(negative, positive)

    return J


# Equation A3
def relationship_between_carboxylase_rate_and_RuBP_concentration() -> Quantity:
    """Equation A3, Farquhar et al. (1980)"""
    raise NotImplementedError
