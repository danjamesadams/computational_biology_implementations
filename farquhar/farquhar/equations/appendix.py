from numpy import minimum
from pint import Quantity

from farquhar.units import ELECTRON_FLUX_AREA, MICROMOLE_PER_GRAM_OF_CHLOROPHYLL, MILLILITRE, Q_, ureg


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

    J = minimum(negative, positive)

    return J


# Equation A3
def relationship_between_carboxylase_rate_and_RuBP_concentration(
        *, kprimec: Quantity, Et: Quantity, Kprimer: Quantity, Rt: Quantity
) -> Quantity:
    """Equation A3, Farquhar et al. (1980)"""
    # Paper solution to A3
    # vc/wc = (Et + Kprimer + Rt - ((((Et + Kprimer + Rt) ** 2) - (4 * Rt * Et)) ** 0.5)) / (2 * Et)

    # Equation (for reference):
    # (vc/wc)^2 - (vc/wc)(1 + (Rt + K'r)/Et) + Rt/Et = 0

    # Bit of a pig to find: p84 equates Wc and wc by showing that, at the leaf-level, Vcmax = ρ * kc * Et. Therefore,
    #  dividing out rho and using equation 13 (p80), wc = k'c * Et
    wc = kprimec * Et  # Chloroplast-level saturated RuBP rate (checked in test_appendix_equations.py)

    # p89 gives the conversion for K'r to μmol/g Chl
    if Kprimer.check("[substance] / [length] ** 3"):
        STROMAL_VOLUME = Q_(25, MILLILITRE / ureg.gram_chlorophyll)   # Paper takes this from Jensen and Bahr (1977)
        Kprimer = (Kprimer * STROMAL_VOLUME).to(MICROMOLE_PER_GRAM_OF_CHLOROPHYLL)

    a = 1  # Coefficient on the squared component (unused but here for completeness)
    b = -(1 + ((Rt + Kprimer) / Et))  # Coefficient on the component to the first
    c = Rt / Et  # The constant

    discriminant = b ** 2 - 4 * c   # a = 1, so we can simplify
    sqrt_discriminant = discriminant ** 0.5

    # Again as a = 1 we can simplify the denominator
    ratio = (-b - sqrt_discriminant) / 2  # Negative gives smaller root as -b = 1 + (Rt + K'r)/Et > 0

    vc = ratio * wc

    return vc
