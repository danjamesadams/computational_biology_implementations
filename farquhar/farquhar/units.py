"""
This module implements the units found in pages 88-89 of the Farquhar et al. (1980). It acts as a consistency check that
ensures any mistakes caused by confounding units will be caught. Units have been grouped by category and alphabetised
for human readability - they do not appear in the order in which they are presented in the paper.
"""
from pint import Context, UnitRegistry


# Helper variables
ureg = UnitRegistry()
Q_ = ureg.Quantity  # For use in parameters.py

# Fundamental units
DIMENSIONLESS = ureg.dimensionless  # Technically not a 'unit', but semantics
GRAM = ureg.gram
JOULE = ureg.joule  # Derived unit, not base SI like the rest
KELVIN = ureg.kelvin
METER = ureg.meter
MICROMOLE = ureg.micromole
MOLE = ureg.mole
SECOND = ureg.second

# Concentration (for RuBisCo kinetics)
MICROMOLAR = ureg.micromolar

# Pressure
BAR = ureg.bar
MICROBAR = ureg.microbar
MILLIBAR = ureg.millibar
MILLILITRE = ureg.milliliter

# Custom units
ureg.define("electron_equivalent = [electron_transport]")
ureg.define("gram_chlorophyll = gram")
ureg.define("mole_photons = [light_quanta]")

# Derived units
ELECTRON_FLUX_AREA = ureg.microelectron_equivalent / METER ** 2 / SECOND
ELECTRON_FLUX_PER_GRAM_CHLOROPHYLL = ureg.microelectron_equivalent / ureg.gram_chlorophyll / SECOND
ELECTRONS_PER_CARBOXYLATION = ureg.microelectron_equivalent / ureg.micromole
ENERGY_PER_MOLE = JOULE / MOLE
GRAMS_PER_SQUARED_METRE = GRAM / METER ** 2
JOULE_PER_KELVIN_PER_MOLE = JOULE / KELVIN / MOLE
MICROMOLE_CHLOROPHYLL_FLUX = MICROMOLE / ureg.gram_chlorophyll / SECOND
MICROMOLE_FLUX = MICROMOLE / METER ** 2 / SECOND
MICROMOLE_PER_GRAM_OF_CHLOROPHYLL = MICROMOLE / ureg.gram_chlorophyll
MICROMOLE_PHOTON_FLUX = ureg.micromole_photons / METER ** 2 / SECOND
PER_MICROBAR = MICROBAR ** -1
PER_SECOND = SECOND ** -1
PHOTONS_PER_CARBOXYLATION = ureg.micromole_photons / ureg.micromole
QUANTUM_YIELD = ureg.micromole / ureg.micromole_photons

# Semantic aliases for readability in parameters.py
ACTIVATION_ENERGY = ENERGY_PER_MOLE
ASSIMILATION_CARBON_DEPENDENCE = MICROMOLE_FLUX * PER_MICROBAR
CO2_FLUX = MICROMOLE_FLUX
O2_FLUX = MICROMOLE_FLUX
PHOTON_FLUX = MICROMOLE_FLUX

# To allow 1:1 Stark-Einstein conversion between the units of J and I
stark_einstein = Context("stark_einstein")
stark_einstein.add_transformation(
    "[light_quanta] / [length] ** 2 / [time]", "[electron_transport] / [length] ** 2 / [time]",
    lambda ureg, x: ureg.Quantity(x.to(MICROMOLE_PHOTON_FLUX).magnitude, ELECTRON_FLUX_AREA)
)
ureg.add_context(stark_einstein)
