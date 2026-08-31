"""
This module implements the units found in pages 88-89 of the Farquhar et al. (1980). It acts as a consistency check that
ensures any mistakes caused by confounding units will be caught. Units have been grouped by category and alphabetised
for human readability - they do not appear in the order in which they are presented in the paper.
"""
from pint import UnitRegistry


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

# Custom units
ureg.define("gram_chlorophyll = gram")
ureg.define("microelectron_equivalent = micromole")  # Used to represent electron transfer capacity
ureg.define("micromole_photons = micromole")

# Derived units
ELECTRON_FLUX_AREA = ureg.microelectron_equivalent / METER ** 2 / SECOND
ELECTRON_FLUX_PER_GRAM_CHLOROPHYLL = ureg.microelectron_equivalent / ureg.gram_chlorophyll / SECOND
ENERGY_PER_MOLE = JOULE / MOLE
ENERGY_PER_MOLE_PER_KELVIN = ENERGY_PER_MOLE / KELVIN
MICROMOLE_FLUX = MICROMOLE / METER ** 2 / SECOND
MICROMOLE_PER_GRAM_OF_CHLOROPHYLL = MICROMOLE / ureg.gram_chlorophyll
MICROMOLE_PHOTON_FLUX = ureg.micromole_photons / METER ** 2 / SECOND

# Semantic aliases for readability in parameters.py
ACTIVATION_ENERGY = ENERGY_PER_MOLE
CO2_FLUX = MICROMOLE_FLUX
O2_FLUX = MICROMOLE_FLUX
PHOTON_FLUX = MICROMOLE_FLUX
