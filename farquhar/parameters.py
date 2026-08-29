from dataclasses import dataclass

from pint import Quantity


@dataclass(frozen=True)
class AssimilationRates:
    """Rates required to calculate net CO2 assimilation."""

    Vc: Quantity
    Vo: Quantity
    Rd: Quantity


@dataclass(frozen=True)
class Conditions:
    """Environmental parameters that affect carboxylation and oxygenation velocities."""

    C: Quantity
    O: Quantity
    R: Quantity
    f: Quantity
    I: Quantity


@dataclass(frozen=True)
class EnzymeParameters:
    """Internal leaf properties required to calculate carboxylation and oxygenation velocities"""

    Kc: Quantity
    Ko: Quantity
    Kprimer: Quantity
    Vcmax: Quantity
    Vomax: Quantity
