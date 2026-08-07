from dataclasses import dataclass

from pint import Quantity


@dataclass(frozen=True)
class AssimilationRates:
    """Rates required to calculate net CO2 assimilation."""

    Vc: Quantity
    Vo: Quantity
    Rd: Quantity
