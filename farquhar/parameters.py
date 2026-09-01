from dataclasses import dataclass

from pint import Quantity


@dataclass(frozen=True)
class AssimilationLimits:
    """Parameters required to calculate equations 2-11."""

    Vcmax: Quantity
    Vomax: Quantity
    C: Quantity
    O: Quantity
    Kc: Quantity
    Ko: Quantity
    R: Quantity
    Kprimer: Quantity
    f: Quantity
    I: Quantity
