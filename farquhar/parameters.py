from dataclasses import dataclass

from pint import Quantity


@dataclass(frozen=True)
class AssimilationLimitsLeaf:
    """Parameters required to calculate equations 1-11."""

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


@dataclass(frozen=True)
class AssimilationLimitsChloroplast:
    """Parameters required to calculate equations 12-36."""

    C: Quantity
    O: Quantity
    Kc: Quantity
    Ko: Quantity
    Rt: Quantity
    kc: Quantity
    Et: Quantity
    ko: Quantity
    Rp: Quantity
    m: Quantity
