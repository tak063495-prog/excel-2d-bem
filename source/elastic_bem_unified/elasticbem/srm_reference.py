"""Independent prescribed-pressure infinite-slope reference and bracket refinement."""

import math


def refine_stability_bracket(stability, lower, upper, width=0.005):
    """Refine stable/unstable bounds. None denotes an unresolved trial."""
    if (
        not all(map(math.isfinite, (lower, upper, width)))
        or not 0 < lower < upper
        or width <= 0
    ):
        raise ValueError("Ordered positive finite bounds and resolution required")

    def classify(factor):
        verdict = stability(factor)
        if verdict is not True and verdict is not False:
            raise RuntimeError(f"Unresolved stability trial at factor {factor:g}")
        return verdict

    if not classify(lower) or classify(upper):
        raise ValueError("Require a stable lower bound and an unstable upper bound")
    while upper - lower > width:
        mid = (lower + upper) / 2
        if mid == lower or mid == upper:
            raise ArithmeticError(
                "Bracket resolution is below floating-point precision"
            )
        if classify(mid):
            lower = mid
        else:
            upper = mid
    return lower, upper


def infinite_slope_factor(
    cohesion, phi_deg, total_normal, water_pressure, driving_shear
):
    """Force equilibrium of one planar slip surface, compression-positive kPa."""
    if (
        not all(
            map(
                math.isfinite,
                (cohesion, phi_deg, total_normal, water_pressure, driving_shear),
            )
        )
        or cohesion < 0
        or not 0 <= phi_deg < 90
        or total_normal < water_pressure
        or driving_shear <= 0
    ):
        raise ValueError(
            "Require compressive effective contact and positive driving shear"
        )
    return (
        cohesion + (total_normal - water_pressure) * math.tan(math.radians(phi_deg))
    ) / driving_shear
