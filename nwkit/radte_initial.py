"""Read GTR and LG estimates in IQ-TREE's simulation model notation."""

import math
import re


def parse_initial_model(
    model: str, categories: int, *, base: str = "gtr", mixture: str = "free"
) -> tuple[list[float], list[float]]:
    """Return GTR exchanges and either interleaved weight/rate pairs or one shape."""
    suffix = {"free": "R", "gamma": "G"}[mixture] + str(categories)
    match = re.fullmatch(
        r"(?:GTR\{([^{}]+)\}(?:\+F(?:\{([^{}]+)\})?)?|LG)\+([RG][1-9][0-9]*)\{([^{}]+)\}",
        model,
        re.IGNORECASE,
    )
    if (
        not match
        or categories < 2
        or match[3].upper() != suffix
        or base != ("gtr" if match[1] else "lg")
    ):
        prefix = "LG" if base == "lg" else "GTR{AC,AG,AT,CG,CT}+F"
        fields = "weight,rate,..." if mixture == "free" else "alpha"
        raise ValueError(f"--initial-model expects {prefix}+{suffix}{{{fields}}}.")

    def numbers(text, sizes):
        fields = text.split(",")
        if len(fields) not in sizes or not re.fullmatch(r"[0-9eE+.,-]+", text):
            raise ValueError("--initial-model has an invalid parameter list.")
        try:
            values = [float(field) for field in fields]
        except ValueError as exc:
            raise ValueError("--initial-model requires numeric parameters.") from exc
        if not all(math.isfinite(x) and x > 0 for x in values):
            raise ValueError("--initial-model requires finite positive parameters.")
        return values

    exchanges = numbers(match[1], (5, 6)) if match[1] else []
    if len(exchanges) == 5:
        exchanges.append(1.0)
    if match[2] is not None:
        # AliSim prints base frequencies too. RADTE estimates them from the alignment.
        numbers(match[2], (4,))
    return exchanges, numbers(match[4], (2 * categories if mixture == "free" else 1,))
