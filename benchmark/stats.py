"""Statistical helpers: Wilson score confidence intervals and identity binning."""
import math

IDENTITY_BINS: tuple[str, ...] = ("≥99", "97–99", "95–97", "<95")


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    if n <= 0:
        return (0.0, 1.0)
    p = k / n
    z2 = z * z
    denom = 1.0 + z2 / n
    center = (p + z2 / (2.0 * n)) / denom
    half = z * math.sqrt(max(0.0, p * (1.0 - p) + z2 / (4.0 * n)) / n) / denom
    return (max(0.0, center - half), min(1.0, center + half))


def identity_bin(x: float | None) -> str:
    if x is None:
        return "n/a"
    if x >= 0.99:
        return "≥99"
    if x >= 0.97:
        return "97–99"
    if x >= 0.95:
        return "95–97"
    return "<95"
