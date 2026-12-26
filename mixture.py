"""Enclose the full diagnostic interval by local Taylor bounds in Arb."""

from fractions import Fraction as Q
from math import factorial
from flint import arb as R, ctx

raw = [
    ("0.1812613271911207", "0.3796723185845022"),
    ("0.9088678067583507", "0.4038872616788455"),
    ("2.207639251333033", "0.17737550655462528"),
    ("4.191193321745072", "0.03613709940475181"),
    ("7.114522273964289", "0.0028768588500679717"),
    ("11.65314942313249", "0.00005095492720724114"),
]


def weights():
    pts = [(Q(x), Q(p)) for x, p in raw]
    mass = sum(p for x, p in pts)
    mean = sum(x * p for x, p in pts) / mass
    v = [(x / mean, p / mass) for x, p in pts]
    assert sum(p for x, p in v) == sum(p * x for x, p in v) == 1
    return v


def as_r(x):
    return R(x.numerator) / x.denominator


def check(N, d):
    pts = [(as_r(x), as_r(p)) for x, p in weights()]
    terms = [
        (x + y, p * q * y * y.sqrt() * (y - R(5) * x / 2))
        for x, p in pts
        for y, q in pts
    ]
    radius = R(1) / (2 * N)

    def moment(t, j):
        return sum(p * x.sqrt() ** j * (-x * t).exp() for x, p in pts)

    peak = R(0)
    for i in range(N):
        t = R(2 * i + 1) / (2 * N)
        W = [(b, g * (-b * t).exp()) for b, g in terms]
        bound = sum(
            abs(sum(z * b**k for b, z in W)) * radius**k / factorial(k)
            for k in range(d + 1)
        )
        bound += sum(
            abs(z) * (radius * b) ** (d + 1) * (b * radius).exp() / factorial(d + 1)
            for b, z in W
        )
        ratio = bound / (moment(t + radius, 2) * moment(t + radius, 3))
        assert ratio < R("5.48e-8")
        if ratio.upper() > peak:
            peak = ratio.upper()
    err = abs(moment(0, 0) * moment(0, 5) / (moment(0, 2) * moment(0, 3)) - R(5) / 2)
    assert err > R("5e-8")
    L = R(10).log() * 7
    pressure = (1 + L) * moment(L, 0)
    print(
        "cells",
        N,
        "degree",
        d,
        "uniform bound",
        peak.str(12),
        "at zero",
        err.str(11),
        "pressure ratio",
        pressure.str(14),
    )
    assert R(".34997") < pressure < R(".34998")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    ctx.prec = 220
    check(256, 7)
