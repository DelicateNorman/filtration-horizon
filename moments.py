"""Independent high precision checks: energy moments, Bessel forcing and multiplier."""

from mpmath import mp
from mixture import raw

mp.dps = 54


def sample(y):
    a = [mp.mpf(x) for x, p in raw]
    b = [mp.mpf(p) for x, p in raw]
    b = [v / sum(b) for v in b]
    ave = mp.fdot(a, b)
    a = [v / ave for v in a]
    p = mp.mpf(5) / 2

    def f(E):
        return sum(w * t**p * mp.exp(-t * (E + y)) for t, w in zip(a, b)) / mp.gamma(p)

    A, N, P = (
        mp.quad(lambda x: f(x), [0, 1, mp.inf]),
        mp.quad(lambda x: mp.sqrt(x) * f(x), [0, 1, mp.inf]),
        mp.quad(lambda x: x ** mp.mpf("1.5") * f(x), [0, 1, mp.inf]),
    )
    R = P * f(0) / (mp.mpf("1.5") * N * A)

    def M(n):
        return sum(w * t**n * mp.exp(-t * y) for t, w in zip(a, b))

    assert abs(P - M(0)) < mp.mpf("1e-47")
    assert abs(R - M(0) * M(p) / (M(1) * M(p - 1))) < mp.mpf("1e-47")
    print(
        "energy check",
        mp.nstr(y, 8),
        mp.nstr(R, 20),
        mp.nstr((1 + y) * P, 17),
        flush=True,
    )


def forcing(s):
    z = mp.quad(
        lambda x: x * mp.besselj(2, 2 * mp.sqrt(x)) * mp.exp(-s * x),
        [0, 1, 8, 30, 120, mp.inf],
    )
    ref = mp.exp(-1 / s) / s**3
    print("forcing", s, "error", mp.nstr(abs(z / ref - 1), 4), flush=True)
    assert abs(z / ref - 1) < mp.mpf("1e-36")


if __name__ == "__main__":
    for y in [0, mp.mpf(".5"), 1, 7 * mp.log(10)]:
        sample(y)
    for s in (mp.mpf(".08"), mp.mpf(".4"), mp.mpf("1.3")):
        forcing(s)
    for xi in (0.02, 0.7, 3, 11):
        xi = mp.mpf(xi)
        K = mp.mpf("1.5") * mp.beta(1 + 1j * xi, mp.mpf("1.5"))
        ref = mp.quad(
            lambda u: mp.mpf("1.5") * mp.sqrt(1 - u) * u ** (1j * xi), [0, 0.5, 1]
        )
        assert K.imag < 0 and abs(K - ref) < mp.mpf("1e-44")
    print("four multiplier checks passed")
