"""Optional SymPy check of the exact rational identities in OneLaw.md."""

from sympy import I, cancel, diff, residue, simplify, symbols


def main():
    X, y, z, m = symbols("X y z m")
    Y = (z - 1) / (I * (z + 1))
    f = cancel(1 / ((1 - Y) ** 2 * Y**3))
    assert cancel(f + (z + 1) ** 5 / (2 * (z - 1) ** 3 * (z - I) ** 2)) == 0
    log_f = cancel(diff(f, z) / f)
    a, b = (1 - y) ** 2, (1 + y) ** 2
    P = (a - X) * (b + X)
    H2 = 37 * X**2 * y**2 + 2 * X * y**5 - 2 * X * y**3

    def form(numerator):
        # Principal part at X=a for numerator / P^2, including both poles.
        H = numerator / (a**2 * (b + X) ** 2)
        coeff = 2 * ((m + 1) * H - a * diff(H, X)).subs(X, a)
        return cancel(coeff.subs(y, Y) * diff(Y, z) / Y)

    assert cancel(form(X * y * P) + I / (2 * z)) == 0
    F = I * (z**2 - z**-2) / 128
    G = ((1 + 4 * I) * z + (1 - 4 * I) / z) / 64
    theta = (
        -1 / (4 * (z - I)) + 5 / (32 * (z + 1)) + 3 / (32 * (z - 1)) + 17 * I / (32 * z)
    )
    for name, numerator, c0, c1, primitive, scale in [
        ("W", -(X**2) * y**2 / 2, -I / 32, -I / 32, F, 1),
        (
            "J",
            -X * y * P - H2 / 2,
            -19 * I / 32,
            -51 * I / 32,
            39 * F - I * (z - 1 / z) / 16,
            39,
        ),
    ]:
        rhs = (
            c0 / z
            + diff(primitive, z)
            + m * (primitive * log_f + c1 / z + scale * diff(G, z))
        )
        assert cancel(form(numerator) - rhs) == 0
        quadratic = cancel(-scale * G * log_f)
        assert cancel(quadratic - scale * theta) == 0
        value = simplify(residue(cancel(f * quadratic), z, 1))
        assert 4 * value == -scale
        print(name, "identity (7) verified; quadratic residue:", value)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
