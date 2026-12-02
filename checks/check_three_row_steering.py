"""Exact sensitivity of the middle held ratios with fixed endpoint."""

from fractions import Fraction as Q
import logging
import sympy as sp


def base_forms() -> list[sp.Matrix]:
    a = [Q(421, 36), Q(1, 2)] * 3
    b = [Q(-34, 3), Q(7, 24)] * 3
    rows = [sp.eye(4).row(i) for i in range(4)]
    for i in range(6):
        previous, current, next_one, next_two = rows[-4:]
        rows.append(-previous + (a[i-1]-1)*current
                    + (b[i-1]+2*a[i])*next_one + 2*b[i]*next_two)
    return rows


def derivative(rows: list[sp.Matrix], steer: sp.Matrix) -> sp.Matrix:
    eq_matrix = []
    eq_rhs = []
    for start in range(2, 6):
        window = rows[start:start+4]
        coefs = []
        for j in range(4):
            substitute = window.copy()
            substitute[5-start] = sp.eye(4).row(j)
            coefs.append(sp.Matrix.vstack(*substitute).det())
        eq_matrix.append(coefs)
        if start <= 4:
            substitute = window.copy()
            substitute[4-start] = steer
            eq_rhs.append(-sp.Matrix.vstack(*substitute).det())
        else:
            eq_rhs.append(0)
    return (sp.Matrix(eq_matrix).inv()*sp.Matrix(eq_rhs)).T


def verify() -> None:
    rows = base_forms()
    v = sp.Matrix([66, 61, 132, 122])
    values = [(row*v)[0] for row in rows]
    assert values == [66, 61, 132, 122, 264, 244, 528, 488, 1056, 976]
    output = []
    for steer in (rows[2], rows[3]):
        dw4, dw5 = (steer*v)[0], (derivative(rows, steer)*v)[0]
        rates = (
            -values[3]*dw4/values[4]**2,
            (values[5]*dw4-values[4]*dw5)/values[5]**2,
            dw5/values[6],
        )
        assert all(rate != 0 for rate in rates)
        output.append(rates)
    logging.info("Nonzero derivatives of all three freely steerable held ratios: %s", output)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    verify()
