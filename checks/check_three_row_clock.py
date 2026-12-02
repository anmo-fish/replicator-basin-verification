"""Exact six-leg timer, marked path intersections and rational control solve."""
from fractions import Fraction
import logging
import sympy as sp

Q = Fraction
LOG = logging.getLogger(__name__)


def actuator(a: Q, b: Q) -> sp.Matrix:
    return sp.Matrix([[0, 1, 0, 0], [0, 0, 1, 0],
                      [-1, 2*a, 2*b, 1], [-1, a, b, 0]])


def cross(v: sp.Matrix, w: sp.Matrix) -> sp.Expr:
    return v[0]*w[1] - v[1]*w[0]


def verify() -> None:
    a = [Q(421, 36), Q(1, 2)] * 3
    b = [Q(-34, 3), Q(7, 24)] * 3
    xy = [actuator(c, d) for c, d in zip(a, b)]
    d = xy[1]*xy[0]
    m = d**3
    v = sp.Matrix([61, 132, 122, 3])
    assert d*v == 2*v
    assert (m - 8*sp.eye(4)).rank() == 1
    assert m.det() == 1 and (m - sp.Rational(1, 512)*sp.eye(4)).rank() == 3
    segments = []
    waits = []
    for i in range(6):
        w = xy[i]*v
        j = i % 3
        q = sp.Matrix([v[(k-j) % 3] for k in range(3)])
        gate, end = q.copy(), q.copy()
        gate[j] += w[3]
        end[j] += 2*w[3] + v[3]
        segments.extend([(q/sum(q), gate/sum(gate)), (gate/sum(gate), end/sum(end))])
        waits.append(w[3])
        v = w
    assert waits == [100, 6, 200, 12, 400, 24]
    intersections = []
    for i, (p, q) in enumerate(segments):
        for j, (v, w) in enumerate(segments[:i]):
            if min(i-j, 12+j-i) <= 1:
                continue
            denominator = cross(q-p, w-v)
            if not denominator:
                assert cross(v-p, q-p) != 0
                continue
            s = cross(v-p, w-v)/denominator
            t = cross(v-p, q-p)/denominator
            if 0 <= s <= 1 and 0 <= t <= 1:
                assert 0 < s < 1 and 0 < t < 1
                intersections.append((i, j))
    assert intersections == [(4, 0), (8, 0), (8, 4)]
    def companion(i: int) -> sp.Matrix:
        return sp.Matrix([[0,1,0,0], [0,0,1,0], [0,0,0,1],
                          [-1, a[i-1]-1, b[i-1]+2*a[i], 2*b[i]]])
    frame = companion(0)
    forms = frame.tolist()
    for i in range(1, 6):
        frame = companion(i)*frame
        forms.append(frame.row(3).tolist()[0])
    system = []
    for start in range(1, 5):
        coefficients = []
        for e in sp.eye(4).tolist():
            window = forms[start:start+4]
            window[4-start] = e
            coefficients.append(sp.Matrix(window).det())
        system.append(coefficients)
    linear = sp.Matrix(system)
    assert linear.det() == sp.Rational(1054, 9)
    assert linear * sp.Matrix(forms[4]) == sp.ones(4, 1)
    LOG.info("D³ spectrum 8,8,8,1/512; six waits %s; crossings %s; rational inverse minor %s",
             waits, intersections, linear.det())


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    verify()
