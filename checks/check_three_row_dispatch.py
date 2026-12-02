"""Two genuinely different, recurrent, zero/positive dispatches at one actuator port."""
from fractions import Fraction as Q
from itertools import product
import logging
import sympy as sp


def frames(scale: Q) -> list[sp.Matrix]:
    a = [Q(421,36), Q(1,2)]*3
    b = [Q(-34,3),Q(7,24)]*3
    rows = [sp.eye(4).row(i) for i in range(4)]
    for i in range(6):
        old, p, q, r = rows[-4:]
        rows.append(-old + (a[i-1]-1)*p + (b[i-1]+2*a[i])*q + 2*b[i]*r)
    rows[4] += scale*rows[2]
    equations = []
    for start in range(2,6):
        coefficients = []
        for j in range(4):
            window = rows[start:start+4]
            window[5-start] = sp.eye(4).row(j)
            coefficients.append(sp.Matrix.vstack(*window).det())
        equations.append(coefficients)
    rows[5] = (sp.Matrix(equations).inv()*sp.ones(4,1)).T
    assert all(sp.Matrix.vstack(*rows[i:i+4]).det() == 1 for i in range(7))
    return rows


def verify() -> None:
    source_frame = sp.Matrix([[Q(1,2),Q(7,24),0,-1],[1,0,0,0],
                              [0,1,0,0],[0,0,1,0]])
    baseline = frames(Q(0))
    m = source_frame.inv()*sp.Matrix.vstack(*baseline[-4:])*source_frame
    v = sp.Matrix([61,132,122,3])
    data = (m-8*sp.eye(4)).nullspace()[:2]
    hidden = (m-sp.Rational(1,512)*sp.eye(4)).nullspace()[0]
    widths = [(Q(-1,100000),Q(1,512)), (Q(99999,100000),Q(100001,100000))]
    sigma = Q(1,10**10)
    all_bins = [[],[]]
    for label, steer in enumerate([Q(-1,100000),Q(1,100000)]):
        rows = frames(steer)
        assert rows[-4:] == baseline[-4:]
        for phase in range(6):
            intervals = []
            for bit_y in range(2):
                values = []
                for x, y, h in product(widths[label], widths[bit_y], [-sigma**2,sigma**2]):
                    state = source_frame*(v+sigma*(x*data[0]+y*data[1])+h*hidden)
                    scores = [(rows[j]*state)[0] for j in (phase+2,phase+3)]
                    assert min(scores)>0
                    values.append(scores[0]/scores[1])
                intervals.append((min(values),max(values)))
            all_bins[label].append(intervals)
    for i in range(6):
        for s, t in product(all_bins[0][i],all_bins[1][i]):
            assert s[1]<t[0] or t[1]<s[0]
    logging.info("All six phases separate the two zero/positive dispatches, including all "
                 "other-counter corner values and nonzero hidden thickness; both endpoints equal M.")


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    verify()
