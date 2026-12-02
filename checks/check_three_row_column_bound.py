"""Rational certificate for a numerical column bound on the three-row compiler."""

from collections import Counter, defaultdict
from itertools import combinations, product
import json
from pathlib import Path
import runpy

import sympy as sp


Q = sp.Rational
HERE = Path(__file__).resolve().parent
CLOCK = runpy.run_path(str(HERE / "check_three_row_dispatch.py"))
STEERING = runpy.run_path(str(HERE / "check_three_row_steering.py"))
SOURCE = sp.Matrix([[Q(1, 2), Q(7, 24), 0, -1], [1, 0, 0, 0],
                    [0, 1, 0, 0], [0, 0, 1, 0]])
RAY = sp.Matrix([61, 132, 122, 3])
GATES = [(Q(421, 36), Q(-34, 3)), (Q(1, 2), Q(7, 24))] * 3


def verify_corners(forms, axes):
    for phase in (0, 4, 5):
        u, v = (forms[phase + j] * SOURCE for j in (2, 3))
        den = (v * RAY)[0]
        du, dv = [((u * axis)[0] * den - (v * axis)[0] * (u * RAY)[0])
                  / den**2 for axis in axes]
        intervals = []
        for bits in product(range(2), repeat=2):
            ends = [(0, Q(1, 3)) if bit == 0 else (1, 1) for bit in bits]
            values = [du * x + dv * y for x, y in product(*ends)]
            intervals.append((min(values), max(values)))
        assert all(a[1] < b[0] or b[1] < a[0]
                   for a, b in combinations(intervals, 2))


def interpolation(baseline, target):
    last = SOURCE * target * SOURCE.inv()
    forms = baseline[:5] + [None] + [last.row(i) for i in range(4)]
    system = []
    for start in range(2, 6):
        equations = []
        for j in range(4):
            trial = forms[start:start + 4]
            trial[5 - start] = sp.eye(4).row(j)
            equations.append(sp.Matrix.vstack(*trial).det())
        system.append(equations)
    forms[5] = (sp.Matrix(system).inv() * sp.ones(4, 1)).T
    assert all(sp.Matrix.vstack(*forms[i:i + 4]).det() == 1 for i in range(7))
    d_previous = GATES[-1][1]
    a = []
    c = []
    for i in range(6):
        coeff = forms[i + 4] * sp.Matrix.vstack(*forms[i:i + 4]).inv()
        assert coeff[0] == -1
        a.append((coeff[2] - d_previous, coeff[3]))
        c.append(coeff[1] + 1)
        d_previous = GATES[i][1]
    assert c[0] == GATES[-1][0]
    c = c[1:] + [GATES[-1][0]]
    return forms, a, c


def planar(point):
    return sp.Matrix(point[:2]) / sum(point)


def cross(a, b):
    return a[0] * b[1] - a[1] * b[0]


def crossing(first, second):
    u, v = first
    x, y = second
    determinant = cross(v - u, y - x)
    if not determinant:
        assert cross(x - u, v - u) != 0, "distinct legs are collinear"
        return None
    s = cross(x - u, y - x) / determinant
    t = cross(x - u, v - u) / determinant
    return u + s * (v - u) if 0 <= s <= 1 and 0 <= t <= 1 else None


def inside(point, box):
    return all(lo < x < hi for x, (lo, hi) in zip(point, box))


def clip(first, second, box):
    lower, upper = 0, 1
    for x, y, (lo, hi) in zip(first, second, box):
        assert x != y
        a, b = sorted(((lo - x) / (y - x), (hi - x) / (y - x)))
        lower, upper = max(lower, a), min(upper, b)
    if lower > upper:
        return None
    return first + lower * (second - first), first + upper * (second - first)


def time_at(point, z, row):
    projected_share = point[row] if row < 2 else 1 - sum(point)
    return (projected_share * sum(z) - z[row]) / (1 - projected_share)


def at_ratio(z, row, value):
    point = list(z)
    point[row] = value * z[(row + 1) % 3]
    return planar(point)


def facets(point, box):
    return [(axis, side) for axis, bounds in enumerate(box)
            for side, value in enumerate(bounds) if point[axis] == value]


def routes(baseline, targets):
    output = []
    for target in targets:
        forms, a, c = interpolation(baseline, target)
        values = [(w * SOURCE * RAY)[0] for w in forms]
        derivative = STEERING["derivative"](forms, forms[2])
        dw4, dw5 = values[2], (derivative * SOURCE * RAY)[0]
        assert dw4 != 0 and dw5 != 0
        assert values[5] * dw4 - values[4] * dw5 != 0
        legs = []
        z = list(RAY[:3])
        u = RAY[3]
        for phase in range(6):
            i = phase % 3
            j, k = (i + 1) % 3, (i + 2) % 3
            pre = GATES[phase][0] * z[j] + GATES[phase][1] * z[k] - z[i]
            end = values[phase + 4] - z[i]
            pulse_next = (2 * GATES[phase][0] - a[phase][0],
                          2 * GATES[phase][1] - a[phase][1])
            pulse_previous = (GATES[phase][0] - c[phase], 0)
            pulse = sum(abs(kj) * z[l] for coefs in (pulse_next, pulse_previous)
                        for kj, l in zip(coefs, (j, k)))
            assert pulse < Q(1, 25)
            assert pre > 1 and end - pre > 1 and u > 1
            assert end == u + 2 * pre - sum(kj * z[l] for kj, l in zip(pulse_next, (j, k)))
            points = []
            for t in (0, pre, end):
                point = z.copy()
                point[i] += t
                points.append(planar(point))
            legs.append((tuple(z), pre, tuple(points)))
            u = pre - pulse_previous[0] * z[j]
            z[i] += end
        assert sp.Matrix([*z, u]) == 8 * RAY
        output.append(legs)
    return output


def certify_geometry(all_routes, half_width):
    reference = all_routes[0]
    pre_pieces = [p[:2] for _, _, p in reference]
    pairs = [(0, 2), (0, 4), (2, 4)]
    event_box = lambda x: tuple((y - half_width, y + 2 * half_width) for y in x)
    crossing_boxes = {}
    for pair in pairs:
        center = crossing(pre_pieces[pair[0]], pre_pieces[pair[1]])
        for aspect in (1, Q(1, 2), Q(3, 2), 2, Q(2, 3), 3, Q(1, 3)):
            box = tuple((x - radius, x + 2 * radius)
                        for x, radius in zip(center, (half_width, aspect * half_width)))
            matches = True
            for phase in pair:
                expected = [facets(point, box) for point in clip(*pre_pieces[phase], box)]
                if any(len(which) != 1 for which in expected):
                    matches = False
                    break
                for route in all_routes:
                    passage = clip(*route[phase][2][:2], box)
                    if passage is None or [facets(point, box) for point in passage] != expected:
                        matches = False
                        break
            if matches:
                crossing_boxes[pair] = box
                break
        assert pair in crossing_boxes
    event_boxes = [event_box(p[0]) for _, _, p in reference]
    all_boxes = list(crossing_boxes.values()) + event_boxes
    assert all(any(a[1] < b[0] or b[1] < a[0] for a, b in zip(box, other))
               for box, other in combinations(all_boxes, 2))
    common_caps = []
    for phase, box in enumerate(event_boxes):
        row = phase % 3
        starts = []
        ends = []
        for route in all_routes:
            z, _, points = route[phase]
            anchor = z[(row + 1) % 3]
            starts.append(z[row] / anchor)
            ends.append((z[row] + time_at(points[2], z, row)) / anchor)
        padding = Q(1, 10**7)
        common_caps.append((min(starts) - padding, max(ends) + padding))
        for route in all_routes:
            z, _, _ = route[phase]
            assert inside(at_ratio(z, row, common_caps[-1][0]), box)
            assert inside(at_ratio(z, row, common_caps[-1][1]), event_boxes[(phase + 1) % 6])
    extended_routes = []
    for route in all_routes:
        extended_route = []
        for phase, (z, pre, points) in enumerate(route):
            row = phase % 3
            low, high = common_caps[phase]
            extended_route.append((at_ratio(z, row, low), points[1], at_ratio(z, row, high)))
            assert inside(points[0], event_boxes[phase])
            assert inside(points[2], event_boxes[(phase + 1) % 6])
            for e, box in enumerate(event_boxes):
                if e != phase:
                    assert clip(*points[:2], box) is None
                if e != (phase + 1) % 6:
                    assert clip(*points[1:], box) is None
            removed = []
            for pair, box in crossing_boxes.items():
                assert clip(*points[1:], box) is None
                passage = clip(*points[:2], box)
                if phase not in pair:
                    assert passage is None
                    continue
                assert passage is not None
                # Each passage uses the same uniquely crossed facets as the reference.
                expected = clip(*reference[phase][2][:2], box)
                for end, endpoint in zip(passage, expected):
                    assert len(facets(end, box)) == 1 and facets(end, box) == facets(endpoint, box)
                start, finish = (time_at(x, z, row) for x in passage)
                assert 1 < start < finish < pre - 1 and finish - start < Q(1, 100)
                removed.append((start, finish))
            # Find a common region for both coordinate impulses, compensations,
            # and (on phase zero) the terminal pulse. Boundaries use Z_i/Z_j.
            anchor = z[(row + 1) % 3]
            base_z, base_pre, _ = reference[phase]
            base_anchor = base_z[(row + 1) % 3]
            intervals = [((z[row] + l) / anchor, (z[row] + r) / anchor) for l, r in removed]
            for other_route in all_routes:
                for pair, box in crossing_boxes.items():
                    if phase in pair:
                        other_z, _, other_points = other_route[phase]
                        other_anchor = other_z[(row + 1) % 3]
                        intervals.append(tuple((other_z[row] + time_at(x, other_z, row)) / other_anchor
                                               for x in clip(*other_points[:2], box)))
            candidates = [(base_z[row] + base_pre * Q(t, 64)) / base_anchor for t in range(4, 60, 4)]
            strip_width = Q(1, 1000)
            selected = [s for s in candidates
                        if all(s + strip_width < lo or hi < s for lo, hi in intervals)]
            assert len(selected) >= 2 + len(removed) + (phase == 0)
            assert all(z[row] + Q(1, 10) < s * anchor
                       and (s + strip_width) * anchor < z[row] + pre - Q(1, 10)
                       for s in selected)
            assert all(s + strip_width < t for s, t in zip(selected, selected[1:]))
            assert all(r - l < strip_width * anchor for l, r in removed)
            for s in selected:
                slot = [at_ratio(z, row, position) for position in (s, s + strip_width)]
                assert all(clip(*slot, box) is None for box in all_boxes)
            if phase == 0:
                assert all((selected[0] + strip_width) * anchor < z[row] + l
                           for l, _ in removed)
        extended_routes.append(extended_route)
    for first, second in product(extended_routes, repeat=2):
        for i, j in combinations(range(6), 2):
            for si, sj in product(range(2), repeat=2):
                point = crossing(first[i][si:si + 2], second[j][sj:sj + 2])
                if point is None:
                    continue
                if (i, j) in crossing_boxes and si == sj == 0:
                    assert inside(point, crossing_boxes[i, j])
                elif j == i + 1 and (si, sj) == (1, 0):
                    assert inside(point, event_boxes[j])
                elif (i, j) == (0, 5) and (si, sj) == (0, 1):
                    assert inside(point, event_boxes[0])
                else:
                    raise AssertionError((i, j, si, sj, point))


def verify(denominator=500_000_000, half_width=Q(1, 10**6)):
    baseline = CLOCK["frames"](Q(0))
    base = SOURCE.inv() * sp.Matrix.vstack(*baseline[-4:]) * SOURCE
    x, y = (base - 8 * sp.eye(4)).nullspace()[:2]
    hidden = (base - Q(1, 512) * sp.eye(4)).nullspace()[0]
    axes = (3 * x - 2 * y, 4 * x - 4 * y)
    verify_corners(baseline, axes)
    frame = sp.Matrix.hstack(RAY, *axes, hidden)
    factor = 1 + Q(1, denominator)
    targets = [base]
    for t in (factor, 1 / factor):
        for s1, s2 in ((t, 1), (1, t)):
            targets.append(frame * sp.diag(8, 8 * s1, 8 * s2, 1 / (512 * s1 * s2)) * frame.inv())
    certify_geometry(routes(baseline, targets), half_width)
    # Log(1+1/q) >= 1/(q+1), and the first six terms of exp(11/10)
    # already sum to more than 3.
    assert sum(Q(11, 10)**i / sp.factorial(i) for i in range(6)) > 3
    k = (11 * (denominator + 1) + 9) // 10
    path = HERE.parent / "data" / "controller_transitions.json"
    labels = json.loads(path.read_text(encoding="utf-8"))["reset_instruction_labels"]
    ops = Counter(edge["operation"] for edge in labels)
    start = Counter(edge["source"] for edge in labels)
    end = Counter(edge["target"] for edge in labels)
    forks = sum(start[edge["source"]] == 2 for edge in labels)
    merges = sum(end[edge["target"]] == 2 for edge in labels)
    assert max(start.values()) == max(end.values()) == 2
    assert all(start[e["source"]] == end[e["target"]] == 1
               for e in labels if e["operation"] in ("+", "-"))
    assert ops["+"] + ops["-"] == 9327 and forks == merges == 4498
    for field in ("source", "target"):
        groups = defaultdict(list)
        for edge in labels:
            groups[edge[field]].append(edge)
        for group in groups.values():
            if len(group) == 2:
                assert {edge["operation"] for edge in group} == {"Z", "P"}
                assert len({edge["counter"] for edge in group}) == 1
    edges = 9414 + 9327 * k
    # Two walls for an ordinary band, two more at each fork or merge.
    # Phases 0, 4, 5 belong to different pencils.
    pencils = (4 * edges + 2 * forks, 4 * edges + 2 * merges, 4 * edges + 2 * merges)
    common = 12 + 6 + 24 + 12 + 12 + 6 + 3
    planes = sum(pencils) + common
    # The retained roof cells meet the open simplex. Lines of a single
    # pencil intersect only at its boundary vertex, outside that domain.
    interior_pairs = sum(a * b for a, b in combinations(pencils, 2))
    interior_pairs += common * sum(pencils) + common * (common - 1) // 2
    columns = planes + interior_pairs + 2  # initial cell and target column
    assert columns < 13 * 10**26
    print(f"K={k:,}, expanded commands={edges:,}, planes <= {planes:,}")
    print(f"Columns <= {columns:,}")


if __name__ == "__main__":
    verify()
