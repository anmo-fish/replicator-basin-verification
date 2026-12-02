"""Check sampled hard-clock, timer, scan, and terminal arithmetic exactly."""

import logging
from fractions import Fraction as Q
from itertools import pairwise
from math import ceil, floor

Vector = tuple[Q, ...]
Segment = tuple[Q, Q, Vector]
PROFILES = ((1, 0), (1, 1), (2, 1), (2, 2), (0, 2), (0, 0), (1, 0))


def node_count(left: Q, right: Q, phase: Q) -> int:
    return max(0, ceil(right - phase) - ceil(left - phase))


def polygon(radius: Q) -> list[Segment]:
    d = Q(917, 336)
    row = ((0, -2, 1), (1, 0, -2), (-2, 1, 0))
    col = ((1, -d, 0), (0, 1, -d), (-d, 0, 1))
    z = (Q(0), -Q(16, 7) * radius, -Q(32, 7) * radius, -radius)
    start = z
    left = Q(0)
    segments = []
    for (i, j), (next_i, next_j) in pairwise(PROFILES):
        velocity = tuple(Q(row[a][j] - row[0][j]) for a in (1, 2))
        velocity += tuple(Q(col[i][b] - col[i][0]) for b in (1, 2))
        changed_row = i != next_i
        old = i if changed_row else j
        new = next_i if changed_row else next_j
        values = (Q(0), *(z[:2] if changed_row else z[2:]))
        rates = (Q(0), *(velocity[:2] if changed_row else velocity[2:]))
        slope = rates[new] - rates[old]
        assert slope == 1
        duration = (values[old] - values[new]) / slope
        assert duration > 0
        segments.append((left, left + duration, velocity))
        left += duration
        z = tuple(x + duration * v for x, v in zip(z, velocity, strict=True))
    assert left == 5616 * radius
    assert z == tuple(4096 * x for x in start)
    assert segments[-1][2][0] == segments[0][2][0] == 1
    segments.append((left, left + Q(100), segments[0][2]))
    return segments


def check_block_margins() -> None:
    segments = polygon(Q(1))
    start = (Q(0), -Q(16, 7), -Q(32, 7), Q(-1))
    phases = [Q(0)] + [left for left, _, _ in segments[1:]]
    cuts = [Q(0)] + [(left + right) / 2 for left, right, _ in segments[:-1]]
    cuts += [segments[-1][1]]
    profiles = ((0, 0), *PROFILES)
    minima = []
    for (before, after), (left, right), phase in zip(
        pairwise(profiles), pairwise(cuts), phases, strict=True
    ):
        gaps = []
        for point in (left, phase, right):
            score = tuple(
                initial
                + sum(max(Q(0), min(point, b) - a) * velocity[index] for a, b, velocity in segments)
                for index, initial in enumerate(start)
            )
            for logits, old, new in (
                ((Q(0), *score[:2]), before[0], after[0]),
                ((Q(0), *score[2:]), before[1], after[1]),
            ):
                for contender in {old, new}:
                    gaps.extend(logits[contender] - logits[i] for i in range(3) if i not in {old, new})
        minima.append(min(gaps))
    assert minima == [Q(1), Q(16, 7), Q(8), Q(256, 7), Q(128), Q(4096, 7), Q(2048)]


def check_hard_prefixes(segments: list[Segment], phase: Q) -> int:
    velocities = [velocity for _, _, velocity in segments]
    variation = sum(
        max(abs(x - y) for x, y in zip(v, w, strict=True))
        for v, w in pairwise(velocities)
    )
    turns = [right for _, right, _ in segments[:-1]]
    ends = {ceil(turn - phase) + offset + phase for turn in turns for offset in (-1, 0, 1)}
    ends.update(floor((left + right) / 2 - phase) + phase for left, right, _ in segments)
    start = phase
    for end in ends:
        residuals = [
            (
                Q(node_count(max(start, left), min(end, right), phase))
                - max(Q(0), min(end, right) - max(start, left))
            )
            for left, right, _ in segments
        ]
        for coordinate in range(4):
            error = sum(r * v[coordinate] for r, v in zip(residuals, velocities, strict=True))
            assert abs(error) <= variation
    return len(ends)


def check_windows(radius: Q, plateau_start: Q, phase: Q) -> int:
    checks = 0
    for window in range(16):
        left = plateau_start + (3 + Q(window, 2)) * radius
        right = left + radius / 4
        half_length = (right - left) / 2
        slope = Q(5, 3)
        midpoint = (left + right) / 2
        cuts = {
            midpoint - half_length / 2,
            midpoint,
            midpoint + half_length / 2,
        }
        tie = ceil(midpoint - phase) + phase
        if left < tie < right:
            cuts.add(tie)
        assert abs(node_count(left, right, phase) - (right - left)) <= 1
        for cut in cuts:
            sender = slope * (midpoint - cut)
            integral = right - cut - (cut - left)
            assert integral == 2 * sender / slope
            plus_at_tie = node_count(cut, right, phase) - node_count(left, cut, phase)
            assert abs(plus_at_tie - integral) <= 2
            if (cut - phase).denominator == 1:
                minus_at_tie = plus_at_tie - 2
                assert abs(minus_at_tie - integral) <= 4
            checks += 1
    return checks


def check_return_bracket(segments: list[Segment], phase: Q) -> None:
    section = segments[-1][0]
    discrepancy = Q(13, 7)
    left = floor(section - discrepancy - phase) + phase - 1
    right = ceil(section + discrepancy - phase) + phase + 1
    assert segments[-2][0] < left < right < segments[-1][1]
    assert left - section + discrepancy < 0 < right - section - discrepancy
    row_contrasts = (Q(1), Q(2), Q(-3))
    assert max(row_contrasts) == 2


def check_terminal() -> None:
    s = 2**20
    j = 2**17
    h = 24
    k = Q(1)
    radius = Q(16_000)
    assert Q(1, 2 ** (h - 2)) < Q(1, s + 4)
    assert Q(3, 4) * (2 * k - Q(3, 4) * s) + k < -Q(s, 4)
    assert Q(5000, 8192) > Q(1, 2)
    assert Q(6000, 2048 - 1) < 3
    assert 5 * k * (6000 * radius + 1) - 40_000 * k * radius < -radius
    assert 5 * k * (6000 * radius + 1) - Q(s, 8) * radius < -radius
    assert -radius - 6003 * radius - 1 + Q(j, 16) * radius > h
    assert -Q(1, 2) * radius + radius / 16 < -h
    assert -Q(3, 8) * (radius / 2) + radius / 16 == -radius / 8


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    check_block_margins()
    prefix_count = 0
    scan_count = 0
    for radius in (Q(7, 13), Q(3, 2), Q(101, 7), Q(1001, 7)):
        segments = polygon(radius)
        for phase in (Q(0), Q(1, 3), Q(2, 3)):
            prefix_count += check_hard_prefixes(segments, phase)
            scan_count += check_windows(radius, segments[1][0], phase)
            check_return_bracket(segments, phase)
    check_terminal()
    logging.info(
        "Exact checks pass: %d sampled clock prefixes, %d signed scan cases, "
        "seven block margins, closing brackets, and terminal inequalities.",
        prefix_count,
        scan_count,
    )


if __name__ == "__main__":
    main()
