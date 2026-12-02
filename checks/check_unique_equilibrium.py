"""Replay the exact carrier payoff, strict switch and target release margins."""

import logging
from fractions import Fraction


Score = tuple[Fraction, Fraction, Fraction]
Table = tuple[Score, Score, Score]


def payoff_tables() -> tuple[Table, Table]:
    row_offsets = (Fraction(0), Fraction(1), Fraction(-2))
    column_offsets = (Fraction(1), Fraction(-917, 336), Fraction(0))
    row = tuple(
        tuple(row_offsets[(i - j) % 3] for j in range(3)) for i in range(3)
    )
    column = tuple(
        tuple(column_offsets[(j - i) % 3] for i in range(3)) for j in range(3)
    )
    return row, column


def contrast_determinant(table: Table) -> Fraction:
    interaction = tuple(
        tuple(table[i][j] - table[0][j] - table[i][0] + table[0][0]
              for j in (1, 2))
        for i in (1, 2)
    )
    return interaction[0][0] * interaction[1][1] - interaction[0][1] * interaction[1][0]


def check_nash_tables(row: Table, column: Table) -> None:
    """Check inequalities used to exclude each pair-supported marginal."""
    assert contrast_determinant(row) != 0 and contrast_determinant(column) != 0
    for j in range(3):
        k = (j + 1) % 3
        ell = (j + 2) % 3
        assert row[k][j] > max(row[j][j], row[ell][j])
        assert column[j][j] > max(column[k][j], column[ell][j])
        assert all(row[k][h] > row[j][h] for h in (j, k))
        assert all(column[k][h] > column[j][h] for h in (k, ell))
        assert all(column[j][h] > column[ell][h] for h in (j, k))
    for table in (row, column):
        assert len({sum(table[i][j] for i in range(3)) for j in range(3)}) == 1


def winning_margin(scores: Score, winner: int) -> Fraction:
    assert scores[winner] == max(scores)
    return scores[winner] - sum(scores) / 3


def advance(scores: Score, rates: Score, duration: Fraction) -> Score:
    return tuple(value + duration * rate for value, rate in zip(scores, rates))


def possible_switches(scores: Score, rates: Score, winner: int) -> list[Fraction]:
    durations = []
    for strategy in range(3):
        if strategy == winner:
            continue
        gap = scores[winner] - scores[strategy]
        closing_speed = rates[strategy] - rates[winner]
        assert gap >= 0
        if gap == 0:
            assert closing_speed < 0
        elif closing_speed > 0:
            durations.append(gap / closing_speed)
    return durations


def check_hard_carrier(row: Table, column: Table) -> None:
    row_scores = (Fraction(0), Fraction(0), Fraction(-16, 7))
    column_scores = (Fraction(0), Fraction(-32, 7), Fraction(-1))
    start_row, start_column = row_scores, column_scores
    word = ((1, 0), (1, 1), (2, 1), (2, 2), (0, 2), (0, 0))
    expected_margins = tuple(
        (Fraction(a), Fraction(b)) for a, b in (
            ("16/21", "13/7"), ("48/7", "283/63"), ("256/21", "208/7"),
            ("768/7", "4528/63"), ("4096/21", "3328/7"), ("12288/7", "72448/63"),
        )
    )
    total_time = Fraction(0)
    for index, ((i, j), margins) in enumerate(zip(word, expected_margins)):
        row_rates = tuple(row[k][j] for k in range(3))
        column_rates = tuple(column[h][i] for h in range(3))
        events = (
            possible_switches(row_scores, row_rates, i)
            + possible_switches(column_scores, column_rates, j)
        )
        duration = min(events)
        assert duration > 0 and events.count(duration) == 1
        next_row = advance(row_scores, row_rates, duration)
        next_column = advance(column_scores, column_rates, duration)
        assert min(winning_margin(scores, i) for scores in (row_scores, next_row)) == margins[0]
        assert min(winning_margin(scores, j) for scores in (column_scores, next_column)) == margins[1]
        next_i, next_j = word[(index + 1) % len(word)]
        assert next_row[next_i] == max(next_row)
        assert next_column[next_j] == max(next_column)
        row_scores, column_scores = next_row, next_column
        total_time += duration

    assert total_time == 5616
    assert all(value - row_scores[0] == 4096 * initial
               for value, initial in zip(row_scores, start_row))
    assert all(value - column_scores[0] == 4096 * initial
               for value, initial in zip(column_scores, start_column))
    assert min(min(pair) for pair in expected_margins) == Fraction(16, 21)


def check_release_bounds() -> None:
    """Check strict rational slack in the simultaneous terminal bootstrap."""
    assert Fraction(4) + 6000 + Fraction(6000, 2047) < 10000
    assert (1 - Fraction(1, 8)) * (2 * Fraction(1, 8) - 1) + Fraction(1, 8) < -Fraction(1, 2)
    assert -3 * Fraction(1, 2) + Fraction(1, 4) < 0
    assert Fraction(2**17, 16) - 6004 == 2188


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    row, column = payoff_tables()
    check_nash_tables(row, column)
    check_hard_carrier(row, column)
    check_release_bounds()
    logging.info("Carrier supports, six hard leg margins, scale return, and release slack pass.")


if __name__ == "__main__":
    main()
