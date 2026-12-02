"""Check the exact constants for using the existing HALT row as target."""

import logging
from sympy import Rational as Q


def verify() -> None:
    minimum_core_mass = Q(99, 100)
    ordinary_payoff_ratio = Q(1, 16)
    temporary_pointwise_ratio = Q(1, 20)
    pulse_ratio = Q(1024)

    # Ratios are in units of the suppression payoff S.
    assert minimum_core_mass*(1-ordinary_payoff_ratio)-temporary_pointwise_ratio > Q(7, 10)
    assert pulse_ratio*(Q(1, 2**20)+Q(1, 1024)) < Q(3, 2)
    assert 8*Q(7, 10)-Q(3, 2) > 4
    assert 2+13*(1+ordinary_payoff_ratio+temporary_pointwise_ratio) < 17
    assert minimum_core_mass*(pulse_ratio/2-1-ordinary_payoff_ratio)-temporary_pointwise_ratio > 500
    assert minimum_core_mass*(pulse_ratio/2-ordinary_payoff_ratio)-temporary_pointwise_ratio > 500
    assert Q(17, 500) < Q(1, 24) < Q(1, 8)
    assert 64*(15*Q(7, 10)-Q(1, 16)) > 1
    ordinary_rows = 33-1
    ordinary_columns = 32-1
    assert (ordinary_rows, ordinary_columns+1) == (32, 32)
    assert (ordinary_rows+1, ordinary_columns+2) == (33, 33)
    logging.info("Preterminal and latch constants verified. Fixed 32×32, loaded 33×33.")


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    verify()
