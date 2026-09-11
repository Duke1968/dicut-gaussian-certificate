#!/usr/bin/env python3
"""Exact rational audit for the certified two-type directed test."""

from decimal import Decimal, getcontext
from fractions import Fraction as F


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


pi_a = F(1, 10**6)
pi_b = 1 - pi_a
q_a = F(2289, 5000)
q_b = F(933, 10000)

w_aa = F(1493, 10000)
w_ba = F(6627, 10000)
w_bb = F(1880, 10000)
w_ab = F(0)

p_aa = F(73, 500) * q_a * q_a
p_ba = F(0)
p_bb = F(0)


def atoms(q_s: F, q_t: F, p_st: F) -> tuple[F, F, F, F]:
    return p_st, q_s - p_st, q_t - p_st, 1 - q_s - q_t + p_st


for label, q_s, q_t, p_st in (
    ("AA", q_a, q_a, p_aa),
    ("BA", q_b, q_a, p_ba),
    ("BB", q_b, q_b, p_bb),
):
    pair_atoms = atoms(q_s, q_t, p_st)
    require(sum(pair_atoms) == 1, f"{label} atoms do not sum to one")
    require(all(x >= 0 for x in pair_atoms), f"{label} has a negative atom")

require(pi_a + pi_b == 1, "type masses do not sum to one")
require(w_aa + w_ba + w_bb + w_ab == 1, "test weights do not sum to one")

rho_aa = (p_aa - q_a * q_a) / (q_a * (1 - q_a))
rho_bb = (p_bb - q_b * q_b) / (q_b * (1 - q_b))
rho_ba_sq = (q_b * q_a) ** 2 / (
    q_b * (1 - q_b) * q_a * (1 - q_a)
)

require(rho_aa == -F(977403, 1355500), "AA correlation mismatch")
require(rho_bb == -F(933, 9067), "BB correlation mismatch")
require(rho_ba_sq == F(2135637, 24580637), "BA squared correlation mismatch")

mu = pi_a * q_a + pi_b * q_b
completeness = w_aa * (q_a - p_aa) + w_ba * q_b + w_bb * q_b
beta = F(58213, 10**6)
lam = F(64713, 100000)
soundness = beta + lam * mu
ratio = soundness / completeness
independent = (
    w_aa * q_a * (1 - q_a)
    + w_ba * q_b * (1 - q_a)
    + w_bb * q_b * (1 - q_b)
)
losing_half_yes = (completeness + independent) / 2

require(mu == F(186600729, 2000000000), "density mismatch")
require(completeness == F(17893931095731, 125000000000000), "completeness mismatch")
require(soundness == F(23718092975777, 200000000000000), "soundness mismatch")
require(ratio == F(118590464878885, 143151448765848), "ratio mismatch")
require(independent == F(8648717847, 100000000000), "independent value mismatch")
require(soundness > losing_half_yes, "losing-half diagnostic should have no gap")

# Exact checks for the two binary64 constants discussed in Appendix A.
beta_binary = F.from_float(58213.0 / 1000000.0)
beta_overshoot = beta_binary - beta
require(F(0) < beta_overshoot < F(9, 10**19), "binary64 beta bound mismatch")

quad_exact = F(16) * F(151, 200) ** 3 / (12 * 4000**2)
quad_binary = F.from_float(16.0 * (151.0 / 200.0) ** 3 / (12.0 * 4000**2))
quad_deficit = quad_exact - quad_binary
require(F(0) < quad_deficit < F(2, 10**24), "binary64 quadrature deficit mismatch")

recorded_margin = F.from_float(8.4277705231228239e-09)
require(
    recorded_margin > beta_overshoot + F(7, 10**18),
    "recorded pruning margin does not dominate target rounding",
)

getcontext().prec = 40


def decimal(x: F) -> Decimal:
    return Decimal(x.numerator) / Decimal(x.denominator)


print("EXACT PARAMETER AUDIT PASSED")
for name, value in (
    ("density", mu),
    ("completeness", completeness),
    ("soundness", soundness),
    ("hardness ratio", ratio),
    ("independent value", independent),
    ("losing-half yes-value", losing_half_yes),
    ("2S/(C+I)", 2 * soundness / (completeness + independent)),
    ("binary64 beta excess", beta_overshoot),
    ("quadrature deficit", quad_deficit),
):
    print(f"{name:24s} {value} = {decimal(value)}")
