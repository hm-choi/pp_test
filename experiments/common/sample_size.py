"""Per-group sample size of the two-sided two-sample test of means.

A priori power analysis with the normal approximation (equal group sizes):
n = ceil(2 (z_{1-alpha/2} + z_{1-beta})^2 / d^2), d Cohen's effect size.
"""

import math
from statistics import NormalDist

EFFECT_SIZE = 0.2  # Cohen's d, small
POWER = 0.8  # 1 - beta


def sample_size(alpha, effect_size=EFFECT_SIZE, power=POWER):

    z = NormalDist().inv_cdf
    return math.ceil(2.0 * (z(1.0 - alpha / 2.0) + z(power)) ** 2 / effect_size ** 2)
