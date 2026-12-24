"""Where the carriers are, and how much they overlap."""

import numpy as np

from .materials import CORE, EXTERIOR, SHELL


def region_probabilities(state):
    """Probability of finding the carrier in the core, the shell and outside."""
    return {
        name: float(state.probability[state.region == code].sum())
        for name, code in (("core", CORE), ("shell", SHELL), ("exterior", EXTERIOR))
    }


def overlap(electron, hole):
    """|integral psi_e psi_h dV|^2 for two ground states on the same mesh."""
    return float(np.sum(np.sqrt(electron.probability * hole.probability)) ** 2)
