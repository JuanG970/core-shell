"""
core_shell_sim — CsPbBr3/PbS core/shell nanoparticle simulation package.
"""

from .materials import Eg_PbS, build_material_profile
from .hamiltonian import build_hamiltonian
from .solver import solve_states
from .probabilities import calculate_probabilities
from .plotting import plot_results

__all__ = [
    "Eg_PbS",
    "build_material_profile",
    "build_hamiltonian",
    "solve_states",
    "calculate_probabilities",
    "plot_results",
]
