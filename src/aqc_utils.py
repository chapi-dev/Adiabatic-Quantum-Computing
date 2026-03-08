"""
Adiabatic Quantum Computing — Shared Utilities
================================================

This module provides reusable functions for constructing Hamiltonians,
performing adiabatic time evolution, and visualizing results across
all notebooks in this repository.
"""

import numpy as np
from scipy.linalg import expm, eigh
import matplotlib.pyplot as plt
from itertools import product
from typing import Callable


# ============================================================
# Pauli matrices and common operators
# ============================================================

I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)


def tensor(*matrices):
    """Compute the Kronecker (tensor) product of a sequence of matrices."""
    result = matrices[0]
    for m in matrices[1:]:
        result = np.kron(result, m)
    return result


def operator_on_qubit(op, qubit_index, n_qubits):
    """
    Place a single-qubit operator `op` on `qubit_index` within an
    n_qubits system (tensor product with identity on all other qubits).

    Parameters
    ----------
    op : ndarray (2x2)
    qubit_index : int (0-indexed)
    n_qubits : int

    Returns
    -------
    ndarray (2^n x 2^n)
    """
    ops = [I2] * n_qubits
    ops[qubit_index] = op
    return tensor(*ops)


# ============================================================
# Hamiltonian constructors
# ============================================================

def build_mixer_hamiltonian(n_qubits):
    """
    Build the standard mixer (driver) Hamiltonian:
        H_0 = sum_{k=0}^{n-1} X_k

    This is the transverse-field Hamiltonian whose ground state
    is the uniform superposition |+...+>.

    Parameters
    ----------
    n_qubits : int

    Returns
    -------
    H0 : ndarray (2^n x 2^n)
    """
    dim = 2 ** n_qubits
    H0 = np.zeros((dim, dim), dtype=complex)
    for k in range(n_qubits):
        H0 += operator_on_qubit(X, k, n_qubits)
    return H0


def build_diagonal_hamiltonian(cost_function, n_qubits):
    """
    Build a diagonal problem Hamiltonian:
        H_1 = sum_x h(x) |x><x|

    Parameters
    ----------
    cost_function : callable
        h(x) where x is a tuple/list of 0s and 1s, returns a real number.
    n_qubits : int

    Returns
    -------
    H1 : ndarray (2^n x 2^n)
    """
    dim = 2 ** n_qubits
    diag = np.zeros(dim)
    for i in range(dim):
        bits = tuple(int(b) for b in format(i, f'0{n_qubits}b'))
        diag[i] = cost_function(bits)
    return np.diag(diag).astype(complex)


def build_grover_hamiltonians(n_qubits, marked_state):
    """
    Build Hamiltonians for the unstructured search problem:
        H_1 = I - |w><w|
        H_0 = I - |s><s|   where |s> = (1/sqrt(N)) sum |x>

    Parameters
    ----------
    n_qubits : int
    marked_state : int
        Index of the marked state w.

    Returns
    -------
    H0, H1 : ndarray
    """
    dim = 2 ** n_qubits
    # H1 = I - |w><w|
    w = np.zeros(dim, dtype=complex)
    w[marked_state] = 1.0
    H1 = np.eye(dim, dtype=complex) - np.outer(w, w.conj())
    # H0 = I - |s><s|
    s = np.ones(dim, dtype=complex) / np.sqrt(dim)
    H0 = np.eye(dim, dtype=complex) - np.outer(s, s.conj())
    return H0, H1


# ============================================================
# 3-SAT specific utilities
# ============================================================

def clause_cost(x, clause):
    """
    Evaluate a single 3-SAT clause on assignment x.

    Parameters
    ----------
    x : tuple of int
        Variable assignment (0 or 1).
    clause : list of (int, bool)
        Each element is (variable_index, is_negated).
        Example: [(0, False), (1, True), (3, False)] means x0 ∨ ¬x1 ∨ x3.

    Returns
    -------
    int : 0 if clause is satisfied, 1 otherwise.
    """
    for var_idx, negated in clause:
        val = x[var_idx]
        literal = (1 - val) if negated else val
        if literal == 1:
            return 0  # clause satisfied
    return 1  # clause not satisfied


def sat_cost(x, clauses):
    """
    Evaluate the total 3-SAT cost function:
        h(x) = sum_c h_c(x)

    Parameters
    ----------
    x : tuple of int
    clauses : list of clauses

    Returns
    -------
    int : number of unsatisfied clauses.
    """
    return sum(clause_cost(x, c) for c in clauses)


# ============================================================
# Graph problem utilities (MIS, MaxCut)
# ============================================================

def mis_cost(subset_bits, adjacency_matrix):
    """
    MIS cost function:
        h(S) = n  if S is not independent
        h(S) = n - |S|  otherwise

    Parameters
    ----------
    subset_bits : tuple of int
        Binary indicator for each vertex (1 = in subset S).
    adjacency_matrix : ndarray (n x n)

    Returns
    -------
    int
    """
    n = len(subset_bits)
    # Check independence
    for i in range(n):
        if subset_bits[i] == 0:
            continue
        for j in range(i + 1, n):
            if subset_bits[j] == 1 and adjacency_matrix[i, j] == 1:
                return n  # Not independent
    return n - sum(subset_bits)


def maxcut_cost(partition_bits, adjacency_matrix):
    """
    MaxCut cost function:
        h(S) = n^2 - |E(S)|

    where E(S) is the set of edges crossing the cut (S, V\S).

    Parameters
    ----------
    partition_bits : tuple of int
        Binary indicator: 0 = in S, 1 = in S_bar.
    adjacency_matrix : ndarray (n x n)

    Returns
    -------
    int
    """
    n = len(partition_bits)
    cut_edges = 0
    for i in range(n):
        for j in range(i + 1, n):
            if adjacency_matrix[i, j] == 1:
                if partition_bits[i] != partition_bits[j]:
                    cut_edges += 1
    return n * n - cut_edges


# ============================================================
# Adiabatic evolution
# ============================================================

def interpolated_hamiltonian(H0, H1, s, schedule=None):
    """
    Compute the interpolated Hamiltonian at parameter s ∈ [0, 1].
        H(s) = (1 - f(s)) H0 + f(s) H1

    Parameters
    ----------
    H0, H1 : ndarray
    s : float in [0, 1]
    schedule : callable or None
        f(s) mapping [0,1] → [0,1]. If None, linear: f(s) = s.

    Returns
    -------
    ndarray
    """
    f = schedule(s) if schedule is not None else s
    return (1 - f) * H0 + f * H1


def compute_spectrum(H0, H1, s_values, schedule=None, n_eigenvalues=None):
    """
    Compute the energy spectrum of H(s) for a range of s values.

    Parameters
    ----------
    H0, H1 : ndarray (D x D)
    s_values : array-like
    schedule : callable or None
    n_eigenvalues : int or None
        If given, return only the lowest n eigenvalues.

    Returns
    -------
    energies : ndarray (len(s_values), n_eigenvalues or D)
    """
    D = H0.shape[0]
    n_eig = n_eigenvalues if n_eigenvalues else D
    energies = np.zeros((len(s_values), n_eig))
    for i, s in enumerate(s_values):
        H = interpolated_hamiltonian(H0, H1, s, schedule)
        evals = eigh(H, eigvals_only=True)
        energies[i, :] = evals[:n_eig]
    return energies


def compute_spectral_gap(H0, H1, s_values, schedule=None):
    """
    Compute the spectral gap Δ(s) = E_1(s) - E_0(s) as a function of s.

    Returns
    -------
    gaps : ndarray of shape (len(s_values),)
    min_gap : float
    min_gap_s : float (the s value where the minimum gap occurs)
    """
    energies = compute_spectrum(H0, H1, s_values, schedule, n_eigenvalues=2)
    gaps = energies[:, 1] - energies[:, 0]
    min_idx = np.argmin(gaps)
    return gaps, gaps[min_idx], s_values[min_idx]


def adiabatic_evolution(H0, H1, T, n_steps, schedule=None, return_history=False):
    """
    Simulate adiabatic evolution via Trotterized time stepping:
        |Ψ(t+dt)> = exp(-i H(t) dt) |Ψ(t)>

    starting from the ground state of H(s=0).

    Parameters
    ----------
    H0, H1 : ndarray (D x D)
    T : float
        Total evolution time.
    n_steps : int
        Number of Trotter steps.
    schedule : callable or None
        Interpolation schedule f(s) with s = t/T.
    return_history : bool
        If True, return the state at each step.

    Returns
    -------
    psi_final : ndarray (D,)
    history : list of ndarray (only if return_history=True)
    """
    D = H0.shape[0]
    dt = T / n_steps

    # Start in ground state of H(s=0)
    H_init = interpolated_hamiltonian(H0, H1, 0.0, schedule)
    evals, evecs = eigh(H_init)
    psi = evecs[:, 0].astype(complex)

    history = [psi.copy()] if return_history else None

    for step in range(n_steps):
        s = (step + 0.5) / n_steps  # midpoint rule
        H = interpolated_hamiltonian(H0, H1, s, schedule)
        U = expm(-1j * H * dt)
        psi = U @ psi

        if return_history:
            history.append(psi.copy())

    if return_history:
        return psi, history
    return psi


def adiabatic_evolution_split(H0, H1, n_steps, schedule=None, return_history=False):
    """
    Simulate adiabatic evolution using the split-operator (Suzuki–Trotter)
    decomposition:

        U_h = exp(-i (1 - f(t)) H0 Δ) · exp(-i f(t) H1 Δ)

    Parameters
    ----------
    H0, H1 : ndarray (D x D)
    n_steps : int (k in the lecture notation)
    schedule : callable or None
        f(t) where t ∈ [0,1]. If None, linear f(t)=t.
    return_history : bool

    Returns
    -------
    psi_final : ndarray (D,)
    history : list (only if return_history=True)
    """
    D = H0.shape[0]
    delta = 1.0 / np.sqrt(n_steps)  # Step size Δ = 1/√k (linear schedule default)

    # Start in ground state of H0
    evals, evecs = eigh(H0)
    psi = evecs[:, 0].astype(complex)

    history = [psi.copy()] if return_history else None

    for h in range(1, n_steps + 1):
        t = h / n_steps
        f_t = schedule(t) if schedule is not None else t
        U0 = expm(-1j * (1 - f_t) * H0 * delta)
        U1 = expm(-1j * f_t * H1 * delta)
        U = U0 @ U1
        psi = U @ psi

        if return_history:
            history.append(psi.copy())

    if return_history:
        return psi, history
    return psi


# ============================================================
# Analysis utilities
# ============================================================

def success_probability(psi, target_state_index):
    """
    Compute |<target|psi>|^2.

    Parameters
    ----------
    psi : ndarray (D,)
    target_state_index : int

    Returns
    -------
    float
    """
    return float(np.abs(psi[target_state_index]) ** 2)


def ground_state_overlap(psi, H):
    """
    Compute |<E_0|psi>|^2, where |E_0> is the ground state of H.

    Parameters
    ----------
    psi : ndarray (D,)
    H : ndarray (D x D)

    Returns
    -------
    float
    """
    evals, evecs = eigh(H)
    ground = evecs[:, 0]
    return float(np.abs(np.dot(ground.conj(), psi)) ** 2)


def brute_force_minimize(cost_function, n_bits):
    """
    Find the global minimum of a cost function by exhaustive search.

    Parameters
    ----------
    cost_function : callable
        Maps a tuple of n bits → cost (real number).
    n_bits : int

    Returns
    -------
    min_cost : int/float
    min_assignments : list of tuples
        All assignments achieving the minimum.
    all_costs : dict mapping assignment → cost
    """
    all_costs = {}
    min_cost = float('inf')
    min_assignments = []

    for bits in product(range(2), repeat=n_bits):
        cost = cost_function(bits)
        all_costs[bits] = cost
        if cost < min_cost:
            min_cost = cost
            min_assignments = [bits]
        elif cost == min_cost:
            min_assignments.append(bits)

    return min_cost, min_assignments, all_costs


# ============================================================
# Interpolation schedules
# ============================================================

def linear_schedule(t):
    """f(t) = t"""
    return t


def quadratic1_schedule(t):
    """f(t) = t^2"""
    return t ** 2


def quadratic2_schedule(t):
    """f(t) = 2t - t^2"""
    return 2 * t - t ** 2


def cubic_schedule(t):
    """f(t) = 1.92t - 2.665t^2 + 1.782t^3"""
    return 1.92 * t - 2.665 * t ** 2 + 1.782 * t ** 3


SCHEDULES = {
    'linear': linear_schedule,
    'quadratic1': quadratic1_schedule,
    'quadratic2': quadratic2_schedule,
    'cubic': cubic_schedule,
}


# ============================================================
# Visualization helpers
# ============================================================

def plot_spectrum(H0, H1, s_values=None, schedule=None, n_eigenvalues=6,
                  title="Energy Spectrum", ax=None):
    """
    Plot the energy spectrum E_k(s) as a function of the interpolation parameter s.
    """
    if s_values is None:
        s_values = np.linspace(0, 1, 200)
    energies = compute_spectrum(H0, H1, s_values, schedule, n_eigenvalues)

    if ax is None:
        fig, ax = plt.subplots(figsize=(10, 6))

    for k in range(energies.shape[1]):
        label = f"$E_{k}(s)$"
        ax.plot(s_values, energies[:, k], label=label,
                linewidth=2.5 if k == 0 else 1.0,
                color='tab:blue' if k == 0 else None,
                alpha=1.0 if k <= 1 else 0.5)

    ax.set_xlabel("Interpolation parameter $s$", fontsize=13)
    ax.set_ylabel("Energy", fontsize=13)
    ax.set_title(title, fontsize=14)
    ax.legend(fontsize=10)
    ax.grid(True, alpha=0.3)
    return ax


def plot_gap(H0, H1, s_values=None, schedule=None, title="Spectral Gap", ax=None):
    """
    Plot the spectral gap Δ(s) = E_1(s) - E_0(s).
    """
    if s_values is None:
        s_values = np.linspace(0, 1, 200)
    gaps, min_gap, min_s = compute_spectral_gap(H0, H1, s_values, schedule)

    if ax is None:
        fig, ax = plt.subplots(figsize=(10, 5))

    ax.plot(s_values, gaps, 'b-', linewidth=2, label=r"$\Delta(s) = E_1(s) - E_0(s)$")
    ax.axhline(y=min_gap, color='r', linestyle='--', alpha=0.5,
               label=f"$\\Delta_{{\\min}} = {min_gap:.4f}$ at $s = {min_s:.3f}$")
    ax.plot(min_s, min_gap, 'ro', markersize=8)

    ax.set_xlabel("Interpolation parameter $s$", fontsize=13)
    ax.set_ylabel(r"$\Delta(s)$", fontsize=13)
    ax.set_title(title, fontsize=14)
    ax.legend(fontsize=11)
    ax.grid(True, alpha=0.3)
    return ax


def plot_cost_landscape(cost_function, n_bits, title="Cost Landscape", ax=None):
    """
    Plot the cost h(x) for all 2^n assignments as a bar chart.
    """
    _, _, all_costs = brute_force_minimize(cost_function, n_bits)

    if ax is None:
        fig, ax = plt.subplots(figsize=(max(10, 2 ** n_bits * 0.4), 5))

    labels = [''.join(str(b) for b in bits) for bits in all_costs.keys()]
    values = list(all_costs.values())
    min_val = min(values)

    colors = ['tab:green' if v == min_val else 'tab:blue' for v in values]
    ax.bar(range(len(values)), values, color=colors, alpha=0.8)
    ax.set_xticks(range(len(values)))
    ax.set_xticklabels(labels, rotation=90, fontsize=8)
    ax.set_xlabel("Assignment $x$", fontsize=12)
    ax.set_ylabel("$h(x)$", fontsize=12)
    ax.set_title(title, fontsize=14)
    ax.grid(True, alpha=0.3, axis='y')
    return ax


def plot_success_vs_time(H0, H1, target_idx, T_values, n_steps_func=None,
                         schedule=None, title="Success Probability vs. Runtime"):
    """
    Plot the probability of measuring the target state as a function of total runtime T.

    Parameters
    ----------
    n_steps_func : callable or None
        Maps T → number of Trotter steps. Default: int(10*T).
    """
    if n_steps_func is None:
        n_steps_func = lambda T: max(int(10 * T), 10)

    probs = []
    for T in T_values:
        n_steps = n_steps_func(T)
        psi = adiabatic_evolution(H0, H1, T, n_steps, schedule)
        p = success_probability(psi, target_idx)
        probs.append(p)

    fig, ax = plt.subplots(figsize=(10, 5))
    ax.plot(T_values, probs, 'b-o', markersize=4, linewidth=1.5)
    ax.axhline(y=1.0, color='g', linestyle='--', alpha=0.3)
    ax.set_xlabel("Total runtime $T$", fontsize=13)
    ax.set_ylabel("Success probability $|\\langle \\text{target} | \\Psi(T) \\rangle|^2$", fontsize=13)
    ax.set_title(title, fontsize=14)
    ax.set_ylim(-0.05, 1.05)
    ax.grid(True, alpha=0.3)
    return fig, ax
