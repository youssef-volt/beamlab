"""Euler-Bernoulli beam elements: static deflection, reactions, and natural frequencies.

Two nodes per element, two degrees of freedom per node (deflection and slope), cubic Hermite shape
functions. That choice matters for what this package can claim: with a uniform section and a load
applied at a node, the finite-element answer for the deflection is exact, not approximate, because
the exact solution of the uniform beam equation is a cubic and the interpolation contains every
cubic. The frequencies are a different matter - the mass is lumped consistently but the mode shapes
are still cubics - so those converge with mesh size and the convergence rate is measured here rather
than assumed.

Everything is SI: metres, newtons, kilograms, seconds.
"""
import math

import numpy as np

#: element stiffness, for a length L and bending stiffness EI
def element_stiffness(EI: float, L: float) -> np.ndarray:
    return EI / L ** 3 * np.array([
        [12.0, 6.0 * L, -12.0, 6.0 * L],
        [6.0 * L, 4.0 * L * L, -6.0 * L, 2.0 * L * L],
        [-12.0, -6.0 * L, 12.0, -6.0 * L],
        [6.0 * L, 2.0 * L * L, -6.0 * L, 4.0 * L * L],
    ])


def element_mass(mass_per_m: float, L: float) -> np.ndarray:
    """The consistent mass matrix: the same shape functions as the stiffness, integrated."""
    return mass_per_m * L / 420.0 * np.array([
        [156.0, 22.0 * L, 54.0, -13.0 * L],
        [22.0 * L, 4.0 * L * L, 13.0 * L, -3.0 * L * L],
        [54.0, 13.0 * L, 156.0, -22.0 * L],
        [-13.0 * L, -3.0 * L * L, -22.0 * L, 4.0 * L * L],
    ])


def assemble(n_elements: int, length_m: float, EI: float, mass_per_m: float):
    """Global stiffness and mass matrices for a uniform beam of ``n_elements`` elements."""
    if n_elements < 1:
        raise ValueError("a beam needs at least one element")
    L = length_m / n_elements
    ndof = 2 * (n_elements + 1)
    K = np.zeros((ndof, ndof))
    M = np.zeros((ndof, ndof))
    ke = element_stiffness(EI, L)
    me = element_mass(mass_per_m, L)
    for e in range(n_elements):
        dofs = [2 * e, 2 * e + 1, 2 * e + 2, 2 * e + 3]
        for a in range(4):
            for b in range(4):
                K[dofs[a], dofs[b]] += ke[a, b]
                M[dofs[a], dofs[b]] += me[a, b]
    return K, M


#: the support conditions this package offers: the fixed degrees of freedom of a beam of n elements
def fixed_dofs(n_elements: int, support: str):
    """Which degrees of freedom the support takes away.

    ``cantilever`` clamps deflection and slope at the root. ``simply_supported`` pins deflection at
    both ends and leaves the slopes free, which is the case with a closed-form frequency series that
    has no root in the transcendental equation.
    """
    last = 2 * n_elements
    if support == "cantilever":
        return [0, 1]
    if support == "simply_supported":
        return [0, last]
    raise ValueError("support must be 'cantilever' or 'simply_supported'")


def static_tip_load(n_elements: int, length_m: float, EI: float, mass_per_m: float, load_n: float,
                    support: str = "cantilever"):
    """Deflection and rotation along the beam under a transverse load at the free end."""
    K, M = assemble(n_elements, length_m, EI, mass_per_m)
    ndof = K.shape[0]
    f = np.zeros(ndof)
    f[-2] = load_n                      # the last node's deflection degree of freedom
    fixed = fixed_dofs(n_elements, support)
    free = [d for d in range(ndof) if d not in fixed]
    u = np.zeros(ndof)
    u[free] = np.linalg.solve(K[np.ix_(free, free)], f[free])
    reactions = K @ u - f
    x = np.linspace(0.0, length_m, n_elements + 1)
    return {"x_m": x, "deflection_m": u[0::2], "slope_rad": u[1::2],
            "tip_deflection_m": float(u[-2]),
            "root_reaction_n": float(reactions[0]), "root_moment_nm": float(reactions[1]),
            "free_dofs": free}


def frequencies(n_elements: int, length_m: float, EI: float, mass_per_m: float, n_modes: int = 3,
                support: str = "cantilever"):
    """Natural frequencies in Hz from the generalised eigenproblem, supports applied by row/column."""
    K, M = assemble(n_elements, length_m, EI, mass_per_m)
    fixed = fixed_dofs(n_elements, support)
    free = [d for d in range(K.shape[0]) if d not in fixed]
    Kf = K[np.ix_(free, free)]
    Mf = M[np.ix_(free, free)]
    # Mf is symmetric positive definite; eigh on the symmetric pair via a Cholesky reduction
    Lc = np.linalg.cholesky(Mf)
    A = np.linalg.solve(Lc, np.linalg.solve(Lc, Kf).T)
    A = 0.5 * (A + A.T)
    w2 = np.linalg.eigvalsh(A)[:n_modes]
    return [float(math.sqrt(max(w, 0.0)) / (2.0 * math.pi)) for w in w2]


#: the exact roots for the two supports this package offers, so a test can compare against them
EXACT_ROOTS = {
    "cantilever": (1.875104068711961, 4.694091132974174, 7.854757438237613),
    "simply_supported": (math.pi, 2.0 * math.pi, 3.0 * math.pi),
}


def exact_frequencies(length_m: float, EI: float, mass_per_m: float, support: str = "cantilever",
                      n_modes: int = 3):
    """The closed-form frequencies of the uniform beam, in Hz.

    ``f_i = (beta_i^2 / 2 pi) * sqrt(EI / (rho A L^4))`` with the roots of the support's own
    characteristic equation, which is the answer the finite-element model has to approach.
    """
    scale = math.sqrt(EI / (mass_per_m * length_m ** 4)) / (2.0 * math.pi)
    return [float(r ** 2 * scale) for r in EXACT_ROOTS[support][:n_modes]]


def exact_tip_deflection(length_m: float, EI: float, load_n: float) -> float:
    """PL^3 / 3EI, the cantilever tip deflection the element model should reproduce exactly."""
    return load_n * length_m ** 3 / (3.0 * EI)


def convergence(length_m: float, EI: float, mass_per_m: float, elements=(2, 4, 8, 16, 32, 64),
                support: str = "cantilever"):
    """How the first frequency closes on the closed form as the mesh is refined.

    Returns one row per mesh with the error in the first mode and the observed order against the
    previous row, so the claim "second order" is measured on this mesh rather than quoted.
    """
    rows = []
    previous = None
    exact = exact_frequencies(length_m, EI, mass_per_m, support, 1)[0]
    for n in elements:
        f1 = frequencies(n, length_m, EI, mass_per_m, 1, support)[0]
        err = abs(f1 - exact) / exact
        order = None
        if previous is not None and err > 0.0 and previous[1] > 0.0:
            order = math.log(previous[1] / err) / math.log(n / previous[0])
        rows.append({"elements": n, "f1_hz": f1, "exact_hz": exact, "error_pct": 100.0 * err,
                     "order": order})
        previous = (n, err)
    return rows


def bracket_sweep(width_m: float, thicknesses, length_m: float, load_n: float, E_pa: float,
                  density_kg_m3: float):
    """Stiffness, mass and first frequency of the same bracket as its thickness changes.

    This is the trade the package exists to show: mass per length rises with the thickness, the
    second moment rises with its cube, so the tip deflection falls as t^-3 while the mass rises as t.
    """
    rows = []
    for t in thicknesses:
        sec = __import__("beamlab.section", fromlist=["rectangle"]).rectangle(
            width_m, t, density_kg_m3)
        EI = E_pa * sec["I_m4"]
        tip = exact_tip_deflection(length_m, EI, load_n)
        f1 = exact_frequencies(length_m, EI, sec["mass_per_m"], "cantilever", 1)[0]
        rows.append({"thickness_m": t, "mass_kg": sec["mass_per_m"] * length_m,
                     "I_m4": sec["I_m4"], "EI_nm2": EI, "tip_deflection_m": tip,
                     "f1_hz": f1,
                     "stiffness_per_kg": 1.0 / (tip * sec["mass_per_m"] * length_m)})
    return rows


def equal_mass_sweep(target_mass_kg: float, length_m: float, depths, load_n: float, E_pa: float,
                     density_kg_m3: float):
    """The same bracket mass spent on a deeper, narrower section instead of a wider, thinner one.

    With the mass fixed, ``rho * w * t`` is fixed, so the width falls as the depth rises and the
    second moment ``w t^3 / 12`` rises as the square of the depth: at equal mass the material wants
    to be as far from the neutral axis as it can get. This is the trade the fixed-width sweep cannot
    show, and it is the one that decides a bracket.
    """
    from . import section as section_mod
    rows = []
    mass_per_m = target_mass_kg / length_m
    for t in depths:
        width = mass_per_m / (density_kg_m3 * t)
        sec = section_mod.rectangle(width, t, density_kg_m3)
        EI = E_pa * sec["I_m4"]
        rows.append({"thickness_m": t, "width_m": width, "mass_kg": target_mass_kg,
                     "I_m4": sec["I_m4"],
                     "tip_deflection_m": exact_tip_deflection(length_m, EI, load_n),
                     "f1_hz": exact_frequencies(length_m, EI, sec["mass_per_m"], "cantilever", 1)[0]})
    return rows
