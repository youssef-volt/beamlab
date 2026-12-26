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
import textwrap

import numpy as np

#: element stiffness, for a length L and bending stiffness EI
def element_stiffness(EI: float, L: float) -> np.ndarray:
    return EI / L ** 3 * np.array([
        [12.0, 6.0 * L, -12.0, 6.0 * L],
        [6.0 * L, 4.0 * L * L, -6.0 * L, 2.0 * L * L],
        [-12.0, -6.0 * L, 12.0, -6.0 * L],
        [6.0 * L, 2.0 * L * L, -6.0 * L, 4.0 * L * L],
    ])


def element_stiffness_timoshenko(EI: float, shear_ga_n: float, L: float) -> np.ndarray:
    """Element stiffness with the section free to shear, for a shear rigidity ``kGA``.

    The element above assumes plane sections stay normal to the neutral axis, which is the
    assumption a stubby beam breaks. Give the element a shear rigidity and the transverse
    displacement splits into a bending part and a shear part; eliminating the shear strain at the
    element level leaves the same four degrees of freedom with one parameter,

        Phi = 12 EI / (kGA L^2),

    the bending terms scaled by 1/(1+Phi) and the slope terms shifted by Phi. For a uniform element
    with a nodal load this matrix is exact for the static deflection of a Timoshenko beam, which is
    what makes it an element rather than another correction on an Euler-Bernoulli shape.

    The form is Davis, Henshell and Warburton, "A Timoshenko beam element", Journal of Sound and
    Vibration 22(4) 475-487 (1972), whose stiffness matrix is printed as

        EI / (L (L^2 + 12 beta)) * [[12, 6L, -12, 6L], [6L, 4L^2 + 12 beta, -6L, 2L^2 - 12 beta],
                                    [-12, -6L, 12, -6L], [6L, 2L^2 - 12 beta, -6L, 4L^2 + 12 beta]]

    with ``beta = EI / (kGA)``; since ``Phi = 12 beta / L^2`` the two are the same matrix, and the
    suite checks it entry by entry rather than by inspection. Their consistent mass matrix is
    ``element_mass_timoshenko``, built from the same static solution: pass ``timoshenko_mass=True``
    to ``assemble`` or ``frequencies`` to pair the element with it, which is what makes the higher
    modes converge to the exact series rather than below it.
    """
    phi = 12.0 * EI / (shear_ga_n * L * L)
    d = EI / (L ** 3 * (1.0 + phi))
    return d * np.array([
        [12.0, 6.0 * L, -12.0, 6.0 * L],
        [6.0 * L, (4.0 + phi) * L * L, -6.0 * L, (2.0 - phi) * L * L],
        [-12.0, -6.0 * L, 12.0, -6.0 * L],
        [6.0 * L, (2.0 - phi) * L * L, -6.0 * L, (4.0 + phi) * L * L],
    ])


def element_mass(mass_per_m: float, L: float) -> np.ndarray:
    """The consistent mass matrix: the same shape functions as the stiffness, integrated."""
    return mass_per_m * L / 420.0 * np.array([
        [156.0, 22.0 * L, 54.0, -13.0 * L],
        [22.0 * L, 4.0 * L * L, 13.0 * L, -3.0 * L * L],
        [54.0, 13.0 * L, 156.0, -22.0 * L],
        [-13.0 * L, -3.0 * L * L, -22.0 * L, 4.0 * L * L],
    ])


def element_mass_rotary(rotary_per_m: float, L: float) -> np.ndarray:
    """The rotary-inertia part of the consistent mass matrix, for one element.

    A rotating cross-section carries kinetic energy in its own spin as well as in its translation,
    and the Euler-Bernoulli mass matrix above leaves that out. The term is the same Hermite
    interpolation applied to the section rotation, integrated: ``rotary_per_m`` is rho*I, the mass
    moment of inertia per unit length, so the entries that couple the slope degrees of freedom come
    out in kg m^2 and the ones that couple a deflection to a slope in kg m.

    This is the other half of Timoshenko. The shear half is still the Rayleigh correction further
    down, which holds the Euler-Bernoulli shape fixed; this half is in the eigenproblem itself.
    """
    return rotary_per_m / (30.0 * L) * np.array([
        [36.0, 3.0 * L, -36.0, 3.0 * L],
        [3.0 * L, 4.0 * L * L, -3.0 * L, -1.0 * L * L],
        [-36.0, -3.0 * L, 36.0, -3.0 * L],
        [3.0 * L, -1.0 * L * L, -3.0 * L, 4.0 * L * L],
    ])


def element_mass_timoshenko(mass_per_m: float, rotary_per_m: float, EI: float,
                            shear_ga_n: float, L: float, quadrature: int = 40) -> np.ndarray:
    """The consistent mass matrix that belongs to the shear-flexible element, by quadrature.

    Davis, Henshell and Warburton give this matrix as ``rho A [X]^-T [H] [X]^-1`` from their own
    equations rather than in closed form, so it is built here the way they build it: their static
    solution gives the transverse displacement and the cross-section rotation as functions of the
    four end displacements,

        w(x)  = a1 x^3/(6EI) + a2 x^2/(2EI) + a3 x - a1 x/(kGA) + a4
        th(x) = a1 x^2/(2EI) + a2 x/EI + a3,

    with ``[X]`` the map from those constants to the end displacements and ``[H]`` the kinetic energy
    integrated along the element. Here ``[X]^-1`` is taken once and the two shape functions are
    integrated by Gauss quadrature, which is the same matrix without printing it.

    The shape functions satisfy the interpolation condition exactly - each returns one at the end
    displacement it belongs to and zero at the others - and the suite checks that, because it is what
    a wrong ``[X]`` would break.
    """
    X = np.array([
        [0.0, 0.0, 0.0, 1.0],
        [0.0, 0.0, 1.0, 0.0],
        [L ** 3 / (6.0 * EI) - L / shear_ga_n, L * L / (2.0 * EI), L, 1.0],
        [L * L / (2.0 * EI), L / EI, 1.0, 0.0],
    ])
    Xi = np.linalg.inv(X)
    xs, ws = np.polynomial.legendre.leggauss(quadrature)
    xs = 0.5 * L * (xs + 1.0)
    ws = 0.5 * L * ws
    M = np.zeros((4, 4))
    for x, wgt in zip(xs, ws):
        nw = np.array([x ** 3 / (6.0 * EI) - x / shear_ga_n, x * x / (2.0 * EI), x, 1.0]) @ Xi
        nth = np.array([x * x / (2.0 * EI), x / EI, 1.0, 0.0]) @ Xi
        M += wgt * (mass_per_m * np.outer(nw, nw) + rotary_per_m * np.outer(nth, nth))
    return M


def assemble(n_elements: int, length_m: float, EI: float, mass_per_m: float,
             tip_mass_kg: float = 0.0, payload_mass_kg: float = 0.0,
             payload_node: int | None = None, rotary_per_m: float = 0.0,
             shear_ga_n: float = 0.0, timoshenko_mass: bool = False, tip_offset_m: float = 0.0,
             bolt_spring_nm_per_rad: float = 0.0, payload_offset_m: float = 0.0):
    """Global stiffness and mass matrices for a uniform beam of ``n_elements`` elements.

    ``tip_mass_kg`` is a point mass at the free end: it is added to the transverse degree of
    freedom of the last node and nothing else, which is what a motor or a payload bolted to the end
    of a bracket looks like to a first mode.

    ``payload_mass_kg`` is a point mass somewhere inside the span, added to the transverse degree of
    freedom of ``payload_node``. It has to land on a node, which is why it is given as a node index
    rather than a length: a lumped mass between two nodes is an approximation of its own, and the
    payload section measures what a mesh that puts a node under the payload does against the two
    cases that do have a closed form.
    """
    if n_elements < 1:
        raise ValueError("a beam needs at least one element")
    if bolt_spring_nm_per_rad > 0.0:
        if not (tip_mass_kg > 0.0 and tip_offset_m > 0.0):
            raise ValueError("a bolt spring needs a payload with rotary inertia to hang off it")
    L = length_m / n_elements
    ndof = 2 * (n_elements + 1) + (1 if bolt_spring_nm_per_rad > 0.0 else 0)
    K = np.zeros((ndof, ndof))
    M = np.zeros((ndof, ndof))
    ke = element_stiffness_timoshenko(EI, shear_ga_n, L) if shear_ga_n else element_stiffness(EI, L)
    if shear_ga_n and timoshenko_mass:
        # the mass that belongs to the shear-flexible stiffness: the paper's consistent matrix
        me = element_mass_timoshenko(mass_per_m, rotary_per_m, EI, shear_ga_n, L)
    else:
        me = element_mass(mass_per_m, L)
        if rotary_per_m:
            me = me + element_mass_rotary(rotary_per_m, L)
    for e in range(n_elements):
        dofs = [2 * e, 2 * e + 1, 2 * e + 2, 2 * e + 3]
        for a in range(4):
            for b in range(4):
                K[dofs[a], dofs[b]] += ke[a, b]
                M[dofs[a], dofs[b]] += me[a, b]
    if tip_mass_kg:
        M[2 * n_elements, 2 * n_elements] += tip_mass_kg
        if tip_offset_m:
            # a payload whose centre of mass sits off the neutral axis brings rotary inertia with it:
            # I = m h^2 about the tip node. Bolted rigidly it lands on the tip's own rotational
            # degree of freedom; through a bolt spring the payload turns on a degree of freedom of
            # its own and the spring ties the two together, which is the serial compliance a real
            # joint has and a rigid clamp does not.
            #: the kinetic energy of a point mass whose centre of mass sits h off the axis is
            #: 1/2 m (w_dot + h theta_dot)^2: the mass, the coupling and the rotary inertia, in one
            #: 2x2 block. This carried the rotary term alone until 25 December, which dropped the
            #: coupling - the larger of the two wherever the slope is comparable to the deflection
            #: over h - and made every offset in the table below about a third of what it is.
            h = tip_offset_m
            w_tip = 2 * n_elements
            beam_rot = 2 * n_elements + 1
            if bolt_spring_nm_per_rad > 0.0:
                payload_rot = ndof - 1
                k = bolt_spring_nm_per_rad
                K[beam_rot, beam_rot] += k
                K[payload_rot, payload_rot] += k
                K[beam_rot, payload_rot] -= k
                K[payload_rot, beam_rot] -= k
                M[w_tip, payload_rot] += tip_mass_kg * h
                M[payload_rot, w_tip] += tip_mass_kg * h
                M[payload_rot, payload_rot] += tip_mass_kg * h * h
            else:
                M[w_tip, beam_rot] += tip_mass_kg * h
                M[beam_rot, w_tip] += tip_mass_kg * h
                M[beam_rot, beam_rot] += tip_mass_kg * h * h
    if payload_mass_kg:
        if payload_node is None:
            raise ValueError("a payload mass needs the node it sits on")
        if not 0 <= int(payload_node) <= n_elements:
            raise ValueError("the payload node is outside the beam")
        node = int(payload_node)
        M[2 * node, 2 * node] += payload_mass_kg
        if payload_offset_m:
            #: an interior payload with its centre of mass h off the neutral axis moves with the
            #: node's translation and its slope together: the kinetic energy of a point mass there
            #: is 1/2 m (w_dot + h theta_dot)^2, which is a full 2x2 block - the mass, the coupling
            #: and the rotary inertia - and not the rotary term alone.
            h = payload_offset_m
            M[2 * node, 2 * node + 1] += payload_mass_kg * h
            M[2 * node + 1, 2 * node] += payload_mass_kg * h
            M[2 * node + 1, 2 * node + 1] += payload_mass_kg * h * h
    return K, M


#: the support conditions this package offers: the fixed degrees of freedom of a beam of n elements
def element_geometric_stiffness(axial_n: float, L: float) -> np.ndarray:
    """The geometric stiffness of one element under a tensile axial load ``axial_n``.

    A tensile load stiffens a beam and a compressive one softens it; the first frequency falls to zero
    at the load that buckles it. This is the standard consistent matrix for a two-node beam element,
    the same shape as the elastic one with ``P/L`` in place of ``EI/L^3``.
    """
    c = axial_n / (30.0 * L)
    return c * np.array([
        [36.0, 3.0 * L, -36.0, 3.0 * L],
        [3.0 * L, 4.0 * L * L, -3.0 * L, -L * L],
        [-36.0, -3.0 * L, 36.0, -3.0 * L],
        [3.0 * L, -L * L, -3.0 * L, 4.0 * L * L],
    ])


def buckling_load(n_elements: int, length_m: float, EI: float, support: str = "cantilever"):
    """The axial load at which the first frequency reaches zero, found by bisection on it.

    ``frequencies`` with an axial load added to the stiffness gives a frequency that falls as the load
    rises; the load where it reaches zero is the buckling load, and the closed form for a cantilever is
    ``pi^2 EI / (4 L^2)``.
    """
    def first_f(compression):
        # compression is a negative axial load: it softens the beam until the mode reaches zero
        return frequencies(n_elements, length_m, EI, 1.0, 1, support=support,
                           axial_load_n=-compression)[0]

    lo, hi = 0.0, 4.0 * math.pi ** 2 * EI / length_m ** 2
    if first_f(hi) > 0.0:
        return None
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if first_f(mid) > 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def exact_buckling_load(length_m: float, EI: float, support: str = "cantilever") -> float:
    """Euler's load: pi^2 EI / (4 L^2) for a cantilever, pi^2 EI / L^2 for a pinned-pinned column."""
    factor = 0.25 if support == "cantilever" else 1.0
    return factor * math.pi ** 2 * EI / length_m ** 2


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


def consistent_udl_load(n_elements: int, length_m: float, w_n_per_m: float):
    """The nodal load a uniformly distributed load becomes, as a vector of consistent forces.

    A UDL of ``w`` over an element of length L is statically equivalent to wL/2 at each end plus
    wL^2/12 at each end in the rotational degree of freedom, with the two moments opposite in sign.
    Assembling that consistently is what makes the cubic element's nodal answer exact for this load
    rather than merely convergent, which is the claim the distributed-load section measures.
    """
    ndof = 2 * (n_elements + 1)
    f = np.zeros(ndof)
    L = length_m / n_elements
    for e in range(n_elements):
        dofs = [2 * e, 2 * e + 1, 2 * e + 2, 2 * e + 3]
        fe = np.array([w_n_per_m * L / 2.0, w_n_per_m * L * L / 12.0,
                       w_n_per_m * L / 2.0, -w_n_per_m * L * L / 12.0])
        f[dofs] += fe
    return f


def static_udl(n_elements: int, length_m: float, EI: float, mass_per_m: float,
               w_n_per_m: float, support: str = "cantilever"):
    """Deflection along the beam under a uniformly distributed load."""
    K, _ = assemble(n_elements, length_m, EI, mass_per_m)
    f = consistent_udl_load(n_elements, length_m, w_n_per_m)
    fixed = fixed_dofs(n_elements, support)
    free = [d for d in range(K.shape[0]) if d not in fixed]
    u = np.zeros(K.shape[0])
    u[free] = np.linalg.solve(K[np.ix_(free, free)], f[free])
    x = np.linspace(0.0, length_m, n_elements + 1)
    return {"x_m": x, "deflection_m": u[0::2], "slope_rad": u[1::2],
            "tip_deflection_m": float(u[-2])}


def exact_udl_tip_deflection(length_m: float, EI: float, w_n_per_m: float) -> float:
    """wL^4 / 8EI, the cantilever's tip deflection under a uniform load."""
    return w_n_per_m * length_m ** 4 / (8.0 * EI)


def udl_sweep(length_m: float, EI: float, mass_per_m: float, w_n_per_m: float,
              element_counts=(1, 2, 4, 8, 16)):
    """Tip deflection under a UDL against the closed form, element count by element count."""
    exact = exact_udl_tip_deflection(length_m, EI, w_n_per_m)
    rows = []
    for n in element_counts:
        tip = static_udl(n, length_m, EI, mass_per_m, w_n_per_m)["tip_deflection_m"]
        rows.append({"n_elements": n, "tip_m": tip, "exact_m": exact,
                     "error_pct": 100.0 * (tip - exact) / exact})
    return rows


def exact_udl_deflection(length_m: float, EI: float, w_n_per_m: float, x: float) -> float:
    """The cantilever's deflection under a uniform load at a point x: w x^2 (6L^2 - 4Lx + x^2) / 24EI."""
    return w_n_per_m * x * x * (6.0 * length_m ** 2 - 4.0 * length_m * x + x * x) / (24.0 * EI)


def _hermite(x0: float, x1: float, d0: float, s0: float, d1: float, s1: float, x: float) -> float:
    """The element's own shape functions, which is what the model says between its nodes."""
    h = x1 - x0
    t = (x - x0) / h
    return ((2 * t ** 3 - 3 * t ** 2 + 1) * d0 + (t ** 3 - 2 * t ** 2 + t) * h * s0
            + (-2 * t ** 3 + 3 * t ** 2) * d1 + (t ** 3 - t ** 2) * h * s1)


def udl_field_error(length_m: float, EI: float, mass_per_m: float, w_n_per_m: float,
                    element_counts=(1, 2, 4, 8)):
    """Nodal answer against the closed form, and the answer between the nodes against it too.

    A uniform beam under a consistent nodal load gives the exact nodal deflections at any element
    count - the element is exact at its nodes for this load - so the interesting number is the one
    between them, where the cubic shape function cannot follow the quartic curve.
    """
    exact_tip = exact_udl_tip_deflection(length_m, EI, w_n_per_m)
    rows = []
    for n in element_counts:
        res = static_udl(n, length_m, EI, mass_per_m, w_n_per_m)
        xs, ds, ss = res["x_m"], res["deflection_m"], res["slope_rad"]
        mid = 0.5 * (xs[0] + xs[1])
        interp = _hermite(xs[0], xs[1], ds[0], ss[0], ds[1], ss[1], mid)
        exact_mid = exact_udl_deflection(length_m, EI, w_n_per_m, mid)
        rows.append({"n_elements": n, "tip_m": res["tip_deflection_m"], "exact_m": exact_tip,
                     "tip_error_pct": 100.0 * (res["tip_deflection_m"] - exact_tip) / exact_tip,
                     "mid_m": interp, "mid_exact_m": exact_mid,
                     "mid_error_pct": 100.0 * (interp - exact_mid) / exact_mid})
    return rows


def point_load_vector(n_elements: int, length_m: float, load_n: float, at_m: float):
    """A point load at any station, carried to the four degrees of freedom of the element holding it.

    A nodal load is exact: the element's nodal answer is the closed form when the load sits on a node.
    A load inside an element has no node to sit on, so it is spread over that element's four shape
    functions, which is the consistent load for a point force. Inside the element the exact solution
    has a kink and the cubic shape function does not, so the spread is not exact - how far off it is
    is what ``point_load_sweep`` measures.
    """
    h = length_m / n_elements
    e = min(int(at_m / h), n_elements - 1)
    t = (at_m - e * h) / h
    n1 = 2 * t ** 3 - 3 * t ** 2 + 1
    n2 = (t ** 3 - 2 * t ** 2 + t) * h
    n3 = -2 * t ** 3 + 3 * t ** 2
    n4 = (t ** 3 - t ** 2) * h
    f = np.zeros(2 * (n_elements + 1))
    f[[2 * e, 2 * e + 1, 2 * e + 2, 2 * e + 3]] += load_n * np.array([n1, n2, n3, n4])
    return f


def exact_point_load_deflection(length_m: float, EI: float, load_n: float, a_m: float,
                                x: float) -> float:
    """The cantilever's closed form under a load at a: P x^2 (3a - x) / 6EI below it, and
    P a^2 (3x - a) / 6EI above it."""
    if x <= a_m:
        return load_n * x * x * (3.0 * a_m - x) / (6.0 * EI)
    return load_n * a_m * a_m * (3.0 * x - a_m) / (6.0 * EI)


def static_point_load(n_elements: int, length_m: float, EI: float, mass_per_m: float,
                      load_n: float, at_m: float, support: str = "cantilever"):
    """Deflection along the beam under a transverse load at any station, node or not."""
    K, M = assemble(n_elements, length_m, EI, mass_per_m)
    ndof = K.shape[0]
    f = point_load_vector(n_elements, length_m, load_n, at_m)
    fixed = fixed_dofs(n_elements, support)
    free = [d for d in range(ndof) if d not in fixed]
    u = np.zeros(ndof)
    u[free] = np.linalg.solve(K[np.ix_(free, free)], f[free])
    x = np.linspace(0.0, length_m, n_elements + 1)
    return {"x_m": x, "deflection_m": u[0::2], "slope_rad": u[1::2],
            "tip_deflection_m": float(u[-2]), "free_dofs": free}


def point_load_sweep(length_m: float, EI: float, mass_per_m: float, load_n: float,
                     at_fraction: float = 0.3,
                     element_counts=(1, 2, 4, 5, 8, 10, 16, 20, 32, 64)):
    """A load that is not on a node, against the closed form, mesh by mesh.

    The exactness claim in this package is about polynomial loads assembled consistently. A point
    load inside an element is not polynomial there, so the claim does not reach it, and the question
    is how much that costs and how it falls. The meshes where the load station falls on a node are
    the control: those have to be exact to rounding, or the sweep is measuring something else.
    """
    a = at_fraction * length_m
    exact_tip = exact_point_load_deflection(length_m, EI, load_n, a, length_m)
    exact_at_load = exact_point_load_deflection(length_m, EI, load_n, a, a)
    rows = []
    for n in element_counts:
        res = static_point_load(n, length_m, EI, mass_per_m, load_n, a)
        xs, ds = res["x_m"], res["deflection_m"]
        i = int(np.argmin(np.abs(xs - a)))
        on_node = abs(xs[i] - a) < 1e-12
        at_load = float(ds[i]) if on_node else float(_hermite(
            xs[i], xs[i + 1], ds[i], res["slope_rad"][i], ds[i + 1], res["slope_rad"][i + 1], a))
        rows.append({"n_elements": n, "on_node": bool(on_node),
                     "tip_error_pct": 100.0 * (res["tip_deflection_m"] - exact_tip) / exact_tip,
                     "at_load_error_pct": 100.0 * (at_load - exact_at_load) / exact_at_load})
    return rows


def point_load_position_sweep(length_m: float, EI: float, mass_per_m: float, load_n: float,
                              n_elements: int = 8,
                              fractions=(0.20, 0.2125, 0.225, 0.2375, 0.25, 0.2625, 0.275,
                                         0.2875, 0.30)):
    """The same mesh, the load walked across one element: the error is about where it sits.

    Refining the mesh is one way to shrink the field error; the other half of the story is that at a
    fixed mesh the error depends on the load's position inside its own element, so a table indexed by
    element count alone hides it. Element 1 of an eight-element mesh spans 0.25L to 0.375L, so this
    walk crosses the node at a quarter of the span.
    """
    rows = []
    for f in fractions:
        r = point_load_sweep(length_m, EI, mass_per_m, load_n, at_fraction=f,
                             element_counts=(n_elements,))[0]
        rows.append({"fraction": f, "on_node": r["on_node"],
                     "at_load_error_pct": r["at_load_error_pct"],
                     "tip_error_pct": r["tip_error_pct"]})
    return rows


def point_load_position_markdown(rows, n_elements: int) -> str:
    lines = ["| load at, of the span | on a node | error under the load | tip error |",
             "| ---: | :---: | ---: | ---: |"]
    for r in rows:
        lines.append("| %.4f | %s | %s | %s |" % (
            r["fraction"], "yes" if r["on_node"] else "no",
            _pct(r["at_load_error_pct"]), _pct(r["tip_error_pct"])))
    return "\n".join(lines)


def _pct(v: float) -> str:
    """A percentage with its sign, except on zero: a signed zero reads as noise, not as a number."""
    return "0.000%" if abs(v) < 5e-4 else "%+.3f%%" % v


def point_load_markdown(rows) -> str:
    lines = ["| elements | load on a node | tip error | error under the load |",
             "| ---: | :---: | ---: | ---: |"]
    for r in rows:
        lines.append("| %d | %s | %s | %s |" % (
            r["n_elements"], "yes" if r["on_node"] else "no",
            _pct(r["tip_error_pct"]), _pct(r["at_load_error_pct"])))
    return "\n".join(lines)


def frequencies(n_elements: int, length_m: float, EI: float, mass_per_m: float, n_modes: int = 3,
                support: str = "cantilever", tip_mass_kg: float = 0.0,
                payload_mass_kg: float = 0.0, payload_node: int | None = None,
                root_spring_nm_per_rad: float = 0.0, axial_load_n: float = 0.0,
                rotary_per_m: float = 0.0, shear_ga_n: float = 0.0,
                timoshenko_mass: bool = False, tip_offset_m: float = 0.0,
                bolt_spring_nm_per_rad: float = 0.0, pin_nodes=(), payload_offset_m: float = 0.0):
    """Natural frequencies in Hz from the generalised eigenproblem, supports applied by row/column.

    ``root_spring_nm_per_rad`` replaces the clamped root's rigid slope with a rotational spring, which
    is what a bolted joint is: the deflection stays zero, the slope does not. Zero means the ideal
    clamp every other table uses.
    """
    K, M = assemble(n_elements, length_m, EI, mass_per_m, tip_mass_kg, payload_mass_kg,
                    payload_node, rotary_per_m, shear_ga_n, timoshenko_mass,
                    tip_offset_m=tip_offset_m, bolt_spring_nm_per_rad=bolt_spring_nm_per_rad,
                    payload_offset_m=payload_offset_m)
    if axial_load_n:
        L = length_m / n_elements
        for e in range(n_elements):
            dofs = [2 * e, 2 * e + 1, 2 * e + 2, 2 * e + 3]
            kg = element_geometric_stiffness(axial_load_n, L)
            for a in range(4):
                for b in range(4):
                    K[dofs[a], dofs[b]] += kg[a, b]
    if root_spring_nm_per_rad > 0.0:
        # the root's slope is a spring to ground, not a fixed degree of freedom
        K[1, 1] += root_spring_nm_per_rad
        fixed = [0] if support == "cantilever" else fixed_dofs(n_elements, support)
    else:
        fixed = fixed_dofs(n_elements, support)
    # an extra support that pins deflection at a node and leaves the slope free: the Limits say a
    # support in the middle of the span makes the answer approximate everywhere, and this is how it
    # is represented at all - the mesh has to put a node under it
    for i in pin_nodes:
        if not 0 <= i <= n_elements:
            raise ValueError("a pin has to sit on a node of this mesh")
        if 2 * i not in fixed:
            fixed = list(fixed) + [2 * i]
    free = [d for d in range(K.shape[0]) if d not in fixed]
    Kf = K[np.ix_(free, free)]
    Mf = M[np.ix_(free, free)]
    # Mf is symmetric positive definite; eigh on the symmetric pair via a Cholesky reduction
    Lc = np.linalg.cholesky(Mf)
    A = np.linalg.solve(Lc, np.linalg.solve(Lc, Kf).T)
    A = 0.5 * (A + A.T)
    w2 = np.linalg.eigvalsh(A)[:n_modes]
    return [float(math.sqrt(max(w, 0.0)) / (2.0 * math.pi)) for w in w2]


MIDPIN_START = "<!-- midpin:start -->"
MIDPIN_END = "<!-- midpin:end -->"


def mid_pin_rows(length_m: float = 0.25, EI: float = 298.08, mass_per_m: float = 0.972,
                 elements=(4, 8, 16, 32)):
    """A support in the middle of the span, which the mesh has to be able to hold.

    The Limits say a support in the middle makes the answer approximate everywhere. It is worse than
    that: a pin is a node, so a mesh that has no node at the support cannot represent it at all, and
    the nearest node is where the pin ends up. Two things are measured here. The first is a control
    that the pin is really a pin: a simply supported beam with an extra pin at mid-span has its modes
    exactly four times the simply supported ones, because every mode of that beam is a half-wave or a
    whole wave of the span between two supports, so the exact answer is known and the model has to
    land on it. The second is the case the Limits name - a clamped root with a pin at mid-span, which
    has no closed form here - reported against mesh refinement, and with the pin snapped to the
    nearest node for the element counts that cannot hold one at the middle.
    """
    ss_exact = exact_frequencies(length_m, EI, mass_per_m, "simply_supported", 1)[0]
    rows = []
    for n in elements:
        mid = n // 2
        # the control: simply supported, plus a pin at mid-span, exact at four times the SS series
        f_ctrl = frequencies(n, length_m, EI, mass_per_m, 1, "simply_supported",
                             pin_nodes=(mid,))[0]
        # the Limits' case: clamped root, pin at mid-span
        f_clamped = frequencies(n, length_m, EI, mass_per_m, 1, "cantilever", pin_nodes=(mid,))[0]
        rows.append({"n_elements": n, "pin_node": mid, "pin_x_m": length_m * mid / n,
                     "on_mid": 2 * mid == n, "control_hz": f_ctrl,
                     "control_exact_hz": 4.0 * ss_exact,
                     "control_error_pct": 100.0 * (f_ctrl - 4.0 * ss_exact) / (4.0 * ss_exact),
                     "clamped_hz": f_clamped})
    return rows


def mid_pin_markdown(rows):
    out = [MIDPIN_START,
           "| elements | pin node | pin at | at mid-span | pinned-pinned control | exact, 4x the "
           "SS series | control error | clamped root, pinned mid-span |",
           "| ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |"]
    for r in rows:
        out.append("| %d | %d | %.1f mm | %s | %.2f Hz | %.2f Hz | %+.3f%% | %.2f Hz |" % (
            r["n_elements"], r["pin_node"], 1000.0 * r["pin_x_m"],
            "yes" if r["on_mid"] else "no", r["control_hz"], r["control_exact_hz"],
            r["control_error_pct"], r["clamped_hz"]))
    out.append(MIDPIN_END)
    return "\n".join(out)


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


def _tip_mass_characteristic(lam: float, mu: float) -> float:
    return (1.0 + math.cos(lam) * math.cosh(lam)
            + lam * mu * (math.cos(lam) * math.sinh(lam) - math.sin(lam) * math.cosh(lam)))


def exact_tip_mass_frequencies(length_m: float, EI: float, mass_per_m: float,
                               tip_mass_kg: float, n_modes: int = 3):
    """The closed form for a cantilever carrying a point mass at its free end.

    The characteristic equation is

        1 + cos(lam) cosh(lam) + lam mu (cos(lam) sinh(lam) - sin(lam) cosh(lam)) = 0

    with ``mu = M / (m L)`` the tip mass as a fraction of the beam's own mass, and the frequency is
    ``f = (lam^2 / 2 pi) sqrt(EI / (m L^4))``. At ``mu = 0`` it collapses to ``1 + cos cosh = 0``,
    whose first root is 1.8751. The roots are found by bisection on the sign changes of that
    function, which is the independent answer the element model has to approach.
    """
    if mass_per_m <= 0.0:
        raise ValueError("mass per length must be positive")
    if tip_mass_kg < 0.0:
        raise ValueError("a tip mass cannot be negative")
    mu = tip_mass_kg / (mass_per_m * length_m)
    scale = math.sqrt(EI / (mass_per_m * length_m ** 4)) / (2.0 * math.pi)
    roots = []
    step = 0.01
    lam = step
    prev = _tip_mass_characteristic(lam, mu)
    while len(roots) < n_modes and lam < 80.0:
        nxt = lam + step
        val = _tip_mass_characteristic(nxt, mu)
        if prev == 0.0:
            roots.append(lam)
        elif prev * val < 0.0:
            lo, hi = lam, nxt
            f_lo = prev
            for _ in range(200):
                mid = 0.5 * (lo + hi)
                f_mid = _tip_mass_characteristic(mid, mu)
                if f_lo * f_mid <= 0.0:
                    hi = mid
                else:
                    lo, f_lo = mid, f_mid
            roots.append(0.5 * (lo + hi))
        lam, prev = nxt, val
    return [float(r ** 2 * scale) for r in roots[:n_modes]]


def tip_mass_sweep(length_m: float, EI: float, mass_per_m: float,
                   mus=(0.0, 0.1, 0.25, 0.5, 1.0, 2.0, 5.0), n_elements: int = 32):
    """First mode against the tip mass, element model beside the closed form."""
    beam_mass = mass_per_m * length_m
    rows = []
    for mu in mus:
        tip = mu * beam_mass
        f1 = frequencies(n_elements, length_m, EI, mass_per_m, 1, "cantilever", tip_mass_kg=tip)[0]
        coarse = frequencies(4, length_m, EI, mass_per_m, 1, "cantilever", tip_mass_kg=tip)[0]
        exact = exact_tip_mass_frequencies(length_m, EI, mass_per_m, tip, 1)[0]
        rows.append({"mu": float(mu), "tip_mass_kg": float(tip), "f1_hz": float(f1),
                     "f1_4el_hz": float(coarse), "exact_hz": float(exact),
                     "error_pct": float(100.0 * (f1 - exact) / exact),
                     "error_4el_pct": float(100.0 * (coarse - exact) / exact)})
    return rows


#: payload offsets above the neutral axis the rotary-inertia assumption is priced at, m
TIP_OFFSETS = (0.0, 0.01, 0.02, 0.05, 0.10)


def tip_offset_sweep(length_m: float = 0.25, EI: float = 70.0, mass_per_m: float = 1.2,
                     tip_mass_kg: float = 0.1, offsets=TIP_OFFSETS, n_elements: int = 32):
    """First mode against how far the payload's centre of mass sits off the neutral axis.

    The Limits say the tip mass is a point mass with no rotary inertia and no offset. An offset is
    rotary inertia: a payload of mass m whose centre of mass sits h off the axis brings m h^2 with
    it, and the element model takes it on the rotational degree of freedom at the tip. What it is
    worth depends on the payload and the beam, so this measures it rather than asserting it is small.
    """
    rows = []
    for h in offsets:
        f1 = frequencies(n_elements, length_m, EI, mass_per_m, 1, "cantilever",
                         tip_mass_kg=tip_mass_kg, tip_offset_m=h)[0]
        rows.append({"offset_m": float(h), "f1_hz": float(f1),
                     "drop_pct": float(100.0 * (f1 / frequencies(n_elements, length_m, EI,
                                                                  mass_per_m, 1, "cantilever",
                                                                  tip_mass_kg=tip_mass_kg)[0] - 1.0))})
    return rows


#: bolt-joint rotational stiffnesses the tip payload is priced at, N m/rad. The beam's own tip
#: rotational stiffness is about 4 EI / L = 4770 N m/rad here, so the soft end of this list is a joint
#: an order of magnitude more compliant than the beam it holds, and the stiff end is a solid bolted
#: face.
BOLT_SPRINGS = (10.0, 30.0, 100.0, 300.0, 1000.0, 3000.0, 1e4, 1e5)


def bolt_sweep(length_m: float = 0.25, EI: float = 298.08, mass_per_m: float = 0.972,
               tip_mass_kg: float = 0.1, offset_m: float = 0.10, ks=BOLT_SPRINGS,
               n_elements: int = 32):
    """The first two modes against the stiffness of the joint that holds the payload on.

    The Limits say the payload has "no bolt compliance between it and the beam". This puts a
    rotational spring there: the payload turns on a degree of freedom of its own, with its own
    rotary inertia m h^2, and the spring ties it to the beam's tip slope. The rigid limit is the
    published model, so the first row has to be the 86.37 Hz the offset table already quotes - that
    is the check the first attempt at this failed.
    """
    rows = []
    rigid = frequencies(n_elements, length_m, EI, mass_per_m, 1, "cantilever",
                        tip_mass_kg=tip_mass_kg, tip_offset_m=offset_m)[0]
    for k in ks:
        f1, f2 = frequencies(n_elements, length_m, EI, mass_per_m, 2, "cantilever",
                             tip_mass_kg=tip_mass_kg, tip_offset_m=offset_m,
                             bolt_spring_nm_per_rad=k)
        rows.append({"k_nm_per_rad": float(k), "f1_hz": float(f1), "f2_hz": float(f2),
                     "drop_pct": float(100.0 * (f1 / rigid - 1.0)),
                     "joint_over_beam": float(k / (4.0 * EI / length_m))})
    return rows


def bolt_markdown(rows, rigid_hz: float) -> str:
    out = ["| bolt-joint stiffness | over the beam's own 4EI/L | first mode | against a rigid joint | second mode |",
           "| ---: | ---: | ---: | ---: | ---: |"]
    for r in rows:
        out.append("| %.0f N m/rad | %.3f | %.2f Hz | %+.1f%% | %.1f Hz |" % (
            r["k_nm_per_rad"], r["joint_over_beam"], r["f1_hz"], r["drop_pct"], r["f2_hz"]))
    out.append("")
    out.append("A rigid joint gives %.2f Hz, which is the offset table's own number." % rigid_hz)
    return "\n".join(out)


def tip_offset_markdown(rows) -> str:
    out = ["| payload centre of mass | first mode | against on-axis |",
           "| ---: | ---: | ---: |"]
    for r in rows:
        out.append("| %.0f mm | %.2f Hz | %+.1f%% |" % (
            1000.0 * r["offset_m"], r["f1_hz"], r["drop_pct"]))
    return "\n".join(out)


def payload_sweep(length_m: float, EI: float, mass_per_m: float, payload_mass_kg: float,
                  positions=(0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0),
                  n_elements: int = 20, fine: int = 40):
    """First mode with the same payload moved along the span, against the two cases with a closed form.

    A payload is placed on a node of a ``n_elements`` mesh, so the positions are the fractions k/n
    that land on one. The row at the free end has to reproduce the tip-mass closed form and the row at
    the root has to be the bare beam, which is what makes the middle rows trustworthy: they are the
    same assembly, with the mass in a different place.
    """
    rows = []
    bare = exact_frequencies(length_m, EI, mass_per_m, "cantilever", 1)[0]
    for frac in positions:
        node = int(round(frac * n_elements))
        frac = node / n_elements
        f1 = frequencies(n_elements, length_m, EI, mass_per_m, 1, "cantilever",
                         payload_mass_kg=payload_mass_kg, payload_node=node)[0]
        f1_fine = frequencies(fine, length_m, EI, mass_per_m, 1, "cantilever",
                              payload_mass_kg=payload_mass_kg,
                              payload_node=int(round(frac * fine)))[0]
        exact = None
        if node == n_elements:
            exact = exact_tip_mass_frequencies(length_m, EI, mass_per_m, payload_mass_kg, 1)[0]
        rows.append({"position_frac": float(frac), "f1_hz": float(f1), "f1_fine_hz": float(f1_fine),
                     "bare_hz": float(bare), "exact_hz": None if exact is None else float(exact),
                     "drop_pct": float(100.0 * (bare - f1) / bare),
                     "mesh_gap_pct": float(100.0 * (f1_fine - f1) / f1)})
    return rows


#: meshes the payload's snap error is measured on. The reference is always twice the mesh, where the
#: midpoint of every element is a node.
SNAP_MESHES = (4, 8, 16, 20, 32, 64)


def payload_snap_sweep(length_m: float, EI: float, mass_per_m: float, payload_mass_kg: float,
                       meshes=SNAP_MESHES):
    """What "the mesh has to put a node under it" costs when it does not.

    ``assemble`` takes the payload's node as an index, so a payload at a position that is not a node
    is carried by the nearer one. The payload table above cannot see this: every position there is
    ``k/n`` of both meshes, so both columns agree to six figures and the gap they show is round-off,
    which reads as a mesh that has converged rather than a question that was never asked.

    For each mesh here the payload is put at the midpoint of an element and carried by the node at
    its inner end - half an element, the worst a snap can be - and the first mode is compared with
    the same payload on a mesh of twice the count, where that midpoint is a node and nothing is
    snapped. The control is the same comparison with the payload on a node of both meshes: that is
    the mesh's own convergence, and it is orders of magnitude smaller, which is what makes the snap
    the thing being measured rather than the discretisation.
    """
    rows = []
    for n in meshes:
        control, snap = [], []
        for k in range(1, n):
            on_node = frequencies(n, length_m, EI, mass_per_m, 1, "cantilever",
                                  payload_mass_kg=payload_mass_kg, payload_node=k)[0]
            fine_on_node = frequencies(2 * n, length_m, EI, mass_per_m, 1, "cantilever",
                                       payload_mass_kg=payload_mass_kg, payload_node=2 * k)[0]
            control.append({"frac": k / n, "gap_pct": 100.0 * (fine_on_node - on_node) / on_node})
            at_midpoint = frequencies(2 * n, length_m, EI, mass_per_m, 1, "cantilever",
                                      payload_mass_kg=payload_mass_kg, payload_node=2 * k + 1)[0]
            snap.append({"frac": (k + 0.5) / n,
                         "gap_pct": 100.0 * (at_midpoint - on_node) / on_node})
        worst_control = max(control, key=lambda r: abs(r["gap_pct"]))
        worst_snap = max(snap, key=lambda r: abs(r["gap_pct"]))
        rows.append({"n_elements": n,
                     "control_worst_pct": worst_control["gap_pct"],
                     "control_worst_frac": worst_control["frac"],
                     "snap_worst_pct": worst_snap["gap_pct"],
                     "snap_worst_frac": worst_snap["frac"]})
    return rows


def _signed_round_off(value, places, floor=None):
    """A percentage at the printed precision, with the sign dropped when it prints as zero.

    The first column of the table below is a difference of two nearly equal frequencies, so it lands
    on zero from either side: -0.0001% on one machine and +0.0001% on another is the same claim about
    the beam, and a sign in a table at that size is a statement about the arithmetic. A floor prints
    it as the bound it is.
    """
    text = "%.*f" % (places, value)
    if float(text) == 0.0:
        return "0.%s%%" % ("0" * places)
    if floor is not None and abs(value) < floor:
        return "<%.*f%%" % (places, floor)
    return "%+.*f%%" % (places, value)


def payload_snap_markdown(rows) -> str:
    out = ["| mesh | worst gap, payload on a node | worst gap, payload at an element midpoint |",
           "| ---: | ---: | ---: |"]
    for r in rows:
        out.append("| %d | %s | %s |" % (r["n_elements"],
                                         _signed_round_off(r["control_worst_pct"], 2, floor=0.01),
                                         _signed_round_off(r["snap_worst_pct"], 2)))
    return "\n".join(out)


def rayleigh_fit(f1_hz: float, f2_hz: float, z1: float, z2: float) -> tuple[float, float]:
    """The Rayleigh pair (alpha, beta) that gives damping ratio z at two frequencies.

    Rayleigh damping is ``C = alpha M + beta K``, which is the smallest model that damps both a low
    and a high mode; the ratio it implies at any frequency is ``z = alpha / (2 w) + beta w / 2``.
    Two conditions fix the two constants, and that is exactly why the result is not uniform in
    between or outside them: a pair fitted at two modes is a line in ``1/w`` and ``w``, not a
    constant.
    """
    if not (f1_hz > 0.0 and f2_hz > 0.0) or f1_hz == f2_hz:
        raise ValueError("two distinct positive frequencies")
    w1, w2 = 2.0 * np.pi * f1_hz, 2.0 * np.pi * f2_hz
    a = np.array([[1.0 / (2.0 * w1), w1 / 2.0], [1.0 / (2.0 * w2), w2 / 2.0]])
    alpha, beta = np.linalg.solve(a, np.array([z1, z2], dtype=float))
    return float(alpha), float(beta)


def rayleigh_damping_rows(length_m: float = 0.25, EI: float = 298.08, mass_per_m: float = 0.972,
                          n_elements: int = 32, n_modes: int = 4,
                          fits=((1, 2), (1, 4)), zeta: float = 0.01) -> list[dict]:
    """What a Rayleigh pair fitted at two modes gives at the others, and what damping does to the
    frequency.

    The Limits say the frequency problem is undamped. That is a choice with a price, and the price
    is worth printing: a pair fitted to ``zeta`` at two modes is a straight line in the two Rayleigh
    terms, so the ratio at a mode between them is lower than the fit and the ratio above them is
    higher. The damped frequency is ``f sqrt(1 - z^2)``, which is why the second column is so flat -
    a percent of critical damping moves a frequency by a twentieth of a percent, and the undamped
    eigenproblem is not the approximation that matters here.
    """
    fs = frequencies(n_elements, length_m, EI, mass_per_m, n_modes=n_modes)
    fs = [float(f) for f in fs]
    rows = []
    for m1, m2 in fits:
        alpha, beta = rayleigh_fit(fs[m1 - 1], fs[m2 - 1], zeta, zeta)
        for i, f in enumerate(fs, start=1):
            w = 2.0 * np.pi * f
            z = alpha / (2.0 * w) + beta * w / 2.0
            fd = f * np.sqrt(max(0.0, 1.0 - z * z))
            rows.append({"fit": "%d and %d" % (m1, m2), "mode": i, "f_hz": f, "zeta": z,
                         "f_damped_hz": fd, "shift_pct": 100.0 * (fd / f - 1.0),
                         "alpha": alpha, "beta": beta})
    return rows


def rayleigh_markdown(rows) -> str:
    out = ["| fitted at | mode | undamped | damping ratio | damped | shift |",
           "| --- | ---: | ---: | ---: | ---: | ---: |"]
    for r in rows:
        out.append("| modes %s | %d | %.2f Hz | %.2f%% | %.2f Hz | %+.4f%% |"
                   % (r["fit"], r["mode"], r["f_hz"], 100.0 * r["zeta"], r["f_damped_hz"],
                      r["shift_pct"]))
    return "\n".join(out)


def first_mode_shape(n_elements: int, length_m: float, EI: float, mass_per_m: float,
                     support: str = "cantilever"):
    """Nodal deflections of the first mode, normalised to a unit tip, and the nodal x."""
    K, M = assemble(n_elements, length_m, EI, mass_per_m)
    fixed = fixed_dofs(n_elements, support)
    free = [d for d in range(K.shape[0]) if d not in fixed]
    Kf = K[np.ix_(free, free)]
    Mf = M[np.ix_(free, free)]
    Lc = np.linalg.cholesky(Mf)
    A = np.linalg.solve(Lc, np.linalg.solve(Lc, Kf).T)
    A = 0.5 * (A + A.T)
    w2, vecs = np.linalg.eigh(A)
    shape = np.zeros(K.shape[0])
    shape[free] = np.linalg.solve(Lc.T, vecs[:, 0])
    deflections = shape[0::2]
    peak = np.max(np.abs(deflections))
    if peak > 0:
        deflections = deflections / peak
    return np.linspace(0.0, length_m, n_elements + 1), deflections


def shear_parameter(length_m: float, EI: float, mass_per_m: float, n_elements: int = 64,
                    support: str = "cantilever"):
    """The Rayleigh quotient's shear term, S = int(w3^2) dx / int(w2^2) dx, for the first mode.

    With the Euler-Bernoulli mode shape held fixed, the Timoshenko frequency is
    ``w_T^2 = w_EB^2 / (1 + (EI / (k G A)) S)``, so S is the only thing the mode shape contributes.

    S is the quotient of the shear energy's integrand over the bending one. The shear force is
    ``V = -EI w2'``, so the shear energy is ``int (EI w2')^2 / (k G A) dx`` against a bending energy
    of ``int EI w2^2 dx``: the two powers are the third derivative and the second, which is why S
    comes out in 1/m^2 and multiplies ``EI/(k G A)``, in m^2, to something dimensionless.

    This repository shipped ``int w2^2 / int w^2`` here - the curvature quotient, not the shear one.
    That has units of 1/m^4 and is larger by (beta/L)^2: 6.3 times on this bracket's first mode and
    158 times on a simply supported one, so the shear drops it printed were that far too large. The
    shear section of the README carries the corrected numbers, and the closed-form Timoshenko
    frequency for a simply supported beam is what the correction is now checked against.
    """
    x, w = first_mode_shape(n_elements, length_m, EI, mass_per_m, support)
    return shear_quotient(x, w)


def shear_quotient(x, w) -> float:
    """S = int(w3^2) dx / int(w2^2) dx for one mode shape: what a fixed shape costs in shear."""
    dx = x[1] - x[0]
    w2 = np.gradient(np.gradient(w, dx), dx)
    w3 = np.gradient(w2, dx)
    shear = float(np.trapezoid(w3 * w3, x)) if hasattr(np, "trapezoid") else float(np.trapz(w3 * w3, x))
    bending = float(np.trapezoid(w2 * w2, x)) if hasattr(np, "trapezoid") else float(np.trapz(w2 * w2, x))
    return shear / bending


def timoshenko_frequency(length_m: float, EI: float, mass_per_m: float, E_pa: float,
                         nu: float = 0.33, k_shear: float = 5.0 / 6.0, area_m2: float = 1.0,
                         n_elements: int = 64):
    """First frequency with the shear-flexibility correction, beside the Euler-Bernoulli one."""
    G = E_pa / (2.0 * (1.0 + nu))
    shear = EI / (k_shear * G * area_m2)
    S = shear_parameter(length_m, EI, mass_per_m, n_elements)
    f_eb = frequencies(n_elements, length_m, EI, mass_per_m, 1)[0]
    return {"f_eb_hz": f_eb, "f_timoshenko_hz": f_eb / math.sqrt(1.0 + shear * S),
            "drop_pct": 100.0 * (1.0 - 1.0 / math.sqrt(1.0 + shear * S)),
            "shear_parameter": S, "shear_flexibility": shear}


def root_spring_exact_hz(length_m: float, EI: float, mass_per_m: float,
                         k_nm_per_rad: float) -> float:
    """First frequency of a cantilever on a rotational root spring, solved exactly.

    The element model in this package gets this case right to the mesh, and the closed form a
    designer reaches for is a Dunkerley-style estimate of it. This is the equation that estimate is
    an estimate of. With ``v = A cos bx + B sin bx + C cosh bx + D sinh bx`` and
    ``b^4 = w^2 m / EI``, the root has no deflection and its internal moment is the spring's,
    ``EI v''(0) = -k v'(0)`` - a condition that forces the root slope to zero as ``k`` grows and the
    root moment to zero as it vanishes - and the tip is free, with zero moment and zero shear. The
    determinant of those four conditions vanishes at the natural frequencies; the first root below
    the clamped cantilever's own 1.8751 is the first mode.

    The sign in the spring condition is not a convention to argue about: with the other sign the
    determinant has no root at all below 1.8751, and with this one it reproduces the element model
    at every stiffness in the sweep.
    """
    def determinant(lam):
        beta = lam / length_m
        c, s, ch, sh = math.cos(lam), math.sin(lam), math.cosh(lam), math.sinh(lam)
        rows = np.array([
            [1.0, 0.0, 1.0, 0.0],
            [-EI * beta, -k_nm_per_rad, EI * beta, -k_nm_per_rad],
            [-c, -s, ch, sh],
            [s, -c, sh, ch],
        ])
        return float(np.linalg.det(rows))

    lo, hi = 1.0e-6, 1.8751
    f_lo = determinant(lo)
    if f_lo * determinant(hi) > 0.0:                  # no root: this is not the bracket it is for
        raise ValueError("no first mode below the clamped root at k = %g N m/rad"
                         % k_nm_per_rad)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f_lo * determinant(mid) <= 0.0:
            hi = mid
        else:
            lo, f_lo = mid, determinant(mid)
    lam = 0.5 * (lo + hi)
    return (lam ** 2 / (2.0 * math.pi * length_m ** 2)) * math.sqrt(EI / mass_per_m)


def root_spring_sweep(length_m: float, EI: float, mass_per_m: float,
                      stiffnesses=(1.0e6, 357.0, 178.0, 89.0, 36.0), n_elements: int = 32):
    """First frequency against how soft the bolted root is, beside the ideal clamp and the closed form.

    For a cantilever on a root spring ``k`` the closed form is ``f = f_clamped / sqrt(1 + 3 EI / (k L))``,
    so ``k = 3 EI / L`` halves the squared frequency and takes the first mode to 0.71 of the clamped
    value. The sweep reports the ratio the element model gives beside the ratio the formula gives.
    """
    f_clamped = frequencies(n_elements, length_m, EI, mass_per_m, 1)[0]
    pivot = 3.0 * EI / length_m
    rows = []
    for k in stiffnesses:
        f = frequencies(n_elements, length_m, EI, mass_per_m, 1,
                        root_spring_nm_per_rad=k)[0]
        predicted = f_clamped / math.sqrt(1.0 + 3.0 * EI / (k * length_m))
        exact = root_spring_exact_hz(length_m, EI, mass_per_m, k)
        rows.append({"k_nm_per_rad": k, "k_over_pivot": k / pivot, "f_hz": f,
                     "ratio": f / f_clamped, "predicted_ratio": predicted / f_clamped,
                     "exact_hz": exact, "exact_ratio": exact / f_clamped,
                     "estimate_error_pct": 100.0 * (predicted / exact - 1.0)})
    return {"f_clamped_hz": f_clamped, "pivot_nm_per_rad": pivot, "rows": rows}


def root_spring_markdown(rep):
    lines = ["| root stiffness | against 3EI/L | first mode | of the clamped mode | closed form"
             " | exact | closed form error |",
             "| ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for r in rep["rows"]:
        lines.append("| %.0f N m/rad | %.2fx | %.1f Hz | %.2f | %.2f | %.2f | %+.1f%% |" % (
            r["k_nm_per_rad"], r["k_over_pivot"], r["f_hz"], r["ratio"], r["predicted_ratio"],
            r["exact_ratio"], r["estimate_error_pct"]))
    return "\n".join(lines)


def depth_sweep(length_m: float, width_m: float, density: float, E_pa: float,
                depths_m=(0.008, 0.012, 0.020, 0.030, 0.040, 0.060), nu: float = 0.33):
    """First frequency against the section depth: Euler-Bernoulli and the shear-corrected one."""
    rows = []
    for depth in depths_m:
        area = width_m * depth
        inertia = width_m * depth ** 3 / 12.0
        EI = E_pa * inertia
        mass_per_m = density * area
        out = timoshenko_frequency(length_m, EI, mass_per_m, E_pa, nu=nu, area_m2=area)
        rows.append({"depth_m": depth, "depth_over_length": depth / length_m,
                     "f_eb_hz": out["f_eb_hz"], "f_timoshenko_hz": out["f_timoshenko_hz"],
                     "drop_pct": out["drop_pct"]})
    return rows


def assemble_stepped(n_elements: int, length_m: float, EI_by_element, mass_per_m_by_element):
    """Stiffness and mass for a beam whose section changes from element to element.

    The Limits say every element in a run has the same section and the same modulus. Nothing in the
    element formulation needs that - each element's stiffness is its own EI over its own length - so
    this assembles with a list instead of a scalar. A taper is the case that matters: a bracket is
    usually deepest where the moment is, and the uniform-section answer is then pessimistic in mass
    and optimistic in stiffness at the same time.
    """
    EI_list = list(EI_by_element)
    m_list = list(mass_per_m_by_element)
    if len(EI_list) != n_elements or len(m_list) != n_elements:
        raise ValueError("one EI and one mass per metre for each element")
    L = length_m / n_elements
    ndof = 2 * (n_elements + 1)
    K = np.zeros((ndof, ndof))
    M = np.zeros((ndof, ndof))
    for e in range(n_elements):
        ke = element_stiffness(EI_list[e], L)
        me = element_mass(m_list[e], L)
        dofs = [2 * e, 2 * e + 1, 2 * e + 2, 2 * e + 3]
        for a in range(4):
            for b in range(4):
                K[dofs[a], dofs[b]] += ke[a, b]
                M[dofs[a], dofs[b]] += me[a, b]
    return K, M


def stepped_tip_deflection(n_elements: int, length_m: float, EI_by_element, mass_per_m_by_element,
                           load_n: float, support: str = "cantilever"):
    """Tip deflection of a beam with element-level sections, by the same element model."""
    K, M = assemble_stepped(n_elements, length_m, EI_by_element, mass_per_m_by_element)
    ndof = K.shape[0]
    f = np.zeros(ndof)
    f[-2] = load_n
    fixed = fixed_dofs(n_elements, support)
    free = [d for d in range(ndof) if d not in fixed]
    u = np.zeros(ndof)
    u[free] = np.linalg.solve(K[np.ix_(free, free)], f[free])
    return float(u[-2])


def exact_stepped_tip_deflection(segments, load_n: float) -> float:
    """Closed form for a stepped cantilever: int M^2 / (EI) dx with M = P (L - x).

    ``segments`` is a list of (length_m, EI) from the root outwards. Castigliano gives the tip
    deflection as the integral of the bending energy, which for constant EI over each segment is
    ``P / (3 EI) * ((L - a)^3 - (L - a - l)^3)`` summed over the segments, with ``a`` the distance from
    the root to the segment's near end and ``l`` its own length.
    """
    total = sum(length for length, _ in segments)
    out = 0.0
    a = 0.0
    for length, EI in segments:
        out += load_n * ((total - a) ** 3 - (total - a - length) ** 3) / (3.0 * EI)
        a += length
    return out


def taper_sweep(length_m: float, root_depth_m: float, tip_depth_m: float, width_m: float,
                E_pa: float, load_n: float, n_elements: int = 32):
    """A tapered bracket against the uniform section that carries the same root depth.

    The taper is linear in depth, so each element gets its own inertia. The comparison is with the
    constant-section beam of the root depth, which is what a uniform-section package would report for
    the same outline, and with the uniform beam of the same total mass - the fair comparison for a
    bracket that has to weigh the same.
    """
    density = 2700.0
    root_EI = E_pa * width_m * root_depth_m ** 3 / 12.0
    EIs, masses = [], []
    depths = []
    for e in range(n_elements):
        x = (e + 0.5) / n_elements
        d = root_depth_m + (tip_depth_m - root_depth_m) * x
        depths.append(d)
        EIs.append(E_pa * width_m * d ** 3 / 12.0)
        masses.append(density * width_m * d)
    tapered = stepped_tip_deflection(n_elements, length_m, EIs, masses, load_n)
    mean_area = width_m * float(np.mean(depths))
    uniform_mass_per_m = density * mean_area
    uniform_EI = E_pa * width_m * (float(np.mean(depths)) ** 3) / 12.0
    uniform_same_mass = stepped_tip_deflection(n_elements, length_m, [uniform_EI] * n_elements,
                                               [uniform_mass_per_m] * n_elements, load_n)
    uniform_root = static_tip_load(n_elements, length_m, root_EI, density * width_m * root_depth_m,
                                   load_n)["tip_deflection_m"]
    return {"length_m": length_m, "root_depth_m": root_depth_m, "tip_depth_m": tip_depth_m,
            "load_n": load_n, "tapered_m": tapered, "uniform_root_m": uniform_root,
            "uniform_same_mass_m": uniform_same_mass,
            "taper_against_root": tapered / uniform_root,
            "taper_against_same_mass": tapered / uniform_same_mass}


def taper_markdown(rows):
    lines = ["| root depth | tip depth | tapered | uniform at the root depth | same mass, uniform |"
             " tapered / root | tapered / same mass |",
             "| ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for r in rows:
        lines.append("| %.0f mm | %.0f mm | %.3f mm | %.3f mm | %.3f mm | %.2f | %.2f |" % (
            1000 * r["root_depth_m"], 1000 * r["tip_depth_m"], 1000 * r["tapered_m"],
            1000 * r["uniform_root_m"], 1000 * r["uniform_same_mass_m"],
            r["taper_against_root"], r["taper_against_same_mass"]))
    return "\n".join(lines)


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


# --------------------------------------------------------------------------
# rotary inertia: the other half of Timoshenko, in the eigenproblem
# --------------------------------------------------------------------------

def mode_shapes(n_elements: int, length_m: float, EI: float, mass_per_m: float,
                n_modes: int = 3, support: str = "simply_supported",
                rotary_per_m: float = 0.0):
    """Nodal deflections of the first ``n_modes`` modes, and the nodal x."""
    K, M = assemble(n_elements, length_m, EI, mass_per_m, rotary_per_m=rotary_per_m)
    fixed = fixed_dofs(n_elements, support)
    free = [d for d in range(K.shape[0]) if d not in fixed]
    Kf = K[np.ix_(free, free)]
    Mf = M[np.ix_(free, free)]
    # the same Cholesky reduction `frequencies` uses: eigh needs a symmetric matrix, and
    # M^-1 K is not one - a naive solve here returns eigenvectors that are not the modes
    Lc = np.linalg.cholesky(Mf)
    A = np.linalg.solve(Lc, np.linalg.solve(Lc, Kf).T)
    A = 0.5 * (A + A.T)
    w2, vecs = np.linalg.eigh(A)
    order = np.argsort(w2)[:n_modes]
    x = np.linspace(0.0, length_m, n_elements + 1)
    shapes = []
    for k in order:
        full = np.zeros(K.shape[0])
        full[free] = np.linalg.solve(Lc.T, vecs[:, k])
        w = full[0::2]
        shapes.append(w / (np.max(np.abs(w)) or 1.0))
    return x, shapes


def exact_rotary_frequencies(length_m: float, EI: float, mass_per_m: float,
                             rotary_per_m: float, n_modes: int = 3):
    """Simply supported, rotary inertia only, every mode in closed form.

    ``w_n = (n pi / L)^2 sqrt(EI / (rho A)) / sqrt(1 + (n pi / L)^2 I / A)``, which is the
    Euler-Bernoulli series with the rotary-inertia term in the denominator. It is exact for a simply
    supported beam, so it is a check on the element mass matrix and not a reference answer of the
    same kind as the model.
    """
    i_over_a = rotary_per_m / mass_per_m
    out = []
    for n in range(1, n_modes + 1):
        r = n * math.pi / length_m
        w = r * r * math.sqrt(EI / mass_per_m) / math.sqrt(1.0 + r * r * i_over_a)
        out.append(w / (2.0 * math.pi))
    return out


def exact_timoshenko_frequencies(length_m: float, EI: float, mass_per_m: float,
                                 rotary_per_m: float, E_pa: float, nu: float = 0.33,
                                 k_shear: float = 5.0 / 6.0, n_modes: int = 3):
    """Simply supported Timoshenko: rotary inertia and shear, both in closed form.

    ``w_n = (n pi/L)^2 sqrt(EI/(rho A)) / sqrt(1 + (n pi/L)^2 (I/A) (1 + E/(k G)))``. This is the
    full Timoshenko answer for that support, and the two halves the Limits used to call absent are
    the two terms in the denominator.
    """
    G = E_pa / (2.0 * (1.0 + nu))
    i_over_a = rotary_per_m / mass_per_m
    out = []
    for n in range(1, n_modes + 1):
        r = n * math.pi / length_m
        w = (r * r * math.sqrt(EI / mass_per_m)
             / math.sqrt(1.0 + r * r * i_over_a * (1.0 + E_pa / (k_shear * G))))
        out.append(w / (2.0 * math.pi))
    return out


def rotary_sweep(length_m: float, width_m: float, density: float, E_pa: float,
                 depths_m=(0.008, 0.012, 0.020, 0.030, 0.040, 0.060), n_modes: int = 3,
                 nu: float = 0.33, n_elements: int = 64, k_shear: float = 5.0 / 6.0):
    """What rotary inertia costs, mode by mode, against the two closed forms.

    Three models per mode: Euler-Bernoulli (what this package shipped), the same element with the
    rotary-inertia mass matrix, and that plus the Rayleigh shear correction. Two closed forms: rotary
    inertia alone, and full Timoshenko. The difference between the last two is the shear the
    correction is guessing at.
    """
    rows = []
    G = E_pa / (2.0 * (1.0 + nu))
    for depth in depths_m:
        area = width_m * depth
        inertia = width_m * depth ** 3 / 12.0
        EI = E_pa * inertia
        mass_per_m = density * area
        rotary = density * inertia
        eb = frequencies(n_elements, length_m, EI, mass_per_m, n_modes, "simply_supported")
        rot = frequencies(n_elements, length_m, EI, mass_per_m, n_modes, "simply_supported",
                          rotary_per_m=rotary)
        exact_rot = exact_rotary_frequencies(length_m, EI, mass_per_m, rotary, n_modes)
        exact_tim = exact_timoshenko_frequencies(length_m, EI, mass_per_m, rotary, E_pa, nu,
                                                 k_shear, n_modes)
        x, shapes = mode_shapes(n_elements, length_m, EI, mass_per_m, n_modes,
                                "simply_supported", rotary)
        shear_flexibility = EI / (k_shear * G * area)
        for mode in range(n_modes):
            S = shear_quotient(x, shapes[mode])
            hybrid = rot[mode] / math.sqrt(1.0 + shear_flexibility * S)
            rows.append({
                "depth_m": depth, "depth_over_length": depth / length_m, "mode": mode + 1,
                "f_eb_hz": eb[mode], "f_rotary_hz": rot[mode], "f_hybrid_hz": hybrid,
                "f_exact_rotary_hz": exact_rot[mode], "f_exact_timoshenko_hz": exact_tim[mode],
                "rotary_drop_pct": 100.0 * (eb[mode] - rot[mode]) / eb[mode],
                "shear_drop_pct": 100.0 * (rot[mode] - hybrid) / rot[mode],
                "rotary_error_pct": 100.0 * (rot[mode] - exact_rot[mode]) / exact_rot[mode],
                "hybrid_error_pct": 100.0 * (hybrid - exact_tim[mode]) / exact_tim[mode],
            })
    return rows


def rotary_markdown(rows, mode: int = 1) -> str:
    lines = ["| Depth (mm) | d/L | Euler-Bernoulli (Hz) | + rotary inertia (Hz) | + shear (Hz)"
             " | Exact Timoshenko (Hz) | Rotary cost | Shear cost | Hybrid error |",
             "| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for r in rows:
        if r["mode"] != mode:
            continue
        lines.append("| %.0f | %.3f | %.1f | %.1f | %.1f | %.1f | %.1f%% | %.1f%% | %+.1f%% |"
                     % (1000 * r["depth_m"], r["depth_over_length"], r["f_eb_hz"],
                        r["f_rotary_hz"], r["f_hybrid_hz"], r["f_exact_timoshenko_hz"],
                        r["rotary_drop_pct"], r["shear_drop_pct"], r["hybrid_error_pct"]))
    return "\n".join(lines)


def bonded_section(E_a_pa: float, E_b_pa: float, width_m: float, depth_m: float,
                   fraction_b: float):
    """EI and mass per metre of a beam of two materials bonded through its thickness.

    The Limits say a beam bonded along its length rather than in segments is not modelled. It is a
    composite section, and the composite is the transformed-section rule: scale the second material's
    width by its modular ratio, take the second moment of the transformed section about its own
    centroid, and multiply by the reference modulus. The two layers are parallel in bending, so the
    result is stiffer than either material alone at the same total depth - which is exactly what a
    segmented beam, where the materials are in series along the span, is not.
    """
    if not 0.0 <= fraction_b <= 1.0:
        raise ValueError("the fraction of the second material is between zero and one")
    n = E_b_pa / E_a_pa
    d_b = fraction_b * depth_m
    d_a = depth_m - d_b
    # both layers are rectangular and share the same width; the transformed section has the second
    # layer widened by n, so its area and its own second moment both scale by n
    a_a = width_m * d_a
    a_b = width_m * d_b
    a_tr = a_a + n * a_b
    if a_tr <= 0.0:
        raise ValueError("a bonded section needs some material")
    y_a = 0.5 * d_a
    y_b = d_a + 0.5 * d_b
    y_bar = (a_a * y_a + n * a_b * y_b) / a_tr
    i_tr = (width_m * d_a ** 3 / 12.0 + a_a * (y_bar - y_a) ** 2
            + n * width_m * d_b ** 3 / 12.0 + n * a_b * (y_b - y_bar) ** 2)
    mass_per_m = width_m * (d_a * 1.0 + d_b * 1.0)      # densities come from the caller's materials
    return {"EI_nm2": E_a_pa * i_tr, "transformed_i_m4": i_tr, "centroid_m": y_bar,
            "area_m2": width_m * depth_m, "mass_per_m_placeholder": mass_per_m}


def bonded_vs_segmented(length_m: float = 0.250, width_m: float = 0.030, depth_m: float = 0.008,
                        fractions=(0.0, 0.25, 0.5, 0.75, 1.0), n_elements: int = 64,
                        E_a_pa: float = 69.0e9, rho_a: float = 2700.0,
                        E_s_pa: float = 200.0e9, rho_s: float = 7850.0):
    """The same two materials, bonded through the thickness or welded end to end.

    Both beams have the same outline and the same mass of steel. The bonded one puts the steel in
    parallel with the aluminium and the segmented one puts it in series along the span, so the bonded
    beam is stiffer for every fraction in between and the two agree only at the ends.
    """
    rows = []
    for f in fractions:
        EI_b, rho_eff = _bonded_EI_and_density(E_a_pa, E_s_pa, width_m, depth_m, f, rho_a, rho_s)
        area = width_m * depth_m
        mass_per_m = rho_eff * area
        f_bonded = _first_frequency(length_m, EI_b, mass_per_m)
        if 0.0 < f < 1.0:
            segments = [(1.0 - f, {"I_m4": width_m * depth_m ** 3 / 12.0,
                                   "area_m2": area},
                         {"E_pa": E_a_pa, "density_kg_m3": rho_a}),
                        (f, {"I_m4": width_m * depth_m ** 3 / 12.0, "area_m2": area},
                         {"E_pa": E_s_pa, "density_kg_m3": rho_s})]
            EIs, masses = material_elements(n_elements, length_m, segments)
            f_seg = stepped_frequencies(n_elements, length_m, EIs, masses, n_modes=1)[0]
        else:
            f_seg = f_bonded
        rows.append({"steel_fraction": f, "EI_bonded_nm2": EI_b,
                     "bonded_hz": f_bonded, "segmented_hz": f_seg,
                     "ratio": f_bonded / f_seg if f_seg else 1.0})
    return rows


def _bonded_EI_and_density(E_a, E_b, width, depth, fraction_b, rho_a, rho_b):
    """EI about the composite centroid, and the density the same area would need to have."""
    n = E_b / E_a
    d_b = fraction_b * depth
    d_a = depth - d_b
    a_a, a_b = width * d_a, width * d_b
    a_tr = a_a + n * a_b
    y_bar = (a_a * 0.5 * d_a + n * a_b * (d_a + 0.5 * d_b)) / a_tr
    i_tr = (width * d_a ** 3 / 12.0 + a_a * (y_bar - 0.5 * d_a) ** 2
            + n * width * d_b ** 3 / 12.0 + n * a_b * (d_a + 0.5 * d_b - y_bar) ** 2)
    mass = width * (d_a * rho_a + d_b * rho_b)
    return E_a * i_tr, mass / (width * depth)


def skin_placement_rows(length_m: float = 0.250, width_m: float = 0.020, depth_m: float = 0.006,
                        fractions=(0.25, 0.5, 0.75)):
    """The same steel mass on one face or split across two, which is what a bonded skin can do.

    ``bonded_vs_segmented`` puts the steel on one face, because a transformed section of two layers is
    the case it was built for. A real bonded bracket can put the same steel on both faces, and the
    section law says what that buys: the same mass further from the neutral axis. This is the two of
    them side by side at the same steel mass and the same outline, so the only difference is where
    the steel sits.
    """
    from . import section as sc
    alu, steel = {"E_pa": 69.0e9, "density_kg_m3": 2700.0}, {"E_pa": 200.0e9, "density_kg_m3": 7850.0}
    rows = []
    for f in fractions:
        skin = f * depth_m
        one = sc.layered(width_m, [(depth_m - skin, alu), (skin, steel)])
        two = sc.layered(width_m, [(skin / 2.0, steel), (depth_m - skin, alu),
                                   (skin / 2.0, steel)])
        rows.append({"steel_fraction": f, "EI_one_face_nm2": one["I_m4"],
                     "EI_two_faces_nm2": two["I_m4"],
                     "ratio": two["I_m4"] / one["I_m4"],
                     "mass_per_m": two["mass_per_m"],
                     "same_mass": abs(one["mass_per_m"] - two["mass_per_m"]) < 1e-12,
                     "hz_one_face": _first_frequency(length_m, one["I_m4"], one["mass_per_m"]),
                     "hz_two_faces": _first_frequency(length_m, two["I_m4"], two["mass_per_m"])})
    return rows


def skin_placement_markdown(rows) -> str:
    out = ["| steel fraction | EI, one face | EI, two faces | ratio | first mode, one face | two faces |",
           "| ---: | ---: | ---: | ---: | ---: | ---: |"]
    for r in rows:
        out.append("| %.2f | %.1f N m2 | %.1f N m2 | %.3fx | %.2f Hz | %.2f Hz |" % (
            r["steel_fraction"], r["EI_one_face_nm2"], r["EI_two_faces_nm2"], r["ratio"],
            r["hz_one_face"], r["hz_two_faces"]))
    return "\n".join(out)


def _first_frequency(length_m, EI, mass_per_m):
    """First bending frequency of a clamped-free beam with a uniform EI, Hz."""
    beta = 1.875104068711961
    omega = beta ** 2 / length_m ** 2 * math.sqrt(EI / mass_per_m)
    return omega / (2.0 * math.pi)


def material_elements(n_elements: int, length_m: float, segments):
    """EI and mass per metre for each element, from segments of (fraction, section, material).

    This is the piece `assemble_stepped` was missing: it takes an EI per element, and a beam of two
    materials needs that EI to come from two moduli rather than one. A segment boundary has to land
    on a node - an element straddling the joint would have to carry two moduli, which is what a
    layered element would be for - so a boundary that falls inside an element raises rather than
    being rounded to the nearest one.
    """
    if not segments:
        raise ValueError("a beam needs at least one segment")
    if abs(sum(f for f, _, _ in segments) - 1.0) > 1e-9:
        raise ValueError("segment fractions must sum to 1")
    EIs, masses = [], []
    first = 0
    acc = 0.0
    for fraction, sec, material in segments:
        acc += fraction
        stop = acc * n_elements
        if abs(stop - round(stop)) > 1e-9:
            raise ValueError("a segment boundary has to land on a node: %.6f of %d elements"
                             % (acc, n_elements))
        for _ in range(first, int(round(stop))):
            EIs.append(material["E_pa"] * sec["I_m4"])
            masses.append(material["density_kg_m3"] * sec["area_m2"])
        first = int(round(stop))
    if len(EIs) != n_elements:
        raise ValueError("one EI and one mass per metre for each element")
    return EIs, masses


def stepped_frequencies(n_elements: int, length_m: float, EI_by_element, mass_by_element,
                        n_modes: int = 3, support: str = "cantilever"):
    """Natural frequencies for a beam whose EI and mass per metre change from element to element."""
    K, M = assemble_stepped(n_elements, length_m, EI_by_element, mass_by_element)
    fixed = fixed_dofs(n_elements, support)
    free = [d for d in range(K.shape[0]) if d not in fixed]
    Kf = K[np.ix_(free, free)]
    Mf = M[np.ix_(free, free)]
    Lc = np.linalg.cholesky(Mf)
    A = np.linalg.solve(Lc, np.linalg.solve(Lc, Kf).T)
    A = 0.5 * (A + A.T)
    w2 = np.linalg.eigvalsh(A)[:n_modes]
    return [float(math.sqrt(max(w, 0.0)) / (2.0 * math.pi)) for w in w2]


#: steel fractions the two-material sweep walks, root first
MATERIAL_FRACTIONS = (0.0, 0.25, 0.5, 0.75, 1.0)


def two_material_sweep(length_m: float = 0.250, width_m: float = 0.030, depth_m: float = 0.008,
                       load_n: float = 40.0, n_elements: int = 64,
                       fractions=MATERIAL_FRACTIONS):
    """A steel root welded to an aluminium tip, against the one-modulus model of the same outline.

    The Limits say a beam of two materials still needs the modulus threaded through, which it is
    not. It is now, and this prices the omission: for each steel fraction it solves the real beam
    (two moduli, two densities) and the homogeneous aluminium beam of the same outline, and reports
    the EI a single-modulus model would have to invent to reproduce each answer. The static answer
    and the frequency do not want the same EI, which is the reason one modulus cannot be right for
    both, and the closed form for the stepped cantilever says the assembly itself is right.
    """
    from . import section as section_mod
    alu_sec = section_mod.rectangle(width_m, depth_m, section_mod.ALUMINIUM["density_kg_m3"])
    EI_al = section_mod.ALUMINIUM["E_pa"] * alu_sec["I_m4"]
    m_al = alu_sec["mass_per_m"]
    f_al = frequencies(n_elements, length_m, EI_al, m_al, n_modes=1)[0]
    d_al = static_tip_load(n_elements, length_m, EI_al, m_al, load_n)["tip_deflection_m"]
    rows = []
    for steel in fractions:
        segments = []
        closed = []
        if steel > 0.0:
            segments.append((steel, alu_sec, section_mod.STEEL))
            closed.append((steel * length_m, section_mod.STEEL["E_pa"] * alu_sec["I_m4"]))
        if steel < 1.0:
            segments.append((1.0 - steel, alu_sec, section_mod.ALUMINIUM))
            closed.append(((1.0 - steel) * length_m, EI_al))
        EIs, masses = material_elements(n_elements, length_m, segments)
        f = stepped_frequencies(n_elements, length_m, EIs, masses, n_modes=1)[0]
        d = stepped_tip_deflection(n_elements, length_m, EIs, masses, load_n)
        exact = exact_stepped_tip_deflection(closed, load_n)
        # the fair comparison for a bracket that has to weigh the same: the same mass of aluminium,
        # which is a thicker section and therefore a different inertia
        mass_total = sum(masses) * (length_m / n_elements)
        area_eq = mass_total / (section_mod.ALUMINIUM["density_kg_m3"] * length_m)
        depth_eq = area_eq / width_m
        EI_eq = section_mod.ALUMINIUM["E_pa"] * width_m * depth_eq ** 3 / 12.0
        m_eq = mass_total / length_m
        f_eq = frequencies(n_elements, length_m, EI_eq, m_eq, n_modes=1)[0]
        d_eq = static_tip_load(n_elements, length_m, EI_eq, m_eq, load_n)["tip_deflection_m"]
        rows.append({
            "steel_fraction": steel,
            "first_hz": f,
            "first_hz_aluminium": f_al,
            "first_error_pct": 100.0 * (f_al - f) / f,
            "tip_mm": 1000.0 * d,
            "tip_mm_aluminium": 1000.0 * d_al,
            "tip_error_pct": 100.0 * (d_al - d) / d,
            "exact_tip_mm": 1000.0 * exact,
            "static_error": abs(d - exact) / exact,
            "mass_kg_per_m": sum(masses) / n_elements,
            "first_hz_same_mass": f_eq,
            "first_vs_same_mass": f / f_eq,
            "tip_mm_same_mass": 1000.0 * d_eq,
            "tip_vs_same_mass": d / d_eq,
            # the EI a homogeneous aluminium-density beam would need to reproduce each answer
            "EI_for_first": EI_al * (f / f_al) ** 2,
            "EI_for_tip": EI_al * (d_al / d),
            "EI_ratio": (EI_al * (f / f_al) ** 2) / (EI_al * (d_al / d)),
            "EI_ratio_aluminium": (f / f_al) ** 2 / (d_al / d),
        })
    return rows


def two_material_markdown(rows) -> str:
    out = ["| steel at the root | first mode | all-aluminium model | same mass in aluminium | tip deflection | same mass in aluminium |",
           "| ---: | ---: | ---: | ---: | ---: | ---: |"]
    for r in rows:
        out.append("| %3.0f%% | %.2f Hz | %+.1f%% | %.2f Hz (%.2fx) | %.3f mm | %.3f mm (%.2fx) |" % (
            100.0 * r["steel_fraction"], r["first_hz"], r["first_error_pct"],
            r["first_hz_same_mass"], r["first_vs_same_mass"],
            r["tip_mm"], r["tip_mm_same_mass"], r["tip_vs_same_mass"]))
    return "\n".join(out)


def shear_element_sweep(length_m: float, width_m: float, density: float, E_pa: float,
                        depths_m=(0.012, 0.020, 0.040, 0.060), n_modes: int = 3,
                        nu: float = 0.33, n_elements: int = 64,
                        k_shear: float = 5.0 / 6.0):
    """Does a shear-flexible element beat the fixed-shape correction? Measured, and it does not.

    The Limits said a real Timoshenko element was what the higher modes needed past 40 mm of depth,
    where the Rayleigh correction on a held Euler-Bernoulli shape is 2% low at mode 3 and 7.5% low
    at 60 mm. ``element_stiffness_timoshenko`` is that element: exact for the static deflection of a
    Timoshenko beam. Here it is against the exact Timoshenko series for the simply supported beam,
    beside the correction it was meant to replace, at the same mesh.

    It is worse at modes 2 and 3. The mechanism is in the pairing: the element's stiffness is
    consistent with a shear field that its mass matrix does not contain - the Euler-Bernoulli
    consistent mass is what the old stiffness wanted and is too light for this one - so the element
    is too soft dynamically as the depth grows, and the error is negative and larger. Mode 1 does
    not notice, which is why a first-mode check would have passed.
    """
    G = E_pa / (2.0 * (1.0 + nu))
    rows = []
    for depth in depths_m:
        area = width_m * depth
        inertia = width_m * depth ** 3 / 12.0
        EI = E_pa * inertia
        mass_per_m = density * area
        rotary = density * inertia
        shear_ga = k_shear * G * area
        exact = exact_timoshenko_frequencies(length_m, EI, mass_per_m, rotary, E_pa, nu,
                                             k_shear, n_modes)
        rot = frequencies(n_elements, length_m, EI, mass_per_m, n_modes, "simply_supported",
                          rotary_per_m=rotary)
        element = frequencies(n_elements, length_m, EI, mass_per_m, n_modes, "simply_supported",
                              rotary_per_m=rotary, shear_ga_n=shear_ga)
        consistent = frequencies(n_elements, length_m, EI, mass_per_m, n_modes, "simply_supported",
                                 rotary_per_m=rotary, shear_ga_n=shear_ga, timoshenko_mass=True)
        x, shapes = mode_shapes(n_elements, length_m, EI, mass_per_m, n_modes,
                                "simply_supported", rotary)
        for mode in range(n_modes):
            S = shear_quotient(x, shapes[mode])
            hybrid = rot[mode] / math.sqrt(1.0 + EI / shear_ga * S)
            rows.append({
                "depth_m": depth, "depth_over_length": depth / length_m, "mode": mode + 1,
                "shear_ga_n": shear_ga, "phi_at_this_mesh": 12.0 * EI / (shear_ga * (length_m / n_elements) ** 2),
                "f_correction_hz": hybrid, "f_element_hz": element[mode],
                "f_consistent_hz": consistent[mode],
                "f_exact_timoshenko_hz": exact[mode],
                "correction_error_pct": 100.0 * (hybrid - exact[mode]) / exact[mode],
                "element_error_pct": 100.0 * (element[mode] - exact[mode]) / exact[mode],
                "consistent_error_pct": 100.0 * (consistent[mode] - exact[mode]) / exact[mode],
            })
    return rows


#: how the three models this package can answer with are named in the advice below
MODEL_NAMES = ("correction", "element", "consistent")


def model_choice(depths_m=(0.012, 0.020, 0.040, 0.060), mode: int = 3,
                 length_m: float = 0.25, width_m: float = 0.030, density: float = 2700.0,
                 E_pa: float = 70.0e9, n_elements: int = 64):
    """Which model to use for this section, and what the default costs if you do not ask.

    The Limits end with a sentence a reader has to act on: past 40 mm of depth at mode 3 the
    fixed-shape correction is 2% low and at 60 mm 7.5% low, "so a reader who needs mode 3 on a deep
    section has to know to ask". That is a documentation problem disguised as a numerical one, and
    the fix is to answer the question rather than describe it: this runs the same three models the
    section above runs and reports, for each depth, which of them is closest to the exact Timoshenko
    series and how far the default is from it.

    The default is the correction, because that is what every other table in this package uses.
    """
    rows = []
    for r in shear_element_sweep(length_m, width_m, density, E_pa, depths_m=depths_m,
                                 n_modes=mode, n_elements=n_elements):
        if r["mode"] != mode:
            continue
        errors = {"correction": r["correction_error_pct"], "element": r["element_error_pct"],
                  "consistent": r["consistent_error_pct"]}
        best = min(errors, key=lambda k: abs(errors[k]))
        rows.append({"depth_m": r["depth_m"], "depth_over_length": r["depth_over_length"],
                     "mode": mode, "correction_error_pct": errors["correction"],
                     "element_error_pct": errors["element"],
                     "consistent_error_pct": errors["consistent"],
                     "best_model": best, "default_error_pct": errors["correction"]})
    return rows


def model_choice_markdown(rows) -> str:
    out = ["| depth | depth / length | correction, the default | element | element with its own mass |"
           " closest to the series |", "| ---: | ---: | ---: | ---: | ---: | :--- |"]
    for r in rows:
        out.append("| %.0f mm | %.3f | %+.2f%% | %+.2f%% | %+.2f%% | %s |" % (
            1000.0 * r["depth_m"], r["depth_over_length"], r["correction_error_pct"],
            r["element_error_pct"], r["consistent_error_pct"], r["best_model"]))
    out.append("")
    if rows:
        worst = max(rows, key=lambda r: abs(r["default_error_pct"]))
        best_of_worst = {"correction": worst["correction_error_pct"],
                         "element": worst["element_error_pct"],
                         "consistent": worst["consistent_error_pct"]}[worst["best_model"]]
        shallow = [r for r in rows if abs(r["correction_error_pct"]) < 0.5]
        out.append(textwrap.fill(
            "At mode %d the default is inside half a percent up to %.0f mm of depth on this beam, "
            "which is the range a bracket is usually made from. Past that it is not: at %.0f mm it is "
            "%+.1f%% against the series where the element carrying its own consistent mass is %+.1f%%."
            " So the sentence in the Limits is the whole of it "
            "- the default is right for the sections a bracket is usually made from and wrong for the "
            "ones where shear starts to matter - and the answer to it is a keyword argument rather "
            "than a judgement call, which is what this table is for."
            % (rows[0]["mode"],
               1000.0 * max(r["depth_m"] for r in shallow) if shallow else 0.0,
               1000.0 * worst["depth_m"], worst["default_error_pct"], best_of_worst), width=92))
    return "\n".join(out)


def shear_element_markdown(rows, mode: int = 3) -> str:
    lines = ["| Depth (mm) | d/L | correction (Hz) | element, Euler mass (Hz) | element, its own mass (Hz) | exact Timoshenko (Hz) | correction error | element error | consistent error |",
             "| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for r in rows:
        if r["mode"] != mode:
            continue
        lines.append("| %.0f | %.3f | %.1f | %.1f | %.1f | %.1f | %+.2f%% | %+.2f%% | %+.2f%% |" % (
            1000.0 * r["depth_m"], r["depth_over_length"], r["f_correction_hz"],
            r["f_element_hz"], r["f_consistent_hz"], r["f_exact_timoshenko_hz"],
            r["correction_error_pct"], r["element_error_pct"], r["consistent_error_pct"]))
    return "\n".join(lines)


def timoshenko_mesh_convergence(length_m: float, width_m: float,
                                depths_m=(0.020, 0.040, 0.060), modes=(1, 2, 3),
                                elements=(16, 32, 64, 128, 256), E_pa: float = 69.0e9,
                                density: float = 2700.0, nu: float = 0.33,
                                k_shear: float = 5.0 / 6.0):
    """Where the consistent-mass Timoshenko element's error stops falling as the mesh refines.

    The Limits used to say the residual against the exact series was the mesh. It is not: the error
    falls with the element count and then stops falling, at a value that grows with depth and with
    mode. A residual that survives refinement is a property of the formulation - the element's mass
    matrix is built from the static shear solution, which is not the dynamic one - and no mesh
    removes it. This measures where it stops, per depth and per mode, against the exact
    simply-supported Timoshenko series, which is the support the closed form covers.
    """
    rows = []
    for depth in depths_m:
        area = width_m * depth
        inertia = width_m * depth ** 3 / 12.0
        EI = E_pa * inertia
        mass_per_m = density * area
        rotary = density * inertia
        G = E_pa / (2.0 * (1.0 + nu))
        shear_ga = k_shear * G * area
        exact = exact_timoshenko_frequencies(length_m, EI, mass_per_m, rotary, E_pa, nu,
                                             k_shear, max(modes))
        for mode in modes:
            meshes = []
            for n in elements:
                f = frequencies(n, length_m, EI, mass_per_m, mode, "simply_supported",
                                rotary_per_m=rotary, shear_ga_n=shear_ga,
                                timoshenko_mass=True)[mode - 1]
                meshes.append({"elements": n, "f_hz": f,
                               "error_pct": 100.0 * (f - exact[mode - 1]) / exact[mode - 1]})
            rows.append({"depth_m": depth, "depth_over_length": depth / length_m, "mode": mode,
                         "exact_hz": exact[mode - 1], "meshes": meshes,
                         "coarse_pct": meshes[0]["error_pct"],
                         "plateau_pct": meshes[-1]["error_pct"],
                         "fall_pct": meshes[0]["error_pct"] - meshes[-1]["error_pct"]})
    return rows


def timoshenko_mesh_markdown(rows) -> str:
    """The convergence table: one row per depth and mode, one column per mesh."""
    elements = [m["elements"] for m in rows[0]["meshes"]]
    lines = ["| depth (mm) | mode | " + " | ".join("%d el" % n for n in elements)
             + " | where it stops |",
             "| ---: | ---: | " + " | ".join("---:" for _ in elements) + " | ---: |"]
    for r in rows:
        lines.append("| %.0f | %d | " % (1000.0 * r["depth_m"], r["mode"])
                     + " | ".join("%+.2f%%" % m["error_pct"] for m in r["meshes"])
                     + " | %+.2f%% |" % r["plateau_pct"])
    return "\n".join(lines)


#: loads a cantilever is pushed to, as the dimensionless ``P L^2 / EI`` the elastica is a function of
ELASTICA_LOADS = (0.0, 0.1, 0.5, 1.0, 2.0, 4.0, 8.0)


def elastica_tip(length_m: float, EI: float, load_n: float, n: int = 1000, iterations: int = 60):
    """A cantilever's tip under a dead vertical load, solved without the small-deflection assumption.

    The Limits say a bracket whose deflection is large enough to change its own geometry is outside
    this model. This is that bracket, for the one case that can be solved exactly: the elastica of a
    uniform cantilever under a vertical tip load, ``EI theta'' = -P cos theta`` with no moment at the
    free end. The curvature at the root is the unknown, so it is shot for - the end moment is zero
    when ``theta'(L) = 0`` - and the tip is the integral of the slope along the arc.

    Returns ``(dy_m, dx_m, tip_angle_rad)``: the vertical drop, the horizontal reach that is left,
    and the slope at the tip. At a load small enough to be linear the first two are the closed forms
    to five figures, which is what the table's first row checks.
    """
    if length_m <= 0.0 or EI <= 0.0:
        raise ValueError("a length and a stiffness are positive")
    h = length_m / float(n)

    def integrate(kappa0):
        theta = [0.0] * (n + 1)
        kappa = [kappa0] * (n + 1)
        for i in range(n):
            t, k = theta[i], kappa[i]

            def deriv(tt, kk):
                return kk, -(load_n / EI) * math.cos(tt)

            a1, b1 = deriv(t, k)
            a2, b2 = deriv(t + 0.5 * h * a1, k + 0.5 * h * b1)
            a3, b3 = deriv(t + 0.5 * h * a2, k + 0.5 * h * b2)
            a4, b4 = deriv(t + h * a3, k + h * b3)
            theta[i + 1] = t + h / 6.0 * (a1 + 2.0 * a2 + 2.0 * a3 + a4)
            kappa[i + 1] = k + h / 6.0 * (b1 + 2.0 * b2 + 2.0 * b3 + b4)
        return theta, kappa

    lo, hi = 0.0, 100.0 / length_m
    for _ in range(iterations):
        mid = 0.5 * (lo + hi)
        _, kappa = integrate(mid)
        if kappa[-1] > 0.0:
            hi = mid
        else:
            lo = mid
    theta, _ = integrate(0.5 * (lo + hi))
    # trapezoid along the arc, which is exact to the integrator's own order
    dy = h * (0.5 * math.sin(theta[0]) + sum(math.sin(t) for t in theta[1:-1])
              + 0.5 * math.sin(theta[-1]))
    dx = h * (0.5 * math.cos(theta[0]) + sum(math.cos(t) for t in theta[1:-1])
              + 0.5 * math.cos(theta[-1]))
    return dy, dx, theta[-1]


def yield_load_n(section, length_m: float, yield_pa: float, support: str = "cantilever") -> float:
    """The tip load at which the extreme fibre at the root reaches yield.

    ``sigma = M c / I = M / Z`` at the section where the moment is largest, and the moment is ``P L``
    for a cantilever's tip load or ``P L / 4`` for a simply supported span loaded at mid-span. So the
    load that yields is ``sigma_y Z / L``, or four times that for the simply supported case. This is
    the number the Limits leave out when they say a bracket loaded past its yield is outside the
    model: the model has a stiffness and no strength, and this is the load at which the strength it
    does not carry would be reached.
    """
    moment_per_newton = length_m if support == "cantilever" else 0.25 * length_m
    return yield_pa * section["section_modulus_m3"] / moment_per_newton


def yield_rows(width_m: float = 0.030, depths_mm=(12, 20, 40, 60), length_m: float = 0.25,
               materials=None):
    """Yield against buckling, depth by depth and material by material, on the bracket's own geometry.

    The two failure modes a slender bracket has are not on the same scale, and the tables above only
    ever price one of them: the buckling section reaches Euler's load to five figures, and nothing in
    the package says whether the bracket could ever be loaded that far. This puts the two side by side
    - the load that yields the root and the load that buckles the beam - and adds the deflection at
    yield, because that is the number that says whether the linear model was still telling the truth
    when it got there.
    """
    from . import section as section_mod
    materials = materials or section_mod.MATERIALS
    rows = []
    for depth_mm in depths_mm:
        depth_m = depth_mm / 1000.0
        for name, material in materials.items():
            sec = section_mod.rectangle(width_m, depth_m, material["density_kg_m3"])
            EI = material["E_pa"] * sec["I_m4"]
            p_yield = yield_load_n(sec, length_m, material["yield_pa"])
            p_euler = math.pi ** 2 * EI / (4.0 * length_m ** 2)
            tip = p_yield * length_m ** 3 / (3.0 * EI)
            rows.append({"depth_mm": depth_mm, "material": name, "yield_load_n": p_yield,
                         "euler_load_n": p_euler, "euler_over_yield": p_euler / p_yield,
                         "tip_at_yield_mm": 1000.0 * tip, "tip_over_length": tip / length_m})
    return rows


def yield_markdown(rows) -> str:
    """The table: what yields, what buckles, and how far the tip has moved when it yields."""
    out = ["| depth (mm) | material | yield load (N) | Euler load (N) | Euler / yield |"
           " tip at yield (mm) | tip / length |",
           "| ---: | --- | ---: | ---: | ---: | ---: | ---: |"]
    for r in rows:
        out.append("| %d | %s | %.1f | %.0f | %.1f | %.1f | 1/%.0f |"
                   % (r["depth_mm"], r["material"], r["yield_load_n"], r["euler_load_n"],
                      r["euler_over_yield"], r["tip_at_yield_mm"],
                      round(1.0 / r["tip_over_length"])))
    return "\n".join(out)


#: the shape factor of a solid rectangle: its plastic section modulus is 1.5 times the elastic one, so
#: the load that turns the root into a hinge is 1.5 times the load that first yields it. It is a
#: property of the shape, not a supplied number.
RECTANGLE_SHAPE_FACTOR = 1.5


def plastic_collapse_load_n(section, length_m: float, yield_pa: float, support: str = "cantilever",
                            shape_factor: float = RECTANGLE_SHAPE_FACTOR) -> float:
    """The load at which the root becomes a plastic hinge: ``sigma_y Z / L``, with ``Z`` the plastic modulus.

    The yield table above stops at first yield, which for a rectangular section is when the extreme
    fibre reaches ``sigma_y`` and the rest of the section is still elastic. A section does not fail
    there: it carries more until the whole depth is at yield and the root becomes a hinge, and for a
    rectangle that reserve is the shape factor, ``Z / S = 1.5``. The limit-load answer is the hinge
    moment over the lever arm and nothing else - rigid-perfectly-plastic, no strain hardening, no
    mechanism other than the one hinge.
    """
    if shape_factor < 1.0:
        raise ValueError("a shape factor is at least one")
    return shape_factor * yield_load_n(section, length_m, yield_pa, support)



#: the support cases the mechanism table covers, and whether the first hinge is the mechanism
MECHANISM_CASES = ("cantilever", "simply_supported", "propped", "fixed_fixed")


def _propped_collapse_multiplier() -> float:
    """The collapse multiplier of a propped cantilever under a uniform load, from statics.

    A propped cantilever yields at the fixed end first, at ``w L^2 / 8 = Mp``, and that hinge does not
    make a mechanism: the beam is still held by the prop and the hinge, so it carries more until a
    second hinge opens where the sagging moment is largest. At collapse the hogging moment at the
    fixed end is ``-Mp`` and the sagging one is ``+Mp`` at some distance ``a`` from the prop, and the
    two conditions are statics:

        R_B = w L / 2 - Mp / L          (moments about the fixed end)
        a   = R_B / w                   (the sagging moment peaks where the shear is zero)
        R_B a - w a^2 / 2 = Mp          (the sagging peak is the plastic moment)

    which reduce to ``R_B = sqrt(2 w Mp)`` and so to ``u^2 - 12 u + 4 = 0`` in ``u = w L^2 / Mp``.
    It is solved here rather than typed, and the root taken is the larger one.
    """
    lo, hi = 1.0, 40.0
    f = lambda u: u / 2.0 - 1.0 - (2.0 * u) ** 0.5
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(mid) < 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def mechanism_rows(section=None, length_m: float = 0.25, yield_pa: float = 2.70e8,
                   shape_factor: float = RECTANGLE_SHAPE_FACTOR) -> list:
    """Where the plastic reserve is the shape factor and where it is not, which the Limits leave open.

    The Limits say what is outside the collapse model is the mechanism and the strain hardening. The
    strain hardening needs a measured curve; the mechanism does not. The shape factor answers the
    question "how much more load does the section carry after its extreme fibre yields" - it is a
    statement about a *section*, and the collapse load of a *structure* is a statement about where
    the hinges are. For a cantilever and for a simply supported beam the first hinge is the
    mechanism, so the two coincide and the package's ``plastic_collapse_load_n`` is exact. For a
    propped or a fixed-ended beam the first hinge leaves the structure determinate and still
    standing, and the collapse load is higher than the shape factor says.

    The multipliers here are for a uniform load and are exact rigid-plastic statics; ``Mp`` is the
    plastic moment of the section, so ``u = w L^2 / Mp`` has no material in it beyond that.
    """
    from . import section as section_module
    if section is None:
        section = section_module.rectangle(0.012, 0.020)
    #: the plastic modulus of a section whose shape factor is the one supplied, from the elastic one
    mp_nm = shape_factor * float(section["section_modulus_m3"]) * yield_pa
    first_hinge = {"cantilever": 2.0, "simply_supported": 8.0, "propped": 8.0, "fixed_fixed": 12.0}
    collapse = {"cantilever": 2.0, "simply_supported": 8.0,
                "propped": _propped_collapse_multiplier(), "fixed_fixed": 16.0}
    rows = []
    for case in MECHANISM_CASES:
        u1, uc = first_hinge[case], collapse[case]
        reserve = (uc / u1) * shape_factor
        package = shape_factor
        rows.append({"support": case, "first_hinge_u": u1, "collapse_u": uc,
                     "first_hinge_is_mechanism": abs(uc - u1) < 1e-12,
                     "reserve_over_first_yield": reserve,
                     "package_reserve": package,
                     "package_error_pct": 100.0 * (package - reserve) / reserve,
                     "plastic_moment_nm": mp_nm,
                     "collapse_load_n_per_m": uc * mp_nm / length_m ** 2,
                     "first_hinge_load_n_per_m": u1 * mp_nm / length_m ** 2})
    return rows


def mechanism_markdown(rows, length_m: float = 0.25) -> str:
    import textwrap
    out = ["| support | the load at the first hinge, of Mp/L^2 | the load at collapse "
           "| the first hinge is the mechanism | the reserve over first yield | what the shape "
           "factor alone gives | its error |",
           "| --- | ---: | ---: | --- | ---: | ---: | ---: |"]
    for r in rows:
        out.append("| %s | %.2f | %.2f | %s | %.3fx | %.3fx | %+.1f%% |" % (
            r["support"].replace("_", " "), r["first_hinge_u"], r["collapse_u"],
            "yes" if r["first_hinge_is_mechanism"] else "no",
            r["reserve_over_first_yield"], r["package_reserve"], r["package_error_pct"]))
    out.append("")
    det = [r for r in rows if r["first_hinge_is_mechanism"]]
    ind = [r for r in rows if not r["first_hinge_is_mechanism"]]
    out.append(textwrap.fill(
        "The two determinate supports are the control: the first hinge is the mechanism, the reserve "
        "over first yield is the shape factor exactly - %.3f on both - and the package's own "
        "`plastic_collapse_load_n` is the right answer there. The indeterminate ones are where it is "
        "not: a propped cantilever carries %.2f times the first-hinge load before the second hinge "
        "opens, so its reserve is %.3fx rather than %.3fx, and a beam fixed at both ends gets %.2fx. "
        "So the shape factor is a statement about a section and the collapse load is a statement "
        "about a structure, and for anything but a determinate support the package's number is the "
        "first hinge with the section's reserve bolted on - %+.0f%% and %+.0f%% against the mechanism "
        "the beam actually has."
        % (det[0]["reserve_over_first_yield"], ind[0]["collapse_u"] / ind[0]["first_hinge_u"],
           ind[0]["reserve_over_first_yield"], det[0]["reserve_over_first_yield"],
           ind[1]["reserve_over_first_yield"], ind[0]["package_error_pct"],
           ind[1]["package_error_pct"]), width=92))
    out.append("")
    out.append(textwrap.fill(
        "The strain hardening the Limits also name is still outside this: a rigid-perfectly-plastic "
        "mechanism is a load, and a real section carries past it by however much its hardening "
        "curve says. What is closed here is the other half - the mechanism, which needs no material "
        "data at all.", width=92))
    return "\n".join(out)


def elastic_plastic_curvature_ratio(moment_ratio: float,
                                   shape_factor: float = RECTANGLE_SHAPE_FACTOR) -> float:
    """Curvature at a moment, in units of the curvature at first yield, for a rectangular section.

    Below first yield the section is elastic and the curvature is proportional to the moment. Above
    it the extreme fibres are plastic and the elastic core shrinks, which for a rectangle gives
    ``M / M_p = 1 - (1/3) (kappa_y / kappa)^2`` - exact, from the stress block, and invertible in
    closed form. At ``M = M_p`` the curvature is unbounded, which is the hinge: a section that can
    carry the moment at any curvature is a section that has stopped resisting.
    """
    r = float(moment_ratio)
    if r < 0.0:
        raise ValueError("a moment ratio is not negative")
    if r <= 1.0:
        return r
    if r >= shape_factor:
        return float("inf")
    return 1.0 / math.sqrt(3.0 - 2.0 * r)


def post_hinge_tip_deflection(section, length_m: float, yield_pa: float, E_pa: float,
                              load_n: float, samples: int = 4000,
                              shape_factor: float = RECTANGLE_SHAPE_FACTOR) -> dict:
    """The tip deflection of a cantilever loaded past first yield, elastic-perfectly-plastic.

    A cantilever's moment field is statically determinate - ``M(x) = P (L - x)`` - so past first
    yield there is nothing to solve: the section yields over the length where that moment exceeds
    ``M_y``, the curvature there follows the rectangular elastic-plastic relation, and the tip is the
    curvature integrated against its own lever arm, ``int kappa(x) (L - x) dx``, which is the
    unit-load weight for a tip deflection. Until 24 December this weighted every plastic fibre by the
    full span instead - the plastic rotation times ``L`` - which is the answer for a hinge at the root
    and an overstatement for a plastic zone spread along it: 1.3% on the tip at 0.999 of the collapse
    load on the bracket in the table. No plastic hinge length is supplied and no hardening is
    assumed, which is what the Limits say the model does not have; what this adds is the deflection
    the Limits leave out, up to the load where it stops being defined.

    At or past the collapse load the answer does not exist: the plastic zone has grown to where the
    curvature is unbounded and the deflection is not determined by equilibrium, which is the
    mechanism and not a number.
    """
    EI = E_pa * section["I_m4"]
    My = yield_pa * section["section_modulus_m3"]
    p_yield = My / length_m
    p_collapse = shape_factor * p_yield
    elastic = load_n * length_m ** 3 / (3.0 * EI)
    if load_n >= p_collapse:
        raise ValueError("at or past the plastic collapse load the deflection is not determined")
    if load_n <= p_yield:
        return {"load_n": load_n, "elastic_tip_m": elastic, "tip_m": elastic,
                "plastic_rotation_rad": 0.0, "plastic_zone_m": 0.0,
                "p_yield_n": p_yield, "p_collapse_n": p_collapse}
    zone = length_m - My / load_n
    kappa_y = My / EI
    total = 0.0
    weighted = 0.0
    dx = zone / samples
    for k in range(samples):
        x = (k + 0.5) * dx
        moment = load_n * (length_m - x)
        ratio = elastic_plastic_curvature_ratio(moment / My, shape_factor)
        extra = (ratio - moment / My) * kappa_y
        total += extra * dx
        weighted += extra * (length_m - x) * dx
    return {"load_n": load_n, "elastic_tip_m": elastic, "tip_m": elastic + weighted,
            "plastic_rotation_rad": total, "plastic_zone_m": zone,
            "p_yield_n": p_yield, "p_collapse_n": p_collapse}


#: load as a fraction of the plastic collapse load, which is the one number the post-hinge deflection
#: depends on: the geometry and the modulus cancel out of the ratio
POST_HINGE_FRACTIONS = (0.5, 0.8, 0.9, 0.95, 0.99, 0.999)


#: the hardening ratios the table sweeps: the slope past yield over the elastic modulus
HARDENING_RATIOS = (0.005, 0.01, 0.05, 0.1)
#: the loads, as fractions of the perfectly plastic collapse load
HARDENING_FRACTIONS = (0.9, 1.0, 1.1, 1.2)


def hardening_tip_deflection(section, length_m: float, yield_pa: float, E_pa: float,
                             load_n: float, hardening: float,
                             shape_factor: float = RECTANGLE_SHAPE_FACTOR) -> dict:
    """The tip of a cantilever with a bilinear moment-curvature law, in closed form.

    The Limits say strain hardening is outside the model, and without it the determinate cantilever
    stops at ``Mp / L``: the plastic zone has grown to the root and the deflection is not a number.
    Give the section a slope ``H E`` past yield and there is no mechanism at all, because the moment
    field is determinate and every section can carry more. The curvature past ``My`` is

        kappa = My / EI + (M - My) / (H EI)

    and the tip is that integrated against its own lever arm, ``int kappa(x) (L - x) dx``. The extra
    term is an integral of a cubic and comes out exact:

        d_plastic = (1/H - 1) / EI * (P L^3 / 3 - My L^2 / 2 + My^3 / (6 P^2))

    Two controls, and neither is fitted. At ``H = 1`` the bracket is multiplied by zero and the answer
    is the elastic one at every load. At ``P = My / L`` the bracket itself vanishes - ``My L^2 / 3 -
    My L^2 / 2 + My L^2 / 6`` - so first yield is continuous with the elastic line, which is the only
    thing the two halves of the curve have to agree on. Past the collapse load the deflection keeps
    growing and its tangent is ``H`` times the elastic stiffness, because the plastic term dominates
    the elastic one.
    """
    if hardening <= 0.0:
        raise ValueError("a hardening ratio has to be positive; zero is the perfectly plastic model")
    if load_n <= 0.0:
        raise ValueError("the load has to be positive")
    EI = E_pa * section["I_m4"]
    My = yield_pa * section["section_modulus_m3"]
    p_yield = My / length_m
    p_collapse = shape_factor * p_yield
    elastic = load_n * length_m ** 3 / (3.0 * EI)
    if load_n <= p_yield:
        return {"load_n": load_n, "elastic_tip_m": elastic, "tip_m": elastic,
                "plastic_tip_m": 0.0, "p_yield_n": p_yield, "p_collapse_n": p_collapse}
    bracket = (load_n * length_m ** 3 / 3.0 - My * length_m ** 2 / 2.0
               + My ** 3 / (6.0 * load_n ** 2))
    plastic = (1.0 / hardening - 1.0) / EI * bracket
    return {"load_n": load_n, "elastic_tip_m": elastic, "tip_m": elastic + plastic,
            "plastic_tip_m": plastic, "p_yield_n": p_yield, "p_collapse_n": p_collapse}


def hardening_rows(width_m: float = 0.030, depth_m: float = 0.012, length_m: float = 0.25,
                   fractions=HARDENING_FRACTIONS, ratios=HARDENING_RATIOS,
                   material_name: str = "aluminium") -> list:
    """What strain hardening buys, at the loads where the perfectly plastic model has no answer."""
    from . import section as section_mod
    material = section_mod.MATERIALS[material_name]
    sec = section_mod.rectangle(width_m, depth_m, material["density_kg_m3"])
    probe = hardening_tip_deflection(sec, length_m, material["yield_pa"], material["E_pa"],
                                     1.0, 0.01)
    rows = []
    for hardening in ratios:
        for fraction in fractions:
            load = fraction * probe["p_collapse_n"]
            out = hardening_tip_deflection(sec, length_m, material["yield_pa"], material["E_pa"],
                                           load, hardening)
            rows.append({"fraction": fraction, "hardening": hardening, "load_n": load,
                         "elastic_tip_mm": 1000.0 * out["elastic_tip_m"],
                         "tip_mm": 1000.0 * out["tip_m"],
                         "ratio": out["tip_m"] / out["elastic_tip_m"],
                         "p_yield_n": out["p_yield_n"], "p_collapse_n": out["p_collapse_n"]})
    return rows


def hardening_markdown(rows, length_m: float = 0.25) -> str:
    out = ["| load / collapse load | hardening, H | load (N) | tip, elastic model (mm) "
           "| tip with hardening (mm) | over the elastic model | tip / span |",
           "| ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for r in rows:
        out.append("| %.2f | %.3f | %.1f | %.3f | %.3f | %.1f%% | %.2f |"
                   % (r["fraction"], r["hardening"], r["load_n"], r["elastic_tip_mm"],
                      r["tip_mm"], 100.0 * (r["ratio"] - 1.0), r["tip_mm"] / (1000.0 * length_m)))
    out.append("")
    out.append("first yield %.1f N, perfectly plastic collapse %.1f N"
               % (rows[0]["p_yield_n"], rows[0]["p_collapse_n"]))
    out.append("")
    import textwrap
    softest = min(rows, key=lambda r: (r["hardening"], r["fraction"]))
    stiffest = max(rows, key=lambda r: (r["hardening"], -r["fraction"]))
    at_collapse = [r for r in rows if abs(r["fraction"] - 1.0) < 1e-12]
    out.append(textwrap.fill(
        "Two things follow, and the second is the one that matters. The first is that hardening "
        "removes the mechanism rather than postponing it: for a determinate cantilever the moment "
        "field is `P (L - x)` whatever the section does, so a section with any slope past yield can "
        "always carry more, and there is no collapse load at all - the load-deflection curve simply "
        "continues, with a tangent `H` times the elastic stiffness once the plastic term dominates. "
        "The second is that this does not extend the useful range of the model by a single row. At "
        "the collapse load the tip is %.0f mm at H = %.3f and %.0f mm at H = %.3f, on a %.0f mm "
        "cantilever: %.1f and %.1f spans, where the small-deflection assumption the whole table rests "
        "on has been gone for a long time. Even at 0.9 of the collapse load the softest row is %.1f "
        "spans."
        % ([r for r in at_collapse if r["hardening"] == min(x["hardening"] for x in at_collapse)][0]["tip_mm"],
           min(r["hardening"] for r in at_collapse),
           [r for r in at_collapse if r["hardening"] == max(x["hardening"] for x in at_collapse)][0]["tip_mm"],
           max(r["hardening"] for r in at_collapse), 1000.0 * length_m,
           [r for r in at_collapse if r["hardening"] == min(x["hardening"] for x in at_collapse)][0]["tip_mm"] / (1000.0 * length_m),
           [r for r in at_collapse if r["hardening"] == max(x["hardening"] for x in at_collapse)][0]["tip_mm"] / (1000.0 * length_m),
           softest["tip_mm"] / (1000.0 * length_m)), width=92))
    out.append("")
    out.append(textwrap.fill(
        "So the honest reading is that the model ends at the hinge not because the mechanism is the "
        "next thing that happens but because the geometry changes first: a bracket that has yielded "
        "that far has swung, and `elastica_tip` is the tool past that point rather than this table. "
        "What the table is good for is the other direction - it shows that the load fraction, not the "
        "hardening ratio, is what decides whether the answer is inside the assumptions, since the "
        "same H = %.3f row runs from %.2f to %.2f spans across a 30%% change in load."
        % (stiffest["hardening"],
           min(r["tip_mm"] for r in rows if r["hardening"] == stiffest["hardening"]) / (1000.0 * length_m),
           max(r["tip_mm"] for r in rows if r["hardening"] == stiffest["hardening"]) / (1000.0 * length_m)),
        width=92))
    return "\n".join(out)


def post_hinge_rows(width_m: float = 0.030, depth_m: float = 0.012, length_m: float = 0.25,
                    fractions=POST_HINGE_FRACTIONS, material_name: str = "aluminium",
                    samples: int = 4000):
    """Past the hinge: how far the tip has moved at a given fraction of the collapse load.

    The Limits stop at the hinge and say the deflection after it is outside the model. The deflection
    *up to* the hinge is not: the moment field is determinate, the rectangular section's
    elastic-plastic curvature is exact, and the tip follows from integrating it. What this table
    shows is that the answer is a function of one number - the load as a fraction of the collapse
    load - because the section, the length and the modulus all cancel out of the ratio.
    """
    from . import section as section_mod
    material = section_mod.MATERIALS[material_name]
    sec = section_mod.rectangle(width_m, depth_m, material["density_kg_m3"])
    probe = post_hinge_tip_deflection(sec, length_m, material["yield_pa"], material["E_pa"], 0.0)
    rows = []
    for fraction in fractions:
        load = fraction * probe["p_collapse_n"]
        out = post_hinge_tip_deflection(sec, length_m, material["yield_pa"], material["E_pa"],
                                       load, samples=samples)
        rows.append({"fraction": fraction, "load_n": load,
                     "elastic_tip_mm": 1000.0 * out["elastic_tip_m"],
                     "tip_mm": 1000.0 * out["tip_m"],
                     "ratio": out["tip_m"] / out["elastic_tip_m"],
                     "plastic_zone_over_length": out["plastic_zone_m"] / length_m,
                     "p_yield_n": out["p_yield_n"], "p_collapse_n": out["p_collapse_n"]})
    return rows


def post_hinge_markdown(rows) -> str:
    out = ["| load / collapse load | load (N) | tip, elastic model (mm) | tip with the plastic zone (mm)"
           " | the elastic model understates it by | plastic zone / length |",
           "| ---: | ---: | ---: | ---: | ---: | ---: |"]
    for r in rows:
        out.append("| %.3f | %.1f | %.3f | %.3f | %.0f%% | %.2f |"
                   % (r["fraction"], r["load_n"], r["elastic_tip_mm"], r["tip_mm"],
                      100.0 * (r["ratio"] - 1.0), r["plastic_zone_over_length"]))
    out.append("")
    out.append("first yield %.1f N, plastic collapse %.1f N" % (rows[0]["p_yield_n"],
                                                               rows[0]["p_collapse_n"]))
    return "\n".join(out)


def collapse_rows(width_m: float = 0.030, depths_mm=(12, 20, 40, 60), length_m: float = 0.25,
                  materials=None):
    """First yield against plastic collapse, on the same bracket and the same loads as the yield table.

    The Limits say a bracket loaded past its yield is outside this model entirely. Half of that is
    answerable without leaving the model: the load at which the root becomes a hinge is the yield load
    times the shape factor, and the ratio of Euler's load to it says whether strength or stability ends
    the bracket. What stays outside is everything after the hinge - the mechanism, the deflection that
    got there, and the strain hardening that would carry it further.
    """
    from . import section as section_mod
    materials = materials or section_mod.MATERIALS
    rows = []
    for depth_mm in depths_mm:
        depth_m = depth_mm / 1000.0
        for name, material in materials.items():
            sec = section_mod.rectangle(width_m, depth_m, material["density_kg_m3"])
            EI = material["E_pa"] * sec["I_m4"]
            p_yield = yield_load_n(sec, length_m, material["yield_pa"])
            p_collapse = plastic_collapse_load_n(sec, length_m, material["yield_pa"])
            p_euler = math.pi ** 2 * EI / (4.0 * length_m ** 2)
            tip_collapse = p_collapse * length_m ** 3 / (3.0 * EI)
            rows.append({"depth_mm": depth_mm, "material": name, "yield_load_n": p_yield,
                         "collapse_load_n": p_collapse, "reserve": p_collapse / p_yield,
                         "euler_over_collapse": p_euler / p_collapse,
                         "tip_at_collapse_mm": 1000.0 * tip_collapse,
                         "beta_at_collapse": p_collapse * length_m ** 2 / EI})
    return rows


def collapse_markdown(rows) -> str:
    out = ["| depth (mm) | material | first yield (N) | plastic collapse (N) | reserve | Euler / collapse | tip at collapse (mm) | P L^2 / EI there |",
           "| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for r in rows:
        out.append("| %d | %s | %.1f | %.1f | %.2f | %.1f | %.1f | %.2f |"
                   % (r["depth_mm"], r["material"], r["yield_load_n"], r["collapse_load_n"],
                      r["reserve"], r["euler_over_collapse"], r["tip_at_collapse_mm"],
                      r["beta_at_collapse"]))
    return "\n".join(out)


def elastica_rows(length_m: float = 0.25, EI: float = 70.0, loads=ELASTICA_LOADS) -> list[dict]:
    """How far the linear answer is from the elastica, over the loads that make it matter.

    The load is swept as ``P L^2 / EI`` because that is the only quantity the elastica depends on:
    the shape of a bent cantilever is the same at every length and stiffness for the same value of it.
    The linear column is ``P L^3 / 3 EI`` and the ratio is what a design using the linear answer is
    out by.
    """
    rows = []
    for beta in loads:
        p = beta * EI / (length_m ** 2)
        dy, dx, tip = elastica_tip(length_m, EI, p)
        linear = p * length_m ** 3 / (3.0 * EI)
        rows.append({"beta": float(beta), "load_n": float(p), "dy_m": float(dy),
                     "linear_m": float(linear),
                     "over_pct": float(100.0 * (linear / dy - 1.0)) if dy > 1e-12 else 0.0,
                     "dx_m": float(dx), "tip_deg": float(math.degrees(tip))})
    return rows


def elastica_markdown(rows) -> str:
    out = ["| P L^2 / EI | tip load | vertical drop | linear answer | the linear answer is | horizontal reach left | tip angle |",
           "| ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for r in rows:
        out.append("| %.2f | %.0f N | %.2f mm | %.2f mm | %+.1f%% | %.1f mm | %.1f deg |" % (
            r["beta"], r["load_n"], 1000.0 * r["dy_m"], 1000.0 * r["linear_m"],
            r["over_pct"], 1000.0 * r["dx_m"], r["tip_deg"]))
    return "\n".join(out)


def _hermite_row(xi):
    """The four cubic shape functions at a normalised position, for the consistent load integrals."""
    return np.array([1.0 - 3.0 * xi ** 2 + 2.0 * xi ** 3,
                     xi - 2.0 * xi ** 2 + xi ** 3,
                     3.0 * xi ** 2 - 2.0 * xi ** 3,
                     -xi ** 2 + xi ** 3])


def element_patch_load(L: float, w_n_per_m: float, a_m: float, b_m: float):
    """The consistent nodal load of a uniform load that covers only part of one element.

    ``a_m`` and ``b_m`` are measured from the element's own left node. A load over part of an element
    is not polynomial in the element's coordinates in the sense the cubic element assumes - the shape
    functions are cubics and the load is a step - so the nodal vector is the exact integral of the
    shape functions over the loaded length and the answer is then exact at the nodes for the load it
    was built for, and approximate for everything the load does between them. Three-point Gauss is
    exact for these cubics, so the integral is arithmetic rather than an approximation.
    """
    a, b = max(0.0, float(a_m)), min(float(L), float(b_m))
    f = np.zeros(4)
    if b <= a or w_n_per_m == 0.0:
        return f
    gauss = np.array([-0.7745966692414834, 0.0, 0.7745966692414834])
    weights = np.array([5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0])
    half = 0.5 * (b - a)
    mid = 0.5 * (a + b)
    for g, wq in zip(gauss, weights):
        x = mid + half * g
        xi = x / L
        f += wq * half * w_n_per_m * _hermite_row(xi) * np.array([1.0, L, 1.0, L])
    return f


def consistent_patch_load(n_elements: int, length_m: float, w_n_per_m: float,
                          a_m: float, b_m: float):
    """Assemble a uniform load over ``[a_m, b_m]`` of the span, whatever elements it covers."""
    ndof = 2 * (n_elements + 1)
    f = np.zeros(ndof)
    L = length_m / n_elements
    for e in range(n_elements):
        x0, x1 = e * L, (e + 1) * L
        lo, hi = max(a_m, x0), min(b_m, x1)
        if hi <= lo:
            continue
        fe = element_patch_load(L, w_n_per_m, lo - x0, hi - x0)
        f[2 * e:2 * e + 4] += fe
    return f


def static_patch(n_elements: int, length_m: float, EI: float, mass_per_m: float,
                 w_n_per_m: float, a_m: float, b_m: float, support: str = "cantilever"):
    """Tip deflection under a uniform load that covers only part of the span."""
    K, _ = assemble(n_elements, length_m, EI, mass_per_m)
    f = consistent_patch_load(n_elements, length_m, w_n_per_m, a_m, b_m)
    fixed = fixed_dofs(n_elements, support)
    free = [d for d in range(K.shape[0]) if d not in fixed]
    u = np.zeros(K.shape[0])
    u[free] = np.linalg.solve(K[np.ix_(free, free)], f[free])
    return {"tip_deflection_m": float(u[-2])}


def exact_patch_tip_deflection(length_m: float, EI: float, w_n_per_m: float,
                               a_m: float, b_m: float) -> float:
    """The cantilever's tip deflection under a patch load, by virtual work.

    A point load ``P`` at ``x`` puts ``P x^2 (3L - x) / 6EI`` at the tip, so a uniform load over
    ``[a, b]`` puts the integral of that over the loaded length there: ``w/(6EI) [L x^3 - x^4/4]``
    between the two ends. It is exact for any patch and any span, which is what makes it a check
    rather than another approximation.
    """
    def primitive(x):
        return length_m * x ** 3 - 0.25 * x ** 4

    return w_n_per_m * (primitive(b_m) - primitive(a_m)) / (6.0 * EI)


def exact_patch_field(length_m: float, EI: float, w_n_per_m: float, a_m: float, b_m: float,
                      x_m: float) -> float:
    """The cantilever's deflection at ``x`` under a patch load, by the point-load influence.

    A unit load at ``s`` deflects ``x`` by ``x^2 (3s - x)/6EI`` when the load is beyond it and by
    ``s^2 (3x - s)/6EI`` when it is behind it, so the patch is that influence integrated over the
    loaded length. Quadrature rather than a closed form because the two branches meet at ``x``, and
    twenty thousand points is far below the errors being measured.
    """
    s = np.linspace(a_m, b_m, 20001)
    influence = np.where(x_m <= s, x_m * x_m * (3.0 * s - x_m),
                         s * s * (3.0 * x_m - s)) / (6.0 * EI)
    return float(np.trapezoid(w_n_per_m * influence, s))


def patch_sweep(length_m: float = 0.25, EI: float = 298.08, mass_per_m: float = 0.972,
                w_n_per_m: float = 100.0, a_m: float = 0.10, b_m: float = 0.20,
                element_counts=(1, 2, 4, 5, 8, 10, 16, 20, 32), probe_m: float = None):
    """What a load over part of the span costs, node by node and between them.

    The package could take a point load between two nodes and a uniform load over the whole span, and
    nothing in between: a distributed load over part of the beam is the commonest of the three in a
    real bracket (a motor bolted over 40% of it, a cable tray resting on the middle) and it had no
    function. The consistent vector for it is the integral of the cubic shape functions over the
    loaded length, which is exact arithmetic, so the nodal answer is exact for the same reason the
    point load's is - and the section is here to show which answers that covers.
    """
    if probe_m is None:
        probe_m = 0.5 * (a_m + b_m)
    tip_exact = exact_patch_tip_deflection(length_m, EI, w_n_per_m, a_m, b_m)
    moment_exact = w_n_per_m * (b_m ** 2 - a_m ** 2) / 2.0
    field_exact = exact_patch_field(length_m, EI, w_n_per_m, a_m, b_m, probe_m)
    rows = []
    for n in element_counts:
        h = length_m / n
        K, _ = assemble(n, length_m, EI, mass_per_m)
        f = consistent_patch_load(n, length_m, w_n_per_m, a_m, b_m)
        fixed = fixed_dofs(n, "cantilever")
        free = [d for d in range(K.shape[0]) if d not in fixed]
        u = np.zeros(K.shape[0])
        u[free] = np.linalg.solve(K[np.ix_(free, free)], f[free])
        root_moment = EI * (-6.0 * u[0] - 4.0 * h * u[1] + 6.0 * u[2] - 2.0 * h * u[3]) / h ** 2
        e = min(n - 1, int(probe_m / h))
        xi = (probe_m - e * h) / h
        field = float((_hermite_row(xi) * np.array([1.0, h, 1.0, h])) @ u[2 * e:2 * e + 4])
        rows.append({"n_elements": n, "node_at_ends": bool(abs(a_m / h - round(a_m / h)) < 1e-9
                                                          and abs(b_m / h - round(b_m / h)) < 1e-9),
                     "tip_error_pct": 100.0 * (u[-2] - tip_exact) / tip_exact,
                     "moment_error_pct": 100.0 * (root_moment - moment_exact) / moment_exact,
                     "field_error_pct": 100.0 * (field - field_exact) / field_exact})
    return {"rows": rows, "a_m": a_m, "b_m": b_m, "probe_m": probe_m, "w_n_per_m": w_n_per_m,
            "length_m": length_m, "tip_exact_m": tip_exact, "moment_exact_nm": moment_exact}


def _tiny(pct: float, digits: int = 3) -> str:
    """A percentage, with a value under half of the last digit printed as a clean zero.

    Every table here prints a difference from an exact answer, and an exact answer prints as
    "-0.000%" or "+0.000%" depending on which side of zero the arithmetic landed. A reader should not
    have to wonder whether that sign means anything.
    """
    if abs(pct) < 0.5 * 10.0 ** (-digits):
        return "0." + "0" * digits + "%"
    return "%+.*f%%" % (digits, pct)


def patch_markdown(rep) -> str:
    out = ["| elements | a node at each end of the load | tip error | root moment error | the field at %.3f m |"
           % rep["probe_m"],
           "| ---: | :---: | ---: | ---: | ---: |"]
    for r in rep["rows"]:
        out.append("| %d | %s | %s | %s | %s |" % (
            r["n_elements"], "yes" if r["node_at_ends"] else "no",
            _tiny(r["tip_error_pct"]), _tiny(r["moment_error_pct"]), _tiny(r["field_error_pct"])))
    return "\n".join(out)
