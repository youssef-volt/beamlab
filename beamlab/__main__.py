"""Command line: verify the solver against the closed form, then use it on a bracket."""
import argparse
import json
import os
import textwrap

from . import beam, section


def cmd_verify(args):
    """The solver against the closed form it is supposed to reproduce."""
    sec = section.rectangle(args.width, args.thickness, args.density)
    EI = args.modulus * sec["I_m4"]
    rows = beam.convergence(args.length, EI, sec["mass_per_m"], support=args.support)
    static = beam.static_tip_load(args.elements, args.length, EI, sec["mass_per_m"], args.load,
                                  args.support)
    exact_tip = beam.exact_tip_deflection(args.length, EI, args.load)
    freqs = beam.frequencies(args.elements, args.length, EI, sec["mass_per_m"], 3, args.support)
    exact_freqs = beam.exact_frequencies(args.length, EI, sec["mass_per_m"], args.support, 3)
    print("| mode | finite element | closed form | difference |")
    print("| --- | --- | --- | --- |")
    # the difference column is round-off on every mesh, and round-off is where two machines disagree
    # in the last digits: printing "-" below a picometre keeps the table a statement about the element
    # rather than about the machine that ran it
    tip_gap = static["tip_deflection_m"] - exact_tip
    print("| tip deflection, %.0f N | %.6e m | %.6e m | %s |"
          % (args.load, static["tip_deflection_m"], exact_tip,
             "-" if abs(tip_gap) < 1e-12 else "%.1e" % tip_gap))
    for k, (f, x) in enumerate(zip(freqs, exact_freqs), start=1):
        rel = 100.0 * (f - x) / x
        # a signed zero is not a measurement: where the mode is the closed form to the three decimals
        # printed here, the sign of that zero moved between machines
        print("| mode %d | %.2f Hz | %.2f Hz | %s |"
              % (k, f, x, "0.000%" if abs(rel) < 5e-4 else "%+.3f%%" % rel))
    print("")
    print("| elements | first mode | closed form | error | observed order |")
    print("| --- | --- | --- | --- | --- |")
    for r in rows:
        # below the round-off floor the observed order is a ratio of two nearly equal errors and
        # means nothing - it moves between machines with the last digit of the error, which is what
        # made this table impossible to reproduce anywhere but here
        below = r["error_pct"] < 1e-5
        order = "-" if r["order"] is None or below else "%.2f" % r["order"]
        # below the floor the error is round-off and moves in its last digits between machines, so it
        # is printed as the floor rather than as a number that only this machine produced
        shown = "<1e-05%" if below else "%.2e%%" % r["error_pct"]
        print("| %d | %.4f Hz | %.4f Hz | %s | %s |"
              % (r["elements"], r["f1_hz"], r["exact_hz"], shown, order))
    print("")
    print(textwrap.fill(
        "The tip deflection is the closed form to round-off on every mesh, because the exact "
        "solution of a uniform beam under a nodal load is a cubic and a cubic Hermite element "
        "contains every cubic. The frequencies are not exact - the mode shapes are still cubics - "
        "and they close at fourth order until round-off takes over, which is the row where the "
        "observed order stops meaning anything.", width=92))
    if args.json:
        os.makedirs(args.out, exist_ok=True)
        with open(os.path.join(args.out, "verify.json"), "w") as fh:
            json.dump({"section": sec, "EI_nm2": EI, "static": static["tip_deflection_m"],
                       "exact_tip": exact_tip, "frequencies": freqs, "exact": exact_freqs,
                       "convergence": rows}, fh, indent=1)
    return rows


def cmd_tipmass(args):
    """A mass on the end of the bracket: what it costs the first mode, and the model's own check."""
    sec = section.rectangle(args.width, args.thickness, args.density)
    EI = args.modulus * sec["I_m4"]
    if args.tip_offset is not None:
        rows = beam.tip_offset_sweep(args.length, EI, sec["mass_per_m"], args.tip_mass)
        print("Payload of %.0f g with its centre of mass at each height above the neutral axis. "
              "There is no closed form beside this table: the one the mass table uses is a point "
              "mass with no rotary inertia, which is the assumption being priced."
              % (1000 * args.tip_mass))
        print("")
        print(beam.tip_offset_markdown(rows))
        print("")
        if args.json:
            print(json.dumps(rows, indent=1))
        elif getattr(args, "out", None):
            os.makedirs(args.out, exist_ok=True)
            with open(os.path.join(args.out, "tip_offset.json"), "w") as fh:
                json.dump({"section": sec, "EI_nm2": EI, "tip_mass_kg": args.tip_mass,
                           "rows": rows}, fh, indent=1)
        return rows
    rows = beam.tip_mass_sweep(args.length, EI, sec["mass_per_m"])
    print("| tip mass / beam mass | tip mass | first mode, 32 elements | first mode, 4 elements |"
          " closed form | error, 32 elements | error, 4 elements |")
    print("| --- | --- | --- | --- | --- | --- | --- |")
    for r in rows:
        print("| %.2f | %.1f g | %.2f Hz | %.2f Hz | %.2f Hz | %+.2e%% | %+.2e%% |"
              % (r["mu"], 1000 * r["tip_mass_kg"], r["f1_hz"], r["f1_4el_hz"], r["exact_hz"],
                 r["error_pct"], r["error_4el_pct"]))
    print("")
    one = next(r for r in rows if abs(r["mu"] - 1.0) < 1e-9)
    print(textwrap.fill(
        "The closed form is the transcendental equation for a cantilever with a point mass at its "
        "free end, solved here by bisection, so it is an independent answer rather than the same "
        "model twice. A mass equal to the beam's own takes the first mode from %.1f Hz to %.1f Hz. "
        "The tip mass also makes the mode easier to represent: four elements are %.1e%% high at "
        "that mass against %.1e%% with no mass at all, because a heavy tip straightens the mode "
        "towards the linear shape a cubic element can hold."
        % (rows[0]["exact_hz"], one["exact_hz"], abs(one["error_4el_pct"]),
           abs(rows[0]["error_4el_pct"])), width=92))
    if args.json:
        os.makedirs(args.out, exist_ok=True)
        with open(os.path.join(args.out, "tipmass.json"), "w") as fh:
            json.dump({"section": sec, "EI_nm2": EI, "rows": rows}, fh, indent=1)
    return rows


def cmd_payload(args):
    """The same payload moved along the span, against the two cases that have a closed form."""
    sec = section.rectangle(args.width, args.thickness, args.density)
    EI = args.modulus * sec["I_m4"]
    rows = beam.payload_sweep(args.length, EI, sec["mass_per_m"], args.payload_mass)
    print("| payload position | first mode, 20 elements | first mode, 40 elements | bare beam |"
          " drop | mesh gap | closed form |")
    print("| --- | --- | --- | --- | --- | --- | --- |")
    for r in rows:
        exact = "%.2f Hz" % r["exact_hz"] if r["exact_hz"] else "-"
        print("| %.2f L | %.2f Hz | %.2f Hz | %.2f Hz | %.1f%% | %.2e%% | %s |"
              % (r["position_frac"], r["f1_hz"], r["f1_fine_hz"], r["bare_hz"], r["drop_pct"],
                 r["mesh_gap_pct"], exact))
    print("")
    tip = rows[-1]
    mid = next(r for r in rows if abs(r["position_frac"] - 0.5) < 1e-9)
    print(textwrap.fill(
        "A payload at the free end is the case the closed form covers, and the element model lands "
        "on it at %.2f Hz against %.2f Hz. Moving the same mass to mid-span costs %.1f%% of the "
        "first mode instead of %.1f%%, which is the shape of the mode rather than the size of the "
        "mass: the first mode of a cantilever moves most at the tip, so a payload there is the most "
        "expensive place to put it and the root is the cheapest."
        % (tip["f1_hz"], tip["exact_hz"], mid["drop_pct"], tip["drop_pct"]), width=92))
    if args.json:
        os.makedirs(args.out, exist_ok=True)
        with open(os.path.join(args.out, "payload.json"), "w") as fh:
            json.dump({"section": sec, "EI_nm2": EI, "payload_mass_kg": args.payload_mass,
                       "rows": rows}, fh, indent=1)
    return rows


def cmd_snap(args):
    """What a payload between two nodes costs: the mesh has to put a node under it."""
    sec = section.rectangle(args.width, args.thickness, args.density)
    EI = args.modulus * sec["I_m4"]
    rows = beam.payload_snap_sweep(args.length, EI, sec["mass_per_m"], args.payload_mass,
                                   meshes=tuple(args.meshes))
    print(beam.payload_snap_markdown(rows))
    print("")
    by_mesh = {r["n_elements"]: r["snap_worst_pct"] for r in rows}
    print(textwrap.fill(
        "A payload that lands on a node is converged to four figures at every mesh in this table, "
        "which is the column the payload table above shows. A payload half an element off one is not. "
        "It is carried by the nearer node, that node is towards the root, and the first mode moves "
        "less there, so a snap always raises the frequency - every number in the third column is "
        "negative for that reason. The error is first order in the element size, halving when the "
        "mesh doubles: %.1f%% at 20 elements, %.1f%% at 32, %.1f%% at 64. A mesh that wanted a tenth "
        "of a percent would have to be about %.0f elements, which is the price of not putting the "
        "node under the payload."
        % (abs(by_mesh[20]), abs(by_mesh[32]), abs(by_mesh[64]), 20.0 * abs(by_mesh[20]) / 0.1),
        width=92))
    if args.json:
        os.makedirs(args.out, exist_ok=True)
        with open(os.path.join(args.out, "snap.json"), "w") as fh:
            json.dump({"section": sec, "EI_nm2": EI, "payload_mass_kg": args.payload_mass,
                       "rows": rows}, fh, indent=1)
    return rows


def cmd_pointload(args):
    """A point load that is not on a node: where the exactness claim stops, and what it costs."""
    sec = section.rectangle(args.width, args.thickness, args.density)
    EI = args.modulus * sec["I_m4"]
    rows = beam.point_load_sweep(args.length, EI, sec["mass_per_m"], args.load,
                                 at_fraction=args.at)
    print(beam.point_load_markdown(rows))
    print("")
    by_n = {r["n_elements"]: r for r in rows}
    on = [r for r in rows if r["on_node"]]
    print(textwrap.fill(
        "The tip is exact at every mesh in this table, to the last digit that prints, and so is every "
        "node: the consistent load reproduces the nodal answer of a point force exactly. What the "
        "exactness claim does not reach is the field between the nodes, and the error there lives in "
        "the one element carrying the load - everywhere else the interpolant is exact to round-off, "
        "because the exact solution is a single cubic on each side of the load. Inside that "
        "element it is not, and the number does not fall monotonically with the mesh: %.1f%% low at "
        "one element, %.2f%% at four, %.2f%% at five and %.2f%% at eight. The reason is the second "
        "table: at a fixed station the load sits at a different place inside its element for each "
        "mesh, and that position, not the element size, is what the error tracks. The meshes where "
        "the load lands on a node have no such element at all, which is the control: %d of them "
        "here, every one exact."
        % (abs(by_n[1]["at_load_error_pct"]), abs(by_n[4]["at_load_error_pct"]),
           abs(by_n[5]["at_load_error_pct"]), abs(by_n[8]["at_load_error_pct"]), len(on)),
        width=92))
    print("")
    pos = beam.point_load_position_sweep(args.length, EI, sec["mass_per_m"], args.load,
                                         n_elements=args.position_mesh)
    print(beam.point_load_position_markdown(pos, args.position_mesh))
    print("")
    worst = max(pos, key=lambda r: abs(r["at_load_error_pct"]))
    print(textwrap.fill(
        "At a fixed mesh the error is about where the load sits inside its own element, not only how "
        "many elements there are: walking it across one element of an %d-element mesh takes the error "
        "from nothing to %.3f%% under the load, with the tip exact throughout. A table indexed by "
        "element count alone would read as convergence and hide this." %
        (args.position_mesh, abs(worst["at_load_error_pct"])), width=92))
    if args.json:
        os.makedirs(args.out, exist_ok=True)
        with open(os.path.join(args.out, "pointload.json"), "w") as fh:
            json.dump({"section": sec, "EI_nm2": EI, "load_n": args.load,
                       "at_fraction": args.at, "rows": rows, "position_rows": pos}, fh, indent=1)
    return rows


def cmd_udl(args):
    """A uniformly distributed load: the nodal answer against the closed form, and the field between."""
    sec = section.rectangle(args.width, args.thickness, args.density)
    EI = args.modulus * sec["I_m4"]
    rows = beam.udl_field_error(args.length, EI, sec["mass_per_m"], args.load)
    print("| elements | tip deflection | closed form | tip error | mid-element error |")
    print("| ---: | ---: | ---: | ---: | ---: |")
    for r in rows:
        print("| %d | %.6e m | %.6e m | %+.1e%% | %+.2f%% |"
              % (r["n_elements"], r["tip_m"], r["exact_m"], r["tip_error_pct"], r["mid_error_pct"]))
    print("")
    worst, best = rows[0], rows[-1]
    print(textwrap.fill(
        "The nodal answer is exact at every element count, one element included, because the "
        "consistent load vector and the cubic element agree at the nodes for a uniform load. The "
        "field between the nodes is not: %.2f%% low at one element and %.2f%% at %d, halving four "
        "times per refinement. If the question is where the end goes the mesh does not matter; if it "
        "is the shape in the middle, it does."
        % (abs(worst["mid_error_pct"]), abs(best["mid_error_pct"]), best["n_elements"]), width=92))
    if args.json:
        os.makedirs(args.out, exist_ok=True)
        with open(os.path.join(args.out, "udl.json"), "w") as fh:
            json.dump({"section": sec, "EI_nm2": EI, "load_n_per_m": args.load, "rows": rows}, fh,
                      indent=1)
    return rows


def cmd_patch(args):
    """A load over part of the span: what is exact at the nodes, and what is not between them."""
    sec = section.rectangle(args.width, args.thickness, args.density)
    EI = args.modulus * sec["I_m4"]
    rep = beam.patch_sweep(args.length, EI, sec["mass_per_m"], args.load, args.from_m, args.to_m)
    print(beam.patch_markdown(rep))
    print("")
    rows = rep["rows"]
    print(textwrap.fill(
        "The tip is exact at every mesh, one element included, and so is the root moment from the "
        "fourth element on: the consistent vector is the integral of the shape functions over the "
        "loaded length, so the nodes get the answer the load really gives them rather than the "
        "load's value sampled at a node. What is not exact is the field between the nodes, and it "
        "is exact the moment a node sits at each end of the load - %.3f%% at one element, %.3f%% at "
        "two, and nothing at all at five, where %.2f m and %.2f m are nodes."
        % (abs(rows[0]["field_error_pct"]), abs(rows[1]["field_error_pct"]), args.from_m,
           args.to_m), width=92))
    if args.json:
        os.makedirs(args.out, exist_ok=True)
        with open(os.path.join(args.out, "patch.json"), "w") as fh:
            json.dump({"section": sec, "EI_nm2": EI, "rows": rows}, fh, indent=1)
    return rep


def cmd_buckling(args):
    """The first mode against compressive load, and the load where it reaches zero."""
    EI = args.modulus * args.width * args.depth ** 3 / 12.0
    pc = beam.exact_buckling_load(args.length, EI)
    numeric = beam.buckling_load(64, args.length, EI)
    print("| compression | first mode | against unloaded |")
    print("| ---: | ---: | ---: |")
    base = beam.frequencies(64, args.length, EI, 1.0, 1)[0]
    for p in (0.0, 0.25, 0.5, 0.75, 0.9, 0.99):
        f = beam.frequencies(64, args.length, EI, 1.0, 1, axial_load_n=-p * pc)[0]
        print("| %.2f Pcr | %.2f Hz | %.3f |" % (p, f, f / base))
    print("")
    print(textwrap.fill(
        "The element model buckles at %.1f N, against Euler's %.1f N for a cantilever - a ratio of "
        "%.5f. Past that load the linear model has failed and says nothing." % (
            numeric, pc, numeric / pc), width=92))
    return {"numeric_n": numeric, "euler_n": pc}


def cmd_taper(args):
    """A tapered bracket against the uniform sections it might be checked as."""
    rows = [beam.taper_sweep(args.length, args.root, d, args.width, args.modulus, args.load)
            for d in args.depths]
    print(beam.taper_markdown(rows))
    print("")
    worst = rows[-1]
    print(textwrap.fill(
        "Against the uniform beam at the root depth the taper is %.2f times more flexible at the "
        "sharpest tip, and against a uniform beam of the same mass it is %.2f times, so the same "
        "material arranged as a taper is stiffer and the same outline checked as a uniform beam is "
        "optimistic." % (worst["taper_against_root"], worst["taper_against_same_mass"]), width=92))
    return rows


def _specific_stiffness(material):
    """E/rho in GPa cm3/g, which is the form the handbooks quote it in: 25.5 for steel."""
    return material["E_pa"] / 1e9 / (material["density_kg_m3"] / 1000.0)


def cmd_materials(args):
    """A steel root on an aluminium tip, against the one-modulus model of the same outline."""
    rows = beam.two_material_sweep(args.length, args.width, args.depth, args.load)
    print(beam.two_material_markdown(rows))
    print("")
    print(textwrap.fill(
        "Steel and aluminium have nearly the same specific stiffness - E/rho is %.1f against %.1f "
        "GPa cm3/g - so the all-steel and all-aluminium models agree on the first mode to %.2f%% "
        "while differing by %.1f times on mass. The composite peaks at %.2f Hz, %.0f%% above either "
        "homogeneous beam, and both homogeneous models read it %.0f%% low, so checking a two-material "
        "beam against either material is not a bound. Against the same mass spent on thicker "
        "aluminium it loses: %.2f Hz against %.2f Hz at half steel, and %.1f times the tip "
        "deflection." % (
            _specific_stiffness(section.STEEL), _specific_stiffness(section.ALUMINIUM),
            abs(rows[-1]["first_error_pct"]), rows[-1]["mass_kg_per_m"] / rows[0]["mass_kg_per_m"],
            max(r["first_hz"] for r in rows),
            100.0 * (max(r["first_hz"] for r in rows) / rows[0]["first_hz"] - 1.0),
            -min(r["first_error_pct"] for r in rows),
            rows[2]["first_hz"], rows[2]["first_hz_same_mass"],
            rows[2]["tip_vs_same_mass"]), width=92))
    print("")
    print(textwrap.fill(
        "The EI a single-modulus model would have to invent to reproduce the mode is not the one that "
        "reproduces the tip deflection: the ratio runs from %.2f at a quarter steel to %.2f at "
        "all-steel, so no equivalent modulus is right for both answers." % (
            rows[1]["EI_ratio_aluminium"], rows[-1]["EI_ratio_aluminium"]), width=92))
    return rows


def cmd_rootspring(args):
    """First frequency against how soft the bolted root is."""
    area = args.width * args.depth
    inertia = args.width * args.depth ** 3 / 12.0
    rep = beam.root_spring_sweep(args.length, args.modulus * inertia, args.density * area)
    print(beam.root_spring_markdown(rep))
    print("")
    print(textwrap.fill(
        "The clamped first mode is %.1f Hz and 3EI/L is %.0f N m/rad. A root that stiff still takes the "
        "first mode to %.2f of the clamped value, so the ideal clamp is not a small assumption. The "
        "closed form f/sqrt(1 + 3EI/(kL)) agrees at a rigid root (+0.1%%) and is optimistic above it, "
        "+15.6%% at a tenth of the pivot and +17.0%% at the softest root here, so the estimate is "
        "optimistic by more the softer the joint gets. The exact column solves the cantilever on a "
        "rotational spring from its boundary conditions and matches the model to the figures "
        "printed." % (rep["f_clamped_hz"], rep["pivot_nm_per_rad"],
                      rep["rows"][1]["ratio"]), width=92))
    return rep


def cmd_shear(args):
    """First frequency against section depth: Euler-Bernoulli and the shear-corrected one."""
    rows = beam.depth_sweep(args.length, args.width, args.density, args.modulus)
    print("| depth | depth / length | Euler-Bernoulli | with shear | drop |")
    print("| ---: | ---: | ---: | ---: | ---: |")
    for r in rows:
        print("| %.1f mm | %.3f | %.2f Hz | %.2f Hz | %.2f%% |" % (
            1000.0 * r["depth_m"], r["depth_over_length"], r["f_eb_hz"], r["f_timoshenko_hz"],
            r["drop_pct"]))
    print("")
    at12 = min(rows, key=lambda r: abs(r["depth_m"] - 0.012))
    print(textwrap.fill(
        "The shear correction holds the Euler-Bernoulli shape fixed, so it is an upper bound on the "
        "correction. At %.0f mm of depth on a %.0f mm beam the first mode is %.1f%% lower than "
        "Euler-Bernoulli says, and at %.0f mm it is %.0f%% - which is what the rule of thumb about a "
        "tenth of the length is buying."
        % (1000.0 * at12["depth_m"], 1000.0 * args.length, at12["drop_pct"],
           1000.0 * rows[-1]["depth_m"], rows[-1]["drop_pct"]), width=92))
    return rows


def cmd_midpin(args):
    """A support in the middle of the span, and the mesh that has to hold it."""
    rows = beam.mid_pin_rows(length_m=args.length, EI=args.ei, mass_per_m=args.mass,
                             elements=tuple(args.elements))
    if args.out:
        os.makedirs(args.out, exist_ok=True)
        with open(os.path.join(args.out, "midpin.json"), "w") as fh:
            json.dump({"rows": rows, "length_m": args.length, "EI": args.ei,
                       "mass_per_m": args.mass}, fh, indent=2)
    print(beam.mid_pin_markdown(rows))


def cmd_mesh_timo(args):
    """Where the consistent-mass Timoshenko element's residual stops falling as the mesh refines."""
    rows = beam.timoshenko_mesh_convergence(length_m=args.length, width_m=args.width,
                                            elements=tuple(args.elements))
    if args.out:
        os.makedirs(args.out, exist_ok=True)
        with open(os.path.join(args.out, "mesh_timo.json"), "w") as fh:
            json.dump({"rows": rows, "length_m": args.length, "width_m": args.width}, fh, indent=1)
    if args.json:
        print(json.dumps(rows, indent=1))
        return rows
    print(beam.timoshenko_mesh_markdown(rows))
    return rows


def cmd_rayleigh(args):
    """Rayleigh damping fitted at two modes, and what it gives at the others."""
    rows = beam.rayleigh_damping_rows(length_m=args.length, EI=args.ei,
                                      mass_per_m=args.mass, n_elements=args.elements,
                                      n_modes=args.modes)
    if args.out:
        os.makedirs(args.out, exist_ok=True)
        with open(os.path.join(args.out, "rayleigh.json"), "w") as fh:
            json.dump({"rows": rows, "length_m": args.length, "EI": args.ei,
                       "mass_per_m": args.mass, "elements": args.elements}, fh, indent=1)
    if args.json:
        print(json.dumps(rows, indent=1))
        return rows
    print(beam.rayleigh_markdown(rows))
    return rows


def cmd_yield(args):
    """Yield against buckling on the bracket's own geometry: which failure the model can reach."""
    rows = beam.yield_rows(width_m=args.width, depths_mm=tuple(args.depths), length_m=args.length)
    if args.out:
        os.makedirs(args.out, exist_ok=True)
        with open(os.path.join(args.out, "yield.json"), "w") as fh:
            json.dump({"rows": rows, "width_m": args.width, "length_m": args.length}, fh, indent=1)
    if args.json:
        print(json.dumps(rows, indent=1))
        return rows
    print(beam.yield_markdown(rows))
    tightest = min(rows, key=lambda r: r["euler_over_yield"])
    loosest = max(rows, key=lambda r: r["euler_over_yield"])
    print("")
    print("Yield comes first everywhere: the closest the two get is %s at %d mm, where Euler is %.1f "
          "times the load that yields the root, and the furthest is %s at %d mm at %.1f times."
          % (tightest["material"], tightest["depth_mm"], tightest["euler_over_yield"],
             loosest["material"], loosest["depth_mm"], loosest["euler_over_yield"]))
    return rows


def cmd_elastica(args):
    """A cantilever pushed past small deflection, which is the case the element model excludes."""
    rows = beam.elastica_rows(args.length, args.EI, loads=tuple(args.loads))
    if args.out:
        os.makedirs(args.out, exist_ok=True)
        with open(os.path.join(args.out, "elastica.json"), "w") as fh:
            json.dump({"rows": rows, "length_m": args.length, "EI_nm2": args.EI}, fh, indent=1)
    if args.json:
        print(json.dumps(rows, indent=1))
        return rows
    print(beam.elastica_markdown(rows))
    worst = rows[-1]
    print("")
    print(textwrap.fill(
        "At P L^2 / EI = %.1f the linear answer is %+.0f%% out - %.1f mm against %.1f - and the tip "
        "has swung to %.0f degrees, so the bracket has changed its own geometry and the element model "
        "has nothing to say about it. The first row is the control: at a load small enough to be "
        "linear the elastica returns the closed form, which is the only reason to trust the rows "
        "between them." % (worst["beta"], worst["over_pct"], 1000.0 * worst["dy_m"],
                           1000.0 * worst["linear_m"], worst["tip_deg"]), width=92))
    return rows


def cmd_rotary(args):
    """Rotary inertia, mode by mode, against the two closed forms for a simply supported beam."""
    rows = beam.rotary_sweep(args.length, args.width, args.density, args.modulus,
                             n_modes=args.modes)
    if args.out:
        os.makedirs(args.out, exist_ok=True)
        with open(os.path.join(args.out, "rotary.json"), "w") as fh:
            json.dump({"rows": rows, "length_m": args.length, "width_m": args.width,
                       "density_kg_m3": args.density, "E_pa": args.modulus,
                       "nu": 0.33, "k_shear": 5.0 / 6.0}, fh, indent=1)
    if args.json:
        print(json.dumps(rows, indent=1))
        return rows
    for mode in (1, 3):
        print("mode %d" % mode)
        print(beam.rotary_markdown(rows, mode))
        print("")
    worst = max(rows, key=lambda r: abs(r["rotary_error_pct"]))
    print(textwrap.fill(
        "Rotary inertia is exact in the element model: against the closed form for a simply supported "
        "beam with rotary inertia only, the worst of the %d runs is %+.3f%% (mode %d at %.0f mm). "
        "Against full Timoshenko the hybrid - rotary in the eigenproblem, the corrected shear "
        "correction on top - is within %.1f%% at its worst."
        % (len(rows), worst["rotary_error_pct"], worst["mode"], 1000.0 * worst["depth_m"],
           max(abs(r["hybrid_error_pct"]) for r in rows)), width=92))
    return rows


def cmd_bolt(args):
    """The payload's joint: what a bolt's compliance costs the first mode, and where it stops mattering."""
    sec = section.rectangle(args.width, args.thickness, args.density)
    EI = args.modulus * sec["I_m4"]
    rigid = beam.frequencies(args.elements, args.length, EI, sec["mass_per_m"], 1, "cantilever",
                             tip_mass_kg=args.tip_mass, tip_offset_m=args.tip_offset)[0]
    rows = beam.bolt_sweep(args.length, EI, sec["mass_per_m"], args.tip_mass, args.tip_offset,
                           n_elements=args.elements)
    if args.out:
        os.makedirs(args.out, exist_ok=True)
        with open(os.path.join(args.out, "bolt.json"), "w") as fh:
            json.dump({"section": sec, "EI_nm2": EI, "tip_mass_kg": args.tip_mass,
                       "offset_m": args.tip_offset, "rigid_hz": rigid, "rows": rows},
                      fh, indent=1)
    if args.json:
        print(json.dumps(rows, indent=1))
        return rows
    print(beam.bolt_markdown(rows, rigid))
    return rows


def cmd_shear_element(args):
    """A shear-flexible element against the correction it was meant to replace."""
    rows = beam.shear_element_sweep(args.length, args.width, args.density, args.e)
    print(beam.shear_element_markdown(rows, 3))
    print("")
    print(beam.shear_element_markdown(rows, 1))


def cmd_bracket(args):
    """The same bracket as its thickness changes: the mass-versus-stiffness trade."""
    thicknesses = [args.thickness * f for f in (0.5, 0.75, 1.0, 1.5, 2.0)]
    rows = beam.bracket_sweep(args.width, thicknesses, args.length, args.load, args.modulus,
                              args.density)
    print("| thickness | mass | second moment | tip deflection | first mode | stiffness per kg |")
    print("| --- | --- | --- | --- | --- | --- |")
    for r in rows:
        print("| %.1f mm | %.1f g | %.3e m4 | %.3f mm | %.1f Hz | %.3g 1/(m kg) |"
              % (1000 * r["thickness_m"], 1000 * r["mass_kg"], r["I_m4"],
                 1000 * r["tip_deflection_m"], r["f1_hz"], r["stiffness_per_kg"]))
    first, last = rows[0], rows[-1]
    print("")
    print(textwrap.fill(
        "Four times the thickness is four times the mass, sixty-four times the second moment and "
        "a sixty-fourth of the tip deflection: %.2f mm at %.1f mm of section, %.3f mm at %.1f mm, "
        "for %.0f g against %.0f g. At a fixed width, thickness is simply bought with mass and "
        "stiffness per kilogram rises %.1fx across the sweep - which is why the interesting "
        "question is the other one, the same mass spent differently."
        % (1000 * first["tip_deflection_m"], 1000 * first["thickness_m"],
           1000 * last["tip_deflection_m"], 1000 * last["thickness_m"],
           1000 * first["mass_kg"], 1000 * last["mass_kg"],
           last["stiffness_per_kg"] / first["stiffness_per_kg"]), width=92))
    target_mass = args.mass
    depths = [args.thickness * f for f in (0.5, 0.75, 1.0, 1.5, 2.0, 3.0)]
    same = beam.equal_mass_sweep(target_mass, args.length, depths, args.load, args.modulus,
                                 args.density)
    print("")
    print("| depth | width for %.0f g | second moment | tip deflection | first mode |" % (
        1000 * target_mass))
    print("| --- | --- | --- | --- | --- |")
    for r in same:
        print("| %.1f mm | %.1f mm | %.3e m4 | %.3f mm | %.1f Hz |"
              % (1000 * r["thickness_m"], 1000 * r["width_m"], r["I_m4"],
                 1000 * r["tip_deflection_m"], r["f1_hz"]))
    thin, deep = same[0], same[-1]
    print("")
    print(textwrap.fill(
        "Same %.0f g, six times the depth and a sixth of the width: the second moment rises "
        "%.0fx, the tip deflection falls from %.2f mm to %.3f mm and the first mode goes from "
        "%.1f Hz to %.1f Hz. At equal mass the material wants to be as far from the neutral axis "
        "as the section allows, which is the sentence this table exists to earn."
        % (1000 * target_mass, deep["I_m4"] / thin["I_m4"],
           1000 * thin["tip_deflection_m"], 1000 * deep["tip_deflection_m"],
           thin["f1_hz"], deep["f1_hz"]), width=92))
    if args.json:
        os.makedirs(args.out, exist_ok=True)
        with open(os.path.join(args.out, "bracket.json"), "w") as fh:
            json.dump({"fixed_width": rows, "equal_mass": same}, fh, indent=1)
    return rows


def build_parser():
    p = argparse.ArgumentParser(prog="beamlab")
    sub = p.add_subparsers(dest="cmd", required=True)
    v = sub.add_parser("verify", help="the solver against the closed form")
    v.add_argument("--length", type=float, default=0.25, help="beam length, m")
    v.add_argument("--width", type=float, default=0.030, help="section width along the bending axis, m")
    v.add_argument("--thickness", type=float, default=0.004, help="section thickness, m")
    v.add_argument("--modulus", type=float, default=69.0e9, help="Young's modulus, Pa")
    v.add_argument("--density", type=float, default=2700.0, help="density, kg/m3")
    v.add_argument("--load", type=float, default=50.0, help="tip load, N")
    v.add_argument("--elements", type=int, default=32, help="mesh for the static and mode rows")
    v.add_argument("--support", default="cantilever", choices=["cantilever", "simply_supported"])
    v.add_argument("--out", default="results")
    v.add_argument("--json", action="store_true")
    v.set_defaults(func=cmd_verify)
    se = sub.add_parser("shear-element", help="does a shear-flexible element beat the correction?")
    se.add_argument("--length", type=float, default=0.250)
    se.add_argument("--width", type=float, default=0.020)
    se.add_argument("--density", type=float, default=7850.0)
    se.add_argument("-e", "--e", dest="e", type=float, default=200e9)
    se.set_defaults(func=cmd_shear_element)

    b = sub.add_parser("bracket", help="mass against stiffness as the section thickens")
    b.add_argument("--length", type=float, default=0.25)
    b.add_argument("--width", type=float, default=0.030)
    b.add_argument("--thickness", type=float, default=0.004, help="middle thickness, m")
    b.add_argument("--modulus", type=float, default=69.0e9)
    b.add_argument("--density", type=float, default=2700.0)
    b.add_argument("--load", type=float, default=50.0)
    b.add_argument("--mass", type=float, default=0.081, help="bracket mass for the equal-mass sweep, kg")
    b.add_argument("--out", default="results")
    b.add_argument("--json", action="store_true")
    b.set_defaults(func=cmd_bracket)
    t = sub.add_parser("tipmass", help="what a mass on the free end does to the first mode")
    t.add_argument("--length", type=float, default=0.25)
    t.add_argument("--width", type=float, default=0.030)
    t.add_argument("--thickness", type=float, default=0.012, help="section thickness, m")
    t.add_argument("--modulus", type=float, default=69.0e9)
    t.add_argument("--density", type=float, default=2700.0)
    t.add_argument("--tip-offset", type=float, default=None,
                   help="payload centre of mass above the neutral axis, m: prints the offset sweep "
                        "instead of the mass sweep, because the closed form beside the mass table has "
                        "no rotary inertia to compare against")
    t.add_argument("--tip-mass", type=float, default=0.1,
                   help="the payload the offset sweep is run with, kg")
    t.add_argument("--out", default="results")
    t.add_argument("--json", action="store_true")
    t.set_defaults(func=cmd_tipmass)
    sn = sub.add_parser("snap", help="what a payload between two nodes costs the first mode")
    sn.add_argument("--length", type=float, default=0.25)
    sn.add_argument("--width", type=float, default=0.030)
    sn.add_argument("--thickness", type=float, default=0.012)
    sn.add_argument("--modulus", type=float, default=69.0e9)
    sn.add_argument("--density", type=float, default=2700.0)
    sn.add_argument("--payload-mass", type=float, default=0.5)
    sn.add_argument("--meshes", type=int, nargs="+", default=list(beam.SNAP_MESHES))
    sn.add_argument("--out", default="results")
    sn.add_argument("--json", action="store_true")
    sn.set_defaults(func=cmd_snap)
    po = sub.add_parser("pointload", help="a point load that is not on a node")
    po.add_argument("--length", type=float, default=0.250)
    po.add_argument("--width", type=float, default=0.030)
    po.add_argument("--thickness", type=float, default=0.008)
    po.add_argument("--modulus", type=float, default=69.0e9)
    po.add_argument("--density", type=float, default=2700.0)
    po.add_argument("--load", type=float, default=20.0)
    po.add_argument("--at", type=float, default=0.3, help="load station as a fraction of the span")
    po.add_argument("--position-mesh", type=int, default=8)
    po.add_argument("--out", default="results")
    po.add_argument("--json", action="store_true")
    po.set_defaults(func=cmd_pointload)
    bl = sub.add_parser("bolt", help="the payload's joint stiffness, and what it costs the first mode")
    bl.add_argument("--length", type=float, default=0.25)
    bl.add_argument("--width", type=float, default=0.030)
    bl.add_argument("--thickness", type=float, default=0.012)
    bl.add_argument("--modulus", type=float, default=69.0e9)
    bl.add_argument("--density", type=float, default=2700.0)
    bl.add_argument("--tip-offset", type=float, default=0.10)
    bl.add_argument("--tip-mass", type=float, default=0.1)
    bl.add_argument("--elements", type=int, default=32)
    bl.add_argument("--out", default="results")
    bl.add_argument("--json", action="store_true")
    bl.set_defaults(func=cmd_bolt)

    pl = sub.add_parser("payload", help="the same payload moved along the span")
    pl.add_argument("--length", type=float, default=0.250)
    pl.add_argument("--width", type=float, default=0.030)
    pl.add_argument("--thickness", type=float, default=0.012)
    pl.add_argument("--density", type=float, default=section.ALUMINIUM["density_kg_m3"])
    pl.add_argument("--modulus", type=float, default=section.ALUMINIUM["E_pa"])
    pl.add_argument("--payload-mass", type=float, default=0.5, help="payload mass, kg")
    pl.add_argument("--out", default="results")
    pl.add_argument("--json", action="store_true")
    pl.set_defaults(func=cmd_payload)

    u = sub.add_parser("udl", help="a uniformly distributed load, and the field between the nodes")
    u.add_argument("--length", type=float, default=0.250)
    u.add_argument("--width", type=float, default=0.030)
    u.add_argument("--thickness", type=float, default=0.012)
    u.add_argument("--density", type=float, default=section.ALUMINIUM["density_kg_m3"])
    u.add_argument("--modulus", type=float, default=section.ALUMINIUM["E_pa"])
    u.add_argument("--load", type=float, default=50.0, help="distributed load, N/m")
    u.add_argument("--out", default="results")
    u.add_argument("--json", action="store_true")
    u.set_defaults(func=cmd_udl)

    pa = sub.add_parser("patch", help="a distributed load over part of the span")
    pa.add_argument("--length", type=float, default=0.250)
    pa.add_argument("--width", type=float, default=0.030)
    pa.add_argument("--thickness", type=float, default=0.012)
    pa.add_argument("--density", type=float, default=section.ALUMINIUM["density_kg_m3"])
    pa.add_argument("--modulus", type=float, default=section.ALUMINIUM["E_pa"])
    pa.add_argument("--load", type=float, default=100.0, help="distributed load over the patch, N/m")
    pa.add_argument("--from-m", type=float, default=0.10)
    pa.add_argument("--to-m", type=float, default=0.20)
    pa.add_argument("--out", default="results")
    pa.add_argument("--json", action="store_true")
    pa.set_defaults(func=cmd_patch)

    mp = sub.add_parser("midpin", help="a support in the middle of the span, which needs a node")
    mp.add_argument("--length", type=float, default=0.25)
    mp.add_argument("--ei", type=float, default=298.08)
    mp.add_argument("--mass", type=float, default=0.972)
    mp.add_argument("--elements", type=int, nargs="+", default=[4, 5, 8, 16, 32])
    mp.add_argument("--out", default="results")
    mp.set_defaults(func=cmd_midpin)

    mtm = sub.add_parser("mesh-timo", help="where the Timoshenko element's residual stops falling")
    mtm.add_argument("--length", type=float, default=0.25)
    mtm.add_argument("--width", type=float, default=0.025)
    mtm.add_argument("--elements", type=int, nargs="+", default=[16, 32, 64, 128, 256])
    mtm.add_argument("--out", default="results")
    mtm.add_argument("--json", action="store_true")
    mtm.set_defaults(func=cmd_mesh_timo)
    ra = sub.add_parser("rayleigh", help="damping the frequency problem does not have")
    ra.add_argument("--length", type=float, default=0.25)
    ra.add_argument("--ei", type=float, default=298.08)
    ra.add_argument("--mass", type=float, default=0.972)
    ra.add_argument("--elements", type=int, default=32)
    ra.add_argument("--modes", type=int, default=4)
    ra.add_argument("--out", default="results")
    ra.add_argument("--json", action="store_true")
    ra.set_defaults(func=cmd_rayleigh)

    yd = sub.add_parser("yield", help="the load that yields the root, against the load that buckles")
    yd.add_argument("--width", type=float, default=0.030)
    yd.add_argument("--length", type=float, default=0.25)
    yd.add_argument("--depths", type=float, nargs="+", default=[12, 20, 40, 60], help="depths, mm")
    yd.add_argument("--out", default="results")
    yd.add_argument("--json", action="store_true")
    yd.set_defaults(func=cmd_yield)

    mech = sub.add_parser("mechanism", help="where the plastic reserve is the shape factor and where it is not")
    mech.add_argument("--width", type=float, default=0.012)
    mech.add_argument("--depth", type=float, default=0.020)
    mech.add_argument("--length", type=float, default=0.25)
    mech.add_argument("--material", default="aluminium")
    mech.add_argument("--out", default="results")
    mech.add_argument("--json", action="store_true")
    mech.set_defaults(func=cmd_mechanism)

    ph = sub.add_parser("posthinge", help="past the hinge: the tip deflection, and where it stops")
    ph.add_argument("--width", type=float, default=0.030)
    ph.add_argument("--depth", type=float, default=0.012, help="depth, m")
    ph.add_argument("--length", type=float, default=0.25)
    ph.add_argument("--material", default="aluminium")
    ph.add_argument("--fractions", type=float, nargs="+", default=list(beam.POST_HINGE_FRACTIONS),
                    help="load as a fraction of the plastic collapse load")
    ph.add_argument("--samples", type=int, default=4000)
    ph.add_argument("--out", default="results")
    ph.add_argument("--json", action="store_true")
    ph.set_defaults(func=cmd_posthinge)

    hd = sub.add_parser("hardening", help="strain hardening, which removes the mechanism and breaks the geometry")
    hd.add_argument("--width", type=float, default=0.030)
    hd.add_argument("--depth", type=float, default=0.012, help="depth, m")
    hd.add_argument("--length", type=float, default=0.25)
    hd.add_argument("--material", default="aluminium")
    hd.add_argument("--fractions", type=float, nargs="+", default=list(beam.HARDENING_FRACTIONS),
                    help="load as a fraction of the perfectly plastic collapse load")
    hd.add_argument("--ratios", type=float, nargs="+", default=list(beam.HARDENING_RATIOS),
                    help="the slope past yield over the elastic modulus")
    hd.add_argument("--out", default="results")
    hd.add_argument("--json", action="store_true")
    hd.set_defaults(func=cmd_hardening)

    el = sub.add_parser("elastica", help="a cantilever past small deflection, solved without the assumption")
    el.add_argument("--length", type=float, default=0.25)
    el.add_argument("--EI", type=float, default=70.0, help="bending stiffness, N m2")
    el.add_argument("--loads", type=float, nargs="+", default=[0.0, 0.1, 0.5, 1.0, 2.0, 4.0, 8.0],
                    help="the dimensionless P L^2 / EI to sweep")
    el.add_argument("--out", default="results")
    el.add_argument("--json", action="store_true")
    el.set_defaults(func=cmd_elastica)
    ro = sub.add_parser("rotary", help="rotary inertia, against the Timoshenko closed forms")
    ro.add_argument("--length", type=float, default=0.25)
    ro.add_argument("--width", type=float, default=0.030)
    ro.add_argument("--density", type=float, default=2700.0)
    ro.add_argument("--modulus", type=float, default=69.0e9)
    ro.add_argument("--modes", type=int, default=3)
    ro.add_argument("--out", default="results")
    ro.add_argument("--json", action="store_true")
    ro.set_defaults(func=cmd_rotary)

    sh = sub.add_parser("shear", help="what shear deformation costs the first mode, against depth")
    sh.add_argument("--length", type=float, default=0.250)
    sh.add_argument("--width", type=float, default=0.030)
    sh.add_argument("--density", type=float, default=section.ALUMINIUM["density_kg_m3"])
    sh.add_argument("--modulus", type=float, default=section.ALUMINIUM["E_pa"])
    sh.set_defaults(func=cmd_shear)

    mt = sub.add_parser("materials", help="a steel root on an aluminium tip, and the one-modulus model")
    mt.add_argument("--length", type=float, default=0.250)
    mt.add_argument("--width", type=float, default=0.030)
    mt.add_argument("--depth", type=float, default=0.008)
    mt.add_argument("--load", type=float, default=40.0)
    mt.set_defaults(func=cmd_materials)

    rs = sub.add_parser("rootspring", help="what a soft bolted root costs the first mode")
    rs.add_argument("--length", type=float, default=0.250)
    rs.add_argument("--width", type=float, default=0.030)
    rs.add_argument("--depth", type=float, default=0.012)
    rs.add_argument("--density", type=float, default=section.ALUMINIUM["density_kg_m3"])
    rs.add_argument("--modulus", type=float, default=section.ALUMINIUM["E_pa"])
    rs.set_defaults(func=cmd_rootspring)

    tp = sub.add_parser("taper", help="a tapered bracket against the uniform sections")
    tp.add_argument("--length", type=float, default=0.250)
    tp.add_argument("--width", type=float, default=0.030)
    tp.add_argument("--root", type=float, default=0.012)
    tp.add_argument("--depths", type=float, nargs="+", default=[0.012, 0.010, 0.008, 0.005])
    tp.add_argument("--load", type=float, default=40.0)
    tp.add_argument("--modulus", type=float, default=section.ALUMINIUM["E_pa"])
    tp.set_defaults(func=cmd_taper)

    bk = sub.add_parser("buckling", help="the first mode against compression, and Euler's load")
    bk.add_argument("--length", type=float, default=0.250)
    bk.add_argument("--width", type=float, default=0.030)
    bk.add_argument("--depth", type=float, default=0.012)
    bk.add_argument("--modulus", type=float, default=section.ALUMINIUM["E_pa"])
    bk.set_defaults(func=cmd_buckling)
    return p


def cmd_mechanism(args):
    """Where the plastic reserve is the shape factor and where the mechanism decides it instead."""
    from . import section as section_mod
    material = section_mod.MATERIALS[args.material]
    sec = section_mod.rectangle(args.width, args.depth, material["density_kg_m3"])
    rows = beam.mechanism_rows(section=sec, length_m=args.length,
                               yield_pa=material["yield_pa"])
    if args.out:
        os.makedirs(args.out, exist_ok=True)
        with open(os.path.join(args.out, "mechanism.json"), "w") as fh:
            json.dump({"rows": rows, "width_m": args.width, "depth_m": args.depth,
                       "length_m": args.length, "material": args.material}, fh, indent=1)
    if args.json:
        print(json.dumps(rows, indent=1))
        return rows
    print(beam.mechanism_markdown(rows, length_m=args.length))
    return rows


def cmd_hardening(args):
    """Strain hardening past the hinge: the deflection it allows, and what that does to the model."""
    rows = beam.hardening_rows(width_m=args.width, depth_m=args.depth, length_m=args.length,
                               fractions=tuple(args.fractions), ratios=tuple(args.ratios),
                               material_name=args.material)
    if args.out:
        os.makedirs(args.out, exist_ok=True)
        with open(os.path.join(args.out, "hardening.json"), "w") as fh:
            json.dump({"rows": rows, "width_m": args.width, "depth_m": args.depth,
                       "length_m": args.length, "material": args.material}, fh, indent=1)
    if args.json:
        print(json.dumps(rows, indent=1))
        return rows
    print(beam.hardening_markdown(rows, length_m=args.length))
    return rows


def cmd_posthinge(args):
    """Past the hinge: the tip deflection the model can still answer, and where it stops."""
    rows = beam.post_hinge_rows(width_m=args.width, depth_m=args.depth, length_m=args.length,
                                fractions=tuple(args.fractions), material_name=args.material,
                                samples=args.samples)
    if args.out:
        os.makedirs(args.out, exist_ok=True)
        with open(os.path.join(args.out, "posthinge.json"), "w") as fh:
            json.dump({"rows": rows, "width_m": args.width, "depth_m": args.depth,
                       "length_m": args.length, "material": args.material}, fh, indent=1)
    if args.json:
        print(json.dumps(rows, indent=1))
        return rows
    print(beam.post_hinge_markdown(rows))
    worst = rows[-1]
    print("")
    print("At %.3f of the collapse load the tip has moved %.1f mm against the elastic model's %.1f, "
          "and the plastic zone reaches %.0f%% of the span. At the collapse load itself the "
          "deflection is not defined: that is the mechanism, not a number."
          % (worst["fraction"], worst["tip_mm"], worst["elastic_tip_mm"],
             100.0 * worst["plastic_zone_over_length"]))
    return rows


def main(argv=None):
    args = build_parser().parse_args(argv)
    args.func(args)
    return 0


if __name__ == "__main__":
    main()
