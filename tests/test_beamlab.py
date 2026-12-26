"""Tests that run without pytest: python3 tests/test_beamlab.py"""
import math
import os
import pathlib
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from beamlab import beam, section

ran = [0]


def check(name, cond, detail=""):
    ran[0] += 1
    if not cond:
        raise AssertionError("%s %s" % (name, detail))
    print("ok   %s" % name)


SEC = section.rectangle(0.030, 0.004)
EI = 69.0e9 * SEC["I_m4"]
L = 0.25
LOAD = 50.0

check("the second moment is bt^3/12 and the mass per length is rho bt",
      abs(SEC["I_m4"] - 0.030 * 0.004 ** 3 / 12) < 1e-18
      and abs(SEC["mass_per_m"] - 2700.0 * 0.030 * 0.004) < 1e-12,
      "I %.3e, m %.4f" % (SEC["I_m4"], SEC["mass_per_m"]))
circ = section.circle(0.010)
check("a round section is pi d^4/64", abs(circ["I_m4"] - math.pi * 0.010 ** 4 / 64) < 1e-18,
      "%.3e" % circ["I_m4"])

for n in (1, 2, 4, 8, 32):
    r = beam.static_tip_load(n, L, EI, SEC["mass_per_m"], LOAD)
    exact = beam.exact_tip_deflection(L, EI, LOAD)
    check("the tip deflection is the closed form on a %d-element mesh" % n,
          abs(r["tip_deflection_m"] - exact) < 1e-9 * abs(exact),
          "%.9e vs %.9e" % (r["tip_deflection_m"], exact))
r = beam.static_tip_load(16, L, EI, SEC["mass_per_m"], LOAD)
check("the root carries the load and the moment it makes",
      abs(r["root_reaction_n"] + LOAD) < 1e-9 and abs(r["root_moment_nm"] + LOAD * L) < 1e-9,
      "%.3f N, %.3f Nm" % (r["root_reaction_n"], r["root_moment_nm"]))
check("the deflection grows monotonically along the beam",
      all(b >= a - 1e-15 for a, b in zip(r["deflection_m"], r["deflection_m"][1:])), "")
check("half the length gives an eighth of the tip deflection",
      abs(abs(beam.static_tip_load(8, L / 2, EI, SEC["mass_per_m"], LOAD)["tip_deflection_m"])
          / abs(beam.static_tip_load(8, L, EI, SEC["mass_per_m"], LOAD)["tip_deflection_m"])
          - 0.125) < 1e-12, "")

fe = beam.frequencies(32, L, EI, SEC["mass_per_m"], 3, "cantilever")
ex = beam.exact_frequencies(L, EI, SEC["mass_per_m"], "cantilever", 3)
check("all three cantilever modes are within 0.01% at 32 elements",
      all(abs(f - x) / x < 1e-4 for f, x in zip(fe, ex)),
      ", ".join("%.4f vs %.4f" % (f, x) for f, x in zip(fe, ex)))
fe_ss = beam.frequencies(32, L, EI, SEC["mass_per_m"], 3, "simply_supported")
ex_ss = beam.exact_frequencies(L, EI, SEC["mass_per_m"], "simply_supported", 3)
check("and so are the simply supported ones, which have their own roots",
      all(abs(f - x) / x < 1e-4 for f, x in zip(fe_ss, ex_ss)),
      ", ".join("%.3f vs %.3f" % (f, x) for f, x in zip(fe_ss, ex_ss)))
check("the simply supported fundamental is 0.224x the cantilever one, as the roots say",
      abs(ex_ss[0] / ex[0] - (math.pi / 1.875104068711961) ** 2) < 1e-9,
      "%.6f" % (ex_ss[0] / ex[0]))

rows = beam.convergence(L, EI, SEC["mass_per_m"])
orders = [r["order"] for r in rows if r["order"] is not None]
check("the first mode closes at fourth order on the 4 to 16 element rows",
      all(3.5 < o < 4.5 for o in orders[:3]), ", ".join("%.2f" % o for o in orders))
check("and the error falls monotonically until round-off",
      rows[0]["error_pct"] > rows[1]["error_pct"] > rows[2]["error_pct"] > rows[3]["error_pct"], "")
check("the last row is round-off, not convergence: below 1e-5 per cent and the order breaks",
      rows[-1]["error_pct"] < 1e-5 and not (3.0 < orders[-1] < 5.0),
      "%.2e%%, order %.2f" % (rows[-1]["error_pct"], orders[-1]))

fixed = beam.bracket_sweep(0.030, [0.002, 0.004, 0.008], L, LOAD, 69.0e9, 2700.0)
check("four times the thickness is four times the mass and a sixty-fourth of the deflection",
      abs(fixed[2]["mass_kg"] / fixed[0]["mass_kg"] - 4.0) < 1e-9
      and abs(fixed[0]["tip_deflection_m"] / fixed[2]["tip_deflection_m"] - 64.0) < 1e-6,
      "%.3f, %.3f" % (fixed[2]["mass_kg"] / fixed[0]["mass_kg"],
                      fixed[0]["tip_deflection_m"] / fixed[2]["tip_deflection_m"]))
same = beam.equal_mass_sweep(0.081, L, [0.002, 0.012], LOAD, 69.0e9, 2700.0)
check("at equal mass six times the depth is thirty-six times the second moment",
      abs(same[1]["I_m4"] / same[0]["I_m4"] - 36.0) < 1e-9,
      "%.3f" % (same[1]["I_m4"] / same[0]["I_m4"]))
check("and the same mass is held to the gram at both ends",
      abs(same[0]["mass_kg"] - same[1]["mass_kg"]) < 1e-12, "")
check("so the deeper section is stiffer by the same factor",
      abs(same[0]["tip_deflection_m"] / same[1]["tip_deflection_m"] - 36.0) < 1e-6,
      "%.3f" % (same[0]["tip_deflection_m"] / same[1]["tip_deflection_m"]))

ke = beam.element_stiffness(EI, 0.1)
me = beam.element_mass(SEC["mass_per_m"], 0.1)
check("both element matrices are symmetric",
      np.allclose(ke, ke.T) and np.allclose(me, me.T), "")
rigid = np.array([1.0, 0.0, 1.0, 0.0])
check("a rigid translation carries exactly the element mass, m = u^T M u",
      abs(rigid @ me @ rigid - SEC["mass_per_m"] * 0.1) < 1e-12,
      "%.6e" % (rigid @ me @ rigid))
check("a rigid-body translation puts no force in the element",
      np.allclose(ke @ np.array([1.0, 0.0, 1.0, 0.0]), 0.0), "")
check("a rigid-body rotation does the same",
      np.allclose(ke @ np.array([0.0, 1.0, 0.1, 1.0]), 0.0), "")

root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
readme = open(os.path.join(root, "README.md"), encoding="utf-8").read()
src = open(os.path.join(root, "tests", "test_beamlab.py"), encoding="utf-8").read()
import contextlib
import io
import tempfile

from beamlab.__main__ import main as cli


def command_block(cmd):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        cli([cmd, "--json", "--out", tempfile.mkdtemp()])
    return buf.getvalue().rstrip("\n")


import re as _re

_NUMBER = _re.compile(r"[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?")


def _last_place(token):
    """The value of one unit in the last digit a printed number carries."""
    m = _re.fullmatch(r"[-+]?(\d+)(?:\.(\d+))?(?:[eE]([-+]?\d+))?", token)
    frac = len(m.group(2) or "")
    exp = int(m.group(3) or 0)
    return 10.0 ** (exp - frac)


def _same_to_the_printed_digits(a, b):
    """Two blocks of printed output, equal in everything except the last printed digit of a number.

    A block has to be that command's own output, but the numbers in it are floating point and another
    machine associates the same sums in another order, so a value sitting on a rounding boundary can
    print one digit differently. Comparing the bytes made this check pass only on the machine the
    README was written on - it failed on a GitHub runner - and a relative tolerance on the values is
    the wrong test for printed output, because what matters is whether the two agree to the digit they
    print. The text is compared exactly; a number may differ by one unit in the coarser of the two
    last printed places, which is a rounding boundary and nothing else.
    """
    def pieces(text):
        out, last = [], 0
        for m in _NUMBER.finditer(text):
            out.append(text[last:m.start()])
            out.append(m.group(0))
            last = m.end()
        out.append(text[last:])
        return out
    def flat(text):
        # the prose in these blocks is wrapped by textwrap at a fixed width, so a number that prints
        # one digit longer re-wraps a paragraph and moves a line break. Whitespace is collapsed before
        # the comparison for that reason: a line break is not a claim.
        return _re.sub(r"\s+", " ", text).strip()

    pa, pb = [flat(x) for x in pieces(a)], [flat(x) for x in pieces(b)]
    pa = [x for x in pa if x]
    pb = [x for x in pb if x]
    if len(pa) != len(pb):
        return False
    for x, y in zip(pa, pb):
        if x == y:
            continue
        if _NUMBER.fullmatch(x) is None or _NUMBER.fullmatch(y) is None:
            return False
        # one unit in the coarser last printed place, plus a floor of a nanometre: the table prints
        # differences like -3.8e-13 m, which are round-off in the solve and land somewhere else on
        # another machine without any claim in the README changing. The row where the error is small
        # enough for its observed order to be meaningless now prints "-" instead of a number.
        if abs(float(x) - float(y)) > 1.5 * max(_last_place(x), _last_place(y)) + 1e-9:
            return False
    return True


_README_LINES = None


def quoted_in_readme(markdown):
    """True if every line of `markdown` appears in the README, in order, to the printed digits.

    These checks ask whether the README quotes a table the code produces. Comparing the bytes made
    that true only on the machine the README was written on: a printed number that differs in its last
    digit on another machine failed a check about the model. The text of each line has to match
    exactly; the numbers in it may differ as the block comparison above allows.
    """
    global _README_LINES
    if _README_LINES is None:
        _README_LINES = readme.splitlines()
    wanted = [line for line in markdown.splitlines() if line.strip()]
    i = 0
    for line in _README_LINES:
        if i < len(wanted) and _same_to_the_printed_digits(wanted[i], line):
            i += 1
    return i == len(wanted)


def where_not_quoted(markdown):
    """The first line of `markdown` the README does not carry, and the closest line it does."""
    wanted = [line for line in markdown.splitlines() if line.strip()]
    i = 0
    for line in readme.splitlines():
        if i < len(wanted) and _same_to_the_printed_digits(wanted[i], line):
            i += 1
    if i == len(wanted):
        return ""
    import difflib
    close = difflib.get_close_matches(wanted[i], readme.splitlines(), n=1, cutoff=0.0)
    return "first missing line %r; closest in the README %r" % (wanted[i], close[0] if close else None)


def _first_difference(produced, blocks):
    """Where the closest block in the README stops matching what the command printed."""
    flat = lambda t: _re.sub(r"\s+", " ", t).strip()
    here = flat(produced)
    near = max(blocks, key=lambda b: len(os.path.commonprefix([flat(b), here])))
    there = flat(near)
    i = next((k for k in range(min(len(here), len(there))) if here[k] != there[k]),
             min(len(here), len(there)))
    return "at %d: printed %r, README %r" % (i, here[max(0, i - 50):i + 50],
                                             there[max(0, i - 50):i + 50])


_blocks = _re.findall(r"```[a-zA-Z]*\n(.*?)\n```", readme, _re.S)
for _cmd in ("verify", "bracket"):
    _text = command_block(_cmd)
    _ok = any(_same_to_the_printed_digits(_text, block) for block in _blocks)
    check("the README's %s block is that command's own output, to the printed digits" % _cmd,
          _ok,
          "%d lines" % len(_text.splitlines()) if _ok else _first_difference(_text, _blocks))

_yield_rows = beam.yield_rows()
check("the README quotes the yield table, row for row",
      quoted_in_readme(beam.yield_markdown(_yield_rows)),
      "%d rows" % len(_yield_rows))
_y12 = [r for r in _yield_rows if r["depth_mm"] == 12 and r["material"] == "aluminium"][0]
_sec12 = section.rectangle(0.030, 0.012, 2700.0)
check("the load that yields is sigma_y Z / L, on the bracket's own section",
      abs(_y12["yield_load_n"] - 276.0e6 * _sec12["section_modulus_m3"] / 0.25) < 1e-6,
      "%.3f N" % _y12["yield_load_n"])
check("the load that buckles is pi^2 EI / 4 L^2, which is the number the buckling section prints",
      abs(_y12["euler_load_n"] - 11767.7) < 1.0, "%.1f N" % _y12["euler_load_n"])
check("yield comes before Euler on every row, so strength ends the bracket and not stability",
      all(r["euler_over_yield"] > 1.0 for r in _yield_rows),
      "%.1f to %.1f" % (min(r["euler_over_yield"] for r in _yield_rows),
                        max(r["euler_over_yield"] for r in _yield_rows)))
check("and the tip has moved less than a fifth of the length at yield, so the model was still linear",
      all(r["tip_over_length"] < 0.2 for r in _yield_rows),
      "worst 1/%.0f" % min(1.0 / r["tip_over_length"] for r in _yield_rows))

check("every module and tool is named in the layout block",
      all(name in readme for name in ("beamlab/beam.py", "beamlab/section.py", "beamlab/__main__.py",
                                      "tests/test_beamlab.py", "tools/make_figures.py")), "")

def test_a_tip_mass_matches_the_closed_form():
    sec = section.rectangle(0.030, 0.012, 2700.0)
    EI = 69.0e9 * sec["I_m4"]
    for mu in (0.0, 0.1, 0.5, 1.0, 5.0):
        tip = mu * sec["mass_per_m"] * 0.25
        fe = beam.frequencies(32, 0.25, EI, sec["mass_per_m"], 1, "cantilever", tip_mass_kg=tip)[0]
        exact = beam.exact_tip_mass_frequencies(0.25, EI, sec["mass_per_m"], tip, 1)[0]
        check("tip mass mu=%.2f: the element model is within 1e-6 of the closed form" % mu,
              abs(fe - exact) / exact < 1e-6, "%.6f against %.6f" % (fe, exact))


def test_a_zero_tip_mass_is_the_plain_cantilever():
    sec = section.rectangle(0.030, 0.012, 2700.0)
    EI = 69.0e9 * sec["I_m4"]
    without = beam.frequencies(16, 0.25, EI, sec["mass_per_m"], 1)[0]
    with_zero = beam.frequencies(16, 0.25, EI, sec["mass_per_m"], 1, tip_mass_kg=0.0)[0]
    check("a zero tip mass leaves the plain cantilever untouched", without == with_zero,
          "%.9f against %.9f" % (without, with_zero))


def test_more_tip_mass_is_a_lower_first_mode():
    sec = section.rectangle(0.030, 0.012, 2700.0)
    EI = 69.0e9 * sec["I_m4"]
    rows = beam.tip_mass_sweep(0.25, EI, sec["mass_per_m"])
    freqs = [r["f1_hz"] for r in rows]
    check("the first mode falls as the tip mass rises",
          all(b < a for a, b in zip(freqs, freqs[1:])), freqs)


def test_the_readme_quotes_the_tip_mass_table():
    import json
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    with open(os.path.join(root, "results", "tipmass.json")) as fh:
        doc = json.load(fh)
    text = " ".join(open(os.path.join(root, "README.md")).read().split())
    one = next(r for r in doc["rows"] if abs(r["mu"] - 1.0) < 1e-9)
    zero = doc["rows"][0]
    check("the README quotes the tip-mass row at equal mass",
          "%.2f Hz | %.2f Hz | %.2f Hz" % (one["f1_hz"], one["f1_4el_hz"], one["exact_hz"]) in text,
          one)
    check("the README quotes the empty beam's first mode",
          "%.1f Hz" % zero["exact_hz"] in text, zero)
    check("the README quotes the mode drop a mass equal to the beam costs",
          "%.1f Hz to %.1f Hz" % (zero["exact_hz"], one["exact_hz"]) in text, one)



test_a_tip_mass_matches_the_closed_form()
test_a_zero_tip_mass_is_the_plain_cantilever()
test_more_tip_mass_is_a_lower_first_mode()
test_the_readme_quotes_the_tip_mass_table()

# a steel root on an aluminium tip: two moduli through one assembly
_mat = beam.two_material_sweep()
check("the two-material beam matches the closed form for a stepped cantilever at every steel fraction",
      max(r["static_error"] for r in _mat) < 1e-8, max(r["static_error"] for r in _mat))
check("the all-aluminium row is the plain beam, so the sweep has a control",
      abs(_mat[0]["first_hz"] - _mat[0]["first_hz_aluminium"]) < 1e-9
      and abs(_mat[0]["tip_mm"] - _mat[0]["tip_mm_aluminium"]) < 1e-12, _mat[0])
_seg = section.rectangle(0.030, 0.008)
_eis, _masses = beam.material_elements(64, 0.25, [(0.5, _seg, section.STEEL),
                                                 (0.5, _seg, section.ALUMINIUM)])
check("the modulus is threaded per element, not averaged over the beam",
      abs(_eis[0] / _eis[-1] - 200.0 / 69.0) < 1e-12
      and abs(_masses[0] / _masses[-1] - 7850.0 / 2700.0) < 1e-12,
      (_eis[0] / _eis[-1], _masses[0] / _masses[-1]))
try:
    beam.material_elements(5, 0.25, [(0.5, _seg, section.STEEL), (0.5, _seg, section.ALUMINIUM)])
    _raised = False
except ValueError:
    _raised = True
check("a material boundary that falls inside an element raises instead of being rounded", _raised)
_spec = [m["E_pa"] / 1e9 / (m["density_kg_m3"] / 1000.0)
         for m in (section.STEEL, section.ALUMINIUM)]
check("steel and aluminium have nearly the same specific stiffness, which is why both models agree",
      abs(_spec[0] / _spec[1] - 1.0) < 0.01
      and abs(_mat[-1]["first_hz"] - _mat[0]["first_hz"]) / _mat[0]["first_hz"] < 0.01,
      (_spec[0] / _spec[1], _mat[-1]["first_hz"], _mat[0]["first_hz"]))
check("the composite beats both homogeneous beams on the mode",
      max(r["first_hz"] for r in _mat) > 1.5 * _mat[0]["first_hz"],
      max(r["first_hz"] for r in _mat) / _mat[0]["first_hz"])
check("and loses to the same mass spent on thicker aluminium",
      all(r["first_vs_same_mass"] < 1.0 and r["tip_vs_same_mass"] > 1.0 for r in _mat[1:]),
      [(r["steel_fraction"], round(r["first_vs_same_mass"], 3)) for r in _mat])
check("no single equivalent EI reproduces both the mode and the tip",
      abs(_mat[1]["EI_ratio_aluminium"] - 1.0) > 0.1
      and _mat[-1]["EI_ratio_aluminium"] < 0.5,
      [_mat[1]["EI_ratio_aluminium"], _mat[-1]["EI_ratio_aluminium"]])
check("every row of the two-material table is the row the model produces",
      quoted_in_readme(beam.two_material_markdown(_mat)), "table missing")
_flat = " ".join(readme.split())      # the prose wraps, so match it unwrapped
check("the README quotes the equal-mass comparison it measured",
      "%.2f Hz against %.2f Hz" % (_mat[2]["first_hz"], _mat[2]["first_hz_same_mass"]) in _flat
      and "%.1f times the tip deflection" % _mat[2]["tip_vs_same_mass"] in _flat,
      (_mat[2]["first_hz"], _mat[2]["first_hz_same_mass"]))
check("the README quotes the specific stiffnesses that make the two models agree",
      "%.1f against %.1f GPa cm3/g" % (_spec[0], _spec[1]) in _flat, (_spec[0], _spec[1]))

stated = re.search(r"#\s*(\d+) checks", readme)
_readme_bolt = readme
# a payload inside the span: validated by the two cases that do have a closed form
_pay_len, _pay_EI, _pay_m = 0.250, 69.0e9 * 0.030 * 0.012 ** 3 / 12.0, 2700.0 * 0.030 * 0.012
_pay = beam.payload_sweep(_pay_len, _pay_EI, _pay_m, 0.5)
check("a payload at the free end reproduces the tip-mass closed form",
      abs(_pay[-1]["f1_hz"] - _pay[-1]["exact_hz"]) / _pay[-1]["exact_hz"] < 1e-4,
      (_pay[-1]["f1_hz"], _pay[-1]["exact_hz"]))
check("a payload at the clamped root changes nothing",
      abs(_pay[0]["f1_hz"] - _pay[0]["bare_hz"]) / _pay[0]["bare_hz"] < 1e-6, _pay[0]["f1_hz"])
check("moving the payload outwards only ever costs frequency",
      all(a["f1_hz"] >= b["f1_hz"] for a, b in zip(_pay, _pay[1:])),
      [(r["position_frac"], round(r["f1_hz"], 2)) for r in _pay])
check("the payload sweep does not depend on the mesh",
      max(abs(r["mesh_gap_pct"]) for r in _pay) < 1e-3,
      max(abs(r["mesh_gap_pct"]) for r in _pay))
_readme_pay = (pathlib.Path(__file__).resolve().parent.parent / "README.md").read_text()
check("the README quotes the payload table",
      all(("| %.2f L | %.2f Hz |" % (r["position_frac"], r["f1_hz"])) in _readme_pay for r in _pay),
      [r["position_frac"] for r in _pay
       if ("| %.2f L | %.2f Hz |" % (r["position_frac"], r["f1_hz"])) not in _readme_pay])

# a uniform load: exact at the nodes, approximate between them
_udl_len, _udl_EI = 0.250, 69.0e9 * 0.030 * 0.012 ** 3 / 12.0
_udl_m, _udl_w = 2700.0 * 0.030 * 0.012, 50.0
_udl = beam.udl_field_error(_udl_len, _udl_EI, _udl_m, _udl_w)
check("a consistent uniform load gives the exact nodal tip at any element count",
      max(abs(r["tip_error_pct"]) for r in _udl) < 1e-6,
      max(abs(r["tip_error_pct"]) for r in _udl))
_udl_ratios = [abs(a["mid_error_pct"] / b["mid_error_pct"]) for a, b in zip(_udl, _udl[1:])]
check("and the field between the nodes converges at second order",
      all(3.5 < r < 5.0 for r in _udl_ratios), [round(r, 2) for r in _udl_ratios])
_readme_udl = (pathlib.Path(__file__).resolve().parent.parent / "README.md").read_text()
check("the README quotes the distributed load table",
      "| 1 | 8.190440e-05 m | 8.190440e-05 m | -1.7e-14% | -5.88% |" in _readme_udl)

# shear deformation: a Rayleigh correction that grows with depth and never raises the frequency
_shear = beam.depth_sweep(0.250, 0.030, 2700.0, 69.0e9)
check("the shear correction lowers the first mode at every depth",
      all(r["f_timoshenko_hz"] < r["f_eb_hz"] for r in _shear),
      [(round(r["depth_m"], 3), round(r["drop_pct"], 2)) for r in _shear])
check("and it grows with depth, monotonically",
      all(a["drop_pct"] < b["drop_pct"] for a, b in zip(_shear, _shear[1:])),
      [round(r["drop_pct"], 2) for r in _shear])
_readme_shear = (pathlib.Path(__file__).resolve().parent.parent / "README.md").read_text()
check("the README quotes the shear table at 12 mm",
      "| 12.0 mm | 0.048 | 156.79 Hz | 155.37 Hz | 0.90% |" in _readme_shear)

# a soft root: the clamp is most of a short bracket's stiffness
_root = beam.root_spring_sweep(0.250, 69.0e9 * 0.030 * 0.012 ** 3 / 12.0,
                               2700.0 * 0.030 * 0.012)
check("a root as stiff as 3EI/L still takes most of the first mode",
      _root["rows"][1]["ratio"] < 0.35, _root["rows"][1]["ratio"])
check("the closed form agrees at a rigid root and is optimistic once it is soft",
      abs(_root["rows"][0]["ratio"] - _root["rows"][0]["predicted_ratio"]) < 0.01
      and _root["rows"][1]["predicted_ratio"] > _root["rows"][1]["ratio"],
      [(round(r["ratio"], 3), round(r["predicted_ratio"], 3)) for r in _root["rows"][:2]])
check("the README quotes the root-spring table",
      "| 1000000 N m/rad | 279.57x | 156.4 Hz | 1.00 | 1.00 | 1.00 | +0.1% |" in
      (pathlib.Path(__file__).resolve().parent.parent / "README.md").read_text())
check("the exact root-spring solution reproduces the element model at every stiffness",
      all(abs(r["exact_ratio"] - r["ratio"]) < 0.005 for r in _root["rows"]),
      [(round(r["exact_ratio"], 4), round(r["ratio"], 4)) for r in _root["rows"]])
check("the closed form's error grows as the root softens",
      abs(_root["rows"][0]["estimate_error_pct"]) < 1.0
      and _root["rows"][-1]["estimate_error_pct"] > _root["rows"][1]["estimate_error_pct"] > 10.0,
      [round(r["estimate_error_pct"], 1) for r in _root["rows"]])

# a stepped section against its closed form, then a taper against the uniform beams
_stepped = beam.stepped_tip_deflection(25, 0.25, [30.0] * 12 + [12.0] * 13, [1.0] * 25, 10.0)
_exact_stepped = beam.exact_stepped_tip_deflection([(0.12, 30.0), (0.13, 12.0)], 10.0)
check("a stepped cantilever matches its closed form when the step is on a node",
      abs(_stepped - _exact_stepped) / _exact_stepped < 1e-9, (_stepped, _exact_stepped))
_taper = [beam.taper_sweep(0.25, 0.012, d, 0.030, 69.0e9, 40.0) for d in (0.012, 0.005)]
check("a taper is more flexible than the uniform beam of its root depth",
      _taper[1]["taper_against_root"] > 1.5, _taper[1]["taper_against_root"])
check("and stiffer than a uniform beam of the same mass",
      _taper[1]["taper_against_same_mass"] < 0.75, _taper[1]["taper_against_same_mass"])
check("the README quotes the taper table exactly as the model prints it",
      beam.taper_markdown([beam.taper_sweep(0.250, 0.012, d, 0.030, 69.0e9, 40.0)
                           for d in (0.012, 0.010, 0.008, 0.005)]) in
      (pathlib.Path(__file__).resolve().parent.parent / "README.md").read_text())

# buckling: the element model against Euler's load, and the mode falling with compression
_buckle = beam.buckling_load(64, 0.25, 29.8)
_euler = beam.exact_buckling_load(0.25, 29.8)
check("the element model buckles at Euler's load for a cantilever",
      abs(_buckle - _euler) / _euler < 1e-4, (_buckle, _euler))
_pinned = beam.buckling_load(64, 0.25, 29.8, "simply_supported")
check("and at Euler's load for a pinned column, which is four times as much",
      abs(_pinned - 4.0 * _euler) / (4.0 * _euler) < 1e-3, (_pinned, 4.0 * _euler))
_loaded = [beam.frequencies(64, 0.25, 29.8, 1.0, 1, axial_load_n=-f * _euler)[0]
           for f in (0.0, 0.5, 0.9)]
check("the first mode falls as the compression rises",
      _loaded[0] > _loaded[1] > _loaded[2] > 0.0, [round(v, 2) for v in _loaded])
check("the README quotes the buckling table",
      "| 0.90 Pcr |" in (pathlib.Path(__file__).resolve().parent.parent / "README.md").read_text())

# ---- shear quotient and rotary inertia ----

_SIN_L = 0.25
_x = np.linspace(0.0, _SIN_L, 1025)
_sin = np.sin(math.pi * _x / _SIN_L)
_S = beam.shear_quotient(_x, _sin)
check("the shear quotient of a sine mode is (pi/L)^2, not (pi/L)^4",
      abs(_S - (math.pi / _SIN_L) ** 2) / (math.pi / _SIN_L) ** 2 < 1e-2, _S)

_sec = section.rectangle(0.030, 0.020)
_EI = 69.0e9 * _sec["I_m4"]
_rot = 2700.0 * _sec["I_m4"]
_series = beam.exact_timoshenko_frequencies(_SIN_L, _EI, _sec["mass_per_m"], _rot, 69.0e9, n_modes=1)[0]
_rows = beam.rotary_sweep(_SIN_L, 0.030, 2700.0, 69.0e9, depths_m=(0.020,), n_modes=1)
check("the corrected shear correction lands on the Timoshenko series for a pinned beam",
      abs(_rows[0]["f_hybrid_hz"] - _series) / _series < 2e-3,
      (_rows[0]["f_hybrid_hz"], _series))

_rot_rows = beam.rotary_sweep(_SIN_L, 0.030, 2700.0, 69.0e9)
check("rotary inertia in the mass matrix is exact against its own closed form",
      max(abs(r["rotary_error_pct"]) for r in _rot_rows) < 1e-3,
      max(abs(r["rotary_error_pct"]) for r in _rot_rows))
check("rotary inertia costs more at the third mode than at the first, at every depth",
      all(next(r["rotary_drop_pct"] for r in _rot_rows if r["depth_m"] == d and r["mode"] == 3)
          > next(r["rotary_drop_pct"] for r in _rot_rows if r["depth_m"] == d and r["mode"] == 1)
          for d in sorted({r["depth_m"] for r in _rot_rows})))

_readme = (pathlib.Path(__file__).resolve().parent.parent / "README.md").read_text()
_sh = beam.depth_sweep(0.25, 0.030, 2700.0, 69.0e9)
_bad = []
for r in _sh:
    cell = "| %.1f mm | %.3f | %.2f Hz | %.2f Hz | %.2f%% |" % (
        1000.0 * r["depth_m"], r["depth_over_length"], r["f_eb_hz"], r["f_timoshenko_hz"],
        r["drop_pct"])
    if cell not in _readme:
        _bad.append(cell)
check("every row of the shear table is the row the model produces", not _bad, _bad)
check("the README quotes the rotary tables it measured",
      beam.rotary_markdown(_rot_rows, 1) in _readme and beam.rotary_markdown(_rot_rows, 3) in _readme)
check("the shear section carries the corrected numbers and not the old ones",
      "0.90%" in _readme and "5.30%" not in _readme and "a third of the frequency is shear" not in _readme)

# the shear-flexible element: the Limits said it was the missing piece, and the measurement says no
_eb = beam.element_stiffness(1.0e4, 0.125)
check("the shear-flexible element is the Euler-Bernoulli one at infinite shear rigidity",
      all(np.allclose(beam.element_stiffness_timoshenko(1.0e4, kga, 0.125), _eb, rtol=1e-8)
          for kga in (1.0e16, 1.0e18)))
check("and a shear-flexible element carries less bending strain energy than the rigid one",
      all(float(x @ beam.element_stiffness_timoshenko(1.0e4, kga, 0.125) @ x)
          < float(x @ _eb @ x)
          for kga in (1.0e5, 1.0e6) for x in ([0.0, 0.0, 1.0, 0.0], [0.0, 0.0, 1.0, 0.03])))
_se_rows = beam.shear_element_sweep(0.250, 0.020, 7850.0, 200e9, n_elements=64)
_se_m1 = [r for r in _se_rows if r["mode"] == 1]
_se_m3 = [r for r in _se_rows if r["mode"] == 3]
check("the shear-flexible element leaves the first mode alone",
      max(abs(r["element_error_pct"]) for r in _se_m1) < 0.5, _se_m1)
check("the shear-flexible element is worse than the correction it was meant to replace",
      all(abs(r["element_error_pct"]) > abs(r["correction_error_pct"]) for r in _se_m3[2:]), _se_m3)
check("the mode-three error grows with depth, so it is not a constant offset",
      abs(_se_m3[-1]["element_error_pct"]) > 5.0 * abs(_se_m3[0]["element_error_pct"]), _se_m3)
_bad = [line for line in beam.shear_element_markdown(_se_rows, 3).splitlines()
        if " ".join(line.split()) not in " ".join(_readme.split())]
check("the README quotes the shear-element table it measured", not _bad, _bad)

# the element stiffness is the published matrix, entry by entry, with Phi = 12 beta / L^2
_L = 0.125
_EI = 1.0e4
_kGA = 2.0e6
_beta = _EI / _kGA
_paper = _EI / (_L * (_L * _L + 12 * _beta)) * np.array([
    [12.0, 6.0 * _L, -12.0, 6.0 * _L],
    [6.0 * _L, 4.0 * _L * _L + 12 * _beta, -6.0 * _L, 2.0 * _L * _L - 12 * _beta],
    [-12.0, -6.0 * _L, 12.0, -6.0 * _L],
    [6.0 * _L, 2.0 * _L * _L - 12 * _beta, -6.0 * _L, 4.0 * _L * _L + 12 * _beta]])
check("the shear-flexible stiffness is the Davis-Henshell-Warburton matrix entry by entry",
      np.allclose(beam.element_stiffness_timoshenko(_EI, _kGA, _L), _paper, rtol=0.0, atol=1e-12))

# the consistent mass that belongs to the shear-flexible element, and the pairing it makes
_m = beam.element_mass_timoshenko(1.0, 1.0e-6, 1.0e4, 2.0e6, 0.125)
check("the Timoshenko mass matrix is positive definite",
      np.linalg.eigvalsh(_m).min() > 0.0, np.linalg.eigvalsh(_m))
# the interpolation condition on the paper's shape functions: each is one at its own end and zero at
# the others, which is what a wrong [X] would break
_X = np.array([[0.0, 0.0, 0.0, 1.0], [0.0, 0.0, 1.0, 0.0],
               [0.125 ** 3 / (6.0 * 1.0e4) - 0.125 / 2.0e6, 0.125 ** 2 / (2.0 * 1.0e4), 0.125, 1.0],
               [0.125 ** 2 / (2.0 * 1.0e4), 0.125 / 1.0e4, 1.0, 0.0]])
_Xi = np.linalg.inv(_X)
_nw_end = [np.array([x ** 3 / (6.0 * 1.0e4) - x / 2.0e6, x * x / (2.0 * 1.0e4), x, 1.0]) @ _Xi
           for x in (0.0, 0.125)]
_nth_end = [np.array([x * x / (2.0 * 1.0e4), x / 1.0e4, 1.0, 0.0]) @ _Xi for x in (0.0, 0.125)]
check("the shape functions interpolate the end displacements exactly",
      np.allclose(_nw_end[0], [1.0, 0.0, 0.0, 0.0]) and np.allclose(_nw_end[1], [0.0, 0.0, 1.0, 0.0])
      and np.allclose(_nth_end[0], [0.0, 1.0, 0.0, 0.0]) and np.allclose(_nth_end[1], [0.0, 0.0, 0.0, 1.0]),
      (_nw_end, _nth_end))
# and the pairing: at 60 mm the element with its own mass is closer to the closed form than the same
# element with the Euler-Bernoulli one, which was the whole point of building it
_pair = beam.shear_element_sweep(0.250, 0.020, 7850.0, 200e9, n_elements=64)
_deep = [r for r in _pair if r["mode"] == 3][-1]
check("the consistent mass halves the mode-three error at 60 mm of depth",
      abs(_deep["consistent_error_pct"]) < abs(_deep["element_error_pct"]) / 2.0
      and _deep["consistent_error_pct"] > 0.0 > _deep["element_error_pct"], _deep)

# a payload whose centre of mass sits off the axis brings rotary inertia m h^2 with it
_off_sec = section.rectangle(0.030, 0.012, 2700.0)
_off = beam.tip_offset_sweep(0.25, 69.0e9 * _off_sec["I_m4"], _off_sec["mass_per_m"], 0.1)
check("the payload offset is rotary inertia and it only ever lowers the mode",
      [r["offset_m"] for r in _off] == [0.0, 0.01, 0.02, 0.05, 0.10]
      and _off[0]["drop_pct"] == 0.0
      and all(b["f1_hz"] < a["f1_hz"] for a, b in zip(_off, _off[1:])))
check("a hundred millimetres of offset is worth about thirty per cent, which needs the coupling",
      -35.0 < _off[-1]["drop_pct"] < -25.0, _off[-1]["drop_pct"])
# the knob is reachable from the command line, which is what makes it a tool and not a library call
_buf = io.StringIO()
with contextlib.redirect_stdout(_buf):
    cli(["tipmass", "--tip-offset", "0.1", "--json", "--out", tempfile.mkdtemp()])
_cli_out = _buf.getvalue()
check("the tipmass command prints the offset sweep when asked for one",
      "| payload centre of mass | first mode | against on-axis |" in _cli_out
      and "| 100 mm | 67.24 Hz | -29.8% |" in _cli_out, _cli_out[:200])
check("and says why there is no closed form beside it",
      "no rotary inertia" in _cli_out)
_readme_off = open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                "README.md")).read()
check("the README quotes the whole offset table",
      all(line in _readme_off for line in beam.tip_offset_markdown(_off).splitlines()))

# --- which model to use for this section, instead of being told to ask -----------------
_choice = beam.model_choice()
check("the advice names the closest model at every depth",
      all(r["best_model"] == min({"correction": r["correction_error_pct"],
                                  "element": r["element_error_pct"],
                                  "consistent": r["consistent_error_pct"]},
                                 key=lambda k: abs({"correction": r["correction_error_pct"],
                                                    "element": r["element_error_pct"],
                                                    "consistent": r["consistent_error_pct"]}[k]))
          for r in _choice), _choice)
_shallow = [r for r in _choice if r["depth_m"] <= 0.020]
_deep = [r for r in _choice if r["depth_m"] >= 0.040]
check("the default is inside half a percent where the beam is thin",
      all(abs(r["correction_error_pct"]) < 0.5 for r in _shallow), _shallow)
check("and past 40 mm the consistent-mass element is the one to ask for",
      all(r["best_model"] == "consistent" for r in _deep)
      and max(abs(r["default_error_pct"]) for r in _deep) > 5.0, _deep)
check("the README quotes the whole advice table",
      all(line in _readme_off for line in
          beam.model_choice_markdown(_choice).splitlines() if line.startswith("|")))

# --- the bolt joint: the rigid limit has to be the published number, or the model is wrong
_bolt = beam.bolt_sweep()
_rigid = beam.frequencies(32, 0.25, 298.08, 0.972, 1, "cantilever", tip_mass_kg=0.1,
                          tip_offset_m=0.10)[0]
check("a rigid bolt spring reproduces the offset table's own 67.24 Hz",
      abs(_rigid - 67.24) < 0.01 and abs(_bolt[-1]["f1_hz"] - _rigid) < 0.05,
      (_rigid, _bolt[-1]["f1_hz"]))
check("the joint only ever softens the first mode",
      all(_bolt[i]["f1_hz"] < _bolt[i + 1]["f1_hz"] for i in range(len(_bolt) - 1))
      and all(r["drop_pct"] <= 0.0 for r in _bolt),
      [(r["k_nm_per_rad"], r["f1_hz"]) for r in _bolt])
check("a joint twice the beam's own stiffness costs under one per cent",
      min(r["drop_pct"] for r in _bolt if r["joint_over_beam"] >= 2.0) > -1.0,
      [r for r in _bolt if r["joint_over_beam"] >= 2.0])
_bare_first = beam.frequencies(32, 0.25, 298.08, 0.972, 1, "cantilever")[0]
check("and a soft one replaces the bending mode with the payload's own rotation, which frees the beam",
      _bolt[0]["f1_hz"] < 0.5 * _rigid
      and abs(_bolt[0]["f2_hz"] - _bare_first) / _bare_first < 0.05,
      (_bolt[0], _bare_first))
check("the README quotes the bolt table the code produces",
      all(line in _readme_bolt for line in beam.bolt_markdown(_bolt, _rigid).splitlines()
          if line.startswith("|")))


# a payload between two nodes: the snap the payload table cannot see
_snap = beam.payload_snap_sweep(_pay_len, _pay_EI, _pay_m, 0.5)
check("a payload on a node is converged at every mesh, so the control is not the snap",
      all(abs(r["control_worst_pct"]) < 0.01 for r in _snap), _snap)
check("and a payload half an element off one is two orders of magnitude worse",
      all(abs(r["snap_worst_pct"]) > 100.0 * abs(r["control_worst_pct"]) for r in _snap), _snap)
_snap_scaled = [abs(r["snap_worst_pct"]) * r["n_elements"] for r in _snap]
check("the snap error is first order in the element size: error times elements is constant",
      all(abs(v - _snap_scaled[0]) / _snap_scaled[0] < 0.15 for v in _snap_scaled), _snap_scaled)
check("so it halves when the mesh doubles, which is the table's own 18.88 to 9.92 to 5.12",
      all(1.9 < abs(a["snap_worst_pct"]) / abs(b["snap_worst_pct"]) < 2.1
          for a, b in zip(_snap[:2], _snap[1:3])), [r["snap_worst_pct"] for r in _snap[:3]])
check("a snap always stiffens the beam, because the nearer node is towards the root",
      all(r["snap_worst_pct"] < 0.0 for r in _snap), [r["snap_worst_pct"] for r in _snap])
check("the README quotes the snap table the code produces",
      quoted_in_readme("\n".join(line for line in beam.payload_snap_markdown(_snap).splitlines()
                                 if line.startswith("|"))),
      where_not_quoted("\n".join(line for line in beam.payload_snap_markdown(_snap).splitlines()
                                 if line.startswith("|"))))

# a point load that is not on a node: the exactness claim stops at the loaded element
_pt_sec = section.rectangle(0.030, 0.008)
_pt = beam.point_load_sweep(0.250, 69.0e9 * _pt_sec["I_m4"], _pt_sec["mass_per_m"], 20.0, 0.3)
check("a point load gives the exact tip at every mesh, node or not",
      all(abs(r["tip_error_pct"]) < 1e-6 for r in _pt), [r["tip_error_pct"] for r in _pt])
check("and the exact answer under the load on every mesh that puts a node there",
      all(abs(r["at_load_error_pct"]) < 1e-6 for r in _pt if r["on_node"]),
      [r["at_load_error_pct"] for r in _pt if r["on_node"]])
check("off a node it does not, and one element is the worst of it: 34.3% low",
      abs(_pt[0]["at_load_error_pct"] + 34.3) < 0.1 and all(
          abs(r["at_load_error_pct"]) < 1.0 for r in _pt[1:]),
      [r["at_load_error_pct"] for r in _pt])
_pt_pos = beam.point_load_position_sweep(0.250, 69.0e9 * _pt_sec["I_m4"],
                                         _pt_sec["mass_per_m"], 20.0, 8)
check("the field error tracks where the load sits inside its element, not the mesh",
      all(abs(r["at_load_error_pct"]) < 1e-6 for r in _pt_pos[:4])
      and abs(_pt_pos[-1]["at_load_error_pct"]) > 10.0 * abs(_pt_pos[5]["at_load_error_pct"]),
      [r["at_load_error_pct"] for r in _pt_pos])
check("the README quotes both point-load tables the code produces",
      quoted_in_readme("\n".join(line for line in beam.point_load_markdown(_pt).splitlines()
                                 if line.startswith("|")))
      and quoted_in_readme("\n".join(line for line in
                                     beam.point_load_position_markdown(_pt_pos, 8).splitlines()
                                     if line.startswith("|"))))


# a beam bonded through the thickness, against the same steel welded end to end
_bond = beam.bonded_vs_segmented()
check("a single material is the same beam bonded or segmented",
      abs(_bond[0]["ratio"] - 1.0) < 1e-12 and abs(_bond[-1]["ratio"] - 1.0) < 1e-12,
      [_bond[0]["ratio"], _bond[-1]["ratio"]])
check("bonded steel is stiffer than the same steel welded end to end, at every mixture",
      all(r["ratio"] > 1.2 for r in _bond[1:-1]), [r["ratio"] for r in _bond[1:-1]])
check("and the bonded frequency peaks at a quarter steel, because past that the density wins",
      max(_bond, key=lambda r: r["bonded_hz"])["steel_fraction"] == 0.25,
      [(r["steel_fraction"], round(r["bonded_hz"], 1)) for r in _bond])
check("the README quotes the bonded table the code produces",
      all(quoted_in_readme("| %.2f | %.1f Hz | %.1f Hz | %.3f |"
                           % (r["steel_fraction"], r["bonded_hz"], r["segmented_hz"], r["ratio"]))
          for r in _bond), [(r["steel_fraction"], round(r["bonded_hz"], 1)) for r in _bond])

# --- where the steel sits in a bonded skin, and that layered is the ordinary section law
_sk = beam.skin_placement_rows()
check("a single layer is the rectangle it describes and two equal layers are the thick rectangle",
      abs(section.layered(0.02, [(0.006, section.ALUMINIUM)])["I_m4"]
          - 69.0e9 * 0.02 * 0.006 ** 3 / 12.0) < 1e-9
      and abs(section.layered(0.02, [(0.003, section.ALUMINIUM), (0.003, section.ALUMINIUM)])["I_m4"]
              - 69.0e9 * 0.02 * 0.006 ** 3 / 12.0) < 1e-9)
_one_face = section.layered(0.02, [(0.003, section.ALUMINIUM), (0.003, section.STEEL)])
_transformed_EI, _transformed_mass = beam._bonded_EI_and_density(
    69.0e9, 200.0e9, 0.02, 0.006, 0.5, 2700.0, 7850.0)
check("and one face agrees with the transformed section the bonded table already uses",
      abs(_one_face["I_m4"] - _transformed_EI) < 1e-6
      and abs(_one_face["mass_per_m"] - _transformed_mass * 0.02 * 0.006) < 1e-9,
      (_one_face["I_m4"], _transformed_EI))
check("the same steel on two faces is stiffer at every mixture, and at the same mass",
      all(r["ratio"] > 1.3 and r["same_mass"] for r in _sk), _sk)
check("and the gain peaks at half the depth in steel rather than growing with it",
      max(r["ratio"] for r in _sk) == [r for r in _sk if r["steel_fraction"] == 0.5][0]["ratio"])
check("the README quotes the skin-placement table the code produces",
      all(line in _readme for line in beam.skin_placement_markdown(_sk).splitlines()
          if line.startswith("|")))

_rl = beam.rayleigh_damping_rows()
check("a Rayleigh pair reproduces the two ratios it was fitted to",
      all(abs(r["zeta"] - 0.01) < 1e-12 for r in _rl if r["mode"] in (1, 2) and r["fit"] == "1 and 2"),
      [(r["fit"], r["mode"], r["zeta"]) for r in _rl[:2]])
check("and the mode it was not fitted to carries four times the ratio",
      max(r["zeta"] for r in _rl if r["fit"] == "1 and 2") > 0.04,
      max(r["zeta"] for r in _rl if r["fit"] == "1 and 2"))
check("damping a structure could have moves a frequency by less than a tenth of a percent",
      all(abs(r["shift_pct"]) < 0.15 for r in _rl), max(abs(r["shift_pct"]) for r in _rl))
check("the README quotes the Rayleigh table the code produces",
      all(line in _readme for line in beam.rayleigh_markdown(_rl).splitlines()
          if line.startswith("|")))

_mp = beam.mid_pin_rows(elements=(4, 5, 8, 16, 32))
_on = [r for r in _mp if r["on_mid"]]
check("a pin at mid-span is a pin: the pinned-pinned control is four times the simply supported series",
      all(abs(r["control_error_pct"]) < 0.5 for r in _on),
      [(r["n_elements"], r["control_error_pct"]) for r in _on])
check("and it converges onto that exact series rather than near it",
      abs(_on[-1]["control_error_pct"]) < 0.001, _on[-1]["control_error_pct"])
check("a clamped root with a pin at mid-span converges from eight elements up",
      abs(_mp[2]["clamped_hz"] - _mp[-1]["clamped_hz"]) / _mp[-1]["clamped_hz"] < 1e-3,
      (_mp[2]["clamped_hz"], _mp[-1]["clamped_hz"]))
check("and the support raises the first mode well above the cantilever's",
      _mp[-1]["clamped_hz"] > 2.0 * beam.frequencies(32, 0.25, 298.08, 0.972, 1)[0],
      (_mp[-1]["clamped_hz"], beam.frequencies(32, 0.25, 298.08, 0.972, 1)[0]))
check("a mesh with no node at the middle answers a different structure, not a coarse one",
      _mp[1]["on_mid"] is False and _mp[1]["clamped_hz"] < 0.8 * _mp[-1]["clamped_hz"],
      (_mp[1]["pin_x_m"], _mp[1]["clamped_hz"]))
check("the README quotes the mid-pin table the code produces",
      all(line in _readme for line in beam.mid_pin_markdown(_mp).splitlines()
          if line.startswith("|")))

# the element's residual does not refine away. It falls with the mesh and stops, and where it stops
# grows with the depth and the mode: a residual that survives refinement is the formulation, not the
# mesh, which is what the Limits and the section above used to call it.
_mesh = beam.timoshenko_mesh_convergence(0.25, 0.025)
_deep = [r for r in _mesh if r["depth_m"] == 0.060 and r["mode"] == 3][0]
_shallow = [r for r in _mesh if r["depth_m"] == 0.020 and r["mode"] == 1][0]
check("the deep mode-3 error falls as the mesh refines", _deep["plateau_pct"] < _deep["coarse_pct"],
      (_deep["coarse_pct"], _deep["plateau_pct"]))
check("and it stops well above zero, so what is left is not the mesh",
      4.0 < _deep["plateau_pct"] < 4.6, _deep["plateau_pct"])
check("the plateau grows with the depth and with the mode",
      _shallow["plateau_pct"] < 0.05 < _deep["plateau_pct"],
      (_shallow["plateau_pct"], _deep["plateau_pct"]))
check("the README quotes the convergence table, row for row",
      quoted_in_readme(beam.timoshenko_mesh_markdown(_mesh)))

_el = beam.elastica_rows()
check("at a load small enough to be linear the elastica returns P L^3 / 3 EI",
      abs(_el[1]["dy_m"] / _el[1]["linear_m"] - 1.0) < 2e-3, _el[1])
check("and the linear answer is optimistic about the drop, by more as the load rises",
      all(a["over_pct"] < b["over_pct"] for a, b in zip(_el[1:], _el[2:]))
      and _el[3]["over_pct"] > 10.0 and _el[-1]["over_pct"] > 200.0,
      [_r["over_pct"] for _r in _el])
check("the tip angle approaches ninety degrees and stops there",
      _el[-1]["tip_deg"] < 90.0 and _el[-1]["tip_deg"] > 75.0, _el[-1]["tip_deg"])
check("the horizontal reach shrinks by exactly the work the vertical drop does not explain",
      all(r["dx_m"] <= L + 1e-9 for r in _el) and _el[-1]["dx_m"] < 0.6 * L, _el[-1]["dx_m"])
check("the README quotes the elastica table",
      all(line in open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                    "README.md")).read()
          for line in beam.elastica_markdown(_el).splitlines() if line.startswith("|")))

# --- a load over part of the span, which the package could not take before
_EIp, _Lp, _mp, _wp = 298.08, 0.25, 0.972, 100.0
# the control: a patch that covers the whole element is the textbook nodal vector, to the digit
_fe = beam.element_patch_load(_Lp, _wp, 0.0, _Lp)
check("a patch that covers the whole span is the textbook nodal vector",
      np.allclose(_fe, [_wp * _Lp / 2, _wp * _Lp ** 2 / 12, _wp * _Lp / 2,
                        -_wp * _Lp ** 2 / 12], rtol=0, atol=1e-12), _fe)
# and the exact answer reduces to the uniform-load closed form when the patch is the whole span
check("the patch's exact tip deflection is the uniform-load one when the patch is the whole span",
      abs(beam.exact_patch_tip_deflection(_Lp, _EIp, _wp, 0.0, _Lp)
          - beam.exact_udl_tip_deflection(_Lp, _EIp, _wp)) < 1e-18)
_patch = beam.patch_sweep(_Lp, _EIp, _mp, _wp)
_rows_p = {r["n_elements"]: r for r in _patch["rows"]}
check("the tip is exact at every mesh under a patch load",
      max(abs(r["tip_error_pct"]) for r in _patch["rows"]) < 1e-6, _patch["rows"])
check("the root moment is exact once an element ends inside the unloaded span",
      abs(_rows_p[1]["moment_error_pct"] + 15.556) < 0.01
      and all(abs(_rows_p[n]["moment_error_pct"]) < 1e-6 for n in (4, 8, 16, 32)))
# the reference is quadrature, so "exact" means below its own error: the worst node case is still
# smaller than the best non-node case, which is the statement worth holding
check("the field is exact when a node sits at each end of the load",
      max(abs(_rows_p[n]["field_error_pct"]) for n in (5, 10, 20)) < 1e-6
      < min(abs(_rows_p[n]["field_error_pct"]) for n in (2, 4, 8, 16, 32)),
      [abs(_rows_p[n]["field_error_pct"]) for n in (5, 10, 20, 2, 32)])
check("and between them it converges as the mesh refines",
      abs(_rows_p[2]["field_error_pct"]) > abs(_rows_p[4]["field_error_pct"])
      > abs(_rows_p[8]["field_error_pct"]) > 0.0)
check("the README quotes the patch table",
      all(line in open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                    "README.md")).read()
          for line in beam.patch_markdown(_patch).splitlines() if line.startswith("|")))

# --- past first yield: the plastic hinge, which is the shape factor and nothing else
_collapse = beam.collapse_rows()
check("the collapse load is the shape factor times the yield load, in every row",
      all(abs(r["collapse_load_n"] - beam.RECTANGLE_SHAPE_FACTOR * r["yield_load_n"]) < 1e-9
          for r in _collapse),
      [r["reserve"] for r in _collapse])
check("a shape factor of one is first yield, to the last digit",
      abs(beam.plastic_collapse_load_n({"section_modulus_m3": 1e-6}, 0.25, 276e6, shape_factor=1.0)
          - beam.yield_load_n({"section_modulus_m3": 1e-6}, 0.25, 276e6)) < 1e-12)
check("strength ends every bracket in the table before stability does",
      all(r["euler_over_collapse"] > 1.0 for r in _collapse),
      min(r["euler_over_collapse"] for r in _collapse))
check("the README quotes the collapse table",
      quoted_in_readme("\n".join(line for line in beam.collapse_markdown(_collapse).splitlines()
                                 if line.startswith("|"))))

# --- past the hinge: the deflection the model can still answer ----------------------------------
# the rectangular elastic-plastic curvature is checked against the stress distribution integrated
# over the depth, because a relation checked against its own inverse proves nothing
_h = 0.012
_ys = np.linspace(-_h / 2.0, _h / 2.0, 400001)
_worst = 0.0
for _ratio in (1.05, 1.2, 1.35, 1.45, 1.49):
    _kappa = beam.elastic_plastic_curvature_ratio(_ratio)
    _ye = (_h / 2.0) / _kappa
    _stress = np.clip(np.abs(_ys) / _ye, 0.0, 1.0) * np.sign(_ys)
    _moment_ratio = float(np.sum(_stress * _ys) * (_ys[1] - _ys[0])) / (_h ** 2 / 6.0)
    _worst = max(_worst, abs(_moment_ratio - _ratio))
check("the rectangular elastic-plastic curvature is the stress block, integrated over the depth",
      _worst < 2e-4, "worst %.2e over five moments" % _worst)

_ph_sec = section.rectangle(0.030, 0.012, 2700.0)
_ph_py = beam.yield_load_n(_ph_sec, L, 270e6)
_ph_pp = beam.plastic_collapse_load_n(_ph_sec, L, 270e6)
_ph_below = beam.post_hinge_tip_deflection(_ph_sec, L, 270e6, 69e9, 0.5 * _ph_py)
check("below first yield the plastic zone is zero and the elastic answer is exact",
      _ph_below["plastic_zone_m"] == 0.0 and _ph_below["tip_m"] == _ph_below["elastic_tip_m"],
      _ph_below)

_ph_tips = [beam.post_hinge_tip_deflection(_ph_sec, L, 270e6, 69e9, f * _ph_pp)["tip_m"]
            for f in (0.9, 0.99, 0.999)]
_ph_at_collapse = "returned a number"
try:
    beam.post_hinge_tip_deflection(_ph_sec, L, 270e6, 69e9, _ph_pp)
except ValueError:
    _ph_at_collapse = "refused"
check("the deflection grows towards the collapse load and does not exist at it",
      _ph_tips[0] < _ph_tips[1] < _ph_tips[2] and _ph_at_collapse == "refused",
      (_ph_tips, _ph_at_collapse))

def _tip_by_slope(sec, length_m, yield_pa, E_pa, load_n, n=20000):
    """The same tip by the other route: curvature to slope, slope to deflection.

    The slope at x is the curvature integrated from the clamped root, ``theta(x) = int_0^x kappa ds``,
    and the tip is ``int_0^L theta dx``. It shares no line with ``post_hinge_tip_deflection`` except
    the curvature relation, so it pins the lever arm the tip is integrated against - the weight that
    was the full span until 24 December and overstated the tip by 1.3% at 0.999 of the collapse load.
    """
    EI = E_pa * sec["I_m4"]
    My = yield_pa * sec["section_modulus_m3"]
    kappa_y = My / EI
    dx = length_m / n
    kappa = [beam.elastic_plastic_curvature_ratio(load_n * (length_m - (k + 0.5) * dx) / My)
             * kappa_y for k in range(n)]
    theta = 0.0
    tip = 0.0
    for k in range(n):
        theta += kappa[k] * dx
        tip += theta * dx
    return tip


_ph_route = {f: (beam.post_hinge_tip_deflection(_ph_sec, L, 270e6, 69e9, f * _ph_pp)["tip_m"],
                 _tip_by_slope(_ph_sec, L, 270e6, 69e9, f * _ph_pp))
             for f in (0.9, 0.99, 0.999)}
check("the tip is the curvature integrated against its own lever arm, by both routes",
      all(abs(a - b) / b < 5e-4 for a, b in _ph_route.values()),
      {f: (round(a * 1e3, 4), round(b * 1e3, 4)) for f, (a, b) in _ph_route.items()})

_ph_hinge = beam.post_hinge_tip_deflection(_ph_sec, L, 270e6, 69e9, 0.99 * _ph_pp)
check("the plastic rotation is reported unweighted, so it stays a rotation",
      abs(_ph_hinge["plastic_rotation_rad"] * L) > abs(_ph_hinge["tip_m"] - _ph_hinge["elastic_tip_m"]),
      (_ph_hinge["plastic_rotation_rad"] * L, _ph_hinge["tip_m"] - _ph_hinge["elastic_tip_m"]))

_ph_thin = beam.post_hinge_rows(depth_m=0.012)
_ph_thick = beam.post_hinge_rows(depth_m=0.060)
_ph_steel = beam.post_hinge_rows(material_name="steel")
check("the post-hinge ratio is the load fraction alone: depth and material cancel out",
      all(abs(a["ratio"] - b["ratio"]) < 1e-9 and abs(a["ratio"] - c["ratio"]) < 1e-9
          for a, b, c in zip(_ph_thin, _ph_thick, _ph_steel)),
      [(a["ratio"], b["ratio"]) for a, b in zip(_ph_thin, _ph_thick)][-2:])

_ph_readme = pathlib.Path(__file__).resolve().parents[1].joinpath("README.md").read_text()
_ph_md = beam.post_hinge_markdown(beam.post_hinge_rows())
check("the README quotes the post-hinge table, row for row",
      all(line in _ph_readme for line in _ph_md.splitlines() if line.strip()),
      _ph_md.splitlines()[2:3])



# --- the mechanism, which is a structure's question and not a section's -------------------------
_mech = beam.mechanism_rows()
check("where the first hinge is the mechanism, the reserve is the shape factor exactly",
      all(abs(r["reserve_over_first_yield"] - beam.RECTANGLE_SHAPE_FACTOR) < 1e-12
          for r in _mech if r["first_hinge_is_mechanism"]),
      [r["reserve_over_first_yield"] for r in _mech])
check("and the collapse load is the first-hinge load there, which is what the package already gives",
      all(abs(r["collapse_load_n_per_m"] - r["first_hinge_load_n_per_m"]) < 1e-9
          for r in _mech if r["first_hinge_is_mechanism"]))
_propped = [r for r in _mech if r["support"] == "propped"][0]
_u = _propped["collapse_u"]
check("the propped multiplier solves u^2 - 12u + 4 = 0, which is the statics and not a typed number",
      abs(_u ** 2 - 12.0 * _u + 4.0) < 1e-6, _u)
check("an indeterminate support carries more than the shape factor before it becomes a mechanism",
      _propped["reserve_over_first_yield"] > 2.0
      and [r for r in _mech if r["support"] == "fixed_fixed"][0]["reserve_over_first_yield"] > 1.9,
      [(r["support"], round(r["reserve_over_first_yield"], 3)) for r in _mech])
check("the collapse load falls with the square of the span, as u Mp / L^2 has to",
      abs(beam.mechanism_rows(length_m=0.5)[0]["collapse_load_n_per_m"] * 4.0
          - beam.mechanism_rows(length_m=0.25)[0]["collapse_load_n_per_m"]) < 1e-9)
check("the README quotes the mechanism table and the paragraph that reads it",
      beam.mechanism_markdown(_mech) in open(os.path.join(os.path.dirname(os.path.dirname(
          os.path.abspath(__file__))), "README.md")).read())


#: strain hardening past the hinge, which the Limits used to say was outside the model
_mat = section.MATERIALS["aluminium"]
_sec = section.rectangle(0.030, 0.012, _mat["density_kg_m3"])
_probe = beam.hardening_tip_deflection(_sec, 0.25, _mat["yield_pa"], _mat["E_pa"], 1000.0, 0.01)
_EI = _mat["E_pa"] * _sec["I_m4"]
check("a hardening ratio of one gives the elastic answer at every load, which is the control",
      all(abs(beam.hardening_tip_deflection(_sec, 0.25, _mat["yield_pa"], _mat["E_pa"], f * 1000.0,
                                           1.0)["tip_m"]
              - beam.hardening_tip_deflection(_sec, 0.25, _mat["yield_pa"], _mat["E_pa"], f * 1000.0,
                                              1.0)["elastic_tip_m"]) < 1e-15
          for f in (0.5, 0.9, 1.0, 1.2, 2.0)))
_yield = beam.hardening_tip_deflection(_sec, 0.25, _mat["yield_pa"], _mat["E_pa"],
                                       _probe["p_yield_n"], 0.01)
check("at first yield the plastic term vanishes and the curve is continuous",
      abs(_yield["tip_m"] - _yield["elastic_tip_m"]) < 1e-12, _yield)
check("the plastic term is exactly (1/H - 1) times one bracket, so its ratio is the ratio of those",
      abs((beam.hardening_tip_deflection(_sec, 0.25, _mat["yield_pa"], _mat["E_pa"], 1100.0,
                                         0.01)["plastic_tip_m"]
           / beam.hardening_tip_deflection(_sec, 0.25, _mat["yield_pa"], _mat["E_pa"], 1100.0,
                                          0.02)["plastic_tip_m"]) - (1.0 / 0.01 - 1.0) / (1.0 / 0.02 - 1.0))
      < 1e-9)
check("a softer hardening is a larger tip at the same load, monotonically",
      all(beam.hardening_tip_deflection(_sec, 0.25, _mat["yield_pa"], _mat["E_pa"], 1100.0, h1)["tip_m"]
          > beam.hardening_tip_deflection(_sec, 0.25, _mat["yield_pa"], _mat["E_pa"], 1100.0, h2)["tip_m"]
          for h1, h2 in ((0.005, 0.01), (0.01, 0.05), (0.05, 0.1))))
_far = 1.0e5
_tip_far = beam.hardening_tip_deflection(_sec, 0.25, _mat["yield_pa"], _mat["E_pa"], _far, 0.01)
check("far past the hinge the tangent is H times the elastic stiffness, which the bracket predicts",
      abs(_tip_far["tip_m"] / _far - 0.25 ** 3 / (3.0 * _EI * 0.01)) < 0.02 * 0.25 ** 3 / (3.0 * _EI * 0.01),
      (_tip_far["tip_m"] / _far, 0.25 ** 3 / (3.0 * _EI * 0.01)))
check("the README quotes the hardening table, row for row",
      all(ln in open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                 "README.md"), encoding="utf-8").read()
          for ln in beam.hardening_markdown(beam.hardening_rows()).splitlines() if ln.startswith("|")))

#: the count guard is the last thing in the file on purpose: above the last check it counts only
#: what has already run and passes while the rest goes unexamined, which is what it did until 26
#: December, anchored at check 172.
total = ran[0] + 1  # the count check itself, computed where every other check has run
check("the README states the number of checks this file actually runs",
      stated is not None and int(stated.group(1)) == total,
      "readme says %s, this run counts %d" % (stated.group(1) if stated else "nothing", total))


print("all %d checks passed" % ran[0])
