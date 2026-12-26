"""The demo page: every table this repository prints, as one file that opens from the repo.

The numbers come from the same commands the README quotes - this runs them and collects their
output rather than recomputing anything, so the page cannot drift from the README by a formula.
Each command's markdown is turned into a table, and the two figures the README carries are copied
in beside the page.
"""
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOCS = os.path.join(HERE, "docs")
SECTIONS = [
    ("verify", "The solver against the closed form"),
    ("bracket", "The same mass spent deeper"),
    ("tipmass", "A mass on the end"),
    ("snap", "A payload between two nodes"),
    ("pointload", "A point load between two nodes"),
    ("rootspring", "What a bolted root costs the first mode"),
    ("shear", "What shear deformation costs"),
    ("mesh-timo", "Where the element's residual stops falling"),
    ("rotary", "Rotary inertia, mode by mode"),
    ("rayleigh", "Damping, which the frequency problem does not have"),
    ("hardening", "Strain hardening, which removes the mechanism and breaks the geometry"),
    ("bolt", "The joint the payload hangs on"),
    ("taper", "A tapered bracket"),
    ("elastica", "Past small deflection, where the element model stops"),
    ("yield", "What yields, which is long before what buckles"),
    ("posthinge", "Past the hinge, and the deflection the model can still answer"),
]
CSS = ("body{font-family:system-ui,sans-serif;max-width:46rem;margin:2rem auto;padding:0 1rem;"
       "line-height:1.5;color:#16181d}h1{font-size:1.6rem}h2{font-size:1.1rem;margin-top:2rem}"
       "table{border-collapse:collapse;width:100%;font-size:.9rem;margin:1rem 0}"
       "th,td{border-bottom:1px solid #e3e5ea;padding:.35rem .5rem;text-align:right}"
       "th:first-child,td:first-child{text-align:left}img{max-width:100%}")


def md_to_html(md):
    out, rows = [], [line for line in md.strip().splitlines()
                     if line.strip() and not line.strip().startswith("<!--")]
    if not rows:
        return ""
    out.append("<table><thead><tr>")
    for cell in rows[0].strip("|").split("|"):
        out.append("<th>%s</th>" % cell.strip())
    out.append("</tr></thead><tbody>")
    for row in rows[2:]:
        out.append("<tr>")
        for cell in row.strip("|").split("|"):
            out.append("<td>%s</td>" % cell.strip())
        out.append("</tr>")
    out.append("</tbody></table>")
    return "".join(out)


def blocks(text):
    """Split a command's output into tables and prose, keeping the order."""
    out, table, prose = [], [], []

    def flush_table():
        if table:
            out.append(md_to_html("\n".join(table)))
            table.clear()

    def flush_prose():
        if prose:
            out.append("<p>%s</p>" % " ".join(prose))
            prose.clear()

    for line in text.splitlines():
        if line.startswith("|"):
            flush_prose()
            table.append(line)
        elif line.strip():
            flush_table()
            prose.append(line.strip())
        else:
            flush_table()
    flush_table()
    flush_prose()
    return out


def main():
    os.makedirs(DOCS, exist_ok=True)
    html = ["<!doctype html><meta charset='utf-8'><title>beamlab</title><style>%s</style>" % CSS,
            "<h1>beamlab</h1>",
            "<p>A cantilever beam solver checked against the closed form, and a bracket trade that "
            "comes out of the check. Every table below is printed by the command in its heading.</p>"]
    for name, title in SECTIONS:
        out = subprocess.run([sys.executable, "-m", "beamlab", name], cwd=HERE,
                             capture_output=True, text=True)
        if out.returncode != 0:
            raise SystemExit("beamlab %s failed: %s" % (name, out.stderr.strip()[:200]))
        html.append("<h2>%s</h2><p><code>python3 -m beamlab %s</code></p>" % (title, name))
        html.extend(blocks(out.stdout))
        if name == "verify":
            html.append("<img src='verify.png' alt='the solver against the closed form'>")
        if name == "bracket":
            html.append("<img src='equal_mass.png' alt='the bracket trade, fixed width and equal mass'>")
    with open(os.path.join(DOCS, "index.html"), "w") as fh:
        fh.write("\n".join(html) + "\n")
    for name in ("verify.png", "equal_mass.png"):
        src = os.path.join(HERE, "results", name)
        if os.path.exists(src):
            shutil.copyfile(src, os.path.join(DOCS, name))
    print("wrote docs/index.html")


if __name__ == "__main__":
    main()
