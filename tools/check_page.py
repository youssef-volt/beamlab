"""Compare two renderings of the same page, number by number rather than byte by byte.

The page carries the results files, so on a machine other than the one it was written on its last
digits can move for the same reason the JSON does: the same code, a different CPU, a sum associated in
another order. Everything that is not a number has to match exactly, and every number has to agree to
a relative tolerance; the largest difference found is printed so a real change cannot hide.

    python tools/check_page.py docs/index.html /tmp/regenerated-index.html --rtol 1e-9
"""
import argparse
import re
import sys

NUMBER = re.compile(r"-?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?")


def pieces(text):
    out, last = [], 0
    for m in NUMBER.finditer(text):
        out.append(text[last:m.start()])
        out.append(m.group(0))
        last = m.end()
    out.append(text[last:])
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("committed")
    ap.add_argument("regenerated")
    ap.add_argument("--rtol", type=float, default=1e-9)
    args = ap.parse_args()
    with open(args.committed, encoding="utf-8") as f:
        a = f.read()
    with open(args.regenerated, encoding="utf-8") as f:
        b = f.read()
    pa, pb = pieces(a), pieces(b)
    if len(pa) != len(pb):
        print("the two pages do not have the same shape: %d pieces against %d" % (len(pa), len(pb)))
        return 1
    worst = (0.0, "")
    for i, (x, y) in enumerate(zip(pa, pb)):
        if x == y:
            continue
        xnum = NUMBER.fullmatch(x) is not None
        ynum = NUMBER.fullmatch(y) is not None
        if not (xnum and ynum):
            print("difference outside the numbers at piece %d: %r against %r" % (i, x[:60], y[:60]))
            return 1
        xv, yv = float(x), float(y)
        scale = max(abs(xv), abs(yv))
        rel = abs(xv - yv) / scale if scale else abs(xv - yv)
        if rel > worst[0]:
            worst = (rel, "%r against %r" % (x, y))
        if rel > args.rtol:
            print("a number moved further than the tolerance: %r against %r (relative %.3e)" % (x, y, rel))
            return 1
    if worst[1]:
        print("largest relative difference: %.3e (%s)" % (worst[0], worst[1]))
    else:
        print("the two pages match exactly")
    return 0


if __name__ == "__main__":
    sys.exit(main())
