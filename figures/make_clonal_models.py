"""Three alternative clonal structures of the CellColonies experiment.

Run:  python3 figures/make_clonal_models.py
Writes figures/clonal_model_1.svg, clonal_model_2.svg, clonal_model_3.svg and
clonal_models_all.svg (the three stacked).

1  ECA != MRCA S1   S1 is dominated by the descendants of an MRCA that is not
                    the ancestor of the picked cell (S1-private clonal cluster).
2  ECA == MRCA S1   S1 descends from the ECA: no S1-private clonal cluster.
3  double pick      two cells are picked at day 40: S2 is a mix of two clones
                    (fractions pi, 1 - pi) and has no S2-private clonal cluster.
"""
import re
from pathlib import Path

OUT = Path(__file__).resolve().parent
FONT = "Helvetica, Arial, sans-serif"
INK = "#222222"
GREY = "#8a8a8a"
LIGHT = "#d9d9d9"
COL = {
    "m0": "#222222", "orange": "#e07b24", "green": "#2e9e5b", "gold": "#d4a514",
    "magenta": "#c2185b", "blue": "#1f5fa8", "red": "#d62728",
    "tail1": "#2e9e5b", "tail2": "#c2185b",
}
W, PH = 1180, 600          # panel width / height


def text(x, y, s, size=13, anchor="middle", weight="normal", fill=INK, extra=""):
    return (f'<text x="{x:.1f}" y="{y:.1f}" font-family="{FONT}" font-size="{size}" '
            f'font-weight="{weight}" fill="{fill}" text-anchor="{anchor}" {extra}>{s}</text>')


def M(src, size=13):
    """a_{sub} / a^{sup} -> tspans."""
    out, off = [], 0.0
    src = src.replace("<", "&lt;")
    for tok in re.split(r"([_^]\{[^}]*\})", src):
        if not tok:
            continue
        if tok[0] in "_^":
            new = 3.8 if tok[0] == "_" else -5.0
            out.append(f'<tspan dy="{new - off:.1f}" font-size="{size * 0.72:.1f}">{tok[2:-1]}</tspan>')
            off = new
        else:
            dy = f' dy="{-off:.1f}"' if off else ""
            out.append(f"<tspan{dy}>{tok}</tspan>")
            off = 0.0
    return "".join(out)


def mtext(x, y, s, size=13, anchor="middle", weight="normal", fill=INK):
    return text(x, y, M(s, size), size=size, anchor=anchor, weight=weight, fill=fill)


def halo(x, y, s, **kw):
    extra = ' stroke="#ffffff" stroke-width="4" stroke-linejoin="round"'
    return (text(x, y, M(s, kw.get("size", 13)), extra=extra, **kw) + "\n"
            + text(x, y, M(s, kw.get("size", 13)), **kw))


def seg(pts, col, w=3.2, dash=""):
    d = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
    da = f' stroke-dasharray="{dash}"' if dash else ""
    return (f'<polyline points="{d}" fill="none" stroke="{col}" stroke-width="{w}" '
            f'stroke-linecap="round" stroke-linejoin="round"{da}/>')


def node(x, y, fill="#ffffff", r=4.5, stroke=INK):
    return f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{fill}" stroke="{stroke}" stroke-width="1.6"/>'


def fan(x0, y0, x1, ytop, ybot, col, pid):
    """Expanding population: a hatched triangle from (x0, y0) to the sample time x1."""
    return (f'<defs><pattern id="{pid}" width="7" height="7" patternUnits="userSpaceOnUse" '
            f'patternTransform="rotate(45)"><line x1="0" y1="0" x2="0" y2="7" stroke="{col}" '
            f'stroke-width="1.4" stroke-opacity="0.55"/></pattern></defs>'
            f'<polygon points="{x0:.1f},{y0:.1f} {x1:.1f},{ytop:.1f} {x1:.1f},{ybot:.1f}" '
            f'fill="url(#{pid})" stroke="{col}" stroke-width="1.6" stroke-opacity="0.8"/>')


def bracket(x, ytop, ybot, label, sub=""):
    s = [f'<path d="M{x:.1f},{ytop:.1f} h6 V{ybot:.1f} h-6" fill="none" stroke="{INK}" stroke-width="1.4"/>',
         text(x + 12, (ytop + ybot) / 2 - 2, label, size=13, anchor="start", weight="bold")]
    if sub:
        s.append(text(x + 12, (ytop + ybot) / 2 + 14, sub, size=11.5, anchor="start", fill=GREY))
    return "\n".join(s)


# ---------------------------------------------------------------- tree axes
TX0, TSC = 150, 6.6                         # x of day 0, px per day
def X(t):
    return TX0 + TSC * t


def time_axis(y0):
    s = [f'<line x1="{X(-12):.1f}" y1="{y0}" x2="{X(76):.1f}" y2="{y0}" stroke="{INK}" stroke-width="1.3"/>']
    for t, lab, sub in [(0, "0", "isolamento"), (40, "40", "S1"), (72, "72", "S2")]:
        s.append(f'<line x1="{X(t):.1f}" y1="{y0 - 4}" x2="{X(t):.1f}" y2="{y0 + 4}" stroke="{INK}" stroke-width="1.3"/>')
        s.append(f'<line x1="{X(t):.1f}" y1="70" x2="{X(t):.1f}" y2="{y0}" stroke="{LIGHT}" stroke-width="1" stroke-dasharray="3 4"/>')
        s.append(text(X(t), y0 + 20, lab, size=12.5))
        s.append(text(X(t), y0 + 36, sub, size=11.5, fill=GREY))
    s.append(text(X(-12) - 4, y0 + 20, "giorni", size=11.5, anchor="start", fill=GREY))
    return "\n".join(s)


# ---------------------------------------------------------------- VAF axes
VX0, VY0, VS = 830, 395, 470               # origin, px per unit VAF (0 - 0.6)
def V(a, b):
    return VX0 + VS * a, VY0 - VS * b


def vaf_axes():
    s = []
    x1, _ = V(0.62, 0)
    _, y1 = V(0, 0.62)
    s.append(f'<line x1="{VX0}" y1="{VY0}" x2="{x1:.1f}" y2="{VY0}" stroke="{INK}" stroke-width="1.3"/>')
    s.append(f'<line x1="{VX0}" y1="{VY0}" x2="{VX0}" y2="{y1:.1f}" stroke="{INK}" stroke-width="1.3"/>')
    for v in (0.25, 0.5):
        xx, yy = V(v, v)
        s.append(f'<line x1="{xx:.1f}" y1="{VY0 - 4}" x2="{xx:.1f}" y2="{VY0 + 4}" stroke="{INK}"/>')
        s.append(text(xx, VY0 + 18, f"{v}", size=11.5))
        s.append(f'<line x1="{VX0 - 4}" y1="{yy:.1f}" x2="{VX0 + 4}" y2="{yy:.1f}" stroke="{INK}"/>')
        s.append(text(VX0 - 8, yy + 4, f"{v}", size=11.5, anchor="end"))
    s.append(text(VX0 - 8, VY0 + 4, "0", size=11.5, anchor="end"))
    s.append(mtext((VX0 + x1) / 2, VY0 + 40, "VAF_{S1}", size=13))
    s.append(f'<text transform="translate({VX0 - 40},{(VY0 + y1) / 2}) rotate(-90)" font-family="{FONT}" '
             f'font-size="13" fill="{INK}" text-anchor="middle">{M("VAF_{S2}")}</text>')
    return "\n".join(s)


def blob(a, b, col, label, dx=14, dy=-12, r=11, anchor="start"):
    x, y = V(a, b)
    return (f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{col}" fill-opacity="0.28" stroke="{col}" stroke-width="1.8"/>'
            f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3" fill="{col}"/>'
            + halo(x + dx, y + dy, label, size=12.5, anchor=anchor, fill=col, weight="bold"))


def tail(axis, col, label):
    """Pareto tail hugging one axis."""
    pts = []
    for i in range(0, 41):
        f = 0.02 + 0.2 * i / 40                      # VAF along the axis
        h = 0.004 + 0.05 * (0.02 / f)                # thickness ~ density
        pts.append((f, h))
    if axis == "S1":
        up = [V(f, h) for f, h in pts]
        lo = [V(f, 0) for f, _ in reversed(pts)]
        lx, ly = V(0.15, 0.045)
    else:
        up = [V(h, f) for f, h in pts]
        lo = [V(0, f) for f, _ in reversed(pts)]
        lx, ly = V(0.05, 0.13)
    d = " ".join(f"{x:.1f},{y:.1f}" for x, y in up + lo)
    return (f'<polygon points="{d}" fill="{col}" fill-opacity="0.35" stroke="{col}" stroke-width="1.2"/>'
            + halo(lx, ly, label, size=12, anchor="start", fill=col))


# ---------------------------------------------------------------- exposure table
def exposure_table(y0, rows):
    s = [text(40, y0, "Firme per scenario", size=14, anchor="start", weight="bold"),
         text(150, y0 + 24, "solo clock-like", size=12, anchor="start", fill=GREY),
         text(560, y0 + 24, "clock-like + GCV", size=12, anchor="start", fill=GREY)]
    for i, (sc, clock, gcv) in enumerate(rows):
        yy = y0 + 48 + 22 * i
        s.append(text(40, yy, sc, size=12.5, anchor="start", weight="bold"))
        s.append(mtext(150, yy, clock, size=12.5, anchor="start"))
        s.append(mtext(560, yy, gcv, size=12.5, anchor="start", fill=COL["magenta"]))
    return "\n".join(s)


def panel(title, tree, vaf, rows, note):
    s = [f'<rect x="0" y="0" width="{W}" height="{PH}" fill="#ffffff"/>',
         text(40, 40, title, size=19, anchor="start", weight="bold"),
         time_axis(395), vaf_axes(), tree, vaf,
         exposure_table(470, rows),
         text(VX0 - 40, 470, "Componenti della VAF", size=14, anchor="start", weight="bold")]
    for i, line in enumerate(note):
        s.append(mtext(VX0 - 40, 494 + 20 * i, line, size=12, anchor="start"))
    return "\n".join(s)


# ================================================================ model 1
def model_1():
    y = 230
    t = []
    t.append(seg([(X(-12), y), (X(0), y)], COL["m0"]))
    t.append(seg([(X(0), y), (X(5), y + 35)], COL["orange"]))                   # m1
    t.append(seg([(X(5), y + 35), (X(13), y + 85)], COL["green"]))              # m2
    t.append(fan(X(13), y + 85, X(40), y + 50, y + 135, COL["tail1"], "h1a"))
    t.append(seg([(X(5), y + 35), (X(14), y), (X(40), y)], COL["gold"]))        # m3
    t.append(seg([(X(40), y), (X(54), y)], INK, w=2.2))
    t.append(seg([(X(54), y), (X(61), y - 60)], COL["magenta"]))               # m4
    t.append(fan(X(61), y - 60, X(72), y - 105, y - 20, COL["tail2"], "h2a"))
    t.append(seg([(X(54), y), (X(72), y + 30)], LIGHT, w=2))
    for (xx, yy) in [(X(0), y), (X(5), y + 35), (X(13), y + 85), (X(40), y), (X(54), y), (X(61), y - 60)]:
        t.append(node(xx, yy))
    t += [halo(X(-6), y - 10, "m_{0}", size=13, weight="bold"),
          halo(X(0) - 4, y + 32, "m_{1}", size=13, weight="bold", fill=COL["orange"]),
          halo(X(5) - 18, y + 46, "ECA", size=12),
          halo(X(9) - 16, y + 75, "m_{2}", size=13, weight="bold", fill=COL["green"]),
          halo(X(13) + 2, y + 102, "MRCA S1", size=11.5, anchor="start"),
          halo(X(24), y - 10, "m_{3}", size=13, weight="bold", fill=COL["gold"]),
          halo(X(40), y - 12, "cellula prelevata", size=11.5, fill=GREY),
          halo(X(57) - 18, y - 30, "m_{4}", size=13, weight="bold", fill=COL["magenta"]),
          halo(X(61) - 10, y - 72, "MRCA S2", size=11.5, anchor="end"),
          bracket(X(40) + 8, y + 50, y + 135, "S1", "tail S1"),
          bracket(X(72) + 8, y - 105, y - 20, "S2", "tail S2")]
    v = [tail("S1", COL["tail1"], "tail S1"), tail("S2", COL["tail2"], "tail S2"),
         blob(0.5, 0.5, COL["orange"], "m_{0} + m_{1}", dx=-16, dy=-18, anchor="end"),
         blob(0.5, 0.0, COL["green"], "m_{2}", dx=0, dy=-18, anchor="middle"),
         blob(0.0, 0.5, COL["magenta"], "m_{3} + m_{4}", dx=16, dy=-12)]
    rows = [("CC", "tutti", "—"),
            ("GG", "m_{0}", "m_{1}, m_{2}, m_{3}, m_{4}, tail S1, tail S2"),
            ("CG", "m_{0}, m_{1}, m_{2}, m_{3}, tail S1", "m_{4}, tail S2"),
            ("GC", "m_{0}, m_{4}, tail S2", "m_{1}, m_{2}, m_{3}, tail S1")]
    note = ["m_{0}+m_{1} ~ BetaBin(n, 0.5) in S1 e in S2",
            "m_{2} ~ BetaBin(n, 0.5) in S1, assente in S2",
            "m_{3}+m_{4} ~ BetaBin(n, 0.5) in S2, assente in S1",
            "tail S1, tail S2 ~ Pareto (privata del campione)"]
    return panel("1. ECA ≠ MRCA S1 (modello usato finora)", "\n".join(t), "\n".join(v), rows, note)


# ================================================================ model 2
def model_2():
    y = 230
    t = []
    t.append(seg([(X(-12), y), (X(0), y)], COL["m0"]))
    t.append(seg([(X(0), y), (X(4), y + 30)], COL["orange"]))                   # m1
    t.append(fan(X(4), y + 30, X(40), y - 10, y + 140, COL["tail1"], "h1b"))
    t.append(seg([(X(4), y + 30), (X(12), y), (X(40), y)], COL["blue"]))        # m2
    t.append(seg([(X(40), y), (X(54), y)], INK, w=2.2))
    t.append(seg([(X(54), y), (X(61), y - 60)], COL["magenta"]))               # m3
    t.append(fan(X(61), y - 60, X(72), y - 105, y - 20, COL["tail2"], "h2b"))
    t.append(seg([(X(54), y), (X(72), y + 30)], LIGHT, w=2))
    for (xx, yy) in [(X(0), y), (X(4), y + 30), (X(40), y), (X(54), y), (X(61), y - 60)]:
        t.append(node(xx, yy))
    t += [halo(X(-6), y - 10, "m_{0}", size=13, weight="bold"),
          halo(X(0) - 6, y + 28, "m_{1}", size=13, weight="bold", fill=COL["orange"]),
          halo(X(4) + 4, y + 52, "ECA = MRCA S1", size=11.5, anchor="start"),
          halo(X(24), y - 10, "m_{2}", size=13, weight="bold", fill=COL["blue"]),
          halo(X(40), y - 26, "cellula prelevata", size=11.5, fill=GREY),
          halo(X(57) - 18, y - 30, "m_{3}", size=13, weight="bold", fill=COL["magenta"]),
          halo(X(61) - 10, y - 72, "MRCA S2", size=11.5, anchor="end"),
          bracket(X(40) + 8, y - 10, y + 140, "S1", "tail S1"),
          bracket(X(72) + 8, y - 105, y - 20, "S2", "tail S2")]
    v = [tail("S1", COL["tail1"], "tail S1"), tail("S2", COL["tail2"], "tail S2"),
         blob(0.5, 0.5, COL["orange"], "m_{0} + m_{1}", dx=-16, dy=-18, anchor="end"),
         blob(0.0, 0.5, COL["magenta"], "m_{2} + m_{3}", dx=16, dy=-12)]
    rows = [("CC", "tutti", "—"),
            ("GG", "m_{0}", "m_{1}, m_{2}, m_{3}, tail S1, tail S2"),
            ("CG", "m_{0}, m_{1}, m_{2}, tail S1", "m_{3}, tail S2"),
            ("GC", "m_{0}, m_{3}, tail S2", "m_{1}, m_{2}, tail S1")]
    note = ["m_{0}+m_{1} ~ BetaBin(n, 0.5) in S1 e in S2",
            "nessun cluster clonale privato di S1",
            "m_{2}+m_{3} ~ BetaBin(n, 0.5) in S2, assente in S1",
            "tail S1, tail S2 ~ Pareto (privata del campione)"]
    return panel("2. ECA = MRCA S1", "\n".join(t), "\n".join(v), rows, note)


# ================================================================ model 3
def model_3():
    y = 230
    t = []
    t.append(seg([(X(-12), y), (X(0), y)], COL["m0"]))
    t.append(fan(X(0), y, X(40), y - 70, y + 140, COL["tail1"], "h1c"))
    t.append(seg([(X(0), y), (X(10), y - 30), (X(40), y - 30)], COL["green"]))  # m1
    t.append(seg([(X(0), y), (X(10), y + 75), (X(40), y + 75)], COL["red"]))    # m2
    t.append(seg([(X(40), y - 30), (X(55), y - 30)], INK, w=2.2))
    t.append(seg([(X(40), y + 75), (X(55), y + 75)], INK, w=2.2))
    t.append(seg([(X(55), y - 30), (X(61), y - 70)], COL["magenta"]))          # m3
    t.append(fan(X(61), y - 70, X(72), y - 105, y - 45, COL["tail2"], "h2c"))
    t.append(seg([(X(55), y + 75), (X(61), y + 40)], COL["gold"]))              # m4
    t.append(fan(X(61), y + 40, X(72), y + 10, y + 70, COL["gold"], "h2d"))
    for (xx, yy) in [(X(0), y), (X(40), y - 30), (X(40), y + 75), (X(55), y - 30), (X(55), y + 75),
                     (X(61), y - 70), (X(61), y + 40)]:
        t.append(node(xx, yy))
    t += [halo(X(-6), y - 10, "m_{0}", size=13, weight="bold"),
          halo(X(0) + 4, y + 18, "ECA = MRCA S1", size=11.5, anchor="start"),
          halo(X(24), y - 40, "m_{1}", size=13, weight="bold", fill=COL["green"]),
          halo(X(24), y + 93, "m_{2}", size=13, weight="bold", fill=COL["red"]),
          halo(X(48), y + 26, "2 cellule prelevate", size=11.5, fill=GREY),
          halo(X(58) - 16, y - 52, "m_{3}", size=13, weight="bold", fill=COL["magenta"]),
          halo(X(58) - 16, y + 62, "m_{4}", size=13, weight="bold", fill=COL["gold"]),
          bracket(X(40) + 8, y - 70, y + 140, "S1", "tail S1"),
          bracket(X(72) + 8, y - 105, y + 70, "S2", "π, 1 − π")]
    v = [tail("S1", COL["tail1"], "tail S1"), tail("S2", COL["tail2"], "tail S2"),
         blob(0.5, 0.5, COL["m0"], "m_{0}", dx=-16, dy=-18, anchor="end"),
         blob(0.0, 0.32, COL["green"], "m_{1} + m_{3}   (π/2)", dx=16, dy=-8, r=9),
         blob(0.0, 0.18, COL["red"], "m_{2} + m_{4}   ((1 − π)/2)", dx=16, dy=6, r=9)]
    rows = [("CC", "tutti", "—"),
            ("GG", "m_{0}", "m_{1}, m_{2}, m_{3}, m_{4}, tail S1, tail S2"),
            ("CG", "m_{0}, m_{1}, m_{2}, tail S1", "m_{3}, m_{4}, tail S2"),
            ("GC", "m_{0}, m_{3}, m_{4}, tail S2", "m_{1}, m_{2}, tail S1")]
    note = ["m_{0} ~ BetaBin(n, 0.5) in S1 e in S2",
            "m_{1}+m_{3} ~ BetaBin(n, π/2), m_{2}+m_{4} ~ BetaBin(n, (1 − π)/2) in S2",
            "nessun cluster clonale privato (VAF 0.5) né in S1 né in S2",
            "tail S1, tail S2 ~ Pareto (privata del campione)"]
    return panel("3. Doppio prelievo al giorno 40", "\n".join(t), "\n".join(v), rows, note)


def svg(body, h):
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{h}" viewBox="0 0 {W} {h}">\n'
            f'{body}\n</svg>\n')


if __name__ == "__main__":
    panels = [model_1(), model_2(), model_3()]
    for i, p in enumerate(panels, 1):
        (OUT / f"clonal_model_{i}.svg").write_text(svg(p, PH))
    stacked = "\n".join(f'<g transform="translate(0,{i * PH})">{p}</g>' for i, p in enumerate(panels))
    stacked += "\n" + "\n".join(f'<line x1="30" y1="{i * PH}" x2="{W - 30}" y2="{i * PH}" stroke="{LIGHT}"/>'
                                 for i in (1, 2))
    (OUT / "clonal_models_all.svg").write_text(svg(stacked, 3 * PH))
    print("written:", ", ".join(f"clonal_model_{i}.svg" for i in (1, 2, 3)), "+ clonal_models_all.svg")
