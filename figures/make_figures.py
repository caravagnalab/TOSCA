"""Generate publication-ready SVG schematics of the four TOSCA in-vitro scenarios.

Run:  python3 figures/make_figures.py
Writes figures/scenarios_all.svg (2x2 + legend) and one SVG per scenario.
All styling is inline (no CSS) so files open cleanly in Illustrator / Inkscape.
"""
from pathlib import Path

OUT = Path(__file__).resolve().parent

# ---- style -----------------------------------------------------------------
FONT = "Helvetica, Arial, sans-serif"
INK = "#222222"
GREY = "#8a8a8a"
MED = {
    "C": {"name": "DMSO", "col": "#2F5D9E", "tint": "#2F5D9E"},
    "G": {"name": "GCV", "col": "#C0392B", "tint": "#C0392B"},
}

# ---- geometry (single panel, local coordinates) ---------------------------
PW, PH = 560, 458            # panel size
X0, K = 62, 6.2              # x(t) = X0 + K * t   (t in days)
S1, S2 = 40, 72
T_ECA, T_MRCA_PR, T_MRCA_REL = 10, 30, 56
Y_AXIS = 262
Y_ECA = 150


def x(t):
    return X0 + K * t


def sub(main, s, size=13, italic=True):
    """'t' with subscript s, using dy shifts (robust across renderers)."""
    st = ' font-style="italic"' if italic else ""
    return (f'<tspan{st}>{main}</tspan><tspan dy="3.5" font-size="{size*0.72:.1f}">{s}</tspan>'
            f'<tspan dy="-3.5"></tspan>')


def text(xx, yy, content, size=13, anchor="middle", weight="normal", fill=INK, extra=""):
    return (f'<text x="{xx:.1f}" y="{yy:.1f}" font-family="{FONT}" font-size="{size}" '
            f'font-weight="{weight}" fill="{fill}" text-anchor="{anchor}" {extra}>{content}</text>')


def halo(xx, yy, content, **kw):
    """Text with a white halo (two stacked elements: works in every renderer)."""
    kw2 = dict(kw)
    kw2["extra"] = kw.get("extra", "") + ' stroke="#ffffff" stroke-width="4" stroke-linejoin="round"'
    return text(xx, yy, content, **kw2) + "\n" + text(xx, yy, content, **kw)


def M(src, size=12.5):
    """Tiny math markup: a_{sub}, a^{sup} -> tspans with dy shifts."""
    import re
    out, off = [], 0.0
    src = src.replace("<", "&lt;")
    for tok in re.split(r"([_^]\{[^}]*\})", src):
        if not tok:
            continue
        if tok[0] in "_^":
            new = 3.8 if tok[0] == "_" else -5.0
            out.append(f'<tspan dy="{new-off:.1f}" font-size="{size*0.7:.1f}">{tok[2:-1]}</tspan>')
            off = new
        else:
            dy = f' dy="{-off:.1f}"' if off else ""
            out.append(f'<tspan{dy} font-size="{size}">{tok}</tspan>')
            off = 0.0
    if off:
        out.append(f'<tspan dy="{-off:.1f}"></tspan>')
    return "".join(out)


EQ = {
    "clock": "m_{{{s}}}^{{clock}}  ∼  NB(λ_{{cl}} Δt_{{{s}}})",
    "gcv":   "m_{{{s}}}^{{gcv}}  ∼  NB(λ_{{gcv}} {dt})",
    "truncal": "m_{{tr}}^{{{m}}}  ∼  NB(λ_{{{lam}}} Δt_{{0}})",
}


def equations(m1, m2, y0):
    """Likelihood lines (primary / relapse) for one scenario."""
    red = MED["G"]["col"]
    rows = [("Truncal", "tr", m1), ("Primary", "pr", m1), ("Relapse", "rel", m2)]
    g = []
    for i, (lab, s, m) in enumerate(rows):
        y = y0 + 23 * i
        g.append(text(14, y, lab, size=12, anchor="start", weight="bold", fill="#555555"))
        if s == "tr":
            g.append(text(86, y, M(EQ["truncal"].format(m="clock", lam="cl")), anchor="start"))
            if m1 == "G":
                g.append(text(292, y, M(EQ["truncal"].format(m="gcv", lam="gcv")),
                              anchor="start", fill=red))
            continue
        g.append(text(86, y, M(EQ["clock"].format(s=s)), anchor="start"))
        # GCV-signature mutations on this branch?
        if s == "pr":
            dt = "Δt_{pr}" if m1 == "G" else None
        elif m1 == "G" and m2 == "G":
            dt = "Δt_{rel}"
        elif m1 == "C" and m2 == "G":
            dt = "(t_{MRCA,rel} − t_{seed})"
        elif m1 == "G" and m2 == "C":
            dt = "(t_{seed} − t_{ECA})"
        else:
            dt = None
        if dt:
            g.append(text(292, y, M(EQ["gcv"].format(s=s, dt=dt)), anchor="start", fill=red))
    return "\n".join(g)


SEP = "\u2003\u2003·\u2003\u2003"   # em spaces (plain spaces collapse in SVG)
SHARED = [
    "λ_{cl} = 2 l ω μ_{cl}" + SEP + "λ_{gcv} = 2 l ω μ_{gcv}" + SEP +
    "Δt_{0} = t_{ECA} − t_{0}" + SEP +
    "Δt_{pr} = t_{MRCA,pr} − t_{ECA}" + SEP + "Δt_{rel} = t_{MRCA,rel} − t_{ECA}",
    "t_{0} = 0 < t_{ECA} < t_{MRCA,pr} < S_{1}" + SEP + "t_{ECA} < t_{MRCA,rel} < S_{2}" + SEP + "{seed}",
    "N(S_{2}) ∼ Exp(r),  r = exp[−ω (S_{2} − t_{MRCA,rel})],  N_{min} < N(S_{2}) < N_{max}",
]


def shared_block(cx, y0, seed_note):
    g = [text(cx, y0 + 21 * i, M(l.replace("{seed}", seed_note), 12), size=12)
         for i, l in enumerate(SHARED)]
    return "\n".join(g)


def defs():
    out = ["<defs>"]
    for k, m in MED.items():
        out.append(
            f'<pattern id="hatch-{k}" patternUnits="userSpaceOnUse" width="4.5" height="4.5" '
            f'patternTransform="rotate(45)"><rect width="4.5" height="4.5" fill="{m["tint"]}" fill-opacity="0.12"/>'
            f'<line x1="0" y1="0" x2="0" y2="4.5" stroke="{m["col"]}" stroke-width="1.3"/></pattern>')
    out.append("</defs>")
    return "\n".join(out)


def bracket(x1, x2, y, segments, label):
    """Horizontal bracket from x1 to x2; segments = [(xa, xb, colour)]."""
    g = []
    for xa, xb, c in segments:
        g.append(f'<line x1="{xa:.1f}" y1="{y}" x2="{xb:.1f}" y2="{y}" stroke="{c}" stroke-width="3" />')
    for xx in (x1, x2):
        g.append(f'<line x1="{xx:.1f}" y1="{y-5}" x2="{xx:.1f}" y2="{y+5}" stroke="{INK}" stroke-width="1.2"/>')
    g.append(text(x1 - 8, y + 4.5, label, size=12, anchor="end"))
    return "\n".join(g)


def panel(m1, m2, letter=None):
    c1, c2 = MED[m1]["col"], MED[m2]["col"]
    switch = m1 != m2
    xe, xp, xs1, xr, xs2 = x(T_ECA), x(T_MRCA_PR), x(S1), x(T_MRCA_REL), x(S2)
    yp, yf = Y_ECA - 32, Y_ECA + 14          # MRCA primary / relapse founder heights
    yr = yf
    g = []

    # title
    ttl = f'{m1} <tspan font-weight="normal">›</tspan> {m2}'
    if letter:
        g.append(text(14, 26, letter, size=18, anchor="start", weight="bold"))
    g.append(text(40 if letter else 14, 26, ttl, size=17, anchor="start", weight="bold"))
    g.append(text((40 if letter else 14) + 62, 26,
                  f'<tspan fill="{c1}" font-weight="bold">{MED[m1]["name"]}</tspan>'
                  f'<tspan fill="{GREY}"> → </tspan>'
                  f'<tspan fill="{c2}" font-weight="bold">{MED[m2]["name"]}</tspan>',
                  size=13, anchor="start"))

    # sample lines
    for xx, lab in ((xs1, "Sample 1"), (xs2, "Sample 2")):
        g.append(f'<line x1="{xx:.1f}" y1="44" x2="{xx:.1f}" y2="{Y_AXIS}" stroke="{INK}" '
                 f'stroke-width="1" stroke-dasharray="5 3" stroke-opacity="0.55"/>')
        g.append(text(xx, 40, lab, size=11.5, fill=INK))

    # culture envelopes (cones)
    g.append(f'<polygon points="{xe:.1f},{Y_ECA} {xs1:.1f},{Y_ECA-90} {xs1:.1f},{Y_ECA+90}" '
             f'fill="{c1}" fill-opacity="0.06" stroke="{c1}" stroke-width="2" stroke-linejoin="round"/>')
    g.append(f'<polygon points="{xs1:.1f},{yf} {xs2:.1f},{yf-88} {xs2:.1f},{yf+88}" '
             f'fill="{c2}" fill-opacity="0.06" stroke="{c2}" stroke-width="2" stroke-linejoin="round"/>')

    # sampled clones (hatched)
    g.append(f'<polygon points="{xp:.1f},{yp} {xs1:.1f},{yp-24} {xs1:.1f},{yp+24}" '
             f'fill="url(#hatch-{m1})" stroke="{c1}" stroke-width="1.4"/>')
    g.append(f'<polygon points="{xr:.1f},{yr} {xs2:.1f},{yr-30} {xs2:.1f},{yr+30}" '
             f'fill="url(#hatch-{m2})" stroke="{c2}" stroke-width="1.4"/>')

    # lineages
    def lineage(xa, ya, xb, yb, c):
        return (f'<line x1="{xa:.1f}" y1="{ya}" x2="{xb:.1f}" y2="{yb}" stroke="{c}" '
                f'stroke-width="2.2" stroke-dasharray="6 3.5" stroke-linecap="round"/>')
    x0n = x(0)
    g.append(lineage(x0n, Y_ECA, xe, Y_ECA, c1))   # truncal: isolation -> ECA
    g.append(lineage(xe, Y_ECA, xp, yp, c1))
    g.append(lineage(xe, Y_ECA, xs1, yf, c1))
    g.append(lineage(xs1, yf, xr, yr, c2))

    # event guides to the axis
    for xx, yy in ((x0n, Y_ECA), (xe, Y_ECA), (xp, yp), (xr, yr)):
        g.append(f'<line x1="{xx:.1f}" y1="{yy+6}" x2="{xx:.1f}" y2="{Y_AXIS}" stroke="{GREY}" '
                 f'stroke-width="0.9" stroke-dasharray="1.5 2.5"/>')

    # nodes
    def node(xx, yy, c):
        return f'<circle cx="{xx:.1f}" cy="{yy}" r="5.5" fill="{c}" stroke="#ffffff" stroke-width="1.5"/>'
    g.append(node(x0n, Y_ECA, c1))
    g.append(node(xe, Y_ECA, c1))
    g.append(node(xp, yp, c1))
    g.append(node(xr, yr, c2))
    # relapse founder (picked single cell): not directly observable
    g.append(f'<circle cx="{xs1:.1f}" cy="{yf}" r="6.5" fill="#ffffff" stroke="{INK}" '
             f'stroke-width="1.5" stroke-dasharray="2.5 2"/>')
    g.append(f'<circle cx="{xs1:.1f}" cy="{yf}" r="2.6" fill="{INK}"/>')

    # node labels
    g.append(halo(x0n, Y_ECA - 12, sub("t", "0", 12.5), size=12.5, anchor="middle"))
    g.append(halo(xe - 4, Y_ECA - 12, "ECA", size=12.5, anchor="middle", weight="bold"))
    g.append(halo(xp, yp - 11, "MRCA primary", size=12, anchor="middle", weight="bold", fill=c1))
    g.append(halo(xr - 4, yr - 13, "MRCA relapse", size=12, anchor="middle", weight="bold", fill=c2))
    flab = "seeding (medium switch)" if switch else "relapse founder"
    g.append(halo(xs1 - 10, yf + 26, flab, size=11, anchor="end", fill=INK, extra='font-style="italic"'))

    # time axis
    g.append(f'<line x1="{x(0):.1f}" y1="{Y_AXIS}" x2="{xs2+12:.1f}" y2="{Y_AXIS}" stroke="{INK}" stroke-width="1.4"/>')
    g.append(f'<path d="M{xs2+12:.1f},{Y_AXIS-4} L{xs2+20:.1f},{Y_AXIS} L{xs2+12:.1f},{Y_AXIS+4} Z" fill="{INK}"/>')
    for t in (0, S1, S2):
        g.append(f'<line x1="{x(t):.1f}" y1="{Y_AXIS-5}" x2="{x(t):.1f}" y2="{Y_AXIS+5}" stroke="{INK}" stroke-width="1.4"/>')
    g.append(text(x(0), Y_AXIS + 19, "0", size=11.5))
    g.append(text(xs1, Y_AXIS + 19, "40 d", size=11.5))
    g.append(text(xs2, Y_AXIS + 19, "72 d", size=11.5))
    # event tick labels just above the axis
    for xx, s in ((xe, "ECA"), (xp, "MRCA,pr"), (xr, "MRCA,rel")):
        g.append(f'<line x1="{xx:.1f}" y1="{Y_AXIS-3}" x2="{xx:.1f}" y2="{Y_AXIS+3}" stroke="{GREY}" stroke-width="1.2"/>')
        g.append(text(xx + 3, Y_AXIS - 7, sub("t", s, 12), size=12, anchor="start", fill="#555555"))

    # Δt brackets (coloured by the medium the lineage experiences)
    yb0, yb1, yb2 = Y_AXIS + 36, Y_AXIS + 58, Y_AXIS + 80
    g.append(bracket(x0n, xe, yb0, [(x0n, xe, c1)], sub("Δt", "0", 12, italic=False)))
    g.append(bracket(xe, xp, yb1, [(xe, xp, c1)], sub("Δt", "pr", 12, italic=False)))
    segs = [(xe, xs1, c1), (xs1, xr, c2)] if switch else [(xe, xr, c1)]
    g.append(bracket(xe, xr, yb2, segs, sub("Δt", "rel", 12, italic=False)))
    if switch:
        g.append(f'<line x1="{xs1:.1f}" y1="{yb2-5}" x2="{xs1:.1f}" y2="{yb2+5}" stroke="{INK}" stroke-width="1.2"/>')
        g.append(text(xs1 + 4, yb2 + 15, sub("t", "seed", 11), size=11, anchor="middle", fill="#555555"))

    # likelihood
    g.append(f'<line x1="14" y1="{Y_AXIS+106}" x2="{PW-14}" y2="{Y_AXIS+106}" stroke="#dddddd" stroke-width="1"/>')
    g.append(equations(m1, m2, Y_AXIS + 127))

    return "\n".join(g)


def legend(w):
    items = []
    xx = 0
    def sw(k):
        m = MED[k]
        return (f'<rect x="{{x}}" y="-9" width="26" height="12" fill="url(#hatch-{k})" stroke="{m["col"]}" stroke-width="1.3"/>')
    entries = [
        ("C", "DMSO: clock-like mutations"),
        ("G", "GCV: clock-like + GCV-signature mutations"),
    ]
    g = []
    for k, lab in entries:
        g.append(sw(k).format(x=xx))
        g.append(text(xx + 34, 1, lab, size=12.5, anchor="start"))
        xx += 34 + 7.2 * len(lab) + 28
    g.append(f'<line x1="{xx}" y1="-3" x2="{xx+28}" y2="-3" stroke="{INK}" stroke-width="2.2" stroke-dasharray="6 3.5"/>')
    g.append(text(xx + 36, 1, "ancestral lineage", size=12.5, anchor="start"))
    xx += 36 + 7.2 * 17 + 28
    g.append(f'<circle cx="{xx+7}" cy="-3" r="6.5" fill="#fff" stroke="{INK}" stroke-width="1.5" stroke-dasharray="2.5 2"/>'
             f'<circle cx="{xx+7}" cy="-3" r="2.6" fill="{INK}"/>')
    g.append(text(xx + 20, 1, "picked cell (not observed)", size=12.5, anchor="start"))
    xx += 20 + 7.2 * 25
    return "\n".join(g), xx


def svg(w, h, body):
    return (f'<?xml version="1.0" encoding="UTF-8"?>\n'
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">\n'
            f'<rect width="{w}" height="{h}" fill="#ffffff"/>\n{defs()}\n{body}\n</svg>\n')


SCEN = [("C", "C", "a"), ("G", "G", "b"), ("C", "G", "c"), ("G", "C", "d")]

# individual panels
SEED_ALL = "(c, d)  t_{ECA} < t_{seed} < t_{MRCA,rel}"
SEED_ONE = "t_{ECA} < t_{seed} < t_{MRCA,rel}"
SPW = 760   # standalone panels are wider so the shared lines fit
for m1, m2, _ in SCEN:
    seed = SEED_ONE if m1 != m2 else ""
    sh = shared_block(SPW / 2, PH + 14, seed).replace("\n", "\n")
    body = (f'<g transform="translate({(SPW-PW)/2},0)">{panel(m1, m2)}</g>\n'
            f'<line x1="14" y1="{PH-12}" x2="{SPW-14}" y2="{PH-12}" stroke="#dddddd"/>\n{sh}')
    (OUT / f"scenario_{m1}{m2}.svg").write_text(svg(SPW, PH + 72, body))

# combined 2x2 figure with shared legend
gap = 20
W = 2 * PW + gap
lg, lw = legend(W)
H = 2 * PH + 140
body = []
for i, (m1, m2, letter) in enumerate(SCEN):
    ox, oy = (i % 2) * (PW + gap), (i // 2) * PH
    body.append(f'<g transform="translate({ox},{oy})">\n{panel(m1, m2, letter)}\n</g>')
body.append(f'<g transform="translate({(W - lw)/2:.1f},{2*PH + 25})">\n{lg}\n</g>')
body.append(f'<line x1="14" y1="{2*PH+48}" x2="{W-14}" y2="{2*PH+48}" stroke="#dddddd"/>')
body.append(shared_block(W / 2, 2 * PH + 74, SEED_ALL))
(OUT / "scenarios_all.svg").write_text(svg(W, H, "\n".join(body)))
print("written:", sorted(p.name for p in OUT.glob("*.svg")))
