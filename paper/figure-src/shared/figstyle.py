"""House style shared by the ANT report figures: one typeface, semantic colours, mm drawing canvas."""

import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Polygon, Rectangle

MM = 1 / 25.4
FONT = "Liberation Sans"  # metric-compatible with Arial
plt.rcParams.update(
    {
        "font.family": FONT,
        "font.size": 6.5,
        "mathtext.fontset": "custom",
        "mathtext.rm": FONT,
        "mathtext.it": f"{FONT}:italic",
        "mathtext.bf": f"{FONT}:bold",
        "mathtext.default": "regular",
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
    }
)

# One palette for every figure, main and supplementary: scripts/lib/palette.tsv (read by R too).
# Each hue has one meaning everywhere (docs/superpowers/specs/2026-12-01-figure-palette-design.md).
import csv as _csv
from pathlib import Path as _Path

with open(_Path(__file__).resolve().parents[3] / "scripts/lib/palette.tsv", newline="") as _fh:
    PALETTE = {r["key"]: r["hex"] for r in _csv.DictReader(_fh, delimiter="\t")}
INK = PALETTE["ink"]
MUTED = "#454545"
FAINT = "#8f8f8f"
ABSENT = "#f1f1f1"
BAND = "#ececec"
GREY_MID = PALETTE["grey_mid"]
GREY_LIGHT = PALETTE["grey_light"]
SUBFAMILY = {
    "Formicinae": PALETTE["formicinae"],
    "Myrmicinae": PALETTE["myrmicinae"],
    "Ponerinae": PALETTE["ponerinae"],
    "Dolichoderinae": PALETTE["dolichoderinae"],
    "Dorylinae": PALETTE["dorylinae"],
    "Pseudomyrmecinae": PALETTE["pseudomyrmecinae"],
    "other ant subfamilies": PALETTE["other_ants"],
    "outgroups (not ants)": PALETTE["outgroups"],
}
DUPLICATION = PALETTE["duplication"]  # triangles; nothing else is this blue
LOSS = PALETTE["loss"]  # circles; filled = supported by the genome, open = unresolved
RAMP = ("#eeeeee", INK)  # support / agreement: grey, so blue means duplication only
STING_FILL = {"functional": INK, "reduced": GREY_MID, "lost": "white"}
STING_BRANCH = {"functional": INK, "reduced": GREY_MID, "lost": GREY_LIGHT}
CHEM_FILL = {
    "protein": INK,
    "alkaloid": GREY_MID,
    "formic_acid": "hatch",
    "non_venom_defence": "dots",
}
WEDGE = "#bdbdbd"
SIZE_LETTER, SIZE_HEAD, SIZE_TEXT, SIZE_SMALL = 8.5, 6.5, 6.5, 5.5
UPRIGHT = {"sp.", "cf.", "nr.", "aff.", "s1", "s2"}


def rich(s):
    """'*Genus species*' -> mathtext italics in the body font."""
    return re.sub(r"\*([^*]+)\*", lambda m: r"$\mathit{" + m[1].replace(" ", r"\ ") + "}$", s)


def species(name):
    """Italicise a binomial, keeping qualifiers such as 'sp.' or 'cf.' upright."""
    out = []
    # Plain binomials: drop strain or karyotype tags from the data table ('s1', '2n=4').
    toks = [t for t in name.split() if not re.fullmatch(r"s\d+|2n=\d+", t)]
    for tok in toks:
        upright = tok in UPRIGHT or any(ch.isdigit() or ch == "=" for ch in tok)
        out.append(tok if upright else f"*{tok}*")
    return " ".join(out).replace("* *", " ")


def tint(h, t):
    """A tint of a palette colour: t is the share of the colour, the rest white (keeps its meaning)."""
    return lerp_hex("#ffffff", h, t)


def lerp_hex(a, b, t):
    a = [int(a[i : i + 2], 16) for i in (1, 3, 5)]
    b = [int(b[i : i + 2], 16) for i in (1, 3, 5)]
    return "#" + "".join(f"{round(x + (y - x) * t):02x}" for x, y in zip(a, b))


class Canvas:
    """Draw in millimetres with the origin at the top-left of the figure area."""

    def __init__(self, ax, ox=0.0, oy=0.0):
        self.ax, self.ox, self.oy = ax, ox, oy

    def text(
        self, x, y, s, size=SIZE_TEXT, ha="left", va="baseline", color=INK, weight="normal", **kw
    ):
        return self.ax.text(
            self.ox + x,
            self.oy + y,
            rich(s),
            fontsize=size,
            ha=ha,
            va=va,
            color=color,
            fontweight=weight,
            **kw,
        )

    def line(self, xs, ys, **kw):
        kw.setdefault("solid_capstyle", "butt")
        self.ax.plot([self.ox + x for x in xs], [self.oy + y for y in ys], **kw)

    def rect(self, x, y, w, h, **kw):
        self.ax.add_patch(Rectangle((self.ox + x, self.oy + y), w, h, **kw))

    def poly(self, pts, **kw):
        self.ax.add_patch(Polygon([(self.ox + x, self.oy + y) for x, y in pts], closed=True, **kw))

    def circle(self, x, y, r, **kw):
        self.ax.add_patch(Circle((self.ox + x, self.oy + y), r, **kw))

    def star(self, x, y, r, color=INK, **kw):
        """Five-pointed star (allergen references); drawn, since Liberation Sans has no star glyph."""
        import math

        pts = [
            (
                x + (r if i % 2 == 0 else 0.45 * r) * math.sin(math.pi * i / 5),
                y - (r if i % 2 == 0 else 0.45 * r) * math.cos(math.pi * i / 5),
            )
            for i in range(10)
        ]
        self.poly(pts, facecolor=color, edgecolor="none", **kw)

    def patch(self, x, y, w, h, fill, edge=INK, lw=0.4, **kw):
        """Rectangle filled with a hex colour, 'hatch' (diagonal lines) or 'dots', with an ink edge."""
        hatch = {"hatch": "//////", "dots": "...."}.get(fill)
        self.ax.add_patch(
            Rectangle(
                (self.ox + x, self.oy + y),
                w,
                h,
                facecolor="white" if hatch else fill,
                edgecolor=edge,
                lw=lw,
                hatch=hatch,
                **kw,
            )
        )

    def marker(self, x, y, m, size, **kw):
        self.ax.plot(
            [self.ox + x], [self.oy + y], marker=m, markersize=size, linestyle="none", **kw
        )


def letter(c, x, y, s):
    c.text(x, y, s, size=SIZE_LETTER, weight="bold", va="top")


def export(render, out_dir, width, caption, name):
    """Render once to measure, then write PDF/SVG/PNG and an A4 proof with the caption."""
    import math
    import textwrap

    probe = plt.figure()
    bottom = render(Canvas(probe.add_axes([0, 0, 1, 1])))
    plt.close(probe)
    height = math.ceil(bottom + 2.0)
    fig = plt.figure(figsize=(width * MM, height * MM))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, width)
    ax.set_ylim(height, 0)
    ax.axis("off")
    render(Canvas(ax))
    for ext in ("pdf", "svg"):
        fig.savefig(out_dir / f"{name}.{ext}")
    fig.savefig(out_dir / f"{name}.png", dpi=600)
    plt.close(fig)

    fig = plt.figure(figsize=(210 * MM, 297 * MM))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 210)
    ax.set_ylim(297, 0)
    ax.axis("off")
    render(Canvas(ax, 25.0, 25.0))
    for i, ln in enumerate(textwrap.wrap(caption, 118)):
        ax.text(25.0, 25.0 + bottom + 8 + i * 3.6, ln, fontsize=8, va="baseline", color=INK)
    fig.savefig(out_dir / f"{name}-a4-proof.pdf")
    plt.close(fig)
    (out_dir / "caption.txt").write_text(caption + "\n")
    print(f"{name}: {width:.0f} x {height} mm")


def wilson(k, n, z=1.959964):
    """95% Wilson score interval for k successes out of n."""
    import math

    if n == 0:
        return 0.0, 1.0
    p = k / n
    d = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / d
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0.0, centre - half), min(1.0, centre + half)


def p_text(p):
    """Format a p-value for a figure: two significant figures, scientific below 0.001."""
    if p >= 0.001:
        return f"{p:.2g}"
    m, e = f"{p:.1e}".split("e")
    return rf"{m} × 10$^{{{int(e)}}}$"
