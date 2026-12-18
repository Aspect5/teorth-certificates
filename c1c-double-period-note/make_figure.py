"""Generate fig_c1c_doubled_circle.pdf directly from cert/window.py and cert/candidates/duals.json."""

import json
import math
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "cert"))
import window as W  # noqa: E402


def eval_cheb(weights, t):
    t0, t1 = 1.0, t
    s = weights[0] + weights[1] * t
    for w in weights[2:]:
        t0, t1 = t1, 2.0 * t * t1 - t0
        s += w * t1
    return s


def main():
    # Compute exact margins across all 2,400 bands using window.py directly.
    import os
    old_cwd = os.getcwd()
    os.chdir(ROOT / "cert")
    try:
        margins = [float(x) for x in W.verify(Q("0.4107585"))]
        rows = json.loads(Path("candidates/duals.json").read_text())
    finally:
        os.chdir(old_cwd)

    assert len(margins) == 2400
    x, r = 4.4934, 0.015
    width = (x * r) ** 2 / 2.0

    # Canvas: 540 x 210 pt (7.5 x 2.92 in), clean 2-panel side-by-side vector EPS
    W_PT, H_PT = 540.0, 210.0
    ps = [
        "%!PS-Adobe-3.0 EPSF-3.0",
        f"%%BoundingBox: 0 0 {int(W_PT)} {int(H_PT)}",
        "%%LanguageLevel: 2",
        "%%EndComments",
        "/Helvetica findfont 8 scalefont setfont",
        "1 setlinejoin 1 setlinecap",
    ]

    def setrgb(r_, g_, b_):
        ps.append(f"{r_:.3f} {g_:.3f} {b_:.3f} setrgbcolor")

    def line(x1, y1, x2, y2, lw=0.7, dash=""):
        ps.append(f"gsave {lw:.2f} setlinewidth [{dash}] 0 setdash newpath {x1:.2f} {y1:.2f} moveto {x2:.2f} {y2:.2f} lineto stroke grestore")

    def text(x_, y_, s, size=8.0, bold=False, align="left"):
        font = "Helvetica-Bold" if bold else "Helvetica"
        esc = s.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")
        ps.append(f"gsave /{font} findfont {size:.1f} scalefont setfont {x_:.2f} {y_:.2f} moveto")
        if align == "center":
            ps.append(f"({esc}) dup stringwidth pop -2 div 0 rmoveto show")
        elif align == "right":
            ps.append(f"({esc}) dup stringwidth pop neg 0 rmoveto show")
        else:
            ps.append(f"({esc}) show")
        ps.append("grestore")

    def text_rot(x_, y_, s, size=8.0):
        esc = s.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")
        ps.append(f"gsave /Helvetica findfont {size:.1f} scalefont setfont {x_:.2f} {y_:.2f} translate 90 rotate 0 0 moveto ({esc}) dup stringwidth pop -2 div 0 rmoveto show grestore")

    def polyline(pts, lw=1.1, dash=""):
        if not pts:
            return
        ps.append(f"gsave {lw:.2f} setlinewidth [{dash}] 0 setdash newpath")
        ps.append(f"{pts[0][0]:.2f} {pts[0][1]:.2f} moveto")
        for px, py in pts[1:]:
            ps.append(f"{px:.2f} {py:.2f} lineto")
        ps.append("stroke grestore")

    # Okabe-Ito colorblind-safe colors
    C_DARK = (0.12, 0.12, 0.14)
    C_GRAY = (0.55, 0.57, 0.60)
    C_GRID = (0.88, 0.89, 0.91)
    C_BLUE = (0.00, 0.45, 0.70)
    C_VERM = (0.84, 0.37, 0.00)
    C_TEAL = (0.00, 0.62, 0.45)

    # ================= PANEL A: Chebyshev Lower Envelopes =================
    ax0, ay0, aw, ah = 42.0, 34.0, 212.0, 148.0
    t_min, t_max = -1.0, 1.0
    y_min, y_max = -0.35, 0.90

    def map_a(t, y):
        return (
            ax0 + (t - t_min) / (t_max - t_min) * aw,
            ay0 + (y - y_min) / (y_max - y_min) * ah,
        )

    setrgb(*C_DARK)
    text(ax0, ay0 + ah + 14.0, "A. Degree-16 Chebyshev lower envelopes", size=8.8, bold=True)
    setrgb(*C_GRAY)
    text(ax0, ay0 + ah + 4.0, "Row 1 target F0(t) - h'K(t) vs polynomial dual", size=7.2)

    # Grid & axes
    for yv in (-0.2, 0.0, 0.2, 0.4, 0.6, 0.8):
        _, py = map_a(0, yv)
        setrgb(*C_GRID)
        line(ax0, py, ax0 + aw, py, lw=0.45)
        setrgb(*C_DARK)
        line(ax0 - 2.5, py, ax0, py, lw=0.6)
        text(ax0 - 4.5, py - 2.6, f"{yv:.1f}", size=7.0, align="right")
    for tv in (-1.0, -0.5, 0.0, 0.5, 1.0):
        px, _ = map_a(tv, 0)
        setrgb(*C_DARK)
        line(px, ay0 - 2.5, px, ay0, lw=0.6)
        text(px, ay0 - 11.0, f"{tv:.1f}", size=7.0, align="center")
    setrgb(*C_DARK)
    line(ax0, ay0, ax0 + aw, ay0, lw=0.8)
    line(ax0, ay0, ax0, ay0 + ah, lw=0.8)
    text(ax0 + aw / 2, ay0 - 23.0, "t = cos(omega z)", size=7.8, align="center")
    text_rot(ax0 - 30.0, ay0 + ah / 2, "Envelope value", size=7.8)

    # Vertical dashed line at jump t = -0.145
    jx, _ = map_a(-0.145, 0)
    setrgb(*C_GRAY)
    line(jx, ay0, jx, ay0 + ah, lw=0.6, dash="2 2")
    text(jx - 3.0, ay0 + ah - 10.0, "t = -0.145", size=6.7, align="right")

    # Plot Row 1 target F0(t) - h1*K(t) and Row 1 polynomial; also Row 3 polynomial
    row1 = [c / 1e10 for c in rows[0]]
    w1, h1 = row1[:-1], row1[-1]
    row3 = [c / 1e10 for c in rows[2]]
    w3, h3 = row3[:-1], row3[-1]

    def target_fn(t, h_):
        f0 = max(0.0, 0.75 * (1.0 - t) - 3.0 * width) if t > -0.145 else 0.0
        kt = max(0.0, 1.0 - (1.0 - t) / width)
        return f0 - h_ * kt

    # Target left piece [-1, -0.145] and right piece (-0.145, 1]
    pts_tl = [map_a(t, target_fn(t, h1)) for t in [-1.0 + 0.855 * i / 60 for i in range(61)]]
    pts_tr = [map_a(t, target_fn(t, h1)) for t in [-0.1449 + 1.1449 * i / 200 for i in range(201)]]
    setrgb(*C_DARK)
    polyline(pts_tl, lw=1.25)
    polyline(pts_tr, lw=1.25)

    # Dual Row 1 polynomial
    pts_p1 = [map_a(t, eval_cheb(w1, t)) for t in [-1.0 + 2.0 * i / 260 for i in range(261)]]
    setrgb(*C_BLUE)
    polyline(pts_p1, lw=1.15)

    # Dual Row 3 polynomial (clamped to panel y_min for visual clarity near t=1)
    pts_p3 = [map_a(t, max(y_min, eval_cheb(w3, t))) for t in [-1.0 + 2.0 * i / 260 for i in range(261)]]
    setrgb(*C_VERM)
    polyline(pts_p3, lw=0.95, dash="3 2")

    # Direct labels inside Panel A
    lx1, ly1 = map_a(0.18, 0.70)
    setrgb(*C_DARK)
    text(lx1, ly1, "Target F0 - h'K", size=7.1, bold=True)
    lx2, ly2 = map_a(-0.92, -0.19)
    setrgb(*C_BLUE)
    text(lx2, ly2, "Dual row 1 (h' = 0.011)", size=7.0)
    lx3, ly3 = map_a(0.10, -0.28)
    setrgb(*C_VERM)
    text(lx3, ly3, "Dual row 3 (h' = 0.714)", size=7.0)

    # ================= PANEL B: 2,400-Band Contradiction Margin =================
    bx0, by0, bw, bh = 310.0, 34.0, 214.0, 148.0
    g_min, g_max = 0.0, 0.24
    # Log10 y-scale from 1e-5 to 1e-1
    ly_min, ly_max = -4.5, -1.0

    def map_b(g, val):
        lv = math.log10(max(val, 10**ly_min))
        return (
            bx0 + (g - g_min) / (g_max - g_min) * bw,
            by0 + (lv - ly_min) / (ly_max - ly_min) * bh,
        )

    setrgb(*C_DARK)
    text(bx0, by0 + bh + 14.0, "B. Contradiction margin across 2,400 bands", size=8.8, bold=True)
    setrgb(*C_GRAY)
    text(bx0, by0 + bh + 4.0, "Certified lower bound at m = 821517/2000000 (log scale)", size=7.2)

    # Shade regime boundaries: idx 372 (g=0.0372) and idx 632 (g=0.0632)
    x_372, _ = map_b(0.0372, 1e-3)
    x_632, _ = map_b(0.0632, 1e-3)
    setrgb(0.94, 0.96, 0.99)
    ps.append(f"newpath {bx0:.2f} {by0:.2f} moveto {x_372:.2f} {by0:.2f} lineto {x_372:.2f} {by0+bh:.2f} lineto {bx0:.2f} {by0+bh:.2f} lineto closepath fill")
    setrgb(0.98, 0.95, 0.92)
    ps.append(f"newpath {x_372:.2f} {by0:.2f} moveto {x_632:.2f} {by0:.2f} lineto {x_632:.2f} {by0+bh:.2f} lineto {x_372:.2f} {by0+bh:.2f} lineto closepath fill")

    # Grid & ticks
    for exp_ in (-4, -3, -2, -1):
        _, py = map_b(0.0, 10.0**exp_)
        setrgb(*C_GRID)
        line(bx0, py, bx0 + bw, py, lw=0.45)
        setrgb(*C_DARK)
        line(bx0 - 2.5, py, bx0, py, lw=0.6)
        text(bx0 - 4.5, py - 2.6, f"1e{exp_}", size=7.0, align="right")
    for gv in (0.0, 0.06, 0.12, 0.18, 0.24):
        px, _ = map_b(gv, 1e-3)
        setrgb(*C_DARK)
        line(px, by0 - 2.5, px, by0, lw=0.6)
        text(px, by0 - 11.0, f"{gv:.2f}", size=7.0, align="center")

    setrgb(*C_GRAY)
    line(x_372, by0, x_372, by0 + bh, lw=0.55, dash="2 2")
    line(x_632, by0, x_632, by0 + bh, lw=0.55, dash="2 2")

    setrgb(*C_DARK)
    line(bx0, by0, bx0 + bw, by0, lw=0.8)
    line(bx0, by0, bx0, by0 + bh, lw=0.8)
    text(bx0 + bw / 2, by0 - 23.0, "Band lower endpoint g0 = L - a", size=7.8, align="center")
    text_rot(bx0 - 30.0, by0 + bh / 2, "Certified margin (> 0)", size=7.8)

    # Plot the 3 branches (every 2nd point for smooth crisp vector path)
    pts_b1 = [map_b(i / 10000.0, margins[i]) for i in range(0, 372, 2)] + [map_b(371 / 10000.0, margins[371])]
    pts_b2 = [map_b(i / 10000.0, margins[i]) for i in range(372, 632, 2)] + [map_b(631 / 10000.0, margins[631])]
    pts_b3 = [map_b(i / 10000.0, margins[i]) for i in range(632, 2400, 6)] + [map_b(2399 / 10000.0, margins[2399])]

    setrgb(*C_BLUE)
    polyline(pts_b1, lw=1.35)
    setrgb(*C_VERM)
    polyline(pts_b2, lw=1.35)
    setrgb(*C_TEAL)
    polyline(pts_b3, lw=1.35)

    # Highlight global minimum at idx=0 (7.47e-5)
    mx0, my0 = map_b(0.0, margins[0])
    setrgb(*C_BLUE)
    ps.append(f"newpath {mx0:.2f} {my0:.2f} 2.2 0 360 arc fill")
    text(mx0 + 6.0, my0 - 2.5, "min = 7.47e-5 (band 0)", size=6.8, bold=True)

    # Regime direct labels
    setrgb(*C_BLUE)
    text((bx0 + x_372) / 2, by0 + bh - 11.0, "Doubled", size=6.8, bold=True, align="center")
    setrgb(*C_VERM)
    text((x_372 + x_632) / 2, by0 + bh - 11.0, "Mid", size=6.8, bold=True, align="center")
    setrgb(*C_TEAL)
    text((x_632 + bx0 + bw) / 2, by0 + bh - 11.0, "Ordinary (1,768 bands, min 3.37e-3)", size=6.8, bold=True, align="center")

    ps.append("showpage")
    ps.append("%%EOF")

    eps_path = ROOT / "fig_c1c_doubled_circle.eps"
    pdf_path = ROOT / "fig_c1c_doubled_circle.pdf"
    eps_path.write_text("\n".join(ps) + "\n", encoding="utf-8")
    subprocess.run(["epstopdf", str(eps_path), f"--outfile={pdf_path}"], check=True)
    eps_path.unlink()
    print("WROTE:", pdf_path, pdf_path.stat().st_size, "bytes")


if __name__ == "__main__":
    main()
