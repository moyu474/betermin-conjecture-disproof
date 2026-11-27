#!/usr/bin/env python3
"""
Pure-Python publication-quality vector figure generator (SVG + native PDF 1.4).
Reads verified numerical data from code/results.json and outputs three figures
into paper/figures/:
  - fig1_energy_curves.{svg,pdf}
  - fig2_rhombic_angle.{svg,pdf}
  - fig3_phase_diagram.{svg,pdf}

Uses ONLY the Python 3 standard library.
"""

import json
import math
import os
import subprocess
import tempfile
from pathlib import Path


def _find_headless_browser():
    for p in (
        r"C:\Program Files\Google\Chrome\Application\chrome.exe",
        r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
        r"C:\Program Files\Microsoft\Edge\Application\msedge.exe",
    ):
        if os.path.exists(p):
            return p
    return None


def _svg_to_exact_vector_pdf(svg_path: Path, pdf_path: Path, width: float, height: float) -> bool:
    """Use headless Chromium to emit an exact-dimension single-page vector PDF
    preserving embedded Times fonts and Unicode Greek glyphs."""
    browser = _find_headless_browser()
    if not browser:
        return False
    svg_text = svg_path.read_text(encoding="utf-8")
    html_doc = (
        "<!DOCTYPE html><html><head><meta charset='utf-8'><style>"
        f"@page {{ size: {width}px {height}px; margin: 0; }}"
        f"html, body {{ margin: 0; padding: 0; width: {width}px; height: {height}px; overflow: hidden; background: #fff; }}"
        f"svg {{ display: block; width: {width}px; height: {height}px; }}"
        f"</style></head><body>{svg_text}</body></html>"
    )
    with tempfile.TemporaryDirectory() as td:
        hp = Path(td) / "fig.html"
        hp.write_text(html_doc, encoding="utf-8")
        subprocess.run(
            [
                browser,
                "--headless=new",
                "--disable-gpu",
                "--no-pdf-header-footer",
                f"--print-to-pdf={pdf_path}",
                hp.resolve().as_uri(),
            ],
            check=True,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
    return True


class VectorCanvas:
    """Dual SVG + native PDF 1.4 vector graphics builder (points, origin top-left)."""

    def __init__(self, width: float, height: float):
        self.w = float(width)
        self.h = float(height)
        self.svg = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
            f'viewBox="0 0 {width} {height}">',
            '<rect width="100%" height="100%" fill="#ffffff"/>',
        ]
        self.pdf_cmds = []

    @staticmethod
    def _hex_to_rgb(color: str):
        c = color.lstrip("#")
        return tuple(int(c[i:i + 2], 16) / 255.0 for i in (0, 2, 4))

    def _py(self, y: float) -> float:
        return self.h - y

    @staticmethod
    def _pdf_escape(text: str) -> str:
        # Map common unicode math glyphs to ASCII-safe fallback for core PDF Helvetica
        repl = {
            "\u2212": "-", "\u2013": "-", "\u2014": "--", "\u00b0": " deg",
            "\u03b1": "alpha", "\u03b2": "beta", "\u03b8": "theta", "\u03c0": "pi",
            "\u03b4": "delta", "\u2264": "<=", "\u2265": ">=", "\u2248": "~",
            "\u223c": "~", "\u00d7": "x", "\u2192": "->", "\u221e": "inf",
            "\u2097": "", "\u2082": "2", "\u00b2": "^2",
        }
        s = text
        for k, v in repl.items():
            s = s.replace(k, v)
        s = s.encode("latin-1", errors="ignore").decode("latin-1")
        return s.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")

    @staticmethod
    def _svg_escape(text: str) -> str:
        return (
            text.replace("&", "&amp;")
            .replace("<", "&lt;")
            .replace(">", "&gt;")
        )

    def rect(self, x, y, w, h, fill=None, stroke=None, stroke_width=1.0, opacity=1.0):
        attrs = []
        if fill:
            attrs.append(f'fill="{fill}"')
            if opacity < 1.0:
                attrs.append(f'fill-opacity="{opacity:.3f}"')
        else:
            attrs.append('fill="none"')
        if stroke:
            attrs.append(f'stroke="{stroke}" stroke-width="{stroke_width:.2f}"')
        self.svg.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" {" ".join(attrs)}/>')

        self.pdf_cmds.append("q")
        py = self._py(y + h)
        if fill:
            r, g, b = self._hex_to_rgb(fill)
            # Blend with white if opacity < 1 for PDF 1.4 compatibility without ExtGState
            if opacity < 1.0:
                r = 1.0 - opacity * (1.0 - r)
                g = 1.0 - opacity * (1.0 - g)
                b = 1.0 - opacity * (1.0 - b)
            self.pdf_cmds.append(f"{r:.4f} {g:.4f} {b:.4f} rg")
        if stroke:
            r, g, b = self._hex_to_rgb(stroke)
            self.pdf_cmds.append(f"{r:.4f} {g:.4f} {b:.4f} RG {stroke_width:.2f} w")
        op = "B" if (fill and stroke) else ("f" if fill else "S")
        self.pdf_cmds.append(f"{x:.2f} {py:.2f} {w:.2f} {h:.2f} re {op}")
        self.pdf_cmds.append("Q")

    def polygon(self, pts, fill, opacity=0.15):
        if len(pts) < 3:
            return
        pstr = " ".join(f"{x:.2f},{y:.2f}" for x, y in pts)
        self.svg.append(f'<polygon points="{pstr}" fill="{fill}" fill-opacity="{opacity:.3f}" stroke="none"/>')

        self.pdf_cmds.append("q")
        r, g, b = self._hex_to_rgb(fill)
        r = 1.0 - opacity * (1.0 - r)
        g = 1.0 - opacity * (1.0 - g)
        b = 1.0 - opacity * (1.0 - b)
        self.pdf_cmds.append(f"{r:.4f} {g:.4f} {b:.4f} rg")
        x0, y0 = pts[0]
        self.pdf_cmds.append(f"{x0:.2f} {self._py(y0):.2f} m")
        for x, y in pts[1:]:
            self.pdf_cmds.append(f"{x:.2f} {self._py(y):.2f} l")
        self.pdf_cmds.append("h f Q")

    def line(self, x1, y1, x2, y2, stroke="#000000", width=1.0, dash=None):
        da = f' stroke-dasharray="{dash}"' if dash else ""
        self.svg.append(
            f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" '
            f'stroke="{stroke}" stroke-width="{width:.2f}"{da}/>'
        )
        r, g, b = self._hex_to_rgb(stroke)
        self.pdf_cmds.append("q")
        self.pdf_cmds.append(f"{r:.4f} {g:.4f} {b:.4f} RG {width:.2f} w")
        if dash:
            dvals = " ".join(dash.replace(",", " ").split())
            self.pdf_cmds.append(f"[{dvals}] 0 d")
        self.pdf_cmds.append(f"{x1:.2f} {self._py(y1):.2f} m {x2:.2f} {self._py(y2):.2f} l S Q")

    def polyline(self, pts, stroke="#000000", width=1.8, dash=None):
        if len(pts) < 2:
            return
        pstr = " ".join(f"{x:.2f},{y:.2f}" for x, y in pts)
        da = f' stroke-dasharray="{dash}"' if dash else ""
        self.svg.append(
            f'<polyline points="{pstr}" fill="none" stroke="{stroke}" '
            f'stroke-width="{width:.2f}" stroke-linejoin="round" stroke-linecap="round"{da}/>'
        )
        r, g, b = self._hex_to_rgb(stroke)
        self.pdf_cmds.append("q")
        self.pdf_cmds.append(f"{r:.4f} {g:.4f} {b:.4f} RG {width:.2f} w 1 J 1 j")
        if dash:
            dvals = " ".join(dash.replace(",", " ").split())
            self.pdf_cmds.append(f"[{dvals}] 0 d")
        x0, y0 = pts[0]
        self.pdf_cmds.append(f"{x0:.2f} {self._py(y0):.2f} m")
        for x, y in pts[1:]:
            self.pdf_cmds.append(f"{x:.2f} {self._py(y):.2f} l")
        self.pdf_cmds.append("S Q")

    def circle(self, cx, cy, r_px, fill="#000000", stroke=None, stroke_width=1.0):
        st = f' stroke="{stroke}" stroke-width="{stroke_width:.2f}"' if stroke else ""
        self.svg.append(f'<circle cx="{cx:.2f}" cy="{cy:.2f}" r="{r_px:.2f}" fill="{fill}"{st}/>')
        # Cubic Bezier approximation of circle in PDF
        k = 0.5522847498 * r_px
        px, py = cx, self._py(cy)
        self.pdf_cmds.append("q")
        rf, gf, bf = self._hex_to_rgb(fill)
        self.pdf_cmds.append(f"{rf:.4f} {gf:.4f} {bf:.4f} rg")
        if stroke:
            rs, gs, bs = self._hex_to_rgb(stroke)
            self.pdf_cmds.append(f"{rs:.4f} {gs:.4f} {bs:.4f} RG {stroke_width:.2f} w")
        self.pdf_cmds.append(f"{px + r_px:.2f} {py:.2f} m")
        self.pdf_cmds.append(f"{px + r_px:.2f} {py + k:.2f} {px + k:.2f} {py + r_px:.2f} {px:.2f} {py + r_px:.2f} c")
        self.pdf_cmds.append(f"{px - k:.2f} {py + r_px:.2f} {px - r_px:.2f} {py + k:.2f} {px - r_px:.2f} {py:.2f} c")
        self.pdf_cmds.append(f"{px - r_px:.2f} {py - k:.2f} {px - k:.2f} {py - r_px:.2f} {px:.2f} {py - r_px:.2f} c")
        self.pdf_cmds.append(f"{px + k:.2f} {py - r_px:.2f} {px + r_px:.2f} {py - k:.2f} {px + r_px:.2f} {py:.2f} c")
        self.pdf_cmds.append(("B" if stroke else "f") + " Q")

    def text(self, x, y, label, size=11, color="#111111", anchor="start", bold=False, rotate=0):
        fw = "bold" if bold else "normal"
        rot_attr = f' transform="rotate({rotate:.1f} {x:.2f} {y:.2f})"' if rotate else ""
        self.svg.append(
            f'<text x="{x:.2f}" y="{y:.2f}" font-family="Times New Roman, Liberation Serif, Georgia, serif" '
            f'font-size="{size}" font-weight="{fw}" fill="{color}" text-anchor="{anchor}"{rot_attr}>'
            f'{self._svg_escape(label)}</text>'
        )
        # PDF text
        pdf_label = self._pdf_escape(label)
        font_tag = "/F2" if bold else "/F1"
        est_w = len(pdf_label) * size * 0.48
        dx = 0.0 if anchor == "start" else (-0.5 * est_w if anchor == "middle" else -est_w)
        r, g, b = self._hex_to_rgb(color)
        px, py = x, self._py(y)
        self.pdf_cmds.append("q")
        self.pdf_cmds.append(f"{r:.4f} {g:.4f} {b:.4f} rg")
        if rotate:
            rad = math.radians(-rotate)
            ca, sa = math.cos(rad), math.sin(rad)
            # Translate to (px, py), rotate, shift by dx
            self.pdf_cmds.append(f"1 0 0 1 {px:.2f} {py:.2f} cm")
            self.pdf_cmds.append(f"{ca:.4f} {sa:.4f} {-sa:.4f} {ca:.4f} 0 0 cm")
            self.pdf_cmds.append(f"BT {font_tag} {size:.1f} Tf {dx:.2f} 0 Td ({pdf_label}) Tj ET")
        else:
            self.pdf_cmds.append(f"BT {font_tag} {size:.1f} Tf {px + dx:.2f} {py:.2f} Td ({pdf_label}) Tj ET")
        self.pdf_cmds.append("Q")

    def text_rich(self, x, y, parts, size=11, color="#111111", anchor="start", bold=False, rotate=0):
        """Render rich text with true sub/superscripts: parts is list of (str, mode)
        where mode in ('n', 'sub', 'sup', 'it')."""
        fw = "bold" if bold else "normal"
        rot_attr = f' transform="rotate({rotate:.1f} {x:.2f} {y:.2f})"' if rotate else ""
        tspans = []
        plain = []
        for s_txt, mode in parts:
            esc = self._svg_escape(s_txt)
            if mode == "sub":
                tspans.append(f'<tspan baseline-shift="sub" font-size="{size*0.72:.1f}">{esc}</tspan>')
                plain.append(f"_{s_txt}")
            elif mode == "sup":
                tspans.append(f'<tspan baseline-shift="super" font-size="{size*0.72:.1f}">{esc}</tspan>')
                plain.append(f"^{s_txt}")
            elif mode == "it":
                tspans.append(f'<tspan font-style="italic">{esc}</tspan>')
                plain.append(s_txt)
            else:
                tspans.append(esc)
                plain.append(s_txt)
        self.svg.append(
            f'<text x="{x:.2f}" y="{y:.2f}" font-family="Times New Roman, Liberation Serif, Georgia, serif" '
            f'font-size="{size}" font-weight="{fw}" fill="{color}" text-anchor="{anchor}"{rot_attr}>'
            + "".join(tspans)
            + "</text>"
        )
        # Native PDF rich text with sub/sup Ts shift
        font_tag = "/F2" if bold else "/F1"
        r, g, b = self._hex_to_rgb(color)
        px, py = x, self._py(y)
        est_w = sum(len(self._pdf_escape(t)) * (size * (0.36 if m in ("sub", "sup") else 0.48)) for t, m in parts)
        dx = 0.0 if anchor == "start" else (-0.5 * est_w if anchor == "middle" else -est_w)
        self.pdf_cmds.append("q")
        self.pdf_cmds.append(f"{r:.4f} {g:.4f} {b:.4f} rg")
        if rotate:
            rad = math.radians(-rotate)
            ca, sa = math.cos(rad), math.sin(rad)
            self.pdf_cmds.append(f"1 0 0 1 {px:.2f} {py:.2f} cm")
            self.pdf_cmds.append(f"{ca:.4f} {sa:.4f} {-sa:.4f} {ca:.4f} 0 0 cm")
            self.pdf_cmds.append(f"BT {dx:.2f} 0 Td")
        else:
            self.pdf_cmds.append(f"BT {px + dx:.2f} {py:.2f} Td")
        for s_txt, mode in parts:
            pl = self._pdf_escape(s_txt)
            if mode == "sub":
                self.pdf_cmds.append(f"{font_tag} {size*0.72:.1f} Tf {-size*0.22:.2f} Ts ({pl}) Tj 0 Ts")
            elif mode == "sup":
                self.pdf_cmds.append(f"{font_tag} {size*0.72:.1f} Tf {size*0.36:.2f} Ts ({pl}) Tj 0 Ts")
            else:
                self.pdf_cmds.append(f"{font_tag} {size:.1f} Tf 0 Ts ({pl}) Tj")
        self.pdf_cmds.append("ET Q")

    def save(self, svg_path: Path, pdf_path: Path):
        svg_path.write_text("\n".join(self.svg) + "\n</svg>\n", encoding="utf-8")
        if _svg_to_exact_vector_pdf(svg_path, pdf_path, self.w, self.h):
            return

        stream = ("\n".join(self.pdf_cmds) + "\n").encode("latin-1")
        objs = [
            b"1 0 obj\n<< /Type /Catalog /Pages 2 0 R >>\nendobj\n",
            b"2 0 obj\n<< /Type /Pages /Kids [3 0 R] /Count 1 >>\nendobj\n",
            (
                f"3 0 obj\n<< /Type /Page /Parent 2 0 R /MediaBox [0 0 {self.w:.2f} {self.h:.2f}] "
                f"/Resources << /Font << /F1 4 0 R /F2 5 0 R >> >> /Contents 6 0 R >>\nendobj\n"
            ).encode("latin-1"),
            b"4 0 obj\n<< /Type /Font /Subtype /Type1 /BaseFont /Times-Roman >>\nendobj\n",
            b"5 0 obj\n<< /Type /Font /Subtype /Type1 /BaseFont /Times-Bold >>\nendobj\n",
            (
                f"6 0 obj\n<< /Length {len(stream)} >>\nstream\n".encode("latin-1")
                + stream
                + b"endstream\nendobj\n"
            ),
        ]
        parts = [b"%PDF-1.4\n%\xe2\xe3\xcf\xd3\n"]
        offsets = []
        for obj in objs:
            offsets.append(sum(len(p) for p in parts))
            parts.append(obj)
        xref_pos = sum(len(p) for p in parts)
        xref = [f"xref\n0 {len(objs) + 1}\n0000000000 65535 f \n".encode("latin-1")]
        for off in offsets:
            xref.append(f"{off:010d} 00000 n \n".encode("latin-1"))
        trailer = (
            f"trailer\n<< /Size {len(objs) + 1} /Root 1 0 R >>\n"
            f"startxref\n{xref_pos}\n%%EOF\n"
        ).encode("latin-1")
        pdf_path.write_bytes(b"".join(parts + xref + [trailer]))


def build_fig1(data: dict, fig_dir: Path):
    """Fig 1: F_s(A_2), F_s(Z^2), and rhombic-arc minimizer on s in [13, 24]."""
    W, H = 640, 400
    ml, mr, mt, mb = 74, 28, 36, 56
    pw, ph = W - ml - mr, H - mt - mb
    xmin, xmax = 13.0, 24.0
    ymin, ymax = -4.65, -2.85

    def sx(x): return ml + (x - xmin) / (xmax - xmin) * pw
    def sy(y): return mt + (ymax - y) / (ymax - ymin) * ph

    c = VectorCanvas(W, H)

    # Shaded failure region s > s_arc (rhombic-arc competing branch)
    obs = data["numerical_observations"]
    certs = data["certificates"]
    s_arc = obs["s_arc"]
    s_z2 = certs["theorem2"]["s_Z2_mid"]
    s_loc = certs["theorem1"]["s_local_mid"]
    c.rect(sx(s_arc), mt, sx(xmax) - sx(s_arc), ph, fill="#fee2e2", opacity=0.45)

    # Grid lines
    for xv in range(13, 25):
        c.line(sx(xv), mt, sx(xv), mt + ph, stroke="#e5e7eb", width=0.8)
    for k in range(0, 10):
        yv = -4.6 + 0.2 * k
        if ymin <= yv <= ymax:
            c.line(ml, sy(yv), ml + pw, sy(yv), stroke="#e5e7eb", width=0.8)

    # Reference horizontal line y = -4
    c.line(ml, sy(-4.0), ml + pw, sy(-4.0), stroke="#6b7280", width=1.1, dash="4 3")
    c.text_rich(ml + 6, sy(-4.0) - 5, [("Asymptotic bound ", "n"), ("F", "it"), ("s", "sub"), ("(Z", "n"), ("2", "sup"), (") < \u22124", "n")], size=9.5, color="#4b5563")

    # Vertical threshold markers
    c.line(sx(s_arc), mt, sx(s_arc), mt + ph, stroke="#b91c1c", width=1.2, dash="5 3")
    c.line(sx(s_z2), mt, sx(s_z2), mt + ph, stroke="#1d4ed8", width=1.0, dash="2 2")

    # Plot curves
    pts = obs["fig1_data"]
    c.polyline([(sx(p["s"]), sy(p["F_A2"])) for p in pts], stroke="#dc2626", width=2.2)
    c.polyline([(sx(p["s"]), sy(p["F_Z2"])) for p in pts], stroke="#2563eb", width=2.1, dash="7 3")
    c.polyline([(sx(p["s"]), sy(p["F_arc_min"])) for p in pts], stroke="#047857", width=2.4)

    # Key points
    f_arc = obs["F_at_s_arc"]
    c.circle(sx(s_arc), sy(f_arc), 4.0, fill="#b91c1c", stroke="#ffffff", stroke_width=1.0)
    f_cross = -4.1074
    for i in range(len(pts) - 1):
        if pts[i]["s"] <= s_z2 <= pts[i + 1]["s"]:
            t = (s_z2 - pts[i]["s"]) / (pts[i + 1]["s"] - pts[i]["s"])
            f_cross = pts[i]["F_A2"] + t * (pts[i + 1]["F_A2"] - pts[i]["F_A2"])
            break
    c.circle(sx(s_z2), sy(f_cross), 4.0, fill="#1d4ed8", stroke="#ffffff", stroke_width=1.0)

    # Annotations
    c.text_rich(sx(s_arc) - 6, mt + 18, [("s", "it"), ("arc", "sub"), (" \u2248 14.888", "n")], size=10, color="#991b1b", anchor="end", bold=True)
    c.text(sx(s_arc) - 6, mt + 31, "(rhombic-arc crossing)", size=8.8, color="#991b1b", anchor="end")
    c.text_rich(sx(s_z2) + 6, mt + 18, [("s", "it"), ("Z\u00b2", "sub"), (" \u2248 15.869", "n")], size=10, color="#1e40af", anchor="start", bold=True)
    c.text_rich(sx(s_z2) + 6, mt + 31, [("s", "it"), ("loc", "sub"), (" \u2248 15.885", "n")], size=9.5, color="#1e40af", anchor="start")
    c.text(sx(20.4), sy(-3.14), "Conjecture 1.3 FAILS", size=10.5, color="#991b1b", anchor="middle", bold=True)

    # Axes frame & ticks
    c.rect(ml, mt, pw, ph, stroke="#111827", stroke_width=1.2)
    for xv in range(13, 25):
        c.line(sx(xv), mt + ph, sx(xv), mt + ph + 5, stroke="#111827", width=1.0)
        c.text(sx(xv), mt + ph + 18, str(xv), size=10.5, anchor="middle")
    for k in range(0, 10):
        yv = -4.6 + 0.2 * k
        if ymin <= yv <= ymax:
            c.line(ml - 5, sy(yv), ml, sy(yv), stroke="#111827", width=1.0)
            c.text(ml - 9, sy(yv) + 3.5, f"{yv:.1f}", size=10.5, anchor="end")

    # Axis labels & title
    c.text_rich(ml + pw / 2, H - 14, [("Exponent ", "n"), ("s", "it")], size=12, anchor="middle", bold=True)
    c.text_rich(20, mt + ph / 2, [("Derivative functional ", "n"), ("F", "it"), ("s", "sub"), ("(", "n"), ("L", "it"), (")", "n")], size=12, anchor="middle", bold=True, rotate=-90)
    c.text_rich(ml + pw / 2, 20, [("Breakdown of Triangular Optimality for ", "n"), ("F", "it"), ("s", "sub"), ("(", "n"), ("L", "it"), (") on Unit-Density 2D Lattices", "n")], size=12.5, anchor="middle", bold=True)

    # Legend box (bottom-right)
    lx, ly, lw, lh = sx(18.5), sy(-4.15), 204, 68
    c.rect(lx, ly, lw, lh, fill="#ffffff", stroke="#374151", stroke_width=0.9, opacity=0.96)
    c.line(lx + 10, ly + 16, lx + 34, ly + 16, stroke="#dc2626", width=2.2)
    c.text_rich(lx + 42, ly + 20, [("Triangular lattice ", "n"), ("F", "it"), ("s", "sub"), ("(A", "n"), ("2", "sub"), (")", "n")], size=10)
    c.line(lx + 10, ly + 35, lx + 34, ly + 35, stroke="#2563eb", width=2.1, dash="7 3")
    c.text_rich(lx + 42, ly + 39, [("Square lattice ", "n"), ("F", "it"), ("s", "sub"), ("(Z", "n"), ("2", "sup"), (")", "n")], size=10)
    c.line(lx + 10, ly + 54, lx + 34, ly + 54, stroke="#047857", width=2.4)
    c.text_rich(lx + 42, ly + 58, [("Rhombic-arc min (|", "n"), ("z", "it"), ("| = 1)", "n")], size=10)

    c.save(fig_dir / "fig1_energy_curves.svg", fig_dir / "fig1_energy_curves.pdf")


def build_fig2(data: dict, fig_dir: Path):
    """Fig 2: Two-panel plot: (a) rhombic-arc minimizer angle theta_arc(s) showing competing-branch jump;
    (b) log-scale comparison with heuristic shear scaling sqrt((s ln 2 - 2) 2^(-s/2))."""
    W, H = 720, 340
    c = VectorCanvas(W, H)
    obs = data["numerical_observations"]

    # Panel (a) left
    ml1, mt1, pw1, ph1 = 62, 42, 275, 240
    xmin1, xmax1 = 14.0, 40.0
    ymin1, ymax1 = 58.0, 92.0
    def sx1(x): return ml1 + (x - xmin1) / (xmax1 - xmin1) * pw1
    def sy1(y): return mt1 + (ymax1 - y) / (ymax1 - ymin1) * ph1

    for xv in [15, 20, 25, 30, 35, 40]:
        c.line(sx1(xv), mt1, sx1(xv), mt1 + ph1, stroke="#e5e7eb", width=0.8)
    for yv in [60, 65, 70, 75, 80, 85, 90]:
        c.line(ml1, sy1(yv), ml1 + pw1, sy1(yv), stroke="#e5e7eb", width=0.8)

    c.line(ml1, sy1(90.0), ml1 + pw1, sy1(90.0), stroke="#2563eb", width=1.0, dash="4 3")
    c.line(ml1, sy1(60.0), ml1 + pw1, sy1(60.0), stroke="#dc2626", width=1.0, dash="4 3")

    s_arc = obs["s_arc"]
    th_arc = obs["theta_arc_deg"]
    pts2 = obs["fig2_data"]
    pre = [(sx1(p["s"]), sy1(60.0)) for p in pts2 if p["s"] < s_arc] + [(sx1(s_arc), sy1(60.0))]
    post = [(sx1(s_arc), sy1(th_arc))] + [(sx1(p["s"]), sy1(p["theta_deg"])) for p in pts2 if p["s"] >= s_arc]

    c.polyline(pre, stroke="#dc2626", width=2.3)
    c.line(sx1(s_arc), sy1(60.0), sx1(s_arc), sy1(th_arc), stroke="#991b1b", width=1.4, dash="3 2")
    c.polyline(post, stroke="#047857", width=2.3)
    c.circle(sx1(s_arc), sy1(60.0), 3.6, fill="#ffffff", stroke="#dc2626", stroke_width=1.6)
    c.circle(sx1(s_arc), sy1(th_arc), 3.6, fill="#047857", stroke="#ffffff", stroke_width=1.0)

    c.text(sx1(16.0), sy1(65.0), "Arc branch jump", size=9.3, color="#991b1b", bold=True)
    c.text(sx1(16.0), sy1(62.2), "60\u00b0 \u2192 69.18\u00b0", size=9.5, color="#991b1b")
    c.text_rich(sx1(39.2), sy1(90.5), [("Z", "n"), ("2", "sup"), (" limit (90\u00b0)", "n")], size=9, color="#1d4ed8", anchor="end")
    c.text_rich(sx1(39.2), sy1(60.8), [("A", "n"), ("2", "sub"), (" (60\u00b0)", "n")], size=9, color="#dc2626", anchor="end")

    c.rect(ml1, mt1, pw1, ph1, stroke="#111827", stroke_width=1.1)
    for xv in [15, 20, 25, 30, 35, 40]:
        c.line(sx1(xv), mt1 + ph1, sx1(xv), mt1 + ph1 + 4, stroke="#111827", width=1.0)
        c.text(sx1(xv), mt1 + ph1 + 16, str(xv), size=10, anchor="middle")
    for yv in [60, 65, 70, 75, 80, 85, 90]:
        c.line(ml1 - 4, sy1(yv), ml1, sy1(yv), stroke="#111827", width=1.0)
        c.text(ml1 - 7, sy1(yv) + 3.5, f"{yv}\u00b0", size=9.5, anchor="end")

    c.text_rich(ml1 + pw1 / 2, H - 14, [("Exponent ", "n"), ("s", "it")], size=11, anchor="middle", bold=True)
    c.text_rich(18, mt1 + ph1 / 2, [("Rhombic-arc angle \u03b8", "n"), ("arc", "sub"), ("(", "n"), ("s", "it"), (")", "n")], size=11, anchor="middle", bold=True, rotate=-90)
    c.text(ml1 + pw1 / 2, 24, "(a) Rhombic-Arc Branch Crossing", size=11.5, anchor="middle", bold=True)

    # Panel (b) right: log10(delta_arc) vs s for s in [15, 40]
    ml2, mt2, pw2, ph2 = 424, 42, 272, 240
    xmin2, xmax2 = 15.0, 40.0
    ymin2, ymax2 = -2.5, -0.4  # log10 scale
    def sx2(x): return ml2 + (x - xmin2) / (xmax2 - xmin2) * pw2
    def sy2(y): return mt2 + (ymax2 - y) / (ymax2 - ymin2) * ph2

    for xv in [15, 20, 25, 30, 35, 40]:
        c.line(sx2(xv), mt2, sx2(xv), mt2 + ph2, stroke="#e5e7eb", width=0.8)
    for yv in [-2.5, -2.0, -1.5, -1.0, -0.5]:
        c.line(ml2, sy2(yv), ml2 + pw2, sy2(yv), stroke="#e5e7eb", width=0.8)

    valid = [p for p in pts2 if p["delta_num"] is not None and p["s"] >= 15.0]
    c.polyline([(sx2(p["s"]), sy2(math.log10(p["delta_num"]))) for p in valid], stroke="#047857", width=2.3)
    c.polyline([(sx2(p["s"]), sy2(math.log10(p["delta_heur"]))) for p in valid], stroke="#d97706", width=2.0, dash="6 3")

    for row in obs["arc_table"]:
        if row["s"] in (16, 20, 25, 30, 35, 40):
            c.circle(sx2(row["s"]), sy2(math.log10(row["delta_num"])), 3.3, fill="#047857", stroke="#ffffff", stroke_width=0.9)

    c.rect(ml2, mt2, pw2, ph2, stroke="#111827", stroke_width=1.1)
    for xv in [15, 20, 25, 30, 35, 40]:
        c.line(sx2(xv), mt2 + ph2, sx2(xv), mt2 + ph2 + 4, stroke="#111827", width=1.0)
        c.text(sx2(xv), mt2 + ph2 + 16, str(xv), size=10, anchor="middle")
    for yv, exp_str in [(-2.5, "\u22122.5"), (-2.0, "\u22122.0"), (-1.5, "\u22121.5"), (-1.0, "\u22121.0"), (-0.5, "\u22120.5")]:
        c.line(ml2 - 4, sy2(yv), ml2, sy2(yv), stroke="#111827", width=1.0)
        c.text_rich(ml2 - 7, sy2(yv) + 3.5, [("10", "n"), (exp_str, "sup")], size=9.2, anchor="end")

    # Legend in Panel (b)
    lx, ly, lw, lh = ml2 + 10, mt2 + ph2 - 52, 178, 44
    c.rect(lx, ly, lw, lh, fill="#ffffff", stroke="#374151", stroke_width=0.8, opacity=0.96)
    c.line(lx + 8, ly + 15, lx + 28, ly + 15, stroke="#047857", width=2.3)
    c.text_rich(lx + 34, ly + 18.5, [("Arc scan \u03b4", "n"), ("arc", "sub"), (" = \u03c0/2 \u2212 \u03b8", "n"), ("arc", "sub"), ("(", "n"), ("s", "it"), (")", "n")], size=9.0)
    c.line(lx + 8, ly + 32, lx + 28, ly + 32, stroke="#d97706", width=2.0, dash="6 3")
    c.text_rich(lx + 34, ly + 35.5, [("Heuristic scaling \u03b4", "n"), ("heur", "sub"), ("(", "n"), ("s", "it"), (")", "n")], size=9.0)

    c.text_rich(ml2 + pw2 / 2, H - 14, [("Exponent ", "n"), ("s", "it")], size=11, anchor="middle", bold=True)
    c.text_rich(366, mt2 + ph2 / 2, [("Shear angle \u03b4", "n"), ("arc", "sub"), (" (rad, log scale)", "n")], size=10.5, anchor="middle", bold=True, rotate=-90)
    c.text_rich(ml2 + pw2 / 2, 24, [("(b) Exponential Approach to Z", "n"), ("2", "sup"), (" Saddle", "n")], size=11.5, anchor="middle", bold=True)

    c.save(fig_dir / "fig2_rhombic_angle.svg", fig_dir / "fig2_rhombic_angle.pdf")


def build_fig3(data: dict, fig_dir: Path):
    """Fig 3: Rhombic-arc failure diagram in the (beta, alpha) exponent plane for V_{alpha,beta} >= 1."""
    W, H = 640, 420
    ml, mr, mt, mb = 70, 28, 38, 56
    pw, ph = W - ml - mr, H - mt - mb
    xmin, xmax = 4.0, 20.0
    ymin, ymax = 4.0, 52.0

    def sx(x): return ml + (x - xmin) / (xmax - xmin) * pw
    def sy(y): return mt + (ymax - y) / (ymax - ymin) * ph

    c = VectorCanvas(W, H)
    obs = data["numerical_observations"]

    # Lower unphysical region alpha <= beta
    c.polygon([(sx(4), sy(4)), (sx(20), sy(20)), (sx(20), sy(4))], fill="#e5e7eb", opacity=0.75)

    # Shaded failure regions using sign-bracketed boundary points (skip None points cleanly)
    bnd = obs["fig3_boundary_arc_scan"]
    # Above alpha_rhom: red tint (exploratory rhombic-arc failure locus)
    rhom_poly = [
        (sx(p["beta"]), sy(min(ymax, p["alpha_rhom"])))
        for p in bnd
        if p["alpha_rhom"] is not None and p["beta"] <= xmax
    ]
    if rhom_poly:
        rhom_poly += [(sx(xmax), sy(ymax)), (rhom_poly[0][0], sy(ymax))]
        c.polygon(rhom_poly, fill="#fecaca", opacity=0.45)

    # Above alpha_Z2: deeper blue-red overlap tint (Z^2 failure locus)
    z2_poly = [
        (sx(p["beta"]), sy(min(ymax, p["alpha_Z2"])))
        for p in bnd
        if p["alpha_Z2"] is not None and p["beta"] <= xmax
    ]
    if z2_poly:
        z2_poly += [(sx(xmax), sy(ymax)), (z2_poly[0][0], sy(ymax))]
        c.polygon(z2_poly, fill="#93c5fd", opacity=0.35)

    # Grid lines
    for xv in range(4, 21, 2):
        c.line(sx(xv), mt, sx(xv), mt + ph, stroke="#e5e7eb", width=0.8)
    for yv in range(10, 55, 5):
        c.line(ml, sy(yv), ml + pw, sy(yv), stroke="#e5e7eb", width=0.8)

    # Diagonal alpha = beta and ray alpha = 2*beta
    c.line(sx(4), sy(4), sx(20), sy(20), stroke="#4b5563", width=1.2)
    c.line(sx(4), sy(8), sx(20), sy(40), stroke="#6b7280", width=1.1, dash="4 3")
    c.text(sx(19.5), sy(40.8), "\u03b1 = 2\u03b2", size=9.5, color="#4b5563", anchor="end")

    # Boundary curves clipped cleanly to top border y = ymax (skip None points)
    def clip_curve(key):
        pts_out = []
        valid_bnd = [p for p in bnd if p[key] is not None]
        for i, p in enumerate(valid_bnd):
            b_cur, a_cur = p["beta"], p[key]
            if a_cur <= ymax:
                if i > 0 and valid_bnd[i - 1][key] > ymax:
                    b_prev, a_prev = valid_bnd[i - 1]["beta"], valid_bnd[i - 1][key]
                    t = (ymax - a_prev) / (a_cur - a_prev)
                    b_cross = b_prev + t * (b_cur - b_prev)
                    pts_out.append((sx(b_cross), sy(ymax)))
                pts_out.append((sx(b_cur), sy(a_cur)))
        return pts_out

    rhom_pts = clip_curve("alpha_rhom")
    z2_pts = clip_curve("alpha_Z2")
    c.polyline(rhom_pts, stroke="#b91c1c", width=2.4)
    c.polyline(z2_pts, stroke="#1d4ed8", width=2.2, dash="7 3")

    # Vertical guide at classical van der Waals beta = 6
    c.line(sx(6.0), sy(6.0), sx(6.0), sy(ymax), stroke="#9ca3af", width=0.9, dash="2 2")

    # Key exponent points
    for a in [12, 14, 16, 18, 20, 22, 24]:
        c.circle(sx(6.0), sy(a), 3.1, fill="#047857", stroke="#ffffff", stroke_width=0.7)
    highlights = [
        (6.0, 32.0, "(32, 6)", "#b91c1c", 6, 4),
        (6.0, 44.0, "(44, 6)", "#1d4ed8", 6, 4),
        (12.0, 24.0, "(24, 12)", "#1d4ed8", 7, 4),
        (15.0, 17.0, "(17, 15)", "#1d4ed8", 7, -4),
    ]
    for b_v, a_v, lbl, col, dx, dy in highlights:
        c.circle(sx(b_v), sy(a_v), 4.2, fill=col, stroke="#ffffff", stroke_width=1.0)
        c.text(sx(b_v) + dx, sy(a_v) + dy, lbl, size=9.5, color=col, bold=True)

    c.text(sx(6.0) + 6, sy(12.0) + 3, "(12, 6)", size=9.0, color="#047857", bold=True)
    c.text(sx(6.0) + 6, sy(24.0) + 3, "(24, 6)", size=9.0, color="#047857", bold=True)

    # Region labels (zero overlap with legend or curves)
    c.text(sx(10.2), sy(16.0), "Exploratory region", size=10.0, color="#065f46", anchor="middle", bold=True)
    c.text(sx(10.2), sy(13.4), "(green dots: B\u00e9termin 2023)", size=8.3, color="#065f46", anchor="middle")
    c.text_rich(sx(13.5), sy(36.0), [("V", "it"), ("\u03b1,\u03b2", "sub"), (" < 1  (Criterion ", "n"), ("V", "it"), ("\u03b1,\u03b2", "sub"), (" \u2265 1 FAILS)", "n")], size=10.2, color="#1e3a8a", anchor="middle", bold=True)
    c.text_rich(sx(13.5), sy(33.2), [("Z", "n"), ("2", "sup"), (" and rhombic lattices beat A", "n"), ("2", "sub"), (" at ", "n"), ("V", "it"), (" = 1", "n")], size=9.4, color="#1e3a8a", anchor="middle")
    c.text(sx(15.0), sy(8.8), "Unphysical (\u03b1 \u2264 \u03b2)", size=10, color="#4b5563", anchor="middle")

    # Mark s_arc on diagonal cleanly below the diagonal
    s_arc = obs["s_arc"]
    c.circle(sx(s_arc), sy(s_arc), 4.0, fill="#b91c1c", stroke="#ffffff", stroke_width=1.0)
    c.line(sx(s_arc), sy(s_arc) + 4, sx(s_arc) + 6, sy(s_arc) + 17, stroke="#991b1b", width=0.9)
    c.text_rich(sx(s_arc) + 8, sy(s_arc) + 24, [("s", "it"), ("arc", "sub"), (" \u2248 14.89", "n")], size=9.0, color="#991b1b", anchor="start", bold=True)

    # Frame & ticks
    c.rect(ml, mt, pw, ph, stroke="#111827", stroke_width=1.2)
    for xv in range(4, 21, 2):
        c.line(sx(xv), mt + ph, sx(xv), mt + ph + 5, stroke="#111827", width=1.0)
        c.text(sx(xv), mt + ph + 18, str(xv), size=10.5, anchor="middle")
    for yv in range(5, 55, 5):
        if ymin <= yv <= ymax:
            c.line(ml - 5, sy(yv), ml, sy(yv), stroke="#111827", width=1.0)
            c.text(ml - 9, sy(yv) + 3.5, str(yv), size=10.5, anchor="end")

    # Legend (top-right inside)
    lx, ly, lw, lh = sx(11.4), mt + 10, 224, 52
    c.rect(lx, ly, lw, lh, fill="#ffffff", stroke="#374151", stroke_width=0.9, opacity=0.96)
    c.line(lx + 10, ly + 17, lx + 34, ly + 17, stroke="#b91c1c", width=2.4)
    c.text_rich(lx + 42, ly + 21, [("Rhombic-arc scan: ", "n"), ("Q", "it"), ("arc", "sub"), (" = \u03b1/\u03b2", "n")], size=9.3)
    c.line(lx + 10, ly + 36, lx + 34, ly + 36, stroke="#1d4ed8", width=2.2, dash="7 3")
    c.text_rich(lx + 42, ly + 40, [("Square lattice: ", "n"), ("Q", "it"), ("(Z", "n"), ("2", "sup"), (") = \u03b1/\u03b2", "n")], size=9.3)

    c.text(ml + pw / 2, H - 14, "Attractive exponent \u03b2", size=12, anchor="middle", bold=True)
    c.text(20, mt + ph / 2, "Repulsive exponent \u03b1", size=12, anchor="middle", bold=True, rotate=-90)
    c.text_rich(ml + pw / 2, 22, [("Failure Diagram of the Quotient Criterion ", "n"), ("Q", "it"), ("\u03b1,\u03b2", "sub"), ("(", "n"), ("L", "it"), (") \u2265 \u03b1/\u03b2 (", "n"), ("V", "it"), ("\u03b1,\u03b2", "sub"), (" \u2265 1)", "n")], size=11.8, anchor="middle", bold=True)

    c.save(fig_dir / "fig3_phase_diagram.svg", fig_dir / "fig3_phase_diagram.pdf")


def main():
    root = Path(__file__).resolve().parent.parent
    res_path = root / "code" / "results.json"
    fig_dir = root / "paper" / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    data = json.loads(res_path.read_text(encoding="utf-8"))

    build_fig1(data, fig_dir)
    build_fig2(data, fig_dir)
    build_fig3(data, fig_dir)
    print(f"Generated 3 vector figures (SVG + PDF) in {fig_dir}")


if __name__ == "__main__":
    main()
