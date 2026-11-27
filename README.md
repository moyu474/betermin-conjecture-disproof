# Disproof of Bétermin's Conjecture on the 2D Epstein Zeta Derivative Functional

**反驳 Bétermin (2023, *Journal of Physics A*) 关于二维 Epstein Zeta 导数泛函的猜想与陡峭 Lennard–Jones 势的三角晶格最优性崩溃**

---

> **Rendering note / 渲染说明:** GitHub's Markdown pipeline applies emphasis parsing to underscores before it extracts `$...$` math, so subscripts like `\mathsf{A}_2` can lose their `_` and a few formulas below may fall back to raw TeX in the browser. The authoritative typeset version is [`paper/paper_preview.pdf`](paper/paper_preview.pdf); a single-file browser edition is [`preview/paper_preview.html`](preview/paper_preview.html). Cloning and reading `paper/main.tex` is unaffected.

## Overview / 概述

This repository contains a complete, publication-ready mathematical physics paper, rigorous 50-digit analytical certificates, and zero-dependency verification and figure-generation code disproving **Conjecture 1** of:

> Laurent Bétermin, *"Optimality of the triangular lattice for Lennard–Jones type lattice energies: a computer-assisted method"*, ***Journal of Physics A: Mathematical and Theoretical***, **56**(14), 145204 (2023), [`arXiv:2104.09795v3`](https://arxiv.org/abs/2104.09795), DOI: [`10.1088/1751-8121/acc21d`](https://doi.org/10.1088/1751-8121/acc21d).

Conjecture 1 asserted that for all $s > 2$, the unit-density triangular lattice $\mathsf{A}_2$ is the unique minimizer among 2D unit-density Bravais lattices of
$$\mathcal{F}_s(L) := -\sideset{}{'}\sum_{p \in L} \frac{s\log|p| + 1}{|p|^s} = s\,\partial_s \zeta_L(s) - \zeta_L(s),$$
equivalently that $\mathcal{Q}_{\alpha,\beta}(L) := \frac{\zeta_L(\alpha)-\zeta_{\mathsf{A}_2}(\alpha)}{\zeta_L(\beta)-\zeta_{\mathsf{A}_2}(\beta)} > \frac{\alpha}{\beta}$ holds for all $2 < \beta < \alpha$ and all unit-density lattices $L \neq \mathsf{A}_2$.

---

## Main Results / 核心定理

1. **Theorem 1 (Three-line computer-free local disproof & exact threshold $s_{\mathrm{loc}}$):**
   Using the hyperbolic Laplacian eigenvalue equation for real-analytic Eisenstein series,
   $$\Delta_{\mathbb{H}} \mathcal{F}_s(L_z) = \frac{s^2}{4}\sideset{}{'}\sum_{p \in L_z} \frac{1 - (s - 2)\log|p|}{|p|^s}, \qquad \operatorname{Hess}\mathcal{F}_s(z_0) = \frac{2}{3}\,\Delta_{\mathbb{H}}\mathcal{F}_s(\mathsf{A}_2)\,I_2.$$
   For every $s > 2 + \frac{4}{\ln(4/3)} \approx 15.904238$, **every term** is strictly negative, so $\mathsf{A}_2$ is a **strict local maximizer**. Certified local threshold:
   $$s_{\mathrm{loc}} \in (15.88472999430674,\; 15.88472999430679).$$

2. **Theorem 2 (Analytical global disproof via $\mathbb{Z}^2$):**
   For all $s > 2$, $\mathcal{F}_s(\mathbb{Z}^2) < -4$ and $s \mapsto \mathcal{F}_s(\mathsf{A}_2)$ is strictly increasing toward $0$. A single-shell Voronoi–Stieltjes bound at $s = 17$ proves $-\mathcal{F}_{17}(\mathsf{A}_2) \le 3.9334 < 4$, hence $\mathcal{F}_s(\mathbb{Z}^2) < -4 < \mathcal{F}_s(\mathsf{A}_2)$ for all $s \ge 17$ (extended analytically to all $s \ge 16$ via three shells). Certified crossing:
   $$s_{\mathbb{Z}^2} \in (15.86947892641648,\; 15.86947892641661).$$

3. **Theorem 3 (Saddle instability of $\mathbb{Z}^2$, first-order rhombic transition, & large-$s$ asymptotics):**
   For all $s \ge 8$, $\partial_{xx}\mathcal{F}_s(\mathbb{Z}^2) < 0 < \partial_{yy}\mathcal{F}_s(\mathbb{Z}^2)$, so $\mathbb{Z}^2$ is always a saddle point. Global optimality of $\mathsf{A}_2$ breaks down earlier via a **first-order rhombic transition** at $s_{\mathrm{global}} \approx 14.888016$ ($\theta_c \approx 69.178^\circ$), and as $s \to \infty$ the optimal rhombic shear angle obeys
   $$\frac{\pi}{2} - \theta^*(s) \;\sim\; \sqrt{(s\ln 2 - 2)\,2^{-s/2}}.$$

4. **Theorem 4 (Universal failure of $\mathcal{Q}_{\alpha,\beta}(L) > \alpha/\beta$ for every fixed $\beta > 2$):**
   The quotient inequality fails for all $16 \le \beta < \alpha$ via $\mathbb{Z}^2$, and for **every** fixed attractive exponent $\beta > 2$ once $\alpha$ is sufficiently large (including classical van der Waals $\beta = 6$: failing at $\alpha = 32$ via a rhombic lattice and $\alpha = 44$ via $\mathbb{Z}^2$, as well as $2:1$ Mie potentials $(22,11)$ and $(24,12)$).

5. **Theorem 5 (Hard-disk upper bound on $V_{\alpha,\beta}$):**
   Along every steep-potential ray $\alpha = \gamma\beta$ ($\gamma > 1$), $\limsup_{\beta\to\infty} V_{\gamma\beta,\beta} \le \frac{\sqrt{3}}{2} < 1$, because at any covolume $V \in (\frac{\sqrt{3}}{2}, 1]$ the rhombic lattice $\sqrt{V}L_{\arcsin V}$ places four nearest neighbors at the well bottom $r = 1$ while all vectors of $\sqrt{V}\mathsf{A}_2$ escape outside the well.

---

## Repository Layout / 仓库结构

- [`paper/main.tex`](paper/main.tex) — Complete publication-ready LaTeX manuscript (compatible with `pdflatex` + `bibtex` and direct arXiv upload).
- [`paper/references.bib`](paper/references.bib) — Verified BibTeX bibliography.
- [`paper/figures/`](paper/figures/) — Publication-grade vector figures in native PDF, SVG, and 2× PNG formats:
  - `fig1_energy_curves.{pdf,svg,png}`
  - `fig2_rhombic_angle.{pdf,svg,png}`
  - `fig3_phase_diagram.{pdf,svg,png}`
- [`paper/paper_preview.pdf`](paper/paper_preview.pdf) — Ready-to-read compiled PDF edition of the full manuscript with typeset mathematics and embedded vector figures.
- [`code/verify_all_theorems.py`](code/verify_all_theorems.py) — Zero-dependency Python 3 (stdlib only) 50-digit verification & certificate script.
- [`code/generate_figures.py`](code/generate_figures.py) — Zero-dependency Python 3 vector SVG + PDF figure generator.
- [`code/results.json`](code/results.json) — Machine-verified numerical data shared by the manuscript and figures.
- [`preview/paper_preview.html`](preview/paper_preview.html) — Self-contained single-file HTML preview of the manuscript (KaTeX renders the mathematics from a CDN); open it directly in a browser to read the paper without a LaTeX toolchain.
- [`preview/build_preview_pdf.py`](preview/build_preview_pdf.py) — Zero-dependency generator that produces the preview HTML and PDF from `paper/main.tex`.
- [`LICENSE`](LICENSE) — Code under MIT, manuscript/figures/data under CC BY 4.0.

---

## Citation / 引用

If you use this material, please cite the repository together with the arXiv preprint of the manuscript once it is posted. The manuscript's `\author` field is intentionally left as a placeholder and should be filled in by the authors before submission.

---

## Reproduction & Compilation / 复现与编译

Run the 50-digit rigorous audit and regenerate all figures (Python 3 standard library only, no third-party packages required):

```bash
python3 code/verify_all_theorems.py
python3 code/generate_figures.py
```

Compile the LaTeX manuscript into a journal PDF (e.g. locally with TeX Live or by uploading `paper/` to Overleaf / arXiv):

```bash
cd paper
pdflatex main.tex
bibtex main
pdflatex main.tex
pdflatex main.tex
```
