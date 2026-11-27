# Disproof of Bétermin's Conjecture on the 2D Epstein Zeta Derivative Functional

**反驳 Bétermin (2023, *Journal of Physics A*) 关于二维 Epstein Zeta 导数泛函的猜想与陡峭 Lennard–Jones 势的三角晶格最优性崩溃**

> **Author / 作者:** Dajun Sun (Yangzhou University) · ORCID: [`0009-0003-4017-4419`](https://orcid.org/0009-0003-4017-4419) · Zenodo DOI: [`10.5281/zenodo.24585656`](https://doi.org/10.5281/zenodo.24585656)
>
> **Read the paper online / 在线阅读论文:** [GitHub Pages (HTML + KaTeX)](https://moyu474.github.io/betermin-conjecture-disproof/) · [Compiled PDF (`paper/paper_preview.pdf`)](paper/paper_preview.pdf) · [LaTeX Source (`paper/main.tex`)](paper/main.tex)

---

## Overview / 概述

This repository contains a complete mathematical physics manuscript, outward-rounded 60-digit interval arithmetic certificates, and zero-dependency verification and figure-generation code disproving **Conjecture 1.3** (arXiv v3 numbering) of:

> Laurent Bétermin, *"Optimality of the triangular lattice for Lennard–Jones type lattice energies: a computer-assisted method"*, ***Journal of Physics A: Mathematical and Theoretical***, **56**(14), 145204 (2023), [`arXiv:2104.09795v3`](https://arxiv.org/abs/2104.09795), DOI: [`10.1088/1751-8121/acc21d`](https://doi.org/10.1088/1751-8121/acc21d).

Conjecture 1.3 asserted that for all $`s > 2`$, the unit-density triangular lattice $`\mathsf{A}_2`$ is the unique minimizer among 2D unit-density Bravais lattices of

```math
\mathcal{F}_s(L) := -{\sum}'_{p \in L} \frac{s\log|p| + 1}{|p|^s} = s\,\partial_s \zeta_L(s) - \zeta_L(s).
```

Strict minimality of $`\mathcal{F}_s`$ at $`\mathsf{A}_2`$ for all $`s > 2`$ implies the strict Epstein zeta quotient inequality $`\mathcal{Q}_{\alpha,\beta}(L) := \frac{\zeta_L(\alpha)-\zeta_{\mathsf{A}_2}(\alpha)}{\zeta_L(\beta)-\zeta_{\mathsf{A}_2}(\beta)} > \frac{\alpha}{\beta}`$ for all $`2 < \beta < \alpha`$ and $`L \neq \mathsf{A}_2`$ (while the non-strict condition $`\inf_{L\neq\mathsf{A}_2}\mathcal{Q}_{\alpha,\beta}(L) \ge \alpha/\beta`$ is equivalent to $`V_{\alpha,\beta} \ge 1`$). Throughout the manuscript and verification suite, **analytic proofs**, **outward-rounded 60-digit interval certificates**, and **unverified floating-point rhombic-arc numerical observations** are strictly separated.

---

## Main Results / 核心定理

### Theorem 1 — Three-line computer-free local disproof & certified threshold $`s_{\mathrm{loc}}`$

Using the hyperbolic Laplacian eigenvalue equation for real-analytic Eisenstein series and the elliptic stabilizer $`T(z) = \frac{1}{1-z} \in \operatorname{PSL}(2,\mathbb{Z})`$ fixing $`z_0 = e^{i\pi/3}`$,

```math
\Delta_{\mathbb{H}} \mathcal{F}_s(L_z) = \frac{s^2}{4}{\sum}'_{p \in L_z} \frac{1 - (s - 2)\log|p|}{|p|^s}, \qquad \operatorname{Hess}\mathcal{F}_s(z_0) = \frac{2}{3}\,\Delta_{\mathbb{H}}\mathcal{F}_s(\mathsf{A}_2)\,I_2.
```

For every $`s > 2 + \frac{4}{\ln(4/3)} \approx 15.904238`$, **every term** is strictly negative, so $`\mathsf{A}_2`$ is a **strict local maximizer**. Outward-rounded 60-digit interval arithmetic certifies $`\widetilde{H}'(s) < -0.4270 < 0`$ on $`[15.8, s_0]`$ and the unique root enclosure:

```math
s_{\mathrm{loc}} \in (15.88472999430674,\; 15.88472999430679).
```

### Theorem 2 — Analytical global disproof via $`\mathbb{Z}^2`$

For all $`s > 2`$, $`\mathcal{F}_s(\mathbb{Z}^2) < -4`$ and $`s \mapsto \mathcal{F}_s(\mathsf{A}_2)`$ is strictly increasing toward $`0`$. A single-shell Voronoi–Stieltjes bound at $`s = 17`$ proves $`-\mathcal{F}_{17}(\mathsf{A}_2) < 3.933387 < 4`$, hence $`\mathcal{F}_s(\mathbb{Z}^2) < -4 < \mathcal{F}_s(\mathsf{A}_2)`$ for all $`s \ge 17`$ (extended analytically to all $`s \ge 16`$ via three shells and $`\Delta'(s) < -0.1189 < 0`$ on $`[15.8, 17]`$). Outward-rounded crossing enclosure:

```math
s_{\mathbb{Z}^2} \in (15.86947892641648,\; 15.86947892641661).
```

### Theorem 3 — Saddle instability of $`\mathbb{Z}^2`$, local rhombic expansion, & certified witness at $`s = 15`$

For all $`s \ge 8`$, $`\partial_{xx}\mathcal{F}_s(\mathbb{Z}^2) < 0 < \partial_{yy}\mathcal{F}_s(\mathbb{Z}^2)`$ (proved analytically via explicit shell-and-tail bounds), so $`\mathbb{Z}^2`$ is always a strict saddle point. Along the rhombic arc $`z = e^{i(\pi/2-\delta)}`$, for every fixed $`s > 2`$ we derive the local Taylor expansion $`c_2(s)\delta^2 + c_4(s)\delta^4 + O_s(\delta^6)`$ with exact coefficient asymptotics $`c_2(s) = -\frac{s^2(s\ln 2 - 2)}{4\cdot 2^{s/2}}(1 + O(2^{-s/2}))`$ and $`c_4(s) = \frac{s^2}{8} + O(s^5 2^{-s/2})`$. Moreover, outward-rounded interval arithmetic certifies at $`s = 15`$ and $`\theta_* = 70.2238^\circ`$ that

```math
H(15) > 0.12827 > 0, \qquad \mathcal{F}_{15}(L_{e^{i\theta_*}}) - \mathcal{F}_{15}(\mathsf{A}_2) < -0.005631 < 0,
```

proving global optimality of $`\mathsf{A}_2`$ breaks down strictly prior to both $`s_{\mathbb{Z}^2}`$ and $`s_{\mathrm{loc}}`$ while $`\mathsf{A}_2`$ remains locally stable. (Numerical scans restricted to the rhombic arc observe a competing-branch crossing at $`s_{\mathrm{arc}} \approx 14.888016`$, $`\theta_{\mathrm{arc}} \approx 69.178^\circ`$, and shear angles tracking the heuristic scaling $`\delta_{\mathrm{heur}}(s) = \sqrt{(s\ln 2 - 2)\,2^{-s/2}}`$; global uniqueness, monotonicity, and large-$`s`$ minimizer localization are formulated as Conjecture 2.)

### Theorem 4 — Universal failure of $`\mathcal{Q}_{\alpha,\beta}(L) \ge \alpha/\beta`$ for every fixed $`\beta > 2`$

The quotient criterion fails strictly for all $`s_{\mathbb{Z}^2} \le \beta < \alpha`$ (in particular $`16 \le \beta < \alpha`$) via $`\mathbb{Z}^2`$, and for **every** fixed attractive exponent $`\beta > 2`$ once $`\alpha`$ is sufficiently large. Outward-rounded 60-digit interval arithmetic certifies strict counterexamples for classical van der Waals $`\beta = 6`$ at $`(32,6)`$ (rhombic $`66.2^\circ`$) and $`(44,6)`$ ($`\mathbb{Z}^2`$ and rhombic $`64.5^\circ`$), as well as $`(22,11)`$, $`(24,12)`$, and $`(17,15)`$.

### Theorem 5 — Hard-disk upper bound on $`V_{\alpha,\beta}`$

Along every steep-potential ray $`\alpha = \gamma\beta`$ ($`\gamma > 1`$), $`\limsup_{\beta\to\infty} V_{\gamma\beta,\beta} \le \frac{\sqrt{3}}{2} < 1`$, because at any covolume $`V \in (\frac{\sqrt{3}}{2}, 1]`$ the rhombic lattice $`\sqrt{V}L_{\arcsin V}`$ places four nearest neighbors at the well bottom $`r = 1`$ while all vectors of $`\sqrt{V}\mathsf{A}_2`$ escape outside the well.

---

## Repository Layout / 仓库结构

- [`paper/main.tex`](paper/main.tex) — Complete publication-ready LaTeX manuscript (compatible with `pdflatex` + `bibtex` and direct arXiv upload).
- [`paper/references.bib`](paper/references.bib) — Verified BibTeX bibliography.
- [`paper/figures/`](paper/figures/) — Publication-grade vector figures in native PDF and SVG formats:
  - `fig1_energy_curves.{pdf,svg}`
  - `fig2_rhombic_angle.{pdf,svg}`
  - `fig3_phase_diagram.{pdf,svg}`
- [`paper/paper_preview.pdf`](paper/paper_preview.pdf) — Ready-to-read compiled PDF edition of the full manuscript with typeset mathematics and embedded vector figures.
- [`docs/index.html`](docs/index.html) — GitHub Pages static web edition of the full manuscript (KaTeX + inline vector SVG figures).
- [`code/verify_all_theorems.py`](code/verify_all_theorems.py) — Zero-dependency Python 3 (stdlib only) script partitioned into Part A (60-digit outward-rounded interval certificates) and Part B (exploratory rhombic-arc scans).
- [`code/generate_figures.py`](code/generate_figures.py) — Zero-dependency Python 3 vector SVG + PDF figure generator.
- [`code/results.json`](code/results.json) — Structured output separating `certificates` from `numerical_observations`.
- [`preview/paper_preview.html`](preview/paper_preview.html) — Source HTML preview generated from `paper/main.tex`.
- [`preview/build_preview_pdf.py`](preview/build_preview_pdf.py) — Zero-dependency generator that produces the preview HTML and PDF from `paper/main.tex`.
- [`LICENSE`](LICENSE) — Code under MIT, manuscript/figures/data under CC BY 4.0.

---

## Citation / 引用

If you use this manuscript, proofs, or verification code, please cite:

```bibtex
@misc{Sun2026BeterminDisproof,
  author       = {Sun, Dajun},
  title        = {Disproof of B{\'e}termin's Conjecture on the Derivative Functional of the Two-Dimensional Epstein Zeta Function and Sharp Breakdown of Triangular Optimality for Steep Lennard--Jones Potentials},
  year         = {2026},
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.24585656},
  url          = {https://github.com/moyu474/betermin-conjecture-disproof}
}
```

---

## Reproduction & Compilation / 复现与编译

Run the outward-rounded interval verification suite and regenerate all figures (Python 3 standard library only, no third-party packages required):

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
