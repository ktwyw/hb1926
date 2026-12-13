# Changelog

All notable changes to this project are documented in this file.

## [1.1.0] - 2026-12-13

### Added
- **Chapter 6 (`notebooks/06_efflux_and_viscoplastic_pde.ipynb`, `solutions/06_solutions.ipynb`):** reconciles Herschel and Bulkley's Section II Ostwald gravity-efflux data (Table I & Fig. 1) with their Section IV constants (Table IV), quantifies the $> 50\times$ wall shear-rate drop from pure benzene to $1.19\ \mathrm{wt\%}$ rubber under fixed hydrostatic head, introduces the Bingham number $Bn$, and solves the 1D radial viscoplastic momentum PDE on a fixed Conservative Finite-Volume mesh with Papanastasiou regularisation.
- **New `hb1926.capillary` solvers:** `papanastasiou_capillary_profile` (fixed-mesh 1D radial FVM PDE solver with geometric regularisation continuation and exact tridiagonal Newton–Raphson Jacobians) and `bingham_number`.
- **Automated GitHub CommonMark math-integrity gate (`tools/check_notebooks.py`):** enforces zero `[)\]}]_` CommonMark emphasis-collision delimiters and zero raw Unicode dashes inside `$...$` / `$$...$$`, verified with `MarkdownIt("commonmark")`.
- **Expanded 13-gate three-tier validation suite (`docs/validate.py`, `docs/VALIDATION.md`):** adds Tier-1 $O(\dot\gamma_0^1)$ Papanastasiou PDE regularisation convergence and Tier-3 Table I Ostwald gravity-efflux reconciliation.

### Fixed & Improved
- **GitHub native `.ipynb` MathJax rendering & 6-part *Learning by Computing* pedagogy across all 12 notebooks:** eliminated every `)_` and `}_` subscript collision that triggered CommonMark `<em>` italics across `$` boundaries on GitHub; expanded all six chapters with *Numerical Watch-Outs*, interactive `<details>` *Self-Check* cards, and three graded exercises with complete worked solutions; fixed Chapter 1 outlier clipping, Chapter 3 prose and label placement, Chapter 4 dimensionless Buckingham–Reiner scaling, and Chapter 5 semidilute polymer yield-stress discussion and high-contrast palette.
- **Scale invariance & edge-case guards in `hb1926.capillary`:** removed dimensional `+ 1.0` bracket padding in `herschel_bulkley_pressure_for_flow` (exact scale invariance across $10^{-15}$ to $10^{12}$), relaxed the artificial `0.95 * tau_w_min` yield ceiling in `fit_herschel_bulkley_capillary`, added array broadcasting in `herschel_bulkley_capillary_flow` and `herschel_bulkley_capillary_flow_numerical`, handled duplicate pressure nodes in `method="pchip"`, and enforced strict domain validation on all physical inputs.
- **Multilingual editions, Chinese typography, figures, and XeLaTeX PDFs:** moved `[Tr.]` notes on ASTM Figs. 5–6 out of float `\caption{}` headers into figure note paragraphs (fixing vanishing LaTeX footnotes 13 and 17 across all four ASTM PDFs), added provenance notes on ASTM Figs. 1–4, converted all straight quotes in Chinese prose/notes to explicit Unicode curly quotes (`“...”`, `‘...’`), switched Chinese figures from variable-font ExtraLight to static Regular `Noto Serif CJK SC`, eliminated the 1-line page-20 widow in `hb1926_en_from_german.pdf`, refined `compare/glossary.md` (*Größe der Scherung*) and all four comparison guides, and verified all bibliography entries in `references.md`.

## [1.0.0] - 2026-12-13

### Added
- **Installable `hb1926` Python package (`hb1926/`, `pyproject.toml`):** minimal `numpy` + `scipy` runtime core (`hb1926.units`, `hb1926.data`, `hb1926.capillary`) with lazy `hb1926.plotting` submodule and packaged primary-source CSV datasets (`hb1926/_data/`).
- **Chapter 5 (`notebooks/05_herschel_bulkley_capillary_law.ipynb`):** derives and numerically verifies the exact closed-form Herschel–Bulkley capillary plug-flow law against 64-point endpoint-regularised Gauss–Legendre quadrature, explaining why Herschel and Bulkley's 1926 pressure offset $K$ is tube-dependent ($P_{y,2} / P_{y,3} = (L_2/d_2)/(L_3/d_3) = 2.16$) whereas $(\tau_y, K_{\mathrm{HB}}, m)$ are invariant material constants.
- **Complete worked solutions (`solutions/01_solutions.ipynb`–`05_solutions.ipynb`)** and deterministic source-to-notebook toolchain (`lessons/`, `solution_lessons/`, `tools/build_notebooks.py`, `tools/execute_inprocess.py`, `tools/check_notebooks.py`).
- **Three-tier stratified validation suite (`docs/validate.py`, `docs/VALIDATION.md`)** and automated `pytest` suite (`tests/test_hb1926.py`).
- **Dual GitHub Actions CI/CD workflows:** `.github/workflows/tests.yml` (minimal NumPy/SciPy wheel check + Ubuntu/Windows × Python 3.10–3.12 verification matrix) and `.github/workflows/deploy.yml` (automated validation gate + MyST HTML deployment to GitHub Pages).

### Fixed & Improved
- **Primary-source `[Tr.]` annotations across all 8 editions (`en`, `zh`, `ru`, `kk` × ASTM & *Kolloid-Zeitschrift*):** documented the ASTM p. 632 `$L'O'$` misprint for `$L'Q'$`, Discussion Fig. 1 upper/lower Bingham asymptote labels, lowercase `l` vs uppercase `L` in Fig. 6/7, `981 cm/sec⁻²` typo on KZ p. 291, missing inline footnote callouts `2)` and `3)` on KZ p. 291, `"Bulkey"` legend typo in Fig. 1, Ostwald driving-pressure garble on KZ p. 298, `0.06714` verification in Table IV, and the extra `(B3, 1.107%, S ≈ 0.0895)` point in ASTM Fig. 4 / KZ Fig. 5.
- **Multilingual terminology & localization:** refined Kazakh rheological terminology (`қатаңдық` for *stiffness* vs `қаттылық` for *hardness*, exact morphophonemic suffixes on symbols and numbers), Russian editorial notes (`[Редакционные правила]`), Chinese *Scherspannung* (`剪切应力`), localized generated tables (`papers/_tables/`), and expanded the five-language glossary (`compare/glossary.md`).
- **32 redrawn multilingual figures (`figures/{en,zh,ru,kk}/`) and 8 XeLaTeX PDFs (`exports/`):** fixed Chinese CJK + italic math rendering, added the missing ASTM Fig. 4 stiffness point (`1.107%`), resolved Discussion Fig. 1 and Fig. 6/7 label overlaps, enabled comma-separated multiple footnote superscripts (`footmisc`), and anchored table `[Tr.]` notes inside LaTeX table floats.
