# Changelog

All notable changes to this project are documented in this file.

## [1.0.0] - 2026-12-13

### Added
- **Installable `hb1926` Python package (`hb1926/`, `pyproject.toml`):** minimal `numpy` + `scipy` runtime core (`hb1926.units`, `hb1926.data`, `hb1926.capillary`) with lazy `hb1926.plotting` submodule and packaged primary-source CSV datasets (`hb1926/_data/`).
- **Chapter 5 (`notebooks/05_herschel_bulkley_capillary_law.ipynb`):** derives and numerically verifies the exact closed-form Herschel–Bulkley capillary plug-flow law against 64-point endpoint-regularised Gauss–Legendre quadrature, explaining why Herschel and Bulkley's 1926 pressure offset $K$ is tube-dependent ($P_{y,2} / P_{y,3} = (L_2/d_2)/(L_3/d_3) = 2.16$) whereas $(\tau_y, K_{\mathrm{HB}}, m)$ are invariant material constants.
- **Complete worked solutions (`solutions/01_solutions.ipynb`–`05_solutions.ipynb`)** and deterministic source-to-notebook toolchain (`lessons/`, `solution_lessons/`, `tools/build_notebooks.py`, `tools/execute_inprocess.py`, `tools/check_notebooks.py`).
- **Three-tier stratified validation suite (`docs/validate.py`, `docs/VALIDATION.md`)** and automated `pytest` suite (`tests/test_hb1926.py`).
- **Dual GitHub Actions CI/CD workflows:** `.github/workflows/tests.yml` (minimal NumPy/SciPy wheel check + Ubuntu/Windows × Python 3.10–3.12 verification matrix) and `.github/workflows/deploy.yml` (automated validation gate + MyST HTML deployment to GitHub Pages).

### Fixed & Improved
- **Primary-source `[Tr.]` annotations across all 8 editions (`en`, `zh`, `ru`, `kk` × ASTM & *Kolloid-Zeitschrift*):** documented the ASTM p. 628 `$L'O'$` misprint for `BO`, Discussion Fig. 1 upper/lower Bingham asymptote labels, lowercase `l` vs uppercase `L` in Fig. 6/7, `981 cm/sec⁻²` typo on KZ p. 291, missing inline footnote callouts `2)` and `3)` on KZ p. 291, `"Bulkey"` legend typo in Fig. 1, Ostwald driving-pressure garble on KZ p. 298, `0.06714` verification in Table IV, and the extra `(B3, 1.107%, S ≈ 0.0895)` point in ASTM Fig. 4 / KZ Fig. 5.
- **Multilingual terminology & localization:** refined Kazakh rheological terminology (`қатаңдық` for *stiffness* vs `қаттылық` for *hardness*, exact morphophonemic suffixes on symbols and numbers), Russian editorial notes (`[Редакционные правила]`), Chinese *Scherspannung* (`剪切应力`), localized generated tables (`papers/_tables/`), and expanded the five-language glossary (`compare/glossary.md`).
- **32 redrawn multilingual figures (`figures/{en,zh,ru,kk}/`) and 8 XeLaTeX PDFs (`exports/`):** fixed Chinese CJK + italic math rendering, added the missing ASTM Fig. 4 stiffness point (`1.107%`), resolved Discussion Fig. 1 and Fig. 6/7 label overlaps, enabled comma-separated multiple footnote superscripts (`footmisc`), and anchored table `[Tr.]` notes inside LaTeX table floats.
