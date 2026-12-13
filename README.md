# Herschel and Bulkley (1926): The English and German Papers, with Translations and Recomputations

[![CI Tests](https://github.com/ktwyw/hb1926/actions/workflows/tests.yml/badge.svg)](https://github.com/ktwyw/hb1926/actions/workflows/tests.yml)
[![Deploy Book](https://github.com/ktwyw/hb1926/actions/workflows/deploy.yml/badge.svg)](https://github.com/ktwyw/hb1926/actions/workflows/deploy.yml)
[![Open Book](https://img.shields.io/badge/Open_Book-ktwyw.github.io%2Fhb1926-2c5282)](https://ktwyw.github.io/hb1926/)
[![Code License: MIT](https://img.shields.io/badge/Code-MIT-green.svg)](LICENSE)
[![Content License: CC BY 4.0](https://img.shields.io/badge/Text_%26_Figures-CC_BY_4.0-blue.svg)](DATA_LICENSE.md)

An open centenary book, multilingual archive, and computational rheology repository for the two 1926 papers of Winslow H. Herschel and Ronald Bulkley on consistency measurements of rubber–benzene solutions—the papers after which the Herschel–Bulkley viscoplastic model is named.

- **English paper:** "Measurement of Consistency as Applied to Rubber-Benzene Solutions," *Proc. Am. Soc. Testing Mats.* **26**, Part II, 621–633 (1926), including the discussion and authors' written closure at the 1926 annual meeting.
- **German paper:** "Konsistenzmessungen von Gummi-Benzollösungen," *Kolloid-Zeitschrift* **39**, 291–300 (1926), [doi:10.1007/BF01432034](https://doi.org/10.1007/BF01432034).

**Read the online book:** https://ktwyw.github.io/hb1926/

---

## History of the two 1926 papers

Herschel and Bulkley's work at the U.S. Bureau of Standards on rubber–benzene solutions followed a preliminary paper by Herschel (*Ind. Eng. Chem.* **16**, 927, 1924) and their calibration of Ostwald viscometers as consistometers (*J. Phys. Chem.* **29**, 1217, 1925). The authors wrote the paper in English. A German translation by Walter Hensel (Leipzig) was received by the *Kolloid-Zeitschrift* on 2 April 1926 and printed in vol. 39, no. 4 (August 1926), pp. 291–300, published by Verlag von Theodor Steinkopff. Herschel presented the English paper at the twenty-ninth annual meeting of the American Society for Testing Materials, held at Atlantic City, New Jersey, on 21–25 June 1926. It was printed in the Society's *Proceedings of the Twenty-Ninth Annual Meeting* (vol. 26, Part II, Technical Papers, pp. 621–633; Philadelphia, 1926), under the heading "Miscellaneous", together with the discussion at the meeting and the authors' written closure. The title page of the volume gives the year 1926 but no month of issue. The German text was therefore submitted first and was probably the first in print, while the printed English text is the later, final form.

The two texts differ substantially. The German version alone prints the flow–pressure measurements and fitted constants (Tables III and IV), the Ostwald flow curves (Fig. 2), H. L. Dryden's footnote on the local stress–rate law behind $q = k P^n$, and Ostwald's power-law equation. The English version alone prints the Synopsis and the meeting discussion and authors' closure, in which Herschel and Bulkley separate the empirical "starting pressure" $K$ from Bingham's yield value and caution that their equation "has only been applied to rubber-benzene solutions and to starch pastes." Every difference is catalogued side by side in English, Chinese, Russian, and Kazakh.

---

## What is in this edition

### 1. Multilingual editions and XeLaTeX PDFs

| Language | The English paper (ASTM) | The German paper (*Kolloid-Z.*) |
|:--|:--|:--|
| English | [Markdown](papers/en-astm/index.md) · [PDF](exports/hb1926_en_astm.pdf) | [Markdown](papers/en-from-german/index.md) · [PDF](exports/hb1926_en_from_german.pdf) |
| 中文 | [Markdown](papers/zh-from-english/index.md) · [PDF](exports/hb1926_zh_astm.pdf) | [Markdown](papers/zh-from-german/index.md) · [PDF](exports/hb1926_zh_from_german.pdf) |
| Русский | [Markdown](papers/ru-from-english/index.md) · [PDF](exports/hb1926_ru_astm.pdf) | [Markdown](papers/ru-from-german/index.md) · [PDF](exports/hb1926_ru_from_german.pdf) |
| Қазақша (Cyrillic) | [Markdown](papers/kk-from-english/index.md) · [PDF](exports/hb1926_kk_astm.pdf) | [Markdown](papers/kk-from-german/index.md) · [PDF](exports/hb1926_kk_from_german.pdf) |

Each of the eight editions has a standalone publication-grade XeLaTeX PDF in `exports/` and localized figures in `figures/{en,zh,ru,kk}/`. The German original is cited via Springer Nature (`doi:10.1007/BF01432034`), not reproduced. Editorial `[Tr.]` footnotes record every primary-source erratum, typographical ambiguity, and structural departure between the ASTM and *Kolloid-Zeitschrift* printings.

The Russian and Kazakh translations are open to specialist review; corrections and suggestions are welcome as [GitHub issues](https://github.com/ktwyw/hb1926/issues).

### 2. Companion `hb1926` Python package & *Learning by Computing* suite

The installable `hb1926` package (`numpy` + `scipy` core; lazy `hb1926.plotting` module) provides zero-pandas dataset loaders, 1926 CGS (`g = 981 cm/s²`) vs modern SI (`g_n = 980.665 cm/s²`) unit conversions, exact Weissenberg–Rabinowitsch wall shear-rate transformations for $K \ge 0$, Buckingham–Reiner Bingham plastic capillary flux, the exact closed-form Herschel–Bulkley capillary plug-flow law verified against 64-point endpoint-regularised Gauss–Legendre quadrature, and a 1D radial conservative Finite-Volume viscoplastic PDE solver with Papanastasiou regularisation (`papanastasiou_capillary_profile`, `bingham_number`).

| Chapter | Focus | Worked Solutions |
|:--|:--|:--|
| [`01_tables_and_checks.ipynb`](notebooks/01_tables_and_checks.ipynb) | Auditing Tables II, III & IV and digitised Ostwald Fig. 2; Poiseuille constant $C$; OLS/WLS vs 1926 graphical $(n, I, K)$ | [`solutions/01_solutions.ipynb`](solutions/01_solutions.ipynb) |
| [`02_dryden_footnote.ipynb`](notebooks/02_dryden_footnote.ipynb) | Symbolic & numerical verification of H. L. Dryden's 1926 footnote (Eq. 9a) and removal of the $(L/d)^{n-1}$ aspect-ratio drift across all 20 $K = 0$ series | [`solutions/02_solutions.ipynb`](solutions/02_solutions.ipynb) |
| [`03_modern_replot.ipynb`](notebooks/03_modern_replot.ipynb) | True wall shear stress $\tau_w$ ($\mathrm{Pa}$) and Weissenberg–Rabinowitsch shear rate $\dot\gamma_w$ ($\mathrm{s^{-1}}$) across all 165 data points (`B3`, `B2`, `O1`, `O2`) | [`solutions/03_solutions.ipynb`](solutions/03_solutions.ipynb) |
| [`04_vocabulary.ipynb`](notebooks/04_vocabulary.ipynb) | Quantitative mapping of 1926 "apparent viscosity", "stiffness" $S$, "mobility" $1/S$, and "yield shear value" $f$ ($OE$ vs $OF$, $R = OE/OF$) via Buckingham–Reiner tangents | [`solutions/04_solutions.ipynb`](solutions/04_solutions.ipynb) |
| [`05_herschel_bulkley_capillary_law.ipynb`](notebooks/05_herschel_bulkley_capillary_law.ipynb) | Exact Herschel–Bulkley capillary plug-flow integration vs 1926 $q = k(P - K)^n$: why $K$ is tube-dependent while $(\tau_y, K_{\mathrm{HB}}, m)$ are material constants | [`solutions/05_solutions.ipynb`](solutions/05_solutions.ipynb) |
| [`06_efflux_and_viscoplastic_pde.ipynb`](notebooks/06_efflux_and_viscoplastic_pde.ipynb) | Reconciling Table I & Fig. 1 Ostwald gravity efflux with Table IV; Bingham number $Bn$ and fixed-mesh Papanastasiou Finite-Volume viscoplastic PDE solver | [`solutions/06_solutions.ipynb`](solutions/06_solutions.ipynb) |

All numerical claims are verified in the 13-gate stratified validation report ([`docs/VALIDATION.md`](docs/VALIDATION.md), generated by `python docs/validate.py --strict`) and the automated `pytest` suite ([`tests/test_hb1926.py`](tests/test_hb1926.py)).

---

## Repository layout

```text
myst.yml                 MyST book configuration
pyproject.toml           installable hb1926 package metadata (NumPy/SciPy core)
hb1926/                  core Python package (units, data, capillary, plotting, _data/)
index.md, front/         landing page, about, conventions, copyright, how to cite
papers/<lang>-<source>/  eight annotated editions (en-astm, en-from-german, zh/ru/kk)
papers/_tables/<lang>/   localized Tables I-IV generated from data/
compare/                 side-by-side differences (en, zh, ru, kk) and 5-language glossary
lessons/                 deterministic Python source modules for chapters 01-06
solution_lessons/        deterministic Python source modules for worked solutions 01-06
notebooks/               executed chapter notebooks (01-06)
solutions/               executed worked-solution notebooks (01-06)
tools/                   build_notebooks.py, execute_inprocess.py, check_notebooks.py
docs/                    three-tier validation script (validate.py) and report (VALIDATION.md)
tests/                   pytest verification suite (test_hb1926.py)
data/                    transcribed Tables I-IV and digitised Figs. 1, 2, 4, 5
scripts/                 multilingual figure (make_fig1-7, make_disc_fig1) and table scripts
figures/<lang>/          32 redrawn publication figures (en, zh, ru, kk)
templates/hb1926-paper/  XeLaTeX template for standalone PDF editions
exports/                 8 compiled XeLaTeX PDFs
```

---

## Installation and rebuild

```bash
# Install the hb1926 package with notebook and developer dependencies
pip install -e ".[book,dev]"

# Run unit tests, 3-tier validation, and notebook verification
pytest -q
python docs/validate.py --strict
python tools/build_notebooks.py --check
python tools/check_notebooks.py

# Rebuild and execute all 12 notebooks from deterministic Python sources
python tools/build_notebooks.py
python tools/execute_inprocess.py

# Regenerate all 32 multilingual figures and localized tables
python scripts/make_all_figures.py
python scripts/make_tables.py
python scripts/insert_tables.py

# Preview or build the MyST HTML book
npm install -g mystmd
myst start
myst build --html
```

---

## Citing the 1926 papers

### 1. The English version (ASTM)

- **Authors:** Winslow H. Herschel (Associate Physicist, U.S. Bureau of Standards, Washington, D.C.) and Ronald Bulkley (U.S. Bureau of Standards, Washington, D.C.).
- **Title:** "Measurement of Consistency as Applied to Rubber-Benzene Solutions"
- **Source:** *Proceedings of the American Society for Testing Materials*, Vol. 26, Part II, pp. 621–633 (1926); paper pp. 621–629, discussion and authors' written closure pp. 630–633. Presented at the twenty-ninth annual meeting, Atlantic City, New Jersey, 21–25 June 1926. Scan at HathiTrust (`uc1.b4288490`, image seq. 629–641).

```bibtex
@article{HerschelBulkley1926ASTM,
  author    = {Herschel, Winslow H. and Bulkley, Ronald},
  title     = {Measurement of Consistency as Applied to Rubber-Benzene Solutions},
  journal   = {Proceedings of the American Society for Testing Materials},
  volume    = {26},
  number    = {Part II},
  pages     = {621--633},
  year      = {1926},
  publisher = {American Society for Testing Materials},
  address   = {Philadelphia, Pa.},
  note      = {Paper pp.~621--629; discussion and authors' closure pp.~630--633},
  url       = {https://babel.hathitrust.org/cgi/pt?id=uc1.b4288490&seq=629}
}
```

### 2. The German version (*Kolloid-Zeitschrift*)

- **Authors:** Winslow H. Herschel and Ronald Bulkley; translated from the authors' English manuscript by Walter Hensel (Leipzig).
- **Title:** "Konsistenzmessungen von Gummi-Benzollösungen"
- **Source:** *Kolloid-Zeitschrift*, Vol. 39, No. 4 (August 1926), pp. 291–300; received 2 April 1926; publisher Verlag von Theodor Steinkopff; [doi:10.1007/BF01432034](https://doi.org/10.1007/BF01432034).

```bibtex
@article{HerschelBulkley1926KZ,
  author     = {Herschel, Winslow H. and Bulkley, Ronald},
  title      = {Konsistenzmessungen von {Gummi-Benzoll{\"o}sungen}},
  journal    = {Kolloid-Zeitschrift},
  volume     = {39},
  number     = {4},
  pages      = {291--300},
  year       = {1926},
  month      = aug,
  publisher  = {Verlag von Theodor Steinkopff},
  issn       = {0368-6590},
  doi        = {10.1007/BF01432034},
  translator = {Hensel, Walter}
}
```

---

## Author

Yanwei Wang · School of Engineering, Nazarbayev University, Astana, Kazakhstan · [NU Researcher Profile](https://research.nu.edu.kz/en/persons/yanwei-wang/) · [wangyanwei@gmail.com](mailto:wangyanwei@gmail.com) · ORCID [0000-0002-8488-9833](https://orcid.org/0000-0002-8488-9833) · [GitHub @ktwyw](https://github.com/ktwyw)

## Citing

If you use this book, its translations, datasets, or the `hb1926` Python package, please cite the original 1926 papers together with this edition via [CITATION.cff](https://github.com/ktwyw/hb1926/blob/main/CITATION.cff) or:

```bibtex
@software{Wang2026hb1926,
  author  = {Wang, Yanwei},
  title   = {Herschel and Bulkley (1926): The English and German Papers, with Translations and Recomputations},
  year    = {2026},
  version = {1.1.0},
  url     = {https://github.com/ktwyw/hb1926}
}
```

## License

- Code (`hb1926/`, `lessons/`, `solution_lessons/`, `scripts/`, `tools/`, `tests/`, `docs/validate.py`, `templates/`): MIT ([LICENSE](https://github.com/ktwyw/hb1926/blob/main/LICENSE))
- Translations, editorial annotations, figures, datasets, notebook outputs, and PDFs: CC BY 4.0 ([DATA_LICENSE.md](https://github.com/ktwyw/hb1926/blob/main/DATA_LICENSE.md)); see [front/copyright.md](https://github.com/ktwyw/hb1926/blob/main/front/copyright.md) for the public-domain and publisher status of the 1926 primary texts.
