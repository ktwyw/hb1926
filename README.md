# Herschel and Bulkley (1926): The English and German Papers, with Translations and Recomputations

An online book and repository for the two 1926 papers of Winslow H. Herschel and Ronald Bulkley on consistency measurements of rubber-benzene solutions, the papers after which the Herschel–Bulkley model is named.

- **English paper:** "Measurement of Consistency as Applied to Rubber-Benzene Solutions," *Proc. Am. Soc. Testing Mats.* **26**, Part II, 621–633 (1926), with the discussion at the 1926 annual meeting.
- **German paper:** "Konsistenzmessungen von Gummi-Benzollösungen," *Kolloid-Zeitschrift* **39**, 291–300 (1926), [doi:10.1007/BF01432034](https://doi.org/10.1007/BF01432034).

**Read the book:** https://ktwyw.github.io/hb1926/

## History of the two 1926 papers

Herschel and Bulkley's work at the U.S. Bureau of Standards on rubber-benzene solutions followed a preliminary paper by Herschel (*Ind. Eng. Chem.* 16, 927, 1924) and their calibration of Ostwald viscometers as consistometers (*J. Phys. Chem.* 29, 1217, 1925). The authors wrote the paper in English. A German translation by Walter Hensel (Leipzig) was received by the *Kolloid-Zeitschrift* on 2 April 1926 and printed in vol. 39, no. 4 (August 1926), pp. 291–300, published by Verlag von Theodor Steinkopff. Herschel presented the English paper at the twenty-ninth annual meeting of the American Society for Testing Materials, held at Atlantic City, New Jersey, on 21–25 June 1926. It was printed in the Society's *Proceedings of the Twenty-Ninth Annual Meeting* (vol. 26, Part II, Technical Papers, pp. 621–633; Philadelphia, 1926), under the heading "Miscellaneous", together with the discussion at the meeting and the authors' written closure. The title page of the volume gives the year 1926 but no month of issue. The German text was therefore submitted first and was probably the first in print, while the printed English text is the later, final form.

The two texts differ. The German version alone prints the flow–pressure data and the fitted constants (Tables III and IV), the Ostwald flow curves (Fig. 2), H. L. Dryden's footnote on the stress–rate law behind $q = kP^n$, and Ostwald's equation. The English version alone has the Synopsis and the closure, in which the authors separate the "starting pressure" from Bingham's yield value and state that their equation "has only been applied to rubber-benzene solutions and to starch pastes." The book lists every difference in English, Chinese, Russian and Kazakh.

## Contents

| | The English paper (ASTM) | The German paper (Kolloid-Z.) |
|:--|:--|:--|
| English | transcription | translation from the German |
| 中文 | translation | translation |
| Русский | translation | translation |
| Қазақша (Cyrillic) | translation | translation |

Each version has a PDF in `exports/`. The German original is cited, not reproduced. The book also contains a page-by-page comparison of the two versions, a five-language glossary of the 1926 terms, and four executed notebooks (*Learning by Computing*): the 1926 tables checked against each other, Dryden's footnote derived, the data replotted in modern variables, and the 1926 vocabulary in modern terms.

The Russian and Kazakh translations are drafts awaiting review by native-speaking specialists. Corrections are welcome as issues.

## Repository layout

```
myst.yml                 book configuration (MyST)
index.md, front/         landing page, about, conventions, copyright, how to cite
papers/<lang>-<source>/  the eight texts (en-astm, en-from-german, zh-/ru-/kk-from-english, zh-/ru-/kk-from-german)
papers/_tables/<lang>/   Tables I–IV of the German paper, generated from data/
compare/                 differences between the two versions (en, zh, ru, kk); glossary
notebooks/               executed notebooks 01–04
data/                    transcribed Tables I–IV; values digitised from Figs. 1, 2, 4, 5 of the German paper
scripts/                 figure scripts (hbstyle.py, make_fig1–7.py, make_disc_fig1.py), table generator
figures/<lang>/          redrawn figures, one set per language
templates/hb1926-paper/  XeLaTeX template for the PDFs
exports/                 PDFs of the eight texts
```

## Rebuild

```bash
pip install -r requirements.txt
python scripts/make_all_figures.py          # all figures, all four languages
python scripts/make_tables.py && python scripts/insert_tables.py
npm install -g mystmd
myst start                                  # local preview of the book
myst build --pdf                            # PDFs (XeLaTeX, latexmk; fonts: TeX Gyre Schola, Latin Modern Math, Noto Serif CJK SC, FreeSerif)
```

The figure scripts use the same fonts (TeX Gyre Schola for English, Noto Serif CJK SC for Chinese, FreeSerif for Russian and Kazakh) and fall back to DejaVu Serif if one is missing.

The GitHub Actions workflow in `.github/workflows/deploy.yml` builds the web pages and publishes them on GitHub Pages; the PDFs are built locally and committed. In the repository settings, set **Pages → Source** to **GitHub Actions**.

## Licence

- Code (`scripts/`, `templates/`, notebook code): MIT, see `LICENSE`.
- Translations, editorial text, figures, data and PDFs: CC BY 4.0, see `DATA_LICENSE.md`.
- Copyright status of the 1926 texts: see `front/copyright.md`.

## Citing the 1926 papers

### 1. The English version (ASTM)

- **Authors:** Winslow H. Herschel (Associate Physicist, U.S. Bureau of Standards, Washington, D.C.) and Ronald Bulkley (U.S. Bureau of Standards, Washington, D.C.).
- **Title:** "Measurement of Consistency as Applied to Rubber-Benzene Solutions"
- **Source:** *Proceedings of the American Society for Testing Materials*, Vol. 26, Part II, pp. 621–633 (1926).
- **Volume as titled:** *Proceedings of the Twenty-Ninth Annual Meeting, Held at Atlantic City, New Jersey, June 21–25, 1926*, Volume 26, Part II, Technical Papers. Published by the American Society for Testing Materials, 1315 Spruce Street, Philadelphia, Pa., 1926. The paper is listed in the contents under "Miscellaneous" (paper, p. 621; discussion, p. 630).
- **Page breakdown:** the paper is pp. 621–629; the discussion at the 1926 annual meeting, including the authors' written closure, is pp. 630–633.
- **Presented:** at the Society's twenty-ninth annual meeting, Atlantic City, New Jersey, 21–25 June 1926.
- **Note in the paper:** "Published by permission of the Director of the Bureau of Standards, U. S. Department of Commerce."
- **Identifiers:** no DOI. Scan in full view at HathiTrust, item uc1.b4288490, page images 629–641.

*Journal of Rheology (AIP) style*

> W. H. Herschel and R. Bulkley, "Measurement of consistency as applied to rubber-benzene solutions," Proc. Am. Soc. Test. Mater. **26**(Part II), 621–633 (1926), including discussion.

*APA 7*

> Herschel, W. H., & Bulkley, R. (1926). Measurement of consistency as applied to rubber-benzene solutions. *Proceedings of the American Society for Testing Materials, 26*(Part II), 621–633.

```bibtex
@article{HerschelBulkley1926ASTM,
  author  = {Herschel, Winslow H. and Bulkley, Ronald},
  title   = {Measurement of Consistency as Applied to Rubber-Benzene Solutions},
  journal = {Proceedings of the American Society for Testing Materials},
  volume  = {26},
  number  = {Part II},
  pages   = {621--633},
  year    = {1926},
  publisher = {American Society for Testing Materials},
  address = {Philadelphia, Pa.},
  note    = {Paper pp.~621--629; discussion and authors' closure pp.~630--633.
             Presented at the Society's 29th annual meeting, Atlantic City, N.J.,
             21--25 June 1926.
             Scan: HathiTrust uc1.b4288490},
  url     = {https://babel.hathitrust.org/cgi/pt?id=uc1.b4288490&seq=629}
}
```

### 2. The German version (Kolloid-Zeitschrift)

- **Authors:** Winslow H. Herschel and Ronald Bulkley.
- **Translator:** Walter Hensel (Leipzig), from the authors' English manuscript ("Deutsch von Walter Hensel").
- **Title:** "Konsistenzmessungen von Gummi-Benzollösungen" (Consistency measurements of rubber-benzene solutions).
- **Source:** *Kolloid-Zeitschrift*, Vol. 39, No. 4 (issue date August 1926), pp. 291–300.
- **Publisher (1926):** Verlag von Theodor Steinkopff, the copyright holder named on the publisher's page; the article is now distributed by Springer Nature.
- **ISSN:** 0368-6590 (*Kolloid-Zeitschrift*).
- **Received:** 2 April 1926.
- **DOI:** 10.1007/BF01432034. The journal is now *Colloid and Polymer Science* (Springer).
- **Source of the dates:** the received date (2 April 1926) and issue date (August 1926) are those on the article's page at Springer Nature, and agree with the Crossref record of the DOI.

*Journal of Rheology (AIP) style*

> W. H. Herschel and R. Bulkley, "Konsistenzmessungen von Gummi-Benzollösungen," Kolloid-Z. **39**(4), 291–300 (1926).

*APA 7*

> Herschel, W. H., & Bulkley, R. (1926). Konsistenzmessungen von Gummi-Benzollösungen [Consistency measurements of rubber-benzene solutions] (W. Hensel, Trans.). *Kolloid-Zeitschrift, 39*(4), 291–300. https://doi.org/10.1007/BF01432034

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
  translator = {Hensel, Walter},
  note       = {Received 2 April 1926. German translation by Walter Hensel
                of the authors' English manuscript}
}
```

## Citing this edition

See `CITATION.cff` and the book's "How to cite" page.

## Contact

Yanwei Wang, School of Engineering, Nazarbayev University, Astana, Kazakhstan — yanwei.wang@nu.edu.kz — ORCID [0000-0002-8488-9833](https://orcid.org/0000-0002-8488-9833)
