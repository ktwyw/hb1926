---
title: Herschel and Bulkley (1926)
subtitle: The English and German papers, with translations and recomputations
---

In 1926 Winslow H. Herschel and Ronald Bulkley of the U.S. Bureau of Standards described the capillary flow of rubber-benzene solutions with a power law and an empirical initial pressure,

$$
\frac{d^4\,(P-K)^n}{l\,q} = I ,
$$

and cautioned that the initial pressure $K$ "of itself is not a constant of the material." Here $K$ is the empirical tube-dependent pressure intercept (in $\mathrm{gf/cm^2}$) and $n > 1$ is the capillary flow exponent ($q \propto (P - K)^n$). A century later, the local constitutive equation that bears their names is written in modern shear-stress and shear-rate notation as $\tau = \tau_y + K_{\mathrm{HB}}\,\dot{\gamma}^m$, where $\tau_y$ is the true material yield stress (in $\mathrm{Pa}$), $K_{\mathrm{HB}}$ is the consistency index (in $\mathrm{Pa\cdot s^m}$), and $m = 1/n < 1$ is the shear-thinning flow behaviour index.

The 1926 investigation appeared twice as two distinct texts: in English in the *Proceedings of the American Society for Testing Materials*, together with the discussion and authors' closure at the Society's annual meeting, and in German in the *Kolloid-Zeitschrift*, in a translation of the authors' manuscript by Walter Hensel. This centenary open edition collects both texts across five languages, together with primary-source editorial annotations, digitised datasets, redrawn multilingual figures, XeLaTeX PDF editions, and an executable computational rheology suite.

## Read the papers

| Language | The English paper (ASTM) | The German paper (Kolloid-Z.) |
|:--|:--|:--|
| English | [Transcription of the original](papers/en-astm/index.md) | [Translation from the German](papers/en-from-german/index.md) |
| 中文 | [英文版论文译本](papers/zh-from-english/index.md) | [德文版论文译本](papers/zh-from-german/index.md) |
| Русский | [Перевод английской статьи](papers/ru-from-english/index.md) | [Перевод немецкой статьи](papers/ru-from-german/index.md) |
| Қазақша | [Ағылшын тіліндегі мақаланың аудармасы](papers/kk-from-english/index.md) | [Неміс тіліндегі мақаланың аудармасы](papers/kk-from-german/index.md) |
| Deutsch | — | [Original: *Kolloid-Zeitschrift* **39**, 291–300 (1926)](https://link.springer.com/article/10.1007/BF01432034) |

The differences between the two 1926 versions are listed in each language: [English](compare/correspondence.md) · [中文](compare/differences_zh.md) · [Русский](compare/differences_ru.md) · [Қазақша](compare/differences_kk.md).

Each paper page has a PDF download. The German original is not reproduced here; follow the link to the publisher's page.

## What else is in the book

- [About this edition](front/about.md), [editorial conventions](front/conventions.md), [copyright and sources](front/copyright.md) and [how to cite](front/cite.md).
- [The two versions side by side](compare/correspondence.md): which equation, table and figure of one version is which in the other, and what only one version contains; and a [glossary](compare/glossary.md) of the 1926 terms in five languages.
- [Learning by computing](notebooks/01_tables_and_checks.ipynb): six executed computational rheology chapters (with [worked solutions](solutions/01_solutions.ipynb) and a [13-gate three-tier validation report](docs/VALIDATION.md)) that audit the 1926 tables, derive H. L. Dryden's footnote, apply the Weissenberg–Rabinowitsch wall shear-rate correction in SI units, map the 1926 vocabulary onto modern viscoplasticity, integrate the exact Herschel–Bulkley capillary plug-flow law against the 1926 empirical power law, and reconcile Table I gravity efflux while solving the 1D viscoplastic momentum PDE via Papanastasiou Finite-Volume regularisation.

The installable Python package (`hb1926/`), datasets (`data/`), figure and table generators (`scripts/`), and notebooks (`notebooks/`, `solutions/`) are open-source in the [GitHub repository](https://github.com/ktwyw/hb1926).
