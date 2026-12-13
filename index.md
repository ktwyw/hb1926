---
title: Herschel and Bulkley (1926)
subtitle: The English and German papers, with translations and recomputations
---

In 1926 Winslow H. Herschel and Ronald Bulkley of the U.S. Bureau of Standards described the capillary flow of rubber-benzene solutions with a power law and an empirical initial pressure,

$$
\frac{d^4\,(P-K)^n}{l\,q} = I ,
$$

and cautioned that the initial pressure $K$ "of itself is not a constant of the material." A century later the stress–rate form that bears their names, $\sigma = \sigma_y + K\dot\gamma^n$, is the common language of yield-stress fluids. The work appeared twice in 1926, as two different texts: in English in the *Proceedings of the American Society for Testing Materials*, with the discussion at the Society's annual meeting, and in German in the *Kolloid-Zeitschrift*, in a translation of the authors' manuscript by Walter Hensel. This book collects both, in five languages, with the data and the code that redraw every figure.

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
- [Learning by computing](notebooks/01_tables_and_checks.ipynb): executed notebooks that check the 1926 tables against each other, work out Dryden's footnote, replot the data in modern variables, and translate the 1926 vocabulary into modern terms.

The data (`data/`), the figure scripts (`scripts/`) and the notebooks are in the [GitHub repository](https://github.com/ktwyw/hb1926).
