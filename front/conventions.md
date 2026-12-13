---
title: Editorial conventions
---

**Page numbers.** The page numbers of the 1926 originals are shown in grey brackets on the web (and plain brackets in the standalone PDFs), for example <span class="pg">[293]</span>, where the original page begins.

**Notes.** The authors' footnotes are kept. Notes that begin with **[Tr.]** are editorial: they record a difference between the two 1926 versions, a misprint, or a choice made in translating. On the web pages all notes are numbered in order; the numbers therefore differ from those of the originals, whose footnotes start again at 1 on each page.

**Symbols and numbers.** Symbols, equation numbers and table numbers are those of each original: the English paper has Eqs. (1)–(6) and one table; the German paper has Eqs. (1)–(12), Eq. (9a) in a footnote, and Tables I–IV. Equation, table and figure numbers are not renumbered across the book. Misprints are kept in the English transcription and corrected in a `[Tr.]` note (in the translations, unambiguous typographical slips such as `$L'O'$` for `$L'Q'$` on ASTM p. 632 are rendered cleanly in the target text while recording the 1926 print in the accompanying `[Tr.]` note), except for the initial pressure, which the German prints as both $k$ and $K$; the capital is used throughout and the change is noted.

**Units and gravity constant.** The 1926 originals express driving pressure in grams-force per square centimetre ($\mathrm{gf/cm^2}$, printed as `g/cm²`), volumetric flow rate in cubic centimetres per second ($\mathrm{cm^3/s}$), shear stress in dynes per square centimetre ($\mathrm{dyn/cm^2}$), and viscosity in poises ($\mathrm{P}$). These original units are preserved throughout the transcriptions and translations. Two gravitational conversion conventions are distinguished explicitly in the companion `hb1926.units` module and computational chapters:
- **1926 CGS convention (`G_HB1926 = 981.0 cm/s²`):** stated by Herschel and Bulkley on p. 291 of the German paper ($1\,\mathrm{gf/cm^2} = 981\,\mathrm{dyn/cm^2} = 98.1\,\mathrm{Pa}$) and used whenever auditing or reproducing the authors' own 1926 numerical tables (e.g., Table II Poiseuille factor $C = \pi g d^4 / (128 l)$, stiffness $S$, mobility $\mu$, and yield shear value $f$).
- **Modern SI convention (`G_STD = 980.665 cm/s²`):** international standard gravity ($1\,\mathrm{gf/cm^2} = 98.0665\,\mathrm{Pa}$, $1\,\mathrm{dyn/cm^2} = 0.1\,\mathrm{Pa}$, $1\,\mathrm{P} = 0.1\,\mathrm{Pa\cdot s}$), used when converting the 1926 measurements into modern SI stress–rate plots and fitting modern constitutive laws; the $0.034\%$ difference between `981.0` and `980.665` is negligible on engineering plots but measurable when auditing five-digit historical constants.

The Russian and Kazakh editions use the decimal comma consistently across body prose, generated tables, and redrawn figure tick labels.

**Logarithms.** The originals print logarithms of numbers smaller than 1 with a negative characteristic, such as $\bar{1}.6$ for $-0.4$. The redrawn figures use plain negative numbers.

**Names.** In Chinese, Russian and Kazakh the authors' names are given at first mention also in Latin letters: 赫歇尔（Herschel）和巴克利（Bulkley）; Гершель (Herschel) и Балкли (Bulkley); Гершель (Herschel) мен Балкли (Bulkley). Kazakh is written in the Cyrillic alphabet.

**Terms.** The authors' English terms are the reference for all translations: consistency, plastic, apparent viscosity, yield shear value, mobility, stiffness, flow-pressure graph, initial pressure, starting pressure. Their equivalents in each language are in the [glossary](../compare/glossary.md). Where a modern term would read differently (for example, "yield stress" for "yield shear value"), the 1926 term is kept in the text and the modern one is given in the glossary.

**Figures.** All figures are redrawn. The same drawing serves the English and the German versions where the two print the same figure; the figure numbers follow each version. Each figure's [Tr.] note says how it was drawn.
