"""Shared style for the redrawn figures of Herschel & Bulkley (1926).
House style: boxed axes, inward ticks on four sides, light grid, 8.5 pt labels,
7.5 pt ticks, 1.5 pt lines; drawn at the printed size and included at 100 %.
Colours: the 14-stop diverging palette of the sheet-die-design and melt-printing
books (ktwyw/sheet-die-design, ktwyw/melt-printing), adapted from Josey, S. A. et al.,
Nature 636, 635-639 (2024), https://doi.org/10.1038/s41586-024-08368-y.
Cool colours for the Ostwald viscometers, warm colours for the Bingham viscometers."""
import logging
import os
import pathlib
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import font_manager

logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)

ROOT = pathlib.Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
LANG = os.environ.get("HB_LANG", "en")          # en, zh, ru, kk
FIGDIR = ROOT / "figures" / LANG
FIGSIZE = (4.3, 3.15)      # inches: printed size in the 14.5 cm text block

INK, INK2, GRID = "#0b0b0b", "#52514e", "#dddcd7"

# 14-stop palette (cool plum -> indigo -> blue -> neutral -> peach -> crimson)
JOSEY_RGB = (
    (128, 46, 128), (89, 51, 115), (77, 51, 153), (77, 102, 179), (77, 153, 191),
    (153, 204, 230), (224, 236, 243), (251, 229, 216), (251, 204, 180), (245, 170, 137),
    (228, 128, 102), (208, 85, 72), (184, 37, 49), (153, 26, 38),
)
_NAMES = ("plum", "violet", "indigo", "cobalt", "cerulean", "sky", "ice", "peach",
          "apricot", "salmon", "coral", "vermilion", "crimson", "carmine")
COLORS = {n: "#%02x%02x%02x" % rgb for n, rgb in zip(_NAMES, JOSEY_RGB)}

# one colour and one marker per instrument, the same in every figure;
# "text" is the shade used for labels (at least 4.5:1 contrast on white)
INSTR = {
    "O1": dict(label="Ostwald No. 1", color=COLORS["cobalt"], text=COLORS["cobalt"],
               marker="o", mfc="white"),
    "O2": dict(label="Ostwald No. 2", color=COLORS["cerulean"], text="#2e7399",
               marker="x", mfc=COLORS["cerulean"]),
    "B3": dict(label="Bingham No. 3", color=COLORS["carmine"], text=COLORS["carmine"],
               marker="^", mfc="white"),
    "B2": dict(label="Bingham No. 2", color=COLORS["vermilion"], text="#b8443a",
               marker="s", mfc="white"),
}

# Text drawn inside the figures, by language (keys are the English strings).
STRINGS = {
 "zh": {
  "Ostwald No. 1": "奥斯特瓦尔德 1 号", "Ostwald No. 2": "奥斯特瓦尔德 2 号",
  "Bingham No. 3": "宾汉 3 号", "Bingham No. 2": "宾汉 2 号",
  "van Rossem": "范·罗瑟姆", "Kirchhof": "基希霍夫", "van Rossem, typical curves": "范·罗瑟姆，典型曲线",
  "Herschel and Bulkley, Ostwald No. 1": "赫歇尔和巴克利，奥斯特瓦尔德 1 号",
  "Herschel and Bulkley, Ostwald No. 2": "赫歇尔和巴克利，奥斯特瓦尔德 2 号",
  "Concentration (per cent)": "浓度（%）", "Relative time of flow": "相对流出时间",
  "Pressure (g. per sq. cm.)": "压力（g/cm²）", "Flow (c.c. per sec.)": "流量（cm³/s）",
  "Yield shear value, $f$ (dynes per sq. cm.)": "屈服剪切值 $f$（dyn/cm²）",
  "Mobility, $1/S$ (sq. cm. per dyne-sec.)": "流动度 $1/S$（cm²/(dyn·s)）",
  "Stiffness, $S$ (dyne-sec. per sq. cm.)": "刚度 $S$（dyn·s/cm²）",
  "Mobility (full lines)": "流动度（实线）", "Stiffness\n(dashed lines)": "刚度\n（虚线）",
  r"$\log P$ or $\log\,(P-K)$  ($P$ in g. per sq. cm.)": r"$\log P$ 或 $\log\,(P - K)$（$P$ 单位 g/cm²）",
  r"$\log q$  ($q$ in c.c. per sec.)": r"$\log q$（$q$ 单位 cm³/s）",
  "Exponent, $n$": "指数 $n$",
  "Exponent $n$\n(dashed line)": "指数 $n$（虚线）",
  "$I$ (full line)": "$I$（实线）",
 },
 "ru": {
  "Ostwald No. 1": "Оствальд № 1", "Ostwald No. 2": "Оствальд № 2",
  "Bingham No. 3": "Бингам № 3", "Bingham No. 2": "Бингам № 2",
  "van Rossem": "ван Россем", "Kirchhof": "Кирхгоф", "van Rossem, typical curves": "ван Россем, типичные кривые",
  "Herschel and Bulkley, Ostwald No. 1": "Гершель и Балкли, Оствальд № 1",
  "Herschel and Bulkley, Ostwald No. 2": "Гершель и Балкли, Оствальд № 2",
  "Concentration (per cent)": "Концентрация, %", "Relative time of flow": "Относительное время истечения",
  "Pressure (g. per sq. cm.)": "Давление, г/см²", "Flow (c.c. per sec.)": "Расход, см³/с",
  "Yield shear value, $f$ (dynes per sq. cm.)": "Предельное напряжение сдвига $f$, дин/см²",
  "Mobility, $1/S$ (sq. cm. per dyne-sec.)": "Подвижность $1/S$, см²/(дин·с)",
  "Stiffness, $S$ (dyne-sec. per sq. cm.)": "Жёсткость $S$, дин·с/см²",
  "Mobility (full lines)": "Подвижность (сплошные линии)", "Stiffness\n(dashed lines)": "Жёсткость\n(штриховые линии)",
  r"$\log P$ or $\log\,(P-K)$  ($P$ in g. per sq. cm.)": r"$\log P$ или $\log\,(P-K)$ ($P$ в г/см²)",
  r"$\log q$  ($q$ in c.c. per sec.)": r"$\log q$ ($q$ в см³/с)",
  "Exponent, $n$": "Показатель $n$",
  "Exponent $n$\n(dashed line)": "Показатель $n$\n(штриховая линия)",
  "$I$ (full line)": "$I$ (сплошная линия)",
 },
 "kk": {
  "Ostwald No. 1": "Оствальд № 1", "Ostwald No. 2": "Оствальд № 2",
  "Bingham No. 3": "Бингам № 3", "Bingham No. 2": "Бингам № 2",
  "van Rossem": "ван Россем", "Kirchhof": "Кирхгоф", "van Rossem, typical curves": "ван Россем, типтік қисықтар",
  "Herschel and Bulkley, Ostwald No. 1": "Гершель мен Балкли, Оствальд № 1",
  "Herschel and Bulkley, Ostwald No. 2": "Гершель мен Балкли, Оствальд № 2",
  "Concentration (per cent)": "Концентрация, %", "Relative time of flow": "Салыстырмалы ағу уақыты",
  "Pressure (g. per sq. cm.)": "Қысым, г/см²", "Flow (c.c. per sec.)": "Шығын, см³/с",
  "Yield shear value, $f$ (dynes per sq. cm.)": "Аққыштық шегіндегі ығысу кернеуі $f$, дин/см²",
  "Mobility, $1/S$ (sq. cm. per dyne-sec.)": "Қозғалғыштық $1/S$, см²/(дин·с)",
  "Stiffness, $S$ (dyne-sec. per sq. cm.)": "Қатаңдық $S$, дин·с/см²",
  "Mobility (full lines)": "Қозғалғыштық (тұтас сызықтар)", "Stiffness\n(dashed lines)": "Қатаңдық\n(үзік сызықтар)",
  r"$\log P$ or $\log\,(P-K)$  ($P$ in g. per sq. cm.)": r"$\log P$ немесе $\log\,(P-K)$ ($P$, г/см²)",
  r"$\log q$  ($q$ in c.c. per sec.)": r"$\log q$ ($q$, см³/с)",
  "Exponent, $n$": "Дәреже көрсеткіші $n$",
  "Exponent $n$\n(dashed line)": "Дәреже көрсеткіші $n$\n(үзік сызық)",
  "$I$ (full line)": "$I$ (тұтас сызық)",
 },
}

def T(text):
    """Return the figure text in the current language."""
    return STRINGS.get(LANG, {}).get(text, text)

def dec_str(s):
    """Format decimal separator according to language convention (. for en/zh, , for ru/kk)."""
    return str(s).replace(".", ",") if LANG in ("ru", "kk") else str(s)

for _k in INSTR:
    INSTR[_k]["label"] = T(INSTR[_k]["label"])

def _register_fonts():
    candidates = list(font_manager.findSystemFonts())
    extra_dir = os.environ.get("HB_FONT_DIR")
    if extra_dir and pathlib.Path(extra_dir).is_dir():
        for ext in ("*.otf", "*.ttf"):
            candidates.extend(str(p) for p in pathlib.Path(extra_dir).glob(ext))
    wanted = ("texgyreschola", "freeserif", "notoserifcjk")
    for f in candidates:
        low = pathlib.Path(f).name.lower()
        if "-vf." in low:
            continue
        if any(w in low for w in wanted):
            try:
                font_manager.fontManager.addfont(f)
            except Exception:
                pass

def apply_style():
    _register_fonts()
    avail = {f.name for f in font_manager.fontManager.ttflist}
    pref = {
        "en": ["TeX Gyre Schola", "DejaVu Serif"],
        "zh": ["Noto Serif CJK SC", "SimSun", "AR PL UMing CN", "Microsoft YaHei", "Noto Serif SC", "DejaVu Serif"],
        "ru": ["FreeSerif", "DejaVu Serif"],
        "kk": ["FreeSerif", "DejaVu Serif"],
    }[LANG]
    serif = [f for f in pref if f in avail] or ["DejaVu Serif"]
    math_pref = "TeX Gyre Schola" if LANG in ("en", "zh") else "FreeSerif"
    math_fam = math_pref if math_pref in avail else "DejaVu Serif"
    math_rm = math_fam

    mpl.rcParams.update({
        "font.family": "serif",
        "font.serif": serif,
        "mathtext.fontset": "custom",
        "mathtext.rm": math_rm,
        "mathtext.it": f"{math_fam}:italic",
        "mathtext.bf": f"{math_fam}:bold",
        "mathtext.bfit": f"{math_fam}:italic:bold",
        "mathtext.cal": f"{math_fam}:italic",
        "mathtext.sf": math_rm,
        "mathtext.tt": "DejaVu Sans Mono",
        "axes.unicode_minus": True,
        "font.size": 8.5, "axes.labelsize": 8.5, "legend.fontsize": 7.5,
        "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
        "axes.edgecolor": INK2, "axes.labelcolor": INK, "axes.linewidth": 0.9,
        "xtick.color": INK2, "ytick.color": INK2,
        "xtick.major.width": 0.9, "ytick.major.width": 0.9,
        "xtick.minor.visible": True, "ytick.minor.visible": True,
        "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.5,
        "axes.spines.top": True, "axes.spines.right": True,
        "xtick.top": True, "ytick.right": True,
        "xtick.direction": "in", "ytick.direction": "in",
        "lines.linewidth": 1.5, "lines.markersize": 5, "lines.markeredgewidth": 1.1,
        "legend.frameon": False, "savefig.bbox": "tight", "pdf.fonttype": 42,
    })

def mark(ax, x, y, key, **kw):
    s = INSTR[key]
    return ax.plot(x, y, ls="none", marker=s["marker"], mfc=s["mfc"], mec=s["color"],
                   color=s["color"], label=kw.pop("label", s["label"]), zorder=3, **kw)

def smooth(x, y, n=200, x0=None, x1=None):
    """Monotone cubic (PCHIP) curve through the points, for guide lines only."""
    import numpy as np
    from scipy.interpolate import PchipInterpolator
    x, y = np.asarray(x, float), np.asarray(y, float)
    o = np.argsort(x); x, y = x[o], y[o]
    xs = np.linspace(x[0] if x0 is None else x0, x[-1] if x1 is None else x1, n)
    return xs, PchipInterpolator(x, y, extrapolate=True)(xs)

def _comma_formatter(ticks):
    if len(ticks) < 2:
        return None
    step = abs(float(ticks[1] - ticks[0]))
    if step <= 0:
        return None
    ndec = 2
    for d in range(6):
        if abs(round(step * (10 ** d)) - step * (10 ** d)) < 1e-6:
            ndec = d
            break
    def _fmt(val, pos=None):
        if abs(val) < 1e-12:
            val = 0.0
        return f"{val:.{ndec}f}".replace(".", ",").replace("-", "\u2212")
    return mpl.ticker.FuncFormatter(_fmt)

def apply_comma_ticks(fig):
    """Use decimal commas on numeric ticks for Russian and Kazakh editions."""
    if LANG not in ("ru", "kk"):
        return
    for ax in fig.axes:
        xf = _comma_formatter(ax.get_xticks())
        if xf is not None:
            ax.xaxis.set_major_formatter(xf)
        yf = _comma_formatter(ax.get_yticks())
        if yf is not None:
            ax.yaxis.set_major_formatter(yf)

def save(fig, name):
    apply_comma_ticks(fig)
    FIGDIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGDIR / f"kz_{name}.png", dpi=300)
