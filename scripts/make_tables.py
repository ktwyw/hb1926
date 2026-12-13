"""Write the 1926 tables as MyST Markdown snippets, one set per language, from the CSV files in data/.
The numbers are printed with the digits of the 1926 print. Output: papers/_tables/<lang>/tableN.md
Usage: python scripts/make_tables.py"""
import pathlib
import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
DATA, OUT = ROOT / "data", ROOT / "papers" / "_tables"

H = {
 "en": dict(rubber="Rubber, per cent", rel="Relative viscosity", vr="Tests by van Rossem",
            kh="Kirchhof (benzene: 7.6 sec. at 18 °C, 64.4 °F)",
            hb="Tests by Herschel and Bulkley", o1="Herschel and Bulkley, Ostwald No. 1 (benzene: 17.4 sec. at 30 °C, 86 °F)",
            o2="Herschel and Bulkley, Ostwald No. 2 (benzene: 12.3 sec. at 30 °C, 86 °F)",
            O1="Ostwald No. 1", O2="Ostwald No. 2", B3="Bingham No. 3", B2="Bingham No. 2",
            conc="Conc., per cent", P="Pressure, g. per sq. cm", q="Flow, c.c. per sec.",
            visc="Bingham viscometer No.", n="Exponent, $n$", I="$I$", K="Initial pressure, $K$, g. per sq. cm",
            concfull="Concentration, per cent", dia="diameter", Ostw="Ostwald viscometer No.", qt="$Q$, c.c.",
            cm="cm", sep=", ", num_suf=""),
 "zh": dict(rubber="橡胶，%", rel="相对黏度", vr="范·罗瑟姆的试验",
            kh="基希霍夫（苯：18 °C，64.4 °F 下 7.6 秒）",
            hb="赫歇尔和巴克利的试验", o1="赫歇尔和巴克利，奥斯特瓦尔德 1 号（苯：30 °C，86 °F 下 17.4 秒）",
            o2="赫歇尔和巴克利，奥斯特瓦尔德 2 号（苯：30 °C，86 °F 下 12.3 秒）",
            O1="奥斯特瓦尔德 1 号", O2="奥斯特瓦尔德 2 号", B3="宾汉 3 号", B2="宾汉 2 号",
            conc="浓度，%", P="压力，g/cm²", q="流量，cm³/s",
            visc="宾汉黏度计", n="指数 $n$", I="$I$", K="初始压力 $K$，g/cm²",
            concfull="浓度，%", dia="直径", Ostw="奥斯特瓦尔德黏度计", qt="$Q$，cm³",
            cm="cm", sep="，", num_suf=" 号"),
 "ru": dict(rubber="Каучук, %", rel="Относительная вязкость", vr="Опыты ван Россема",
            kh="Кирхгоф (бензол: 7,6 с при 18 °C, 64,4 °F)",
            hb="Опыты Гершеля и Балкли", o1="Гершель и Балкли, Оствальд № 1 (бензол: 17,4 с при 30 °C, 86 °F)",
            o2="Гершель и Балкли, Оствальд № 2 (бензол: 12,3 с при 30 °C, 86 °F)",
            O1="Оствальд № 1", O2="Оствальд № 2", B3="Бингам № 3", B2="Бингам № 2",
            conc="Конц., %", P="Давление, г/см²", q="Расход, см³/с",
            visc="Вискозиметр Бингама №", n="Показатель $n$", I="$I$", K="Начальное давление $K$, г/см²",
            concfull="Концентрация, %", dia="диаметр", Ostw="Вискозиметр Оствальда №", qt="$Q$, см³",
            cm="см", sep=", ", num_suf=""),
 "kk": dict(rubber="Каучук, %", rel="Салыстырмалы тұтқырлық", vr="Ван Россем тәжірибелері",
            kh="Кирхгоф (бензол: 18 °C, 64,4 °F кезінде 7,6 с)",
            hb="Гершель мен Балкли тәжірибелері", o1="Гершель мен Балкли, Оствальд № 1 (бензол: 30 °C, 86 °F кезінде 17,4 с)",
            o2="Гершель мен Балкли, Оствальд № 2 (бензол: 30 °C, 86 °F кезінде 12,3 с)",
            O1="Оствальд № 1", O2="Оствальд № 2", B3="Бингам № 3", B2="Бингам № 2",
            conc="Конц., %", P="Қысым, г/см²", q="Шығын, см³/с",
            visc="Бингам вискозиметрі №", n="Дәреже көрсеткіші $n$", I="$I$", K="Бастапқы қысым $K$, г/см²",
            concfull="Концентрация, %", dia="диаметрі", Ostw="Оствальд вискозиметрі №", qt="$Q$, см³",
            cm="см", sep=", ", num_suf=""),
}
DEC = {"en": ".", "zh": ".", "ru": ",", "kk": ","}   # decimal separator of the language

def dec(s, lang):
    return s.replace(".", DEC[lang])

def row(cells):
    return "| " + " | ".join(cells) + " |"

def table1(h, lang):
    t = pd.read_csv(DATA / "table1_relative_time_of_flow.csv")
    out = [row(["", h["rubber"], h["rel"]]), "|:--|--:|--:|"]
    def block(title, sub, fc, fv):
        out.append(row([f"**{title}**", "", ""]))
        for _, r in sub.iterrows():
            out.append(row(["", dec(fc(r.rubber_pct), lang), dec(fv(r.relative_time_of_flow), lang)]))
    block(h["vr"], t[t.source == "van Rossem"], lambda c: f"{c:.2f}", lambda v: f"{v:.1f}")
    block(h["kh"], t[t.source == "Kirchhof"], lambda c: f"{c:.1f}", lambda v: f"{v:.1f}")
    hb = lambda v: f"{v:.2f}" if v < 30 else f"{v:.1f}"
    block(h["o1"], t[t.source.str.endswith("No. 1")], lambda c: f"{c:.3f}", hb)
    block(h["o2"], t[t.source.str.endswith("No. 2")], lambda c: f"{c:.3f}", hb)
    return "\n".join(out)

def table2(h, lang):
    t = pd.read_csv(DATA / "table2_viscometers.csv").set_index("viscometer")
    cols = ["O1", "O2", "B3", "B2"]
    out = [row([""] + [h[c] for c in cols]), "|:--|--:|--:|--:|--:|"]
    out.append(row([f"$d${h['sep']}{h['cm']}"] + [dec(f"{t.d_cm[c]:.4f}", lang) for c in cols]))
    out.append(row([f"$l${h['sep']}{h['cm']}"] + [dec(f"{t.l_cm[c]:.1f}", lang) for c in cols]))
    out.append(row([h["qt"]] + [dec(f"{t.Q_cm3[c]:.3f}", lang) for c in cols]))
    out.append(row([h["qt"].replace("$Q$", "$d^4/l$")] +
                   [dec(np.format_float_positional(t.d4_over_l_cm3_printed[c], trim="-"), lang) for c in cols]))
    return "\n".join(out)

def conc3(c):
    return f"{c:.2f}" if round(c, 3) in (1.21, 1.19) else f"{c:.3f}"

def table3(h, lang):
    """Three column blocks, as in the 1926 print; a concentration in parentheses continues a series."""
    t = pd.read_csv(DATA / "table3_flow_pressure.csv")
    items = []                                   # (kind, conc, P, q)
    for v, num in (("B3", 3), ("B2", 2)):
        short = {"en": ("Bingham", f"No. {num}"), "zh": ("宾汉", f"{num} 号"),
                 "ru": ("Бингам", f"№ {num}"), "kk": ("Бингам", f"№ {num}")}[lang]
        items.append(("head", f"**{short[0]}**", f"**{short[1]}**", ""))
        for c, g in t[t.viscometer == v].groupby("conc_pct", sort=False):
            for k, (_, r) in enumerate(g.iterrows()):
                items.append(("row", conc3(c) if k == 0 else "", f"{r.P_g_per_cm2:.1f}", f"{r.q_cm3_per_s:.3f}", conc3(c)))
    nblk = 3; size = -(-len(items) // nblk)
    blocks = [items[i * size:(i + 1) * size] for i in range(nblk)]
    for b in blocks[1:]:                         # continued series at the top of a block
        if b and b[0][0] == "row" and b[0][1] == "":
            b[0] = ("row", f"({b[0][4]})", b[0][2], b[0][3], b[0][4])
    out = [row([h["conc"], h["P"], h["q"]] * nblk), "|" + "--:|" * (3 * nblk)]
    for i in range(size):
        cells = []
        for b in blocks:
            if i < len(b):
                it = b[i]
                cells += ([dec(it[1], lang), dec(it[2], lang), dec(it[3], lang)] if it[0] == "row" else [it[1], it[2], it[3]])
            else:
                cells += ["", "", ""]
        out.append(row(cells))
    return "\n".join(out)

def table4(h, lang):
    t = pd.read_csv(DATA / "table4_constants.csv"); d = pd.read_csv(DATA / "table2_viscometers.csv").set_index("viscometer")
    out = [row([h["concfull"], h["n"], h["I"], h["K"]]), "|--:|--:|--:|--:|"]
    names = {"O1": (h["Ostw"], 1), "O2": (h["Ostw"], 2), "B3": (h["visc"], 3), "B2": (h["visc"], 2)}
    for v in ["O1", "O2", "B3", "B2"]:
        nm, num = names[v]
        out.append(row([f"**{nm} {num}{h['num_suf']}{h['sep']}{h['dia']} = {dec(f'{d.d_cm[v]:.4f}', lang)} {h['cm']}**", "", "", ""]))
        for _, r in t[t.viscometer == v].iterrows():
            out.append(row([dec(f"{r.conc_pct:.3f}", lang), dec(f"{r.n:.2f}", lang), dec(f"{r.I:.5f}", lang), f"{int(r.K_g_per_cm2)}"]))
    return "\n".join(out)

if __name__ == "__main__":
    for lang, h in H.items():
        d = OUT / lang; d.mkdir(parents=True, exist_ok=True)
        for k, fn in enumerate((table1, table2, table3, table4), start=1):
            (d / f"table{k}.md").write_text(fn(h, lang) + "\n", encoding="utf8")
    print("tables written for", ", ".join(H))
