"""gen_compare.py -- consolidated security/performance comparison of all seven key schedules (one table, one
figure, macros). Every number is read from the result files written by the other scripts."""
import json, math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = json.load(open("results/eval.json")); HW = json.load(open("results/hw_variant/eval.json"))
G = json.load(open("results/gift/eval.json")); GL = json.load(open("results/gift/linear_bypass.json"))
SAT = {(r["mode"], r["rounds"]): r for r in json.load(open("results/gift/sat_rk.json"))["rows"]}
MILP = json.load(open("results/milp_rk.json"))
LB = json.load(open("results/linear_bypass.json"))
GT = json.load(open("c_bench/gift_timing.json")); T10 = json.load(open("c_bench/timing_10runs.json"))
SP = json.load(open("c_bench/speed.json"))
AG = json.load(open("hw/area_gift_nangate45.json")); AN = json.load(open("hw/area_nangate45.json"))
med = lambda k: sorted(r[k]["tsc_cycles_per_key"] for r in T10)[len(T10) // 2]
mac = dict(l.split("}{", 1) for l in [x.strip()[len("\\newcommand{\\"):-1] for x in open("paper_macros.tex") if x.startswith("\\newcommand")])

def sat(mode, r):
    q = SAT.get((mode, r))
    if q is None: return "--"
    return str(q["value"]) if q.get("optimal") else f"$\\ge${q['lower_bound']}"
def milp(name, r):
    for row in MILP if isinstance(MILP, list) else MILP.get("rows", []):
        if row.get("config") == name and row.get("rounds") == r and row.get("optimal"): return str(round(row["best_found"]))
    return "--"
def area(src, k):
    v = src.get(k)
    return v["GE"] if isinstance(v, dict) and "GE" in v else None

rows = [
 # name, prob-1, T_lin, RK 7r, RK 8r, rounds to diffusion, S-boxes, cycles, cpb n=1, cpb n=64, GE, warm-up
 ("GIFT-64", "yes", "$\\infty$", sat("rk-orig", 7), sat("rk-orig", 8), mac["gRoundsO"], "0", f"{GT['GIFT-64']['cycles_median']:.0f}",
  SP["GIFT-64"]["1"], SP["GIFT-64"]["64"], AG["GIFT-64"]["GE"], "0"),
 ("GAKS-GIFT", "no", str(GL["T_lin"]), sat("rk-gaks-free", 7), sat("rk-gaks-free", 8), mac["gRoundsG"], mac["gSbox"], f"{GT['GAKS-GIFT']['cycles_median']:.0f}",
  SP["GAKS-GIFT"]["1"], SP["GAKS-GIFT"]["64"], AG["GAKS-GIFT"]["GE"], mac["gW"]),
 ("PRESENT-80", "yes", mac["tlinP"], milp("PRESENT-80 related-key", 7), "--", mac["pRounds"], "31", mac["cycP"],
  SP["PRESENT-80"]["1"], SP["PRESENT-80"]["64"], area(AN, "PRESENT-80"), "0"),
 ("GAKS-PRESENT", "no", mac["tlinGP"], "--", "--", mac["gpRounds"], mac["sboxGAKSP"], mac["cycGP"],
  SP["GAKS-PRESENT"]["1"], SP["GAKS-PRESENT"]["64"], area(AN, "GAKS-PRESENT"), mac["wPRESENT"]),
 ("DES", "yes", "$\\infty$", "--", "--", mac["roundsDES"], "0", mac["cycDES"], None, None, area(AN, "DES"), "0"),
 ("GAKS-DES", "no", mac["tlinGD"], "--", "--", mac["roundsGAKS"], mac["sboxGAKS"], mac["cycGD"], None, None, area(AN, "GAKS-DES"), mac["wDES"]),
 ("GAKS-DES-HW", "no", mac["hwTlin"], "--", "--", mac["hwRounds"], mac["hwSbox"], "--", None, None, area(AN, "GAKS-DES-HW"), mac["hwW"]),
]
f = lambda v: "--" if v is None else (f"{v:.0f}" if isinstance(v, (int, float)) else v)
L = ["\\begin{tabular}{l ccccc @{\\hspace{10pt}} cccccc}", "\\toprule",
     " & \\multicolumn{5}{c}{Security} & \\multicolumn{6}{c}{Cost and speed} \\\\",
     "\\cmidrule(lr){2-6}\\cmidrule(lr){7-12}",
     "Schedule & \\shortstack{1-bit $\\Delta K$\\\\w.p.~1} & $T_{\\mathrm{lin}}$ & \\shortstack{RK bound\\\\7 rds} & \\shortstack{RK bound\\\\8 rds} & \\shortstack{rounds to\\\\diffusion} & \\shortstack{S-boxes\\\\per set-up} & \\shortstack{set-up\\\\cycles} & \\shortstack{cpb\\\\$n{=}1$} & \\shortstack{cpb\\\\$n{=}64$} & GE & \\shortstack{warm-up\\\\updates} \\\\",
     "\\midrule"]
for i, r in enumerate(rows):
    if i in (2, 4): L.append("\\midrule")
    L.append(" & ".join([r[0], r[1], r[2], r[3], r[4], r[5], r[6], r[7], f(r[8]), f(r[9]), f(r[10]), r[11]]) + " \\\\")
L += ["\\bottomrule", "\\end{tabular}"]
open("table_compare.tex", "w").write("\n".join(L))

# macros for the end-to-end speed paragraph
new = {"spGOne": f"{SP['GIFT-64']['1']:.0f}", "spGGOne": f"{SP['GAKS-GIFT']['1']:.0f}",
       "spOvOne": f"{SP['overhead_GAKS-GIFT']['1']:.0f}", "spOvEight": f"{SP['overhead_GAKS-GIFT']['8']:.0f}",
       "spOvSixtyFour": f"{SP['overhead_GAKS-GIFT']['64']:.1f}", "spOvFiveTwelve": f"{SP['overhead_GAKS-GIFT']['512']:.1f}",
       "spPOvOne": f"{SP['overhead_GAKS-PRESENT']['1']:.0f}", "spPOvSixtyFour": f"{SP['overhead_GAKS-PRESENT']['64']:.1f}",
       "spGcpb": f"{SP['GIFT-64']['4096']:.0f}"}
txt = open("paper_macros.tex").read()
for k, v in new.items():
    line = f"\\newcommand{{\\{k}}}{{{v}}}\n"
    if f"\\newcommand{{\\{k}}}" not in txt: txt += line
open("paper_macros.tex", "w").write(txt)

# figure: (a) end-to-end overhead vs blocks per key, (b) area against S-box bypass length
plt.rcParams.update({"font.family": "serif", "font.size": 9, "axes.grid": True, "grid.alpha": 0.3, "savefig.bbox": "tight"})
fig, ax = plt.subplots(1, 2, figsize=(7, 2.6))
ns = [1, 8, 64, 512, 4096]
for k, c, lab in (("overhead_GAKS-GIFT", "#1f4e9c", "GAKS-GIFT vs GIFT-64"), ("overhead_GAKS-PRESENT", "#d08c2a", "GAKS-PRESENT vs PRESENT-80")):
    ys = [SP[k][str(n)] for n in ns]; ax[0].plot(ns, ys, "o-", color=c, ms=3, label=lab)
    for n, y in list(zip(ns, ys))[:3]: ax[0].annotate(f"{y:.1f}%" if abs(y) < 10 else f"{y:.0f}%", (n, y), textcoords="offset points", xytext=(4, 2 if c == "#1f4e9c" else -10), fontsize=6.5, color=c)
ax[0].set_xscale("log", base=2); ax[0].set_xticks(ns); ax[0].set_xticklabels([str(n) for n in ns]); ax[0].set_ylim(-8, 170)
ax[0].axhline(0, color="k", lw=0.5); ax[0].set_xlabel("blocks encrypted per key $n$")
ax[0].set_ylabel("end-to-end overhead (%)"); ax[0].set_title("(a) speed: key set-up + $n$ blocks"); ax[0].legend(fontsize=7)
pts = [("GIFT-64", AG["GIFT-64"]["GE"], None, "#7f7f7f"), ("GAKS-GIFT", AG["GAKS-GIFT"]["GE"], GL["T_lin"], "#1f4e9c"),
       ("PRESENT-80", area(AN, "PRESENT-80"), int(mac["tlinP"]), "#7f7f7f"), ("GAKS-PRESENT", area(AN, "GAKS-PRESENT"), int(mac["tlinGP"]), "#d08c2a"),
       ("DES", area(AN, "DES"), None, "#7f7f7f"), ("GAKS-DES", area(AN, "GAKS-DES"), int(mac["tlinGD"]), "#2a8c4a"),
       ("GAKS-DES-HW", area(AN, "GAKS-DES-HW"), int(mac["hwTlin"]), "#2a8c4a")]
TOP = 26
for nm, ge, tl, c in pts:
    y = TOP if tl is None else tl
    ax[1].scatter(ge, y, color=c, s=18, marker="^" if tl is None else "o", zorder=3)
    off = {"DES": (-12, 5), "GIFT-64": (4, 5), "GAKS-DES-HW": (-20, -11), "GAKS-PRESENT": (-20, 7), "GAKS-GIFT": (4, -10), "GAKS-DES": (-14, 7), "PRESENT-80": (5, 2)}[nm]
    ax[1].annotate(nm, (ge, y), textcoords="offset points", xytext=off, fontsize=6.5)
ax[1].axhline(TOP, color="k", lw=0.5, ls=":"); ax[1].text(5300, TOP - 3.2, "no key-schedule S-box ($T_{\\mathrm{lin}}=\\infty$)", fontsize=6.5, ha="right")
ax[1].set_ylim(0, 29); ax[1].set_xlim(0, 5400); ax[1].set_xlabel("area, round-based (GE, NanGate 45 nm)")
ax[1].set_ylabel("S-box bypass length $T_{\\mathrm{lin}}$ (lower is better)"); ax[1].set_title("(b) security indicator vs area")
plt.savefig("figures/fig_compare.pdf"); plt.savefig("figures/fig_compare.png"); plt.close()
print("\n".join(L)); print(new)
