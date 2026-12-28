"""make_paper_figures.py -- Figure 1, Figure 2 and Appendix Figure A1 of the paper, as they appear in the manuscript.
Inputs: data/human_rt_trials_pos4-8.csv, data/surprisal_long.csv,
        results/08_was_being_current_plus_preceding_surprisal.csv (written by analyze_surprisal.R)
Outputs: figures/Fig_human_vs_surprisal.png, figures/Fig_coefficients_was_being.png,
         figures/FigA1_surprisal_by_model_paper.png
Run from the repository root, after analyze_surprisal.R: python scripts/make_paper_figures.py
"""
import pandas as pd, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; DATA = ROOT / "data"; RES = ROOT / "results"; FIG = ROOT / "figures"; FIG.mkdir(exist_ok=True)
POS = ["Verb", "Det", "NP2", "was", "being"]
COND = ["AA", "AN", "IA", "IN"]
LABEL = {"AA": "Animate/Alt", "AN": "Animate/Non-alt", "IA": "Inanimate/Alt", "IN": "Inanimate/Non-alt"}
STYLE = {"AA": dict(color="#d62728", ls="-", marker="o"), "AN": dict(color="#d62728", ls="--", marker="s"),
         "IA": dict(color="#1f77b4", ls="-", marker="o"), "IN": dict(color="#1f77b4", ls="--", marker="s")}

# ---------- Figure 1: human reading times (a) and mean surprisal of the six models (b) ----------
hum = pd.read_csv(DATA / "human_rt_trials_pos4-8.csv")
hum = hum[(hum.rt >= 100) & (hum.rt <= 3000)]
pm = hum.groupby(["subject", "condition", "position"])["rt"].mean().reset_index()
m1 = pm.groupby(["condition", "position"])["rt"].mean().unstack(); s1 = pm.groupby(["condition", "position"])["rt"].sem().unstack()
sur = pd.read_csv(DATA / "surprisal_long.csv"); sur = sur[sur.position.isin(POS)]
mm = sur.groupby(["model", "condition", "position"])["surprisal"].mean().reset_index()
m2 = mm.groupby(["condition", "position"])["surprisal"].mean().unstack(); s2 = mm.groupby(["condition", "position"])["surprisal"].sem().unstack()
fig, axes = plt.subplots(1, 2, figsize=(11.7, 4.2)); x = np.arange(len(POS))
for ax, m, s, yl, ttl in [(axes[0], m1, s1, "Mean RT (ms)", f"Human reading time (Korean L2, N = {hum.subject.nunique()})"),
                          (axes[1], m2, s2, "Surprisal (bits)", "LM surprisal (mean of 6 models)")]:
    for c in COND:
        ax.errorbar(x, m.loc[c, POS], yerr=s.loc[c, POS], label=LABEL[c], capsize=2, lw=1.6, ms=6, **STYLE[c])
    ax.set_xticks(x); ax.set_xticklabels(POS); ax.set_ylabel(yl); ax.set_title(ttl)
axes[0].legend(frameon=False, fontsize=8, loc="upper left")
fig.tight_layout(); fig.savefig(FIG / "Fig_human_vs_surprisal.png", dpi=100); plt.close(fig)

# ---------- Figure A1: surprisal by condition and position for each model (SE across the eight sentences) ----------
MODELS = ["gpt2-small", "gpt2-medium", "gpt2-large", "smollm2-135m", "smollm2-360m", "smollm2-1.7b"]
fig, axes = plt.subplots(2, 3, figsize=(11.72, 6.36), sharey=True)
for ax, mdl in zip(axes.ravel(), MODELS):
    d = sur[sur.model == mdl]
    m = d.groupby(["condition", "position"])["surprisal"].mean().unstack(); s = d.groupby(["condition", "position"])["surprisal"].sem().unstack()
    for c in COND:
        ax.errorbar(x, m.loc[c, POS], yerr=s.loc[c, POS], label=LABEL[c], capsize=2, lw=1.4, ms=4, **STYLE[c])
    ax.set_xticks(x); ax.set_xticklabels(POS); ax.set_title(mdl)
for ax in axes[:, 0]: ax.set_ylabel("Surprisal (bits)")
axes[0, 0].legend(frameon=False, fontsize=7, loc="upper right")
fig.tight_layout(); fig.savefig(FIG / "FigA1_surprisal_by_model_paper.png", dpi=100); plt.close(fig)

# ---------- Figure 2: coefficients at was and being, without and with surprisal ----------
w = pd.read_csv(RES / "08_was_being_current_plus_preceding_surprisal.csv")
terms = [("anim_b", "Animacy\n(A \u2212 I)"), ("alt_b", "Alternation\n(Alt \u2212 Non)"), ("int_b", "Interaction")]
plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False})
fig, axes = plt.subplots(1, 2, figsize=(10, 4.72), sharey=True)
for ax, pos, ttl in [(axes[0], "was", "(a) was"), (axes[1], "being", "(b) being")]:
    d = w[w.position == pos]; base = d[d.model.str.startswith("none")].iloc[0]; lm = d[~d.model.str.startswith("none")]
    xs = np.arange(3); bw = 0.36
    ax.bar(xs - bw / 2, [base[t] for t, _ in terms], bw, color="#9e9e9e", label="Without surprisal")
    mean = np.array([lm[t].mean() for t, _ in terms]); lo = np.array([lm[t].min() for t, _ in terms]); hi = np.array([lm[t].max() for t, _ in terms])
    ax.bar(xs + bw / 2, mean, bw, color="#c0392b", label="With surprisal (current + previous word; range over 6 LMs)")
    ax.errorbar(xs + bw / 2, mean, yerr=[mean - lo, hi - mean], fmt="none", ecolor="black", capsize=4, lw=1.2)
    ax.axhline(0, color="black", lw=1); ax.set_xticks(xs); ax.set_xticklabels([l for _, l in terms], fontsize=11); ax.set_title(ttl, style="italic", fontsize=12)
    ax.spines["bottom"].set_visible(True)
axes[0].set_ylabel("Coefficient (log RT)", fontsize=11)
h, l = axes[0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=2, frameon=False, fontsize=11)
fig.tight_layout(rect=(0, 0.08, 1, 1)); fig.savefig(FIG / "Fig_coefficients_was_being.png", dpi=300); plt.close(fig)
print("wrote figures to", FIG)
