#!/usr/bin/env python3
"""Extended Data figures supporting main Figs 1-2.

ED_collection (Extended Data Fig. 1) - the reprocessed collection
 a  QC-passing public projects by ProteomeXchange announcement year and enzyme (PXD036769 has no date).
 b  comparisons per project, ranked (log scale); the three largest projects named.
ED_calibration (Extended Data Fig. 2) - calibration in detail
 a  false calls per null comparison, every method (box = IQR, whiskers 5-95th percentile; symlog axis).
 b  ProxLabToolkit by project: share of the project's null splits with >= 1 call; projects whose control groups mix
    control types (PXD018196, PXD027983, PXD069844) highlighted.
 c  false-discovery proportion per spike-in comparison, every method; dashed line 10%.
 d  ProxLabToolkit by project: true and false positives over the project's spike-in comparisons (top 15 by false
    positives).
 e  pooled spike-in false-discovery rate, all comparisons vs comparisons with exchangeable controls (source null split
    with <= 5 ProxLabToolkit calls).
 f  missing-value rule: the detection-limit-aware rule (partial_mnar, default) vs kNN-only and MinProb-only
    imputation, all under the final toolkit statistics on the same 260 spike-in and 260 null splits
    (Results/Benchmark/rerun_final_rules, from rerun_impute_final.R + rerun_eval_final_rules.py). Five measures, each
    rule's value with a bootstrap 95% CI (rule_compare_final); paired differences vs the default in the source data.
Methods shown are those of Fig. 2 (component scores of the toolkit hidden).
Inputs: Results/Benchmark/{benchmark_null,null,spike,spikein_per_comparison,benchmark_summary}.tsv;
        integrated/tables/bait_binding_summary.tsv; integrated/temporal_holdout/project_dates.tsv
Output: Results/BaitInteractomes/figures/ED_collection.{pdf,png}, ED_calibration.{pdf,png} + *_source_data.xlsx
Usage: python3 ed_benchmark_figures.py
"""
import os as _os; _CODE = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # repository root (code)
_HPA_ROOT = _os.environ.get("HPA_ROOT", _CODE)  # data root: Datasets/ and Results/ (see README)
import importlib.util
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker as mt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("adv", f"{HERE}/../panels/fig_toolkit_advantages.py")
adv = importlib.util.module_from_spec(spec)
spec.loader.exec_module(adv)
bf = adv.bf
TK, UNC, SHORT, colour = adv.TK, adv.UNC, adv.SHORT, adv.colour
INK, INK2 = adv.INK, adv.INK2
C_TK, C_UNC, C_OTHER = adv.C_TK, adv.C_UNC, adv.C_OTHER
MUTED, GRID = "#8a8983", "#e8e7e2"
B = _HPA_ROOT
BM = f"{B}/Results/Benchmark"
IN = f"{B}/Results/BaitInteractomes/integrated"
FIG = f"{B}/Results/BaitInteractomes/figures"
DROP = "PXD058982"
MIXED = ["PXD018196", "PXD027983", "PXD069844"]
ORANGE = "#eb6834"
TL = dict(loc="left", fontsize=7, color=INK, fontweight="bold")
TECHC = {"BioID": "#184f95", "TurboID / miniTurbo": "#5b8fd0", "APEX": "#b3cbea"}   # light -> dark blue
G_LIGHT, G_MID, G_DARK = "#b3cbea", "#7fa6db", "#184f95"
KEY = dict(fontsize=5, frameon=False, loc="lower left", bbox_to_anchor=(0, 1.0), borderaxespad=0.2,
           handlelength=0.9, columnspacing=1.2, handletextpad=0.4)   # keys above the plot, under the title


def style(ax, grid="y"):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(MUTED)
        ax.spines[sp].set_linewidth(0.5)
    ax.tick_params(colors=INK2, labelsize=5.4, length=2, width=0.5)
    if grid:
        ax.grid(axis=grid, color=GRID, linewidth=0.4)
        ax.set_axisbelow(True)


def lab(m):
    return "Uncorrected" if m == UNC else SHORT.get(m, m)


# ------------------------------------------------------------------------------------------------ ED collection
# Nature Methods figure style: 183 mm wide, Arial 5-7 pt, lowercase bold 8-pt panel letters, no in-panel titles or
# notes (those are in the legend), thin axes, plain-number log axes, one muted navy ramp (colour-blind safe).
NM_NAVY = ["#dce5ef", "#9db3cc", "#4f6d8f", "#1f3a5f"]          # light -> dark
NM_INK, NM_INK2, NM_AXIS = "#222222", "#444444", "#555555"
MM = 1 / 25.4


def nm_rc():
    plt.rcParams.update({"font.family": "Arial", "font.size": 6, "pdf.fonttype": 42, "ps.fonttype": 42,
                         "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
                         "xtick.minor.width": 0.4, "ytick.minor.width": 0.4, "xtick.major.size": 2.5,
                         "ytick.major.size": 2.5, "xtick.minor.size": 1.5, "ytick.minor.size": 1.5,
                         "axes.labelsize": 6, "xtick.labelsize": 6, "ytick.labelsize": 6, "legend.fontsize": 6,
                         "axes.labelcolor": NM_INK, "xtick.color": NM_INK, "ytick.color": NM_INK,
                         "axes.edgecolor": NM_AXIS, "axes.labelpad": 2})


def nm_style(ax):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)


def nm_letter(fig, ax, letter, dx=-0.075):
    bb = ax.get_position()
    fig.text(bb.x0 + dx, bb.y1 + 0.03, letter, fontsize=8, fontweight="bold", color="black", va="bottom")


def plain_log(ax, axis):
    f = mt.FuncFormatter(lambda v, _: f"{v:,.0f}")
    (ax.yaxis if axis == "y" else ax.xaxis).set_major_formatter(f)
    (ax.yaxis if axis == "y" else ax.xaxis).set_minor_formatter(mt.NullFormatter())


def ed_collection():
    summ = pd.read_csv(f"{IN}/tables/bait_binding_summary.tsv", sep="\t")
    summ = summ[summ.PXD_ID != DROP]
    dates = pd.read_csv(f"{IN}/temporal_holdout/project_dates.tsv", sep="\t")
    tech = summ.groupby("PXD_ID").technology.agg(lambda x: x.mode().iloc[0])
    tmap = {"BioID": "BioID", "TurboID": "TurboID / miniTurbo", "miniTurbo": "TurboID / miniTurbo", "APEX": "APEX"}
    d = dates.assign(year=pd.to_datetime(dates.announce_date, errors="coerce").dt.year)
    d = d[d.dataset.isin(tech.index)].dropna(subset=["year"])
    d["tech"] = d.dataset.map(tech).map(lambda t: tmap.get(t, "other"))

    with plt.rc_context():
        nm_rc()
        fig = plt.figure(figsize=(183 * MM, 62 * MM))
        gs = fig.add_gridspec(1, 2, wspace=0.32, left=0.075, right=0.985, top=0.8, bottom=0.2)

        # a  projects by release year and enzyme
        ax = fig.add_subplot(gs[0, 0])
        years = np.arange(int(d.year.min()), int(d.year.max()) + 1)
        bottom = np.zeros(len(years))
        for t, col in zip(("BioID", "TurboID / miniTurbo", "APEX"), (NM_NAVY[3], NM_NAVY[2], NM_NAVY[1])):
            v = d[d.tech == t].groupby("year").size().reindex(years, fill_value=0).values
            ax.bar(years, v, bottom=bottom, width=0.7, color=col, edgecolor="white", lw=0.4, label=t)
            bottom += v
        ax.yaxis.set_major_locator(mt.MaxNLocator(integer=True))
        ax.set_xticks(years[::2])
        ax.set_xlabel("ProteomeXchange release year")
        ax.set_ylabel("Projects")
        ax.legend(ncol=3, frameon=False, loc="lower left", bbox_to_anchor=(0, 1.0), borderaxespad=0.1,
                  handlelength=0.8, handletextpad=0.4, columnspacing=1.0)
        nm_style(ax)
        nm_letter(fig, ax, "a")

        # b  comparisons per project
        ax = fig.add_subplot(gs[0, 1])
        cpp = summ.groupby("PXD_ID").comparison_id.nunique().sort_values(ascending=False)
        ax.bar(np.arange(len(cpp)), cpp.values, width=0.8, lw=0,
               color=[NM_NAVY[3] if p == "WT1Proximity" else NM_NAVY[1] for p in cpp.index])
        ax.set_yscale("log")
        plain_log(ax, "y")
        ax.set_xlim(-1, len(cpp))
        ax.set_xticks([])
        ax.set_xlabel(f"Projects, ranked (n = {len(cpp)})")
        ax.set_ylabel("Comparisons per project")
        single = int((summ.groupby("PXD_ID").bait_gene.nunique() == 1).sum())
        nm_style(ax)
        nm_letter(fig, ax, "b", dx=-0.07)

        for ext in ("pdf", "png"):
            fig.savefig(f"{FIG}/ED_collection.{ext}", dpi=450)
        plt.close(fig)
    with pd.ExcelWriter(f"{FIG}/ED_collection_source_data.xlsx") as xw:
        d.to_excel(xw, sheet_name="a_years", index=False)
        cpp.to_frame("comparisons").to_excel(xw, sheet_name="b_per_project")
    return dict(single_bait_projects=single, median_tested=summ.proteins_tested.median(),
                median_called=summ.n_binding_proteins.median(), dated_projects=len(d),
                since_2023=int((d.year >= 2023).sum()), largest=", ".join(f"{p} ({v})" for p, v in cpp.head(3).items()))


# ---------------------------------------------------------------------------------------------- ED calibration
TKS = bf.TK_SENS                                                   # toolkit, sensitive setting (q <= 0.10)
NM_GREY, NM_GREY_D = "#bdbcb6", "#8a8983"


RULE_LAB = {"partial_mnar": "Detection-limit-aware (default)", "minprob": "MinProb only", "knn": "kNN only"}
RULE_MEAS = [("sens_default", "Sensitivity,\ndefault threshold"),
             ("sens_matched5", "Sensitivity,\nmatched error"),
             ("fdr_pooled", "Spike-in FDR"),
             ("null_frac_any", "Null comparisons\nwith a call"),
             ("sens_absent", "Recovery, proteins\nabsent from controls")]


def rule_compare_final(n_boot=2000, seed=1):
    """Panel f: each missing-value rule's value for five measures, with bootstrap 95% CIs, plus the paired difference
    (default minus alternative) and its CI. Units resampled: spike-in splits for the spike-in measures, null splits
    for the null measure; the same resamples are used for every rule (paired). The matched-error cut-off of each
    rule (5 false calls per null split, rerun_eval_final_rules.py) is held fixed."""
    d = f"{BM}/rerun_final_rules"
    ps = pd.read_csv(f"{d}/per_split.tsv", sep="\t")
    nl = pd.read_csv(f"{d}/null_per_split.tsv", sep="\t").set_index("null")
    rules = list(RULE_LAB)
    per = {r: ps[ps.rule == r].set_index("split").sort_index() for r in rules}
    idx = per["partial_mnar"].index
    cols = ["tp", "fp", "tp5", "n", "tp_all missing", "n_all missing"]
    S = {r: per[r].loc[idx, cols].to_numpy(float) for r in rules}
    N = {r: nl[r].to_numpy(float) for r in rules}

    def meas(r, i, j):
        x, nc = S[r][i].sum(0), N[r][j]
        return np.array([x[0] / x[3], x[2] / x[3], x[1] / max(1, x[0] + x[1]), (nc > 0).mean(), x[4] / max(1, x[5])])

    ns, nn = len(idx), len(N["partial_mnar"])
    est = {r: meas(r, np.arange(ns), np.arange(nn)) for r in rules}
    rng = np.random.default_rng(seed)
    bs = {r: [] for r in rules}
    for _ in range(n_boot):
        i, j = rng.integers(0, ns, ns), rng.integers(0, nn, nn)
        for r in rules:
            bs[r].append(meas(r, i, j))
    bs = {r: np.array(v) for r, v in bs.items()}
    rows = []
    for r in rules:
        for k, (m, _) in enumerate(RULE_MEAS):
            dif = bs["partial_mnar"][:, k] - bs[r][:, k]
            rows.append(dict(rule=r, measure=m, value=est[r][k], ci_lo=np.percentile(bs[r][:, k], 2.5),
                             ci_hi=np.percentile(bs[r][:, k], 97.5),
                             default_minus_rule=est["partial_mnar"][k] - est[r][k],
                             diff_ci_lo=np.percentile(dif, 2.5) if r != "partial_mnar" else np.nan,
                             diff_ci_hi=np.percentile(dif, 97.5) if r != "partial_mnar" else np.nan,
                             bootstrap_unit="null split" if m == "null_frac_any" else "spike-in split",
                             n_units=nn if m == "null_frac_any" else ns))
    return pd.DataFrame(rows)


def nm_colour(m):
    return {TK: NM_NAVY[3], TKS: NM_NAVY[2], UNC: NM_NAVY[1]}.get(m, NM_GREY)


def nm_lab(m):
    return {TK: "ProxLabToolkit", TKS: "ProxLabToolkit (q ≤ 0.10)", UNC: "Uncorrected"}.get(m, SHORT.get(m, m))


def nm_bold_tk(ax, order):
    for t, m in zip(ax.get_yticklabels(), order):
        if m in (TK, TKS):
            t.set_fontweight("bold")


def box_by_method(ax, df, col, order, xlabel, sym=False, ref=None):
    y = np.arange(len(order))[::-1]
    data = [df.loc[df.method == m, col].dropna().values for m in order]
    bp = ax.boxplot(data, positions=y, vert=False, widths=0.62, whis=(5, 95), showfliers=False, patch_artist=True,
                    medianprops=dict(color=NM_INK, lw=0.7), whiskerprops=dict(color=NM_GREY_D, lw=0.5),
                    capprops=dict(color=NM_GREY_D, lw=0.5))
    for patch, m in zip(bp["boxes"], order):
        patch.set(facecolor=nm_colour(m), edgecolor="none")
    if sym:
        ax.set_xscale("symlog", linthresh=1)
        ax.set_xticks([0, 1, 10, 100, 1000])
        ax.set_xticklabels(["0", "1", "10", "100", "1,000"])
        ax.minorticks_off()
    if ref is not None:
        ax.axvline(ref, color=NM_GREY_D, ls=(0, (3, 2)), lw=0.5)
    ax.set_yticks(y)
    ax.set_yticklabels([nm_lab(m) for m in order], fontsize=5.5)
    nm_bold_tk(ax, order)
    ax.set_ylim(-0.7, len(order) - 0.3)
    ax.set_xlabel(xlabel)
    nm_style(ax)


def ed_calibration():
    """Extended Data Fig. 2 in Nature Methods style (see module docstring for panels; notes are in the legend)."""
    summ = pd.read_csv(f"{BM}/benchmark_summary.tsv", sep="\t", index_col=0)
    nul = pd.read_csv(f"{BM}/benchmark_null.tsv", sep="\t")
    nul = nul.merge(pd.read_csv(f"{BM}/null.tsv", sep="\t")[["dataset", "name"]], left_on="null", right_on="name")
    spk = pd.read_csv(f"{BM}/spikein_per_comparison.tsv", sep="\t")
    spk["dataset"] = spk.key.str.split("|").str[0]
    spk["name"] = spk.key.str.split("|").str[1]
    smeta = pd.read_csv(f"{BM}/spike.tsv", sep="\t")[["dataset", "name", "source_null"]]
    spk = spk.merge(smeta, on=["dataset", "name"], how="left")
    nul, spk = nul[nul.method != TKS], spk[spk.method != TKS]       # q <= 0.10 setting not shown (2026-11-17)
    shown = [m for m in summ.dropna(subset=["null_frac_any"]).index if m not in set(adv.HIDE) | {TKS}]
    order = summ.loc[shown].sort_values("null_mean_calls").index.tolist()
    s_order = [m for m in order if m in set(spk.method)]
    t = nul[nul.method == TK]
    rc = rule_compare_final()                                  # default rule vs kNN-only / MinProb-only (final stats)

    with plt.rc_context():
        nm_rc()
        fig = plt.figure(figsize=(183 * MM, 150 * MM))
        gs = fig.add_gridspec(2, 3, hspace=0.42, wspace=1.05, left=0.145, right=0.985, top=0.9, bottom=0.08,
                              width_ratios=[1, 1, 1])

        # a  false calls per null comparison
        axa = fig.add_subplot(gs[0, 0])
        box_by_method(axa, nul, "n_calls", order, "False calls per null comparison", sym=True)

        # b  ProxLabToolkit null calls by project (projects with >= 1 call; the others are counted in the legend)
        axb = ax = fig.add_subplot(gs[0, 1])
        pp = t.groupby("dataset").n_calls.agg(frac=lambda x: (x > 0).mean(), mean="mean", n="size")
        pc = pp[pp.frac > 0].sort_values(["frac", "mean"], ascending=False)
        y = np.arange(len(pc))[::-1]
        mixed = np.array([p in MIXED for p in pc.index])
        ax.barh(y[~mixed], 100 * pc.frac[~mixed], color=NM_NAVY[1], height=0.7, lw=0, label="Single control type")
        ax.barh(y[mixed], 100 * pc.frac[mixed], color=NM_NAVY[3], height=0.7, lw=0, label="Mixed control types")
        ax.set_yticks(y)
        ax.set_yticklabels([p.split("_")[0] for p in pc.index], fontsize=5)
        for t_, p in zip(ax.get_yticklabels(), pc.index):
            if p in MIXED:
                t_.set_fontweight("bold")
        ax.set_ylim(-0.7, len(pc) - 0.3)
        ax.set_xlim(0, 100)
        ax.set_xticks([0, 25, 50, 75, 100])
        ax.set_xlabel("Null splits with ≥ 1 call (%)")
        ax.legend(**{**KEY, "ncol": 1, "fontsize": 5})
        nm_style(ax)
        share = (pp.frac <= 0.5).mean()
        nzero = int((pp.frac == 0).sum())

        # c  spike-in false-discovery proportion
        axc = fig.add_subplot(gs[0, 2])
        box_by_method(axc, spk, "fdp", s_order, "False-discovery proportion\nper spike-in", ref=0.1)
        axc.set_xlim(-0.02, 1.02)

        # d  where false positives arise (toolkit, by project)
        axd = ax = fig.add_subplot(gs[1, 0])
        k = spk[spk.method == TK].groupby("dataset")[["tp", "fp"]].sum().sort_values("fp", ascending=False).head(15)
        y = np.arange(len(k))[::-1]
        mk = np.array([p in MIXED for p in k.index])
        ax.barh(y, k.tp, color=NM_NAVY[1], height=0.7, lw=0, label="True positives")
        ax.barh(y[~mk], k.fp[~mk], left=k.tp[~mk], color=NM_GREY, height=0.7, lw=0, label="False positives")
        if mk.any():
            ax.barh(y[mk], k.fp[mk], left=k.tp[mk], color=NM_NAVY[3], height=0.7, lw=0,
                    label="False positives,\nmixed controls")
        ax.set_yticks(y)
        ax.set_yticklabels([p.split("_")[0] for p in k.index], fontsize=5)
        for t_, p in zip(ax.get_yticklabels(), k.index):
            if p in MIXED:
                t_.set_fontweight("bold")
        ax.set_ylim(-0.7, len(k) - 0.3)
        ax.set_xlabel("Spike-in calls per project")
        ax.legend(**{**KEY, "ncol": 1, "fontsize": 5})
        nm_style(ax)
        tot = spk[spk.method == TK][["tp", "fp"]].sum()
        share3 = k.loc[[p for p in MIXED if p in k.index], "fp"].sum() / tot.fp

        # e  pooled FDR: all vs exchangeable controls
        axe = ax = fig.add_subplot(gs[1, 1])
        tk_null = t.set_index(["dataset", "name"]).n_calls
        spk["exch"] = [tk_null.get((d_, n_), np.nan) <= 5 for d_, n_ in zip(spk.dataset, spk.source_null)]
        rows = []
        for m in s_order:
            q = spk[spk.method == m]
            a_ = q[["tp", "fp"]].sum()
            e_ = q[q.exch][["tp", "fp"]].sum()
            rows.append(dict(method=m, all=a_.fp / max(a_.fp + a_.tp, 1), exchangeable=e_.fp / max(e_.fp + e_.tp, 1)))
        fd = pd.DataFrame(rows).set_index("method").sort_values("exchangeable")
        y = np.arange(len(fd))[::-1]
        ax.hlines(y, 100 * fd.exchangeable, 100 * fd["all"], color="#dddcd6", lw=0.8)
        ax.scatter(100 * fd["all"], y, s=9, facecolor="white", edgecolor=NM_GREY_D, lw=0.5, zorder=3,
                   label="All spike-ins")
        ax.scatter(100 * fd.exchangeable, y, s=11, color=[nm_colour(m) if m in (TK, TKS, UNC) else NM_GREY_D
                                                          for m in fd.index], lw=0, zorder=4,
                   label="Exchangeable controls")
        ax.axvline(5, color=NM_GREY_D, ls=(0, (3, 2)), lw=0.5)
        ax.set_yticks(y)
        ax.set_yticklabels([nm_lab(m) for m in fd.index], fontsize=5.5)
        nm_bold_tk(ax, fd.index)
        ax.set_ylim(-0.7, len(fd) - 0.3)
        ax.set_xlim(0, max(80, 100 * fd["all"].max() + 5))
        ax.set_xlabel("Pooled spike-in FDR (%)")
        ax.legend(**{**KEY, "ncol": 1, "fontsize": 5})
        nm_style(ax)
        n_ex = int(spk[spk.method == TK].exch.sum())

        # f  missing-value rule: each rule's value with 95% CI
        axf = ax = fig.add_subplot(gs[1, 2])
        y0 = np.arange(len(RULE_MEAS))[::-1].astype(float)
        sty = {"partial_mnar": dict(marker="o", color=NM_NAVY[3], off=0.24),
               "minprob": dict(marker="s", color=NM_NAVY[1], off=0.0),
               "knn": dict(marker="^", color=NM_GREY_D, off=-0.24)}
        for r, st in sty.items():
            q = rc[rc.rule == r].set_index("measure").loc[[m for m, _ in RULE_MEAS]]
            yy = y0 + st["off"]
            ax.errorbar(100 * q.value, yy, xerr=[100 * (q.value - q.ci_lo), 100 * (q.ci_hi - q.value)], fmt="none",
                        ecolor=st["color"], elinewidth=0.6, capsize=1.2, capthick=0.6, zorder=2)
            ax.scatter(100 * q.value, yy, marker=st["marker"], s=10, color=st["color"], lw=0, zorder=3,
                       label=RULE_LAB[r])
        for yi in y0[:-1] - 0.5:
            ax.axhline(yi, color="#e6e5e0", lw=0.4, zorder=0)
        ax.set_yticks(y0)
        ax.set_yticklabels([lab for _, lab in RULE_MEAS], fontsize=5.5)
        ax.set_ylim(-0.55, len(RULE_MEAS) - 0.45)
        ax.set_xlim(0, 100 * rc.ci_hi.max() + 4)
        ax.xaxis.set_major_locator(mt.MultipleLocator(10))
        ax.set_xlabel("Value (%)")
        ax.legend(**{**KEY, "ncol": 1, "fontsize": 5})
        nm_style(ax)

        # letters at a common height per row, above the keys
        for axx, letter in [(axa, "a"), (axb, "b"), (axc, "c"), (axd, "d"), (axe, "e"), (axf, "f")]:
            bb = axx.get_position()
            row_top = max(a_.get_position().y1 for a_ in (axa, axb, axc) if abs(a_.get_position().y1 - bb.y1) < 0.1) \
                if bb.y1 > 0.6 else max(a_.get_position().y1 for a_ in (axd, axe, axf))
            fig.text(bb.x0 - 0.13, row_top + 0.055, letter, fontsize=8, fontweight="bold", va="bottom")
        for ext in ("pdf", "png"):
            fig.savefig(f"{FIG}/ED_calibration.{ext}", dpi=300)
        plt.close(fig)

    with pd.ExcelWriter(f"{FIG}/ED_calibration_source_data.xlsx") as xw:
        nul[nul.method.isin(order)][["null", "dataset", "method", "n_calls"]].to_excel(xw, sheet_name="a_null",
                                                                                    index=False)
        pp.to_excel(xw, sheet_name="b_tk_by_project")
        spk[spk.method.isin(s_order)][["key", "method", "tp", "fp", "fdp"]].to_excel(xw, sheet_name="c_spike",
                                                                                   index=False)
        k.to_excel(xw, sheet_name="d_tk_by_project")
        fd.to_excel(xw, sheet_name="e_pooled_fdr")
        rc.to_excel(xw, sheet_name="f_missing_value_rule", index=False)
    return dict(projects_null=len(pp), projects_no_call=nzero, share_projects_half=round(share, 3),
                tk_null_any=round((t.n_calls > 0).mean(), 3), mixed_fp_share=round(share3, 3),
                tk_fdr_all=round(fd.loc[TK, "all"], 4), tk_fdr_exch=round(fd.loc[TK, "exchangeable"], 4),
                tks_fdr_all=round(fd.loc[TKS, "all"], 4) if TKS in fd.index else None,
                tks_fdr_exch=round(fd.loc[TKS, "exchangeable"], 4) if TKS in fd.index else None, n_exch=n_ex,
                n_spike=int((spk.method == TK).sum()), rule=rc.pivot(index="measure", columns="rule", values="value").round(4).to_dict())


def main():
    import sys
    if "calibration" not in sys.argv:
        print("ED_collection", ed_collection())
    if "collection" not in sys.argv:
        print("ED_calibration", ed_calibration())


if __name__ == "__main__":
    main()
