"""Shared Nature Methods figure style for the benchmark figures (Figs 2-3, Extended Data Figs 1-3).
183 mm wide, Arial 5-7 pt, bold lowercase 8-pt panel letters outside the plots, no in-panel titles or notes (those go
in the legend). Colours: ProxLabToolkit dark navy, its sensitive setting (q <= 0.10) mid navy, the uncorrected
combination light navy, published methods grey; focus methods darker grey with direct labels.
"""
import importlib.util
import os

import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
NMSTYLE = bool(os.environ.get("NMSTYLE"))        # Nature Methods-style pilot (run_nmstyle.py), 2026-11-17


def _load(name, file):
    spec = importlib.util.spec_from_file_location(name, f"{HERE}/{file}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


adv = _load("adv_nm", "panels/fig_toolkit_advantages.py")
bf = adv.bf
TK, UNC, SHORT, HIDE = adv.TK, adv.UNC, adv.SHORT, adv.HIDE
TKS = bf.TK_SENS
MM = 1 / 25.4
NAVY = ["#dce5ef", "#9db3cc", "#4f6d8f", "#1f3a5f"]          # light -> dark
INK, INK2, AXIS = "#222222", "#444444", "#555555"
GREY, GREY_D, GREY_F, BAND = "#bdbcb6", "#8a8983", "#77766f", "#f1f0ec"
C_TK, C_TKS, C_UNC = NAVY[3], NAVY[2], NAVY[1]
FOCUS = ["SAINTexpress-int", "DEP", "Perseus t-test", "proDA"]
KEY = dict(fontsize=5.5, frameon=False, loc="lower left", bbox_to_anchor=(0, 1.0), borderaxespad=0.2,
           handlelength=0.9, columnspacing=1.2, handletextpad=0.4)


def rc():
    plt.rcParams.update({"font.family": "Arial", "font.size": 6, "pdf.fonttype": 42, "ps.fonttype": 42,
                         "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic",
                         "mathtext.bf": "Arial:bold", "mathtext.sf": "Arial",
                         "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
                         "xtick.major.size": 2.5, "ytick.major.size": 2.5, "axes.labelsize": 6,
                         "xtick.labelsize": 6, "ytick.labelsize": 6, "legend.fontsize": 6,
                         "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK, "axes.edgecolor": AXIS,
                         "axes.labelpad": 2})


def colour(m):
    return {TK: C_TK, TKS: C_TKS, UNC: C_UNC}.get(m, GREY)


def name(m):
    return {TK: "ProxLabToolkit", TKS: "ProxLabToolkit (q ≤ 0.10)", UNC: "Uncorrected",
            "CRAPome FC-A": "CRAPome-A", "CRAPome FC-B": "CRAPome-B"}.get(m, SHORT.get(m, m))


def is_tk(m):
    return m in (TK, TKS)


def clean(ax):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)


def bold_tk(ax, order, axis="y"):
    labels = ax.get_yticklabels() if axis == "y" else ax.get_xticklabels()
    for t, m in zip(labels, order):
        if is_tk(m):
            t.set_fontweight("bold")


def hbars(ax, ser, fmt, xlabel, better="high", xmax=None, label=None, err=None, values=None):
    """Horizontal bars, best at the top, toolkit coloured, value at the bar end (label: alternative text)."""
    s = ser.dropna().sort_values(ascending=(better == "low"))
    y = np.arange(len(s))[::-1]
    ax.barh(y, s.values, color=[colour(m) for m in s.index], height=0.68, lw=0)
    if err is not None:
        lo, hi = err
        ax.errorbar(s.values, y, xerr=[s.values - lo.loc[s.index].values, hi.loc[s.index].values - s.values],
                    fmt="none", ecolor=GREY_F, elinewidth=0.5, capsize=1.2)
    xm = xmax or s.max() * 1.25
    values = values or ("tk" if NMSTYLE else "all")
    for yi, m in zip(y, s.index):
        if values == "tk" and not is_tk(m):              # label only ProxLabToolkit (values in the source data)
            continue
        v = s[m]
        txt = fmt(label[m]) if label is not None else fmt(v)
        x0 = (hi.loc[m] if err is not None else v) + xm * 0.015
        ax.text(x0, yi, txt, va="center", fontsize=5.5, color=INK if is_tk(m) else INK2,
                fontweight="bold" if is_tk(m) else "normal")
    ax.set_yticks(y)
    ax.set_yticklabels([name(m) for m in s.index], fontsize=5.5)
    bold_tk(ax, s.index)
    ax.set_xlim(0, xm)
    ax.set_ylim(-0.6, len(s) - 0.4)
    ax.set_xlabel(xlabel)
    clean(ax)
    return s


def letter(fig, ax, ch, dx=-0.06, dy=0.03):
    bb = ax.get_position()
    fig.text(bb.x0 + dx, min(bb.y1 + dy, 0.985), ch, fontsize=8, fontweight="bold", color="black", va="bottom")


def end_labels(ax, ends, x, gap, fmt=None, colours=None):
    """Direct labels at the right end of lines, spread vertically by at least gap (data units)."""
    order = sorted(ends, key=ends.get)
    ys, last = {}, -np.inf
    for m in order:
        ys[m] = max(ends[m], last + gap)
        last = ys[m]
    for m in order:
        ax.text(x, ys[m], name(m), fontsize=5.5 if m == TK else 5, va="center",
                color=(colours or {}).get(m, C_TK if m == TK else INK2), fontweight="bold" if m == TK else "normal")


def save_panels(fig, panels, outdir, prefix, pad=0.04, exts=("pdf", "png")):
    """Write each panel of an assembled figure as its own file, cropped from the same rendering.
    panels: {letter: axes or list of axes (e.g. plot + colour bar)}; the crop is the union of the axes' tight boxes
    (tick labels, axis labels, legends included); the panel letter itself is left out."""
    import os
    from matplotlib.transforms import Bbox
    os.makedirs(outdir, exist_ok=True)
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    for ch, axs in panels.items():
        axs = axs if isinstance(axs, (list, tuple)) else [axs]
        bb = Bbox.union([a.get_tightbbox(r) for a in axs]).transformed(fig.dpi_scale_trans.inverted())
        bb = Bbox.from_extents(bb.x0 - pad, bb.y0 - pad, bb.x1 + pad, bb.y1 + pad)
        for ext in exts:
            fig.savefig(f"{outdir}/{prefix}{ch}.{ext}", dpi=300, bbox_inches=bb)


def retrofit_letters(fig, dy=0.006):
    """Convert in-panel titles of the form 'a  Title' into bold panel letters outside the plots (Nature Methods style):
    the title is removed and the letter placed above the left edge of the panel's tight box (tick labels included).
    Returns {letter: [axes...]} for save_panels; axes whose title continues another panel's letter (e.g. a colour bar)
    are not detected, pass them explicitly. Titles without a leading letter are removed too (legend material)."""
    import re
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    inv = fig.transFigure.inverted()
    panels = {}
    for ax in fig.axes:
        t = ax.get_title(loc="left") or ax.get_title()
        if not t:
            continue
        m = re.match(r"^\s*([a-z])\s{1,}", t)
        ax.set_title("", loc="left")
        ax.set_title("")
        if not m:
            continue
        ch = m.group(1)
        bb = ax.get_tightbbox(r).transformed(inv)
        top = ax.get_position().y1
        fig.text(max(bb.x0 - 0.005, 0.003), min(top + dy + 0.012, 0.99), ch, fontsize=8, fontweight="bold",
                 color="black", va="bottom")
        panels.setdefault(ch, []).append(ax)
    # untitled axes (second plot of a panel, colour bars): attach to the nearest lettered panel to their left in the
    # same row (vertical centres within half the axis height)
    owned = {id(a) for v in panels.values() for a in v}
    heads = [(ch, v[0].get_position()) for ch, v in panels.items()]
    for ax in fig.axes:
        if id(ax) in owned or not ax.get_visible():
            continue
        p = ax.get_position()
        yc = (p.y0 + p.y1) / 2
        best = None
        for ch, hp in heads:
            if abs((hp.y0 + hp.y1) / 2 - yc) <= max(hp.height, p.height) / 2 and hp.x0 <= p.x0 + 1e-6:
                if best is None or hp.x0 > best[1].x0:
                    best = (ch, hp)
        if best is not None:
            panels[best[0]].append(ax)
    return panels
