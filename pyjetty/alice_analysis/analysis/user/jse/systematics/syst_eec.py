#!/usr/bin/env python3
"""
Systematic variation of the final, jet-normalized EEC, per jet-pT bin.

For each pair category (AA, AB, BB, rad) and each jet-pT bin the EEC is built
exactly as in 3Dunfolding/plots_fr.ipynb ("Plot final distribution",
plot_final_EEC_ptpanels), separately for the nominal and the varied unfolding:

    EEC(R_L) = sum_w [ U(R_L, w) * w ] / dR_L / N_jets

  - U       : Bayesian_Unfolded_{lab}_iter{n}  (unfolded.root, or the
              RL-rebinned unfolded_rebinRL2.root for pT lower edge >= 100 GeV)
  - N_jets  : Baysian_Unfolded1Diter{n}         (unfolded1D.root) of the SAME
              unfolding (nominal N_jets for the nominal EEC, varied N_jets for
              the varied EEC)

The jet normalization is applied to both before they are compared:

    rel_diff(R_L) = (EEC_var - EEC_base) / EEC_base

Baseline ("base"): the nominal unfolding, unless the systematic's entry in
sys_config.SYSTEMATICS names another entry with base=... (e.g. gendep: Herwig
fast sim vs pythia_fastsim, the same fast simulation run on PYTHIA), or --base
overrides it for all systematics given (--base nominal forces the nominal).

Any systematic defined in sys_config.SYSTEMATICS works (trkeff, paireff,
gendep, ...); the variation files come from sys_config.get_paths().

Usage (pyjetty env):
    python3 syst_eec.py --sys trkeff                  # iteration 3 by default
    python3 syst_eec.py --sys trkeff paireff --iter 3   # + total of both

or from a notebook:
    import syst_eec
    res = syst_eec.compute_syst("trkeff", iteration=3)
    res["rel_diff"][("AA", 1)]   # array over R_L bins, pT bin 20-40

Outputs (in <sys_config.PLOT_BASE_PATH>/<sys_str>/syst_eec/ unless -o given):
    syst_eec_<sys_str>_iter<n>.root : TH1D per (label, pT bin):
        eec_nom_<lab>_pt<lo>_<hi> (= the baseline), eec_var_..., relDiff_...
    syst_eec_<sys_str>_iter<n>.pdf  : relative difference vs R_L, one panel per pT bin
    syst_eec_<sys_str>_iter<n>_abs.pdf : same, absolute value |rel diff|
  regularization and prior consist of several variations: the signed .pdf is made
  per variation (e.g. ..._iter3_iter2.pdf), the .root also has relDiff_<variation>_...,
  and relDiff_<lab>_... / _abs.pdf are their combination (average / max of |rel diff|).

Regularization: the baseline unfolding at --iter -1 and +1, or at --reg-iters:
    python3 syst_eec.py --sys regularization --iter 3 --reg-iters 2 4

Total (all systematics given with --sys, combined in quadrature; the unfolding
sources, sys_config.UNFOLDING_SOURCES, enter as one term, their RMS), in
<sys_config.PLOT_BASE_PATH>/total/ unless --total-outdir given:
    syst_total_iter<n>.root      : relDiff_<sys>_<lab>_pt..., total_<lab>_pt...
    syst_total_<lab>_iter<n>.pdf : one PDF per pair category; |rel diff| of each
                                   systematic plus the total (black) per pT bin
    syst_unfolding_<lab>_iter<n>.pdf : the unfolding sources and their RMS
                                   (unfolding_<lab>_pt... in the .root)
"""

import argparse
import os
import sys

import numpy as np
import uproot as ur

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sys_config as sc  # noqa: E402

# ---------------------------------------------------------------------------
# Nominal inputs and binning (same as plots_fr.ipynb)
# ---------------------------------------------------------------------------
NOMINAL_DIR = "/global/cfs/cdirs/alice/blianggi/mypyjetty/storage/jse/rootfiles/unfolding/"
NOMINAL = dict(
    unfolded=NOMINAL_DIR + "unfolded.root",
    unfolded_rebinRL2=NOMINAL_DIR + "unfolded_rebinRL2.root",
    unfolded1D=NOMINAL_DIR + "unfolded1D.root",
)

JETPT_BINS = np.array([10, 20, 40, 60, 80, 100, 120, 150, 200, 500], dtype=np.float64)
PT_BIN_INDICES = list(range(1, 8))     # 20-40, 40-60, 60-80, 80-100, 100-120, 120-150, 150-200
REBIN_PT_THRESHOLD = 100.0             # pT lower edge >= this -> RL-rebinned unfolding

RL_BINS_FINE = np.logspace(np.log10(0.01), np.log10(1.0), 25)
RL_BINS_REBIN2 = RL_BINS_FINE[::2]
W_BINS = np.logspace(-5, -0.5, 21)
W_CENTERS = np.sqrt(W_BINS[:-1] * W_BINS[1:])

RL_PLOT_MAX = 0.4
LABELS = ["AA", "AB", "BB", "rad"]


def rl_edges(ipt):
    """R_L bin edges used for jet-pT bin index ipt (fine or rebinned)."""
    return RL_BINS_REBIN2 if JETPT_BINS[ipt] >= REBIN_PT_THRESHOLD else RL_BINS_FINE


def pt_tag(ipt):
    return f"pt{int(JETPT_BINS[ipt])}_{int(JETPT_BINS[ipt + 1])}"


# ---------------------------------------------------------------------------
# EEC construction (identical to plot_final_EEC_ptpanels in plots_fr.ipynb)
# ---------------------------------------------------------------------------
def normalized_eecs(files, iteration, labels=LABELS, pt_bins=PT_BIN_INDICES):
    """Jet-normalized EEC per (label, pT bin) for one unfolding.

    files : dict with keys unfolded, unfolded_rebinRL2, unfolded1D (paths).
    Returns {(lab, ipt): (eec, eec_err)}, arrays over the R_L bins of rl_edges(ipt).
    """
    f3 = ur.open(files["unfolded"])
    f3r = ur.open(files["unfolded_rebinRL2"])
    f1 = ur.open(files["unfolded1D"])

    h1 = f1[f"Baysian_Unfolded1Diter{iteration}"]
    v1 = np.asarray(h1.values(), dtype=float)
    e1 = np.asarray(h1.errors(), dtype=float)
    if len(v1) != len(JETPT_BINS) - 1:
        raise ValueError(f"{files['unfolded1D']}: 1D binning does not match JETPT_BINS")
    n_jets = v1
    n_jets_err = np.sqrt(e1**2 + v1)          # proj_err_unf convention (plots_fr.ipynb)

    out = {}
    for lab in labels:
        name = f"Bayesian_Unfolded_{lab}_iter{iteration}"
        h_fine, h_reb = f3[name], f3r[name]
        for ipt in pt_bins:
            h = h_reb if JETPT_BINS[ipt] >= REBIN_PT_THRESHOLD else h_fine
            U = np.asarray(h.values(), dtype=float)[ipt]          # (R_L, w)
            U_err = np.asarray(h.errors(), dtype=float)[ipt]
            widths = np.diff(rl_edges(ipt))
            if U.shape[0] != len(widths):
                raise ValueError(f"{name}: {U.shape[0]} R_L bins, expected {len(widths)}")

            eec = U @ W_CENTERS / widths
            eec_err = np.sqrt((U_err**2) @ W_CENTERS**2) / widths

            # jet normalization (before any comparison)
            nj, nj_err = n_jets[ipt], n_jets_err[ipt]
            eec_err = np.sqrt((eec_err / nj)**2 + (eec * nj_err / nj**2)**2)   # get_ratio_err
            eec = eec / nj
            out[(lab, ipt)] = (eec, eec_err)
    return out


UNFOLDED_KEYS = ("unfolded", "unfolded_rebinRL2", "unfolded1D")


def resolve_base(key, base=None):
    """Baseline of systematic `key`: (label, files dict).
    base : None -> the entry's base in sys_config (default nominal);
           'nominal' -> nominal unfolding; any other sys_config key -> that unfolding."""
    if base is None:
        base = sc.SYSTEMATICS[key].get("base") or "nominal"
    if base == "nominal":
        return "nominal", "nominal", dict(NOMINAL)
    if base not in sc.SYSTEMATICS:
        raise ValueError(f"unknown base {base!r} for {key!r}; choose 'nominal' or one of {sorted(sc.SYSTEMATICS)}")
    try:
        bp = sc.get_paths(base, required=list(UNFOLDED_KEYS))
    except (ValueError, FileNotFoundError) as e:
        raise RuntimeError(f"baseline {base!r} of systematic {key!r} is not available yet "
                           f"(use --base nominal to compare to the nominal instead):\n{e}") from None
    return base, bp["title"], {k: bp[k] for k in UNFOLDED_KEYS}


def _rel_diff(nom, var):
    rel = {}
    for k in nom:
        en, ev = nom[k][0], var[k][0]
        with np.errstate(divide="ignore", invalid="ignore"):
            rel[k] = np.where(en != 0, (ev - en) / en, np.nan)
    return rel


def _combine(parts, how):
    """Per-bin average or max of |rel diff| over the variations of one systematic."""
    func = {"average": np.mean, "max": np.max}[how]
    rels = [part["rel_diff"] for part in parts.values()]
    return {k: func([np.abs(r[k]) for r in rels], axis=0) for k in rels[0]}


def compute_syst(key, iteration=3, labels=LABELS, pt_bins=PT_BIN_INDICES, base=None, reg_iters=None):
    """Baseline vs varied jet-normalized EEC and their relative difference.

    base : None (sys_config base, default nominal), 'nominal', or a sys_config key.
    reg_iters : iterations of the regularization variation
                (default: iteration + iter_offsets of the sys_config entry).
    Returns dict with keys
        paths      : sys_config paths of the variation
        base_key, base_title : the baseline used
        nom, var   : {(lab, ipt): (eec, eec_err)}   (nom = baseline)
        rel_diff   : {(lab, ipt): (var - base) / base}   (NaN where base == 0)
        group      : "unfolding" or None
    A systematic made of several variations (regularization, prior) has instead
        parts      : {name: dict(title, var, rel_diff)}, signed, one per variation
        rel_diff   : per-bin average or max (sys_config "combine") of |rel_diff| of the parts
        var        : None
    """
    if key not in sc.SYSTEMATICS:
        raise ValueError(f"unknown systematic {key!r}; choose one of {sorted(sc.SYSTEMATICS)}")
    cfg = sc.SYSTEMATICS[key]
    out = dict(iteration=iteration, group=cfg.get("group"), parts=None, combine=cfg.get("combine"))

    if "members" in cfg:
        results = {m: compute_syst(m, iteration, labels, pt_bins, base) for m in cfg["members"]}
        first = next(iter(results.values()))
        if len({r["base_key"] for r in results.values()}) != 1:
            raise ValueError(f"members of {key!r} have different baselines")
        parts = {m: dict(title=r["paths"]["title"], var=r["var"], rel_diff=r["rel_diff"])
                 for m, r in results.items()}
        return dict(out, paths=sc.describe(key), base_key=first["base_key"], base_title=first["base_title"],
                    nom=first["nom"], var=None, parts=parts, rel_diff=_combine(parts, cfg["combine"]))

    if "iter_offsets" in cfg:
        base_key, base_title, base_files = resolve_base(key, base)
        iters = list(reg_iters) if reg_iters else [iteration + d for d in cfg["iter_offsets"]]
        if min(iters) < 1 or iteration in iters:
            raise ValueError(f"{key!r}: iterations {iters} are not valid variations of iteration {iteration}")
        nom = normalized_eecs(base_files, iteration, labels, pt_bins)
        parts = {}
        for it in iters:
            var = normalized_eecs(base_files, it, labels, pt_bins)      # 3D and 1D both at `it`
            parts[f"iter{it}"] = dict(title=f"{cfg['title']}: $n_{{\\mathrm{{iter}}}}$ = {it}",
                                      var=var, rel_diff=_rel_diff(nom, var))
        return dict(out, paths=sc.describe(key), base_key=base_key, base_title=base_title,
                    nom=nom, var=None, parts=parts, rel_diff=_combine(parts, cfg["combine"]))

    paths = sc.get_paths(key, required=list(UNFOLDED_KEYS))
    var_files = {k: paths[k] for k in UNFOLDED_KEYS}
    base_key, base_title, base_files = resolve_base(key, base)
    nom = normalized_eecs(base_files, iteration, labels, pt_bins)
    var = normalized_eecs(var_files, iteration, labels, pt_bins)
    return dict(out, paths=paths, base_key=base_key, base_title=base_title,
                nom=nom, var=var, rel_diff=_rel_diff(nom, var))


# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------
def write_root(res, path):
    with ur.recreate(path) as f:
        for (lab, ipt), rd in res["rel_diff"].items():
            edges = rl_edges(ipt)
            tag = f"{lab}_{pt_tag(ipt)}"
            f[f"eec_nom_{tag}"] = (res["nom"][(lab, ipt)][0], edges)
            for name, part in (res.get("parts") or {}).items():
                f[f"eec_var_{name}_{tag}"] = (part["var"][(lab, ipt)][0], edges)
                f[f"relDiff_{name}_{tag}"] = (np.nan_to_num(part["rel_diff"][(lab, ipt)]), edges)
            if res["var"] is not None:
                f[f"eec_var_{tag}"] = (res["var"][(lab, ipt)][0], edges)
            f[f"relDiff_{tag}"] = (np.nan_to_num(rd), edges)


def plot_rel_diff(res, path, nrows=2, ncols=4, absolute=False):
    """Relative difference vs R_L per pT bin; absolute=True draws |rel diff|."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter

    style = {"AA": ("blue", "o"), "AB": ("green", "s"), "BB": ("darkorange", "^"), "rad": ("black", "D")}
    pts = sorted({ipt for _, ipt in res["rel_diff"]})
    labs = list(dict.fromkeys(lab for lab, _ in res["rel_diff"]))

    fig = plt.figure(figsize=(4.2 * ncols, 4.2 * nrows))
    gs = fig.add_gridspec(nrows, ncols, hspace=0.14, wspace=0.10)
    ymax = 0.0
    axes = []
    for k, ipt in enumerate(pts):
        row, col = divmod(k, ncols)
        ax = fig.add_subplot(gs[row, col])
        axes.append(ax)
        edges = rl_edges(ipt)
        centers = np.sqrt(edges[:-1] * edges[1:])
        show = centers <= RL_PLOT_MAX
        for lab in labs:
            rd = res["rel_diff"][(lab, ipt)]
            if absolute:
                rd = np.abs(rd)
            c, m = style.get(lab, ("gray", "o"))
            ax.step(edges[:-1][show].tolist() + [edges[1:][show][-1]],
                    np.append(rd[show], rd[show][-1]) * 100, where="post", color=c, lw=1.2,
                    label=f"{lab} pairs")
            ymax = max(ymax, np.nanmax(np.abs(rd[show])) * 100)
        ax.axhline(0, color="gray", lw=0.8)
        ax.set_xscale("log")
        ax.set_xlim(RL_BINS_FINE[0], RL_PLOT_MAX)
        ax.tick_params(direction="in", which="both", top=True, right=True)
        ax.grid(True, which="major", linestyle=":", linewidth=0.6, color="gray", alpha=0.5)
        ax.xaxis.set_major_locator(FixedLocator([0.01, 0.02, 0.05, 0.1, 0.2, 0.4]))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.set_xlabel(r"$R_{L}$")
        if col == 0:
            ax.set_ylabel(r"|var $-$ base| / base  [%]" if absolute else r"(var $-$ base) / base  [%]")
        ax.text(0.95, 0.95, f"gr. jet $p_T$ = {int(JETPT_BINS[ipt])}-{int(JETPT_BINS[ipt+1])} GeV",
                transform=ax.transAxes, fontsize=9, ha="right", va="top")
    ylim = 1.3 * ymax if ymax > 0 else 1.0
    for ax in axes:
        ax.set_ylim(0 if absolute else -ylim, ylim)

    ax_leg = fig.add_subplot(gs[nrows - 1, ncols - 1])
    ax_leg.axis("off")
    p = res["paths"]
    ax_leg.text(0.0, 0.95,
                f"Systematic: {p['title']}\n({p['sys_str']})\n"
                f"base: {res['base_title']}\n"
                f"$n_{{\\mathrm{{iter}}}}$ = {res['iteration']}\n"
                r"both normalized by own $N_{\mathrm{jets}}$",
                transform=ax_leg.transAxes, fontsize=10, va="top")
    h, l = axes[0].get_legend_handles_labels()
    ax_leg.legend(h, l, frameon=False, loc="upper left", bbox_to_anchor=(0.0, 0.5), fontsize=11)
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Total systematic (quadrature sum of all given systematics)
# ---------------------------------------------------------------------------
SYS_COLORS = ["tab:blue", "tab:red", "tab:green", "tab:orange", "tab:purple", "tab:brown", "tab:cyan"]


def compute_unfolding(results):
    """RMS of the unfolding sources in `results`: sqrt(sum rel_diff^2 / N) per bin.
    They all test the same unfolding, so they are not independent uncertainties.
    None if there are none."""
    unf = [r["rel_diff"] for r in results.values() if r.get("group") == "unfolding"]
    if not unf:
        return None
    return {k: np.sqrt(sum(np.nan_to_num(r[k])**2 for r in unf) / len(unf)) for k in unf[0]}


def compute_total(results):
    """results: {key: compute_syst(...) output}. Returns {(lab, ipt): total},
    total = sqrt(sum_sys rel_diff^2) per R_L bin (NaN bins count as 0), where the
    unfolding sources enter once, as their RMS (compute_unfolding)."""
    terms = [r["rel_diff"] for r in results.values() if r.get("group") != "unfolding"]
    unf = compute_unfolding(results)
    if unf is not None:
        terms.append(unf)
    return {k: np.sqrt(sum(np.nan_to_num(t[k])**2 for t in terms)) for k in terms[0]}


def _curves(results):
    """(label, rel_diff) of the terms of the total; unfolding sources as one curve."""
    curves = []
    for res in results.values():
        if res.get("group") == "unfolding":
            continue
        lbl = res["paths"]["title"]
        if res.get("base_key", "nominal") != "nominal":
            lbl += f" (vs {res['base_title']})"
        curves.append((lbl, res["rel_diff"]))
    unf = compute_unfolding(results)
    if unf is not None:
        curves.append(("unfolding", unf))
    return curves


def write_total_root(results, total, path):
    unf = compute_unfolding(results)
    with ur.recreate(path) as f:
        for (lab, ipt), tot in total.items():
            edges = rl_edges(ipt)
            tag = f"{lab}_{pt_tag(ipt)}"
            for key, res in results.items():
                f[f"relDiff_{key}_{tag}"] = (np.nan_to_num(res["rel_diff"][(lab, ipt)]), edges)
            if unf is not None:
                f[f"unfolding_{tag}"] = (unf[(lab, ipt)], edges)
            f[f"total_{tag}"] = (tot, edges)


def plot_total(results, total, lab, path, iteration, nrows=2, ncols=4,
               curves=None, total_label="total", note="total = quadrature sum"):
    """One figure for pair category `lab`: |rel diff| of every systematic and the
    quadrature total (black), one panel per jet-pT bin. The unfolding sources are
    drawn as one curve. curves: [(label, rel_diff)] to draw something else."""
    curves = _curves(results) if curves is None else curves
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter

    pts = sorted({ipt for l, ipt in total if l == lab})
    fig = plt.figure(figsize=(4.2 * ncols, 4.2 * nrows))
    gs = fig.add_gridspec(nrows, ncols, hspace=0.14, wspace=0.10)

    def step(ax, edges, vals, show, **kw):
        x = edges[:-1][show].tolist() + [edges[1:][show][-1]]
        y = np.append(vals[show], vals[show][-1]) * 100
        return ax.step(x, y, where="post", **kw)[0]

    axes, ymax = [], 0.0
    for k, ipt in enumerate(pts):
        row, col = divmod(k, ncols)
        ax = fig.add_subplot(gs[row, col])
        axes.append(ax)
        edges = rl_edges(ipt)
        show = np.sqrt(edges[:-1] * edges[1:]) <= RL_PLOT_MAX
        for j, (lbl, rel) in enumerate(curves):
            v = np.abs(np.nan_to_num(rel[(lab, ipt)]))
            step(ax, edges, v, show, color=SYS_COLORS[j % len(SYS_COLORS)], lw=1.2,
                 label=lbl, zorder=3)
        step(ax, edges, total[(lab, ipt)], show, color="black", lw=3.0, label=total_label, zorder=2)
        ymax = max(ymax, np.max(total[(lab, ipt)][show]) * 100)

        ax.set_xscale("log")
        ax.set_xlim(RL_BINS_FINE[0], RL_PLOT_MAX)
        ax.tick_params(direction="in", which="both", top=True, right=True)
        ax.grid(True, which="major", linestyle=":", linewidth=0.6, color="gray", alpha=0.5)
        ax.xaxis.set_major_locator(FixedLocator([0.01, 0.02, 0.05, 0.1, 0.2, 0.4]))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.set_xlabel(r"$R_{L}$")
        if col == 0:
            ax.set_ylabel("relative systematic uncertainty [%]")
        ax.text(0.95, 0.95, f"gr. jet $p_T$ = {int(JETPT_BINS[ipt])}-{int(JETPT_BINS[ipt+1])} GeV",
                transform=ax.transAxes, fontsize=9, ha="right", va="top")
    for ax in axes:
        ax.set_ylim(0, 1.3 * ymax if ymax > 0 else 1.0)

    ax_leg = fig.add_subplot(gs[nrows - 1, ncols - 1])
    ax_leg.axis("off")
    ax_leg.text(0.0, 0.95,
                f"{lab} pairs, $n_{{\\mathrm{{iter}}}}$ = {iteration}\n"
                r"EECs normalized by own $N_{\mathrm{jets}}$" "\n"
                + note,
                transform=ax_leg.transAxes, fontsize=10, va="top")
    h, l = axes[0].get_legend_handles_labels()
    ax_leg.legend(h, l, frameon=False, loc="upper left", bbox_to_anchor=(0.0, 0.6), fontsize=10)
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sys", nargs="+", required=True, help=f"systematic(s), from {sorted(sc.SYSTEMATICS)}")
    ap.add_argument("--iter", type=int, default=3, help="unfolding iteration (default 3)")
    ap.add_argument("-o", "--outdir", default=None,
                    help="output directory (default: <PLOT_BASE_PATH>/<sys_str>/syst_eec)")
    ap.add_argument("--total-outdir", default=None,
                    help="output directory of the total (default: <PLOT_BASE_PATH>/total)")
    ap.add_argument("--base", default=None,
                    help="baseline for ALL systematics given: 'nominal' or a sys_config key "
                         "(default: each systematic's own base from sys_config, else nominal)")
    ap.add_argument("--reg-iters", nargs="+", type=int, default=None,
                    help="iterations for the regularization systematic (default: --iter -1 and +1)")
    args = ap.parse_args()

    refs = [k for k in args.sys if sc.SYSTEMATICS.get(k, {}).get("reference")]
    if refs:
        print(f"NOTE: {refs} is a reference sample (baseline), not a systematic; it is still "
              f"included in the total because it was given with --sys.")

    members = {m for k in args.sys for m in sc.SYSTEMATICS.get(k, {}).get("members", ())}
    if members & set(args.sys):
        ap.error(f"{sorted(members & set(args.sys))} would be counted twice: already part of another systematic given")

    results = {}
    for key in args.sys:
        res = compute_syst(key, args.iter, base=args.base, reg_iters=args.reg_iters)
        results[key] = res
        outdir = args.outdir or os.path.join(res["paths"]["plot_dir"], "syst_eec")
        os.makedirs(outdir, exist_ok=True)
        stem = os.path.join(outdir, f"syst_eec_{res['paths']['sys_str']}_iter{args.iter}")
        write_root(res, stem + ".root")
        if res["parts"]:        # signed plot per variation; the combination is a magnitude
            for name, part in res["parts"].items():
                plot_rel_diff(dict(res, rel_diff=part["rel_diff"],
                                   paths=dict(res["paths"], title=part["title"])), f"{stem}_{name}.pdf")
        else:
            plot_rel_diff(res, stem + ".pdf")
        plot_rel_diff(res, stem + "_abs.pdf", absolute=True)
        print(f"[{key}] vs {res['base_key']}: wrote {stem}.root/.pdf/_abs.pdf")
        for (lab, ipt), rd in res["rel_diff"].items():
            edges = rl_edges(ipt)
            show = np.sqrt(edges[:-1] * edges[1:]) <= RL_PLOT_MAX
            print(f"  {lab:3s} {int(JETPT_BINS[ipt]):3d}-{int(JETPT_BINS[ipt+1]):3d} GeV: "
                  f"mean |rel diff| = {100*np.nanmean(np.abs(rd[show])):5.2f}%  "
                  f"max = {100*np.nanmax(np.abs(rd[show])):5.2f}%")

    # total = quadrature sum over all systematics given with --sys
    total = compute_total(results)
    tdir = args.total_outdir or os.path.join(sc.PLOT_BASE_PATH, "total")
    os.makedirs(tdir, exist_ok=True)
    write_total_root(results, total, os.path.join(tdir, f"syst_total_iter{args.iter}.root"))
    for lab in LABELS:
        plot_total(results, total, lab, os.path.join(tdir, f"syst_total_{lab}_iter{args.iter}.pdf"), args.iter)

    # breakdown of the unfolding uncertainty
    unf = compute_unfolding(results)
    if unf is not None:
        used = [k for k, r in results.items() if r["group"] == "unfolding"]
        curves = [(results[k]["paths"]["title"], results[k]["rel_diff"]) for k in used]
        for lab in LABELS:
            plot_total(results, unf, lab, os.path.join(tdir, f"syst_unfolding_{lab}_iter{args.iter}.pdf"),
                       args.iter, curves=curves, total_label="unfolding", note="unfolding = RMS of the sources")
        print(f"[unfolding] RMS of {len(used)} source(s): {', '.join(used)}")
        missing = [k for k in sc.UNFOLDING_SOURCES if k not in used]
        if missing:
            print(f"  NOTE: not included yet: {', '.join(missing)}; the unfolding uncertainty is preliminary.")
    print(f"[total of {', '.join(args.sys)}] wrote {tdir}/syst_total_*_iter{args.iter}.pdf/.root")


if __name__ == "__main__":
    main()
