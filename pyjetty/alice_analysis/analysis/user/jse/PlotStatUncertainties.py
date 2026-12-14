#!/usr/bin/env python3
"""Relative statistical uncertainties of the subjet EEC observables (stage 3).

Reads the merged AnalysisResults ROOT file(s) (same inputs as PlotDataHists.py)
and answers: how would the relative statistical uncertainty of AA / BB / AB
change if only a fraction f of the statistics were available?

Method
------
For a random subsample containing a fraction f of the pairs, both the bin
content and the sum of squared weights scale by f, so

    content(f)  = f * content(1)
    error(f)    = sqrt(f) * error(1)
    relerr(f)   = relerr(1) / sqrt(f)

The stored per-bin errors are sqrt(sum w^2) (weighted-count errors), so this
scaling is exact for subsampling. The 1/N_jets normalization of the EEC adds a
common, fully correlated term ~1/sqrt(N_jets); it is reported separately in the
summary (it shifts all bins together and does not affect shape comparisons).

Datasets: the DATASETS dict below can hold several input files (e.g. the pp
reference and OO once both are processed). With more than one dataset, the
script additionally computes, for every pT bin and component, the fraction f*
at which dataset B's uncertainty would equal dataset A's full-statistics
uncertainty: f* = (relerr_A(1) / relerr_B(1))^2 -- i.e. "what fraction of the
data would not lead to dominant uncertainties from the other dataset".

Run (pyjettyenv python, uproot-based, no PyROOT needed):
    python PlotStatUncertainties.py --binning groomed
Outputs go to <base_plot_dir>/stat_uncertainties/<binning_dir>/<cut>_<weight>/
"""

import argparse
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import uproot

# ---------------------------------------------------------------------------
# Configuration (mirrors PlotDataHists.py)
# ---------------------------------------------------------------------------

ROOTFILE_PATHS = {
    "groomed": "/global/cfs/cdirs/alice/alicepro/hiccup/rstorage/alice/AnalysisResults/blianggi/jse/data/60320414/AnalysisResultsMerged_groomedbins.root",
    "ungroomed": "/global/cfs/cdirs/alice/alicepro/hiccup/rstorage/alice/AnalysisResults/blianggi/jse/data/60320414/AnalysisResultsMerged_ungroomedbins.root",
}

# Add further datasets here (e.g. the pp reference) once available; the
# cross-dataset section then runs automatically.
DATASETS = {
    # "pp": ROOTFILE_PATHS["ungroomed"],   # example
    "data": None,                          # None -> resolved from --binning
}

COMPONENTS = ["AA", "BB", "AB"]
COMPONENT_LABELS = {"AA": "A$\\times$A", "BB": "B$\\times$B", "AB": "A$\\times$B"}
COMPONENT_LABELS_PLAIN = {"AA": "AxA", "BB": "BxB", "AB": "AxB"}

JET_PT_BINS = [(20, 40), (40, 60), (60, 80), (80, 100), (100, 120), (120, 150), (150, 200)]

# R_L window used for the per-bin summary numbers
RL_SUMMARY_LO, RL_SUMMARY_HI = 0.05, 1.0
# R_L region greyed out in the rel-uncertainty plots
RL_SHADE_LO, RL_SHADE_HI = 0.4, None

BASE_PLOT_DIR = "/global/cfs/cdirs/alice/blianggi/mypyjetty/storage/jse/plots"

# Ordered sequential encoding for the statistics fractions (one hue,
# light -> dark = fewer -> more data); identity is never color-alone because
# each fraction also gets a distinct marker and line style.
FRACTION_STYLE = {
    1.0:  dict(color="#08519c", marker="o", linestyle="-",  label="100%"),
    0.5:  dict(color="#4292c6", marker="s", linestyle="--", label="50%"),
    0.1:  dict(color="#9ecae1", marker="^", linestyle=":",  label="10%"),
}


# ---------------------------------------------------------------------------
# Histogram access
# ---------------------------------------------------------------------------

def ptrange_token(jetpt, groomed_binning):
    tag = "gjetpt" if groomed_binning else "jetpt"
    return f"{tag}{jetpt[0]}_{jetpt[1]}"


def read_hist(f, name):
    """Return (centers, values, errors) or None if the hist is missing."""
    try:
        h = f[name]
    except KeyError:
        return None
    vals = np.asarray(h.values(), dtype=float)
    errs = np.asarray(h.errors(), dtype=float)
    edges = np.asarray(h.axis().edges(), dtype=float)
    centers = 0.5 * (edges[:-1] + edges[1:])
    return centers, vals, errs


def read_num_jets(f, jetpt, cut, groomed_binning):
    """num_jets passed the cut, following the PlotDataHists convention
    (counters bin 2). Returns None if unavailable."""
    pr = ptrange_token(jetpt, groomed_binning)
    try:
        c = f[f"counters_{pr}_{cut}"]
    except KeyError:
        return None
    n = float(np.asarray(c.values())[1])
    return n if n > 0 else None


def rel_uncertainty(centers, vals, errs, rl_lo=None, rl_hi=None):
    """Masked relative uncertainty array; bins with content <= 0 dropped."""
    rel = np.full_like(vals, np.nan)
    good = vals > 0
    rel[good] = errs[good] / vals[good]
    if rl_lo is not None or rl_hi is not None:
        lo = -np.inf if rl_lo is None else rl_lo
        hi = np.inf if rl_hi is None else rl_hi
        inrange = (centers >= lo) & (centers <= hi)
        rel = np.where(inrange, rel, np.nan)
    return rel


def collect_dataset(path, groomed_binning, cut, weight, fractions):
    """-> results[component][jetpt] = dict(fractions={f: rel array},
                                           centers, num_jets)"""
    f = uproot.open(path)
    results = {}
    for comp in COMPONENTS:
        results[comp] = {}
        for jetpt in JET_PT_BINS:
            pr = ptrange_token(jetpt, groomed_binning)
            got = read_hist(f, f"hist_{comp}_{pr}_{cut}_{weight}")
            if got is None:
                print(f"WARNING: hist_{comp}_{pr}_{cut}_{weight} not found")
                continue
            centers, vals, errs = got
            rel1 = rel_uncertainty(centers, vals, errs)
            entry = dict(
                centers=centers,
                vals=vals,
                errs=errs,
                rel1=rel1,
                fractions={fr: rel1 / np.sqrt(fr) for fr in fractions},
                num_jets=read_num_jets(f, jetpt, cut, groomed_binning),
            )
            results[comp][jetpt] = entry
    f.close()
    return results


def summarize(entry):
    """Median relative uncertainty in the summary R_L window, per fraction."""
    out = {}
    for fr, rel in entry["fractions"].items():
        r = rel[np.isfinite(rel)]
        out[fr] = float(np.median(r)) if r.size else np.nan
    return out


# ---------------------------------------------------------------------------
# Cross-dataset assessment (only active with >= 2 datasets)
# ---------------------------------------------------------------------------

def cross_dataset_fractions(summaries):
    """For each ordered pair (A, B): the fraction f* of B's statistics at which
    B's uncertainty equals A's full-statistics uncertainty,
        f* = (relerr_A(1) / relerr_B(1))^2   (median-based).
    f* > 1 means B is already more precise than A even with all its data;
    using less than f* of B would make B dominate the uncertainty."""
    names = list(summaries.keys())
    table = {}
    for comp in COMPONENTS:
        for jbin in JET_PT_BINS:
            for a in names:
                for b in names:
                    if a == b:
                        continue
                    ra = summaries[a][comp][jbin].get(1.0, np.nan)
                    rb = summaries[b][comp][jbin].get(1.0, np.nan)
                    if np.isfinite(ra) and np.isfinite(rb) and rb > 0:
                        table[(comp, jbin, a, b)] = (ra / rb) ** 2
    return table


# ---------------------------------------------------------------------------
# Plots
# ---------------------------------------------------------------------------

# Fixed component colors, matching the PlotDataHists.py conventions
COMPONENT_COLORS = {"AA": "#1f77b4", "BB": "#ff7f0e", "AB": "#2ca02c"}


def plot_eec_errorbars(results, outdir, tag, cut, weight, fractions):
    """Subjet EEC curves with their statistical error bars, normalized as in
    PlotDataHists (width + 1/N_jets). One figure per jet-pT bin; one row per
    requested statistics fraction (largest first, e.g. 100% / 50% / 10%)."""
    f_show = sorted(fractions, reverse=True)
    for jetpt in JET_PT_BINS:
        entries = [results[c].get(jetpt) for c in COMPONENTS]
        if all(e is None for e in entries):
            continue
        nj = next((e["num_jets"] for e in entries if e and e["num_jets"]), None)
        if nj is None:
            print(f"WARNING: no N_jets for {jetpt}; skipping EEC error-bar plot")
            continue
        pr = ptrange_token(jetpt, tag == "groomed")
        fig, axes = plt.subplots(len(f_show), len(COMPONENTS),
                                 figsize=(12, 2.6 * len(f_show) + 1.2),
                                 sharex=True, sharey="row",
                                 constrained_layout=True)
        if len(f_show) == 1:
            axes = axes.reshape(1, -1)
        for irow, fr in enumerate(f_show):
            for ax, comp, entry in zip(axes[irow], COMPONENTS, entries):
                if entry is None:
                    ax.set_visible(False)
                    continue
                widths = np.diff(_bin_edges(entry["centers"]))
                # normalized EEC: (1/N_jets) dN/dR_L ; errors scale as 1/sqrt(f)
                y = entry["vals"] / (widths * nj)
                yerr = entry["errs"] / (widths * nj) / np.sqrt(fr)
                m = y > 0
                ax.errorbar(entry["centers"][m], y[m], yerr=yerr[m],
                            fmt="o", markersize=3, capsize=2, linewidth=1.0,
                            elinewidth=0.9, color=COMPONENT_COLORS[comp],
                            ecolor=COMPONENT_COLORS[comp])
                ax.set_xscale("log")
                ax.grid(True, which="both", alpha=0.25, linewidth=0.5)
                ax.set_title(f"{COMPONENT_LABELS[comp]} — {FRACTION_STYLE[fr]['label']}"
                             if irow == 0 else "", fontsize=10)
                if irow == len(f_show) - 1:
                    ax.set_xlabel("$R_{L}$")
            axes[irow][0].set_ylabel(
                f"$\\frac{{1}}{{N_{{jets}}}} \\frac{{dN}}{{dR_{{L}}}}$  "
                f"({FRACTION_STYLE[fr]['label']})")
        # row annotation for the fraction (visible even when titles collapse)
        fig.suptitle(f"Jet $p_{{T}}$ = {jetpt[0]}–{jetpt[1]} GeV/c, {cut}, {weight}, "
                     f"$N_{{jets}}$ = {nj:,.0f}", fontsize=11)
        out = os.path.join(outdir, f"subjet_eec_errorbars_{pr}.pdf")
        fig.savefig(out)
        plt.close(fig)
        print("wrote", out)


def _bin_edges(centers):
    """Reconstruct log-spaced bin edges from bin centers (the EEC hists are
    log-binned in R_L): interior edges are geometric midpoints, the outer
    edges are extrapolated geometrically."""
    c = np.asarray(centers, dtype=float)
    edges = np.empty(len(c) + 1)
    edges[1:-1] = np.sqrt(c[:-1] * c[1:])
    edges[0] = c[0] ** 2 / edges[1]
    edges[-1] = c[-1] ** 2 / edges[-2]
    return edges


def plot_rel_vs_rl(results, outdir, tag, cut, weight, fractions):
    """Per jet-pT bin: rel. statistical uncertainty vs R_L, one panel per
    component, one curve per fraction."""
    for jetpt in JET_PT_BINS:
        entries = [results[c].get(jetpt) for c in COMPONENTS]
        if all(e is None for e in entries):
            continue
        fig, axes = plt.subplots(1, len(COMPONENTS), figsize=(12, 4),
                                 sharey=True, constrained_layout=True)
        pr = ptrange_token(jetpt, tag == "groomed")
        for ax, comp, entry in zip(axes, COMPONENTS, entries):
            if entry is None:
                ax.set_visible(False)
                continue
            for fr in fractions:
                rel = entry["fractions"][fr]
                style = FRACTION_STYLE[fr]
                m = np.isfinite(rel)
                ax.plot(entry["centers"][m], rel[m], markersize=4,
                        linewidth=1.2, **style)
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_xlabel("$R_{L}$")
            ax.set_title(COMPONENT_LABELS[comp], fontsize=11)
            ax.grid(True, which="both", alpha=0.25, linewidth=0.5)
            # mark the R_L region excluded from the plot / summary numbers
            hi = RL_SHADE_HI if RL_SHADE_HI is not None else ax.get_xlim()[1]
            ax.axvspan(RL_SHADE_LO, hi, color="0.92", zorder=0)
        axes[0].set_ylabel("Relative statistical uncertainty")
        handles, labels = axes[0].get_legend_handles_labels()
        axes[1].legend(handles, labels, loc="upper center", ncols=len(fractions),
                       frameon=False, fontsize=9,
                       title="Fraction of statistics", title_fontsize=9)
        nj = next((e["num_jets"] for e in entries if e and e["num_jets"]), None)
        njtxt = f",  $N_{{jets}}$ = {nj:,.0f}" if nj else ""
        fig.suptitle(f"Jet $p_{{T}}$ = {jetpt[0]}–{jetpt[1]} GeV/c, {cut}, {weight}{njtxt}",
                     fontsize=11)
        out = os.path.join(outdir, f"relunc_vs_RL_{pr}.pdf")
        fig.savefig(out)
        plt.close(fig)
        print("wrote", out)


def plot_summary_vs_pt(summaries, outdir, tag, cut, weight, fractions):
    """Median rel. uncertainty (in the summary R_L window) vs jet pT bin,
    one panel per component."""
    fig, axes = plt.subplots(1, len(COMPONENTS), figsize=(12, 4),
                             sharey=True, constrained_layout=True)
    x = [0.5 * (lo + hi) for lo, hi in JET_PT_BINS]
    for ax, comp in zip(axes, COMPONENTS):
        for fr in fractions:
            y = [summaries["data"][comp].get(j, {}).get(fr, np.nan) for j in JET_PT_BINS]
            style = FRACTION_STYLE[fr]
            ax.plot(x, y, markersize=6, linewidth=1.4, **style)
        ax.set_xscale("log")
        ax.set_xticks(x, minor=False)
        ax.set_xticklabels([f"{lo}–{hi}" for lo, hi in JET_PT_BINS],
                           rotation=45, fontsize=8)
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        ax.set_xlabel("Jet $p_{T}$ (GeV/c)")
        ax.set_title(COMPONENT_LABELS[comp], fontsize=11)
        ax.grid(True, which="both", alpha=0.25, linewidth=0.5)
    axes[0].set_yscale("log")
    axes[0].set_ylabel("Median rel. stat. unc. in $R_{L}$\n"
                       f"({RL_SUMMARY_LO}–{RL_SUMMARY_HI})")
    handles, labels = axes[0].get_legend_handles_labels()
    axes[0].legend(handles, labels, loc="upper left", frameon=False, fontsize=9,
                   title="Fraction of statistics", title_fontsize=9)
    fig.suptitle(f"{tag} bins, {cut}, {weight}  —  "
                 "$\\delta(f) = \\delta(100\\%)/\\sqrt{f}$", fontsize=11)
    out = os.path.join(outdir, "summary_relunc_vs_jetpt.pdf")
    fig.savefig(out)
    plt.close(fig)
    print("wrote", out)


def write_summary_table(summaries, outdir, tag, cut, weight, fractions, num_jets):
    """Summary table (per jet-pT bin: median rel. unc. in %, per component and
    fraction, plus N_jets), rendered to PDF and CSV."""
    frac_labels = [FRACTION_STYLE[fr]["label"] for fr in fractions]

    cell_text = []
    for jetpt in JET_PT_BINS:
        row = [f"{jetpt[0]}–{jetpt[1]}"]
        nj = num_jets.get(jetpt)
        row.append(f"{nj:,.0f}" if nj else "—")
        row.append(f"{100 / np.sqrt(nj):.2f}" if nj else "—")
        for comp in COMPONENTS:
            s = summaries["data"][comp].get(jetpt, {})
            for fr in fractions:
                v = s.get(fr, np.nan)
                row.append(f"{100 * v:.2f}" if np.isfinite(v) else "—")
        cell_text.append(row)

    header = (["Jet $p_{T}$\n(GeV/c)", "$N_{jets}$", "$1/\\sqrt{N_{jets}}$\n(%)"]
              + [f"{COMPONENT_LABELS[c]}\n{fl}"
                 for c in COMPONENTS for fl in frac_labels])

    col_widths = [0.13, 0.11, 0.11] + [0.092] * (len(header) - 3)

    fig, ax = plt.subplots(figsize=(11, 0.42 * (len(cell_text) + 3)))
    ax.axis("off")
    tab = ax.table(cellText=cell_text, colLabels=header, loc="center",
                   cellLoc="center", colWidths=col_widths)
    tab.auto_set_font_size(False)
    tab.set_fontsize(9)
    tab.scale(1, 1.45)
    for (r, c), cell in tab.get_celld().items():
        cell.set_edgecolor("0.85")
        if r == 0:
            cell.set_facecolor("#deebf7")
            cell.set_text_props(fontweight="bold")
            cell.set_height(cell.get_height() * 1.6)
        elif c <= 2:
            cell.set_facecolor("0.96")
    # column group separators between components
    n_meta = 3
    for k in range(1, len(COMPONENTS) + 1):
        col = n_meta + k * len(fractions) - 1
        for (r, c), cell in tab.get_celld().items():
            if c == col:
                cell.set_edgecolor("0.4")
    ax.set_title("Median relative statistical uncertainty (%) in "
                 f"$R_L \\in$ [{RL_SUMMARY_LO}, {RL_SUMMARY_HI}]\n"
                 f"{tag} bins, {cut}, {weight}   |   "
                 "$\\delta(f) = \\delta(100\\%)/\\sqrt{f}$", fontsize=11)
    out_pdf = os.path.join(outdir, "summary_table.pdf")
    fig.savefig(out_pdf, bbox_inches="tight")
    plt.close(fig)
    print("wrote", out_pdf)

    out_csv = os.path.join(outdir, "summary_table.csv")
    with open(out_csv, "w") as fh:
        flat_header = ["jetpt_lo", "jetpt_hi", "num_jets", "one_over_sqrt_njets_percent"]
        for comp in COMPONENTS:
            flat_header += [f"{comp}_{fl.replace('%', 'pct')}" for fl in frac_labels]
        fh.write(",".join(flat_header) + "\n")
        for jetpt, row in zip(JET_PT_BINS, cell_text):
            vals = [f"{jetpt[0]}", f"{jetpt[1]}", row[1], row[2]] + row[3:]
            fh.write(",".join(vals) + "\n")
    print("wrote", out_csv)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--binning", choices=["groomed", "ungroomed", "both"],
                    default="groomed",
                    help="which pT slicing / file to read (default: groomed)")
    ap.add_argument("--cut", default="sd0.1", help="grooming tag (default sd0.1)")
    ap.add_argument("--weight", default="wwradpt",
                    help="pair-weight token (default wwradpt)")
    ap.add_argument("--fractions", default="1.0,0.5,0.1",
                    help="comma-separated statistics fractions")
    args = ap.parse_args()

    fractions = [float(x) for x in args.fractions.split(",")]
    binnings = ["groomed", "ungroomed"] if args.binning == "both" else [args.binning]

    for tag in binnings:
        path = ROOTFILE_PATHS[tag]
        print(f"\n=== {tag} ===\n{path}")
        outdir = os.path.join(BASE_PLOT_DIR, "stat_uncertainties",
                              "groomed_bins" if tag == "groomed" else "ungroomed_bins",
                              f"{args.cut}_{args.weight}")
        os.makedirs(outdir, exist_ok=True)

        # DATASETS entries of None resolve to the binning-specific file
        datasets = {name: (path if p is None else p)
                    for name, p in DATASETS.items()}
        if len(datasets) > 1:
            print(f"NOTE: {len(datasets)} datasets configured; "
                  "the cross-dataset fraction assessment will run.")

        results, summaries, num_jets = {}, {}, {}
        for name, dpath in datasets.items():
            print(f"reading dataset '{name}': {dpath}")
            results[name] = collect_dataset(dpath, tag == "groomed",
                                            args.cut, args.weight, fractions)
            summaries[name] = {
                comp: {j: summarize(e) if (e := results[name][comp].get(j)) else {}
                       for j in JET_PT_BINS}
                for comp in COMPONENTS
            }
            num_jets = {j: (results[name][comp][j]["num_jets"]
                            if j in results[name][comp] else None)
                        for comp in COMPONENTS for j in JET_PT_BINS}
            num_jets = {j: v for j, v in num_jets.items() if v is not None}

        plot_rel_vs_rl(results["data"], outdir, tag, args.cut, args.weight, fractions)
        plot_eec_errorbars(results["data"], outdir, tag, args.cut, args.weight, fractions)
        plot_summary_vs_pt(summaries, outdir, tag, args.cut, args.weight, fractions)
        write_summary_table(summaries, outdir, tag, args.cut, args.weight,
                            fractions, num_jets)

        # ---- console summary ----
        print(f"\nMedian relative statistical uncertainty (%) in "
              f"R_L in [{RL_SUMMARY_LO}, {RL_SUMMARY_HI}], {tag}, {args.cut}, {args.weight}")
        header = f"{'jet pT':>10} | {'N_jets':>9} | " + " | ".join(
            f"{COMPONENT_LABELS_PLAIN[c]:>7} {FRACTION_STYLE[f]['label']:>5}"
            for c in COMPONENTS for f in fractions)
        print(header)
        print("-" * len(header))
        for jetpt in JET_PT_BINS:
            nj = num_jets.get(jetpt)
            cells = []
            for comp in COMPONENTS:
                s = summaries["data"][comp].get(jetpt, {})
                for fr in fractions:
                    v = s.get(fr, np.nan)
                    cells.append(f"{100 * v:7.2f}" if np.isfinite(v) else "     —")
            print(f"{jetpt[0]}-{jetpt[1]:>5} | "
                  f"{nj if nj else 0:9,.0f} | " + " | ".join(cells))

        # ---- cross-dataset assessment ----
        if len(summaries) > 1:
            fstar = cross_dataset_fractions(summaries)
            print("\nFraction f* at which dataset B's uncertainty equals "
                  "dataset A's full-statistics uncertainty, f* = (dA/dB)^2:")
            for (comp, jbin, a, b), v in sorted(fstar.items()):
                print(f"  {comp} {jbin[0]}-{jbin[1]}: f*({a} full vs {b}) = {v:.3f}")


if __name__ == "__main__":
    main()
