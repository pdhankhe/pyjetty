"""
Single source of truth for the systematic-variation notebooks in this folder.

Pick the systematic ONCE, either
  * in the notebook's "CHOOSE SYSTEMATIC" cell (default when run by hand), or
  * from the shell:  JSE_SYS=paireff jupyter ...   /   python run_all.py --sys paireff
and every notebook resolves the same input files through get_paths().

Usage in a notebook:
    import sys_config as sc
    chosen_sys = sc.chosen_sys(default="trkeff")
    P = sc.get_paths(chosen_sys)          # dict of file paths (see _build_paths)
    sc.setup_plot_saving(P, "plots_fr_sys")   # every plt.show() also writes PDFs

Naming conventions follow the macros:
  * unfold.C / unfolding_tests.C append "_rebinRL<n>" before ".root" when run with
    rebinRL=n, so always pass the PLAIN outfile name (e.g. unfolded_<sys>.root) and
    the rebinned file ends up as unfolded_<sys>_rebinRL2.root.
"""

import os
import re

import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------
# Base locations
# ---------------------------------------------------------------------------
SYS_ROOTFILE_PATH = "/global/cfs/cdirs/alice/blianggi/mypyjetty/storage/jse/rootfiles/sys/unfolding"
RMS_SYS_JOB_PATH = "/global/cfs/cdirs/alice/alicepro/hiccup/rstorage/alice/AnalysisResults/blianggi/jse/rms_syst"
DATA_JOB_PATH = "/global/cfs/cdirs/alice/alicepro/hiccup/rstorage/alice/AnalysisResults/blianggi/jse/data"

# RM of the nominal unfolding: used by entries with rm_job="nominal"
NOMINAL_RM = "/global/cfs/cdirs/alice/alicepro/hiccup/rstorage/alice/AnalysisResults/blianggi/jse/rms/60403841/response_groomed_forunfolding_merged.root"

PLOT_BASE_PATH = "/global/cfs/cdirs/alice/blianggi/mypyjetty/storage/jse/plots/sys"

LABELS = ["AA", "AB", "BB", "rad"]
ENV_VAR = "JSE_SYS"

# ---------------------------------------------------------------------------
# Systematic definitions: the only place to edit when a job finishes
#   sys_str  : folder / file tag of the variation
#   rm_job   : job id under rms_syst/<sys_str>/
#   data_job : job id under data/
#   title    : human-readable label drawn on the plots
#   data_file: (optional) merged data file name inside data/<data_job>/,
#              default AnalysisResultsMerged_groomedbins.root
#   base     : (optional) key of another entry to compare this variation to in
#              syst_eec.py (default: the nominal unfolding). E.g. the generator
#              systematic is Herwig fast sim vs PYTHIA fast sim (same detector
#              model), not Herwig fast sim vs the nominal full simulation.
#   reference: (optional) True for an entry that is only a comparison baseline
#              (e.g. pythia_fastsim), not a systematic on its own
#   rm_job="nominal" : the variation is unfolded with the nominal RM (e.g. priors)
#   group    : (optional) "unfolding" for the sources in UNFOLDING_SOURCES, which
#              syst_eec.py combines as an RMS before adding to the total
#   iter_offsets : (optional) the variation is the baseline unfolding itself, read
#              at iteration + offset (regularization); it has no files of its own
#   members  : (optional) keys of the entries this one combines (e.g. up/down);
#              it has no files of its own
#   combine  : with iter_offsets / members: "average" or "max" of |rel diff| per bin
# ---------------------------------------------------------------------------
SYSTEMATICS = {
    "trkeff": dict(sys_str="trkeff_s1", rm_job="62451396", data_job="60320414",
                   title="tracking efficiency"), # (seed 1)"),
    "paireff": dict(sys_str="paireff_dphi0p01_deta0p008", rm_job="63022360", data_job="62990593",
                    data_file="AnalysisResultsMerged_groomedbins_pairdphi0p01_pairdeta0p008.root",
                    title=r"pair efficiency ($\Delta\varphi$ 0.01, $\Delta\eta$ 0.008)"),
    "gendep": dict(sys_str="generator_herwig63294267", rm_job="63445508", data_job="60320414",
                   base="pythia_fastsim",
                   title="generator dependence"),
    # PYTHIA through the same fast simulation as Herwig (eff_smear_run3.py, fastsim_make_rms.py):
    # baseline of gendep. Generation job 63725428; set rm_job once the RM job has run.
    "pythia_fastsim": dict(sys_str="generator_pythia63725428", rm_job="TBD", data_job="60320414",
                           reference=True,
                           title="PYTHIA fast simulation"),

    # ---- unfolding systematics ----
    "regularization": dict(sys_str="regularization", rm_job="nominal", data_job="60320414",
                           group="unfolding", iter_offsets=(-1, +1), combine="average",
                           title="regularization"),
    # prior: give --sys prior (not the members) to syst_eec.py
    "prior": dict(sys_str="prior", rm_job="nominal", data_job="60320414",
                  group="unfolding", members=("prior_up", "prior_down"), combine="max",
                  title="prior"),
    "prior_up": dict(sys_str="prior_pt0p15_w0p1", rm_job="nominal", data_job="60320414",
                     group="unfolding", title=r"prior $p_T^{+0.15}\,w^{+0.1}$"),
    "prior_down": dict(sys_str="prior_ptm0p15_wm0p1", rm_job="nominal", data_job="60320414",
                       group="unfolding", title=r"prior $p_T^{-0.15}\,w^{-0.1}$"),
    # set rm_job and data_job once the jobs have run
    "truncation": dict(sys_str="truncation_detpt15", rm_job="TBD", data_job="TBD",
                       group="unfolding", title=r"truncation (det $p_T$ > 15 GeV)"),
    "binning": dict(sys_str="binning_detw24", rm_job="TBD", data_job="TBD",
                    group="unfolding", title="binning (24 det. weight bins)"),
}

# combined by syst_eec.py as sqrt(sum rel_diff^2 / N), N = number of these given with --sys
UNFOLDING_SOURCES = ("regularization", "prior", "truncation", "binning")


def chosen_sys(default="trkeff"):
    """Systematic to use: $JSE_SYS if set (run_all.py sets it), else `default`."""
    return os.environ.get(ENV_VAR, default)


def describe(key):
    """Labels and plot directory of `key`; works for every entry, no files needed."""
    cfg = SYSTEMATICS[key]
    return dict(key=key, sys_str=cfg["sys_str"], title=cfg["title"],
                plot_dir=f"{PLOT_BASE_PATH}/{cfg['sys_str']}")


def _build_paths(key):
    cfg = SYSTEMATICS[key]
    s = cfg["sys_str"]
    d = f"{SYS_ROOTFILE_PATH}/{s}"
    t = f"{d}/tests"
    return dict(
        key=key,
        sys_str=s,
        title=cfg["title"],
        # --- inputs to the unfolding ---
        preunfold_rm=NOMINAL_RM if cfg["rm_job"] == "nominal" else
                     f"{RMS_SYS_JOB_PATH}/{s}/{cfg['rm_job']}/response_groomed_forunfolding_merged.root",
        preunfold_data=f"{DATA_JOB_PATH}/{cfg['data_job']}/{cfg.get('data_file', 'AnalysisResultsMerged_groomedbins.root')}",
        # --- unfold.C / unfold1D.C outputs ---
        unfolded=f"{d}/unfolded_{s}.root",
        unfolded_rebinRL2=f"{d}/unfolded_{s}_rebinRL2.root",
        unfolded1D=f"{d}/unfolded1D_{s}.root",
        # --- unfolding_tests.C / unfolding1D_tests.C outputs (one file per pair label) ---
        closure_tests_1D=f"{t}/unfolded1D_tests_{s}.root",
        closure_tests={lab: f"{t}/unfolded_tests_{lab}_{s}.root" for lab in LABELS},
        closure_tests_rebinRL2={lab: f"{t}/unfolded_tests_{lab}_{s}_rebinRL2.root" for lab in LABELS},
        # --- dump_response_internals.C output (Htruth/Hmeasured of the sys RM) ---
        response_internals=f"{d}/response_internals_{s}.root",
        plot_dir=f"{PLOT_BASE_PATH}/{s}",
        base=cfg.get("base"),
    )


_NOT_FILES = ("key", "sys_str", "title", "plot_dir", "base")


def _iter_files(p):
    """(name, path) for every input file; per-label entries as (name, path) too."""
    for k, v in p.items():
        if k in _NOT_FILES:
            continue
        for path in (v.values() if isinstance(v, dict) else [v]):
            yield k, path


def get_paths(key, check=True, required=None):
    """All file paths for systematic `key`.

    check    : verify that files exist; missing ones are reported together.
    required : path names (e.g. ["unfolded1D", "closure_tests"]) that must exist
               -> FileNotFoundError (others are not checked).
               None = every file is required.
    """
    if key not in SYSTEMATICS:
        raise ValueError(f"unknown systematic {key!r}; choose one of {sorted(SYSTEMATICS)}")
    cfg = SYSTEMATICS[key]
    if "iter_offsets" in cfg or "members" in cfg:
        raise ValueError(f"systematic {key!r} has no unfolded files of its own; use it with syst_eec.py"
                         + (f", or choose one of {list(cfg['members'])}" if "members" in cfg else ""))
    p = _build_paths(key)
    if "TBD" in (p["sys_str"], cfg["rm_job"], cfg["data_job"]):
        raise ValueError(f"systematic {key!r} is not fully defined yet (TBD in SYSTEMATICS)")
    if check:
        missing = [(n, f) for n, f in _iter_files(p)
                   if (required is None or n in required) and not os.path.exists(f)]
        if missing:
            raise FileNotFoundError("missing inputs for systematic {!r}:\n  ".format(key)
                                    + "\n  ".join(f"{n}: {f}" for n, f in missing))
    return p


# ---------------------------------------------------------------------------
# Plot labelling + PDF saving
# ---------------------------------------------------------------------------
_state = dict(dir=None, title=None, tag="plot", counter=0)


def _slug(s):
    return re.sub(r"[^A-Za-z0-9_.+-]+", "_", s).strip("_") or "plot"


def setup_plot_saving(paths, notebook_name):
    """From now on every plt.show() first stamps the systematic onto each open
    figure and saves it as <plot_dir>/<notebook_name>/<NNN>_<tag>.pdf.
    NNN counts figures in notebook order; <tag> is set with plot_tag()."""
    out = os.path.join(paths["plot_dir"], notebook_name)
    os.makedirs(out, exist_ok=True)
    _state.update(dir=out, title=f"sys: {paths['title']} ({paths['sys_str']})", tag="plot", counter=0)
    # keep the true original on the pyplot module so a re-import of this file
    # can never wrap the wrapper
    if not hasattr(plt, "_sys_config_orig_show"):
        plt._sys_config_orig_show = plt.show
    plt.show = _show_and_save
    _register_end_of_cell_hook()
    print(f"[sys_config] saving PDFs to {out}")
    return out


def _save_open_figs():
    for num in plt.get_fignums():
        fig = plt.figure(num)
        if not getattr(fig, "_sys_saved", False):
            save_fig(fig)


def _register_end_of_cell_hook():
    """Figures that are never passed to plt.show() (e.g. `fig = make_plot()` as the
    last line of a cell) are drawn by the inline backend at the end of the cell and
    then closed. Run our saver first so those are written too."""
    try:
        ip = get_ipython()  # noqa: F821  (defined inside IPython)
    except NameError:
        return
    cbs = ip.events.callbacks["post_execute"]
    if _save_open_figs not in cbs:
        cbs.insert(0, _save_open_figs)


def plot_tag(tag):
    """Name used for the PDFs of the following figures (e.g. 'AA_final_EEC')."""
    _state["tag"] = _slug(tag)


def label_fig(fig):
    """Stamp the systematic name in the top-left corner of a figure (once)."""
    if _state["title"] and not getattr(fig, "_sys_labelled", False):
        fig.text(0.005, 0.995, _state["title"], ha="left", va="top", fontsize=9,
                 color="dimgray", transform=fig.transFigure)
        fig._sys_labelled = True


def save_fig(fig):
    """Label and save one figure as <NNN>_<tag>.pdf. Returns the PDF path."""
    label_fig(fig)
    _state["counter"] += 1
    path = os.path.join(_state["dir"], f"{_state['counter']:03d}_{_state['tag']}.pdf")
    fig.savefig(path, bbox_inches="tight")
    fig._sys_saved = True
    return path


def _show_and_save(*args, **kwargs):
    _save_open_figs()
    return plt._sys_config_orig_show(*args, **kwargs)
