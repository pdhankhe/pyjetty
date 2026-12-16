#!/usr/bin/env python3
"""
Run every systematics notebook in this folder for ONE systematic.

    python run_all.py --sys trkeff                 # all notebooks
    python run_all.py --sys paireff --only plots_fr_sys plots1D_fr_sys
    python run_all.py --list                       # show systematics + notebooks

The systematic is passed to the notebooks through $JSE_SYS (read by
sys_config.chosen_sys()). Each notebook saves its figures as PDFs in
    <sys_config.PLOT_BASE_PATH>/<sys_str>/<notebook>/
Nothing else is written: the notebooks in this folder are never modified and
the executed notebooks are not saved (a failing cell's error is printed instead).

Cells tagged "skip_run_all" (e.g. legacy sections that need undefined inputs)
are dropped before execution. A failing notebook does not stop the others;
a summary is printed at the end and the exit code is non-zero if any failed.

Run in the pyjetty env (needs nbclient + nbformat + the python3 kernel).
"""

import argparse
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sys_config as sc  # noqa: E402

NOTEBOOKS = [
    "plots1D_fr_sys",
    "plots1D_closure_tests_sys",
    "plots_fr_sys",
    "plots_closure_tests_part1_refolding_statistical_sys",
    "plots_closure_tests_part2_shape_prior_sys",
]
SKIP_TAG = "skip_run_all"


def run_one(name, paths, kernel, timeout):
    import nbformat
    from nbclient import NotebookClient
    from nbclient.exceptions import CellExecutionError

    nb = nbformat.read(os.path.join(HERE, name + ".ipynb"), as_version=4)
    n_before = len(nb.cells)
    nb.cells = [c for c in nb.cells if SKIP_TAG not in c.get("metadata", {}).get("tags", [])]
    skipped = n_before - len(nb.cells)

    client = NotebookClient(nb, kernel_name=kernel, timeout=timeout,
                            resources={"metadata": {"path": HERE}})
    t0 = time.time()
    err = None
    try:
        client.execute()
    except CellExecutionError as e:
        err = str(e).strip()          # failing cell source + traceback
    except Exception as e:            # kernel died, timeout, ...
        err = f"{type(e).__name__}: {e}"
    out_dir = os.path.join(paths["plot_dir"], name)
    n_pdf = len([f for f in os.listdir(out_dir) if f.endswith(".pdf")]) if os.path.isdir(out_dir) else 0
    return dict(name=name, ok=err is None, err=err, secs=time.time() - t0,
                skipped=skipped, out_dir=out_dir, n_pdf=n_pdf)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sys", help=f"systematic, one of {sorted(sc.SYSTEMATICS)}")
    ap.add_argument("--only", nargs="+", metavar="NOTEBOOK", help="run only these notebooks (names without .ipynb)")
    ap.add_argument("--kernel", default="python3", help="Jupyter kernel name (default: python3)")
    ap.add_argument("--timeout", type=int, default=3600, help="per-cell timeout in seconds (default: 3600)")
    ap.add_argument("--list", action="store_true", help="list systematics and notebooks, then exit")
    args = ap.parse_args()

    if args.list:
        print("systematics:")
        for k, v in sc.SYSTEMATICS.items():
            print(f"  {k:10s} sys_str={v['sys_str']}  rm_job={v['rm_job']}  data_job={v['data_job']}")
        print("notebooks:\n  " + "\n  ".join(NOTEBOOKS))
        return 0
    if not args.sys:
        ap.error("--sys is required")

    notebooks = NOTEBOOKS
    if args.only:
        unknown = sorted(set(args.only) - set(NOTEBOOKS))
        if unknown:
            ap.error(f"unknown notebook(s): {unknown}")
        notebooks = [n for n in NOTEBOOKS if n in args.only]

    # fail early on an unknown / undefined systematic; per-notebook file checks
    # happen inside each notebook (they need different files)
    paths = sc.get_paths(args.sys, check=False)
    os.environ[sc.ENV_VAR] = args.sys
    print(f"systematic {args.sys} ({paths['sys_str']}); PDFs -> {paths['plot_dir']}/<notebook>/")

    results = []
    for name in notebooks:
        print(f"\n=== {name} ...", flush=True)
        r = run_one(name, paths, args.kernel, args.timeout)
        results.append(r)
        print(f"    {'OK' if r['ok'] else 'FAILED'}  ({r['secs']:.0f} s, {r['n_pdf']} PDFs, {r['skipped']} cells skipped)")
        if not r["ok"]:
            print("    " + r["err"].replace("\n", "\n    "))

    print("\n=== summary ===")
    for r in results:
        print(f"  {'OK    ' if r['ok'] else 'FAILED'} {r['name']}")
        print(f"         {r['out_dir']}")
        if not r["ok"]:
            print(f"         {r['err'].splitlines()[-1]}")
    return 0 if all(r["ok"] for r in results) else 1


if __name__ == "__main__":
    sys.exit(main())
