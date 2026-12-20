#!/usr/bin/env python3
"""
aop-kinetics-toolkit
====================

Dependency-free tools for HPLC calibration and pseudo-first-order kinetics
in advanced oxidation process (AOP) experiments, such as the degradation of
organic micropollutants by activated peroxymonosulfate (PMS) or peracetic
acid (PAA).

Commands
--------
  calibrate   Linear HPLC calibration with R^2, LOD and LOQ
  fit         Pseudo-first-order rate constant (k_obs), half-life and removal
  synergy     Synergy factor of a combined system

Examples
--------
  python aop_kinetics.py calibrate calibration_example.csv
  python aop_kinetics.py fit kinetics_example.csv
  python aop_kinetics.py fit kinetics_areas.csv --slope 4005 --intercept 12
  python aop_kinetics.py synergy --k-combined 0.050 --k-single 0.006 0.004

Requires only the Python 3 standard library.
"""

import argparse
import csv
import math
import sys

__version__ = "0.1.0"


# ---------------------------------------------------------------------------
# Core functions
# ---------------------------------------------------------------------------

def linear_fit(x, y):
    """Ordinary least-squares fit of y = slope * x + intercept.

    Returns a dict with slope, intercept, r2 and s_res (the residual
    standard deviation, with n - 2 degrees of freedom).
    """
    n = len(x)
    if n != len(y):
        raise ValueError("x and y must have the same length.")
    if n < 3:
        raise ValueError("At least 3 points are required for a linear fit.")
    mx = sum(x) / n
    my = sum(y) / n
    sxx = sum((xi - mx) ** 2 for xi in x)
    if sxx == 0:
        raise ValueError("All x values are identical; cannot fit a line.")
    sxy = sum((xi - mx) * (yi - my) for xi, yi in zip(x, y))
    slope = sxy / sxx
    intercept = my - slope * mx
    ss_res = sum((yi - (slope * xi + intercept)) ** 2 for xi, yi in zip(x, y))
    ss_tot = sum((yi - my) ** 2 for yi in y)
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan")
    s_res = math.sqrt(ss_res / (n - 2))
    return {"slope": slope, "intercept": intercept, "r2": r2, "s_res": s_res, "n": n}


def calibration(conc, area):
    """HPLC calibration: peak area = slope * concentration + intercept.

    LOD and LOQ follow the ICH Q2 approach based on the residual standard
    deviation of the regression (sigma) and the slope (S):
        LOD = 3.3 * sigma / S
        LOQ = 10  * sigma / S
    """
    fit = linear_fit(conc, area)
    fit["lod"] = 3.3 * fit["s_res"] / fit["slope"]
    fit["loq"] = 10.0 * fit["s_res"] / fit["slope"]
    return fit


def area_to_conc(area, slope, intercept=0.0):
    """Convert a peak area to concentration using a calibration line."""
    if slope == 0:
        raise ValueError("Calibration slope must not be zero.")
    return (area - intercept) / slope


def pseudo_first_order(t, c):
    """Fit ln(C0/Ct) = k_obs * t, with the line forced through the origin.

    The first point is taken as C0. Points with non-positive concentration
    are skipped because their logarithm is undefined.

    Returns a dict with k_obs (1/time unit), r2, half_life, removal_pct
    (at the last time point) and the number of points used.
    """
    if len(t) != len(c):
        raise ValueError("Time and concentration lists must have the same length.")
    if len(t) < 3:
        raise ValueError("At least 3 time points are required.")
    c0 = c[0]
    if c0 <= 0:
        raise ValueError("The initial concentration C0 must be positive.")

    ts, ys, skipped = [], [], 0
    for ti, ci in zip(t, c):
        if ci <= 0:
            skipped += 1
            continue
        ts.append(ti)
        ys.append(math.log(c0 / ci))

    stt = sum(ti * ti for ti in ts)
    if stt == 0:
        raise ValueError("Time values must not all be zero.")
    k = sum(ti * yi for ti, yi in zip(ts, ys)) / stt

    my = sum(ys) / len(ys)
    ss_res = sum((yi - k * ti) ** 2 for ti, yi in zip(ts, ys))
    ss_tot = sum((yi - my) ** 2 for yi in ys)
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan")

    return {
        "k_obs": k,
        "r2": r2,
        "half_life": math.log(2) / k if k > 0 else float("inf"),
        "removal_pct": (1.0 - c[-1] / c0) * 100.0,
        "n_used": len(ts),
        "n_skipped": skipped,
    }


def synergy_factor(k_combined, k_single):
    """Synergy factor S = k_combined / sum(k_single).

    S > 1 indicates that the combined system is faster than the sum of its
    individual processes.
    """
    total = sum(k_single)
    if total <= 0:
        raise ValueError("The sum of the individual rate constants must be positive.")
    return k_combined / total


# ---------------------------------------------------------------------------
# CSV helpers
# ---------------------------------------------------------------------------

def read_columns(path, wanted):
    """Read the requested columns from a CSV file as floats.

    `wanted` maps a logical name to a list of accepted header names
    (case-insensitive). Returns a dict of lists; a column that is not
    found maps to None.
    """
    with open(path, newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh)
        if reader.fieldnames is None:
            raise ValueError(f"{path} appears to be empty.")
        headers = {h.strip().lower(): h for h in reader.fieldnames}
        mapping = {}
        for key, options in wanted.items():
            mapping[key] = next((headers[o] for o in options if o in headers), None)
        data = {key: ([] if col else None) for key, col in mapping.items()}
        for row_num, row in enumerate(reader, start=2):
            if not any((v or "").strip() for v in row.values()):
                continue
            for key, col in mapping.items():
                if col is None:
                    continue
                raw = (row.get(col) or "").strip()
                try:
                    data[key].append(float(raw))
                except ValueError:
                    raise ValueError(f"{path}, line {row_num}: '{raw}' in column '{col}' is not a number.")
    return data


CONC_HEADERS = ["conc_mg_l", "conc", "concentration", "c"]
AREA_HEADERS = ["peak_area", "area"]
TIME_HEADERS = ["time_min", "time", "t"]


# ---------------------------------------------------------------------------
# Command-line interface
# ---------------------------------------------------------------------------

def cmd_calibrate(args):
    d = read_columns(args.csv, {"conc": CONC_HEADERS, "area": AREA_HEADERS})
    if d["conc"] is None or d["area"] is None:
        sys.exit("Calibration CSV needs the columns 'conc_mg_L' and 'peak_area'.")
    r = calibration(d["conc"], d["area"])
    print(f"Points        : {r['n']}")
    print(f"Slope         : {r['slope']:.4f}  (area per mg/L)")
    print(f"Intercept     : {r['intercept']:.4f}")
    print(f"R^2           : {r['r2']:.5f}")
    print(f"Residual SD   : {r['s_res']:.4f}")
    print(f"LOD (3.3s/S)  : {r['lod']:.3f} mg/L")
    print(f"LOQ (10s/S)   : {r['loq']:.3f} mg/L")


def cmd_fit(args):
    d = read_columns(args.csv, {"t": TIME_HEADERS, "conc": CONC_HEADERS, "area": AREA_HEADERS})
    if d["t"] is None:
        sys.exit("Kinetics CSV needs a 'time_min' column.")
    if d["conc"] is not None:
        conc = d["conc"]
    elif d["area"] is not None:
        if args.slope is None:
            sys.exit("The CSV has peak areas; pass --slope (and --intercept) from your calibration.")
        conc = [area_to_conc(a, args.slope, args.intercept) for a in d["area"]]
    else:
        sys.exit("Kinetics CSV needs a 'conc_mg_L' or a 'peak_area' column.")

    r = pseudo_first_order(d["t"], conc)
    print(f"Points used   : {r['n_used']}" + (f"  ({r['n_skipped']} non-positive skipped)" if r["n_skipped"] else ""))
    print(f"C0            : {conc[0]:.3f} mg/L")
    print(f"k_obs         : {r['k_obs']:.4f} 1/min")
    print(f"R^2           : {r['r2']:.4f}")
    print(f"Half-life     : {r['half_life']:.2f} min")
    print(f"Removal       : {r['removal_pct']:.1f} % at t = {d['t'][-1]:g} min")


def cmd_synergy(args):
    s = synergy_factor(args.k_combined, args.k_single)
    print(f"Synergy factor S = {s:.2f}  ({'synergistic' if s > 1 else 'not synergistic'})")


def main(argv=None):
    p = argparse.ArgumentParser(
        prog="aop_kinetics",
        description="HPLC calibration and pseudo-first-order kinetics for AOP experiments.",
    )
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    sub = p.add_subparsers(dest="command", required=True)

    c = sub.add_parser("calibrate", help="linear calibration with R^2, LOD and LOQ")
    c.add_argument("csv", help="CSV with columns conc_mg_L, peak_area")
    c.set_defaults(func=cmd_calibrate)

    f = sub.add_parser("fit", help="pseudo-first-order k_obs, half-life and removal")
    f.add_argument("csv", help="CSV with time_min and either conc_mg_L or peak_area")
    f.add_argument("--slope", type=float, help="calibration slope (needed for peak areas)")
    f.add_argument("--intercept", type=float, default=0.0, help="calibration intercept (default 0)")
    f.set_defaults(func=cmd_fit)

    s = sub.add_parser("synergy", help="synergy factor S = k_combined / sum(k_single)")
    s.add_argument("--k-combined", type=float, required=True, help="k_obs of the combined system")
    s.add_argument("--k-single", type=float, nargs="+", required=True, help="k_obs of each individual process")
    s.set_defaults(func=cmd_synergy)

    args = p.parse_args(argv)
    try:
        args.func(args)
    except (ValueError, OSError) as exc:
        sys.exit(f"Error: {exc}")


if __name__ == "__main__":
    main()
