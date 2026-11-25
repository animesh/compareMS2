import argparse
import csv
import math
import statistics
from collections import defaultdict
from pathlib import Path


def load_rows(paths):
    rows = []
    for p in paths:
        with open(p, encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                r["_source"] = Path(p).name
                for int_col in [
                    "I", "N", "f", "d", "gt_q2_ok", "gt_q3_ok", "gt_q1_ok",
                    "n_zero_match", "min_top1_matched", "median_top1_matched",
                    "n_clear_125", "n_clear_150", "ambig_n_rescued",
                ]:
                    r[int_col] = int(float(r[int_col]))
                for flt_col in [
                    "b", "s", "n", "m", "r", "p", "c",
                    "gt_q2_ratio", "gt_q3_ratio",
                    "median_top1_sim", "median_top2_sim", "median_bg_sim",
                    "median_sim_margin_1_2", "median_sim_ratio_1_2", "median_sim_over_bg",
                    "median_fold_enrich", "median_or_ha",
                    "ambig_median_ratio", "ambig_median_margin",
                    "q36_ratio", "q18_ratio", "q64_ratio", "q66_ratio", "q71_ratio",
                ]:
                    r[flt_col] = float(r[flt_col])
                rows.append(r)
    return rows


def score_row(r):
    # Balanced composite discrimination & biological accuracy score:
    # Emphasizes Top-1/Top-2 ratio (overall + ambiguous/shifted queries), enrichment OR/fold,
    # background contrast, and count of clearly resolved queries, without rewarding degenerate low-match configs.
    ratio_term = math.log(max(r["median_sim_ratio_1_2"], 1.0))
    ambig_term = math.log(max(r["ambig_median_ratio"], 1.0))
    bg_term = 0.25 * math.log(max(r["median_sim_over_bg"], 1.0))
    or_term = 0.35 * math.log(max(r["median_or_ha"], 1.0))
    clear_term = 0.015 * r["n_clear_150"] + 0.02 * r["ambig_n_rescued"]
    gt_term = 0.05 * r["gt_q1_ok"]
    # Slight reward for keeping matched spectra substantial (>= 500 median) so statistical power stays rock-solid
    pow_term = 0.08 * min(1.0, math.log10(max(r["median_top1_matched"], 1)) / 3.5)
    return ratio_term + 1.2 * ambig_term + bg_term + or_term + clear_term + gt_term + pow_term


def fmt_cfg(r):
    return (
        f"{r['prep_id']} | b={r['b']:g} s={r['s']:g} n={r['n']:g} m={r['m']:g} I={r['I']} N={r['N']} "
        f"| r={r['r']:g} p={r['p']:g} f={r['f']} c={r['c']:g} d={r['d']}"
    )


def print_table(title, items, limit=15):
    print(f"\n=== {title} (showing {min(len(items), limit)} of {len(items)}) ===")
    hdr = (
        f"{'Rank':>4} {'Score':>6} {'GT':>3} {'nZ':>2} {'Clr25':>5} {'Clr50':>5} {'AmbR':>4} "
        f"{'MedMatch':>8} {'Sim1':>6} {'Mgn12':>6} {'Rat12':>6} {'AmbRat':>6} {'OvBG':>6} {'Fold':>5} {'OR_HA':>6}  Config"
    )
    print(hdr)
    for idx, r in enumerate(items[:limit], 1):
        gt_s = f"{r['gt_q2_ok']}{r['gt_q3_ok']}{r['gt_q1_ok']}"
        print(
            f"{idx:4d} {r['_score']:6.3f} {gt_s:>3} {r['n_zero_match']:2d} "
            f"{r['n_clear_125']:5d} {r['n_clear_150']:5d} {r['ambig_n_rescued']:4d} "
            f"{r['median_top1_matched']:8d} {r['median_top1_sim']:6.4f} {r['median_sim_margin_1_2']:6.4f} "
            f"{r['median_sim_ratio_1_2']:6.3f} {r['ambig_median_ratio']:6.3f} {r['median_sim_over_bg']:6.2f} "
            f"{r['median_fold_enrich']:5.2f} {r['median_or_ha']:6.2f}  {fmt_cfg(r)}"
        )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tsvs", nargs="+")
    ap.add_argument("--out-leaderboard", default="")
    args = ap.parse_args()

    rows = load_rows(args.tsvs)
    for r in rows:
        r["_score"] = score_row(r)

    valid = [
        r for r in rows
        if r["gt_q2_ok"] == 1 and r["gt_q3_ok"] == 1
        and r["n_zero_match"] == 0 and r["median_top1_matched"] >= 100
        and r["min_top1_matched"] >= 50 and r["median_top1_sim"] >= 0.05
    ]
    valid.sort(key=lambda r: r["_score"], reverse=True)

    # Identify exact baseline CLI & baseline GUI rows if present
    base_cli = [
        r for r in rows
        if r["prep_id"] == "baseline" and r["r"] == 60 and abs(r["p"] - 2.05) < 1e-6
        and r["f"] == 0 and abs(r["c"] - 0.8) < 1e-6 and r["d"] == 2
    ]
    gui_def = [
        r for r in rows
        if r["prep_id"] == "gui_default" and r["r"] == 60 and abs(r["p"] - 2.05) < 1e-6
        and r["f"] == 0 and abs(r["c"] - 0.8) < 1e-6 and r["d"] == 2
    ]

    if base_cli:
        print_table("REFERENCE BASELINE CLI", base_cli, 5)
    if gui_def:
        print_table("REFERENCE GUI DEFAULT", gui_def, 5)

    gui_valid = [r for r in valid if abs(r["b"] - 0.2) < 1e-9 and r["I"] == 20 and r["N"] == -1]
    print_table("TOP OVERALL CLI CONFIGS", valid, 20)
    print_table("TOP GUI-COMPATIBLE CONFIGS (b=0.2, I=20, N=-1)", gui_valid, 15)

    # Single-parameter sensitivity around valid configs (best achievable per parameter value)
    for param, key_fn in [
        ("BinSize (b)", lambda r: r["b"]),
        ("Scaling (s)", lambda r: r["s"]),
        ("Noise (n)", lambda r: r["n"]),
        ("MinBasepeak (m)", lambda r: r["m"]),
        ("MinPeaks (I)", lambda r: r["I"]),
        ("TopN (N)", lambda r: r["N"]),
        ("MaxRT (r)", lambda r: r["r"]),
        ("MaxPrecursor (p)", lambda r: r["p"]),
        ("SpecMetric (f)", lambda r: r["f"]),
        ("Cutoff (c)", lambda r: r["c"]),
        ("SetMetric (d)", lambda r: r["d"]),
    ]:
        by_val = defaultdict(list)
        for r in valid:
            by_val[key_fn(r)].append(r)
        if len(by_val) > 1:
            best_per_val = [max(grp, key=lambda r: r["_score"]) for grp in by_val.values()]
            best_per_val.sort(key=lambda r: key_fn(r))
            print_table(f"BEST CONFIG PER {param}", best_per_val, 20)

    if args.out_leaderboard:
        out_p = Path(args.out_leaderboard)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        cols = ["rank", "composite_score", "gui_compatible"] + [
            k for k in rows[0].keys() if not k.startswith("_")
        ]
        with out_p.open("w", encoding="utf-8", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(cols)
            for idx, r in enumerate(valid[:200], 1):
                is_gui = 1 if (abs(r["b"] - 0.2) < 1e-9 and r["I"] == 20 and r["N"] == -1) else 0
                w.writerow([idx, f"{r['_score']:.4f}", is_gui] + [r[c] for c in cols[3:]])
        print(f"\nWrote top-{min(200, len(valid))} leaderboard -> {out_p}")


if __name__ == "__main__":
    main()
