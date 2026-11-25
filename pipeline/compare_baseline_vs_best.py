import argparse
import csv
import math
import statistics
from pathlib import Path


def read_per_query_bg_median(per_query_dir: Path, q_stem: str) -> float:
    p = per_query_dir / f"{q_stem}_enrichment.tsv"
    with p.open(encoding="utf-8") as f:
        sims = [float(r["similarity"]) for r in csv.DictReader(f, delimiter="\t")]
    return statistics.median(sims) if sims else 0.0


def load_top_matches(res_dir: Path):
    rows = {}
    top_path = res_dir / "all_queries_top_matches.tsv"
    pq_dir = res_dir / "per_query"
    with top_path.open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            q = r["query"]
            sim1 = float(r["top1_similarity"])
            sim2 = float(r["top2_similarity"])
            ratio12 = sim1 / max(sim2, 1e-9)
            bg_med = read_per_query_bg_median(pq_dir, q)
            over_bg = sim1 / max(bg_med, 1e-9)
            or_ha = math.inf if r["top1_odds_ratio_ha"] == "Inf" else float(r["top1_odds_ratio_ha"])
            rows[q] = {
                "query": q,
                "spectra": int(r["query_spectra"]),
                "top1": r["top1_library"],
                "sim1": sim1,
                "dist1": float(r["top1_distance"]),
                "matched1": int(r["top1_matched_a"]),
                "total1": int(r["top1_total_ab"]),
                "fold1": float(r["top1_fold_enrichment"]),
                "or_ha": or_ha,
                "p_enrich": float(r["top1_p_enrich"]),
                "fdr": float(r["top1_fdr_enrich"]),
                "top2": r["top2_library"],
                "sim2": sim2,
                "margin12": float(r["sim_margin_1_2"]),
                "ratio12": ratio12,
                "bg_med": bg_med,
                "over_bg": over_bg,
            }
    return rows


def summarize(name: str, items):
    n = len(items)
    med_sim1 = statistics.median(x["sim1"] for x in items)
    med_rat = statistics.median(x["ratio12"] for x in items)
    med_mgn = statistics.median(x["margin12"] for x in items)
    med_ovbg = statistics.median(x["over_bg"] for x in items)
    med_fold = statistics.median(x["fold1"] for x in items)
    med_or = statistics.median(x["or_ha"] for x in items)
    med_match = statistics.median(x["matched1"] for x in items)
    n_fdr = sum(1 for x in items if x["fdr"] < 0.05)
    n_clr25 = sum(1 for x in items if x["ratio12"] >= 1.25 and x["sim1"] >= 0.05)
    n_clr50 = sum(1 for x in items if x["ratio12"] >= 1.50 and x["sim1"] >= 0.05)
    print(
        f"[{name}] n={n} | FDR<0.05={n_fdr}/{n} | Clr1.25={n_clr25} | Clr1.50={n_clr50} | "
        f"MedMatch={med_match:.0f} | Sim1={med_sim1:.4f} | Mgn12={med_mgn:.4f} | "
        f"Rat12={med_rat:.3f} | OvBG={med_ovbg:.2f} | Fold={med_fold:.2f} | OR(HA)={med_or:.2f}"
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--baseline-dir", required=True)
    ap.add_argument("--best-dir", required=True)
    ap.add_argument("--out-tsv", required=True)
    args = ap.parse_args()

    base_map = load_top_matches(Path(args.baseline_dir))
    best_map = load_top_matches(Path(args.best_dir))

    # Preserve baseline order (already naturally sorted)
    queries = list(base_map.keys())
    if set(queries) != set(best_map.keys()):
        raise RuntimeError(f"Query sets differ: base={len(queries)} vs best={len(best_map)}")

    out_p = Path(args.out_tsv)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    header = [
        "query", "query_spectra", "changed",
        "base_top1", "base_sim1", "base_matched", "base_ratio12", "base_margin12", "base_over_bg", "base_fold", "base_or_ha", "base_fdr",
        "best_top1", "best_sim1", "best_matched", "best_ratio12", "best_margin12", "best_over_bg", "best_fold", "best_or_ha", "best_fdr",
        "best_top2", "best_sim2", "delta_ratio12", "delta_or_ha",
    ]
    changed_rows = []
    with out_p.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(header)
        for q in queries:
            b = base_map[q]
            o = best_map[q]
            chg = 1 if b["top1"] != o["top1"] else 0
            if chg:
                changed_rows.append((q, b, o))
            w.writerow([
                q, o["spectra"], chg,
                b["top1"], f"{b['sim1']:.4f}", b["matched1"], f"{b['ratio12']:.4f}", f"{b['margin12']:.4f}", f"{b['over_bg']:.4f}", f"{b['fold1']:.4f}", f"{b['or_ha']:.4f}", b["fdr"],
                o["top1"], f"{o['sim1']:.4f}", o["matched1"], f"{o['ratio12']:.4f}", f"{o['margin12']:.4f}", f"{o['over_bg']:.4f}", f"{o['fold1']:.4f}", f"{o['or_ha']:.4f}", o["fdr"],
                o["top2"], f"{o['sim2']:.4f}", f"{o['ratio12'] - b['ratio12']:+.4f}", f"{o['or_ha'] - b['or_ha']:+.4f}",
            ])

    summarize("BASELINE", [base_map[q] for q in queries])
    summarize("BEST", [best_map[q] for q in queries])

    ambig_qs = ["13", "18", "26", "34", "36_", "64", "66", "71"]
    print("\n=== CHANGED TOP-1 SPECIES CALLS (" + str(len(changed_rows)) + "/98) ===")
    for q, b, o in changed_rows:
        print(f"  {q:>4s}: {b['top1']} (sim={b['sim1']:.4f}, rat={b['ratio12']:.3f}, OR={b['or_ha']:.2f}, FDR={b['fdr']:.2e}) -> "
              f"{o['top1']} (sim={o['sim1']:.4f}, rat={o['ratio12']:.3f}, OR={o['or_ha']:.2f}, FDR={o['fdr']:.2e}; top2={o['top2']})")

    print("\n=== BENCHMARK AMBIGUOUS/SHIFTED COHORT (8 QUERIES) ===")
    for q in ambig_qs:
        b, o = base_map[q], best_map[q]
        print(f"  {q:>4s}: BASE={b['top1']} (sim={b['sim1']:.4f}, rat={b['ratio12']:.3f}, OR={b['or_ha']:.2f}) | "
              f"BEST={o['top1']} (sim={o['sim1']:.4f}, rat={o['ratio12']:.3f}, OR={o['or_ha']:.2f}, top2={o['top2']})")


if __name__ == "__main__":
    main()
