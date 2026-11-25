import json
import math
import sys

FIELDS = ["datasetA", "datasetB", "datasetAQC", "datasetBQC", "nrComparisons", "nrGtCutoff", "setMetric"]


def parse_dist(v):
    if v == "INF":
        return math.inf
    return float(v)


def compare_two(ref_path: str, test_path: str, label: str):
    ref = json.loads(open(ref_path, encoding="utf-8").read())
    test = json.loads(open(test_path, encoding="utf-8").read())

    for k in FIELDS:
        if ref.get(k) != test.get(k):
            raise AssertionError(f"[{label}] Mismatch on {k}: ref={ref.get(k)!r} vs test={test.get(k)!r}")

    d_ref = parse_dist(ref.get("setDistance"))
    d_test = parse_dist(test.get("setDistance"))
    if math.isinf(d_ref) or math.isinf(d_test):
        if d_ref != d_test:
            raise AssertionError(f"[{label}] Mismatch INF setDistance: ref={d_ref} vs test={d_test}")
    elif abs(d_ref - d_test) >= 1e-12:
        raise AssertionError(f"[{label}] setDistance diff {abs(d_ref - d_test)} >= 1e-12: ref={d_ref} vs test={d_test}")

    h_ref = ref["dotProdHistogram"]["count"]
    h_test = test["dotProdHistogram"]["count"]
    if h_ref != h_test:
        diffs = [(i, h_ref[i], h_test[i]) for i in range(len(h_ref)) if h_ref[i] != h_test[i]]
        raise AssertionError(f"[{label}] Histogram mismatch in {len(diffs)} bins: first={diffs[:5]}")

    print(
        f"[EXACT MATCH PASS] {label}: AQC={test['datasetAQC']} BQC={test['datasetBQC']} "
        f"cmp={test['nrComparisons']} gt={test['nrGtCutoff']} dist={d_test} hist200=IDENTICAL"
    )


def main():
    if len(sys.argv) < 2:
        print("Usage: verify_json_exact.py <label::ref.json::test.json> ...")
        sys.exit(2)
    for spec in sys.argv[1:]:
        label, ref_p, test_p = spec.split("::", 2)
        compare_two(ref_p, test_p, label)


if __name__ == "__main__":
    main()
