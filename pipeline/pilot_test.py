import json
import os
import shutil
import statistics
import subprocess
import sys
import time
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent.parent
RAWREAD_DLL = str(BASE_DIR / "RawRead" / "bin" / "Release" / "net8.0" / "RawRead.dll")
COMPAREMS2_EXE = str(BASE_DIR / "compareMS2-cmd" / "compareMS2.exe")
PILOT_DIR = Path(__file__).resolve().parent / "pilot"
PILOT_DIR.mkdir(parents=True, exist_ok=True)

PILOT_RAWS = [
    ("01", Path(r"L:\promec\Animesh\Miriam\01.raw")),
    ("q_3", Path(r"L:\promec\Animesh\Miriam\raw\3.raw")),
]

SUFFIXES = [
    ".centroid.MGF",
    ".profile.MGF",
    ".profile.intensity0.charge0.MS.txt",
    ".MZ.txt",
    ".chromatogram.txt",
    ".intensity0.charge0.FFT.txt",
    ".mzFFT.txt",
]


def run_rawread(raw_path: Path):
    print(f"\n=== Converting {raw_path} ===")
    t0 = time.perf_counter()
    res = subprocess.run(
        ["dotnet", RAWREAD_DLL, str(raw_path)],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.PIPE,
        text=True,
    )
    elapsed = time.perf_counter() - t0
    print(f"Exit code: {res.returncode} | Elapsed: {elapsed:.2f}s")
    if res.stderr.strip():
        print(f"Stderr:\n{res.stderr.strip()}")
    if res.returncode != 0:
        raise RuntimeError(f"RawRead failed on {raw_path} with code {res.returncode}")

    outputs = {}
    for sfx in SUFFIXES:
        p = Path(str(raw_path) + sfx)
        exists = p.exists()
        size = p.stat().st_size if exists else 0
        outputs[sfx] = (p, exists, size)
        print(f"  {p.name}: exists={exists}, size={size:,} bytes ({size / (1024*1024):.2f} MB)")
    return elapsed, outputs


def inspect_mgf(mgf_path: Path, label: str):
    print(f"\n=== Inspecting MGF: {label} ({mgf_path}) ===")
    size = mgf_path.stat().st_size
    if size == 0:
        print("  EMPTY MGF (0 bytes)")
        return {"size": 0, "spectra": 0}

    first_30 = []
    spectra = 0
    rts = []
    pepmasses = []
    peak_counts = []
    basepeak_ints = []
    has_comma_decimal = False

    cur_peaks = 0
    cur_max_int = 0.0
    in_ions = False

    with mgf_path.open("r", encoding="utf-8", errors="replace") as f:
        for idx, line in enumerate(f):
            if idx < 30:
                first_30.append(line.rstrip("\r\n"))
            s = line.strip()
            if not s:
                continue
            if s.startswith("BEGIN IONS"):
                in_ions = True
                cur_peaks = 0
                cur_max_int = 0.0
            elif s.startswith("END IONS"):
                if in_ions:
                    spectra += 1
                    peak_counts.append(cur_peaks)
                    basepeak_ints.append(cur_max_int)
                in_ions = False
            elif s.startswith("RTINSECONDS="):
                val_str = s.split("=", 1)[1].strip()
                if "," in val_str:
                    has_comma_decimal = True
                try:
                    rts.append(float(val_str))
                except ValueError:
                    pass
            elif s.startswith("PEPMASS="):
                val_str = s.split("=", 1)[1].strip().split()[0]
                if "," in val_str:
                    has_comma_decimal = True
                try:
                    pepmasses.append(float(val_str))
                except ValueError:
                    pass
            elif in_ions and s[0].isdigit():
                parts = s.split()
                if len(parts) >= 2:
                    if "," in parts[0] or "," in parts[1]:
                        has_comma_decimal = True
                    try:
                        inten = float(parts[1])
                        cur_peaks += 1
                        if inten > cur_max_int:
                            cur_max_int = inten
                    except ValueError:
                        pass

    print("  --- First 30 lines ---")
    for l in first_30:
        print(f"  {l}")
    print("  --- Stats ---")
    print(f"  spectra_count (END IONS): {spectra}")
    print(f"  comma_decimal_detected: {has_comma_decimal}")
    if rts:
        print(f"  RT min..max (sec): {min(rts):.3f} .. {max(rts):.3f}")
    if pepmasses:
        print(f"  PEPMASS min..max: {min(pepmasses):.4f} .. {max(pepmasses):.4f}")
    if peak_counts:
        print(f"  peak_count min/median/max: {min(peak_counts)} / {statistics.median(peak_counts):.1f} / {max(peak_counts)}")
    if basepeak_ints:
        print(f"  basepeak_intensity min/median/max: {min(basepeak_ints):.1f} / {statistics.median(basepeak_ints):.1f} / {max(basepeak_ints):.1f}")
    return {
        "size": size,
        "spectra": spectra,
        "rt_min": min(rts) if rts else None,
        "rt_max": max(rts) if rts else None,
        "peak_median": statistics.median(peak_counts) if peak_counts else None,
        "bp_median": statistics.median(basepeak_ints) if basepeak_ints else None,
    }


def run_compare(name: str, a_path: Path, b_path: Path, extra_args, out_txt: str, out_json: Path):
    args = [
        COMPAREMS2_EXE,
        "-A", str(a_path),
        "-B", str(b_path),
        "-p", "2.05",
        "-w", "10000",
        "-W", "1,1000000",
        "-r", "60",
        "-R", "0,100000",
        "-c", "0.8",
        "-f", "0",
        "-q", "0",
        "-d", "2",
        "-N", "-1",
        "-o", out_txt,
        "-J", str(out_json),
        *extra_args,
    ]
    print(f"\n=== compareMS2 [{name}] ===")
    print("  CMD:", " ".join(args))
    t0 = time.perf_counter()
    res = subprocess.run(args, capture_output=True, text=True)
    elapsed = time.perf_counter() - t0
    print(f"  Exit code: {res.returncode} | Elapsed: {elapsed:.3f}s")
    if res.stdout.strip():
        print("  Stdout:\n" + "\n".join("    " + l for l in res.stdout.strip().splitlines()))
    if res.stderr.strip():
        print("  Stderr:\n" + "\n".join("    " + l for l in res.stderr.strip().splitlines()))
    if res.returncode == 0 and out_json.exists():
        data = json.loads(out_json.read_text(encoding="utf-8"))
        summary = {
            k: data.get(k)
            for k in ["datasetA", "datasetB", "datasetAQC", "datasetBQC", "nrComparisons", "nrGtCutoff", "setDistance", "setMetric"]
        }
        print("  JSON summary:", json.dumps(summary))
    return res.returncode, elapsed


def main():
    copied_mgfs = {}
    for key, raw_path in PILOT_RAWS:
        elapsed, outputs = run_rawread(raw_path)
        non_empty_mgfs = []
        for sfx in (".centroid.MGF", ".profile.MGF"):
            p, exists, size = outputs[sfx]
            if exists and size > 0:
                inspect_mgf(p, f"{key}{sfx}")
                non_empty_mgfs.append((sfx, p))
        dest = PILOT_DIR / f"{key}.mgf"
        if len(non_empty_mgfs) == 1:
            shutil.copy2(non_empty_mgfs[0][1], dest)
        elif len(non_empty_mgfs) == 2:
            with dest.open("wb") as out_f:
                for _, src in non_empty_mgfs:
                    with src.open("rb") as in_f:
                        shutil.copyfileobj(in_f, out_f)
        else:
            raise RuntimeError(f"Both centroid and profile MGF are empty for {raw_path}")
        print(f"Copied pilot MGF to {dest} ({dest.stat().st_size:,} bytes)")
        copied_mgfs[key] = dest

    mgf_01 = copied_mgfs["01"]
    mgf_q3 = copied_mgfs["q_3"]

    # Benchmark -o NUL vs temp txt on self-compare first
    run_compare(
        "self_01_cli_defaults_oNUL",
        mgf_01,
        mgf_01,
        ["-m", "0,0", "-s", "0.5", "-n", "0"],
        "NUL",
        PILOT_DIR / "pilot_self_nul.json",
    )
    run_compare(
        "cross_q3_vs_01_cli_defaults",
        mgf_q3,
        mgf_01,
        ["-m", "0,0", "-s", "0.5", "-n", "0"],
        str(PILOT_DIR / "pilot_cross_cli.txt"),
        PILOT_DIR / "pilot_cross_cli.json",
    )
    run_compare(
        "cross_q3_vs_01_gui_defaults",
        mgf_q3,
        mgf_01,
        ["-m", "10000,0", "-s", "1.0", "-n", "10"],
        str(PILOT_DIR / "pilot_cross_gui.txt"),
        PILOT_DIR / "pilot_cross_gui.json",
    )


if __name__ == "__main__":
    main()
