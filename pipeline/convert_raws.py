import argparse
import concurrent.futures
import os
import re
import shutil
import subprocess
import sys
import threading
import time
from pathlib import Path

RAWREAD_DLL = str(Path(__file__).resolve().parent.parent.parent / "RawRead" / "bin" / "Release" / "net8.0" / "RawRead.dll")

SPECIES_MAP_19 = {
    "01": "01_Gadus_morhua",
    "03": "03_Merluccius_merluccius",
    "05": "05_Pollachius_virens",
    "11": "11_Melanogrammus_aeglefinus",
    "13": "13_Pollachius_pollachius",
    "21": "21_Micromesistius_poutassou",
    "25": "25_Clupea_harengus",
    "27": "27_Scomber_scombrus",
    "29": "29_Trachurus_trachurus",
    "33": "33_Pleuronectes_platessa",
    "35": "35_Limanda_limanda",
    "39": "39_Scophthalmus_maximus",
    "40": "40_Cyclopterus_lumpus",
    "44": "44_Ammodytes_marinus",
    "52": "52_Amblyraja_radiata",
    "54": "54_Callionymus_lyra",
    "56": "56_Argentina_silus",
    "58": "58_Merlangius_merlangus",
    "60": "60_Eutrigla_gurnardus",
}


def natural_key(s: str):
    return [int(tok) if tok.isdigit() else tok.lower() for tok in re.split(r"(\d+)", s)]


def last_non_blank_line_is_end_ions(path: Path) -> bool:
    try:
        size = path.stat().st_size
        if size == 0:
            return False
        read_len = min(4096, size)
        with path.open("rb") as f:
            f.seek(size - read_len)
            tail = f.read(read_len).decode("utf-8", errors="replace")
        for line in reversed(tail.splitlines()):
            stripped = line.strip()
            if stripped:
                return stripped == "END IONS"
    except OSError:
        return False
    return False


def get_populated_mgfs(raw_path: Path):
    res = []
    for sfx in (".centroid.MGF", ".profile.MGF"):
        p = Path(str(raw_path) + sfx)
        if p.exists():
            try:
                sz = p.stat().st_size
                if sz > 0:
                    res.append((p, sz))
            except OSError:
                pass
    return res


def is_conversion_complete(raw_path: Path) -> bool:
    mzfft = Path(str(raw_path) + ".mzFFT.txt")
    try:
        if not mzfft.exists() or mzfft.stat().st_size <= 0:
            return False
    except OSError:
        return False

    mgfs = get_populated_mgfs(raw_path)
    if not mgfs:
        return False
    return all(last_non_blank_line_is_end_ions(p) for p, _ in mgfs)


def scan_mgf_stats(mgf_path: Path):
    spectra_count = 0
    rt_min = None
    rt_max = None
    with mgf_path.open("rb") as f:
        for line in f:
            s = line.strip()
            if s == b"END IONS":
                spectra_count += 1
            elif s.startswith(b"RTINSECONDS="):
                try:
                    rt = float(s[12:])
                    if rt_min is None or rt < rt_min:
                        rt_min = rt
                    if rt_max is None or rt > rt_max:
                        rt_max = rt
                except ValueError:
                    pass
    return spectra_count, rt_min, rt_max


def copy_or_concat_mgf(mgfs, dest: Path):
    total_src_bytes = sum(sz for _, sz in mgfs)
    if dest.exists():
        try:
            if dest.stat().st_size == total_src_bytes:
                return total_src_bytes
        except OSError:
            pass
    tmp_dest = dest.with_suffix(".mgf.tmp")
    if len(mgfs) == 1:
        shutil.copyfile(mgfs[0][0], tmp_dest)
    else:
        with tmp_dest.open("wb") as out_f:
            for src_p, _ in mgfs:
                with src_p.open("rb") as in_f:
                    shutil.copyfileobj(in_f, out_f, length=4 * 1024 * 1024)
    os.replace(tmp_dest, dest)
    return dest.stat().st_size


def main():
    parser = argparse.ArgumentParser(description="Batch convert Thermo .raw files using RawRead.dll")
    parser.add_argument("--src-dir", required=True)
    parser.add_argument("--out-mgf-dir", required=True)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--log", required=True)
    parser.add_argument("--species-map", default="")
    args = parser.parse_args()

    src_dir = Path(args.src_dir)
    out_mgf_dir = Path(args.out_mgf_dir)
    manifest_path = Path(args.manifest)
    log_path = Path(args.log)

    out_mgf_dir.mkdir(parents=True, exist_ok=True)
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    log_path.parent.mkdir(parents=True, exist_ok=True)

    raw_files = sorted(
        [p for p in src_dir.iterdir() if p.is_file() and p.suffix.lower() == ".raw"],
        key=lambda p: natural_key(p.name),
    )
    if not raw_files:
        raise RuntimeError(f"No .raw files found in {src_dir}")

    lock = threading.Lock()
    progress = {"done": 0, "failed": 0}
    total = len(raw_files)
    t_batch_start = time.perf_counter()

    log_file = log_path.open("w", encoding="utf-8")

    def log_msg(msg: str):
        with lock:
            print(msg, flush=True)
            log_file.write(msg + "\n")
            log_file.flush()

    log_msg(f"Starting RawRead batch: {total} files in {src_dir} -> {out_mgf_dir} (workers={args.workers})")

    def process_one(raw_path: Path):
        t0 = time.perf_counter()
        raw_bytes = raw_path.stat().st_size
        stem = raw_path.stem
        dest_mgf = out_mgf_dir / f"{stem}.mgf"

        if is_conversion_complete(raw_path):
            status = "skipped_existing"
            conv_elapsed = 0.0
        else:
            proc = subprocess.run(
                ["dotnet", RAWREAD_DLL, str(raw_path)],
                stdout=subprocess.DEVNULL,
                stderr=subprocess.PIPE,
                text=True,
            )
            conv_elapsed = time.perf_counter() - t0
            if proc.returncode != 0:
                with lock:
                    progress["done"] += 1
                    progress["failed"] += 1
                    idx = progress["done"]
                err_txt = proc.stderr.strip().replace("\n", " | ")
                log_msg(f"[FAIL {idx}/{total}] {raw_path.name} rc={proc.returncode} err={err_txt}")
                return {
                    "file": dest_mgf.name,
                    "stem": stem,
                    "raw_bytes": raw_bytes,
                    "mgf_bytes": 0,
                    "spectra_count": 0,
                    "rt_min_s": "",
                    "rt_max_s": "",
                    "elapsed_s": round(conv_elapsed, 2),
                    "status": f"failed_rc_{proc.returncode}",
                }
            status = "converted"

        mgfs = get_populated_mgfs(raw_path)
        if not mgfs:
            with lock:
                progress["done"] += 1
                progress["failed"] += 1
                idx = progress["done"]
            log_msg(f"[FAIL {idx}/{total}] {raw_path.name} empty MGF after RawRead")
            return {
                "file": dest_mgf.name,
                "stem": stem,
                "raw_bytes": raw_bytes,
                "mgf_bytes": 0,
                "spectra_count": 0,
                "rt_min_s": "",
                "rt_max_s": "",
                "elapsed_s": round(time.perf_counter() - t0, 2),
                "status": "failed_empty_mgf",
            }

        mgf_bytes = copy_or_concat_mgf(mgfs, dest_mgf)
        spectra_count, rt_min, rt_max = scan_mgf_stats(dest_mgf)
        total_elapsed = time.perf_counter() - t0

        if spectra_count <= 0:
            with lock:
                progress["done"] += 1
                progress["failed"] += 1
                idx = progress["done"]
            log_msg(f"[FAIL {idx}/{total}] {raw_path.name} 0 spectra in {dest_mgf.name}")
            status = "failed_zero_spectra"
        else:
            with lock:
                progress["done"] += 1
                idx = progress["done"]
            log_msg(
                f"[OK {idx}/{total}] {raw_path.name} -> {dest_mgf.name} "
                f"({status}, conv={conv_elapsed:.1f}s, total={total_elapsed:.1f}s, "
                f"spectra={spectra_count}, mb={mgf_bytes / (1024*1024):.1f})"
            )

        return {
            "file": dest_mgf.name,
            "stem": stem,
            "raw_bytes": raw_bytes,
            "mgf_bytes": mgf_bytes,
            "spectra_count": spectra_count,
            "rt_min_s": f"{rt_min:.3f}" if rt_min is not None else "",
            "rt_max_s": f"{rt_max:.3f}" if rt_max is not None else "",
            "elapsed_s": round(total_elapsed, 2),
            "status": status,
        }

    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        rows = list(pool.map(process_one, raw_files))

    rows.sort(key=lambda r: natural_key(r["file"]))

    has_species_map = bool(args.species_map)
    if has_species_map:
        s2s_lines = []
        for r in rows:
            sp = SPECIES_MAP_19.get(r["stem"], r["stem"])
            r["species"] = sp
            s2s_lines.append(f"{r['file']}\t{sp}\n")
        Path(args.species_map).write_text("".join(s2s_lines), encoding="utf-8")

    with manifest_path.open("w", encoding="utf-8") as mf:
        if has_species_map:
            mf.write("file\tspecies\traw_bytes\tmgf_bytes\tspectra_count\trt_min_s\trt_max_s\telapsed_s\tstatus\n")
            for r in rows:
                mf.write(
                    f"{r['file']}\t{r['species']}\t{r['raw_bytes']}\t{r['mgf_bytes']}\t"
                    f"{r['spectra_count']}\t{r['rt_min_s']}\t{r['rt_max_s']}\t{r['elapsed_s']}\t{r['status']}\n"
                )
        else:
            mf.write("file\traw_bytes\tmgf_bytes\tspectra_count\trt_min_s\trt_max_s\telapsed_s\tstatus\n")
            for r in rows:
                mf.write(
                    f"{r['file']}\t{r['raw_bytes']}\t{r['mgf_bytes']}\t"
                    f"{r['spectra_count']}\t{r['rt_min_s']}\t{r['rt_max_s']}\t{r['elapsed_s']}\t{r['status']}\n"
                )

    batch_elapsed = time.perf_counter() - t_batch_start
    log_msg(f"Finished {total} files in {batch_elapsed:.1f}s (failed={progress['failed']})")
    log_file.close()

    if progress["failed"] > 0:
        sys.exit(1)


if __name__ == "__main__":
    main()
