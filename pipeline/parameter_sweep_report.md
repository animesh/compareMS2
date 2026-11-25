# `compareMS2` End-to-End Pipeline & Parameter Sweep Reproducibility Documentation (Miriam Dataset)

This document records the complete environment, repository revisions, input inventory, biological ground truth, step-by-step commands, parameter grids, ranking equations, verification checks, sensitivity tables, and final cohort comparison required to reproduce the Miriam Orbitrap Exploris 480 MS/MS species-matching study from raw Thermo `.raw` files through the optimized `98 × 33` (`3,234`-pair) comparison in `L:\promec\Animesh\Miriam\compareMS2_results_best\`.

---

## 1. Overview, Dataset Inventory & Biological Ground Truth

- **Instrument / Experiment:** Thermo Orbitrap Exploris 480 DDA proteomics dataset (`L:\promec\Animesh\Miriam`).
- **Reference library inputs (`33` files):**
  - Source `.raw`: `33` files in `L:\promec\Animesh\Miriam\` -> converted to `33` `.mgf` files in `L:\promec\Animesh\Miriam\library_mgf\` (`35,985–39,185` spectra per file; `rt_min` `481.5–609.0 s`; `rt_max` `3702.2–3736.8 s`, ~65 min LC gradient).
  - Manifest & species mapping: `L:\promec\Animesh\Miriam\library_mgf\library_manifest.tsv` and `L:\promec\Animesh\Miriam\library_mgf\sample2species.tsv` (`19` mapped species names plus `14` numbered/labeled sample stems: `15, 17, 19, 23, 31, 37, 42, 46, 48, 50, A3, A9, B3, B9`).
  - Library species map encoded in `convert_raws.py` (`SPECIES_MAP_19`):
    - `01`=`01_Gadus_morhua`, `03`=`03_Merluccius_merluccius`, `05`=`05_Pollachius_virens`, `11`=`11_Melanogrammus_aeglefinus`, `13`=`13_Pollachius_pollachius`, `21`=`21_Micromesistius_poutassou`, `25`=`25_Clupea_harengus`, `27`=`27_Scomber_scombrus`, `29`=`29_Trachurus_trachurus`, `33`=`33_Pleuronectes_platessa`, `35`=`35_Limanda_limanda`, `39`=`39_Scophthalmus_maximus`, `40`=`40_Cyclopterus_lumpus`, `44`=`44_Ammodytes_marinus`, `52`=`52_Amblyraja_radiata`, `54`=`54_Callionymus_lyra`, `56`=`56_Argentina_silus`, `58`=`58_Merlangius_merlangus`, `60`=`60_Eutrigla_gurnardus`.
- **Query inputs (`99` `.raw` -> `98` valid `.mgf`):**
  - Source `.raw`: `99` files in `L:\promec\Animesh\Miriam\raw\` -> `98` valid `.mgf` files in `L:\promec\Animesh\Miriam\raw_mgf\` (`4,742–22,578` spectra per file; `rt_min` `481.5–683.5 s`; `rt_max` `3577.8–3600.9 s`, ~60 min LC gradient) + `L:\promec\Animesh\Miriam\raw_mgf\query_manifest.tsv`.
  - Excluded corrupt `.raw`: `L:\promec\Animesh\Miriam\raw\45_.raw` (`1,041,462` bytes; unreadable by `ThermoFisher.CommonCore.RawFileReader.Facade.MemoryMappingRawFileLoader`; absent from prior MaxQuant `mqpar.xml`).
- **Independent MS/MS database-search ground truth:** Derived from MaxQuant search results in `L:\promec\Animesh\Miriam\raw\combined\txtNoSpec\proteinGroups.txt` (12 NCBI/Madhushri reference proteomes searched):
  - **Query `2`** = `05_Pollachius_virens` (`unique_pep = 283`, `msms = 444`; runner-up `Argentina silus` = `29`).
  - **Query `3`** = `13_Pollachius_pollachius` (`unique_pep = 277`, `msms = 418`; runner-up `Pollachius virens` = `47`).
  - **Query `1`** = `03_Merluccius_merluccius` (species absent from the 12 NCBI FASTAs searched in `txtNoSpec`, where max unique peptides across present proteomes was `41`).

---

## 2. Software Environment, Git Revisions & Pipeline Scripts

### 2.1 Toolchain & Runtimes (Windows x64 / PowerShell `pwsh`)

| Component | Exact Version / Build Target | Source / Install Location |
|---|---|---|
| **Go SDK** | `go1.27.4` (`windows/amd64`, compiled with `CGO_ENABLED=0`) | `https://go.dev/dl/go1.27.4.windows-amd64.zip` (SHA256 `178ab98950ac69ab25069307dc6ade79f3816e414cce95b4da166a115cde1e7e`), installed at `%LOCALAPPDATA%\Programs\go-sdk\go\bin\go.exe` |
| **.NET SDK** | `10.0.200-preview.0.26103.119` (builds `net8.0` target) | System `dotnet`; `RawRead.csproj` targets `net8.0` (`ThermoFisher.CommonCore.RawFileReader` `8.0.42`, `.Data` `8.0.42`, `.MassPrecisionEstimator` `8.0.42`, `MathNet.Numerics` `5.0.0`) |
| **Node.js** | `v24.14.0` | Runs `summarize_enrichment.js` importing `compareMS2\src\enrichment.js` |
| **Python** | `3.14.3` (standard library only: `argparse`, `csv`, `json`, `math`, `statistics`, `concurrent.futures`, `pathlib`, `subprocess`) | System `python` |

### 2.2 Git Repositories & Verified Revisions

| Repository | Remote URL | Local Path | Branch | Commit Hash |
|---|---|---|---|---|
| `RawRead` | `https://github.com/animesh/RawRead` | `L:\promec\Animesh\RawRead` | `master` | `3273df3d8e255b919e52514bf64763dd48918875` |
| `RawFileReader` | `https://github.com/animesh/RawFileReader` | `L:\promec\Animesh\RawFileReader` | — | Shallow clone (`--depth 1`, NuGet source for `ThermoFisher.CommonCore.*` `8.0.42`) |
| `compareMS2-cmd` | `https://github.com/animesh/compareMS2-cmd` | `L:\promec\Animesh\compareMS2-cmd` | `main` | `f52bb463a51b44a944a49dc775e5076ed64ab655` |
| `compareMS2` | — | `L:\promec\Animesh\compareMS2` | `dev` | `463393d2bba4667177be0c207b6e910f61ef4a54` |

### 2.3 Orchestration Scripts (`L:\promec\Animesh\miriam_pipeline\`)

- `convert_raws.py` (`10,111 B`): Parallel `dotnet RawRead.dll` runner; merges `.centroid.MGF` / `.profile.MGF` outputs when both exist, verifies `.mzFFT.txt` and trailing `END IONS`, counts spectra & RT bounds, writes `library_manifest.tsv` / `query_manifest.tsv` and `sample2species.tsv`.
- `compare_batch.go` -> `compare_batch.exe` (`4,452,864 B`): Go batch engine matching `compareMS2.exe` bit-for-bit (`-verify-pair A,B,out` mode + full `-lib-dir` × `-query-dir` matrix mode); loads libraries once into memory, indexes library precursor m/z via `MzEntry{PrecursorMz, RT, SpecPos}` binary search when scans are absent/ignored and library RTs are sorted, streams queries across worker goroutines.
- `sweep_params.go` -> `sweep_params.exe` (`4,470,784 B`): High-throughput parameter sweep engine; parses raw MGFs once into memory (`RawDataset`), re-bins per preprocessing config (`prep-json`), evaluates exact `(r, p, f, c, d)` grids jointly via cumulative threshold binning & `MzEntry` binary search (`-verify-baseline` mode + sweep TSV output).
- `analyze_sweep.py` (`6,545 B`): Filters valid non-degenerate configs, computes the composite score, prints overall & GUI-compatible rankings + single-parameter sensitivity slices, and writes `sweep_leaderboard.tsv` (`top-200`).
- `summarize_enrichment.js` (`8,207 B`): Reads pairwise JSONs, calls `computeLibraryEnrichment(..., 0, 'BH')` and `enrichmentToTSV` from `L:\promec\Animesh\compareMS2\src\enrichment.js`, and writes `per_query\*_enrichment.tsv`, `all_queries_top_matches.tsv`, `query_vs_library_similarity_matrix.tsv`, and `query_vs_library_fdr_matrix.tsv`.
- `verify_json_exact.py` (`1,834 B`): Asserts exact match between reference `compareMS2.exe` JSON and batch/sweep JSON on `datasetA`, `datasetB`, `datasetAQC`, `datasetBQC`, `nrComparisons`, `nrGtCutoff`, `setMetric`, `|setDistance_ref - setDistance_test| < 1e-12`, and all 200 bins of `dotProdHistogram.count`.
- `compare_baseline_vs_best.py` (`5,736 B`): Compares baseline vs best `all_queries_top_matches.tsv` + `per_query\*_enrichment.tsv`, prints cohort summary stats, lists changed top-1 calls and the 8 ambiguous/shifted benchmark queries, and writes `baseline_vs_best_comparison.tsv`.
- `pilot_test.py` (`8,067 B`): Early pilot harness used during initial pipeline setup.
- Sweep preprocessing specs: `prep_2a.json`, `prep_2b.json`, `prep_2c_screen.json`, `prep_2c_confirm.json` (verbatim contents reproduced in Section 3.4).

---

## 3. Step-by-Step Reproducible Command Protocol

### 3.1 Step 1 — Install Go SDK, Clone Repositories & Build Tools

**1. Install Go `1.27.4` with SHA256 verification:**

```powershell
$goExe = "$env:LOCALAPPDATA\Programs\go-sdk\go\bin\go.exe"
$sdkDir = "$env:LOCALAPPDATA\Programs\go-sdk"
$zipPath = "$env:TEMP\go1.27.4.windows-amd64.zip"
$expectedHash = "178ab98950ac69ab25069307dc6ade79f3816e414cce95b4da166a115cde1e7e"

if (-not (Test-Path $goExe)) {
    New-Item -ItemType Directory -Force -Path $sdkDir | Out-Null
    curl.exe -fSL "https://go.dev/dl/go1.27.4.windows-amd64.zip" -o $zipPath
    if ($LASTEXITCODE -ne 0) { throw "Download failed with exit code $LASTEXITCODE" }
    $actualHash = (Get-FileHash -Path $zipPath -Algorithm SHA256).Hash.ToLowerInvariant()
    if ($actualHash -ne $expectedHash) {
        Remove-Item -Force $zipPath -ErrorAction SilentlyContinue
        throw "SHA256 mismatch: expected $expectedHash, got $actualHash"
    }
    tar.exe -xf $zipPath -C $sdkDir
    Remove-Item -Force $zipPath -ErrorAction SilentlyContinue
}
& $goExe version
```

**2. Clone `RawFileReader` & `RawRead` and build `RawRead.dll`:**

```powershell
git clone --depth 1 https://github.com/animesh/RawFileReader L:\promec\Animesh\RawFileReader
git clone https://github.com/animesh/RawRead L:\promec\Animesh\RawRead
dotnet build "L:\promec\Animesh\RawRead\RawRead.csproj" -c Release
```

**3. Build & test `compareMS2-cmd` reference binaries (`compareMS2.exe` & `compareMS2_to_distance_matrices.exe`):**

```powershell
$env:PATH = "$env:LOCALAPPDATA\Programs\go-sdk\go\bin;$env:PATH"
$env:CGO_ENABLED = "0"
Set-Location "L:\promec\Animesh\compareMS2-cmd"

Push-Location compareMS2
go vet ./...
go test -v ./...
go build -o ..\compareMS2.exe .
Pop-Location

Push-Location compareMS2_to_distance_matrices
go vet ./...
go test -v ./...
go build -o ..\compareMS2_to_distance_matrices.exe .
Pop-Location
```

**4. Build `miriam_pipeline` Go binaries (`compare_batch.exe` & `sweep_params.exe`):**

```powershell
$goExe = "$env:LOCALAPPDATA\Programs\go-sdk\go\bin\go.exe"
$env:CGO_ENABLED = "0"
& $goExe build -o "L:\promec\Animesh\miriam_pipeline\compare_batch.exe" "L:\promec\Animesh\miriam_pipeline\compare_batch.go"
& $goExe build -o "L:\promec\Animesh\miriam_pipeline\sweep_params.exe" "L:\promec\Animesh\miriam_pipeline\sweep_params.go"
```

---

### 3.2 Step 2 — Convert Thermo `.raw` Files to `.mgf`

**1. Reference library conversion (`33` `.raw` files -> `33` `.mgf`, `941.2s`, `failed=0`):**

```powershell
python "L:\promec\Animesh\miriam_pipeline\convert_raws.py" `
    --src-dir "L:\promec\Animesh\Miriam" `
    --out-mgf-dir "L:\promec\Animesh\Miriam\library_mgf" `
    --manifest "L:\promec\Animesh\Miriam\library_mgf\library_manifest.tsv" `
    --species-map "L:\promec\Animesh\Miriam\library_mgf\sample2species.tsv" `
    --workers 8 `
    --log "L:\promec\Animesh\miriam_pipeline\convert_library.log"
```

**2. Query run conversion (`99` `.raw` files -> `98` valid `.mgf`, `2350.8s`, `failed=1` [`45_.raw`]):**

```powershell
python "L:\promec\Animesh\miriam_pipeline\convert_raws.py" `
    --src-dir "L:\promec\Animesh\Miriam\raw" `
    --out-mgf-dir "L:\promec\Animesh\Miriam\raw_mgf" `
    --manifest "L:\promec\Animesh\Miriam\raw_mgf\query_manifest.tsv" `
    --workers 8 `
    --log "L:\promec\Animesh\miriam_pipeline\convert_queries.log"
```

---

### 3.3 Step 3 — Baseline Full-Cohort Run (`98 × 33 = 3,234` pairs)

Ran baseline CLI defaults (`568.87s` wall time, `6.87 GB` peak working set) and verified exactness against `compareMS2.exe` on pilot (`self_01_cli`, `cross_q3_01_cli`, `cross_q3_01_gui`) and post-run (`spot_3_vs_13`, `spot_1_vs_03`, `spot_50_vs_11`) pairs (baseline results remain untouched in `L:\promec\Animesh\Miriam\compareMS2_results\`):

```powershell
& "L:\promec\Animesh\miriam_pipeline\compare_batch.exe" `
    -lib-dir "L:\promec\Animesh\Miriam\library_mgf" `
    -query-dir "L:\promec\Animesh\Miriam\raw_mgf" `
    -out-dir "L:\promec\Animesh\miriam_pipeline\json_out" `
    -workers 20 -load-workers 6 `
    -p 2.05 -r 60 -R 0,100000 -W 1,1000000 -w 10000 `
    -c 0.8 -f 0 -s 0.5 -n 0 -m 0,0 -q 0 -d 2 -I 20 -L 109 -U 2000 -b 0.2 -N -1

New-Item -ItemType Directory -Force -Path "L:\promec\Animesh\Miriam\compareMS2_results\json" | Out-Null
robocopy "L:\promec\Animesh\miriam_pipeline\json_out" "L:\promec\Animesh\Miriam\compareMS2_results\json" "*.json" /MT:16 /NJH /NJS /NFL /NDL /NP

node "L:\promec\Animesh\miriam_pipeline\summarize_enrichment.js" `
    --json-dir "L:\promec\Animesh\miriam_pipeline\json_out" `
    --sample2species "L:\promec\Animesh\Miriam\library_mgf\sample2species.tsv" `
    --query-manifest "L:\promec\Animesh\Miriam\raw_mgf\query_manifest.tsv" `
    --out-dir "L:\promec\Animesh\Miriam\compareMS2_results"
```

---

### 3.4 Step 4 — Multi-Phase Parameter Sweep (`L:\promec\Animesh\Miriam\compareMS2_sweep\`)

#### 3.4.1 Exactness Gate (`-verify-baseline`)

Before and after editing `sweep_params.go` (inline `RT` inside `MzEntry` + `needSA` fast path), `sweep_params.exe -verify-baseline` was asserted against `L:\promec\Animesh\Miriam\compareMS2_results\json\`:

```powershell
& "L:\promec\Animesh\miriam_pipeline\sweep_params.exe" -verify-baseline
```

Verified output (`0` failures):
```text
[VERIFY BASELINE PASS] 3 vs 13: AQC=21889 BQC=35985 cmp=575848 gt=6805 dist=7.184362093558004
[VERIFY BASELINE PASS] 1 vs 03: AQC=20020 BQC=37041 cmp=521806 gt=3228 dist=15.351815550948366
[VERIFY BASELINE PASS] 27 vs 01: AQC=21099 BQC=36910 cmp=611822 gt=20841 dist=1.620043582067791
```

#### 3.4.2 Benchmark Query Subsets

- **24-query stratified cohort (`-queries` in Phases 2A & 2C-confirm):**
  `1,2,3,6,9,10,14,16,23,25,13,18,26,34,36_,64,66,71,27,41_,52,69,78,83`
  Ambiguous/shifted subset (`-ambig`): `13,18,26,34,36_,64,66,71` (`8` queries).
- **10-query screening subset (`-queries` in Phases 2B & 2C-screen):**
  `1,2,3,9,14,18,25,27,36_,71`
  Ambiguous/shifted subset (`-ambig`): `18,36_,71` (`3` queries).

#### 3.4.3 Complete Swept & Fixed Parameter Map

- **Fixed across all sweep runs (`defaultFixedRange` in `sweep_params.go`):**
  `-R 0,100000`, `-W 1,1000000`, `-w 10000`, `-L 109`, `-U 2000`, `-q 0` (and `mTic = 0`).
- **Swept across all `11` free parameters:**

| Phase | Queries × Libs | Prep Variants (`prep_*.json`) | `-r` Grid (s) | `-p` Grid (Da) | `-f` | `-c` Grid | `-d` | Configs / Rows | Wall Time / Peak RAM |
|---|---|---|---|---|---|---|---|---|---|
| **2A Matching** | `24 × 33` | `baseline` (`1`) | `30,60,120,180,300,600,100000` | `0.01,0.02,0.05,0.1,0.5,1.05,2.05` | `0,1` | `0.5,0.6,0.7,0.8,0.85,0.9` | `0,1,2` | `1,764` | `1539.9s` (`1537.4s` internal) / `20.4 GB` |
| **2B Preprocessing** | `10 × 33` | `23` (`b, s, n, m, I, N, gui_default, baseline`) | `60,120,180,300` | `0.02,0.05,0.1,0.5,1.05` | `0` | `0.4,0.5,0.6,0.7,0.75,0.8,0.85` | `2` | `3,220` (`23 × 140`) | `1948.19s` (`1944.4s` internal) / `23.87 GB` |
| **2C-screen** | `10 × 33` | `8` factorial refinements (`m100k–300k`, `s04/s06`, `I40`, `b005/b05`) | `60,120,180,300` | `0.02,0.05,0.1,0.5,1.05` | `0` | `0.5,0.6,0.7,0.75,0.8,0.85` | `2` | `960` (`8 × 120`) | `805.46s` (`801.9s` internal) / `23.83 GB` |
| **2C-confirm** | `24 × 33` | `5` finalists (`m100k_b05_I40`, `m100k_I40`, `m100k_s06`, `m100k_b005_I40`, `gui_default`) | `60,120,180,300` | `0.02,0.05,0.1,0.5,1.05` | `0` | `0.5,0.6,0.7,0.75,0.8,0.85` | `2` | `600` (`5 × 120`) | `1150.63s` (`1146.9s` internal) / `24.96 GB` |

#### 3.4.4 Verbatim Preprocessing JSON Configs (`L:\promec\Animesh\miriam_pipeline\`)

**`prep_2a.json`:**
```json
[
  {"id": "baseline", "b": 0.2, "s": 0.5, "n": 0, "m": 0, "mTic": 0, "I": 20, "N": -1, "twoPass": false}
]
```

**`prep_2b.json`:**
```json
[
  {"id": "baseline",    "b": 0.2,  "s": 0.5,  "n": 0,     "m": 0,      "mTic": 0, "I": 20, "N": -1,    "twoPass": false},
  {"id": "b_0.02",      "b": 0.02, "s": 0.5,  "n": 0,     "m": 0,      "mTic": 0, "I": 20, "N": -1,    "twoPass": false},
  {"id": "b_0.05",      "b": 0.05, "s": 0.5,  "n": 0,     "m": 0,      "mTic": 0, "I": 20, "N": -1,    "twoPass": false},
  {"id": "b_0.1",       "b": 0.1,  "s": 0.5,  "n": 0,     "m": 0,      "mTic": 0, "I": 20, "N": -1,    "twoPass": false},
  {"id": "b_0.5",       "b": 0.5,  "s": 0.5,  "n": 0,     "m": 0,      "mTic": 0, "I": 20, "N": -1,    "twoPass": false},
  {"id": "s_0.0",       "b": 0.2,  "s": 0.0,  "n": 0,     "m": 0,      "mTic": 0, "I": 20, "N": -1,    "twoPass": false},
  {"id": "s_0.25",      "b": 0.2,  "s": 0.25, "n": 0,     "m": 0,      "mTic": 0, "I": 20, "N": -1,    "twoPass": false},
  {"id": "s_0.75",      "b": 0.2,  "s": 0.75, "n": 0,     "m": 0,      "mTic": 0, "I": 20, "N": -1,    "twoPass": false},
  {"id": "s_1.0",       "b": 0.2,  "s": 1.0,  "n": 0,     "m": 0,      "mTic": 0, "I": 20, "N": -1,    "twoPass": false},
  {"id": "n_10",        "b": 0.2,  "s": 0.5,  "n": 10,    "m": 0,      "mTic": 0, "I": 20, "N": -1,    "twoPass": false},
  {"id": "n_1000",      "b": 0.2,  "s": 0.5,  "n": 1000,  "m": 0,      "mTic": 0, "I": 20, "N": -1,    "twoPass": false},
  {"id": "n_5000",      "b": 0.2,  "s": 0.5,  "n": 5000,  "m": 0,      "mTic": 0, "I": 20, "N": -1,    "twoPass": false},
  {"id": "n_20000",     "b": 0.2,  "s": 0.5,  "n": 20000, "m": 0,      "mTic": 0, "I": 20, "N": -1,    "twoPass": false},
  {"id": "m_10000",     "b": 0.2,  "s": 0.5,  "n": 0,     "m": 10000,  "mTic": 0, "I": 20, "N": -1,    "twoPass": false},
  {"id": "m_50000",     "b": 0.2,  "s": 0.5,  "n": 0,     "m": 50000,  "mTic": 0, "I": 20, "N": -1,    "twoPass": false},
  {"id": "m_100000",    "b": 0.2,  "s": 0.5,  "n": 0,     "m": 100000, "mTic": 0, "I": 20, "N": -1,    "twoPass": false},
  {"id": "I_5",         "b": 0.2,  "s": 0.5,  "n": 0,     "m": 0,      "mTic": 0, "I": 5,  "N": -1,    "twoPass": false},
  {"id": "I_10",        "b": 0.2,  "s": 0.5,  "n": 0,     "m": 0,      "mTic": 0, "I": 10, "N": -1,    "twoPass": false},
  {"id": "I_40",        "b": 0.2,  "s": 0.5,  "n": 0,     "m": 0,      "mTic": 0, "I": 40, "N": -1,    "twoPass": false},
  {"id": "N_2000",      "b": 0.2,  "s": 0.5,  "n": 0,     "m": 0,      "mTic": 0, "I": 20, "N": 2000,  "twoPass": true},
  {"id": "N_5000",      "b": 0.2,  "s": 0.5,  "n": 0,     "m": 0,      "mTic": 0, "I": 20, "N": 5000,  "twoPass": true},
  {"id": "N_10000",     "b": 0.2,  "s": 0.5,  "n": 0,     "m": 0,      "mTic": 0, "I": 20, "N": 10000, "twoPass": true},
  {"id": "gui_default", "b": 0.2,  "s": 1.0,  "n": 10,    "m": 10000,  "mTic": 0, "I": 20, "N": -1,    "twoPass": false}
]
```

**`prep_2c_screen.json`:**
```json
[
  {"id": "m200k",          "b": 0.2,  "s": 0.5, "n": 0, "m": 200000, "mTic": 0, "I": 20, "N": -1, "twoPass": false},
  {"id": "m300k",          "b": 0.2,  "s": 0.5, "n": 0, "m": 300000, "mTic": 0, "I": 20, "N": -1, "twoPass": false},
  {"id": "m100k_s04",      "b": 0.2,  "s": 0.4, "n": 0, "m": 100000, "mTic": 0, "I": 20, "N": -1, "twoPass": false},
  {"id": "m100k_s06",      "b": 0.2,  "s": 0.6, "n": 0, "m": 100000, "mTic": 0, "I": 20, "N": -1, "twoPass": false},
  {"id": "m100k_I40",      "b": 0.2,  "s": 0.5, "n": 0, "m": 100000, "mTic": 0, "I": 40, "N": -1, "twoPass": false},
  {"id": "m200k_I40",      "b": 0.2,  "s": 0.5, "n": 0, "m": 200000, "mTic": 0, "I": 40, "N": -1, "twoPass": false},
  {"id": "m100k_b005_I40", "b": 0.05, "s": 0.5, "n": 0, "m": 100000, "mTic": 0, "I": 40, "N": -1, "twoPass": false},
  {"id": "m100k_b05_I40",  "b": 0.5,  "s": 0.5, "n": 0, "m": 100000, "mTic": 0, "I": 40, "N": -1, "twoPass": false}
]
```

**`prep_2c_confirm.json`:**
```json
[
  {"id": "m100k_b05_I40",  "b": 0.5,  "s": 0.5, "n": 0, "m": 100000, "mTic": 0, "I": 40, "N": -1, "twoPass": false},
  {"id": "m100k_I40",      "b": 0.2,  "s": 0.5, "n": 0, "m": 100000, "mTic": 0, "I": 40, "N": -1, "twoPass": false},
  {"id": "m100k_s06",      "b": 0.2,  "s": 0.6, "n": 0, "m": 100000, "mTic": 0, "I": 20, "N": -1, "twoPass": false},
  {"id": "m100k_b005_I40", "b": 0.05, "s": 0.5, "n": 0, "m": 100000, "mTic": 0, "I": 40, "N": -1, "twoPass": false},
  {"id": "gui_default",    "b": 0.2,  "s": 1.0, "n": 10,"m": 10000,  "mTic": 0, "I": 20, "N": -1, "twoPass": false}
]
```

#### 3.4.5 Exact Sweep & Leaderboard Commands

```powershell
$exe = "L:\promec\Animesh\miriam_pipeline\sweep_params.exe"

# Phase 2A (24 x 33, 1,764 configs)
& $exe -prep-json "L:\promec\Animesh\miriam_pipeline\prep_2a.json" `
    -out "L:\promec\Animesh\Miriam\compareMS2_sweep\stage1_matching_sweep.tsv" `
    -workers 20 -load-workers 6 `
    -r-vals "30,60,120,180,300,600,100000" `
    -p-vals "0.01,0.02,0.05,0.1,0.5,1.05,2.05" `
    -f-vals "0,1" -c-vals "0.5,0.6,0.7,0.8,0.85,0.9" -d-vals "0,1,2"

# Phase 2B (10 x 33, 23 prep variants x 140 matching grid = 3,220 rows)
& $exe -prep-json "L:\promec\Animesh\miriam_pipeline\prep_2b.json" `
    -out "L:\promec\Animesh\Miriam\compareMS2_sweep\stage1_preprocessing_sweep.tsv" `
    -queries "1,2,3,9,14,18,25,27,36_,71" -ambig "18,36_,71" `
    -workers 20 -load-workers 6 `
    -r-vals "60,120,180,300" -p-vals "0.02,0.05,0.1,0.5,1.05" -f-vals "0" -c-vals "0.4,0.5,0.6,0.7,0.75,0.8,0.85" -d-vals "2"

# Phase 2C-screen (10 x 33, 8 factorial configs x 120 matching grid = 960 rows)
& $exe -prep-json "L:\promec\Animesh\miriam_pipeline\prep_2c_screen.json" `
    -out "L:\promec\Animesh\Miriam\compareMS2_sweep\stage1_refinement_screen10.tsv" `
    -queries "1,2,3,9,14,18,25,27,36_,71" -ambig "18,36_,71" `
    -workers 20 -load-workers 6 `
    -r-vals "60,120,180,300" -p-vals "0.02,0.05,0.1,0.5,1.05" -f-vals "0" -c-vals "0.5,0.6,0.7,0.75,0.8,0.85" -d-vals "2"

# Phase 2C-confirm (24 x 33, 5 finalists x 120 matching grid = 600 rows)
& $exe -prep-json "L:\promec\Animesh\miriam_pipeline\prep_2c_confirm.json" `
    -out "L:\promec\Animesh\Miriam\compareMS2_sweep\stage1_refinement_sweep.tsv" `
    -queries "1,2,3,6,9,10,14,16,23,25,13,18,26,34,36_,64,66,71,27,41_,52,69,78,83" `
    -ambig "13,18,26,34,36_,64,66,71" `
    -workers 20 -load-workers 6 `
    -r-vals "60,120,180,300" -p-vals "0.02,0.05,0.1,0.5,1.05" -f-vals "0" -c-vals "0.5,0.6,0.7,0.75,0.8,0.85" -d-vals "2"
```

**Combined Leaderboard Generation (filtering Phase 2A to `f=0, d=2` and ranking jointly with Phase 2C-confirm):**

```powershell
@'
import csv
with open(r"L:\promec\Animesh\Miriam\compareMS2_sweep\stage1_matching_sweep.tsv", encoding="utf-8") as fi, \
     open(r"L:\promec\Animesh\miriam_pipeline\stage1_matching_f0d2.tsv", "w", encoding="utf-8", newline="") as fo:
    r = csv.DictReader(fi, delimiter="\t")
    w = csv.DictWriter(fo, fieldnames=r.fieldnames, delimiter="\t")
    w.writeheader()
    for row in r:
        if row["f"] == "0" and row["d"] == "2":
            w.writerow(row)
'@ | python -

python "L:\promec\Animesh\miriam_pipeline\analyze_sweep.py" `
    "L:\promec\Animesh\miriam_pipeline\stage1_matching_f0d2.tsv" `
    "L:\promec\Animesh\Miriam\compareMS2_sweep\stage1_refinement_sweep.tsv" `
    --out-leaderboard "L:\promec\Animesh\Miriam\compareMS2_sweep\sweep_leaderboard.tsv"
```

#### 3.4.6 Ranking Filter & Composite Scoring Formula (`analyze_sweep.py` + `sweep_params.go`)

- **Validity filter (all must hold):**
  `gt_q2_ok == 1` (`05_Pollachius_virens` top-1 for Q2), `gt_q3_ok == 1` (`13_Pollachius_pollachius` top-1 for Q3), `n_zero_match == 0`, `median_top1_matched >= 100`, `min_top1_matched >= 50`, `median_top1_sim >= 0.05`.
- **Similarity & enrichment definitions per query (`sweep_params.go`):**
  `sim = round(1 / (1 + dist), 4)`; `ratio12 = top1_sim / max(top2_sim, 1e-9)`; `over_bg = top1_sim / max(median(all 33 sims), 1e-9)`; Haldane-Anscombe odds ratio `OR_HA = ((a+0.5)(d+0.5))/((b+0.5)(c+0.5))` when any 2×2 cell is `0`, else `(a*d)/(b*c)`; `ambig_n_rescued` counts ambiguous queries with `ratio12 >= 1.15` and `top1.matched > 0`; `n_clear_125` / `n_clear_150` count queries with `ratio12 >= 1.25` / `>= 1.50` and `top1.sim >= 0.05`.
- **Composite score (`analyze_sweep.py`):**

```text
composite_score =
    ln(max(median_sim_ratio_1_2, 1.0))
  + 1.2  * ln(max(ambig_median_ratio, 1.0))
  + 0.25 * ln(max(median_sim_over_bg, 1.0))
  + 0.35 * ln(max(median_or_ha, 1.0))
  + 0.015 * n_clear_150
  + 0.020 * ambig_n_rescued
  + 0.05  * gt_q1_ok
  + 0.08  * min(1.0, log10(max(median_top1_matched, 1)) / 3.5)
```

---

### 3.5 Step 5 — Verify & Execute Winning Configuration (`m100k_s06`) on Full `98 × 33` Cohort

**1. Rebuild `compare_batch.exe` (with `MzEntry` precursor-m/z binary search + inline RT) and verify baseline parity:**

```powershell
$goExe = "$env:LOCALAPPDATA\Programs\go-sdk\go\bin\go.exe"
$env:CGO_ENABLED = "0"
$cb = "L:\promec\Animesh\miriam_pipeline\compare_batch.exe"
& $goExe build -o $cb "L:\promec\Animesh\miriam_pipeline\compare_batch.go"

$tmpJson = "L:\promec\Animesh\miriam_pipeline\verify_mzorder_3_vs_13.json"
& $cb -verify-pair "L:\promec\Animesh\Miriam\raw_mgf\3.mgf,L:\promec\Animesh\Miriam\library_mgf\13.mgf,$tmpJson" -m "0,0" -s 0.5 -n 0
python "L:\promec\Animesh\miriam_pipeline\verify_json_exact.py" "mzorder_3_vs_13::L:\promec\Animesh\Miriam\compareMS2_results\json\3__vs__13.json::$tmpJson"
```

**2. Pre-batch exact check against `compareMS2.exe` (`3 vs 13`, `36_ vs 01`, `36_ vs 11`), full `98 × 33` run, summarization & comparison:**

```powershell
$exe = "L:\promec\Animesh\compareMS2-cmd\compareMS2.exe"
$cb = "L:\promec\Animesh\miriam_pipeline\compare_batch.exe"
$spotDir = "L:\promec\Animesh\miriam_pipeline\spot_check_best"
New-Item -ItemType Directory -Force -Path $spotDir | Out-Null

$winArgs = @("-p","0.02","-r","180","-R","0,100000","-W","1,1000000","-w","10000","-c","0.85","-f","0","-s","0.6","-n","0","-m","100000,0","-q","0","-d","2","-I","20","-L","109","-U","2000","-b","0.2","-N","-1")

# Pre-batch 3-pair spot check
$specs = @()
foreach ($pr in @(@("3","13"), @("36_","01"), @("36_","11"))) {
    $q = $pr[0]; $l = $pr[1]
    $qMgf = "L:\promec\Animesh\Miriam\raw_mgf\$q.mgf"
    $lMgf = "L:\promec\Animesh\Miriam\library_mgf\$l.mgf"
    $refJson = "$spotDir\exe_${q}__vs__${l}.json"
    $cbJson  = "$spotDir\cb_${q}__vs__${l}.json"
    & $exe -A $qMgf -B $lMgf @winArgs -o NUL -J $refJson | Out-Null
    & $cb -verify-pair "$qMgf,$lMgf,$cbJson" @winArgs
    $specs += "win_pre_${q}_vs_${l}::$refJson::$cbJson"
}
python "L:\promec\Animesh\miriam_pipeline\verify_json_exact.py" @specs

# Full 98 x 33 batch (443.3s internal / 444.96s wall, 6.77 GB peak WS)
$jsonOutBest = "L:\promec\Animesh\miriam_pipeline\json_out_best"
& $cb -lib-dir "L:\promec\Animesh\Miriam\library_mgf" -query-dir "L:\promec\Animesh\Miriam\raw_mgf" -out-dir $jsonOutBest -workers 20 -load-workers 6 @winArgs

New-Item -ItemType Directory -Force -Path "L:\promec\Animesh\Miriam\compareMS2_results_best\json" | Out-Null
robocopy $jsonOutBest "L:\promec\Animesh\Miriam\compareMS2_results_best\json" "*.json" /MT:16 /NJH /NJS /NFL /NDL /NP

node "L:\promec\Animesh\miriam_pipeline\summarize_enrichment.js" `
    --json-dir "L:\promec\Animesh\miriam_pipeline\json_out_best" `
    --sample2species "L:\promec\Animesh\Miriam\library_mgf\sample2species.tsv" `
    --query-manifest "L:\promec\Animesh\Miriam\raw_mgf\query_manifest.tsv" `
    --out-dir "L:\promec\Animesh\Miriam\compareMS2_results_best"

python "L:\promec\Animesh\miriam_pipeline\compare_baseline_vs_best.py" `
    --baseline-dir "L:\promec\Animesh\Miriam\compareMS2_results" `
    --best-dir "L:\promec\Animesh\Miriam\compareMS2_results_best" `
    --out-tsv "L:\promec\Animesh\Miriam\compareMS2_results_best\baseline_vs_best_comparison.tsv"

# Post-run spot check directly on written batch JSONs (1 vs 03, 27 vs 01)
$postSpecs = @()
foreach ($pr in @(@("1","03"), @("27","01"))) {
    $q = $pr[0]; $l = $pr[1]
    $qMgf = "L:\promec\Animesh\Miriam\raw_mgf\$q.mgf"
    $lMgf = "L:\promec\Animesh\Miriam\library_mgf\$l.mgf"
    $refJson = "$spotDir\post_exe_${q}__vs__${l}.json"
    $batchJson = "L:\promec\Animesh\Miriam\compareMS2_results_best\json\${q}__vs__${l}.json"
    & $exe -A $qMgf -B $lMgf @winArgs -o NUL -J $refJson | Out-Null
    $postSpecs += "win_post_${q}_vs_${l}::$refJson::$batchJson"
}
python "L:\promec\Animesh\miriam_pipeline\verify_json_exact.py" @postSpecs
```

**3. Standalone `compareMS2.exe` single-pair invocation example (without custom wrapper):**

```powershell
L:\promec\Animesh\compareMS2-cmd\compareMS2.exe `
    -A "L:\promec\Animesh\Miriam\raw_mgf\36_.mgf" `
    -B "L:\promec\Animesh\Miriam\library_mgf\01.mgf" `
    -p 0.02 -r 180 -R 0,100000 -W 1,1000000 -w 10000 -c 0.85 -f 0 -s 0.6 -n 0 -m 100000,0 -q 0 -d 2 -I 20 -L 109 -U 2000 -b 0.2 -N -1 `
    -o NUL -J "36___vs__01.json"
```

---

## 4. Winning Parameter Set, GUI Mapping & Leaderboard Finalists

### 4.1 Parameter Mapping (Baseline CLI vs GUI Default vs Winning `m100k_s06`)

| Parameter | Flag | Baseline CLI Default | GUI Default (`compareMS2`) | Winning Set (`m100k_s06`) | GUI Input Equivalent |
|---|---|---|---|---|---|
| Precursor m/z diff | `-p` | `2.05` Da | `1.05` Da | **`0.02` Da** | `max_mz_difference_p`: `0.02` |
| Max RT diff | `-r` | `60` s | `60` s | **`180` s** | `max_rt_difference_r`: `180` |
| RT range | `-R` | `0,100000` | `0,100000` | **`0,100000`** | `rt_range_R`: `0,100000` |
| Scan range | `-W` | `1,1000000` | `1,1000000` | **`1,1000000`** | `scan_range_W`: `1,1000000` |
| Max scan diff | `-w` | `10000` | `10000` | **`10000`** | `max_scan_diff_w`: `10000` |
| Cosine cutoff | `-c` | `0.8` | `0.8` | **`0.85`** | `cutoff_c`: `0.85` |
| Intensity scaling | `-s` | `0.5` | `1` | **`0.6`** | `scaling_s`: `0.6` |
| Noise threshold | `-n` | `0` | `10` | **`0`** | `noise_n`: `0` |
| Min intensity | `-m` | `0,0` | `10000,0` | **`100000,0`** | `min_intensity_m`: `100000,0` |
| QC flag | `-q` | `0` | `0` | **`0`** | `qc_q`: `0` |
| Spectrum metric | `-f` | `0` (dot product) | `0` | **`0`** | `spectrum_metric_f`: `0 (dot product)` |
| Set metric | `-d` | `2` (`1/sim - 1`) | `2` | **`2`** | `set_metric_d`: `2 (inverse similarity - 1)` |
| Min peaks | `-I` | `20` | `20` | **`20`** | `min_peaks_I`: `20` |
| m/z range | `-L / -U` | `109 / 2000` | `109 / 2000` | **`109 / 2000`** (`9455` bins) | `mz_range_LU`: `109,2000` |
| m/z bin size | `-b` | `0.2` | `0.2` | **`0.2`** | `bin_size_b`: `0.2` |
| Top-N spectra | `-N` | `-1` | `-1` | **`-1`** | `topN_N`: `-1` |

### 4.2 Observed 24-Query Benchmark Leaderboard Comparison (`sweep_leaderboard.tsv` + References)

| Rank / Label | GUI? | Config (`prep_id` \| `b, s, n, m, I, N` \| `r, p, f, c, d`) | Score | MedM (MinM) | Sim1 | Rat12 | AmbRat (AmbR) | OvBG | Fold | OR_HA | q36_ Top1 (Rat) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| **#1 Overall & GUI** | `1` | `m100k_s06` \| `0.2, 0.6, 0, 100000, 20, -1` \| `180, 0.02, 0, 0.85, 2` | **`1.3638`** | `7396` (`163`) | `0.1409` | `1.2264` | `1.1859` (`4`) | `2.955` | `2.4748` | `2.8715` | `01_Gadus_morhua` (`1.0712`) |
| **#2 Overall & GUI** | `1` | `m100k_s06` \| `0.2, 0.6, 0, 100000, 20, -1` \| `120, 0.02, 0, 0.85, 2` | `1.3607` | `6630` (`125`) | `0.1310` | `1.2234` | `1.1600` (`4`) | `3.0446` | `2.5279` | `2.8998` | — |
| **#3 Overall** | `0` | `m100k_I40` \| `0.2, 0.5, 0, 100000, 40, -1` \| `120, 0.02, 0, 0.8, 2` | `1.3522` | `7356` (`123`) | `0.1444` | `1.2235` | `1.1499` (`4`) | `3.1459` | `2.5588` | `2.9729` | — |
| **#5 Overall** | `0` | `m100k_b05_I40` \| `0.5, 0.5, 0, 100000, 40, -1` \| `120, 0.02, 0, 0.8, 2` | `1.3388` | `7934` (—) | `0.1532` | `1.2227` | — | `3.1032` | — | `2.9876` | — |
| **#10 Overall** | `0` | `m100k_b005_I40` \| `0.05, 0.5, 0, 100000, 40, -1` \| `120, 0.05, 0, 0.8, 2` | `1.3224` | `6252` (—) | `0.1220` | — | — | `3.1221` | `2.6002` | `2.9784` | — |
| **Baseline CLI** | `1` | `baseline` \| `0.2, 0.5, 0, 0, 20, -1` \| `60, 2.05, 0, 0.8, 2` | `1.156` | `6946` (—) | `0.1304` | `1.161` | `1.071` (`2`) | `3.05` | `2.52` | `2.88` | `11_Melanogrammus_aeglefinus` (`1.004`) |
| **Best `gui_default`** | `1` | `gui_default` \| `0.2, 1.0, 10, 10000, 20, -1` \| `120, 0.02, 0, 0.85, 2` | `1.116` | — | — | `1.132` | `1.090` | `2.81` | `2.34` | `2.76` | — |
| **Exact GUI Default** | `1` | `gui_default` \| `0.2, 1.0, 10, 10000, 20, -1` \| `60, 1.05, 0, 0.8, 2` | — | `10608` (`2556`) | `0.1966` | `1.1240` | `1.0917` (`2`) | `2.5001` | `2.1258` | `2.5716` | — |

Additional observed ambiguous query calls for winning `m100k_s06` (`r=180`): `q18 = 60_Eutrigla_gurnardus` (`1.015`), `q64 = 11_Melanogrammus_aeglefinus` (`1.0204`), `q66 = 11_Melanogrammus_aeglefinus` (`1.25`), `q71 = 11_Melanogrammus_aeglefinus` (`1.3182`), `nZero = 0`, `Clr25 = 10`, `Clr50 = 7`, `Mgn12 = 0.0196`, `AmbMgn = 0.0066`. Best baseline-prep row in Phase 2A (`r=120, p=2.05, f=0, c=0.7, d=2`) scored `1.2843` (`MedMatch=21554, Sim1=0.4060, Mgn12=0.0475, Rat12=1.1808, AmbRat=1.1112, OvBG=2.8995, Fold=2.3733, OR_HA=3.4207, AmbR=3`).

---

## 5. Single-Parameter Sensitivity Tables (Observed Sweep Slices)

### 5.1 Phase 2A — Max RT Difference `-r` (`24 × 33`, fixed `p=2.05, c=0.8, f=0, d=2`)

| `-r` (s) | Sim1 | Rat12 | AmbRat | AmbR | OvBG | OR_HA | Clr25 | `q36_` Top1 (Ratio) |
|---|---|---|---|---|---|---|---|---|
| `30` | `0.0789` | `1.202` | `1.092` | `3` | `3.09` | `2.79` | `10` | `11_Melanogrammus_aeglefinus` (`1.008`) |
| `60` | `0.1304` | `1.161` | `1.071` | `2` | `3.05` | `2.88` | `11` | `11_Melanogrammus_aeglefinus` (`1.004`) |
| `120` | `0.2529` | `1.176` | `1.089` | `2` | `3.12` | `3.14` | `11` | **`01_Gadus_morhua`** (`1.015`) |
| **`180`** | `0.2747` | `1.177` | `1.089` | `2` | `3.07` | `3.14` | `10` | **`01_Gadus_morhua`** (`1.050`) |
| `300` | `0.2839` | `1.170` | `1.095` | `2` | `3.05` | `3.12` | `10` | `01_Gadus_morhua` (`1.050`) |
| `600` | `0.2929` | `1.165` | `1.090` | `2` | `3.03` | `3.11` | `10` | `01_Gadus_morhua` (`1.054`) |
| `100000` | `0.2956` | `1.163` | `1.080` | `2` | `3.01` | `3.09` | `10` | `01_Gadus_morhua` (`1.053`) |

### 5.2 Phase 2A — Precursor m/z Tolerance `-p` (`24 × 33`, fixed `r=180, c=0.8, f=0, d=2`)

| `-p` (Da) | Sim1 | MedM | Rat12 | AmbRat | AmbR | OvBG | OR_HA | `q36_` Top1 (Ratio) |
|---|---|---|---|---|---|---|---|---|
| `0.01` | `0.1759` | `8926` | `1.1825` | `1.0672` | `2` | `3.1662` | `3.1021` | `01_Gadus_morhua` (`1.0692`) |
| **`0.02`** | `0.1796` | `9123` | `1.1794` | `1.0682` | `2` | `3.1482` | `3.1102` | `01_Gadus_morhua` (`1.0706`) |
| `0.05` | `0.1858` | `9442` | `1.1824` | `1.0660` | `2` | `3.1185` | `3.1115` | `01_Gadus_morhua` (`1.0713`) |
| `0.1` | `0.1893` | `9619` | `1.1839` | `1.0668` | `2` | `3.1064` | `3.1100` | `01_Gadus_morhua` (`1.0707`) |
| `0.5` | `0.2446` | `12692` | `1.1815` | `1.0893` | `2` | `3.0589` | `3.0974` | `01_Gadus_morhua` (`1.0574`) |
| `1.05` | `0.2742` | `14252` | `1.1767` | `1.0883` | `2` | `3.0746` | `3.1499` | `01_Gadus_morhua` (`1.0508`) |
| `2.05` | `0.2747` | `14288` | `1.1767` | `1.0887` | `2` | `3.0719` | `3.1446` | `01_Gadus_morhua` (`1.0503`) |

### 5.3 Phase 2A — Cosine Cutoff `-c`, Spectrum Metric `-f`, Set Metric `-d` (`24 × 33`)

- **Cutoff `-c` slice (`r=180, p=0.02, f=0, d=2`):**

| `-c` | Sim1 | MedM | MinM | Rat12 | AmbRat | OvBG | OR_HA | Clr25 |
|---|---|---|---|---|---|---|---|---|
| `0.5` | `0.4014` | `20920` | `4838` | `1.1425` | `1.0989` | `2.3785` | `2.7856` | `10` |
| `0.6` | `0.3416` | `17676` | `3717` | `1.1377` | `1.0952` | `2.6797` | `2.9645` | `10` |
| `0.7` | `0.2735` | `13924` | `2493` | `1.1561` | `1.0991` | `3.0008` | `3.1376` | `10` |
| `0.8` | `0.1796` | `9123` | `1225` | `1.1794` | `1.0682` | `3.1482` | `3.1102` | `10` |
| **`0.85`** | `0.1249` | `6348` | `672` | `1.1838` | `1.0673` | **`3.1911`** | `3.0179` | `9` |
| `0.9` | `0.0643` | `3342` | `264` | `1.1861` | `1.0661` | `3.0578` | `2.8421` | `9` |

- **Spectrum Metric `-f`:** `f=1` (spectral angle) is strictly monotone with cosine dot product (`f=0`): e.g., `r=60, p=1.05, f=1, c=0.5` (`MedMatch=11242, Sim1=0.2117`) closely matches `f=0, c=0.7` (`MedMatch=11589, Sim1=0.2177`).
- **Set Metric `-d`:** `d=0` compresses similarity (`Sim1=0.0003, Clr25=0`); `d=1` reaches best `Score=1.163` (`Sim1=0.1383, Rat12=1.163`); **`d=2`** dominates (`best Phase 2A Score=1.2843`).

### 5.4 Phase 2B — All 23 Preprocessing Ablations (`10 × 33`, slice at `r=120, p=1.05, c=0.7, f=0, d=2`)

| `prep_id` | Valid `/140` | `b` | `s` | `I` | `m` | `n` | `N` | GT (`Q2,Q3,Q1`) | Sim1 | MedM | Rat12 | AmbRat | OvBG | OR_HA |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `baseline` | `79` | `0.2` | `0.5` | `20` | `0` | `0` | `-1` | `111` | `0.3420` | `19325` | `1.1799` | `1.0394` | `2.7888` | `3.0352` |
| `gui_default` | `140` | `0.2` | `1` | `20` | `10000` | `10` | `-1` | `111` | `0.4002` | `22899` | `1.1215` | `1.0307` | `2.2374` | `2.5548` |
| `b_0.02` | `58` | `0.02` | `0.5` | `20` | `0` | `0` | `-1` | `101` | `0.2135` | `11994` | `1.0962` | `1.0333` | `2.8885` | `2.8531` |
| `b_0.05` | `88` | `0.05` | `0.5` | `20` | `0` | `0` | `-1` | `111` | `0.2828` | `15922` | `1.1473` | `1.0328` | `2.8617` | `2.9584` |
| `b_0.1` | `65` | `0.1` | `0.5` | `20` | `0` | `0` | `-1` | `101` | `0.3268` | `18612` | `1.1597` | `1.0351` | `2.8076` | `3.0127` |
| `b_0.5` | `56` | `0.5` | `0.5` | `20` | `0` | `0` | `-1` | `111` | `0.3768` | `21458` | `1.1722` | `1.0368` | `2.7325` | `3.0680` |
| `s_0.0` | `0` | `0.2` | `0` | `20` | `0` | `0` | `-1` | `101` | `0.0484` | `2648` | `1.2350` | `1.0392` | `3.3926` | `3.2567` |
| `s_0.25` | `0` | `0.2` | `0.25` | `20` | `0` | `0` | `-1` | `101` | `0.2059` | `11511` | `1.1887` | `1.0544` | `3.2306` | `3.1875` |
| `s_0.75` | `140` | `0.2` | `0.75` | `20` | `0` | `0` | `-1` | `111` | `0.3828` | `21902` | `1.1483` | `1.0297` | `2.4873` | `2.7980` |
| `s_1.0` | `140` | `0.2` | `1` | `20` | `0` | `0` | `-1` | `111` | `0.4003` | `22908` | `1.1332` | `1.0315` | `2.2372` | `2.5561` |
| `n_10` | `79` | `0.2` | `0.5` | `20` | `0` | `10` | `-1` | `111` | `0.3420` | `19325` | `1.1799` | `1.0394` | `2.7888` | `3.0352` |
| `n_1000` | `78` | `0.2` | `0.5` | `20` | `0` | `1000` | `-1` | `111` | `0.3422` | `19334` | `1.1702` | `1.0383` | `2.7865` | `3.0330` |
| `n_5000` | `58` | `0.2` | `0.5` | `20` | `0` | `5000` | `-1` | `101` | `0.3323` | `19103` | `1.1673` | `1.0321` | `2.7575` | `2.9624` |
| `n_20000` | `35` | `0.2` | `0.5` | `20` | `0` | `20000` | `-1` | `101` | `0.3110` | `17964` | `1.1284` | `1.0038` | `2.6952` | `2.8201` |
| `m_10000` | `79` | `0.2` | `0.5` | `20` | `10000` | `0` | `-1` | `111` | `0.3418` | `19318` | `1.1765` | `1.0391` | `2.7877` | `3.0350` |
| `m_50000` | `73` | `0.2` | `0.5` | `20` | `50000` | `0` | `-1` | `111` | `0.3400` | `19234` | `1.1487` | `1.0384` | `2.7845` | `3.0261` |
| `m_100000` | `29` | `0.2` | `0.5` | `20` | `100000` | `0` | `-1` | `101` | `0.3343` | `19374` | `1.1550` | `1.0412` | `2.7761` | `3.0004` |
| `I_5` | `78` | `0.2` | `0.5` | `5` | `0` | `0` | `-1` | `111` | `0.3421` | `19332` | `1.1797` | `1.0393` | `2.7851` | `3.0340` |
| `I_10` | `78` | `0.2` | `0.5` | `10` | `0` | `0` | `-1` | `111` | `0.3421` | `19332` | `1.1797` | `1.0393` | `2.7851` | `3.0341` |
| `I_40` | `79` | `0.2` | `0.5` | `40` | `0` | `0` | `-1` | `111` | `0.3408` | `19260` | `1.1888` | `1.0388` | `2.7994` | `3.0458` |
| `N_2000` | `140` | `0.2` | `0.5` | `20` | `0` | `0` | `2000` | `111` | `0.4847` | `1938` | `1.1417` | `1.0280` | `2.0510` | `2.8526` |
| `N_5000` | `140` | `0.2` | `0.5` | `20` | `0` | `0` | `5000` | `111` | `0.4644` | `4644` | `1.1367` | `1.0428` | `2.3864` | `3.0441` |
| `N_10000` | `140` | `0.2` | `0.5` | `20` | `0` | `0` | `10000` | `111` | `0.4652` | `9305` | `1.1651` | `1.0127` | `2.7926` | `3.3579` |

---

## 6. Full `98 × 33` Cohort Comparison, Verification & Deliverable Manifest

### 6.1 Cohort Summary & Ground Truth (`baseline_vs_best_comparison.tsv`)

| Cohort Metric (`n = 98`) | Baseline CLI (`compareMS2_results`) | Winning Set `m100k_s06` (`compareMS2_results_best`) |
|---|---|---|
| Queries with `BH FDR < 0.05` | `98 / 98` | `98 / 98` |
| Queries clearly resolved `>= 1.25x` (`sim >= 0.05`) | `31` | **`37`** (`+6`) |
| Queries clearly resolved `>= 1.50x` (`sim >= 0.05`) | `14` | **`15`** (`+1`) |
| Median Top-1 matched spectra (`min`) | `8132` | `5364` (`min = 163`, query `71`; `0` zero-match queries) |
| Median Top-1 similarity | `0.1653` | `0.1096` |
| Median Top1-Top2 margin / ratio | `0.0234` / `1.173` | `0.0141` / `1.171` |
| Median similarity over background | `2.87` | `2.79` |
| Median Fold Enrichment / Odds Ratio (HA) | `2.39` / `2.71` | `2.26` / `2.52` |

- **Ground truth queries (`proteinGroups.txt`):**
  - Query `1` -> `03_Merluccius_merluccius` (`ratio 1.6364 -> 1.8143`, `sim 0.0612 -> 0.0762`, `OR_HA 2.8965 -> 3.0385`).
  - Query `2` -> `05_Pollachius_virens` (`ratio 1.1826 -> 1.2027`, `sim 0.1198 -> 0.1228`, `OR_HA 2.7346 -> 2.5711`).
  - Query `3` -> `13_Pollachius_pollachius` (`ratio 1.0356 -> 1.0062`, `sim 0.1222 -> 0.1144`, `OR_HA 2.4437 -> 2.3117`, `top2 = 05_Pollachius_virens` at `0.1137`).

### 6.2 Changed Top-1 Species Calls (`6 / 98`) & 8 Ambiguous/Shifted Benchmark Queries

**Changed Top-1 species calls (`6 / 98`):**
- `6`: `19` (`sim=0.1180, rat=1.022, OR=2.32, FDR=0.00e+00`) -> **`17`** (`sim=0.1421, rat=1.007, OR=2.52, FDR=0.00e+00; top2=19`)
- `18`: `29_Trachurus_trachurus` (`sim=0.0730, rat=1.025, OR=1.37, FDR=1.74e-66`) -> **`60_Eutrigla_gurnardus`** (`sim=0.0405, rat=1.015, OR=1.27, FDR=9.31e-23; top2=29_Trachurus_trachurus`)
- `36_`: `11_Melanogrammus_aeglefinus` (`sim=0.0760, rat=1.004, OR=2.39, FDR=0.00e+00`) -> **`01_Gadus_morhua`** (`sim=0.1656, rat=1.071, OR=2.61, FDR=0.00e+00; top2=11_Melanogrammus_aeglefinus`)
- `37`: `11_Melanogrammus_aeglefinus` (`sim=0.1139, rat=1.022, OR=2.58, FDR=0.00e+00`) -> **`01_Gadus_morhua`** (`sim=0.1815, rat=1.031, OR=2.69, FDR=0.00e+00; top2=11_Melanogrammus_aeglefinus`)
- `63`: `11_Melanogrammus_aeglefinus` (`sim=0.1153, rat=1.026, OR=2.47, FDR=0.00e+00`) -> **`01_Gadus_morhua`** (`sim=0.0980, rat=1.018, OR=2.19, FDR=0.00e+00; top2=11_Melanogrammus_aeglefinus`)
- `65`: `11_Melanogrammus_aeglefinus` (`sim=0.0938, rat=1.054, OR=2.41, FDR=0.00e+00`) -> **`01_Gadus_morhua`** (`sim=0.0781, rat=1.000, OR=2.12, FDR=0.00e+00; top2=11_Melanogrammus_aeglefinus`)

**Ambiguous/shifted 8-query benchmark panel (`compare_baseline_vs_best.py`):**
- `13`: `BASE = 44_Ammodytes_marinus` (`sim=0.0776, rat=3.079, OR=5.27`) | `BEST = 44_Ammodytes_marinus` (`sim=0.0531, rat=2.950, OR=4.98, top2=35_Limanda_limanda`)
- `18`: `BASE = 29_Trachurus_trachurus` (`sim=0.0730, rat=1.025, OR=1.37`) | `BEST = 60_Eutrigla_gurnardus` (`sim=0.0405, rat=1.015, OR=1.27, top2=29_Trachurus_trachurus`)
- `26`: `BASE = 01_Gadus_morhua` (`sim=0.1315, rat=1.292, OR=3.10`) | `BEST = 01_Gadus_morhua` (`sim=0.2069, rat=1.368, OR=3.39, top2=58_Merlangius_merlangus`)
- `34`: `BASE = 01_Gadus_morhua` (`sim=0.1247, rat=1.052, OR=2.73`) | `BEST = 01_Gadus_morhua` (`sim=0.1889, rat=1.122, OR=2.93, top2=11_Melanogrammus_aeglefinus`)
- `36_`: `BASE = 11_Melanogrammus_aeglefinus` (`sim=0.0760, rat=1.004, OR=2.39`) | `BEST = 01_Gadus_morhua` (`sim=0.1656, rat=1.071, OR=2.61, top2=11_Melanogrammus_aeglefinus`)
- `64`: `BASE = 11_Melanogrammus_aeglefinus` (`sim=0.1133, rat=1.013, OR=2.49`) | `BEST = 11_Melanogrammus_aeglefinus` (`sim=0.0950, rat=1.020, OR=2.17, top2=01_Gadus_morhua`)
- `66`: `BASE = 11_Melanogrammus_aeglefinus` (`sim=0.0472, rat=1.090, OR=2.06`) | `BEST = 11_Melanogrammus_aeglefinus` (`sim=0.0105, rat=1.250, OR=2.03, top2=01_Gadus_morhua`)
- `71`: `BASE = 11_Melanogrammus_aeglefinus` (`sim=0.0428, rat=1.117, OR=2.05`) | `BEST = 11_Melanogrammus_aeglefinus` (`sim=0.0087, rat=1.318, OR=2.10, top2=05_Pollachius_virens`)

### 6.3 Top-1 Species Call Counts Across All `98` Queries

- **Baseline CLI:** `01_Gadus_morhua: 40`, `11_Melanogrammus_aeglefinus: 25`, `56_Argentina_silus: 10`, `29_Trachurus_trachurus: 2`, `03_Merluccius_merluccius: 1`, `05_Pollachius_virens: 1`, `13_Pollachius_pollachius: 1`, `15: 1`, `17: 1`, `19: 1`, `21_Micromesistius_poutassou: 1`, `23: 1`, `25_Clupea_harengus: 1`, `27_Scomber_scombrus: 1`, `31: 1`, `44_Ammodytes_marinus: 1`, `35_Limanda_limanda: 1`, `37: 1`, `40_Cyclopterus_lumpus: 1`, `42: 1`, `46: 1`, `48: 1`, `50: 1`, `52_Amblyraja_radiata: 1`, `54_Callionymus_lyra: 1`.
- **Winning Set (`m100k_s06`):** `01_Gadus_morhua: 44`, `11_Melanogrammus_aeglefinus: 21`, `56_Argentina_silus: 10`, `17: 2`, `03_Merluccius_merluccius: 1`, `05_Pollachius_virens: 1`, `13_Pollachius_pollachius: 1`, `15: 1`, `21_Micromesistius_poutassou: 1`, `23: 1`, `25_Clupea_harengus: 1`, `27_Scomber_scombrus: 1`, `29_Trachurus_trachurus: 1`, `31: 1`, `44_Ammodytes_marinus: 1`, `35_Limanda_limanda: 1`, `37: 1`, `40_Cyclopterus_lumpus: 1`, `42: 1`, `60_Eutrigla_gurnardus: 1`, `46: 1`, `48: 1`, `50: 1`, `52_Amblyraja_radiata: 1`, `54_Callionymus_lyra: 1`.

### 6.4 Exactness Verification Results (`verify_json_exact.py` vs `compareMS2.exe`)

- **Pre-batch (`compare_batch.exe -verify-pair` vs `compareMS2.exe`):**
  - `mzorder_3_vs_13` (baseline flags): `AQC=21889 BQC=35985 cmp=575848 gt=6805 dist=7.184362093558004 hist200=IDENTICAL` (`PASS`)
  - `win_pre_3_vs_13` (winning flags): `AQC=21889 BQC=35985 cmp=65494 gt=6252 dist=7.743837746212355 hist200=IDENTICAL` (`PASS`)
  - `win_pre_36__vs_01` (winning flags): `AQC=20545 BQC=36910 cmp=73608 gt=8805 dist=5.038661111342709 hist200=IDENTICAL` (`PASS`)
  - `win_pre_36__vs_11` (winning flags): `AQC=20545 BQC=36645 cmp=72050 gt=8180 dist=5.466732304177251 hist200=IDENTICAL` (`PASS`)
- **Post-run (`compareMS2.exe` vs written `L:\promec\Animesh\Miriam\compareMS2_results_best\json\*.json`):**
  - `win_post_1_vs_03`: `AQC=20020 BQC=37041 cmp=54856 gt=3968 dist=12.126393143270901 hist200=IDENTICAL` (`PASS`)
  - `win_post_27_vs_01`: `AQC=21099 BQC=36910 cmp=81598 gt=12927 dist=3.1652135504591836 hist200=IDENTICAL` (`PASS`)
- **Batch output checks:** `3,234` non-empty JSON files in `L:\promec\Animesh\Miriam\compareMS2_results_best\json\`, `98` 34-line TSVs in `per_query\`, `99`-line `all_queries_top_matches.tsv` (`16` columns), `99×34` similarity and FDR matrices, `443.3s` internal runtime (`444.96s` wall time, `6.77 GB` peak WS, empty stderr). Baseline `L:\promec\Animesh\Miriam\compareMS2_results\` remained untouched; temporary local folders (`spot_check_best`, `json_out_best`) under `L:\promec\Animesh\miriam_pipeline\` were removed.

### 6.5 Deliverable Path Manifest

- **Pipeline code & logs:** `L:\promec\Animesh\miriam_pipeline\` (`convert_raws.py`, `compare_batch.go/.exe`, `sweep_params.go/.exe`, `analyze_sweep.py`, `summarize_enrichment.js`, `verify_json_exact.py`, `compare_baseline_vs_best.py`, `pilot_test.py`, `prep_2a.json`, `prep_2b.json`, `prep_2c_screen.json`, `prep_2c_confirm.json`, `convert_library.log`, `convert_queries.log`, `compare_batch.log`, `compare_batch_best.log`, `sweep_2a.log`, `sweep_2b.log`, `sweep_2c_screen.log`, `sweep_2c_confirm.log`).
- **Converted MGF datasets & manifests:** `L:\promec\Animesh\Miriam\library_mgf\` (`33` `.mgf`, `library_manifest.tsv`, `sample2species.tsv`) and `L:\promec\Animesh\Miriam\raw_mgf\` (`98` `.mgf`, `query_manifest.tsv`).
- **Sweep TSVs & leaderboard:** `L:\promec\Animesh\Miriam\compareMS2_sweep\` (`stage1_matching_sweep.tsv`, `stage1_preprocessing_sweep.tsv`, `stage1_refinement_screen10.tsv`, `stage1_refinement_sweep.tsv`, `sweep_leaderboard.tsv`).
- **Baseline full-cohort results (untouched):** `L:\promec\Animesh\Miriam\compareMS2_results\`.
- **Winning full-cohort results (`m100k_s06`):** `L:\promec\Animesh\Miriam\compareMS2_results_best\` (`parameter_sweep_report.md`, `run_parameters.json`, `all_queries_top_matches.tsv`, `baseline_vs_best_comparison.tsv`, `query_vs_library_similarity_matrix.tsv`, `query_vs_library_fdr_matrix.tsv`, `per_query\`, `json\`).
