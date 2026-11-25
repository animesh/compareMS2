package main

// Fast in-memory multi-parameter sweeper for compareMS2.
// Ports exact ReadMGF, PreCheckMGF, ScaleNormalizeBinSpectrum, ComputeDotProdHistogram,
// and distance/similarity/enrichment metrics from compareMS2.go and enrichment.js.

import (
	"bufio"
	"encoding/json"
	"flag"
	"fmt"
	"math"
	"os"
	"path/filepath"
	"sort"
	"strconv"
	"strings"
	"sync"
	"time"
)

const dotprodHistogramBins = 200

const (
	NOT_IN_RANGE = iota
	IN_RANGE
)

type Peak struct {
	Mz        float64
	Intensity float64
}

type SparseBin struct {
	Idx uint32
	Val float32
}

type RawSpectrum struct {
	Scan              int
	RT                float64
	PrecursorMz       float64
	Charge            int
	BasepeakIntensity float64
	TotalIonCurrent   float64
	SumIntensity      float64
	InRange           bool
	PeakStart         int
	PeakLen           int
	RawPeakCount      int
	SpecIdx           int
}

type RawDataset struct {
	Name                   string
	Stem                   string
	Filename               string
	ScanNumbersCouldBeRead bool
	RTsCouldBeRead         bool
	RTSorted               bool
	SpectrumCount          int
	Spectra                []RawSpectrum
	AllPeaks               []Peak // only peaks in [RawMinMz, RawMaxMz]
}

type BinnedSpectrum struct {
	Scan              int
	RT                float64
	nPeaks            int
	Bins              []SparseBin
	PrecursorMz       float64
	BasepeakIntensity float64
	TotalIonCurrent   float64
	SumIntensity      float64
	SpecIdx           int
}

type MzEntry struct {
	PrecursorMz float64
	RT          float64
	SpecPos     int
}

type BinnedDataset struct {
	Raw                    *RawDataset
	ScanNumbersCouldBeRead bool
	RTsCouldBeRead         bool
	RTSorted               bool
	SpectrumCount          int
	Spectra                []BinnedSpectrum
	MzOrder                []MzEntry
	FilterBasepeak         float64
	FilterTIC              float64
	FilterMinPeaks         int
}

type PrepConfig struct {
	ID            string  `json:"id"`
	BinSize       float64 `json:"b"`
	Scaling       float64 `json:"s"`
	Noise         float64 `json:"n"`
	MinBasepeak   float64 `json:"m"`
	MinTotalIon   float64 `json:"mTic"`
	MinPeaks      int     `json:"I"`
	TopN          int     `json:"N"`
	TwoPass       bool    `json:"twoPass"`
}

type FixedRange struct {
	MinMz        float64
	MaxMz        float64
	StartScan    int
	EndScan      int
	StartRT      float64
	EndRT        float64
	MaxScanDiff  float64
}

func defaultFixedRange() FixedRange {
	return FixedRange{
		MinMz:       109,
		MaxMz:       2000,
		StartScan:   1,
		EndScan:     1000000,
		StartRT:     0,
		EndRT:       100000,
		MaxScanDiff: 10000,
	}
}

func parseNumber(s string) string {
	start := -1
	for i, c := range s {
		if c >= '0' && c <= '9' {
			start = i
			break
		}
	}
	if start == -1 {
		return ""
	}
	end := start
	for i := start; i < len(s); i++ {
		c := s[i]
		if (c >= '0' && c <= '9') || c == '.' || c == '-' || c == '+' || c == 'e' || c == 'E' {
			end = i + 1
		} else {
			break
		}
	}
	return s[start:end]
}

func stemOf(path string) string {
	b := filepath.Base(path)
	return strings.TrimSuffix(b, filepath.Ext(b))
}

// ReadRawMGF reads an MGF once into contiguous Peak storage using fixed range filters
// matching compareMS2.go (StartScan..EndScan, StartRT..EndRT, MinMz..MaxMz).
func ReadRawMGF(filename string, fr FixedRange) (*RawDataset, error) {
	f, err := os.Open(filename)
	if err != nil {
		return nil, err
	}
	defer f.Close()

	ds := &RawDataset{
		Name:     filepath.Base(filename),
		Stem:     stemOf(filename),
		Filename: filename,
		Spectra:  make([]RawSpectrum, 0, 24000),
		AllPeaks: make([]Peak, 0, 4000000),
	}

	scanner := bufio.NewScanner(f)
	buf := make([]byte, 1024*1024)
	scanner.Buffer(buf, 8*1024*1024)

	specStatus := IN_RANGE
	var spec RawSpectrum
	spec.SpecIdx = 0
	peaksScratch := make([]Peak, 0, 1024)
	rawPeakCount := 0
	specCount := 0

	for scanner.Scan() {
		line := strings.TrimSpace(scanner.Text())
		if line == "" {
			continue
		}
		if line[0] >= '0' && line[0] <= '9' {
			rawPeakCount++
			if specStatus == NOT_IN_RANGE {
				continue
			}
			parts := strings.Fields(line)
			if len(parts) >= 2 {
				mz, err1 := strconv.ParseFloat(parts[0], 64)
				intensity, err2 := strconv.ParseFloat(parts[1], 64)
				if err1 == nil && err2 == nil {
					if mz >= fr.MinMz && mz <= fr.MaxMz {
						peaksScratch = append(peaksScratch, Peak{Mz: mz, Intensity: intensity})
						spec.SumIntensity += intensity
					}
					if intensity > spec.BasepeakIntensity {
						spec.BasepeakIntensity = intensity
					}
					spec.TotalIonCurrent += intensity
				}
			}
		} else if strings.HasPrefix(line, "BEGIN") {
			specStatus = IN_RANGE
		} else if strings.HasPrefix(line, "SCANS=") || strings.HasPrefix(line, "###MSMS:") {
			numStr := parseNumber(line)
			if scan, err := strconv.Atoi(numStr); err == nil {
				if scan < fr.StartScan || scan > fr.EndScan {
					specStatus = NOT_IN_RANGE
				}
				spec.Scan = scan
				ds.ScanNumbersCouldBeRead = true
			}
		} else if strings.HasPrefix(line, "TITLE=") && strings.Contains(line, "scan=") {
			scanIdx := strings.Index(line, "scan=")
			if scanIdx != -1 {
				numStr := parseNumber(line[scanIdx+5:])
				if scan, err := strconv.Atoi(numStr); err == nil {
					if scan < fr.StartScan || scan > fr.EndScan {
						specStatus = NOT_IN_RANGE
					}
					spec.Scan = scan
					ds.ScanNumbersCouldBeRead = true
				}
			}
		} else if strings.HasPrefix(line, "RTINSECONDS=") {
			numStr := parseNumber(line)
			if rt, err := strconv.ParseFloat(numStr, 64); err == nil {
				if rt < fr.StartRT || rt > fr.EndRT {
					specStatus = NOT_IN_RANGE
				}
				spec.RT = rt
				ds.RTsCouldBeRead = true
			}
		} else if strings.HasPrefix(line, "PEPMASS=") {
			numStr := parseNumber(line)
			if pmz, err := strconv.ParseFloat(numStr, 64); err == nil {
				spec.PrecursorMz = pmz
			}
		} else if strings.HasPrefix(line, "CHARGE=") {
			numStr := parseNumber(line)
			if ch, err := strconv.Atoi(numStr); err == nil {
				spec.Charge = ch
			}
		} else if strings.HasPrefix(line, "END") {
			spec.InRange = (specStatus == IN_RANGE)
			spec.PeakStart = len(ds.AllPeaks)
			spec.PeakLen = len(peaksScratch)
			spec.RawPeakCount = rawPeakCount
			if len(peaksScratch) > 0 {
				ds.AllPeaks = append(ds.AllPeaks, peaksScratch...)
			}
			ds.Spectra = append(ds.Spectra, spec)

			spec = RawSpectrum{}
			peaksScratch = peaksScratch[:0]
			rawPeakCount = 0
			specCount++
			spec.SpecIdx = specCount
			spec.RT = fr.StartRT
			spec.Scan = fr.StartScan
		}
	}
	if err := scanner.Err(); err != nil {
		return nil, err
	}
	ds.SpectrumCount = specCount

	rtSorted := true
	for i := 1; i < len(ds.Spectra); i++ {
		if ds.Spectra[i].RT < ds.Spectra[i-1].RT {
			rtSorted = false
			break
		}
	}
	ds.RTSorted = rtSorted
	return ds, nil
}

func computeNBins(minMz, maxMz, binSize float64) int {
	if math.Floor((maxMz-minMz)/binSize) == (maxMz-minMz)/binSize {
		return int((maxMz - minMz) / binSize)
	}
	return int((maxMz-minMz)/binSize) + 1
}

func binSingleSpectrum(rawSpec RawSpectrum, rawPeaks []Peak, fr FixedRange, cfg PrepConfig, nBins int,
	scaledScratch []float64, denseScratch []float32) BinnedSpectrum {

	for i := range denseScratch {
		denseScratch[i] = 0
	}

	n := len(rawPeaks)
	if cap(scaledScratch) < n {
		scaledScratch = make([]float64, n)
	} else {
		scaledScratch = scaledScratch[:n]
	}

	squareSum := 0.0
	for k := 0; k < n; k++ {
		inten := rawPeaks[k].Intensity
		if inten > cfg.Noise {
			val := math.Pow(inten, cfg.Scaling)
			scaledScratch[k] = val
			squareSum += val * val
		} else {
			scaledScratch[k] = 0
		}
	}
	rootSquareSum := math.Sqrt(squareSum)

	for k := 0; k < n; k++ {
		inten := scaledScratch[k]
		if rootSquareSum > 0 {
			inten /= rootSquareSum
		}
		mz := rawPeaks[k].Mz
		if mz >= fr.MinMz && mz < fr.MaxMz {
			binIdx := int(math.Round((mz - fr.MinMz) / cfg.BinSize))
			if binIdx >= 0 && binIdx < nBins {
				denseScratch[binIdx] += float32(inten)
			}
		}
	}

	squareSum = 0
	for _, bin := range denseScratch {
		squareSum += float64(bin * bin)
	}
	rootSquareSum = math.Sqrt(squareSum)
	invRoot := float32(rootSquareSum)
	nonZero := 0
	if rootSquareSum > 0 {
		for k := range denseScratch {
			if denseScratch[k] != 0 {
				denseScratch[k] /= invRoot
				if denseScratch[k] != 0 {
					nonZero++
				}
			}
		}
	} else {
		for k := range denseScratch {
			if denseScratch[k] != 0 {
				nonZero++
			}
		}
	}

	var bins []SparseBin
	if nonZero > 0 {
		bins = make([]SparseBin, 0, nonZero)
		for k, v := range denseScratch {
			if v != 0 {
				bins = append(bins, SparseBin{Idx: uint32(k), Val: v})
			}
		}
	}

	return BinnedSpectrum{
		Scan:              rawSpec.Scan,
		RT:                rawSpec.RT,
		nPeaks:            n,
		Bins:              bins,
		PrecursorMz:       rawSpec.PrecursorMz,
		BasepeakIntensity: rawSpec.BasepeakIntensity,
		TotalIonCurrent:   rawSpec.TotalIonCurrent,
		SumIntensity:      rawSpec.SumIntensity,
		SpecIdx:           rawSpec.SpecIdx,
	}
}

func BuildBinnedDataset(raw *RawDataset, fr FixedRange, cfg PrepConfig) *BinnedDataset {
	nBins := computeNBins(fr.MinMz, fr.MaxMz, cfg.BinSize)
	bd := &BinnedDataset{
		Raw:                    raw,
		ScanNumbersCouldBeRead: raw.ScanNumbersCouldBeRead,
		RTsCouldBeRead:         raw.RTsCouldBeRead,
		SpectrumCount:          raw.SpectrumCount,
		FilterBasepeak:         cfg.MinBasepeak,
		FilterTIC:              cfg.MinTotalIon,
		FilterMinPeaks:         cfg.MinPeaks,
	}

	denseScratch := make([]float32, nBins)
	var scaledScratch []float64

	if cfg.TopN == 0 {
		bd.Spectra = nil
		bd.RTSorted = true
		return bd
	}

	var twoPassCutoff float64
	var tieAllowance int
	twoPassActive := false

	if cfg.TopN > 0 && cfg.TwoPass {
		if len(raw.Spectra) > cfg.TopN {
			sums := make([]float64, len(raw.Spectra))
			for i, sp := range raw.Spectra {
				sums[i] = sp.SumIntensity
			}
			sort.Slice(sums, func(i, j int) bool { return sums[i] > sums[j] })
			twoPassCutoff = sums[cfg.TopN-1]
			nGreater := 0
			for _, v := range sums {
				if v > twoPassCutoff {
					nGreater++
				}
			}
			tieAllowance = cfg.TopN - nGreater
			twoPassActive = true
		}
	}

	if cfg.TopN > 0 && !cfg.TwoPass {
		// One-pass TopN matching compareMS2.go streaming replacement
		bd.Spectra = make([]BinnedSpectrum, 0, minInt(cfg.TopN, len(raw.Spectra)))
		minIdx := 0
		cutoff := 0.0
		for _, rs := range raw.Spectra {
			pks := raw.AllPeaks[rs.PeakStart : rs.PeakStart+rs.PeakLen]
			if len(bd.Spectra) < cfg.TopN {
				bs := binSingleSpectrum(rs, pks, fr, cfg, nBins, scaledScratch, denseScratch)
				bd.Spectra = append(bd.Spectra, bs)
				if cutoff == 0 || rs.SumIntensity < cutoff {
					cutoff = rs.SumIntensity
					minIdx = len(bd.Spectra) - 1
				}
			} else if rs.SumIntensity > cutoff {
				bs := binSingleSpectrum(rs, pks, fr, cfg, nBins, scaledScratch, denseScratch)
				bd.Spectra[minIdx] = bs
				cutoff = bd.Spectra[0].SumIntensity
				minIdx = 0
				for i := 1; i < len(bd.Spectra); i++ {
					if bd.Spectra[i].SumIntensity < cutoff {
						cutoff = bd.Spectra[i].SumIntensity
						minIdx = i
					}
				}
			}
		}
		sort.Slice(bd.Spectra, func(i, j int) bool {
			return bd.Spectra[i].SpecIdx < bd.Spectra[j].SpecIdx
		})
	} else if cfg.TopN > 0 && twoPassActive {
		bd.Spectra = make([]BinnedSpectrum, 0, cfg.TopN)
		for _, rs := range raw.Spectra {
			keep := rs.SumIntensity > twoPassCutoff
			if !keep && rs.SumIntensity == twoPassCutoff && tieAllowance > 0 {
				tieAllowance--
				keep = true
			}
			if keep {
				pks := raw.AllPeaks[rs.PeakStart : rs.PeakStart+rs.PeakLen]
				bd.Spectra = append(bd.Spectra, binSingleSpectrum(rs, pks, fr, cfg, nBins, scaledScratch, denseScratch))
			}
		}
	} else {
		bd.Spectra = make([]BinnedSpectrum, 0, len(raw.Spectra))
		for _, rs := range raw.Spectra {
			pks := raw.AllPeaks[rs.PeakStart : rs.PeakStart+rs.PeakLen]
			bd.Spectra = append(bd.Spectra, binSingleSpectrum(rs, pks, fr, cfg, nBins, scaledScratch, denseScratch))
		}
	}

	rtSorted := true
	for i := 1; i < len(bd.Spectra); i++ {
		if bd.Spectra[i].RT < bd.Spectra[i-1].RT {
			rtSorted = false
			break
		}
	}
	bd.RTSorted = rtSorted

	// Prebuild PrecursorMz-sorted index of spectra passing spectral QC filters
	bd.MzOrder = make([]MzEntry, 0, len(bd.Spectra))
	for i := range bd.Spectra {
		sp := &bd.Spectra[i]
		if sp.nPeaks < cfg.MinPeaks || sp.BasepeakIntensity < cfg.MinBasepeak || sp.TotalIonCurrent < cfg.MinTotalIon {
			continue
		}
		bd.MzOrder = append(bd.MzOrder, MzEntry{PrecursorMz: sp.PrecursorMz, RT: sp.RT, SpecPos: i})
	}
	sort.Slice(bd.MzOrder, func(i, j int) bool {
		return bd.MzOrder[i].PrecursorMz < bd.MzOrder[j].PrecursorMz
	})

	return bd
}

func minInt(a, b int) int {
	if a < b {
		return a
	}
	return b
}

func sparseDotProduct(aBins, bBins []SparseBin) float64 {
	dotProd := 0.0
	ia, ib := 0, 0
	na, nb := len(aBins), len(bBins)
	for ia < na && ib < nb {
		ka := aBins[ia].Idx
		kb := bBins[ib].Idx
		if ka == kb {
			dotProd += float64(aBins[ia].Val * bBins[ib].Val)
			ia++
			ib++
		} else if ka < kb {
			ia++
		} else {
			ib++
		}
	}
	return dotProd
}

func findGE(arr []float64, val float64) int {
	for i, v := range arr {
		if val <= v {
			return i
		}
	}
	return len(arr)
}

func findGT(arr []float64, val float64) int {
	for i, v := range arr {
		if val < v {
			return i
		}
	}
	return len(arr)
}

// EvaluateGridDirectional computes nComparisons[r][p] and sCount[r][p][f][c]
// for datasetA -> datasetB simultaneously over all rVals x pVals x {Cosine[, SA]} x cVals.
func EvaluateGridDirectional(A, B *BinnedDataset, fr FixedRange, rVals, pVals, cVals []float64,
	needSA bool, nComparisons [][]int, sCount [][][][]int) {

	nR := len(rVals)
	nP := len(pVals)
	nC := len(cVals)
	maxR := rVals[nR-1]
	maxP := pVals[nP-1]

	// Determine effective maxRT filter if RTs could not be read
	rtMissing := !A.RTsCouldBeRead || !B.RTsCouldBeRead
	scanIgnored := (!A.ScanNumbersCouldBeRead || !B.ScanNumbersCouldBeRead) &&
		fr.MaxScanDiff >= float64(fr.StartScan) && fr.MaxScanDiff >= 1.0

	useMzIndex := scanIgnored && !rtMissing && len(B.MzOrder) > 0

	// Per-spectrum reusable 7x7 scratch matrices
	cellNCmp := make([][]int, nR)
	cellMax0 := make([][]float64, nR)
	prefMax0 := make([][]float64, nR)
	var cellMax1, prefMax1 [][]float64
	if needSA {
		cellMax1 = make([][]float64, nR)
		prefMax1 = make([][]float64, nR)
	}
	for ri := 0; ri < nR; ri++ {
		cellNCmp[ri] = make([]int, nP)
		cellMax0[ri] = make([]float64, nP)
		prefMax0[ri] = make([]float64, nP)
		if needSA {
			cellMax1[ri] = make([]float64, nP)
			prefMax1[ri] = make([]float64, nP)
		}
	}

	bMz := B.MzOrder
	nBMz := len(bMz)

	for i := 0; i < len(A.Spectra); i++ {
		specA := &A.Spectra[i]
		if specA.nPeaks < A.FilterMinPeaks || specA.BasepeakIntensity < A.FilterBasepeak || specA.TotalIonCurrent < A.FilterTIC {
			continue
		}

		for ri := 0; ri < nR; ri++ {
			for pi := 0; pi < nP; pi++ {
				cellNCmp[ri][pi] = 0
				cellMax0[ri][pi] = 0
				if needSA {
					cellMax1[ri][pi] = 0
				}
			}
		}

		if useMzIndex {
			loMz := specA.PrecursorMz - maxP - 1e-6
			hiMz := specA.PrecursorMz + maxP + 1e-6
			pos := sort.Search(nBMz, func(idx int) bool {
				return bMz[idx].PrecursorMz >= loMz
			})
			for k := pos; k < nBMz; k++ {
				entry := bMz[k]
				if entry.PrecursorMz > hiMz {
					break
				}
				rtDiff := math.Abs(specA.RT - entry.RT)
				if rtDiff > maxR {
					continue
				}
				mzDiff := math.Abs(entry.PrecursorMz - specA.PrecursorMz)
				if !(mzDiff < maxP) {
					continue
				}
				rIdx := findGE(rVals, rtDiff)
				pIdx := findGT(pVals, mzDiff)
				if rIdx >= nR || pIdx >= nP {
					continue
				}

				specB := &B.Spectra[entry.SpecPos]
				dotProd := sparseDotProduct(specA.Bins, specB.Bins)

				cellNCmp[rIdx][pIdx]++
				if dotProd > cellMax0[rIdx][pIdx] {
					cellMax0[rIdx][pIdx] = dotProd
				}
				if needSA {
					score1 := dotProd
					if math.Abs(dotProd) <= 1.00 {
						score1 = 1 - 2*(math.Acos(dotProd)/math.Pi)
					}
					if score1 > cellMax1[rIdx][pIdx] {
						cellMax1[rIdx][pIdx] = score1
					}
				}
			}
		} else {
			// Exact sequential fallback if scans or unsorted RTs ever occur
			for j := 0; j < len(B.Spectra); j++ {
				specB := &B.Spectra[j]
				if specB.nPeaks < B.FilterMinPeaks || specB.BasepeakIntensity < B.FilterBasepeak || specB.TotalIonCurrent < B.FilterTIC {
					continue
				}
				if math.Abs(float64(specA.Scan-specB.Scan)) > fr.MaxScanDiff {
					if specB.Scan > specA.Scan {
						break
					}
					continue
				}
				rtDiff := math.Abs(specA.RT - specB.RT)
				var rIdx int
				if rtMissing {
					if rtDiff > 60 {
						if specB.RT > specA.RT {
							break
						}
						continue
					}
					rIdx = 0
				} else {
					if rtDiff > maxR {
						continue
					}
					rIdx = findGE(rVals, rtDiff)
				}
				mzDiff := math.Abs(specB.PrecursorMz - specA.PrecursorMz)
				if !(mzDiff < maxP) {
					continue
				}
				pIdx := findGT(pVals, mzDiff)
				if rIdx >= nR || pIdx >= nP {
					continue
				}
				dotProd := sparseDotProduct(specA.Bins, specB.Bins)
				cellNCmp[rIdx][pIdx]++
				if dotProd > cellMax0[rIdx][pIdx] {
					cellMax0[rIdx][pIdx] = dotProd
				}
				if needSA {
					score1 := dotProd
					if math.Abs(dotProd) <= 1.00 {
						score1 = 1 - 2*(math.Acos(dotProd)/math.Pi)
					}
					if score1 > cellMax1[rIdx][pIdx] {
						cellMax1[rIdx][pIdx] = score1
					}
				}
			}
		}

		// Accumulate 2D prefix maxima across rVals x pVals
		for ri := 0; ri < nR; ri++ {
			var rowM0, rowM1 float64
			for pi := 0; pi < nP; pi++ {
				if cellMax0[ri][pi] > rowM0 {
					rowM0 = cellMax0[ri][pi]
				}
				m0 := rowM0
				if ri > 0 && prefMax0[ri-1][pi] > m0 {
					m0 = prefMax0[ri-1][pi]
				}
				prefMax0[ri][pi] = m0

				var m1 float64
				if needSA {
					if cellMax1[ri][pi] > rowM1 {
						rowM1 = cellMax1[ri][pi]
					}
					m1 = rowM1
					if ri > 0 && prefMax1[ri-1][pi] > m1 {
						m1 = prefMax1[ri-1][pi]
					}
					prefMax1[ri][pi] = m1
				}

				for ci := 0; ci < nC; ci++ {
					if m0 > cVals[ci] {
						sCount[ri][pi][0][ci]++
					}
					if needSA && m1 > cVals[ci] {
						sCount[ri][pi][1][ci]++
					}
				}
			}
		}

		// Correct 2D prefix sum for nComparisons over (ri, pi)
		for ri := 0; ri < nR; ri++ {
			rowSum := 0
			for pi := 0; pi < nP; pi++ {
				rowSum += cellNCmp[ri][pi]
				above := 0
				if ri > 0 {
					above = cellNCmp[ri-1][pi]
				}
				cellNCmp[ri][pi] = above + rowSum
				nComparisons[ri][pi] += cellNCmp[ri][pi]
			}
		}
	}
}

type PairGridResult struct {
	qIdx   int
	lIdx   int
	effA   int
	effB   int
	sizeA  int
	sizeB  int
	nCmp   [][]int
	sAB    [][][][]int
	sBA    [][][][]int
}

func make4D(nR, nP, nF, nC int) [][][][]int {
	arr := make([][][][]int, nR)
	for ri := 0; ri < nR; ri++ {
		arr[ri] = make([][][]int, nP)
		for pi := 0; pi < nP; pi++ {
			arr[ri][pi] = make([][]int, nF)
			for fi := 0; fi < nF; fi++ {
				arr[ri][pi][fi] = make([]int, nC)
			}
		}
	}
	return arr
}

func make2D(nR, nP int) [][]int {
	arr := make([][]int, nR)
	for ri := 0; ri < nR; ri++ {
		arr[ri] = make([]int, nP)
	}
	return arr
}

func computeSetDistance(metric, sizeA, sizeB, sAB, sBA, nCmp int) float64 {
	gt := sAB + sBA
	switch metric {
	case 0:
		if gt > 0 {
			return float64(nCmp) / 2.0 / float64(gt)
		}
		return math.Inf(1)
	case 1:
		if gt > 0 {
			return float64(sizeA+sizeB) / float64(gt)
		}
		return math.Inf(1)
	case 2:
		if sizeA == 0 || sizeB == 0 {
			return math.Inf(1)
		}
		if gt > 0 {
			return 1.0/(float64(sAB)/float64(2*sizeA)+float64(sBA)/float64(2*sizeB)) - 1.0
		}
		return (4.0*float64(sizeA)*float64(sizeB))/float64(sizeA+sizeB) - 1.0
	}
	return math.Inf(1)
}

func distToSim(d float64) float64 {
	if math.IsInf(d, 0) || math.IsNaN(d) || d < 0 {
		return 0
	}
	return math.Round((1.0/(1.0+d))*10000.0) / 10000.0
}

func readSample2Species(path string) (map[string]string, error) {
	b, err := os.ReadFile(path)
	if err != nil {
		return nil, err
	}
	out := make(map[string]string)
	for _, line := range strings.Split(string(b), "\n") {
		line = strings.TrimSpace(line)
		if line == "" {
			continue
		}
		parts := strings.Split(line, "\t")
		if len(parts) >= 2 {
			out[strings.TrimSpace(parts[0])] = strings.TrimSpace(parts[1])
		}
	}
	return out, nil
}

func medianFloat(vals []float64) float64 {
	if len(vals) == 0 {
		return 0
	}
	cp := make([]float64, len(vals))
	copy(cp, vals)
	sort.Float64s(cp)
	m := len(cp)
	if m%2 == 1 {
		return cp[m/2]
	}
	return 0.5 * (cp[m/2-1] + cp[m/2])
}

func minFloat(vals []float64) float64 {
	if len(vals) == 0 {
		return 0
	}
	v := vals[0]
	for _, x := range vals[1:] {
		if x < v {
			v = x
		}
	}
	return v
}

func medianIntAsFloat(vals []int) float64 {
	f := make([]float64, len(vals))
	for i, v := range vals {
		f[i] = float64(v)
	}
	return medianFloat(f)
}

func minIntSlice(vals []int) int {
	if len(vals) == 0 {
		return 0
	}
	m := vals[0]
	for _, x := range vals[1:] {
		if x < m {
			m = x
		}
	}
	return m
}

func formatFloatCompact(v float64) string {
	if math.IsInf(v, 1) {
		return "Inf"
	}
	if math.IsInf(v, -1) {
		return "-Inf"
	}
	if math.IsNaN(v) {
		return "NA"
	}
	return strconv.FormatFloat(v, 'g', 8, 64)
}

func parseFloatList(s string) ([]float64, error) {
	var out []float64
	for _, tok := range strings.Split(s, ",") {
		tok = strings.TrimSpace(tok)
		if tok == "" {
			continue
		}
		v, err := strconv.ParseFloat(tok, 64)
		if err != nil {
			return nil, err
		}
		out = append(out, v)
	}
	sort.Float64s(out)
	return out, nil
}

func parseIntList(s string) ([]int, error) {
	var out []int
	for _, tok := range strings.Split(s, ",") {
		tok = strings.TrimSpace(tok)
		if tok == "" {
			continue
		}
		v, err := strconv.Atoi(tok)
		if err != nil {
			return nil, err
		}
		out = append(out, v)
	}
	return out, nil
}

type BaselineRefJSON struct {
	DatasetAQC    int         `json:"datasetAQC"`
	DatasetBQC    int         `json:"datasetBQC"`
	NrGtCutoff    int         `json:"nrGtCutoff"`
	NrComparisons int         `json:"nrComparisons"`
	SetDistance   interface{} `json:"setDistance"`
}

func runVerifyBaseline(libDir, queryDir, refJsonDir string) error {
	fr := defaultFixedRange()
	cfg := PrepConfig{ID: "baseline", BinSize: 0.2, Scaling: 0.5, Noise: 0, MinBasepeak: 0, MinTotalIon: 0, MinPeaks: 20, TopN: -1}
	rVals := []float64{30, 60}
	pVals := []float64{0.05, 2.05}
	cVals := []float64{0.7, 0.8}

	pairs := [][2]string{{"3", "13"}, {"1", "03"}, {"27", "01"}}
	for _, pr := range pairs {
		qPath := filepath.Join(queryDir, pr[0]+".mgf")
		lPath := filepath.Join(libDir, pr[1]+".mgf")
		refPath := filepath.Join(refJsonDir, pr[0]+"__vs__"+pr[1]+".json")

		rawA, err := ReadRawMGF(qPath, fr)
		if err != nil {
			return err
		}
		rawB, err := ReadRawMGF(lPath, fr)
		if err != nil {
			return err
		}
		binA := BuildBinnedDataset(rawA, fr, cfg)
		binB := BuildBinnedDataset(rawB, fr, cfg)

		nCmp := make2D(len(rVals), len(pVals))
		sAB := make4D(len(rVals), len(pVals), 2, len(cVals))
		sBA := make4D(len(rVals), len(pVals), 2, len(cVals))
		EvaluateGridDirectional(binA, binB, fr, rVals, pVals, cVals, false, nCmp, sAB)
		EvaluateGridDirectional(binB, binA, fr, rVals, pVals, cVals, false, nCmp, sBA)

		// Check (r=60 -> rIdx=1, p=2.05 -> pIdx=1, f=0, c=0.8 -> cIdx=1, d=2)
		gotCmp := nCmp[1][1]
		gotSAB := sAB[1][1][0][1]
		gotSBA := sBA[1][1][0][1]
		gotGt := gotSAB + gotSBA
		gotDist := computeSetDistance(2, len(binA.Spectra), len(binB.Spectra), gotSAB, gotSBA, gotCmp)

		b, err := os.ReadFile(refPath)
		if err != nil {
			return err
		}
		var ref BaselineRefJSON
		if err := json.Unmarshal(b, &ref); err != nil {
			return err
		}
		refDist := ref.SetDistance.(float64)
		if binA.SpectrumCount != ref.DatasetAQC || binB.SpectrumCount != ref.DatasetBQC ||
			gotCmp != ref.NrComparisons || gotGt != ref.NrGtCutoff || math.Abs(gotDist-refDist) >= 1e-12 {
			return fmt.Errorf("mismatch on %s vs %s: got(AQC=%d,BQC=%d,cmp=%d,gt=%d,dist=%g) vs ref(%+v)",
				pr[0], pr[1], binA.SpectrumCount, binB.SpectrumCount, gotCmp, gotGt, gotDist, ref)
		}
		fmt.Printf("[VERIFY BASELINE PASS] %s vs %s: AQC=%d BQC=%d cmp=%d gt=%d dist=%.15f\n",
			pr[0], pr[1], binA.SpectrumCount, binB.SpectrumCount, gotCmp, gotGt, gotDist)
	}
	return nil
}

func main() {
	libDir := flag.String("lib-dir", `L:\promec\Animesh\Miriam\library_mgf`, "Library MGF dir")
	queryDir := flag.String("query-dir", `L:\promec\Animesh\Miriam\raw_mgf`, "Query MGF dir")
	s2sPath := flag.String("s2s", `L:\promec\Animesh\Miriam\library_mgf\sample2species.tsv`, "sample2species TSV")
	queriesArg := flag.String("queries", "1,2,3,6,9,10,14,16,23,25,13,18,26,34,36_,64,66,71,27,41_,52,69,78,83", "Comma-separated query stems")
	ambigArg := flag.String("ambig", "13,18,26,34,36_,64,66,71", "Comma-separated ambiguous/shifted query stems")
	prepJSONPath := flag.String("prep-json", "", "JSON array of PrepConfig specs")
	outTSV := flag.String("out", "", "Output summary TSV path")
	rStr := flag.String("r-vals", "30,60,120,180,300,600,100000", "Sorted RT tolerance grid")
	pStr := flag.String("p-vals", "0.01,0.02,0.05,0.1,0.5,1.05,2.05", "Sorted precursor m/z tolerance grid")
	fStr := flag.String("f-vals", "0,1", "Spectrum metrics (0=Cosine, 1=SA)")
	cStr := flag.String("c-vals", "0.5,0.6,0.7,0.8,0.85,0.9", "Dot-product/SA cutoff grid")
	dStr := flag.String("d-vals", "0,1,2", "Set distance metrics")
	workers := flag.Int("workers", 20, "Compute goroutines")
	loadWorkers := flag.Int("load-workers", 6, "Loader goroutines")
	verifyBaseline := flag.Bool("verify-baseline", false, "Run baseline verification against ref JSONs")
	refJsonDir := flag.String("ref-json-dir", `L:\promec\Animesh\Miriam\compareMS2_results\json`, "Reference JSON dir for -verify-baseline")
	flag.Parse()

	if *verifyBaseline {
		if err := runVerifyBaseline(*libDir, *queryDir, *refJsonDir); err != nil {
			fmt.Fprintf(os.Stderr, "VERIFY FAILED: %v\n", err)
			os.Exit(1)
		}
		return
	}

	if *prepJSONPath == "" || *outTSV == "" {
		fmt.Fprintf(os.Stderr, "Must supply -prep-json and -out\n")
		os.Exit(1)
	}

	rVals, err := parseFloatList(*rStr)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Invalid r-vals: %v\n", err)
		os.Exit(1)
	}
	pVals, err := parseFloatList(*pStr)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Invalid p-vals: %v\n", err)
		os.Exit(1)
	}
	fVals, err := parseIntList(*fStr)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Invalid f-vals: %v\n", err)
		os.Exit(1)
	}
	cVals, err := parseFloatList(*cStr)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Invalid c-vals: %v\n", err)
		os.Exit(1)
	}
	dVals, err := parseIntList(*dStr)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Invalid d-vals: %v\n", err)
		os.Exit(1)
	}

	var preps []PrepConfig
	bPrep, err := os.ReadFile(*prepJSONPath)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Read prep-json: %v\n", err)
		os.Exit(1)
	}
	if err := json.Unmarshal(bPrep, &preps); err != nil {
		fmt.Fprintf(os.Stderr, "Parse prep-json: %v\n", err)
		os.Exit(1)
	}

	s2sMap, err := readSample2Species(*s2sPath)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Read s2s: %v\n", err)
		os.Exit(1)
	}

	libEntries, err := os.ReadDir(*libDir)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Read lib-dir: %v\n", err)
		os.Exit(1)
	}
	var libPaths []string
	var libSpecies []string
	for _, e := range libEntries {
		if !e.IsDir() && strings.EqualFold(filepath.Ext(e.Name()), ".mgf") {
			libPaths = append(libPaths, filepath.Join(*libDir, e.Name()))
		}
	}
	sort.Strings(libPaths)
	for _, lp := range libPaths {
		base := filepath.Base(lp)
		sp := s2sMap[base]
		if sp == "" {
			sp = stemOf(lp)
		}
		libSpecies = append(libSpecies, sp)
	}

	var queryStems []string
	for _, tok := range strings.Split(*queriesArg, ",") {
		tok = strings.TrimSpace(tok)
		if tok != "" {
			queryStems = append(queryStems, tok)
		}
	}
	ambigSet := make(map[string]bool)
	for _, tok := range strings.Split(*ambigArg, ",") {
		tok = strings.TrimSpace(tok)
		if tok != "" {
			ambigSet[tok] = true
		}
	}

	allPaths := make([]string, 0, len(libPaths)+len(queryStems))
	allPaths = append(allPaths, libPaths...)
	for _, qs := range queryStems {
		allPaths = append(allPaths, filepath.Join(*queryDir, qs+".mgf"))
	}

	tStart := time.Now()
	fmt.Printf("Loading %d raw MGFs (%d libs + %d queries) with %d loaders...\n",
		len(allPaths), len(libPaths), len(queryStems), *loadWorkers)

	fr := defaultFixedRange()
	rawAll := make([]*RawDataset, len(allPaths))
	rawErrs := make([]error, len(allPaths))
	loadCh := make(chan int, len(allPaths))
	for i := range allPaths {
		loadCh <- i
	}
	close(loadCh)

	var loadWg sync.WaitGroup
	for w := 0; w < *loadWorkers; w++ {
		loadWg.Add(1)
		go func() {
			defer loadWg.Done()
			for idx := range loadCh {
				ds, e := ReadRawMGF(allPaths[idx], fr)
				rawAll[idx] = ds
				rawErrs[idx] = e
			}
		}()
	}
	loadWg.Wait()

	for i, e := range rawErrs {
		if e != nil {
			fmt.Fprintf(os.Stderr, "Failed reading %s: %v\n", allPaths[i], e)
			os.Exit(1)
		}
	}
	fmt.Printf("Loaded %d raw MGFs in %.1fs\n", len(allPaths), time.Since(tStart).Seconds())

	rawLibs := rawAll[:len(libPaths)]
	rawQueries := rawAll[len(libPaths):]

	if err := os.MkdirAll(filepath.Dir(*outTSV), 0755); err != nil {
		fmt.Fprintf(os.Stderr, "mkdir out: %v\n", err)
		os.Exit(1)
	}
	outF, err := os.Create(*outTSV)
	if err != nil {
		fmt.Fprintf(os.Stderr, "create out: %v\n", err)
		os.Exit(1)
	}
	defer outF.Close()
	bw := bufio.NewWriterSize(outF, 256*1024)
	defer bw.Flush()

	header := []string{
		"prep_id", "b", "s", "n", "m", "I", "N", "r", "p", "f", "c", "d",
		"gt_q2_ok", "gt_q3_ok", "gt_q1_ok", "gt_q2_ratio", "gt_q3_ratio",
		"n_zero_match", "min_top1_matched", "median_top1_matched",
		"median_top1_sim", "median_top2_sim", "median_bg_sim",
		"median_sim_margin_1_2", "median_sim_ratio_1_2", "median_sim_over_bg",
		"median_fold_enrich", "median_or_ha",
		"n_clear_125", "n_clear_150",
		"ambig_median_ratio", "ambig_median_margin", "ambig_n_rescued",
		"q36_top1", "q36_ratio", "q18_top1", "q18_ratio", "q64_top1", "q64_ratio", "q66_top1", "q66_ratio", "q71_top1", "q71_ratio",
	}
	bw.WriteString(strings.Join(header, "\t") + "\n")

	nL := len(rawLibs)
	nQ := len(rawQueries)
	nR, nP, nC := len(rVals), len(pVals), len(cVals)

	for pi, cfg := range preps {
		tPrep := time.Now()
		binnedLibs := make([]*BinnedDataset, nL)
		binnedQueries := make([]*BinnedDataset, nQ)

		binTasks := make(chan int, nL+nQ)
		for i := 0; i < nL+nQ; i++ {
			binTasks <- i
		}
		close(binTasks)

		var binWg sync.WaitGroup
		for w := 0; w < *workers; w++ {
			binWg.Add(1)
			go func() {
				defer binWg.Done()
				for idx := range binTasks {
					if idx < nL {
						binnedLibs[idx] = BuildBinnedDataset(rawLibs[idx], fr, cfg)
					} else {
						qi := idx - nL
						binnedQueries[qi] = BuildBinnedDataset(rawQueries[qi], fr, cfg)
					}
				}
			}()
		}
		binWg.Wait()
		tBin := time.Since(tPrep).Seconds()

		// Allocate pairwise grid results (nQ x nL)
		grid := make([][]PairGridResult, nQ)
		for qi := 0; qi < nQ; qi++ {
			grid[qi] = make([]PairGridResult, nL)
		}

		type pairIdx struct{ qi, li int }
		pairCh := make(chan pairIdx, nQ*nL)
		for qi := 0; qi < nQ; qi++ {
			for li := 0; li < nL; li++ {
				pairCh <- pairIdx{qi, li}
			}
		}
		close(pairCh)

		var compWg sync.WaitGroup
		for w := 0; w < *workers; w++ {
			compWg.Add(1)
			go func() {
				defer compWg.Done()
				for pt := range pairCh {
					bQ := binnedQueries[pt.qi]
					bL := binnedLibs[pt.li]
					nCmp := make2D(nR, nP)
					sAB := make4D(nR, nP, 2, nC)
					sBA := make4D(nR, nP, 2, nC)
					needSA := false
					for _, fv := range fVals {
						if fv == 1 {
							needSA = true
							break
						}
					}
					EvaluateGridDirectional(bQ, bL, fr, rVals, pVals, cVals, needSA, nCmp, sAB)
					EvaluateGridDirectional(bL, bQ, fr, rVals, pVals, cVals, needSA, nCmp, sBA)

					effA := bQ.SpectrumCount
					effB := bL.SpectrumCount
					if cfg.TopN > 0 {
						if cfg.TopN < effA {
							effA = cfg.TopN
						}
						if cfg.TopN < effB {
							effB = cfg.TopN
						}
					}
					grid[pt.qi][pt.li] = PairGridResult{
						qIdx:  pt.qi,
						lIdx:  pt.li,
						effA:  effA,
						effB:  effB,
						sizeA: len(bQ.Spectra),
						sizeB: len(bL.Spectra),
						nCmp:  nCmp,
						sAB:   sAB,
						sBA:   sBA,
					}
				}
			}()
		}
		compWg.Wait()
		tComp := time.Since(tPrep).Seconds() - tBin

		// Summarize all (r, p, f, c, d) configurations for this PrepConfig
		for ri, rVal := range rVals {
			for pIdx, pVal := range pVals {
				for _, fVal := range fVals {
					for ci, cVal := range cVals {
						for _, dVal := range dVals {
							q2Ok, q3Ok, q1Ok := 0, 0, 0
							var q2Ratio, q3Ratio float64
							nZeroMatch := 0
							nClear125, nClear150, ambigRescued := 0, 0, 0

							var top1MatchedList []int
							var top1Sims, top2Sims, bgSims []float64
							var margins, ratios, overBGs, folds, ors []float64
							var ambigRatios, ambigMargins []float64

							specTop1 := make(map[string]string)
							specRatio := make(map[string]float64)

							type libRow struct {
								sp      string
								dist    float64
								sim     float64
								matched int
								total   int
							}
							rows := make([]libRow, nL)

							for qi := 0; qi < nQ; qi++ {
								qStem := rawQueries[qi].Stem
								totalMatched := 0
								totalUnmatched := 0

								for li := 0; li < nL; li++ {
									pr := &grid[qi][li]
									sab := pr.sAB[ri][pIdx][fVal][ci]
									sba := pr.sBA[ri][pIdx][fVal][ci]
									ncmp := pr.nCmp[ri][pIdx]
									dist := computeSetDistance(dVal, pr.sizeA, pr.sizeB, sab, sba, ncmp)
									sim := distToSim(dist)
									matched := sab + sba
									total := pr.effA + pr.effB
									if matched > total {
										total = matched
									}
									rows[li] = libRow{
										sp:      libSpecies[li],
										dist:    dist,
										sim:     sim,
										matched: matched,
										total:   total,
									}
									totalMatched += matched
									totalUnmatched += (total - matched)
								}

								sort.Slice(rows, func(i, j int) bool {
									if rows[i].dist != rows[j].dist {
										return rows[i].dist < rows[j].dist
									}
									if rows[i].matched != rows[j].matched {
										return rows[i].matched > rows[j].matched
									}
									return rows[i].sp < rows[j].sp
								})

								t1 := rows[0]
								t2 := rows[1]
								allSims := make([]float64, nL)
								for li := 0; li < nL; li++ {
									allSims[li] = rows[li].sim
								}
								bgMed := medianFloat(allSims)
								denom2 := t2.sim
								if denom2 < 1e-9 {
									denom2 = 1e-9
								}
								ratio12 := t1.sim / denom2
								margin12 := t1.sim - t2.sim
								denomBg := bgMed
								if denomBg < 1e-9 {
									denomBg = 1e-9
								}
								overBg := t1.sim / denomBg

								// 2x2 enrichment for top1
								a := t1.matched
								b := t1.total - a
								c := totalMatched - a
								d := totalUnmatched - b
								row1 := a + b
								col1 := a + c
								totAll := row1 + c + d
								fold := 0.0
								if row1 > 0 && col1 > 0 && totAll > 0 {
									fold = (float64(a) / float64(row1)) / (float64(col1) / float64(totAll))
								}
								var orHA float64
								if a == 0 || b == 0 || c == 0 || d == 0 {
									orHA = ((float64(a) + 0.5) * (float64(d) + 0.5)) / ((float64(b) + 0.5) * (float64(c) + 0.5))
								} else {
									orHA = (float64(a) * float64(d)) / (float64(b) * float64(c))
								}

								if t1.matched == 0 {
									nZeroMatch++
								}
								if ratio12 >= 1.25 && t1.sim >= 0.05 {
									nClear125++
								}
								if ratio12 >= 1.50 && t1.sim >= 0.05 {
									nClear150++
								}
								if qStem == "2" {
									if t1.sp == "05_Pollachius_virens" {
										q2Ok = 1
									}
									q2Ratio = ratio12
								} else if qStem == "3" {
									if t1.sp == "13_Pollachius_pollachius" {
										q3Ok = 1
									}
									q3Ratio = ratio12
								} else if qStem == "1" {
									if t1.sp == "03_Merluccius_merluccius" {
										q1Ok = 1
									}
								}
								if ambigSet[qStem] {
									ambigRatios = append(ambigRatios, ratio12)
									ambigMargins = append(ambigMargins, margin12)
									if ratio12 >= 1.15 && t1.matched > 0 {
										ambigRescued++
									}
								}
								if qStem == "36_" || qStem == "18" || qStem == "64" || qStem == "66" || qStem == "71" {
									specTop1[qStem] = t1.sp
									specRatio[qStem] = ratio12
								}

								top1MatchedList = append(top1MatchedList, t1.matched)
								top1Sims = append(top1Sims, t1.sim)
								top2Sims = append(top2Sims, t2.sim)
								bgSims = append(bgSims, bgMed)
								margins = append(margins, margin12)
								ratios = append(ratios, ratio12)
								overBGs = append(overBGs, overBg)
								folds = append(folds, fold)
								ors = append(ors, orHA)
							}

							line := []string{
								cfg.ID,
								formatFloatCompact(cfg.BinSize),
								formatFloatCompact(cfg.Scaling),
								formatFloatCompact(cfg.Noise),
								formatFloatCompact(cfg.MinBasepeak),
								strconv.Itoa(cfg.MinPeaks),
								strconv.Itoa(cfg.TopN),
								formatFloatCompact(rVal),
								formatFloatCompact(pVal),
								strconv.Itoa(fVal),
								formatFloatCompact(cVal),
								strconv.Itoa(dVal),
								strconv.Itoa(q2Ok),
								strconv.Itoa(q3Ok),
								strconv.Itoa(q1Ok),
								fmt.Sprintf("%.4f", q2Ratio),
								fmt.Sprintf("%.4f", q3Ratio),
								strconv.Itoa(nZeroMatch),
								strconv.Itoa(minIntSlice(top1MatchedList)),
								fmt.Sprintf("%.0f", medianIntAsFloat(top1MatchedList)),
								fmt.Sprintf("%.4f", medianFloat(top1Sims)),
								fmt.Sprintf("%.4f", medianFloat(top2Sims)),
								fmt.Sprintf("%.4f", medianFloat(bgSims)),
								fmt.Sprintf("%.4f", medianFloat(margins)),
								fmt.Sprintf("%.4f", medianFloat(ratios)),
								fmt.Sprintf("%.4f", medianFloat(overBGs)),
								fmt.Sprintf("%.4f", medianFloat(folds)),
								fmt.Sprintf("%.4f", medianFloat(ors)),
								strconv.Itoa(nClear125),
								strconv.Itoa(nClear150),
								fmt.Sprintf("%.4f", medianFloat(ambigRatios)),
								fmt.Sprintf("%.4f", medianFloat(ambigMargins)),
								strconv.Itoa(ambigRescued),
								specTop1["36_"], fmt.Sprintf("%.4f", specRatio["36_"]),
								specTop1["18"], fmt.Sprintf("%.4f", specRatio["18"]),
								specTop1["64"], fmt.Sprintf("%.4f", specRatio["64"]),
								specTop1["66"], fmt.Sprintf("%.4f", specRatio["66"]),
								specTop1["71"], fmt.Sprintf("%.4f", specRatio["71"]),
							}
							bw.WriteString(strings.Join(line, "\t") + "\n")
						}
					}
				}
			}
		}

		// Explicitly release binned objects between preprocessing configs
		binnedLibs = nil
		binnedQueries = nil
		grid = nil

		fmt.Printf("[Prep %d/%d] %s (b=%g s=%g n=%g m=%g I=%d N=%d) bin=%.1fs comp=%.1fs total=%.1fs\n",
			pi+1, len(preps), cfg.ID, cfg.BinSize, cfg.Scaling, cfg.Noise, cfg.MinBasepeak, cfg.MinPeaks, cfg.TopN,
			tBin, tComp, time.Since(tPrep).Seconds())
	}

	fmt.Printf("Sweep complete -> %s in %.1fs\n", *outTSV, time.Since(tStart).Seconds())
}
