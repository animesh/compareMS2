package main

// Standalone exact-compatible batch runner porting compareMS2.go
// (L:\promec\Animesh\compareMS2-cmd\compareMS2\compareMS2.go)
// with sparse non-zero bin representation and cached library MGFs.

import (
	"bufio"
	"encoding/json"
	"flag"
	"fmt"
	"math"
	"math/rand"
	"os"
	"path/filepath"
	"sort"
	"strconv"
	"strings"
	"sync"
	"time"
)

const (
	dotprodHistogramBins = 200
)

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

type Spectrum struct {
	Scan              int
	RT                float64
	nPeaks            int
	Charge            int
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

type Dataset struct {
	ID                     rune
	Filename               string
	ScanNumbersCouldBeRead bool
	RTsCouldBeRead         bool
	RTSorted               bool
	Spectra                []Spectrum
	MzOrder                []MzEntry
	IntensityCutoff        float64
	IntensityTieAllowance  int
	TwoPassFilterActive    bool
	SpectrumCount          int
}

type Parameters struct {
	LibDir                  string
	QueryDir                string
	OutDir                  string
	VerifyPair              string
	Workers                 int
	LoadWorkers             int
	MinBasepeakIntensity    float64
	MinTotalIonCurrent      float64
	MaxScanNumberDifference float64
	MaxRTDifference         float64
	MaxPrecursorDifference  float64
	StartScan               int
	EndScan                 int
	StartRT                 float64
	EndRT                   float64
	Cutoff                  float64
	Scaling                 float64
	Noise                   float64
	Metric                  int
	SpectrumMetric          int
	QC                      int
	BinSize                 float64
	MinPeaks                int
	MinMz                   float64
	MaxMz                   float64
	NBins                   int
	TopN                    int
	TwoPass                 bool
}

type HistogramData struct {
	NrBins       int        `json:"nrBins"`
	DotProdRange [2]float64 `json:"dotProdRange"`
	Count        []int      `json:"count"`
}

type JSONOutput struct {
	CommandLine          string        `json:"commandLine"`
	DatasetA             string        `json:"datasetA"`
	DatasetB             string        `json:"datasetB"`
	SetDistance          interface{}   `json:"setDistance"`
	SetMetric            int           `json:"setMetric"`
	ScanRange            [2]int        `json:"scanRange"`
	MaxScanDiff          float64       `json:"maxScanDiff"`
	MaxMzDiff            float64       `json:"maxMzDiff"`
	ScalingPower         float64       `json:"scalingPower"`
	NoiseThreshold       float64       `json:"noiseThreshold"`
	MinBasepeakIntensity float64       `json:"minBasepeakIntensity"`
	MinTotalIonCurrent   float64       `json:"minTotalIonCurrent"`
	DatasetAQC           int           `json:"datasetAQC"`
	DatasetBQC           int           `json:"datasetBQC"`
	NrGtCutoff           int           `json:"nrGtCutoff"`
	NrComparisons        int           `json:"nrComparisons"`
	MinPeaks             int           `json:"minPeaks"`
	MaxPeaks             int           `json:"maxPeaks"`
	MzRange              [2]float64    `json:"mzRange"`
	MzBinSize            float64       `json:"mzBinSize"`
	NrMzBins             int           `json:"nrMzBins"`
	DotProdHistogram     HistogramData `json:"dotProdHistogram"`
}

func NewParameters() Parameters {
	return Parameters{
		Workers:                 20,
		LoadWorkers:             5,
		MinBasepeakIntensity:    0,
		MinTotalIonCurrent:      0,
		MaxScanNumberDifference: 10000,
		MaxRTDifference:         60,
		MaxPrecursorDifference:  2.05,
		StartScan:               1,
		EndScan:                 1000000,
		StartRT:                 0,
		EndRT:                   100000,
		Cutoff:                  0.8,
		Scaling:                 0.5,
		Noise:                   0,
		Metric:                  2,
		SpectrumMetric:          0,
		QC:                      0,
		BinSize:                 0.2,
		MinPeaks:                20,
		MinMz:                   109,
		MaxMz:                   2000,
		NBins:                   9455,
		TopN:                    -1,
		TwoPass:                 false,
	}
}

func quickSelect(a []float64, left, right, k int) float64 {
	if left == right {
		return a[left]
	}
	pivotIndex := left + rand.Intn(right-left+1)
	pivotIndex = partition(a, left, right, pivotIndex)
	if k == pivotIndex {
		return a[k]
	} else if k < pivotIndex {
		return quickSelect(a, left, pivotIndex-1, k)
	} else {
		return quickSelect(a, pivotIndex+1, right, k)
	}
}

func partition(a []float64, left, right, pivotIndex int) int {
	pivot := a[pivotIndex]
	a[pivotIndex], a[right] = a[right], a[pivotIndex]
	storeIndex := left
	for i := left; i < right; i++ {
		if a[i] >= pivot {
			a[i], a[storeIndex] = a[storeIndex], a[i]
			storeIndex++
		}
	}
	a[storeIndex], a[right] = a[right], a[storeIndex]
	return storeIndex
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

func PreCheckMGF(par *Parameters, dataset *Dataset) error {
	if par.TopN < 0 {
		dataset.IntensityCutoff = 0.0
		dataset.IntensityTieAllowance = 0
		dataset.TwoPassFilterActive = false
		return nil
	}
	if par.TopN == 0 {
		dataset.IntensityCutoff = math.Inf(1)
		dataset.IntensityTieAllowance = 0
		dataset.TwoPassFilterActive = true
		return nil
	}

	file, err := os.Open(dataset.Filename)
	if err != nil {
		return fmt.Errorf("error opening dataset %s: %v", dataset.Filename, err)
	}
	defer file.Close()

	scanner := bufio.NewScanner(file)
	buf := make([]byte, 256*1024)
	scanner.Buffer(buf, 4*1024*1024)

	specStatus := IN_RANGE
	var intensities []float64
	SumIntensity := 0.0

	for scanner.Scan() {
		line := strings.TrimSpace(scanner.Text())
		if line == "" {
			continue
		}
		if line[0] >= '0' && line[0] <= '9' {
			if specStatus == NOT_IN_RANGE {
				continue
			}
			parts := strings.Fields(line)
			if len(parts) >= 2 {
				mz, err1 := strconv.ParseFloat(parts[0], 64)
				intensity, err2 := strconv.ParseFloat(parts[1], 64)
				if err1 == nil && err2 == nil {
					if mz >= par.MinMz && mz <= par.MaxMz {
						SumIntensity += intensity
					}
				}
			}
		} else if strings.HasPrefix(line, "BEGIN") {
			specStatus = IN_RANGE
		} else if strings.HasPrefix(line, "SCANS=") || strings.HasPrefix(line, "###MSMS:") {
			numStr := parseNumber(line)
			if scan, err := strconv.Atoi(numStr); err == nil {
				if scan < par.StartScan || scan > par.EndScan {
					specStatus = NOT_IN_RANGE
				}
			}
		} else if strings.HasPrefix(line, "TITLE=") && strings.Contains(line, "scan=") {
			scanIdx := strings.Index(line, "scan=")
			if scanIdx != -1 {
				numStr := parseNumber(line[scanIdx+5:])
				if scan, err := strconv.Atoi(numStr); err == nil {
					if scan < par.StartScan || scan > par.EndScan {
						specStatus = NOT_IN_RANGE
					}
				}
			}
		} else if strings.HasPrefix(line, "RTINSECONDS=") {
			numStr := parseNumber(line)
			if rt, err := strconv.ParseFloat(numStr, 64); err == nil {
				if rt < par.StartRT || rt > par.EndRT {
					specStatus = NOT_IN_RANGE
				}
			}
		} else if strings.HasPrefix(line, "END") {
			intensities = append(intensities, SumIntensity)
			SumIntensity = 0.0
		}
	}

	intensityCutoff := 0.0
	if len(intensities) > par.TopN {
		intensityCutoff = quickSelect(intensities, 0, len(intensities)-1, par.TopN-1)
		nGreater := 0
		for _, val := range intensities {
			if val > intensityCutoff {
				nGreater++
			}
		}
		dataset.IntensityCutoff = intensityCutoff
		dataset.IntensityTieAllowance = par.TopN - nGreater
		dataset.TwoPassFilterActive = true
	} else {
		dataset.IntensityCutoff = 0.0
		dataset.IntensityTieAllowance = 0
		dataset.TwoPassFilterActive = false
	}
	return scanner.Err()
}

func ScaleNormalizeBinSpectrumSparse(spec *Spectrum, par *Parameters, peaks []Peak, denseScratch []float32) {
	for i := range denseScratch {
		denseScratch[i] = 0
	}

	for k := range peaks {
		intensity := peaks[k].Intensity
		if intensity > par.Noise {
			peaks[k].Intensity = math.Pow(intensity, par.Scaling)
		} else {
			peaks[k].Intensity = 0
		}
	}

	squareSum := 0.0
	for _, peak := range peaks {
		squareSum += peak.Intensity * peak.Intensity
	}
	rootSquareSum := math.Sqrt(squareSum)

	for _, peak := range peaks {
		intensity := peak.Intensity
		if rootSquareSum > 0 {
			intensity /= rootSquareSum
		}
		mz := peak.Mz
		if mz >= par.MinMz && mz < par.MaxMz {
			binIdx := int(math.Round((mz - par.MinMz) / par.BinSize))
			if binIdx >= 0 && binIdx < par.NBins {
				denseScratch[binIdx] += float32(intensity)
			}
		}
	}

	squareSum = 0
	for _, bin := range denseScratch {
		squareSum += float64(bin * bin)
	}
	rootSquareSum = math.Sqrt(squareSum)
	invRoot := float32(rootSquareSum)
	nonZeroCount := 0
	if rootSquareSum > 0 {
		for k := range denseScratch {
			if denseScratch[k] != 0 {
				denseScratch[k] /= invRoot
				if denseScratch[k] != 0 {
					nonZeroCount++
				}
			}
		}
	} else {
		for k := range denseScratch {
			if denseScratch[k] != 0 {
				nonZeroCount++
			}
		}
	}

	if nonZeroCount > 0 {
		bins := make([]SparseBin, 0, nonZeroCount)
		for k, v := range denseScratch {
			if v != 0 {
				bins = append(bins, SparseBin{Idx: uint32(k), Val: v})
			}
		}
		spec.Bins = bins
	} else {
		spec.Bins = nil
	}
	spec.nPeaks = len(peaks)
}

func StoreTopNSpectrum(par *Parameters, dataset *Dataset, spec Spectrum, peaks []Peak, denseScratch []float32, minIdx *int) {
	if par.TwoPass {
		keep := !dataset.TwoPassFilterActive || spec.SumIntensity > dataset.IntensityCutoff
		if !keep && spec.SumIntensity == dataset.IntensityCutoff && dataset.IntensityTieAllowance > 0 {
			dataset.IntensityTieAllowance--
			keep = true
		}
		if keep {
			ScaleNormalizeBinSpectrumSparse(&spec, par, peaks, denseScratch)
			dataset.Spectra = append(dataset.Spectra, spec)
		}
	} else if par.TopN > -1 {
		if len(dataset.Spectra) < par.TopN {
			ScaleNormalizeBinSpectrumSparse(&spec, par, peaks, denseScratch)
			dataset.Spectra = append(dataset.Spectra, spec)
			if dataset.IntensityCutoff == 0 || spec.SumIntensity < dataset.IntensityCutoff {
				dataset.IntensityCutoff = spec.SumIntensity
				*minIdx = len(dataset.Spectra) - 1
			}
		} else if spec.SumIntensity > dataset.IntensityCutoff {
			ScaleNormalizeBinSpectrumSparse(&spec, par, peaks, denseScratch)
			dataset.Spectra[*minIdx] = spec
			dataset.IntensityCutoff = dataset.Spectra[0].SumIntensity
			*minIdx = 0
			for i := 1; i < len(dataset.Spectra); i++ {
				if dataset.Spectra[i].SumIntensity < dataset.IntensityCutoff {
					dataset.IntensityCutoff = dataset.Spectra[i].SumIntensity
					*minIdx = i
				}
			}
		}
	} else {
		ScaleNormalizeBinSpectrumSparse(&spec, par, peaks, denseScratch)
		dataset.Spectra = append(dataset.Spectra, spec)
	}
}

func ReadMGF(par *Parameters, filename string) (*Dataset, error) {
	dataset := &Dataset{Filename: filename}
	if par.TwoPass {
		if err := PreCheckMGF(par, dataset); err != nil {
			return nil, err
		}
	}

	file, err := os.Open(filename)
	if err != nil {
		return nil, fmt.Errorf("error opening dataset %s: %v", filename, err)
	}
	defer file.Close()

	dataset.Spectra = make([]Spectrum, 0, 16384)
	denseScratch := make([]float32, par.NBins)

	scanner := bufio.NewScanner(file)
	buf := make([]byte, 512*1024)
	scanner.Buffer(buf, 8*1024*1024)

	specCount := 0
	minIdx := 0
	specStatus := IN_RANGE
	var spec Spectrum
	peaks := make([]Peak, 0, 512)
	spec.SpecIdx = 0

	for scanner.Scan() {
		line := strings.TrimSpace(scanner.Text())
		if line == "" {
			continue
		}

		if line[0] >= '0' && line[0] <= '9' {
			if specStatus == NOT_IN_RANGE {
				continue
			}
			parts := strings.Fields(line)
			if len(parts) >= 2 {
				mz, err1 := strconv.ParseFloat(parts[0], 64)
				intensity, err2 := strconv.ParseFloat(parts[1], 64)
				if err1 == nil && err2 == nil {
					if mz >= par.MinMz && mz <= par.MaxMz {
						peaks = append(peaks, Peak{Mz: mz, Intensity: intensity})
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
				if scan < par.StartScan || scan > par.EndScan {
					specStatus = NOT_IN_RANGE
				}
				spec.Scan = scan
				dataset.ScanNumbersCouldBeRead = true
			}
		} else if strings.HasPrefix(line, "TITLE=") && strings.Contains(line, "scan=") {
			scanIdx := strings.Index(line, "scan=")
			if scanIdx != -1 {
				numStr := parseNumber(line[scanIdx+5:])
				if scan, err := strconv.Atoi(numStr); err == nil {
					if scan < par.StartScan || scan > par.EndScan {
						specStatus = NOT_IN_RANGE
					}
					spec.Scan = scan
					dataset.ScanNumbersCouldBeRead = true
				}
			}
		} else if strings.HasPrefix(line, "RTINSECONDS=") {
			numStr := parseNumber(line)
			if rt, err := strconv.ParseFloat(numStr, 64); err == nil {
				if rt < par.StartRT || rt > par.EndRT {
					specStatus = NOT_IN_RANGE
				}
				spec.RT = rt
				dataset.RTsCouldBeRead = true
			}
		} else if strings.HasPrefix(line, "PEPMASS=") {
			numStr := parseNumber(line)
			if precursorMz, err := strconv.ParseFloat(numStr, 64); err == nil {
				spec.PrecursorMz = precursorMz
			}
		} else if strings.HasPrefix(line, "CHARGE=") {
			numStr := parseNumber(line)
			if charge, err := strconv.Atoi(numStr); err == nil {
				spec.Charge = charge
			}
		} else if strings.HasPrefix(line, "END") {
			StoreTopNSpectrum(par, dataset, spec, peaks, denseScratch, &minIdx)
			spec = Spectrum{}
			peaks = peaks[:0]
			specCount++
			spec.SpecIdx = specCount
			spec.RT = par.StartRT
			spec.Scan = par.StartScan
		}
	}

	if err := scanner.Err(); err != nil {
		return nil, err
	}

	if par.TopN > -1 && !par.TwoPass {
		sort.Slice(dataset.Spectra, func(i, j int) bool {
			return dataset.Spectra[i].SpecIdx < dataset.Spectra[j].SpecIdx
		})
	}
	dataset.SpectrumCount = specCount

	rtSorted := true
	for i := 1; i < len(dataset.Spectra); i++ {
		if dataset.Spectra[i].RT < dataset.Spectra[i-1].RT {
			rtSorted = false
			break
		}
	}
	dataset.RTSorted = rtSorted

	dataset.MzOrder = make([]MzEntry, 0, len(dataset.Spectra))
	for i := range dataset.Spectra {
		sp := &dataset.Spectra[i]
		if sp.nPeaks < par.MinPeaks || sp.BasepeakIntensity < par.MinBasepeakIntensity || sp.TotalIonCurrent < par.MinTotalIonCurrent {
			continue
		}
		dataset.MzOrder = append(dataset.MzOrder, MzEntry{PrecursorMz: sp.PrecursorMz, RT: sp.RT, SpecPos: i})
	}
	sort.Slice(dataset.MzOrder, func(i, j int) bool {
		return dataset.MzOrder[i].PrecursorMz < dataset.MzOrder[j].PrecursorMz
	})

	return dataset, nil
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

func ComputeDotProdHistogram(par *Parameters, datasetA, datasetB *Dataset,
	dotprodHistogram []int, nComparisons, greaterThanCutoff, sAB *int) {

	// Fast precursor-m/z binary search with inline RT filtering is mathematically identical when:
	// 1. Scan difference never triggers break/continue (!ScanNumbersCouldBeRead && MaxScanDiff >= StartScan)
	// 2. Both A and B have RTs present and B's RTs are monotonic non-decreasing (so sequential break matches global RT cutoff)
	scanIgnored := (!datasetA.ScanNumbersCouldBeRead || !datasetB.ScanNumbersCouldBeRead) &&
		par.MaxScanNumberDifference >= float64(par.StartScan) &&
		par.MaxScanNumberDifference >= 1.0
	useMzIndex := scanIgnored && datasetA.RTsCouldBeRead && datasetB.RTsCouldBeRead && datasetB.RTSorted && len(datasetB.MzOrder) > 0

	useSlidingRT := scanIgnored && datasetA.RTsCouldBeRead && datasetB.RTsCouldBeRead &&
		datasetA.RTSorted && datasetB.RTSorted

	jStart := 0
	nB := len(datasetB.Spectra)
	bMz := datasetB.MzOrder
	nBMz := len(bMz)

	for i := 0; i < len(datasetA.Spectra); i++ {
		A := &datasetA.Spectra[i]

		if A.nPeaks < par.MinPeaks {
			continue
		}
		if A.BasepeakIntensity < par.MinBasepeakIntensity {
			continue
		}
		if A.TotalIonCurrent < par.MinTotalIonCurrent {
			continue
		}

		maxDotProd := 0.0
		if useMzIndex {
			loMz := A.PrecursorMz - par.MaxPrecursorDifference - 1e-6
			hiMz := A.PrecursorMz + par.MaxPrecursorDifference + 1e-6
			pos := sort.Search(nBMz, func(idx int) bool {
				return bMz[idx].PrecursorMz >= loMz
			})
			for k := pos; k < nBMz; k++ {
				entry := bMz[k]
				if entry.PrecursorMz > hiMz {
					break
				}
				if math.Abs(A.RT-entry.RT) > par.MaxRTDifference {
					continue
				}
				if !(math.Abs(entry.PrecursorMz-A.PrecursorMz) < par.MaxPrecursorDifference) {
					continue
				}
				B := &datasetB.Spectra[entry.SpecPos]
				dotProd := sparseDotProduct(A.Bins, B.Bins)

				if math.Abs(dotProd) <= 1.00 {
					if par.SpectrumMetric == 1 {
						dotProd = 1 - 2*(math.Acos(dotProd)/math.Pi)
					}
					histIdx := dotprodHistogramBins/2 + int(math.Floor(dotProd*float64(dotprodHistogramBins/2-1e-9)))
					if histIdx >= 0 && histIdx < dotprodHistogramBins {
						dotprodHistogram[histIdx]++
					}
				}

				(*nComparisons)++
				if dotProd > maxDotProd {
					maxDotProd = dotProd
				}
			}
		} else {
			jInit := 0
			if useSlidingRT {
				minAllowedRT := A.RT - par.MaxRTDifference
				for jStart < nB && datasetB.Spectra[jStart].RT < minAllowedRT {
					jStart++
				}
				jInit = jStart
			}

			for j := jInit; j < nB; j++ {
				B := &datasetB.Spectra[j]

				if B.nPeaks < par.MinPeaks {
					continue
				}
				if B.BasepeakIntensity < par.MinBasepeakIntensity {
					continue
				}
				if B.TotalIonCurrent < par.MinTotalIonCurrent {
					continue
				}

				if math.Abs(float64(A.Scan-B.Scan)) > par.MaxScanNumberDifference {
					if B.Scan > A.Scan {
						break
					}
					continue
				}

				if math.Abs(A.RT-B.RT) > par.MaxRTDifference {
					if B.RT > A.RT {
						break
					}
					continue
				}

				if math.Abs(B.PrecursorMz-A.PrecursorMz) < par.MaxPrecursorDifference {
					dotProd := sparseDotProduct(A.Bins, B.Bins)

					if math.Abs(dotProd) <= 1.00 {
						if par.SpectrumMetric == 1 {
							dotProd = 1 - 2*(math.Acos(dotProd)/math.Pi)
						}
						histIdx := dotprodHistogramBins/2 + int(math.Floor(dotProd*float64(dotprodHistogramBins/2-1e-9)))
						if histIdx >= 0 && histIdx < dotprodHistogramBins {
							dotprodHistogram[histIdx]++
						}
					}

					(*nComparisons)++
					if dotProd > maxDotProd {
						maxDotProd = dotProd
					}
				}
			}
		}

		if maxDotProd > par.Cutoff {
			(*greaterThanCutoff)++
			(*sAB)++
		}
	}
}

func CompareAndWriteJSON(basePar Parameters, datasetA, datasetB *Dataset, outJSONPath string) error {
	par := basePar
	if !datasetA.ScanNumbersCouldBeRead || !datasetB.ScanNumbersCouldBeRead {
		par.MaxScanNumberDifference = 10000
	}
	if !datasetA.RTsCouldBeRead || !datasetB.RTsCouldBeRead {
		par.MaxRTDifference = 60
	}

	dotprodHistogram := make([]int, dotprodHistogramBins)
	var nComparisons, greaterThanCutoff, sAB, sBA int

	ComputeDotProdHistogram(&par, datasetA, datasetB, dotprodHistogram, &nComparisons, &greaterThanCutoff, &sAB)
	ComputeDotProdHistogram(&par, datasetB, datasetA, dotprodHistogram, &nComparisons, &greaterThanCutoff, &sBA)

	var setDistance interface{}
	sizeA := len(datasetA.Spectra)
	sizeB := len(datasetB.Spectra)

	switch par.Metric {
	case 0:
		if greaterThanCutoff > 0 {
			setDistance = float64(nComparisons) / 2.0 / float64(greaterThanCutoff)
		} else {
			setDistance = "INF"
		}
	case 1:
		if greaterThanCutoff > 0 {
			setDistance = float64(sizeA+sizeB) / float64(greaterThanCutoff)
		} else {
			setDistance = "INF"
		}
	case 2:
		if sizeA == 0 || sizeB == 0 {
			setDistance = "INF"
		} else if (sAB + sBA) > 0 {
			setDistance = 1.0/(float64(sAB)/float64(2*sizeA)+float64(sBA)/float64(2*sizeB)) - 1.0
		} else {
			setDistance = (4.0*float64(sizeA)*float64(sizeB))/float64(sizeA+sizeB) - 1.0
		}
	}

	output := JSONOutput{
		CommandLine:          strings.Join(os.Args, " "),
		DatasetA:             datasetA.Filename,
		DatasetB:             datasetB.Filename,
		SetDistance:          setDistance,
		SetMetric:            par.Metric,
		ScanRange:            [2]int{par.StartScan, par.EndScan},
		MaxScanDiff:          par.MaxScanNumberDifference,
		MaxMzDiff:            par.MaxPrecursorDifference,
		ScalingPower:         par.Scaling,
		NoiseThreshold:       par.Noise,
		MinBasepeakIntensity: par.MinBasepeakIntensity,
		MinTotalIonCurrent:   par.MinTotalIonCurrent,
		NrGtCutoff:           greaterThanCutoff,
		NrComparisons:        nComparisons,
		MinPeaks:             par.MinPeaks,
		MaxPeaks:             0,
		MzRange:              [2]float64{par.MinMz, par.MaxMz},
		MzBinSize:            par.BinSize,
		NrMzBins:             par.NBins,
		DotProdHistogram: HistogramData{
			NrBins:       dotprodHistogramBins,
			DotProdRange: [2]float64{-1.0, 1.0},
			Count:        dotprodHistogram,
		},
	}

	if par.QC == 0 {
		output.DatasetAQC = datasetA.SpectrumCount
		output.DatasetBQC = datasetB.SpectrumCount
	}

	tmpPath := outJSONPath + ".tmp"
	file, err := os.Create(tmpPath)
	if err != nil {
		return err
	}
	encoder := json.NewEncoder(file)
	encoder.SetIndent("", "\t")
	encodeErr := encoder.Encode(output)
	closeErr := file.Close()
	if encodeErr != nil {
		os.Remove(tmpPath)
		return encodeErr
	}
	if closeErr != nil {
		os.Remove(tmpPath)
		return closeErr
	}
	return os.Rename(tmpPath, outJSONPath)
}

func computeNBins(par *Parameters) {
	if math.Floor((par.MaxMz-par.MinMz)/par.BinSize) == (par.MaxMz-par.MinMz)/par.BinSize {
		par.NBins = int((par.MaxMz - par.MinMz) / par.BinSize)
	} else {
		par.NBins = int((par.MaxMz-par.MinMz)/par.BinSize) + 1
	}
}

func isValidJSON(path string) bool {
	b, err := os.ReadFile(path)
	if err != nil || len(b) == 0 {
		return false
	}
	var dummy JSONOutput
	return json.Unmarshal(b, &dummy) == nil && dummy.DatasetA != "" && dummy.DatasetB != ""
}

func stemOf(path string) string {
	base := filepath.Base(path)
	return strings.TrimSuffix(base, filepath.Ext(base))
}

func main() {
	par := NewParameters()
	var scanRange, rtRange, intensityRange string

	flag.StringVar(&par.LibDir, "lib-dir", "", "Directory of library .mgf files")
	flag.StringVar(&par.QueryDir, "query-dir", "", "Directory of query .mgf files (or single query via -query-file)")
	querySingle := flag.String("query-file", "", "Optional single query .mgf file instead of scanning -query-dir")
	flag.StringVar(&par.OutDir, "out-dir", "", "Output directory for JSON results")
	flag.StringVar(&par.VerifyPair, "verify-pair", "", "Single pair verification: A.mgf,B.mgf,out.json")
	flag.IntVar(&par.Workers, "workers", par.Workers, "Compute goroutines")
	flag.IntVar(&par.LoadWorkers, "load-workers", par.LoadWorkers, "MGF loader goroutines")
	flag.Float64Var(&par.Cutoff, "c", par.Cutoff, "Score cutoff")
	flag.Float64Var(&par.Scaling, "s", par.Scaling, "Scaling power")
	flag.Float64Var(&par.Noise, "n", par.Noise, "Noise threshold")
	flag.Float64Var(&par.MaxScanNumberDifference, "w", par.MaxScanNumberDifference, "Max scan difference")
	flag.Float64Var(&par.MaxRTDifference, "r", par.MaxRTDifference, "Max RT difference")
	flag.Float64Var(&par.MaxPrecursorDifference, "p", par.MaxPrecursorDifference, "Max precursor difference")
	flag.IntVar(&par.Metric, "d", par.Metric, "Distance metric (0, 1, or 2)")
	flag.IntVar(&par.SpectrumMetric, "f", par.SpectrumMetric, "Spectrum metric")
	flag.IntVar(&par.QC, "q", par.QC, "QC measure")
	flag.Float64Var(&par.BinSize, "b", par.BinSize, "Bin size")
	flag.IntVar(&par.MinPeaks, "I", par.MinPeaks, "Minimum peaks")
	flag.Float64Var(&par.MinMz, "L", par.MinMz, "Minimum m/z")
	flag.Float64Var(&par.MaxMz, "U", par.MaxMz, "Maximum m/z")
	flag.IntVar(&par.TopN, "N", par.TopN, "Top N spectra")
	flag.BoolVar(&par.TwoPass, "two-pass", false, "Use two-pass processing")
	flag.StringVar(&scanRange, "W", "", "Scan range (start,end)")
	flag.StringVar(&rtRange, "R", "", "RT range (start,end)")
	flag.StringVar(&intensityRange, "m", "", "Minimum intensity (basepeak,total)")
	flag.Parse()

	if scanRange != "" {
		parts := strings.Split(scanRange, ",")
		if len(parts) == 2 {
			if v, err := strconv.Atoi(parts[0]); err == nil {
				par.StartScan = v
			}
			if v, err := strconv.Atoi(parts[1]); err == nil {
				par.EndScan = v
			}
		}
	}
	if rtRange != "" {
		parts := strings.Split(rtRange, ",")
		if len(parts) == 2 {
			if v, err := strconv.ParseFloat(parts[0], 64); err == nil {
				par.StartRT = v
			}
			if v, err := strconv.ParseFloat(parts[1], 64); err == nil {
				par.EndRT = v
			}
		}
	}
	if intensityRange != "" {
		parts := strings.Split(intensityRange, ",")
		if len(parts) == 2 {
			if v, err := strconv.ParseFloat(parts[0], 64); err == nil {
				par.MinBasepeakIntensity = v
			}
			if v, err := strconv.ParseFloat(parts[1], 64); err == nil {
				par.MinTotalIonCurrent = v
			}
		}
	}

	computeNBins(&par)

	if par.VerifyPair != "" {
		parts := strings.Split(par.VerifyPair, ",")
		if len(parts) != 3 {
			fmt.Fprintf(os.Stderr, "Invalid -verify-pair format, expected A,B,out\n")
			os.Exit(1)
		}
		aPath, bPath, outPath := parts[0], parts[1], parts[2]
		if err := os.MkdirAll(filepath.Dir(outPath), 0755); err != nil {
			fmt.Fprintf(os.Stderr, "Error creating out dir: %v\n", err)
			os.Exit(1)
		}
		t0 := time.Now()
		dsA, err := ReadMGF(&par, aPath)
		if err != nil {
			fmt.Fprintf(os.Stderr, "Error reading A: %v\n", err)
			os.Exit(1)
		}
		var dsB *Dataset
		if aPath == bPath {
			dsB = dsA
		} else {
			dsB, err = ReadMGF(&par, bPath)
			if err != nil {
				fmt.Fprintf(os.Stderr, "Error reading B: %v\n", err)
				os.Exit(1)
			}
		}
		if err := CompareAndWriteJSON(par, dsA, dsB, outPath); err != nil {
			fmt.Fprintf(os.Stderr, "Error comparing/writing JSON: %v\n", err)
			os.Exit(1)
		}
		fmt.Printf("verify-pair done in %.2fs -> %s\n", time.Since(t0).Seconds(), outPath)
		return
	}

	if par.LibDir == "" || (par.QueryDir == "" && *querySingle == "") || par.OutDir == "" {
		fmt.Fprintf(os.Stderr, "Must provide -lib-dir, -query-dir (or -query-file), and -out-dir\n")
		os.Exit(1)
	}
	if err := os.MkdirAll(par.OutDir, 0755); err != nil {
		fmt.Fprintf(os.Stderr, "Error creating out-dir: %v\n", err)
		os.Exit(1)
	}

	libEntries, err := os.ReadDir(par.LibDir)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error reading lib-dir: %v\n", err)
		os.Exit(1)
	}
	var libPaths []string
	for _, e := range libEntries {
		if !e.IsDir() && strings.EqualFold(filepath.Ext(e.Name()), ".mgf") {
			libPaths = append(libPaths, filepath.Join(par.LibDir, e.Name()))
		}
	}
	sort.Strings(libPaths)

	var queryPaths []string
	if *querySingle != "" {
		queryPaths = append(queryPaths, *querySingle)
	} else {
		qEntries, err := os.ReadDir(par.QueryDir)
		if err != nil {
			fmt.Fprintf(os.Stderr, "Error reading query-dir: %v\n", err)
			os.Exit(1)
		}
		for _, e := range qEntries {
			if !e.IsDir() && strings.EqualFold(filepath.Ext(e.Name()), ".mgf") {
				queryPaths = append(queryPaths, filepath.Join(par.QueryDir, e.Name()))
			}
		}
		sort.Strings(queryPaths)
	}

	if len(libPaths) == 0 || len(queryPaths) == 0 {
		fmt.Fprintf(os.Stderr, "Empty lib (%d) or query (%d) MGF list\n", len(libPaths), len(queryPaths))
		os.Exit(1)
	}

	tStart := time.Now()
	fmt.Printf("Loading %d library MGFs using %d loaders...\n", len(libPaths), par.LoadWorkers)
	libs := make([]*Dataset, len(libPaths))
	libErrs := make([]error, len(libPaths))
	libCh := make(chan int, len(libPaths))
	for i := range libPaths {
		libCh <- i
	}
	close(libCh)

	var libWg sync.WaitGroup
	for w := 0; w < par.LoadWorkers; w++ {
		libWg.Add(1)
		go func() {
			defer libWg.Done()
			for idx := range libCh {
				ds, e := ReadMGF(&par, libPaths[idx])
				libs[idx] = ds
				libErrs[idx] = e
			}
		}()
	}
	libWg.Wait()

	for i, e := range libErrs {
		if e != nil {
			fmt.Fprintf(os.Stderr, "Failed loading library %s: %v\n", libPaths[i], e)
			os.Exit(1)
		}
	}
	fmt.Printf("Loaded %d library MGFs in %.1fs\n", len(libs), time.Since(tStart).Seconds())

	type pairTask struct {
		qIdx   int
		dsA    *Dataset
		lIdx   int
		out    string
		qDone  *sync.WaitGroup
	}

	taskCh := make(chan pairTask, par.Workers*4)
	var computeErrMu sync.Mutex
	var computeErr error

	var compWg sync.WaitGroup
	for w := 0; w < par.Workers; w++ {
		compWg.Add(1)
		go func() {
			defer compWg.Done()
			for task := range taskCh {
				if err := CompareAndWriteJSON(par, task.dsA, libs[task.lIdx], task.out); err != nil {
					computeErrMu.Lock()
					if computeErr == nil {
						computeErr = fmt.Errorf("%s vs %s: %v", task.dsA.Filename, libs[task.lIdx].Filename, err)
					}
					computeErrMu.Unlock()
				}
				task.qDone.Done()
			}
		}()
	}

	// Stream queries with bounded loader semaphore so at most ~loadWorkers queries live in RAM
	loadSem := make(chan struct{}, par.LoadWorkers)
	var qWg sync.WaitGroup
	var logMu sync.Mutex
	doneQueries := 0
	totalQueries := len(queryPaths)

	for qi, qp := range queryPaths {
		qStem := stemOf(qp)
		// Check which library pairs still need computation for idempotency
		var pendingLibs []int
		var outPaths []string
		for li, lp := range libPaths {
			lStem := stemOf(lp)
			outPath := filepath.Join(par.OutDir, fmt.Sprintf("%s__vs__%s.json", qStem, lStem))
			if !isValidJSON(outPath) {
				pendingLibs = append(pendingLibs, li)
				outPaths = append(outPaths, outPath)
			}
		}

		if len(pendingLibs) == 0 {
			logMu.Lock()
			doneQueries++
			fmt.Printf("[Query %d/%d] %s skipped (all %d JSONs exist)\n", doneQueries, totalQueries, qStem, len(libPaths))
			logMu.Unlock()
			continue
		}

		loadSem <- struct{}{}
		qWg.Add(1)
		go func(qIdx int, qPath, qStem string, pLibs []int, oPaths []string) {
			defer qWg.Done()
			tq := time.Now()
			dsA, err := ReadMGF(&par, qPath)
			if err != nil {
				<-loadSem
				computeErrMu.Lock()
				if computeErr == nil {
					computeErr = fmt.Errorf("load query %s: %v", qPath, err)
				}
				computeErrMu.Unlock()
				return
			}

			var pairWg sync.WaitGroup
			pairWg.Add(len(pLibs))
			for k, li := range pLibs {
				taskCh <- pairTask{
					qIdx:  qIdx,
					dsA:   dsA,
					lIdx:  li,
					out:   oPaths[k],
					qDone: &pairWg,
				}
			}
			pairWg.Wait()
			dsA = nil
			<-loadSem

			logMu.Lock()
			doneQueries++
			fmt.Printf("[Query %d/%d] %s compared against %d libs in %.1fs (total elapsed %.1fs)\n",
				doneQueries, totalQueries, qStem, len(pLibs), time.Since(tq).Seconds(), time.Since(tStart).Seconds())
			logMu.Unlock()
		}(qi, qp, qStem, pendingLibs, outPaths)
	}

	qWg.Wait()
	close(taskCh)
	compWg.Wait()

	if computeErr != nil {
		fmt.Fprintf(os.Stderr, "Batch failed: %v\n", computeErr)
		os.Exit(1)
	}
	fmt.Printf("All %d queries x %d libraries finished cleanly in %.1fs\n",
		len(queryPaths), len(libPaths), time.Since(tStart).Seconds())
}
