// SPDX-License-Identifier: MIT
const test = require('node:test');
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');

const enrichment = require('../src/enrichment.js');
const {
    fisherExactTest,
    benjaminiHochberg,
    computeLibraryEnrichment,
    enrichmentToTSV,
} = enrichment;
const { createEnrichmentRunner } = require('../src/enrichment-runner.js');

test('Substack / Wikipedia / R fisher.test example: fisherExactTest(1, 9, 11, 3)', () => {
    // R: fisher.test(rbind(c(1, 9), c(11, 3)), alternative = "less")$p.value == 0.001379728
    const res = fisherExactTest(1, 9, 11, 3);
    assert.ok(Math.abs(res.pPoint - 0.0013460761879) < 1e-9, `pPoint=${res.pPoint}`);
    assert.ok(Math.abs(res.pLess - 0.00137972809) < 1e-9, `pLess=${res.pLess}`);
    assert.ok(res.pGreater > 0.99, `expected non-enriched right tail, got pGreater=${res.pGreater}`);
});

test('Right-tail enrichment and two-sided exactness: fisherExactTest(9, 1, 3, 11)', () => {
    const res = fisherExactTest(9, 1, 3, 11);
    assert.ok(Math.abs(res.pGreater - 0.00137972809) < 1e-9, `pGreater=${res.pGreater}`);
    assert.ok(Math.abs(res.pTwoSided - 2 * 0.00137972809) < 1e-9, `pTwoSided=${res.pTwoSided}`);
    assert.equal(res.oddsRatio, 33);
    assert.ok(res.foldEnrichment > 1.5);
});

test('Large LC-MS/MS count stability (N > 200,000)', () => {
    const res = fisherExactTest(5000, 15000, 10000, 180000);
    for (const key of ['pPoint', 'pLess', 'pGreater', 'pTwoSided']) {
        assert.ok(Number.isFinite(res[key]), `${key} should be finite`);
        assert.ok(res[key] >= 0 && res[key] <= 1, `${key}=${res[key]} out of [0,1]`);
    }
    assert.ok(res.pGreater < 1e-100, `expected strong enrichment p < 1e-100, got ${res.pGreater}`);
    assert.ok(res.foldEnrichment > 3.0);
    assert.ok(res.oddsRatio > 5.0);
});

test('Benjamini-Hochberg FDR adjustment', () => {
    const pVals = [0.001, 0.01, 0.04, 0.5];
    const fdr = benjaminiHochberg(pVals);
    const expected = [0.004, 0.02, 0.16 / 3, 0.5];
    assert.equal(fdr.length, expected.length);
    for (let i = 0; i < expected.length; i++) {
        assert.ok(Math.abs(fdr[i] - expected[i]) < 1e-12, `idx ${i}: ${fdr[i]} != ${expected[i]}`);
    }

    // Preserves input order even when p-values are unsorted
    const shuffled = benjaminiHochberg([0.5, 0.04, 0.001, 0.01]);
    assert.ok(Math.abs(shuffled[0] - 0.5) < 1e-12);
    assert.ok(Math.abs(shuffled[1] - 0.16 / 3) < 1e-12);
    assert.ok(Math.abs(shuffled[2] - 0.004) < 1e-12);
    assert.ok(Math.abs(shuffled[3] - 0.02) < 1e-12);
});

test('computeLibraryEnrichment and enrichmentToTSV on multi-species and single-species libraries', () => {
    const multi = computeLibraryEnrichment([
        { species: 'Salmo_salar', distance: 0.05, similarity: 0.9524, matched: 90, total: 100, comparisons: 500, sampleCount: 2 },
        { species: 'Gadus_morhua', distance: 1.5, similarity: 0.4, matched: 10, total: 100, comparisons: 500, sampleCount: 2 },
        { species: 'Bos_taurus', distance: 4.0, similarity: 0.2, matched: 5, total: 100, comparisons: 500, sampleCount: 1 },
    ]);

    assert.equal(multi.length, 3);
    assert.ok(multi[0].enrichment.pGreater < 1e-20);
    assert.ok(multi[0].enrichment.fdrGreater < 1e-20);
    assert.ok(multi[0].enrichment.foldEnrichment > 2.0);
    assert.ok(multi[0].enrichment.negLog10P > 20);
    assert.ok(multi[2].enrichment.pGreater > 0.9);

    const tsv = enrichmentToTSV(multi);
    const lines = tsv.trim().split('\n');
    assert.equal(lines.length, 4);
    assert.ok(lines[0].startsWith('species\tsamples\tdistance\tsimilarity\tmatched_a\tunmatched_b\tbg_matched_c\tbg_unmatched_d\tfold_enrichment\todds_ratio\todds_ratio_ha\t'));
    assert.ok(lines[1].startsWith('Salmo_salar\t2\t'));

    // Single-species edge case (c = 0, d = 0) should not produce NaN
    const single = computeLibraryEnrichment([
        { species: 'Only_one', distance: 0.1, similarity: 0.9091, matched: 5, total: 10, comparisons: 10, sampleCount: 1 },
    ]);
    assert.equal(single.length, 1);
    assert.equal(single[0].enrichment.pGreater, 1.0);
    assert.equal(single[0].enrichment.fdrGreater, 1.0);
});

test('Exact Odds Ratio preserves Inf while OR (HA) applies Haldane-Anscombe (+0.5) on zero cells', () => {
    // Matches run_A.mgf 2x2 table: a=7, b=0, c=14, d=7
    const zeroUnmatched = fisherExactTest(7, 0, 14, 7);
    assert.equal(zeroUnmatched.oddsRatio, Infinity);
    assert.ok(Math.abs(zeroUnmatched.oddsRatioHA - (7.5 * 7.5) / (0.5 * 14.5)) < 1e-12);
    assert.equal(zeroUnmatched.oddsRatioHA.toFixed(2), '7.76');
    assert.ok(Math.abs(zeroUnmatched.pGreater - 0.09820614) < 1e-6);

    // Non-zero cells: OR (HA) equals exact Odds Ratio
    const allNonZero = fisherExactTest(7, 1, 14, 6);
    assert.equal(allNonZero.oddsRatio, 3);
    assert.equal(allNonZero.oddsRatioHA, 3);

    // Zero matched cell: OR is 0, OR (HA) is positive finite
    const zeroMatched = fisherExactTest(0, 8, 33, 5);
    assert.equal(zeroMatched.oddsRatio, 0);
    assert.ok(Number.isFinite(zeroMatched.oddsRatioHA) && zeroMatched.oddsRatioHA > 0);
});

test('Top-N capped totals and Infinity distance / 0 similarity edge case produce no NaNs', () => {
    const res = computeLibraryEnrichment([
        { species: 'Hit_TopN', distance: 0.25, similarity: 0.8, matched: 12, total: 20, comparisons: 100, sampleCount: 1 },
        { species: 'Inf_Dist', distance: Infinity, similarity: 0, matched: 0, total: 20, comparisons: 0, sampleCount: 1 },
    ]);
    assert.equal(res.length, 2);
    assert.equal(res[1].distance, Infinity);
    assert.equal(res[1].similarity, 0);
    assert.ok(Number.isFinite(res[0].enrichment.pGreater));
    assert.ok(Number.isFinite(res[1].enrichment.pGreater));
    const tsv = enrichmentToTSV(res);
    assert.ok(!tsv.includes('NaN'), `unexpected NaN in TSV:\n${tsv}`);
    assert.ok(tsv.includes('Inf_Dist\t1\tInf\t0\t'));
});

function loadS2SComparisons2Distance() {
    const s2sSrcPath = path.join(__dirname, '..', 'src', 'main-spectra2species.js');
    const src = fs.readFileSync(s2sSrcPath, 'utf8');
    const sandbox = {
        require: (mod) => {
            if (mod === 'electron') {
                return { BrowserWindow: {}, ipcMain: { on: () => {} }, dialog: {} };
            }
            if (mod === './main-common.js') {
                return {
                    llog: () => {}, elog: () => {}, setActivity: () => {}, buildCmdArgs: () => [],
                    getHashName: () => ({}), getCPUCount: () => 1, safeWindowSend: () => {},
                    isWindowValid: () => true, cleanupWindowResources: () => {},
                    addActiveProcess: () => {}, removeActiveProcess: () => {},
                    compareDirName: 'compareresult', getLogFilePath: () => '',
                };
            }
            if (mod === './parallelization-manager.js') return { getParallelizationManager: () => ({}) };
            if (mod === './enrichment.js') return enrichment;
            if (mod === './enrichment-runner.js') return { createEnrichmentRunner };
            if (mod === './sample2species.js') return require('../src/sample2species.js');
            return require(mod);
        },
        exports: {},
        module: { exports: {} },
        __dirname: path.dirname(s2sSrcPath),
        process, console, Set, Map, Object, Array, Number, Math, JSON, Error,
    };
    vm.runInNewContext(src + '\nexports._comparisons2Distance = comparisons2Distance;', sandbox);
    return sandbox.exports._comparisons2Distance;
}

test('Eligible compared counts (datasetACompared/datasetBCompared) take precedence over QC counts', () => {
    const comparisons2Distance = loadS2SComparisons2Distance();
    const query = '/data/query.mgf';
    const s2s = { 'eligible.mgf': 'Species_Eligible', 'legacy.mgf': 'Species_Legacy' };
    const distMap = comparisons2Distance(query, [
        {
            sample1: query,
            sample2: '/data/eligible.mgf',
            distance: 0.25,
            nrGtCutoff: 10,
            nrComparisons: 50,
            datasetAQC: 1000,
            datasetBQC: 1000,
            datasetACompared: 40,
            datasetBCompared: 60,
        },
        {
            sample1: query,
            sample2: '/data/legacy.mgf',
            distance: 1.0,
            nrGtCutoff: 5,
            nrComparisons: 50,
            datasetAQC: 100,
            datasetBQC: 80,
        },
    ], s2s, null, 50);

    assert.equal(distMap.length, 2);
    assert.equal(distMap[0].species, 'Species_Eligible');
    assert.equal(distMap[0].enrichment.a + distMap[0].enrichment.b, 100);
    assert.equal(distMap[1].species, 'Species_Legacy');
    assert.equal(distMap[1].enrichment.a + distMap[1].enrichment.b, 100);
});

test('createEnrichmentRunner runs off main thread, coalesces bursts, and resolves final snapshot', async () => {
    const streamed = [];
    const runner = createEnrichmentRunner({
        onResult: (res) => streamed.push(res),
    });

    const finalInput = [
        { species: 'Salmo_salar', distance: 0.05, similarity: 0.9524, matched: 90, total: 100, comparisons: 500, sampleCount: 1 },
        { species: 'Gadus_morhua', distance: 1.5, similarity: 0.4, matched: 10, total: 100, comparisons: 500, sampleCount: 1 },
    ];

    try {
        for (let i = 1; i <= 20; i++) {
            runner.schedule([
                { species: `Cat_${i}`, distance: 0.1 * i, similarity: 0.5, matched: i, total: 50, comparisons: 100, sampleCount: 1 },
                { species: 'Bg', distance: 2.0, similarity: 0.3, matched: 2, total: 50, comparisons: 100, sampleCount: 1 },
            ]);
        }

        const finalResult = await runner.computeFinal(finalInput);
        const expected = computeLibraryEnrichment(finalInput);
        assert.deepEqual(finalResult, expected);
        assert.ok(runner.getStats().dispatches <= 3, `expected coalesced <=3 dispatches, got ${runner.getStats().dispatches}`);
    } finally {
        await runner.terminate();
    }
});
