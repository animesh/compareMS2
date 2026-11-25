// SPDX-License-Identifier: MIT
const test = require('node:test');
const assert = require('node:assert/strict');
const fs = require('node:fs');
const os = require('node:os');
const path = require('node:path');
const vm = require('node:vm');
const { execFileSync } = require('node:child_process');

const enrichment = require('../src/enrichment.js');
const {
    sampleBaseName,
    parseSample2SpeciesContent,
    readSample2Species,
} = require('../src/sample2species.js');

function writeTempMapping(dir, name, content) {
    const filePath = path.join(dir, name);
    fs.writeFileSync(filePath, content, 'utf8');
    return filePath;
}

function loadComparisons2Distance() {
    const s2sSrcPath = path.join(__dirname, '..', 'src', 'main-spectra2species.js');
    const src = fs.readFileSync(s2sSrcPath, 'utf8');
    const sandbox = {
        require: (mod) => {
            if (mod === 'electron') {
                return { BrowserWindow: {}, ipcMain: { on: () => {} }, dialog: {} };
            }
            if (mod === './main-common.js') {
                return {
                    llog: () => {},
                    elog: () => {},
                    setActivity: () => {},
                    buildCmdArgs: () => [],
                    getHashName: () => ({}),
                    getCPUCount: () => 1,
                    safeWindowSend: () => {},
                    isWindowValid: () => true,
                    cleanupWindowResources: () => {},
                    addActiveProcess: () => {},
                    removeActiveProcess: () => {},
                    compareDirName: 'compareresult',
                    getLogFilePath: () => '',
                };
            }
            if (mod === './parallelization-manager.js') {
                return { getParallelizationManager: () => ({}) };
            }
            if (mod === './enrichment.js') {
                return enrichment;
            }
            if (mod === './enrichment-runner.js') {
                return require('../src/enrichment-runner.js');
            }
            if (mod === './sample2species.js') {
                return { readSample2Species };
            }
            return require(mod);
        },
        exports: {},
        module: { exports: {} },
        __dirname: path.dirname(s2sSrcPath),
        process,
        console,
        Set,
        Map,
        Object,
        Array,
        Number,
        Math,
        JSON,
        Error,
    };
    vm.runInNewContext(src + '\nexports._comparisons2Distance = comparisons2Distance;', sandbox);
    return sandbox.exports._comparisons2Distance;
}

test('Clean 2-column LF and CRLF mapping files map all sample basenames', () => {
    const dir = fs.mkdtempSync(path.join(os.tmpdir(), 's2s-clean-'));
    try {
        const samples = ['s1.mgf', 's2.mgf', 's3.mgf'];
        const lfPath = writeTempMapping(dir, 'lf.txt', 's1.mgf\tGadus morhua\ns2.mgf\tSalmo salar\ns3.mgf\tClupea harengus\n');
        const crlfPath = writeTempMapping(dir, 'crlf.txt', 's1.mgf\tGadus morhua\r\ns2.mgf\tSalmo salar\r\ns3.mgf\tClupea harengus\r\n');

        const expected = {
            's1.mgf': 'Gadus morhua',
            's2.mgf': 'Salmo salar',
            's3.mgf': 'Clupea harengus',
        };
        assert.deepEqual(readSample2Species(lfPath, samples), expected);
        assert.deepEqual(readSample2Species(crlfPath, samples), expected);
    } finally {
        fs.rmSync(dir, { recursive: true, force: true });
    }
});

test('Mixed trailing tabs and 3+ metadata columns are mapped instead of left as filenames', () => {
    const dir = fs.mkdtempSync(path.join(os.tmpdir(), 's2s-cols-'));
    try {
        const samples = ['s1.mgf', 's2.mgf', 's3.mgf', 's4.mgf'];
        const mapPath = writeTempMapping(
            dir,
            'mixed.txt',
            's1.mgf\tGadus morhua\r\n' +
            's2.mgf\tSalmo salar\t\r\n' +
            's3.mgf\tClupea harengus\tmuscle\trep1\r\n' +
            's4.mgf\tScomber scombrus\t\t\r\n'
        );

        assert.deepEqual(readSample2Species(mapPath, samples), {
            's1.mgf': 'Gadus morhua',
            's2.mgf': 'Salmo salar',
            's3.mgf': 'Clupea harengus',
            's4.mgf': 'Scomber scombrus',
        });
    } finally {
        fs.rmSync(dir, { recursive: true, force: true });
    }
});

test('Consecutive alignment tabs, leading tabs, UTF-8 BOM, and CR-only endings work cleanly', () => {
    const dir = fs.mkdtempSync(path.join(os.tmpdir(), 's2s-align-'));
    try {
        const samples = ['s1.mgf', 's2.mgf', 's3.mgf', 's4.mgf'];
        const mapPath = writeTempMapping(
            dir,
            'cr_bom.txt',
            '\uFEFFs1.mgf\tGadus morhua\r' +
            '\ts2.mgf\t\tSalmo salar\r' +
            's3.mgf\t\t\tClupea harengus\tnotes\r' +
            's4.mgf\tScomber scombrus'
        );

        assert.deepEqual(readSample2Species(mapPath, samples), {
            's1.mgf': 'Gadus morhua',
            's2.mgf': 'Salmo salar',
            's3.mgf': 'Clupea harengus',
            's4.mgf': 'Scomber scombrus',
        });
    } finally {
        fs.rmSync(dir, { recursive: true, force: true });
    }
});

test('Unused entries are pruned and species names matching sample names cause no key deletion', () => {
    const dir = fs.mkdtempSync(path.join(os.tmpdir(), 's2s-unused-'));
    try {
        const samples = ['a.mgf', 'b.mgf'];
        const mapPath = writeTempMapping(
            dir,
            'collide.txt',
            'a.mgf\tb.mgf\n' +
            'b.mgf\tSalmo salar\n' +
            'unused.mgf\tUnused Species\n'
        );

        const mapped = readSample2Species(mapPath, samples);
        assert.deepEqual(mapped, {
            'a.mgf': 'b.mgf',
            'b.mgf': 'Salmo salar',
        });
        assert.equal(Object.prototype.hasOwnProperty.call(mapped, 'unused.mgf'), false);
    } finally {
        fs.rmSync(dir, { recursive: true, force: true });
    }
});

test('Empty species column and missing/null mapping paths fall back to sample basename without warnings', () => {
    const dir = fs.mkdtempSync(path.join(os.tmpdir(), 's2s-fallback-'));
    try {
        const samples = ['s1.mgf', 's2.mgf', 's3.mgf'];
        const mapPath = writeTempMapping(
            dir,
            'empty_col.txt',
            's1.mgf\tGadus morhua\ns2.mgf\t\ns3.mgf\t   \n'
        );

        assert.deepEqual(readSample2Species(mapPath, samples), {
            's1.mgf': 'Gadus morhua',
            's2.mgf': 's2.mgf',
            's3.mgf': 's3.mgf',
        });

        const unmapped = { 's1.mgf': 's1.mgf', 's2.mgf': 's2.mgf', 's3.mgf': 's3.mgf' };
        assert.deepEqual(readSample2Species(null, samples), unmapped);
        assert.deepEqual(readSample2Species(undefined, samples), unmapped);
        assert.deepEqual(readSample2Species('', samples), unmapped);
        assert.deepEqual(readSample2Species(path.join(dir, 'does_not_exist.txt'), samples), unmapped);
    } finally {
        fs.rmSync(dir, { recursive: true, force: true });
    }
});

test('Path prefixes, case-insensitive fallback, exact-case precedence, and header/stem safety', () => {
    const { exactMap, lowerMap } = parseSample2SpeciesContent(
        'C:\\data\\raw\\Sample1.mgf\tGadus morhua\n' +
        '/tmp/libs/sample2.mgf\tSalmo salar\n' +
        'ExactCase.mgf\tExact Species\n' +
        'exactcase.mgf\tLower Species\n' +
        's4\tHeaderOrStemOnly\n'
    );
    assert.equal(sampleBaseName('C:\\data\\raw\\Sample1.mgf'), 'Sample1.mgf');
    assert.equal(exactMap.get('sample2.mgf'), 'Salmo salar');
    assert.equal(lowerMap.get('sample1.mgf'), 'Gadus morhua');

    const dir = fs.mkdtempSync(path.join(os.tmpdir(), 's2s-case-'));
    try {
        const mapPath = writeTempMapping(
            dir,
            'paths_case.txt',
            'C:\\data\\raw\\sample1.mgf\tGadus morhua\n' +
            '/tmp/libs/Sample2.mgf\tSalmo salar\n' +
            'ExactCase.mgf\tExact Species\n' +
            'exactcase.mgf\tLower Species\n' +
            's4\tHeaderOrStemOnly\n'
        );
        const mapped = readSample2Species(
            mapPath,
            ['Sample1.mgf', 'sample2.mgf', 'ExactCase.mgf', 'exactcase.mgf', 'EXACTCASE.MGF', 's4.mgf']
        );
        assert.deepEqual(mapped, {
            'Sample1.mgf': 'Gadus morhua',
            'sample2.mgf': 'Salmo salar',
            'ExactCase.mgf': 'Exact Species',
            'exactcase.mgf': 'Lower Species',
            'EXACTCASE.MGF': 'Lower Species',
            's4.mgf': 's4.mgf',
        });
    } finally {
        fs.rmSync(dir, { recursive: true, force: true });
    }
});

test('Replicates with mixed 2-col and trailing-tab rows pool and average together in comparisons2Distance', () => {
    const comparisons2Distance = loadComparisons2Distance();
    const dir = fs.mkdtempSync(path.join(os.tmpdir(), 's2s-pool-'));
    try {
        const samples = ['rep1.mgf', 'rep2.mgf', 'other.mgf'];
        const mapPath = writeTempMapping(
            dir,
            'pool.txt',
            'rep1.mgf\tGadus morhua\n' +
            'rep2.mgf\tGadus morhua\t\n' +
            'other.mgf\tSalmo salar\treplicate 1\n'
        );
        const s2sMap = readSample2Species(mapPath, samples);
        const queryPath = path.join(dir, 'query.mgf');
        const compareResults = [
            { sample1: queryPath, sample2: path.join(dir, 'rep1.mgf'), distance: 0.2, nrGtCutoff: 10, nrComparisons: 50, datasetAQC: 20, datasetBQC: 20 },
            { sample1: queryPath, sample2: path.join(dir, 'rep2.mgf'), distance: 0.4, nrGtCutoff: 14, nrComparisons: 50, datasetAQC: 20, datasetBQC: 20 },
            { sample1: queryPath, sample2: path.join(dir, 'other.mgf'), distance: 1.5, nrGtCutoff: 3, nrComparisons: 50, datasetAQC: 20, datasetBQC: 20 },
        ];

        const distMap = comparisons2Distance(queryPath, compareResults, s2sMap, null, -1);
        assert.equal(distMap.length, 2);
        assert.equal(distMap[0].species, 'Gadus morhua');
        assert.equal(distMap[0].sampleCount, 2);
        assert.ok(Math.abs(distMap[0].distance - 0.3) < 1e-12);
        assert.equal(distMap[1].species, 'Salmo salar');
        assert.equal(distMap[1].sampleCount, 1);
    } finally {
        fs.rmSync(dir, { recursive: true, force: true });
    }
});

test('End-to-end parity between compareMS2_to_distance_matrices.exe and spectra2species readSample2Species', () => {
    const goExe = path.join(__dirname, '..', 'external_binaries', 'compareMS2_to_distance_matrices.exe');
    if (process.platform !== 'win32' || !fs.existsSync(goExe)) {
        return;
    }

    const dir = fs.mkdtempSync(path.join(os.tmpdir(), 's2s-parity-'));
    try {
        const samples = [
            's1.mgf',
            's2.mgf',
            's3.mgf',
            's4.mgf',
            's5.mgf',
            'CaseTest.mgf',
            'unmapped.mgf',
        ];
        const mapPath = writeTempMapping(
            dir,
            'parity_map.txt',
            '\uFEFF' +
            's1.mgf\tGadus morhua\t\r\n' +
            's2.mgf\tSalmo salar\tnotes\r' +
            's3.mgf\t\t\tClupea harengus\n' +
            'C:\\raw\\s4.mgf\tScomber scombrus\n' +
            '/tmp/s5.mgf\tPleuronectes platessa\n' +
            'casetest.mgf\tLimanda limanda\n' +
            'unmapped.mgf\t\n'
        );

        const cmpList = [];
        for (let i = 0; i < samples.length; i++) {
            for (let j = 0; j < i; j++) {
                const jsonPath = path.join(dir, `cmp_${i}_${j}.json`);
                fs.writeFileSync(jsonPath, JSON.stringify({
                    datasetA: path.join(dir, samples[i]),
                    datasetB: path.join(dir, samples[j]),
                    setDistance: 0.5,
                    datasetAQC: 10,
                    datasetBQC: 10,
                }));
                cmpList.push(jsonPath);
            }
        }
        const listPath = writeTempMapping(dir, 'cmp_list.txt', cmpList.join('\n') + '\n');
        const outStem = path.join(dir, 'dm');
        execFileSync(goExe, ['-i', listPath, '-o', outStem, '-c', '0.8', '-J', '-x', mapPath], { stdio: 'pipe' });

        const goDM = JSON.parse(fs.readFileSync(outStem + '.json', 'utf8'));
        const goSpecies = goDM.distanceMatrix.species.map(s => s.name);
        const s2sMap = readSample2Species(mapPath, samples);
        const jsSpecies = samples.map(s => s2sMap[s]);

        // All 6 mapped samples must match Go's species names identically
        assert.deepEqual(jsSpecies.slice(0, 6), [
            'Gadus morhua',
            'Salmo salar',
            'Clupea harengus',
            'Scomber scombrus',
            'Pleuronectes platessa',
            'Limanda limanda',
        ]);
        for (const sp of jsSpecies.slice(0, 6)) {
            assert.ok(goSpecies.includes(sp), `Go distanceMatrix missing species ${sp}: ${JSON.stringify(goSpecies)}`);
        }
        // Empty species column must fall back to non-empty basename/stem in both modes
        assert.equal(s2sMap['unmapped.mgf'], 'unmapped.mgf');
        assert.ok(goSpecies.includes('unmapped'));
        assert.equal(goSpecies.includes(''), false);
    } finally {
        fs.rmSync(dir, { recursive: true, force: true });
    }
});

function buildTestMgf(scans) {
    const lines = [];
    for (const { scan, rt, peaks = 25, base = 5000 } of scans) {
        lines.push('BEGIN IONS', `SCANS=${scan}`, `RTINSECONDS=${rt}`, 'PEPMASS=500.25', 'CHARGE=2+');
        for (let p = 0; p < peaks; p++) {
            lines.push(`${150 + p * 10}.0 ${base + p * 10}.0`);
        }
        lines.push('END IONS');
    }
    return lines.join('\n') + '\n';
}

test('Live compareMS2.exe emits dataset*Compared and compareMS2_to_distance_matrices.exe handles INF JSON distances', () => {
    const cmpExe = path.join(__dirname, '..', 'external_binaries', 'compareMS2.exe');
    const dmExe = path.join(__dirname, '..', 'external_binaries', 'compareMS2_to_distance_matrices.exe');
    if (process.platform !== 'win32' || !fs.existsSync(cmpExe) || !fs.existsSync(dmExe)) {
        return;
    }

    const dir = fs.mkdtempSync(path.join(os.tmpdir(), 'cms2-elig-inf-'));
    try {
        const mgfA = path.join(dir, 'a.mgf');
        const mgfB = path.join(dir, 'b.mgf');
        const mgfC = path.join(dir, 'c.mgf');
        fs.writeFileSync(mgfA, buildTestMgf([
            { scan: 1, rt: 10, peaks: 25 },
            { scan: 2, rt: 20, peaks: 3 },
            { scan: 4, rt: 40, peaks: 25 },
            { scan: 5, rt: 50, peaks: 25 },
        ]), 'utf8');
        fs.writeFileSync(mgfB, buildTestMgf([
            { scan: 4, rt: 40, peaks: 25 },
            { scan: 5, rt: 50, peaks: 25 },
        ]), 'utf8');
        fs.writeFileSync(mgfC, buildTestMgf([
            { scan: 1, rt: 10, peaks: 25 },
        ]), 'utf8');

        const abJson = path.join(dir, 'ab.json');
        const acJson = path.join(dir, 'ac.json');
        execFileSync(cmpExe, [
            '-A', mgfA, '-B', mgfB, '-W', '2,10', '-I', '20',
            '-o', path.join(dir, 'ab.txt'), '-J', abJson,
        ], { stdio: 'pipe' });
        execFileSync(cmpExe, [
            '-A', mgfA, '-B', mgfC, '-W', '2,10', '-I', '20', '-d', '2',
            '-o', path.join(dir, 'ac.txt'), '-J', acJson,
        ], { stdio: 'pipe' });

        const ab = JSON.parse(fs.readFileSync(abJson, 'utf8'));
        const ac = JSON.parse(fs.readFileSync(acJson, 'utf8'));
        assert.equal(ab.datasetAQC, 4);
        assert.equal(ab.datasetBQC, 2);
        assert.equal(ab.datasetACompared, 2);
        assert.equal(ab.datasetBCompared, 2);
        assert.equal(ac.datasetBQC, 1);
        assert.equal(ac.datasetBCompared, 0);
        assert.equal(ac.setDistance, 'INF');

        const listPath = writeTempMapping(dir, 'list.txt', `${abJson}\n${acJson}\n`);
        const dmStem = path.join(dir, 'dm');
        execFileSync(dmExe, ['-i', listPath, '-o', dmStem, '-J', '-n'], { stdio: 'pipe' });

        const dm = JSON.parse(fs.readFileSync(dmStem + '.json', 'utf8'));
        assert.equal(dm.distanceMatrix.species.length, 3);
        assert.equal(typeof dm.distanceMatrix.distances[0][0], 'number');
        assert.ok(Math.abs(dm.distanceMatrix.distances[0][0] - ab.setDistance) < 1e-9);
        assert.equal(dm.distanceMatrix.distances[1][0], null);
        assert.equal(dm.distanceMatrix.distances[1][1], null);
        const nex = fs.readFileSync(dmStem + '.nexus', 'utf8');
        assert.ok(nex.includes('?\t'));
    } finally {
        fs.rmSync(dir, { recursive: true, force: true });
    }
});
