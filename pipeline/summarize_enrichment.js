const fs = require('fs');
const path = require('path');
const { computeLibraryEnrichment, enrichmentToTSV } = require(path.resolve(__dirname, '..', 'src', 'enrichment.js'));
const { readSample2Species } = require(path.resolve(__dirname, '..', 'src', 'sample2species.js'));

function parseArgs(argv) {
    const out = {};
    for (let i = 2; i < argv.length; i += 2) {
        const key = argv[i].replace(/^--/, '');
        out[key] = argv[i + 1];
    }
    return out;
}

function naturalCompare(a, b) {
    const ax = a.split(/(\d+)/);
    const bx = b.split(/(\d+)/);
    const len = Math.max(ax.length, bx.length);
    for (let i = 0; i < len; i++) {
        const sa = ax[i] ?? '';
        const sb = bx[i] ?? '';
        const na = /^\d+$/.test(sa);
        const nb = /^\d+$/.test(sb);
        if (na && nb) {
            const diff = Number(sa) - Number(sb);
            if (diff !== 0) return diff;
        } else if (sa !== sb) {
            return sa < sb ? -1 : 1;
        }
    }
    return 0;
}

function distance2Similarity(distance) {
    if (!Number.isFinite(distance) || distance < 0) {
        return 0;
    }
    return Math.round((1 / (1 + distance)) * 10000) / 10000;
}

function formatNum(val) {
    if (val === Infinity) return 'Inf';
    if (val === -Infinity) return '-Inf';
    if (!Number.isFinite(val)) return 'NA';
    return String(val);
}

function discoverLibraryFiles(libDir, jsonDir) {
    if (libDir && fs.existsSync(libDir)) {
        return fs.readdirSync(libDir)
            .filter(f => f.toLowerCase().endsWith('.mgf'))
            .sort(naturalCompare);
    }
    const libStems = new Set();
    for (const f of fs.readdirSync(jsonDir)) {
        const m = f.match(/^(.+)__vs__(.+)\.json$/);
        if (m) libStems.add(m[2]);
    }
    return Array.from(libStems).map(stem => `${stem}.mgf`).sort(naturalCompare);
}

function parseCompareMS2JSON(jsonPath) {
    const data = JSON.parse(fs.readFileSync(jsonPath, 'utf8'));
    const rawDist = data.setDistance;
    const parsedDist = (rawDist === 'INF' || rawDist === null || rawDist === undefined) ? Infinity : Number(rawDist);
    const distance = Number.isFinite(parsedDist) ? parsedDist : Infinity;
    return {
        sample1: data.datasetA,
        sample2: data.datasetB,
        distance,
        nrGtCutoff: Number.isFinite(data.nrGtCutoff) ? data.nrGtCutoff : 0,
        nrComparisons: Number.isFinite(data.nrComparisons) ? data.nrComparisons : 0,
        datasetAQC: Number.isFinite(data.datasetAQC) ? data.datasetAQC : 0,
        datasetBQC: Number.isFinite(data.datasetBQC) ? data.datasetBQC : 0,
    };
}

function main() {
    const args = parseArgs(process.argv);
    const jsonDir = args['json-dir'];
    const libDir = args['lib-dir'];
    const sample2speciesPath = args['sample2species'];
    const queryManifestPath = args['query-manifest'];
    const outDir = args['out-dir'];
    const topN = Number(args['top-n'] ?? -1);

    if (!jsonDir || !sample2speciesPath || !outDir) {
        console.error('Usage: node summarize_enrichment.js --json-dir <dir> [--lib-dir <dir>] --sample2species <tsv> --query-manifest <tsv> --out-dir <dir>');
        process.exit(1);
    }

    const perQueryDir = path.join(outDir, 'per_query');
    fs.mkdirSync(perQueryDir, { recursive: true });

    const libFiles = discoverLibraryFiles(libDir, jsonDir);
    if (libFiles.length === 0) {
        console.error('No library MGF files found.');
        process.exit(1);
    }
    const libStems = libFiles.map(f => path.basename(f, path.extname(f)));
    const s2s = readSample2Species(sample2speciesPath, libFiles);
    const libSpeciesList = Array.from(new Set(libFiles.map(f => s2s[f])));

    let queryStems = [];
    if (queryManifestPath && fs.existsSync(queryManifestPath)) {
        const lines = fs.readFileSync(queryManifestPath, 'utf8').split(/\r?\n/).filter(l => l.trim() !== '');
        for (let i = 1; i < lines.length; i++) {
            const cols = lines[i].split('\t');
            const fname = (cols[0] || '').trim();
            const spectraCount = Number(cols[3] || 0);
            if (fname && Number.isFinite(spectraCount) && spectraCount > 0) {
                queryStems.push(path.basename(fname, path.extname(fname)));
            }
        }
    } else {
        const seen = new Set();
        for (const f of fs.readdirSync(jsonDir)) {
            const m = f.match(/^(.+)__vs__(.+)\.json$/);
            if (m) seen.add(m[1]);
        }
        queryStems = Array.from(seen);
    }
    queryStems.sort(naturalCompare);

    const topMatchRows = [];
    const simMatrixRows = [];
    const fdrMatrixRows = [];

    for (const qStem of queryStems) {
        let querySpectra = 0;
        const speciesBuckets = new Map();

        for (let li = 0; li < libFiles.length; li++) {
            const lFile = libFiles[li];
            const lStem = libStems[li];
            const species = s2s[lFile];
            const jsonPath = path.join(jsonDir, `${qStem}__vs__${lStem}.json`);
            if (!fs.existsSync(jsonPath)) {
                throw new Error(`Missing JSON: ${jsonPath}`);
            }
            const parsed = parseCompareMS2JSON(jsonPath);
            querySpectra = parsed.datasetAQC;

            if (!speciesBuckets.has(species)) {
                speciesBuckets.set(species, {
                    distances: [],
                    matched: 0,
                    total: 0,
                    comparisons: 0,
                });
            }
            const bucket = speciesBuckets.get(species);
            const matched = Math.max(0, parsed.nrGtCutoff);
            const effA = (Number.isFinite(topN) && topN > 0) ? Math.min(parsed.datasetAQC, topN) : parsed.datasetAQC;
            const effB = (Number.isFinite(topN) && topN > 0) ? Math.min(parsed.datasetBQC, topN) : parsed.datasetBQC;
            const total = Math.max(effA + effB, matched);

            bucket.distances.push(parsed.distance);
            bucket.matched += matched;
            bucket.total += total;
            bucket.comparisons += parsed.nrComparisons;
        }

        const rawItems = [];
        for (const [species, bucket] of speciesBuckets.entries()) {
            const hasInf = bucket.distances.some(v => !Number.isFinite(v));
            const averageDistance = hasInf
                ? Infinity
                : bucket.distances.reduce((sum, val) => sum + val, 0) / bucket.distances.length;
            rawItems.push({
                species,
                distance: averageDistance,
                similarity: distance2Similarity(averageDistance),
                matched: bucket.matched,
                total: bucket.total,
                comparisons: bucket.comparisons,
                sampleCount: bucket.distances.length,
            });
        }

        // Exact sort order from main-spectra2species.js (with deterministic tie-break on matched desc, species asc)
        rawItems.sort((a, b) => {
            if (a.distance !== b.distance) return a.distance - b.distance;
            if (b.matched !== a.matched) return b.matched - a.matched;
            return naturalCompare(a.species, b.species);
        });

        const enriched = computeLibraryEnrichment(rawItems);
        const perQueryPath = path.join(perQueryDir, `${qStem}_enrichment.tsv`);
        fs.writeFileSync(perQueryPath, enrichmentToTSV(enriched), 'utf8');

        const top1 = enriched[0];
        const top2 = enriched[1];
        const e1 = top1.enrichment;
        const e2 = top2 ? top2.enrichment : {};
        const simMargin = top2 ? Math.round((top1.similarity - top2.similarity) * 10000) / 10000 : top1.similarity;

        topMatchRows.push([
            qStem,
            querySpectra,
            top1.species,
            formatNum(top1.similarity),
            formatNum(top1.distance),
            e1.a,
            e1.a + e1.b,
            formatNum(e1.foldEnrichment),
            formatNum(e1.oddsRatio),
            formatNum(e1.oddsRatioHA),
            formatNum(e1.pGreater),
            formatNum(e1.fdrGreater),
            top2 ? top2.species : '',
            top2 ? formatNum(top2.similarity) : 'NA',
            top2 ? formatNum(e2.fdrGreater) : 'NA',
            formatNum(simMargin),
        ].join('\t'));

        const bySpecies = new Map(enriched.map(row => [row.species, row]));
        simMatrixRows.push([qStem, ...libSpeciesList.map(sp => formatNum(bySpecies.get(sp).similarity))].join('\t'));
        fdrMatrixRows.push([qStem, ...libSpeciesList.map(sp => formatNum(bySpecies.get(sp).enrichment.fdrGreater))].join('\t'));
    }

    const topHeader = [
        'query', 'query_spectra', 'top1_library', 'top1_similarity', 'top1_distance',
        'top1_matched_a', 'top1_total_ab', 'top1_fold_enrichment', 'top1_odds_ratio',
        'top1_odds_ratio_ha', 'top1_p_enrich', 'top1_fdr_enrich',
        'top2_library', 'top2_similarity', 'top2_fdr_enrich', 'sim_margin_1_2',
    ].join('\t');
    fs.writeFileSync(path.join(outDir, 'all_queries_top_matches.tsv'), [topHeader, ...topMatchRows].join('\n') + '\n', 'utf8');

    const matrixHeader = ['query', ...libSpeciesList].join('\t');
    fs.writeFileSync(path.join(outDir, 'query_vs_library_similarity_matrix.tsv'), [matrixHeader, ...simMatrixRows].join('\n') + '\n', 'utf8');
    fs.writeFileSync(path.join(outDir, 'query_vs_library_fdr_matrix.tsv'), [matrixHeader, ...fdrMatrixRows].join('\n') + '\n', 'utf8');

    console.log(`Processed ${queryStems.length} queries x ${libFiles.length} libraries -> ${outDir}`);
}

main();
