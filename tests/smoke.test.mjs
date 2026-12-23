import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs/promises';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import {
  EXAMPLE_GENES,
  parseProteinVariant,
  computePhenotypeConcordance,
  matchModelAllelesToVariant,
  enrichDrugForZebrafish,
  computeDevStageMapping,
  buildMethodsParagraph,
  buildCitationsBundle,
  computeInheritanceModelMap,
  computeGeneticCompensationRisk,
  computeDecisionMatrix,
  recommendTransgenicLines,
  findPTMsNearVariant,
  computeEssentialityRisk,
  findClinVarVUSNearVariant,
} from '../public/js/utils.js';

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const ROOT = path.resolve(__dirname, '..');

test('EXAMPLE_GENES are well-formed and include FGFR3/KARS1/SCN1A', () => {
  const syms = EXAMPLE_GENES.map((g) => g.symbol);
  assert.ok(syms.includes('FGFR3'));
  assert.ok(syms.includes('KARS1'));
  assert.ok(syms.includes('SCN1A'));
  for (const ex of EXAMPLE_GENES) {
    const pv = parseProteinVariant(ex.variant);
    assert.ok(pv && pv.pos > 0, `Expected valid variant for ${ex.symbol}: ${ex.variant}`);
  }
});

test('parseProteinVariant handles 1-letter, 3-letter, stop, and position', () => {
  const p1 = parseProteinVariant('p.R1648H');
  assert.equal(p1.ref, 'R');
  assert.equal(p1.pos, 1648);
  assert.equal(p1.alt, 'H');

  const p3 = parseProteinVariant('p.Leu302Phe');
  assert.equal(p3.ref, 'L');
  assert.equal(p3.pos, 302);
  assert.equal(p3.alt, 'F');

  const pStop = parseProteinVariant('p.R3381*');
  assert.equal(pStop.pos, 3381);
  assert.equal(pStop.alt, '*');
});

test('computePhenotypeConcordance handles empty and populated arrays cleanly', () => {
  const empty = computePhenotypeConcordance([], [], [], []);
  assert.ok(empty && Array.isArray(empty.rows));

  const populated = computePhenotypeConcordance(
    [{ label: 'Seizure' }, { label: 'Short stature' }],
    [{ label: 'abnormal seizure response' }],
    [{ label: 'seizure susceptibility' }],
    [{ name: 'decreased bone mineral density' }]
  );
  assert.ok(populated.rows.length > 0);
});

test('matchModelAllelesToVariant distinguishes exact residue vs same position', () => {
  const alleles = [
    { symbol: 'Scn1a<em1R1648H>', name: 'point mutant' },
    { symbol: 'Scn1a<tm1R1648Q>', name: 'other missense' },
    { symbol: 'Scn1a<tm2null>', name: 'null allele' },
  ];
  const hits = matchModelAllelesToVariant(alleles, 1648, 1648, 'R', 'H');
  assert.equal(hits.length, 2);
  assert.equal(hits[0].matchType, 'exact');
  assert.equal(hits[1].matchType, 'same_position');
});

test('enrichDrugForZebrafish flags biologics as low screenability', () => {
  const conc = computePhenotypeConcordance([{ label: 'Seizure' }], [], [], []);
  const mab = enrichDrugForZebrafish({ name: 'Examplemab', drugType: 'Antibody', phase: 4 }, conc);
  assert.equal(mab.assayability, 'Low');
  assert.equal(mab.isBiologic, true);

  const sm = enrichDrugForZebrafish({ name: 'Infigratinib', drugType: 'Small molecule', phase: 4 }, conc);
  assert.equal(sm.isApproved, true);
  assert.equal(sm.isBiologic, false);
});

test('computeDevStageMapping and citation/methods exporters return valid text', () => {
  const stage = computeDevStageMapping(72);
  assert.match(stage.zf, /dpf/i);

  const methods = buildMethodsParagraph({
    human: { symbol: 'FGFR3', hgncId: 'HGNC:3690', gnomad: { pLI: 0.95, oe_lof_upper: 0.25, mis_z: 3.5 } },
    selectedZebrafish: { symbol: 'fgfr3', id: 'ZFIN:ZDB-GENE-980526-269', orthology: { pctId: 76 } },
    selectedMouse: { symbol: 'Fgfr3', id: 'MGI:95524', orthology: { pctId: 91 } },
  }, parseProteinVariant('p.G380R'));
  assert.match(methods, /FGFR3/);
  assert.match(methods, /TailFinBase/);

  assert.match(buildCitationsBundle('bibtex'), /@article\{tailfinbase/);
  assert.match(buildCitationsBundle('ris'), /TY\s+-\s+/);
  assert.match(buildCitationsBundle('text'), /TailFinBase/);
});

test('local sharded datasets and manifest are intact for core genes', async () => {
  const manifest = JSON.parse(await fs.readFile(path.join(ROOT, 'data', 'manifest.json'), 'utf-8'));
  for (const src of ['gnomad', 'gtex', 'hpa', 'orphanet']) {
    assert.ok(manifest.sources?.[src]?.geneCount > 1000, `Expected >1000 genes in ${src}`);
  }

  for (const [dataset, sym] of [
    ['gnomad', 'fgfr3'],
    ['gtex', 'fgfr3'],
    ['hpa', 'fgfr3'],
    ['orphanet', 'fgfr3'],
    ['gnomad', 'kars1'],
    ['gtex', 'scn1a'],
  ]) {
    const sh = sym[0];
    const base = path.join(ROOT, 'data', dataset, `g_${sh}.json`);
    let obj;
    try {
      obj = JSON.parse(await fs.readFile(base, 'utf-8'));
    } catch {
      const { gunzipSync } = await import('node:zlib');
      obj = JSON.parse(gunzipSync(await fs.readFile(`${base}.gz`)).toString('utf-8'));
    }
    assert.ok(obj[sym], `Missing ${sym} in data/${dataset}/g_${sh}.json(.gz)`);
  }
});

test('server.js contains no accidental wrong computePhenotypeConcordance call in app.js', async () => {
  const appJs = await fs.readFile(path.join(ROOT, 'public', 'js', 'app.js'), 'utf-8');
  assert.ok(!appJs.includes('computePhenotypeConcordance(state.data'), 'Regression: state.data passed to computePhenotypeConcordance');
  assert.equal((appJs.match(/root\.addEventListener\('click'/g) || []).length, 0, 'Regression: duplicate root click listener inside bindReportEvents');
});

test('new clinical, risk, reporter, PTM, and VUS helpers work cleanly', () => {
  const mock = {
    human: {
      symbol: 'SCN1A',
      gnomad: { pLI: 1.0, oe_lof_upper: 0.12, mis_z: 5.2 },
      panelApp: { modesOfInheritance: ['MONOALLELIC, autosomal or pseudoautosomal'] },
      hpo: { items: [{ label: 'Seizure' }] },
      clinvar: {
        items: [
          { position: 1648, proteinChange: 'p.R1648C', significance: 'Uncertain significance' },
          { position: 1650, proteinChange: 'p.L1650P', significance: 'Conflicting classifications' },
        ],
      },
      uniprot: {
        features: [
          { type: 'Modified residue', start: 1648, end: 1648, description: 'Methylarginine' },
          { type: 'Disulfide bond', start: 100, end: 120, description: 'Cys100-Cys120' },
        ],
      },
    },
    hasOhnologDuplication: true,
    zebrafishOrthologs: [{ symbol: 'scn1lab', percId: 78 }, { symbol: 'scn1laa', percId: 72 }],
    ohnologDiff: { overlapPct: 60 },
    selectedZebrafish: { maternalFlag: { level: 'low' }, daniocell: { topClusters: [{ label: 'neuron' }] }, phenotypes: { items: [] } },
    selectedMouse: { impc: { lethalityFlag: 'Preweaning lethality' }, phenotypes: { items: [] } },
  };
  const moi = computeInheritanceModelMap(mock);
  assert.equal(moi.detected, 'AD');
  assert.equal(computeGeneticCompensationRisk(mock).level, 'high');
  assert.equal(computeDecisionMatrix(mock).length, 3);
  assert.ok(recommendTransgenicLines(mock, { rows: [{ key: 'neuro', humanRelevant: true, label: 'neuro' }] }).length > 0);
  assert.equal(findPTMsNearVariant(mock.human.uniprot.features, 1648).length, 1);
  assert.equal(computeEssentialityRisk(mock).level, 'high');
  assert.equal(findClinVarVUSNearVariant(mock.human.clinvar.items, 1648, [{ name: 'Ion trans', start: 1600, end: 1700 }]).length, 2);
});

test('zero-PHI VCF/TSV parser, pCS2+ GenBank, and IDT Order Sheet CSV work cleanly', async () => {
  const { extractGenesFromVcfText, buildPcs2GenBank, buildOrderSheetCsv, PCS2_VECTOR_SEQ } = await import('../public/js/utils.js');
  assert.equal(PCS2_VECTOR_SEQ.length, 4104);

  const sampleVcf = [
    '##fileformat=VCFv4.2',
    '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations. Format: Allele|Consequence|IMPACT|SYMBOL">',
    '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO',
    'chr16\t75665100\t.\tA\tG\t.\tPASS\tCSQ=G|missense_variant|MODERATE|KARS1',
    'chr2\t166000000\t.\tC\tT\t.\tPASS\tANN=T|missense_variant|MODERATE|SCN1A|ENSG00000144285',
    'chr4\t1804392\t.\tG\tA\t.\tPASS\tGENE=FGFR3',
  ].join('\n');
  const parsedVcf = extractGenesFromVcfText(sampleVcf);
  assert.equal(parsedVcf.format, 'vcf');
  assert.equal(parsedVcf.variantRows, 3);
  assert.deepEqual(parsedVcf.genes.sort(), ['FGFR3', 'KARS1', 'SCN1A']);

  const sampleTsv = 'Gene\tVariant\nTP53\tp.R175H\nKARS1\tp.E150D\nTP53\tp.R248Q';
  const parsedTsv = extractGenesFromVcfText(sampleTsv);
  assert.equal(parsedTsv.format, 'table');
  assert.equal(parsedTsv.genes[0], 'TP53');
  assert.equal(parsedTsv.totalUniqueGenes, 2);

  const mockPcs2 = {
    symbol: 'kars1',
    txId: 'NM_001002386.2',
    selected5Prime: { name: 'BamHI', seq: 'GGATCC', pos: 78 },
    selected3Prime: { name: 'XbaI', seq: 'TCTAGA', pos: 114 },
    recommendedLinearizer: { name: 'NotI', seq: 'GCGGCCGC', pos: 353 },
    cdsFasta: '>kars1\nATGTTGACTCTGGTCAGAATATGCCAA',
    primers: {
      fwd: { name: 'kars1_pCS2_BamHI_F', sequence: 'GAGAGGATCCGCCACCATGTTGACTCTGGTCAGAATATGCCAA', annealTm: 59.5 },
      rev: { name: 'kars1_pCS2_XbaI_R', sequence: 'GAGATCTAGATTGGCATATTCTGACCAGAGTCAACAT', annealTm: 60.1 },
      ampliconBp: 53,
    },
  };
  const gb = buildPcs2GenBank(mockPcs2);
  assert.match(gb, /^LOCUS\s+pCS2_kars1/);
  assert.match(gb, /\/label="SP6 promoter"/);
  assert.match(gb, /\/label="Kozak \(GCCACC\)"/);
  assert.match(gb, /\/label="NotI \(SP6 IVT linearize\)"/);
  assert.match(gb, /\/\/\n$/);

  const csv = buildOrderSheetCsv({
    symbol: 'kars1',
    f0Guides: { topGuides: [{ t7Oligo: 'ttaatacgactcactata' + 'a'.repeat(20) + 'gttttagagctagaa', linScore: 87, lindelScore: 83.9 }], top1Primers: { fwd: 'ACGT', m13_fwd: 'TGTAAAACGACGGCCAGTACGT', rev: 'TGCA', amplicon_bp: 220 } },
    pcs2: mockPcs2,
    umax: { zebrafish: [{ species: 'Zebrafish', editor: 'ABE-Umax', spacer: 'A'.repeat(20), pam: 'TGG', editLabel: 'A5→G', chrom: 'chr18', genomicStart: 100, genomicEnd: 122, genomicStrand: '+', assembly: 'GRCz11' }] },
  });
  assert.match(csv, /"F0 sgRNA \(T7 IVT\)"/);
  assert.match(csv, /"F0 Genotyping PCR"/);
  assert.match(csv, /"pCS2\+ SP6 Rescue"/);
  assert.match(csv, /"UMAX Base-Editing Spacer"/);
});

test('all 8 functional-analysis helpers compute valid outputs cleanly', async () => {
  const {
    computeMechanismEstimate, designWobbleRescueCds, buildAmpliconRepairPreview,
    analyzeConstructTagging, designQpcrPrimers, computeOhnologCoexpression,
    buildDevAssayTimeline, computeInjectionMatrix,
  } = await import('../public/js/utils.js');

  const mech = computeMechanismEstimate({
    human: { gnomad: { pLI: 1.0, oe_lof_upper: 0.15, mis_z: 1.2 }, clingenDosage: { hi: '3', ts: '0' }, clinvarConservation: { plpMissense: { total: 10 }, plpNonsense: { total: 25 } } },
  }, { type: 'nonsense' });
  assert.equal(mech.call, 'Loss-of-Function (LoF)');
  assert.ok(mech.lofPct > mech.gofPct);

  const cds = 'ATGTTGACTCTGGTCAGAATATGCCAAACTGCAAAACCTGCCTTTGCTTATTCAAGGAATACGCTGGAAAAGTGACAAAAGGTTGGTGGTGTCCATGATGGCTTCCCTGATCAGCAGGCCGTCAAGAGTTCCCTGGAAGCTGAGCTGGACAACATCTGTCAAG' + 'GCTGAATTCACAGTGAAC'.repeat(8) + 'TAA';
  const sp = 'TGCTTATTCAAGGAATACGC';
  const wob = designWobbleRescueCds(cds, sp);
  assert.ok(wob, 'wobble rescue should find exact spacer');
  assert.equal(wob.proteinIdentical, true);
  assert.ok(wob.totalSilentEdits >= 1);

  const rp = buildAmpliconRepairPreview({ spacer: sp, context60bp: 'CAAAACCTGCCTTTGCTTATTCAAGGAATACGCTGGAAAAGTGACAAAAGGTTGGTGGTG', lindelScore: 83.9 }, { amplicon_bp: 220 });
  assert.ok(rp && rp.outcomes.length === 5 && rp.ampliconBp === 220);

  const tag = analyzeConstructTagging(cds, [{ type: 'Signal peptide' }]);
  assert.ok(tag && tag.mwKda > 0 && tag.hasSignalPeptide === true);

  const qp = designQpcrPrimers(cds, 'kars1');
  assert.ok(qp && qp.ampliconBp >= 70 && qp.ampliconBp <= 150);

  const ohno = computeOhnologCoexpression([{ symbol: 'scn1lab' }, { symbol: 'scn1laa' }], { aSymbol: 'scn1lab', bSymbol: 'scn1laa', aOnly: ['retina'], bOnly: ['muscle'], shared: ['neuron', 'brain'], overlapPct: 50 });
  assert.ok(ohno && ohno.shared.length === 2);

  const tl = buildDevAssayTimeline({ peakStage: '24-48 hpf' }, []);
  assert.equal(tl.length, 5);

  const inj = computeInjectionMatrix(1800, true);
  assert.ok(inj.mrnaPg === 120 && inj.arms.length === 6 && inj.bufferedN >= inj.nPerArm);
});

test('manuscript SVG figure pack builders emit valid vector SVGs', async () => {
  const { buildFigAConservationSVG, buildFigBPcs2ConstructSVG, buildFigCExperimentalPlanSVG } = await import('../public/js/visuals.js');
  const svgA = buildFigAConservationSVG({
    data: {
      human: { symbol: 'KARS1', uniprot: { length: 597 }, pfamDomains: [{ name: 'tRNA-synt_2', start: 220, end: 520 }], clinvarConservation: { plpMissense: { total: 16, mmExact: 16, zfExact: 15, bothExact: 15, mmPct: 100, zfPct: 93.8, bothPct: 93.8 } } },
      selectedZebrafish: { symbol: 'kars1' },
      selectedMouse: { symbol: 'Kars1' },
    },
    parsedVariant: { pos: 150, raw: 'E150D' },
  });
  assert.match(svgA, /^<\?xml .*<svg /s);
  assert.match(svgA, /KARS1/);
  assert.match(svgA, /<\/svg>\s*$/);

  const svgB = buildFigBPcs2ConstructSVG({
    pcs2: { symbol: 'kars1', txId: 'NM_001002386.2', cdsLengthBp: 1806, proteinLengthAa: 602, selected5Prime: { name: 'BamHI' }, selected3Prime: { name: 'XbaI' }, recommendedLinearizer: { name: 'NotI' }, primers: { fwd: { sequence: 'GAGAGGATCCGCCACCATG', annealTm: 59.5 }, rev: { sequence: 'GAGATCTAGACTA', annealTm: 60.1 } } },
    wobble: { totalSilentEdits: 5, pamDisrupted: true },
  });
  assert.match(svgB, /^<\?xml .*<svg /s);
  assert.match(svgB, /SP6/);
  assert.match(svgB, /BamHI/);
  assert.match(svgB, /NotI/);
  assert.match(svgB, /<\/svg>\s*$/);

  const svgC = buildFigCExperimentalPlanSVG({
    symbol: 'kars1',
    inj: { mrnaPg: 120, nPerArm: 12, arms: [{ arm: 'F0 Single KO', reagent: 'RNP', dose: '240 pg', n: 15, purpose: 'Primary LoF' }] },
    timeline: [{ window: '0 hpf', action: 'Inject Cas9 RNP' }],
    mech: { call: 'Loss-of-Function (LoF)' },
  });
  assert.match(svgC, /^<\?xml .*<svg /s);
  assert.match(svgC, /F0 Single KO/);
  assert.match(svgC, /<\/svg>\s*$/);
});

test('all 7 gap-filling helpers work cleanly', async () => {
  const {
    classifyVariantInput, computeSuitabilityScore, computeFallbackOrganisms,
    crossRefAllelesWithLit, computeSingleGeneHpoConcordance,
    buildPhenopacketJson, parsePhenopacketJson, SUITABILITY_CALIBRATION_BENCHMARK,
  } = await import('../public/js/utils.js');

  assert.equal(classifyVariantInput('p.R1648H').kind, 'protein');
  assert.equal(classifyVariantInput('c.4338+1G>A').kind, 'splice');
  assert.equal(classifyVariantInput('c.4338+1G>A').isNonCoding, true);
  assert.equal(classifyVariantInput('c.-12A>G').kind, 'utr');
  assert.equal(classifyVariantInput('rs123456').kind, 'rsid');
  assert.equal(classifyVariantInput('VCV000012345').kind, 'vcv');
  assert.equal(classifyVariantInput('not_a_variant').kind, 'unknown');

  assert.ok(SUITABILITY_CALIBRATION_BENCHMARK.retrospectivePanel.length >= 4);
  const mockData = {
    human: { symbol: 'SCN1A', hpo: { items: [{ id: 'HP:0001250', name: 'Seizures' }] } },
    selectedZebrafish: { symbol: 'scn1lab', orthology: { percId: 72 }, alleles: { total: 5, items: [{ symbol: 'scn1lab<s552>' }] }, phenotypes: { total: 10, items: [{ statement: 'epileptiform seizure' }] }, literature: { items: [{ pmid: '12345', title: 'Analysis of scn1lab s552 mutant zebrafish', year: '2013' }] } },
    selectedMouse: { symbol: 'Scn1a', orthology: { percId: 96 }, alleles: { total: 20, items: [] }, phenotypes: { total: 40, items: [{ statement: 'seizures' }] }, impc: null },
    zebrafishOrthologs: [{}, {}],
    mouseOrthologs: [{}],
  };
  const sDef = computeSuitabilityScore(mockData, null, null, { zfOverlap: 1, mmOverlap: 1, totalHumanSystems: 1 });
  const sOrtho = computeSuitabilityScore(mockData, null, null, { zfOverlap: 1, mmOverlap: 1, totalHumanSystems: 1 }, { seq: 0, ortho: 100, models: 0, conc: 0, expr: 0 });
  assert.ok(sOrtho.mouse.total > sOrtho.zebrafish.total);
  assert.ok(sDef.mouse.total > 0);

  const fb = computeFallbackOrganisms(mockData, null, sDef);
  assert.equal(fb.isChannel, true);
  assert.ok(fb.suggestions.some((x) => /iPSC/i.test(x.model)));

  const lit = crossRefAllelesWithLit(mockData.selectedZebrafish.alleles.items, mockData.selectedZebrafish.literature.items);
  assert.equal(lit[0].litMatches.length, 1);

  const hc = computeSingleGeneHpoConcordance('seizure, hearing', mockData);
  assert.equal(hc.score, 50);
  assert.equal(hc.bySource.zfin, 1);

  const pkt = buildPhenopacketJson(mockData, 'seizure', { label: 'p.R1648H' }, { label: 'p.G177R' });
  const rt = parsePhenopacketJson(JSON.stringify(pkt));
  assert.equal(rt.gene, 'SCN1A');
  assert.equal(rt.variant1, 'p.R1648H');
  assert.equal(rt.variant2, 'p.G177R');
  assert.ok(rt.hpoTerms.length >= 1);
});

test('Wave 1 helpers (tractability, HPO assays, screenability, humanize/KI, MZ) work cleanly', async () => {
  const {
    computeTractabilityScore, mapHpoToConcreteAssays, computeScreenabilityScore,
    computeHumanizeVsKnockIn, computeMaternalZygoticStrategy,
  } = await import('../public/js/utils.js');

  const easy = computeTractabilityScore({ zfId: 85, mmId: 95, zfMult: 1, zfAlleles: 4, zfPhenos: 6, hasDaniocell: true, cdsBp: 1800 });
  const hard = computeTractabilityScore({ zfId: 35, mmId: 60, zfMult: 2, zfAlleles: 0, zfPhenos: 0, hasDaniocell: false, cdsBp: 6200 });
  assert.ok(easy.score > hard.score);
  assert.equal(easy.timelineTier, '2-wk F0 / existing');

  const assays = mapHpoToConcreteAssays('seizures, hearing loss, cardiomyopathy');
  assert.ok(assays.length >= 3);
  assert.ok(assays.some((a) => /PTZ/i.test(a.assay)));
  assert.ok(assays.some((a) => /startle/i.test(a.assay)));

  const scr = computeScreenabilityScore(assays, true, false);
  assert.ok(scr.score >= 75);
  assert.match(scr.tier, /High/i);

  const hum = computeHumanizeVsKnockIn({ percId: 38, hasOhnolog: false, conserved: false, knockInTier: 'unreachable', cdsLengthBp: 1800 });
  assert.match(hum.strategy, /Humanize/i);

  const be = computeHumanizeVsKnockIn({ percId: 80, hasOhnolog: false, conserved: true, knockInTier: 'base_edit_clean', cdsLengthBp: 1800 });
  assert.match(be.strategy, /Base-Edit/i);

  const mz = computeMaternalZygoticStrategy({ stages: [{ stage: 'blastula' }] }, []);
  assert.equal(mz.maternalRisk, 'Elevated');
});

test('Wave 2 Vertebrate Modelability Atlas artifacts are intact', async () => {
  const fs = await import('node:fs/promises');
  const path = await import('node:path');
  const sumPath = path.join(process.cwd(), 'data', 'modelability_atlas_summary.json');
  const csvPath = path.join(process.cwd(), 'data', 'modelability_atlas_genes.csv.gz');
  const summary = JSON.parse(await fs.readFile(sumPath, 'utf-8'));
  const csvStat = await fs.stat(csvPath);
  assert.equal(summary.totalVariantsScanned, 3629364);
  assert.ok(summary.totalGenes > 18000);
  assert.ok(summary.subsets.missense_vus.zf_tractable_pam20_pct > 45);
  assert.ok(summary.subsets.missense_plp.zf_tractable_pam20_pct > 80);
  assert.ok(csvStat.size > 100000);
});

test('BUDDY-inspired helpers: 3D quaternion superposition & VUS triage badges', async () => {
  const { superposePdbOntoHuman, classifyClinvarTriage } = await import('../public/js/utils.js');
  // Build two synthetic 10-residue CA-only PDBs where target is translated by (+5, -3, +2)
  const makePdb = (dx, dy, dz) => Array.from({ length: 10 }, (_, i) => {
    const x = (i * 3.8 + dx).toFixed(3).padStart(8, ' ');
    const y = (Math.sin(i) * 2 + dy).toFixed(3).padStart(8, ' ');
    const z = (Math.cos(i) * 2 + dz).toFixed(3).padStart(8, ' ');
    const resi = String(i + 1).padStart(4, ' ');
    return `ATOM  ${String(i + 1).padStart(5, ' ')}  CA  ALA A${resi}    ${x}${y}${z}  1.00 90.00           C`;
  }).join('\n');
  const hPdb = makePdb(0, 0, 0);
  const tPdb = makePdb(5, -3, 2);
  const sup = superposePdbOntoHuman(hPdb, tPdb, 'AAAAAAAAAA', 'AAAAAAAAAA');
  assert.ok(sup, 'superposition should succeed');
  assert.equal(sup.alignedPairs, 10);
  assert.ok(sup.rmsd < 0.01, `expected near-zero RMSD, got ${sup.rmsd}`);

  const conf = classifyClinvarTriage({ significance: 'Conflicting classifications of pathogenicity', reviewStatus: 'criteria provided, conflicting interpretations', position: 175 }, 175, 0.91);
  assert.equal(conf.isConflicting, true);
  assert.equal(conf.isDiscordant, true);
  const hi = classifyClinvarTriage({ significance: 'Uncertain significance', reviewStatus: 'criteria provided, multiple submitters, no conflicts', position: 10 }, 175, 0.1);
  assert.equal(hi.isHighSub, true);
  assert.equal(hi.isDiscordant, false);
});

test('5 new features: RFLP check, 3D divergence, multi-variant matrix, AI prompt, mouse GRCm39 PAM Atlas', async () => {
  const {
    findRflpSiteChanges,
    computePerResidueDivergence,
    buildMultiVariantMatrix,
    buildStructuredAiPrompt,
  } = await import('../public/js/utils.js');

  // 1. RFLP digest check: introducing EcoRI (GAATTC) -> GAIN; destroying BamHI (GGATCC) -> LOSS
  const wt = 'AAAAAAAAAGGATCCAAAAAAAGAAATGCAAAAAAAAA';
  const mut = 'AAAAAAAAAGCATCCAAAAAAAGAATTCAAAAAAAAAA';
  const rflp = findRflpSiteChanges(wt, mut);
  assert.ok(rflp.some((c) => c.name === 'EcoRI' && c.action === 'GAIN'), `Expected EcoRI GAIN, got ${JSON.stringify(rflp)}`);
  assert.ok(rflp.some((c) => c.name === 'BamHI' && c.action === 'LOSS'), `Expected BamHI LOSS, got ${JSON.stringify(rflp)}`);

  // 2. Per-residue 3D divergence (Å)
  const makePdb = (dx, shiftLast = 0) => Array.from({ length: 6 }, (_, i) => {
    const x = (i * 3.8 + dx + (i === 5 ? shiftLast : 0)).toFixed(3).padStart(8, ' ');
    const y = (0).toFixed(3).padStart(8, ' ');
    const z = (0).toFixed(3).padStart(8, ' ');
    const resi = String(i + 1).padStart(4, ' ');
    return `ATOM  ${String(i + 1).padStart(5, ' ')}  CA  ALA A${resi}    ${x}${y}${z}  1.00 90.00           C`;
  }).join('\n');
  const divMap = computePerResidueDivergence(makePdb(0), 'AAAAAA', makePdb(0, 5.0), 'AAAAAA', null, null);
  assert.equal(Object.keys(divMap).length, 6);
  assert.ok(divMap[6] > 4.0, `Expected shifted residue > 4 Å, got ${divMap[6]}`);

  // 3. Multi-variant comparison matrix
  const mockData = {
    human: {
      symbol: 'TP53',
      uniprot: { sequence: 'M'.repeat(300) },
      pfamDomains: [{ name: 'P53', start: 100, end: 290 }],
      clinvar: { items: [{ position: 175, proteinChange: 'p.R175H', significance: 'Pathogenic' }] },
      clinvarConservation: { plpMissense: { total: 10, mmExact: 10, zfExact: 9, mmPct: 100, zfPct: 90 } },
    },
    selectedZebrafish: { symbol: 'tp53', alleles: { total: 1 }, phenotypes: { total: 2 } },
    selectedMouse: { symbol: 'Trp53', alleles: { total: 3 }, phenotypes: { total: 4 } },
    alignments: {},
  };
  const matrix = buildMultiVariantMatrix('p.R175H, p.R248Q, badvar', mockData);
  assert.equal(matrix.length, 3);
  assert.equal(matrix[0].valid, true);
  assert.equal(matrix[0].domain, 'P53');
  assert.equal(matrix[0].clinvarSig, 'Pathogenic');
  assert.equal(matrix[2].valid, false);

  // 4. Zero-key structured AI design prompt (standard + classroom-safe)
  const promptStd = buildStructuredAiPrompt({ data: mockData, parsedVariant: { label: 'p.R175H' }, classroomSafe: false });
  assert.match(promptStd, /TP53/);
  assert.match(promptStd, /p\.R175H/);
  const promptSafe = buildStructuredAiPrompt({ data: mockData, parsedVariant: { label: 'p.R175H' }, classroomSafe: true });
  assert.match(promptSafe, /Classroom|Lab-Safe/i);

  // 5. Mouse GRCm39 PAM column in Atlas summary JSON
  const sumPath = path.join(process.cwd(), 'data', 'modelability_atlas_summary.json');
  const summary = JSON.parse(await fs.readFile(sumPath, 'utf-8'));
  assert.ok(summary.subsets.missense_vus.mm_tractable_pam20_pct > 70);
  assert.ok(summary.subsets.missense_plp.mm_tractable_pam20_pct > 90);
});
