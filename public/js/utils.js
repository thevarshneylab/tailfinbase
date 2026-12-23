// Utility helpers: escaping, HGVS variant parsing, alignment math, stage sorting, Markdown export

export function esc(val) {
  return String(val ?? '')
    .replace(/&/g, '&amp;')
    .replace(/</g, '&lt;')
    .replace(/>/g, '&gt;')
    .replace(/"/g, '&quot;')
    .replace(/'/g, '&#39;');
}

// Safely render biological markup (<sup>, <sub>, <i>, <em>) in ZFIN allele/fish names & phenotypes
export function sanitizeZfinHtml(val) {
  return esc(val)
    .replace(/&lt;(\/?)(sup|sub|i|em)&gt;/gi, (_, slash, tag) => `<${slash}${tag.toLowerCase()}>`);
}

export function fmtNum(n) {
  if (n === null || n === undefined || Number.isNaN(Number(n))) return '—';
  return Number(n).toLocaleString();
}

export function fmtDec(n, d = 2) {
  if (n === null || n === undefined || Number.isNaN(Number(n))) return '—';
  return Number(n).toFixed(d);
}

// Curated rare-disease zebrafish examples showcasing 1:1 orthologs, 1:2 ohnolog duplications, and classic mutants
export const EXAMPLE_GENES = [
  { symbol: 'KARS1', variant: 'p.L302F', note: 'Hearing loss / Neuro · p.L330F mito iso.', wgd: false },
  { symbol: 'TP53', variant: 'p.R175H', note: 'Li-Fraumeni · Rich ZFIN & MGI', wgd: false },
  { symbol: 'SCN1A', variant: 'p.R1648H', note: 'Dravet syndrome · 98% Mouse vs 1:2 Fish', wgd: true },
  { symbol: 'SHH', variant: 'p.R105C', note: 'Holoprosencephaly · shha/shhb', wgd: true },
  { symbol: 'NF1', variant: 'p.R1276Q', note: 'Neurofibromatosis · nf1a/nf1b', wgd: true },
  { symbol: 'SOX10', variant: 'p.S135T', note: 'Waardenburg · Neural crest', wgd: false },
  { symbol: 'CHD7', variant: 'p.R2319C', note: 'CHARGE syndrome · Craniofacial', wgd: false },
  { symbol: 'FGFR3', variant: 'p.G380R', note: 'Achondroplasia · Skeletal', wgd: false },
  { symbol: 'DMD', variant: 'p.R3381*', note: 'Duchenne MD · sapje / mdx models', wgd: false },
];

// Amino acid tables
export const AA3_TO_1 = {
  ala: 'A', arg: 'R', asn: 'N', asp: 'D', cys: 'C', gln: 'Q', glu: 'E', gly: 'G',
  his: 'H', ile: 'I', leu: 'L', lys: 'K', met: 'M', phe: 'F', pro: 'P', ser: 'S',
  thr: 'T', trp: 'W', tyr: 'Y', val: 'V', ter: '*', stop: '*',
};
export const AA1_TO_3 = {
  A: 'Ala', R: 'Arg', N: 'Asn', D: 'Asp', C: 'Cys', Q: 'Gln', E: 'Glu', G: 'Gly',
  H: 'His', I: 'Ile', L: 'Leu', K: 'Lys', M: 'Met', F: 'Phe', P: 'Pro', S: 'Ser',
  T: 'Thr', W: 'Trp', Y: 'Tyr', V: 'Val', '*': 'Ter',
};

const AA_GROUP = {
  G: 'aliphatic', A: 'aliphatic',
  V: 'hydrophobic', L: 'hydrophobic', I: 'hydrophobic', M: 'hydrophobic',
  F: 'aromatic', Y: 'aromatic', W: 'aromatic',
  S: 'polar', T: 'polar', C: 'polar', P: 'polar', N: 'polar', Q: 'polar',
  D: 'negative', E: 'negative',
  K: 'positive', R: 'positive', H: 'positive',
};

export function areSimilar(a, b) {
  if (!a || !b || a === '-' || b === '-') return false;
  if (a === b) return true;
  return Boolean(AA_GROUP[a] && AA_GROUP[a] === AA_GROUP[b]);
}

export function parseProteinVariant(str) {
  if (!str) return null;
  const s = String(str).trim().replace(/^p\./i, '').replace(/[()]/g, '');
  if (!s) return null;
  // 3-letter: Arg175His / Arg175* / Arg175Ter
  let m = s.match(/^([A-Za-z]{3})(\d+)([A-Za-z]{3}|\*|fs|del|dup)?$/);
  if (m) {
    const ref = AA3_TO_1[m[1].toLowerCase()];
    const altRaw = m[3] || '';
    const alt = altRaw ? (AA3_TO_1[altRaw.toLowerCase()] || altRaw) : '';
    if (ref) return { raw: str.trim(), ref, pos: Number(m[2]), alt, label: `p.${AA1_TO_3[ref] || ref}${m[2]}${alt ? (AA1_TO_3[alt] || alt) : ''}` };
  }
  // 1-letter: R175H / R3381* / R175
  m = s.match(/^([A-Za-z*])(\d+)([A-Za-z*]|fs|del|dup)?$/);
  if (m) {
    const ref = m[1].toUpperCase();
    const alt = m[3] ? (m[3].length === 1 ? m[3].toUpperCase() : m[3]) : '';
    return { raw: str.trim(), ref, pos: Number(m[2]), alt, label: `p.${ref}${m[2]}${alt}` };
  }
  // Numeric position only
  m = s.match(/^(\d+)$/);
  if (m) return { raw: str.trim(), ref: '', pos: Number(m[1]), alt: '', label: `pos ${m[1]}` };
  return null;
}

/**
 * Analyze a pairwise alignment at a specific 1-based human amino acid position.
 * Returns exact column index, zebrafish residue & position, conservation verdict,
 * ±10aa flanking identity %, and a window of columns for rendering.
 */
export function analyzeAlignmentAt(alignHuman, alignTarget, targetHumanPos, expectedRef = '', windowRadius = 22, speciesLabel = 'zebrafish') {
  if (!alignHuman || !alignTarget) return null;
  const len = Math.min(alignHuman.length, alignTarget.length);
  let hCount = 0;
  let fCount = 0;
  const cols = [];
  let targetIdx = -1;

  for (let i = 0; i < len; i++) {
    const hAA = alignHuman[i];
    const fAA = alignTarget[i];
    const hPos = hAA !== '-' ? ++hCount : null;
    const fPos = fAA !== '-' ? ++fCount : null;
    if (hPos === targetHumanPos && targetIdx === -1) targetIdx = i;
    const status =
      hAA === '-' || fAA === '-' ? 'gap'
        : hAA === fAA ? 'id'
        : areSimilar(hAA, fAA) ? 'sim'
        : 'mis';
    cols.push({ idx: i, hAA, fAA, hPos, fPos, status });
  }

  if (targetIdx === -1) {
    return { outOfRange: true, maxHumanPos: hCount, totalFishLen: fCount };
  }

  const hit = cols[targetIdx];
  const refMatchesSeq = !expectedRef || expectedRef === hit.hAA;

  const flankStart = Math.max(0, targetIdx - 10);
  const flankEnd = Math.min(cols.length - 1, targetIdx + 10);
  let flankTotal = 0;
  let flankId = 0;
  for (let i = flankStart; i <= flankEnd; i++) {
    flankTotal++;
    if (cols[i].status === 'id') flankId++;
  }
  const flankPct = flankTotal > 0 ? Math.round((flankId / flankTotal) * 100) : 0;

  let verdict = 'divergent';
  let verdictTitle = 'Not conserved at aligned position';
  let verdictDetail = '';
  if (hit.status === 'id') {
    verdict = 'conserved';
    verdictTitle = `Identical residue conserved in ${speciesLabel}`;
    verdictDetail = `Human ${AA1_TO_3[hit.hAA] || hit.hAA}${hit.hPos} maps directly to ${speciesLabel} ${AA1_TO_3[hit.fAA] || hit.fAA}${hit.fPos} (${flankPct}% local motif identity over ±10 aa). Strong candidate for direct CRISPR knock-in / base editing or human-rescue assay.`;
  } else if (hit.status === 'sim') {
    verdict = 'similar';
    verdictTitle = 'Physicochemically similar substitution';
    verdictDetail = `Human ${AA1_TO_3[hit.hAA] || hit.hAA}${hit.hPos} aligns to similar ${speciesLabel} residue ${AA1_TO_3[hit.fAA] || hit.fAA}${hit.fPos} (${flankPct}% local motif identity). Functional rescue with human WT vs. mutant mRNA/cDNA is recommended alongside knock-in evaluation.`;
  } else if (hit.status === 'gap') {
    verdict = 'divergent';
    verdictTitle = `Aligned to an insertion / gap in ${speciesLabel}`;
    verdictDetail = `Human position ${hit.hPos} (${hit.hAA}) has no direct aligned counterpart in the ${speciesLabel} canonical protein (${flankPct}% local identity). Consider null/loss-of-function modeling with human rescue.`;
  } else {
    verdict = 'divergent';
    verdictTitle = `Divergent residue in ${speciesLabel}`;
    verdictDetail = `Human ${AA1_TO_3[hit.hAA] || hit.hAA}${hit.hPos} aligns to ${speciesLabel} ${AA1_TO_3[hit.fAA] || hit.fAA}${hit.fPos} (${flankPct}% local identity). Check whether flanking functional domains are conserved before attempting knock-in.`;
  }

  const wStart = Math.max(0, targetIdx - windowRadius);
  const wEnd = Math.min(cols.length, targetIdx + windowRadius + 1);

  return {
    outOfRange: false,
    targetIdx,
    hit,
    refMatchesSeq,
    expectedRef,
    flankPct,
    verdict,
    verdictTitle,
    verdictDetail,
    maxHumanPos: hCount,
    totalFishLen: fCount,
    window: cols.slice(wStart, wEnd),
    colsCount: cols.length,
  };
}

/**
 * Compute exact % identity within a human 1-based [start, end] domain interval
 * from a pairwise alignment (source = human, target = zebrafish or mouse).
 */
export function computeDomainConservation(alignHuman, alignTarget, start, end) {
  if (!alignHuman || !alignTarget || !start || !end) return null;
  const len = Math.min(alignHuman.length, alignTarget.length);
  let hPos = 0;
  let total = 0;
  let identical = 0;
  for (let i = 0; i < len; i++) {
    const h = alignHuman[i];
    if (h !== '-') hPos++;
    if (hPos >= start && hPos <= end && h !== '-') {
      total++;
      if (h === alignTarget[i]) identical++;
    }
    if (hPos > end) break;
  }
  return total > 0 ? Math.round((identical / total) * 100) : null;
}

// Zebrafish developmental stage chronological ordering
const STAGE_ORDER = [
  'zygote', 'cleavage', 'blastula', 'gastrula', 'segmentation',
  'pharyngula', 'hatching', 'larval', 'juvenile', 'adult', 'post-juvenile', 'embryo',
];

export function stageSortRank(stageName) {
  const s = (stageName || '').toLowerCase();
  const theiler = s.match(/theiler\s*stage\s*(\d+)/i);
  if (theiler) return 20 + Number(theiler[1]);
  const eDay = s.match(/e(\d+(\.\d+)?)/i);
  if (eDay) return 15 + Number(eDay[1]);
  if (s.includes('postnatal') || s.includes('newborn')) return 60;
  if (s.includes('weaning') || s.includes('adolescent')) return 70;
  if (s.includes('young adult') || s.includes('adult')) return 80;
  for (let i = 0; i < STAGE_ORDER.length; i++) {
    if (s.includes(STAGE_ORDER[i])) return i;
  }
  return 99;
}

export function clinSigTone(sig) {
  const s = (sig || '').toLowerCase();
  if (s.includes('pathogenic') && !s.includes('conflict')) return 'bad';
  if (s.includes('benign')) return 'good';
  if (s.includes('uncertain') || s.includes('vus') || s.includes('conflict')) return 'warn';
  return 'neutral';
}

export function formatMarkdownReport(data, parsedVar, zfAnalysis, mmAnalysis) {
  const h = data.human || {};
  const z = data.selectedZebrafish || {};
  const m = data.selectedMouse || {};
  const g = h.gnomad || {};
  const lines = [];
  lines.push(`# TailFinBase Report: ${h.symbol || data.query}`);
  lines.push(`*Generated ${new Date(data.fetchedAt).toUTCString()}*`);
  lines.push('');
  lines.push(`## Side-by-Side Vertebrate Comparison`);
  lines.push(`| Metric | Zebrafish (*Danio rerio*) | Mouse (*Mus musculus*) |`);
  lines.push(`| :--- | :--- | :--- |`);
  lines.push(`| Ortholog | *${z.symbol || '—'}* (${z.zfinId || '—'}) | *${m.symbol || '—'}* (${m.mgiId || '—'}) |`);
  lines.push(`| Multiplicity | 1:${data.zebrafishOrthologs?.length || 0}${data.hasOhnologDuplication ? ' (WGD duplication)' : ''} | 1:${data.mouseOrthologs?.length || 0} |`);
  lines.push(`| AA Identity | ${z.orthology?.percId ? `${z.orthology.percId.toFixed(1)}%` : '—'} | ${m.orthology?.percId ? `${m.orthology.percId.toFixed(1)}%` : '—'} |`);
  lines.push(`| Consensus | ${z.orthology?.allianceScore != null ? `${z.orthology.allianceScore}/${z.orthology.allianceTotal}` : '—'} | ${m.orthology?.allianceScore != null ? `${m.orthology.allianceScore}/${m.orthology.allianceTotal}` : '—'} |`);
  lines.push(`| Curated Alleles | ${z.alleles?.total ?? 0} (ZFIN) | ${m.alleles?.total ?? 0} (MGI) |`);
  lines.push(`| Phenotypes / Models | ${z.phenotypes?.total ?? 0} / ${z.models?.total ?? 0} | ${m.phenotypes?.total ?? 0} / ${m.models?.total ?? 0} |`);
  if (parsedVar) {
    const zPos = zfAnalysis && !zfAnalysis.outOfRange ? `${zfAnalysis.hit.hAA}${zfAnalysis.hit.hPos} → ${zfAnalysis.hit.fAA}${zfAnalysis.hit.fPos ?? 'gap'} (${zfAnalysis.verdict})` : '—';
    const mPos = mmAnalysis && !mmAnalysis.outOfRange ? `${mmAnalysis.hit.hAA}${mmAnalysis.hit.hPos} → ${mmAnalysis.hit.fAA}${mmAnalysis.hit.fPos ?? 'gap'} (${mmAnalysis.verdict})` : '—';
    lines.push(`| Variant ${parsedVar.label} | ${zPos} | ${mPos} |`);
  }
  lines.push('');

  lines.push(`## Human Constraint (gnomAD v4)`);
  lines.push(`- **pLI:** ${fmtDec(g.pLI, 3)} | **o/e LoF:** ${fmtDec(g.oe_lof, 2)} | **LOEUF:** ${fmtDec(g.oe_lof_upper, 2)} | **o/e Mis:** ${fmtDec(g.oe_mis, 2)} | **Mis Z:** ${fmtDec(g.mis_z, 2)}`);
  lines.push('');

  if (h.omimDiseases?.length) {
    lines.push(`## Human Mendelian Diseases (OMIM / UniProt)`);
    if (h.omimGeneId) lines.push(`- **Gene MIM:** [OMIM:${h.omimGeneId}](https://omim.org/entry/${h.omimGeneId})`);
    if (h.panelApp?.modesOfInheritance?.length) lines.push(`- **Inheritance:** ${h.panelApp.modesOfInheritance.join('; ')}`);
    if (h.panelApp?.greenCount) lines.push(`- **PanelApp Diagnostic Panels:** ${h.panelApp.greenCount} Green / ${h.panelApp.totalPanels} total`);
    h.omimDiseases.slice(0, 6).forEach((d) => {
      const tag = [d.acronym, d.mim ? `OMIM:${d.mim}` : ''].filter(Boolean).join(', ');
      lines.push(`- **${d.name}**${tag ? ` (${tag})` : ''}: ${d.description}`);
    });
    lines.push('');
  }

  if (h.diseases?.rows?.length) {
    lines.push(`## Top Human Diseases (OpenTargets)`);
    h.diseases.rows.slice(0, 6).forEach((d) => {
      const mim = d.omimIds?.length ? ` · OMIM:${d.omimIds.join(', ')}` : '';
      lines.push(`- ${d.name} (${d.id}${mim}) — score ${d.score.toFixed(2)}`);
    });
    lines.push('');
  }

  lines.push(`## Direct Links`);
  if (h.omimGeneId) lines.push(`- OMIM: https://omim.org/entry/${h.omimGeneId}`);
  if (z.zfinId) lines.push(`- ZFIN: https://zfin.org/${z.zfinId.replace(/^ZFIN:/, '')}`);
  if (m.mgiId) lines.push(`- MGI: https://www.informatics.jax.org/marker/${m.mgiId}`);
  if (h.symbol) lines.push(`- gnomAD: https://gnomad.broadinstitute.org/gene/${h.symbol}?dataset=gnomad_r4`);
  if (h.symbol) lines.push(`- ClinVar: https://www.ncbi.nlm.nih.gov/clinvar/?term=${h.symbol}[gene]`);
  return lines.join('\n');
}

export function fmtAF(af) {
  if (af === null || af === undefined) return 'Absent';
  const n = Number(af);
  if (!Number.isFinite(n) || n === 0) return 'Absent';
  if (n < 0.001) return n.toExponential(2);
  return n.toFixed(4);
}

const ORGAN_SYSTEMS = [
  { key: 'neuro', label: 'Neuro / CNS / Seizure', re: /\b(seizure|epilep\w*|brain|cerebr\w*|neuro\w*|leukoencephal\w*|ataxia|microceph\w*|encephalop\w*|cognitive|intellectual|speech|motor|axon\w*|peripheral nerve|spinal cord|hypotonia|spastic\w*|behav\w*|synap\w*|neuron\w*|myelin\w*|optic tectum|dendritic spine)\b/i },
  { key: 'hearing', label: 'Hearing / Ear', re: /\b(deaf\w*|hearing|sensorineural|cochlea\w*|auditory|ear|otolith|inner ear|lateral line|hair cell)\b/i },
  { key: 'vision', label: 'Vision / Eye', re: /\b(eye|retina\w*|visual|vision|blind\w*|lens|cataract\w*|cornea\w*|photoreceptor\w*|coloboma|ocular|microphthal\w*|optic (?!tectum)\w*)\b/i },
  { key: 'cardiac', label: 'Cardiac / Vascular', re: /\b(heart|cardiac|cardiomyop\w*|arrhythm\w*|electrocardiog\w*|ventric\w*|atrial|vascular|blood vessel|aort\w*|hemorrhag\w*|pericard\w*|circulat\w*|cardiovasc\w*)\b/i },
  { key: 'skeletal', label: 'Skeletal / Craniofacial', re: /\b(skelet\w*|bone|craniofac\w*|skull|jaw|cleft|limb|cartilage|vertebr\w*|short stature|dwarf\w*|achondro\w*|osteogen\w*|fin|fins|facial|palate|mandib\w*|caudal fin|pectoral fin)\b/i },
  { key: 'muscle', label: 'Muscle / Neuromuscular', re: /\b(muscle|muscular|myopath\w*|myofib\w*|somite|atrophy|weakness|sarcolemma|dystroph\w*|locomot\w*|swim\w*)\b/i },
  { key: 'metabolic', label: 'Metabolic / Liver', re: /\b(liver|hepat\w*|metabol\w*|mitochondr\w*|lactic|glyco\w*|lipid|glucose|diabetes|enzyme|yolk|pancrea\w*)\b/i },
  { key: 'renal', label: 'Renal / Kidney', re: /\b(kidney|renal|nephro\w*|pronephr\w*|glomerul\w*|urinary|cyst\w*)\b/i },
  { key: 'immune', label: 'Blood / Immune', re: /\b(blood|anemi\w*|hemato\w*|heme|immune|lymph\w*|leuk\w*|platelet|macrophage|neutrophil|spleen|thymus|erythro\w*)\b/i },
  { key: 'growth', label: 'Growth / Viability', re: /\b(lethal\w*|viabil\w*|mortality|death|growth|weight|body length|survival|embryon\w*|premature|failure to thrive|shortened)\b/i },
  { key: 'skin', label: 'Skin / Pigment / Crest', re: /\b(skin|pigment\w*|melano\w*|hair|coat|neural crest|dermat\w*|epiderm\w*|alopecia|stripe\w*)\b/i },
  { key: 'cancer', label: 'Tumor / Cancer', re: /\b(tumor|tumour|neoplasm|cancer|carcinom\w*|sarcom\w*|leukem\w*|lymphom\w*|melanom\w*|gliom\w*|adenom\w*|malignan\w*)\b/i },
];

export function computePhenotypeConcordance(hpoItems = [], zfPhenos = [], mmPhenos = [], impcPhenos = []) {
  const hTerms = (hpoItems || []).map((p) => p.label || '').filter(Boolean);
  const zTerms = (zfPhenos || []).map((p) => String(p.statement || '').replace(/<[^>]+>/g, '')).filter(Boolean);
  const mTerms = [
    ...(mmPhenos || []).map((p) => String(p.statement || '').replace(/<[^>]+>/g, '')),
    ...(impcPhenos || []).map((p) => p.mpTerm || ''),
  ].filter(Boolean);

  const matchTerms = (terms, re) => {
    const hits = terms.filter((t) => re.test(t));
    return { count: hits.length, samples: [...new Set(hits)].slice(0, 3) };
  };

  const rows = [];
  for (const sys of ORGAN_SYSTEMS) {
    const h = matchTerms(hTerms, sys.re);
    const z = matchTerms(zTerms, sys.re);
    const m = matchTerms(mTerms, sys.re);
    if (h.count || z.count || m.count) {
      rows.push({
        key: sys.key,
        label: sys.label,
        human: h,
        zebrafish: z,
        mouse: m,
        humanRelevant: h.count > 0,
      });
    }
  }
  rows.sort((a, b) => {
    const score = (r) => (r.human.count ? 10 : 0) + (r.zebrafish.count ? 3 : 0) + (r.mouse.count ? 3 : 0);
    return score(b) - score(a);
  });

  const humanSys = rows.filter((r) => r.human.count > 0);
  const zfOverlap = humanSys.filter((r) => r.zebrafish.count > 0).length;
  const mmOverlap = humanSys.filter((r) => r.mouse.count > 0).length;
  return {
    rows,
    totalHumanSystems: humanSys.length,
    zfOverlap,
    mmOverlap,
    hasHuman: hTerms.length > 0,
    hasZf: zTerms.length > 0,
    hasMm: mTerms.length > 0,
  };
}

/**
 * Transparent 0-100 Model Suitability Score (Zebrafish vs. Mouse).
 * Every sub-score is explicitly returned so clinicians can inspect exact weights.
 */
export const DEFAULT_SUITABILITY_WEIGHTS = { seq: 35, ortho: 15, models: 20, conc: 20, expr: 10 };

export const SUITABILITY_CALIBRATION_BENCHMARK = {
  provenance: 'Initial heuristic weights derived from clinical genetics modeling practice (variant conservation > phenotype concordance & existing models > orthology cleanliness > atlas depth). Not yet trained via supervised regression — adjust sliders to fit your assay.',
  retrospectivePanel: [
    { gene: 'FGFR3', outcome: 'Strong vertebrate precedent', expectedLeader: 'Mouse / Zebrafish', note: 'Achondroplasia p.G380R conserved in mouse/fish; both show skeletal phenotypes.' },
    { gene: 'TP53', outcome: 'Strong vertebrate precedent', expectedLeader: 'Mouse / Zebrafish', note: 'Deeply conserved DNA-binding domain, rich MGI/ZFIN allele sets.' },
    { gene: 'KARS1', outcome: 'Strong zebrafish/mouse precedent', expectedLeader: 'Zebrafish / Mouse', note: '1:1 orthologs, high P/LP conservation, neuropathy/hearing phenotypes.' },
    { gene: 'SCN1A', outcome: 'Nuanced (ohnolog + channelopathy)', expectedLeader: 'Mouse (+ iPSC MEA)', note: 'Zebrafish has scn1lab/scn1laa ohnologs; Dravet models exist in both, plus iPSC neurons on MEA.' },
    { gene: 'BRCA2', outcome: 'Partial caveat (lower seq ID)', expectedLeader: 'Mouse', note: 'Low zebrafish overall identity; mouse conditional KOs and human cell assays dominate.' },
    { gene: 'OR / rapid-evolving cluster', outcome: 'Weak vertebrate transfer', expectedLeader: 'Fallback / Human cellular', note: 'Paralog expansion reduces 1:1 fidelity and lowers score appropriately.' },
  ],
};

function normalizeWeights(custom) {
  const w = {
    seq: Math.max(0, Number(custom?.seq ?? DEFAULT_SUITABILITY_WEIGHTS.seq)),
    ortho: Math.max(0, Number(custom?.ortho ?? DEFAULT_SUITABILITY_WEIGHTS.ortho)),
    models: Math.max(0, Number(custom?.models ?? DEFAULT_SUITABILITY_WEIGHTS.models)),
    conc: Math.max(0, Number(custom?.conc ?? DEFAULT_SUITABILITY_WEIGHTS.conc)),
    expr: Math.max(0, Number(custom?.expr ?? DEFAULT_SUITABILITY_WEIGHTS.expr)),
  };
  const sum = w.seq + w.ortho + w.models + w.conc + w.expr;
  if (sum <= 0) return { ...DEFAULT_SUITABILITY_WEIGHTS };
  return {
    seq: (w.seq / sum) * 100,
    ortho: (w.ortho / sum) * 100,
    models: (w.models / sum) * 100,
    conc: (w.conc / sum) * 100,
    expr: (w.expr / sum) * 100,
  };
}

export function computeSuitabilityScore(data, zfAln, mmAln, conc, customWeights = null) {
  const W = normalizeWeights(customWeights);
  const calc = (model, mult, aln, isMouse) => {
    if (!model) return { total: 0, parts: [] };
    const percId = Number(model.orthology?.percId || 0);
    // 1. Sequence & variant conservation (0..1 fraction)
    let seqFrac = percId / 100;
    let seqNote = `${Math.round(percId)}% overall`;
    if (aln && !aln.outOfRange) {
      const resPts = aln.verdict === 'conserved' ? 15 : aln.verdict === 'similar' ? 9 : 2;
      const motifPts = ((aln.flankPct || 0) / 100) * 5;
      seqFrac = Math.min(1, ((percId / 100) * 15 + resPts + motifPts) / 35);
      seqNote = `${Math.round(percId)}% · ${aln.verdict} · ${aln.flankPct}% motif`;
    }

    // 2. Orthology cleanliness (0..1 fraction)
    const orthoFrac = mult === 1 ? 1 : mult === 2 ? 7 / 15 : mult > 2 ? 4 / 15 : 0;
    const orthoNote = mult === 1 ? '1:1 ortholog' : `1:${mult} duplication`;

    // 3. Existing curated models (0..1 fraction)
    const alleles = model.alleles?.total ?? 0;
    const phenos = model.phenotypes?.total ?? 0;
    const modelFrac = (Math.min(10, Math.log10(alleles + 1) * 6.5) + Math.min(10, Math.log10(phenos + 1) * 6.0)) / 20;

    // 4. Phenotype concordance vs Human HPO (0..1 fraction)
    const sim = isMouse ? data.phenotypeSimilarity?.mouse : data.phenotypeSimilarity?.zebrafish;
    const ov = isMouse ? conc?.mmOverlap : conc?.zfOverlap;
    const totH = conc?.totalHumanSystems || 0;
    let concFrac = 0;
    let concNote = 'No HPO overlap';
    if (sim?.bestScore) {
      concFrac = Math.min(1, ((sim.averageScore || sim.bestScore * 0.6) * 1.6) / 20);
      concNote = `uPheno IC ${(sim.averageScore || 0).toFixed(1)}`;
    } else if (totH > 0) {
      concFrac = Math.min(1, ov / totH);
      concNote = `${ov}/${totH} systems`;
    }

    // 5. Expression & functional genomics depth (0..1 fraction)
    const hasAtlas = isMouse ? Boolean(model.impc && model.impc.pipelineState !== 'not_in_pipeline') : Boolean(model.daniocell);
    const hasExpr = Boolean(model.expression?.calls?.length);
    const exprFrac = ((hasAtlas ? 6 : 0) + (hasExpr ? 4 : 0)) / 10;
    const exprNote = isMouse
      ? (hasAtlas ? 'IMPC + Bgee' : (model.impc?.pipelineState === 'not_in_pipeline' ? 'Bgee (IMPC not tested)' : 'Bgee only'))
      : (hasAtlas ? 'Daniocell + Bgee' : 'Bgee only');

    const seqPts = Math.round(seqFrac * W.seq);
    const orthoPts = Math.round(orthoFrac * W.ortho);
    const modelPts = Math.round(modelFrac * W.models);
    const concPts = Math.round(concFrac * W.conc);
    const exprPts = Math.round(exprFrac * W.expr);

    const total = Math.min(100, seqPts + orthoPts + modelPts + concPts + exprPts);
    return {
      total,
      parts: [
        { key: 'seq', label: 'Conservation', score: seqPts, max: Math.round(W.seq), note: seqNote },
        { key: 'ortho', label: 'Orthology', score: orthoPts, max: Math.round(W.ortho), note: orthoNote },
        { key: 'models', label: 'Alleles/Models', score: modelPts, max: Math.round(W.models), note: `${alleles}a / ${phenos}p` },
        { key: 'conc', label: 'Concordance', score: concPts, max: Math.round(W.conc), note: concNote },
        { key: 'expr', label: 'Atlas Depth', score: exprPts, max: Math.round(W.expr), note: exprNote },
      ],
    };
  };

  return {
    zebrafish: calc(data.selectedZebrafish, data.zebrafishOrthologs?.length || 0, zfAln, false),
    mouse: calc(data.selectedMouse, data.mouseOrthologs?.length || 0, mmAln, true),
    weights: {
      seq: Math.round(W.seq),
      ortho: Math.round(W.ortho),
      models: Math.round(W.models),
      conc: Math.round(W.conc),
      expr: Math.round(W.expr),
    },
    isCustomWeights: Boolean(customWeights),
  };
}

/**
 * Detect isoform offset mismatches by scanning ClinVar allProteinChanges
 * when the queried reference AA does not match canonical UniProt.
 */
export function detectIsoformOffset(parsedVar, clinvarItems = []) {
  if (!parsedVar || !parsedVar.ref || !parsedVar.pos) return null;
  const targetShort = `${parsedVar.ref}${parsedVar.pos}${parsedVar.alt || ''}`;
  const targetPrefix = `${parsedVar.ref}${parsedVar.pos}`;
  for (const v of clinvarItems || []) {
    const rawList = (v.allProteinChanges || '').split(',').map((s) => s.trim()).filter(Boolean);
    const found = rawList.find((c) => c === targetShort || c.startsWith(targetPrefix));
    if (found && v.proteinChange && v.canonicalMatched && v.position && v.position !== parsedVar.pos) {
      const offset = parsedVar.pos - v.position;
      return {
        entered: targetShort,
        canonical: v.proteinChange,
        canonicalPos: v.position,
        offset,
        accession: v.accession || '',
        significance: v.significance || '',
      };
    }
  }
  return null;
}

export function parsePatientTerms(raw) {
  return String(raw || '')
    .split(/[,;\n]+/)
    .map((s) => s.trim().toLowerCase())
    .filter((s) => s.length >= 3)
    .slice(0, 8);
}

const CLINICAL_SYNONYMS = [
  ['hearing', 'deaf', 'deafness', 'auditor', 'sensorineural', 'cochle', 'dfnb', 'otolog', 'hard of hearing'],
  ['seizure', 'seizures', 'epilep', 'convuls', 'spasm'],
  ['vision', 'visual', 'blind', 'retin', 'optic', 'macul', 'ocular', 'eye', 'cataract'],
  ['heart', 'cardiac', 'cardiomyo', 'arrhythm', 'congenital heart'],
  ['kidney', 'renal', 'nephro', 'glomerul'],
  ['brain', 'cerebr', 'encephal', 'leukoencephal', 'microceph', 'neurodev'],
  ['muscle', 'myopath', 'hypoton', 'weakness', 'dystroph'],
  ['bone', 'skelet', 'dysplas', 'achondroplas', 'craniosynost', 'osteo'],
  ['ataxia', 'cerebell', 'gait'],
];

export function textMatchesPatient(text, terms = []) {
  if (!terms?.length || !text) return false;
  const low = String(text).toLowerCase();
  return terms.some((t) => {
    if (low.includes(t)) return true;
    const grp = CLINICAL_SYNONYMS.find((g) => g.some((s) => t.includes(s) || s.includes(t)));
    return grp ? grp.some((s) => low.includes(s)) : false;
  });
}

export function formatBatchCSV(rows = []) {
  const cols = [
    ['Human Gene', (r) => r.symbol],
    ['OMIM Gene', (r) => r.omimGeneId],
    ['pLI', (r) => r.pLI != null ? r.pLI.toFixed(3) : ''],
    ['LOEUF', (r) => r.loeuf != null ? r.loeuf.toFixed(2) : ''],
    ['Mis Z', (r) => r.misZ != null ? r.misZ.toFixed(2) : ''],
    ['Zebrafish Symbol', (r) => r.zfSymbol],
    ['Zebrafish Multiplicity', (r) => r.zfMult],
    ['Zebrafish %ID', (r) => r.zfId ?? ''],
    ['ZFIN Alleles', (r) => r.zfAlleles],
    ['ZFIN Phenotypes', (r) => r.zfPhenos],
    ['Daniocell', (r) => r.hasDaniocell ? 'Yes' : 'No'],
    ['Zebrafish Score', (r) => r.zfScore],
    ['Mouse Symbol', (r) => r.mmSymbol],
    ['Mouse Multiplicity', (r) => r.mmMult],
    ['Mouse %ID', (r) => r.mmId ?? ''],
    ['MGI Alleles', (r) => r.mmAlleles],
    ['MGI Phenotypes', (r) => r.mmPhenos],
    ['IMPC Lethality', (r) => r.impcLethal || ''],
    ['Mouse Score', (r) => r.mmScore],
    ['GenCC Validity', (r) => r.genccTop || ''],
    ['PanelApp Green', (r) => r.panelAppGreen ?? ''],
    ['Recommended Model', (r) => r.recommended],
    ['Error', (r) => r.error || ''],
  ];
  const q = (v) => `"${String(v ?? '').replace(/"/g, '""')}"`;
  const lines = [cols.map(([h]) => q(h)).join(',')];
  for (const r of rows) {
    lines.push(cols.map(([, fn]) => q(fn(r))).join(','));
  }
  return lines.join('\n');
}

/**
 * Parse AlphaFold PDB CA atom coordinates and compute exact 3D Euclidean distances (Å)
 * from the queried variant residue to ClinVar Pathogenic/LP residues and active/binding sites.
 */
export function computePdbProximity(pdbText, targetPos, clinvarItems = [], uniprotFeatures = []) {
  if (!pdbText || !targetPos) return null;
  const coords = new Map();
  const lines = pdbText.split('\n');
  for (let i = 0; i < lines.length; i++) {
    const ln = lines[i];
    if (!ln.startsWith('ATOM  ')) continue;
    const atomName = ln.slice(12, 16).trim();
    if (atomName !== 'CA') continue;
    const resi = Number(ln.slice(22, 26).trim());
    if (!resi || coords.has(resi)) continue;
    const x = Number(ln.slice(30, 38).trim());
    const y = Number(ln.slice(38, 46).trim());
    const z = Number(ln.slice(46, 54).trim());
    if (Number.isFinite(x) && Number.isFinite(y) && Number.isFinite(z)) {
      coords.set(resi, [x, y, z]);
    }
  }
  const t = coords.get(Number(targetPos));
  if (!t) return null;
  const dist = (a, b) => Math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2);

  const pathResidues = [];
  const seenP = new Set();
  for (const v of clinvarItems || []) {
    if (!v.position || v.position === Number(targetPos) || seenP.has(v.position)) continue;
    if (clinSigTone(v.significance) !== 'bad') continue;
    const c = coords.get(Number(v.position));
    if (!c) continue;
    seenP.add(v.position);
    pathResidues.push({ pos: Number(v.position), label: v.proteinChange || `pos ${v.position}`, dist: Number(dist(t, c).toFixed(1)) });
  }
  pathResidues.sort((a, b) => a.dist - b.dist);

  const siteResidues = [];
  const seenS = new Set();
  for (const f of uniprotFeatures || []) {
    if (f.type !== 'Active site' && f.type !== 'Binding site') continue;
    const p = Number(f.start);
    if (!p || seenS.has(p)) continue;
    const c = coords.get(p);
    if (!c) continue;
    seenS.add(p);
    siteResidues.push({ pos: p, type: f.type, label: f.description || f.type, dist: Number(dist(t, c).toFixed(1)) });
  }
  siteResidues.sort((a, b) => a.dist - b.dist);

  return {
    targetPos: Number(targetPos),
    nearestPath: pathResidues[0] || null,
    nearestSite: siteResidues[0] || null,
    pathsWithin8A: pathResidues.filter((r) => r.dist <= 8).length,
    sitesWithin8A: siteResidues.filter((r) => r.dist <= 8).length,
    pathPositions: pathResidues.slice(0, 20).map((r) => r.pos),
    sitePositions: siteResidues.slice(0, 15).map((r) => r.pos),
    topPath: pathResidues.slice(0, 4),
    topSite: siteResidues.slice(0, 3),
  };
}

/**
 * Organize loaded data into ACMG/AMP evidence criteria buckets (Evidence Support Only).
 */
export function computeACMGEvidence(data, parsedVar, variantScores, pdbProx) {
  const h = data.human || {};
  const g = h.gnomad || {};
  const z = data.selectedZebrafish || {};
  const m = data.selectedMouse || {};
  const selPos = parsedVar?.pos || null;
  const pfam = h.pfamDomains || [];
  const uniDoms = (h.uniprot?.features || []).filter((f) => ['Domain', 'Repeat', 'DNA binding', 'Zinc finger'].includes(f.type));
  const hitDom = selPos ? (pfam.find((d) => selPos >= d.start && selPos <= d.end) || uniDoms.find((d) => selPos >= d.start && selPos <= d.end)) : null;

  // PM1: Domain / Hotspot / Active-site proximity
  let pm1Status = 'neutral';
  const pm1Notes = [];
  if (hitDom) pm1Notes.push(`Inside ${hitDom.description} (${hitDom.start}–${hitDom.end})`);
  if (pdbProx?.nearestSite && pdbProx.nearestSite.dist <= 8) {
    pm1Notes.push(`${pdbProx.nearestSite.dist} Å from ${pdbProx.nearestSite.label} (pos ${pdbProx.nearestSite.pos})`);
  }
  if (pdbProx?.pathsWithin8A > 0) {
    pm1Notes.push(`${pdbProx.pathsWithin8A} ClinVar P/LP residue${pdbProx.pathsWithin8A > 1 ? 's' : ''} within 8 Å (nearest: ${pdbProx.nearestPath.label}, ${pdbProx.nearestPath.dist} Å)`);
  }
  if ((pdbProx?.nearestSite?.dist <= 6) || (pdbProx?.pathsWithin8A >= 2)) pm1Status = 'supporting';
  else if (hitDom || pdbProx?.pathsWithin8A === 1) pm1Status = 'partial';

  // PM2: Rarity / absence in gnomAD
  let pm2Status = 'neutral';
  let pm2Note = 'No variant-level gnomAD AF loaded';
  if (variantScores) {
    const af = variantScores.gnomadAf;
    if (af == null || af === 0) { pm2Status = 'supporting'; pm2Note = 'Absent from gnomAD exome/genome (PM2_Supporting)'; }
    else if (af < 0.0001) { pm2Status = 'supporting'; pm2Note = `Ultra-rare AF = ${fmtAF(af)} (<1e-4)`; }
    else if (af < 0.001) { pm2Status = 'partial'; pm2Note = `Low AF = ${fmtAF(af)} (<0.1%)`; }
    else { pm2Status = 'against'; pm2Note = `Common/elevated AF = ${fmtAF(af)} (check BA1/BS1)`; }
  }

  // PP2: Missense constraint
  const misZ = Number(g.mis_z ?? 0);
  const oeMis = g.oe_mis != null ? Number(g.oe_mis) : null;
  const pp2Status = misZ >= 3.09 ? 'supporting' : misZ >= 2.0 ? 'partial' : 'neutral';
  const pp2Note = g.mis_z != null
    ? `gnomAD Mis Z = ${misZ.toFixed(2)}${oeMis != null ? ` · o/e Mis = ${oeMis.toFixed(2)}` : ''} (≥3.09 constrained)`
    : 'No gnomAD constraint data';

  // PP3 / BP4: Computational prediction concordance
  let pp3Status = 'neutral';
  let pp3Note = 'Enter a coding missense variant for dbNSFP / AlphaMissense scores';
  if (variantScores) {
    const votes = [];
    if (variantScores.alphaMissense?.score != null) votes.push(variantScores.alphaMissense.score >= 0.564 ? 1 : variantScores.alphaMissense.score < 0.34 ? -1 : 0);
    if (variantScores.revel?.score != null) votes.push(variantScores.revel.score >= 0.644 ? 1 : variantScores.revel.score <= 0.29 ? -1 : 0);
    if (variantScores.cadd?.phred != null) votes.push(variantScores.cadd.phred >= 25 ? 1 : variantScores.cadd.phred < 15 ? -1 : 0);
    if (variantScores.sift?.pred) votes.push(variantScores.sift.pred === 'D' ? 1 : -1);
    const dam = votes.filter((v) => v === 1).length;
    const ben = votes.filter((v) => v === -1).length;
    if (dam >= 3) { pp3Status = 'supporting'; pp3Note = `${dam}/${votes.length} predictors damaging (AM/REVEL/CADD/SIFT)`; }
    else if (ben >= 3) { pp3Status = 'against'; pp3Note = `${ben}/${votes.length} predictors benign-leaning (check BP4)`; }
    else { pp3Status = 'partial'; pp3Note = `Mixed predictions (${dam} damaging, ${ben} benign of ${votes.length})`; }
  }

  // PS3 / BS3: Existing functional/animal model context
  const zModels = (z.models?.total ?? 0) + (z.phenotypes?.total ?? 0);
  const mModels = (m.models?.total ?? 0) + (m.phenotypes?.total ?? 0);
  const ps3Status = (zModels > 0 || mModels > 0) ? 'partial' : 'neutral';
  const ps3Note = (zModels || mModels)
    ? `Existing literature models: ${z.phenotypes?.total ?? 0} ZFIN & ${m.phenotypes?.total ?? 0} MGI phenotypes — check variant-specific rescue/KI PMIDs before applying PS3/BS3.`
    : 'No curated animal model phenotypes yet — strong opportunity for novel functional study.';

  return [
    { code: 'PM1', title: 'Mutational Hotspot / Domain', status: pm1Status, note: pm1Notes.join(' · ') || 'No domain or 3D hotspot overlap detected' },
    { code: 'PM2', title: 'Population Frequency (Rarity)', status: pm2Status, note: pm2Note },
    { code: 'PP2', title: 'Missense Constraint (Gene)', status: pp2Status, note: pp2Note },
    { code: 'PP3', title: 'In-Silico Concordance', status: pp3Status, note: pp3Note },
    { code: 'PS3', title: 'Animal / Functional Context', status: ps3Status, note: ps3Note },
  ];
}

const CROSSWALK_ORGANS = [
  { key: 'brain', label: 'Brain / CNS', gtex: /brain|cerebell|cortex|hippocamp|amygdala|substantia|putamen|caudate|nerve|spinal/i, dc: /brain|neural|neuron|cns|glial|oligodendro|astro|telencephal|diencephal|hindbrain|midbrain|spinal|crest/i, bgee: /brain|nervous|cerebr|telencephal|hindbrain|midbrain|neural|spinal|cortex|cerebell/i },
  { key: 'ear', label: 'Ear / Sensory', gtex: /^$/, dc: /ear|otic|hair cell|neuromast|lateral line|sensory|auditory/i, bgee: /ear|otic|cochlea|vestibul|lateral line|neuromast/i },
  { key: 'eye', label: 'Eye / Retina', gtex: /^$/, dc: /eye|optic|retina|lens|photoreceptor|pigment epith|cornea/i, bgee: /eye|retina|optic|lens|cornea/i },
  { key: 'heart', label: 'Heart / Vascular', gtex: /heart|artery|aorta|coronary/i, dc: /heart|cardi|myocard|endocard|vascular|endothel|pericard|vascul/i, bgee: /heart|cardiac|ventricle|atrium|artery|aorta|blood vessel/i },
  { key: 'muscle', label: 'Skeletal Muscle', gtex: /muscle/i, dc: /muscle|somit|myo|sarco|fast muscle|slow muscle/i, bgee: /muscle|somite|myotome|diaphragm/i },
  { key: 'liver', label: 'Liver / Biliary', gtex: /liver/i, dc: /liver|hepat|biliary/i, bgee: /liver|hepat/i },
  { key: 'kidney', label: 'Kidney / Renal', gtex: /kidney/i, dc: /kidney|pronephr|renal|nephro|cloaca/i, bgee: /kidney|renal|pronephros|metanephros/i },
  { key: 'blood', label: 'Blood / Immune', gtex: /blood|spleen|lymph|bone marrow/i, dc: /blood|hemato|erythro|leuko|macrophage|neutrophil|myeloid|lymph|thymus|immune/i, bgee: /blood|spleen|thymus|bone marrow|hemato|lymph/i },
  { key: 'skin', label: 'Skin / Pigment', gtex: /skin/i, dc: /skin|epiderm|periderm|keratino|melano|xantho|irido|pigment/i, bgee: /skin|epiderm|dermis|integument/i },
  { key: 'gut', label: 'Intestine / GI', gtex: /colon|esophagus|stomach|intestine/i, dc: /intestin|gut|entero|endoderm|esophag|digest/i, bgee: /intestine|gut|stomach|colon|esophagus|digestive/i },
  { key: 'pancreas', label: 'Pancreas', gtex: /pancreas/i, dc: /pancrea|islet|beta cell|acinar/i, bgee: /pancreas/i },
  { key: 'gonad', label: 'Gonad / Germ', gtex: /testis|ovary|uterus/i, dc: /germ|gonad|ovary|testis|pgc/i, bgee: /testis|ovary|gonad|germ/i },
  { key: 'bone', label: 'Bone / Cartilage', gtex: /^$/, dc: /cartilage|chondro|skeletal|craniofac|osteo|fin|pharyngeal arch/i, bgee: /cartilage|bone|skeleton|fin|limb|craniofac/i },
];

export function computeTissueCrosswalk(gtex, daniocell, zfExprCalls = [], mmExprCalls = []) {
  const gRows = gtex?.tissues || [];
  const dcRows = [...(daniocell?.topTissues || []), ...(daniocell?.topCellTypes || [])];
  const rows = [];
  for (const org of CROSSWALK_ORGANS) {
    const gHit = gRows.filter((t) => org.gtex.test(t.tissue)).sort((a, b) => b.tpm - a.tpm)[0] || null;
    const dcHit = dcRows.filter((c) => org.dc.test(`${c.name} ${c.tissue || ''}`)).sort((a, b) => b.pct - a.pct)[0] || null;
    const zHit = (zfExprCalls || []).filter((c) => org.bgee.test(c.anatomy)).sort((a, b) => b.score - a.score)[0] || null;
    const mHit = (mmExprCalls || []).filter((c) => org.bgee.test(c.anatomy)).sort((a, b) => b.score - a.score)[0] || null;
    if (gHit || dcHit || zHit || mHit) {
      rows.push({ label: org.label, gtex: gHit, dc: dcHit, zf: zHit, mm: mHit });
    }
  }
  rows.sort((a, b) => (b.gtex?.tpm || 0) - (a.gtex?.tpm || 0));
  return rows.slice(0, 10);
}

export function computeAssayPlan(data, parsedVar, conc) {
  const h = data.human || {};
  const g = h.gnomad || {};
  const z = data.selectedZebrafish || {};
  const m = data.selectedMouse || {};
  const dc = z.daniocell;
  const pLI = Number(g.pLI ?? 0);
  const misZ = Number(g.mis_z ?? 0);
  const mop = (h.panelApp?.modesOfPathogenicity || []).join(' ').toLowerCase();
  const isLoF = pLI >= 0.9 || /loss of function|lof/i.test(mop);
  const isMis = misZ >= 3.09 || Boolean(parsedVar && parsedVar.alt && parsedVar.alt !== '*');
  const rf = h.rescueFeasibility;
  const mf = z.maternalFlag;
  const od = data.ohnologDiff;

  // Peak Daniocell window
  let peakStage = '24–72 hpf';
  if (dc?.stages?.length && dc?.stageMean?.length) {
    let bestIdx = 0;
    dc.stageMean.forEach((v, i) => { if (v > dc.stageMean[bestIdx]) bestIdx = i; });
    peakStage = `${dc.stages[bestIdx]} hpf`;
  }

  // Assay readouts by top human organ system
  const sysKeys = new Set((conc?.rows || []).filter((r) => r.humanRelevant).map((r) => r.key));
  const readouts = [];
  if (sysKeys.has('neuro')) readouts.push('Locomotor / swim-tracking & PTZ seizure assay (4–6 dpf), pERK / HuC brain imaging');
  if (sysKeys.has('hearing')) readouts.push('Lateral-line neuromast hair-cell viability (DASPEI / FM1-43, 3–5 dpf) & otolith morphology');
  if (sysKeys.has('vision')) readouts.push('Optokinetic response (OKR, 5 dpf), retinal histology & eye-size morphometry');
  if (sysKeys.has('cardiac')) readouts.push('Live heartbeat / fractional shortening & pericardial edema assay (48–96 hpf)');
  if (sysKeys.has('skeletal')) readouts.push('Alcian blue / Alizarin red craniofacial & jaw cartilage staining (4–5 dpf)');
  if (sysKeys.has('muscle')) readouts.push('Birefringence assay, phalloidin myofiber integrity & touch-evoked escape response');
  if (sysKeys.has('metabolic')) readouts.push('Yolk-sac lipid / Nile red, hepatocyte size & mitochondrial respiration (Seahorse)');
  if (sysKeys.has('cancer')) readouts.push('Tumor-prone mutant cross / apoptosis (TUNEL / acridine orange) after UV or drug stress');
  if (!readouts.length) readouts.push('Whole-mount morphological phenotyping (1–5 dpf), survival curve & RT-qPCR target validation');

  const fishSteps = [];
  if (od?.verdict === 'redundant') {
    fishSteps.push(`Lin et al. 2025 multiplex F0 crispant: 1–2 first-half domain gRNAs per ohnolog (${od.geneA.symbol} + ${od.geneB.symbol}; low toxicity up to 3 genes)`);
  } else {
    fishSteps.push(`Lin et al. 2025 F0 crispant: 1–2 first-half domain gRNAs (≥100 bp spacing, ~240 pg RNP; verify Lindel >75 in CRISPOR) scored near peak (${peakStage})`);
  }
  if (rf?.level === 'feasible' && isMis) {
    fishSteps.push(`1-cell pCS2+ human WT vs. mutant mRNA rescue (~${rf.cdsKb} kb CDS fits easily; 150–200 pg) to test LoF vs. GoF/DN mechanism`);
  } else if (rf?.level === 'hard') {
    fishSteps.push(`Skip full-length mRNA rescue (~${rf.cdsKb} kb > injection limit) — use UMAX base edit / knock-in or mini-gene`);
  }
  if (mf?.level === 'high') {
    fishSteps.push('Use translation-blocking MO or assay past 3–4 dpf to bypass high maternal mRNA deposit');
  }

  const mouseSteps = [
    m.impc?.lethalityFlag
      ? `IMPC flags "${m.impc.lethalityFlag}" → prefer conditional Cre/loxP (tissue-specific) or heterozygous knock-in rather than constitutive null`
      : (isLoF ? 'Constitutive or conditional Cre/loxP knockout line for mammalian organ fidelity' : 'Point-mutant CRISPR knock-in (KI) matching the exact conserved human residue'),
    'Standardized adult phenotyping (histology, behavior/EEG, audiology ABR, or imaging)',
  ];

  return {
    mechanism: isLoF && isMis ? 'LoF-intolerant + missense-sensitive' : isLoF ? 'Loss-of-function / haploinsufficient' : isMis ? 'Missense / potential GoF or DN' : 'Evaluate null & variant-specific',
    peakStage,
    fishTimeline: '2–4 weeks (F0 crispant + rescue)',
    mouseTimeline: '6–12 months (KI / conditional Cre)',
    fishSteps,
    mouseSteps,
    readouts: readouts.slice(0, 3),
  };
}

// ─── Variant-in-Model Allele Matcher (ZFIN / MGI / JAX) ───
const AA3_MAP = {
  A: 'Ala', R: 'Arg', N: 'Asn', D: 'Asp', C: 'Cys', Q: 'Gln', E: 'Glu',
  G: 'Gly', H: 'His', I: 'Ile', L: 'Leu', K: 'Lys', M: 'Met', F: 'Phe',
  P: 'Pro', S: 'Ser', T: 'Thr', W: 'Trp', Y: 'Tyr', V: 'Val', '*': 'Ter',
};

export function matchModelAllelesToVariant(alleles = [], alignedPos = null, humanPos = null, refAA = '', altAA = '') {
  if (!alleles?.length || (!alignedPos && !humanPos)) return [];
  const positions = [...new Set([alignedPos, humanPos].filter((p) => Number(p) > 0).map(Number))];
  const ref = String(refAA || '').toUpperCase().slice(0, 1);
  const alt = String(altAA || '').toUpperCase().slice(0, 1);
  const ref3 = AA3_MAP[ref] || '';
  const alt3 = AA3_MAP[alt] || '';

  const exactPatterns = [];
  const posPatterns = [];
  for (const p of positions) {
    if (ref && alt) {
      exactPatterns.push(new RegExp(`\\b${ref}${p}${alt}\\b`, 'i'));
      exactPatterns.push(new RegExp(`${ref}${p}${alt}(?![0-9])`, 'i'));
      if (ref3 && alt3) exactPatterns.push(new RegExp(`${ref3}${p}${alt3}`, 'i'));
    }
    posPatterns.push(new RegExp(`(?:[A-Z]|${Object.values(AA3_MAP).join('|')})${p}(?:[A-Z*]|fs|del|dup|ins|${Object.values(AA3_MAP).join('|')})(?![0-9])`, 'i'));
  }

  const hits = [];
  for (const a of alleles) {
    const hay = `${a.symbol || ''} ${a.name || ''} ${(a.synonyms || []).join(' ')}`;
    const isExact = exactPatterns.some((re) => re.test(hay));
    const isSamePos = !isExact && posPatterns.some((re) => re.test(hay));
    if (isExact || isSamePos) {
      hits.push({
        ...a,
        matchType: isExact ? 'exact' : 'same_position',
      });
    }
  }
  return hits.sort((a, b) => (a.matchType === 'exact' ? -1 : 1) - (b.matchType === 'exact' ? -1 : 1));
}

// ─── Drug Repurposing & Zebrafish Larval Screen Assayability ───
export function enrichDrugForZebrafish(drug, conc) {
  const name = String(drug?.name || drug?.drugName || '').toLowerCase();
  const mech = String(drug?.mechanismOfAction || drug?.actionType || '').toLowerCase();
  const sysKeys = new Set((conc?.rows || []).filter((r) => r.humanRelevant).map((r) => r.key));
  const phase = Number(drug?.phase ?? drug?.maxClinicalTrialPhase ?? 0);
  const isApproved = Boolean(drug?.isApproved || phase >= 4);

  let endpoint = 'Larval survival & gross morphology (1–5 dpf)';
  let assayability = 'Moderate';
  if (sysKeys.has('neuro') || /channel|gaba|glutamate|serotonin|dopamine|antiepilep|seizure|sodium|potassium/.test(mech + ' ' + name)) {
    endpoint = 'Automated swim-track / PTZ seizure & pERK assay (4–6 dpf)';
    assayability = 'High';
  } else if (sysKeys.has('cardiac') || /cardiac|beta|ace|calcium|angiotensin|myosin/.test(mech + ' ' + name)) {
    endpoint = 'High-speed heartbeat, arrhythmia & edema assay (48–96 hpf)';
    assayability = 'High';
  } else if (sysKeys.has('hearing') || /ototox|hair cell|aminoglycoside/.test(mech + ' ' + name)) {
    endpoint = 'Neuromast hair-cell viability (DASPEI / FM1-43, 3–5 dpf)';
    assayability = 'High';
  } else if (sysKeys.has('vision') || /retina|opsin|vegf/.test(mech + ' ' + name)) {
    endpoint = 'Optokinetic response (OKR, 5 dpf) & retinal histology';
    assayability = 'Moderate';
  } else if (sysKeys.has('cancer') || /kinase|tp53|mdm2|proteasome|parp|apoptosis/.test(mech + ' ' + name)) {
    endpoint = 'Xenograft / apoptosis (TUNEL, acridine orange) screen (2–5 dpf)';
    assayability = 'High';
  } else if (sysKeys.has('metabolic') || /mitochondr|lipid|statin|metformin|glucose/.test(mech + ' ' + name)) {
    endpoint = 'Yolk-sac lipid (Nile red) & Seahorse respiration (3–6 dpf)';
    assayability = 'Moderate';
  }

  // Rough small-molecule hint (biologics/mAbs don't easily absorb by immersion in water)
  const isBiologic = /mab\b|cept\b|zumab\b|ximab\b|umab\b|antibody|protein|biologic|oligonucleotide|antisense|gene therapy|vector|sirna|mrna/.test(name + ' ' + (drug?.drugType || '').toLowerCase());
  const deliveryHint = isBiologic
    ? 'Injection / poor water uptake (large biologic)'
    : 'Bath-immersion amenable (small molecule)';
  if (isBiologic) assayability = 'Low';

  const bbbHint = /neuro|cns|channel|gaba|serotonin|dopamine|cannab|valpro|fenflur|stiripen|clobazam|lamotrig|levetir|carbamaz|phenytoin/.test(name + ' ' + mech)
    ? 'Likely BBB-penetrant'
    : (isBiologic ? 'Poor BBB penetration' : 'Verify CNS exposure');

  return {
    assayability,
    endpoint,
    deliveryHint,
    bbbHint,
    isBiologic,
    isApproved,
    phase,
  };
}

// ─── Developmental Timing Equivalent Slider (Human ↔ Zebrafish ↔ Mouse) ───
export const DEV_STAGE_ANCHORS = [
  { pct: 0, human: 'Zygote / Cleavage (Day 1–3)', zf: '0–3 hpf (Maternal)', mouse: 'E0.5–E2.5 (1–8 cell)', note: 'Maternal transcripts dominate early cleavage across vertebrates.' },
  { pct: 18, human: 'Blastula / Gastrulation (Wk 2–3)', zf: '3–10 hpf (Shield / Epiboly)', mouse: 'E3.5–E7.5 (Blastocyst / Gastrula)', note: 'Zygotic genome activation & germ-layer specification.' },
  { pct: 35, human: 'Neurulation & Organogenesis (Wk 4–8)', zf: '10–24 hpf (Somitogenesis / 24 hpf)', mouse: 'E8.5–E12.5 (Mid-gestation)', note: 'Neural tube, heart beat onset, and limb/fin buds emerge.' },
  { pct: 55, human: 'Fetal / Prenatal (Wk 9–36)', zf: '24–72 hpf (Hatching / Pharyngula)', mouse: 'E13.5–E18.5 (Late gestation)', note: 'Rapid CNS wiring, sensory placodes, craniofacial cartilage.' },
  { pct: 72, human: 'Neonatal / Infancy (0–2 yrs)', zf: '3–7 dpf (Free-swimming larva)', mouse: 'P0–P14 (Neonate)', note: 'Ideal zebrafish high-throughput drug & behavioral window (4–6 dpf).' },
  { pct: 86, human: 'Childhood / Juvenile (2–18 yrs)', zf: '1–12 wpf (Juvenile)', mouse: 'P15–P56 (Juvenile / Weaning)', note: 'Peak organ maturation, myelination, skeletal growth.' },
  { pct: 100, human: 'Adult (18+ yrs)', zf: '3–24 mpf (Adult)', mouse: 'P60+ (Adult)', note: 'Chronic maintenance, adult neurodegeneration & aging assays.' },
];

export function computeDevStageMapping(pct = 55) {
  const v = Math.max(0, Math.min(100, Number(pct) || 0));
  let best = DEV_STAGE_ANCHORS[0];
  let bestDiff = Infinity;
  for (const a of DEV_STAGE_ANCHORS) {
    const d = Math.abs(a.pct - v);
    if (d < bestDiff) { bestDiff = d; best = a; }
  }
  return best;
}

// ─── Lab / Publication Methods Paragraph Generator ───
export function buildMethodsParagraph(data, parsedVar = null) {
  if (!data?.human) return '';
  const today = new Date().toISOString().slice(0, 10);
  const h = data.human;
  const z = data.selectedZebrafish;
  const m = data.selectedMouse;
  const g = h.gnomad;
  const varStr = parsedVar?.raw ? ` (${parsedVar.raw})` : '';
  const zfPart = z?.symbol
    ? `zebrafish ortholog ${z.symbol}${z.id ? ` (${z.id})` : ''}${z.orthology?.pctId ? `, ${Math.round(z.orthology.pctId)}% sequence identity` : ''}`
    : 'zebrafish orthologs';
  const mmPart = m?.symbol
    ? `mouse ortholog ${m.symbol}${m.id ? ` (${m.id})` : ''}${m.orthology?.pctId ? `, ${Math.round(m.orthology.pctId)}% sequence identity` : ''}`
    : 'mouse orthologs';
  const gnomadPart = g?.pLI != null
    ? ` Population constraint metrics (pLI = ${Number(g.pLI).toFixed(2)}${g.oe_lof_upper != null ? `, LOEUF = ${Number(g.oe_lof_upper).toFixed(2)}` : ''}${g.mis_z != null ? `, missense Z = ${Number(g.mis_z).toFixed(2)}` : ''}) were retrieved from gnomAD v4.`
    : '';
  const dcPart = z?.daniocell ? ' Zebrafish single-cell developmental expression (3–120 hpf) was queried from the Daniocell 2023 atlas (Sur et al., 2023).' : '';
  const impcPart = m?.impc ? ' Mouse knockout phenotyping and viability flags were retrieved from IMPC (mousephenotype.org).' : '';
  const afPart = h.alphaFold?.uniprotAcc ? ` Structural modeling used AlphaFold DB (${h.alphaFold.uniprotAcc}) rendered via 3Dmol.js.` : '';

  return `Cross-species evaluation of human ${h.symbol}${varStr} (${h.hgncId || h.ensemblId || ''}) was performed using TailFinBase (accessed ${today}; https://tailfinbase-687573446748.us-east1.run.app), integrating orthology from Ensembl Compara and Alliance of Genome Resources (ZFIN and MGI) to identify ${zfPart} and ${mmPart}.${gnomadPart} Clinical gene–disease validity and annotations were compiled from ClinVar, GenCC, OMIM/UniProt, Genomics England PanelApp, Orphanet/Orphadata, and OpenTargets Platform v4.${dcPart}${impcPart}${afPart} Bulk and developmental tissue expression crosswalks integrated GTEx v8, Human Protein Atlas, and Bgee v2 RNA-seq calls.`;
}

// ─── BibTeX / RIS / Plain-Text Citation Bundle ───
const CORE_CITATIONS = [
  { key: 'tailfinbase', title: 'TailFinBase: Clinical Zebrafish and Mouse Rare-Variant Model Explorer', author: 'TailFinBase Contributors', journal: 'Web Resource', year: '2026', url: 'https://tailfinbase-687573446748.us-east1.run.app' },
  { key: 'daniocell', title: 'Single-cell analysis of shared signatures and transcriptional diversity during zebrafish development', author: 'Sur A, Wang Y, Capar P, Margolin G, Prochaska MK, Farrell JA', journal: 'Developmental Cell', year: '2023', doi: '10.1016/j.devcel.2023.11.001' },
  { key: 'alliance', title: 'Alliance of Genome Resources Portal: unified model organism research platform', author: 'Alliance of Genome Resources Consortium', journal: 'Nucleic Acids Research', year: '2024', doi: '10.1093/nar/gkad972' },
  { key: 'impc', title: 'The International Mouse Phenotyping Consortium Web Portal', author: 'Groza T et al.', journal: 'Nucleic Acids Research', year: '2023', doi: '10.1093/nar/gkac972' },
  { key: 'gnomad', title: 'The mutational constraint spectrum quantified from variation in 141,456 humans', author: 'Karczewski KJ et al.', journal: 'Nature', year: '2020', doi: '10.1038/s41586-020-2308-7' },
  { key: 'gencc', title: 'The Gene Curation Coalition: A global effort to harmonize gene–disease evidence resources', author: 'DiStefano MT et al.', journal: 'Genetics in Medicine', year: '2022', doi: '10.1016/j.gim.2022.04.017' },
  { key: 'alphafold', title: 'Highly accurate protein structure prediction with AlphaFold', author: 'Jumper J et al.', journal: 'Nature', year: '2021', doi: '10.1038/s41586-021-03819-2' },
  { key: 'gtex', title: 'The GTEx Consortium atlas of genetic regulatory effects across human tissues', author: 'GTEx Consortium', journal: 'Science', year: '2020', doi: '10.1126/science.aaz1776' },
  { key: 'bgee', title: 'The Bgee suite: integrated curated expression atlas and comparative transcriptomics', author: 'Bastian FB et al.', journal: 'Nucleic Acids Research', year: '2021', doi: '10.1093/nar/gkaa793' },
  { key: 'opentargets', title: 'Open Targets Platform: supporting systematic drug–target identification and prioritisation', author: 'Ochoa D et al.', journal: 'Nucleic Acids Research', year: '2023', doi: '10.1093/nar/gkac1046' },
];

export function buildCitationsBundle(format = 'bibtex') {
  if (format === 'bibtex') {
    return CORE_CITATIONS.map((c) => (
      `@article{${c.key},\n  title={${c.title}},\n  author={${c.author}},\n  journal={${c.journal}},\n  year={${c.year}}${c.doi ? `,\n  doi={${c.doi}}` : ''}${c.url ? `,\n  url={${c.url}}` : ''}\n}`
    )).join('\n\n');
  }
  if (format === 'ris') {
    return CORE_CITATIONS.map((c) => (
      `TY  - ${c.doi ? 'JOUR' : 'ELEC'}\nTI  - ${c.title}\nAU  - ${c.author}\nJO  - ${c.journal}\nPY  - ${c.year}${c.doi ? `\nDO  - ${c.doi}` : ''}${c.url ? `\nUR  - ${c.url}` : ''}\nER  -`
    )).join('\n\n');
  }
  return CORE_CITATIONS.map((c, i) => (
    `${i + 1}. ${c.author} (${c.year}). ${c.title}. ${c.journal}.${c.doi ? ` doi:${c.doi}` : ''}${c.url ? ` ${c.url}` : ''}`
  )).join('\n');
}

// ─── 1. Pedigree / Inheritance-to-Model Mapper ───
export function computeInheritanceModelMap(data, moiOverride = '') {
  const h = data?.human || {};
  const g = h.gnomad || {};
  const rawMoi = [
    ...(h.panelApp?.modesOfInheritance || []),
    ...(h.gencc?.items || []).map((x) => x.moi),
    ...(h.orphadata?.disorders || []).flatMap((d) => d.inheritance || []),
  ].filter(Boolean).join(' ').toLowerCase();

  let detected = 'Unknown';
  if (/x-linked|x linked|hemizyg/.test(rawMoi)) detected = 'X-linked';
  else if (/biallelic|recessive|\bar\b/.test(rawMoi)) detected = 'AR';
  else if (/monoallelic|dominant|\bad\b/.test(rawMoi)) detected = 'AD';

  const active = moiOverride || detected;
  const pLI = Number(g.pLI ?? 0);
  const misZ = Number(g.mis_z ?? 0);
  const isLoF = pLI >= 0.9;

  const map = {
    'AD': {
      label: 'Autosomal Dominant',
      fish: isLoF ? 'Heterozygous F0/F1 KO (haploinsufficiency) + human WT mRNA rescue' : 'Human WT vs. mutant mRNA titration / heterozygous KI (test GoF vs. DN)',
      mouse: isLoF ? 'Heterozygous KO (or conditional Cre if lethal)' : 'Heterozygous point-mutant KI matching the human residue',
      rationale: isLoF ? 'High pLI (≥0.90) supports haploinsufficiency; heterozygous loss is clinically relevant.' : 'Evaluate dominant-negative or gain-of-function via mutant allele dose titration.',
    },
    'AR': {
      label: 'Autosomal Recessive',
      fish: 'Biallelic F0 crispant (Lin et al. 2025) or homozygous stable mutant; for comp-het, co-inject both mutant mRNAs',
      mouse: 'Homozygous KO or compound-heterozygous KI pair (check maternal/early lethality)',
      rationale: 'Recessive disease requires biallelic disruption; hypomorphic missense variants often yield milder, viable phenotypes than nulls.',
    },
    'X-linked': {
      label: 'X-Linked',
      fish: 'Zebrafish lack mammalian X-inactivation — model as homozygous KO / biallelic F0 crispant + human WT/mutant rescue',
      mouse: 'Hemizygous male KO/KI (test heterozygous females for skewed X-inactivation phenotypes)',
      rationale: 'Hemizygous males show full expressivity in mouse; use biallelic loss in zebrafish for mechanism.',
    },
    'de novo': {
      label: 'De Novo Variant',
      fish: misZ >= 3.09 ? 'WT vs. mutant mRNA overexpression/rescue in 1-cell embryos (separates LoF vs. GoF/DN fast)' : 'F0 crispant + WT/mutant mRNA rescue side-by-side',
      mouse: 'Heterozygous CRISPR knock-in (KI) reproducing the exact patient allele',
      rationale: 'De novo missense variants frequently act via GoF/DN; always compare mutant phenotype against KO.',
    },
    'Unknown': {
      label: 'MOI Unspecified',
      fish: 'Start with biallelic F0 crispant (Lin et al. 2025) + WT vs. mutant mRNA rescue',
      mouse: 'Select conditional Cre KO or point-mutant KI after confirming AD vs. AR segregation',
      rationale: 'Confirm family segregation to distinguish heterozygous haploinsufficiency vs. recessive biallelic disease.',
    },
  };
  return { detected, active, ...(map[active] || map.Unknown) };
}

// ─── 2. Genetic Compensation (NMD / Paralog Upregulation) Risk Flag ───
export function computeGeneticCompensationRisk(data) {
  const od = data?.ohnologDiff;
  const hasWgd = Boolean(data?.hasOhnologDuplication);
  const zfs = data?.zebrafishOrthologs || [];
  const topPct = Math.max(0, ...zfs.map((z) => Number(z.percId || 0)));
  if (!hasWgd) {
    return {
      level: 'low',
      label: 'Low Risk',
      reason: 'No duplicated zebrafish ohnolog detected (1:1 ortholog) — lower risk of NMD-triggered ohnolog compensation.',
      mitigation: 'Standard Lin et al. 2025 first-half domain frameshift F0 crispants are generally reliable.',
    };
  }
  const overlap = Number(od?.overlapPct ?? -1);
  const isHigh = overlap >= 50 || topPct >= 70;
  return {
    level: isHigh ? 'high' : 'moderate',
    label: isHigh ? 'High NMD Adaptation Risk' : 'Moderate Adaptation Risk',
    reason: `Zebrafish has ${zfs.length} ohnologs (max ${Math.round(topPct)}% id${overlap >= 0 ? `, ${overlap}% Daniocell tissue overlap` : ''}). Early frameshift PTCs can trigger El-Brolosy NMD transcriptional adaptation.`,
    mitigation: isHigh
      ? 'Prefer full promoter-less deletion, missense knock-in (UMAX), or simultaneous multiplex KO of both ohnologs.'
      : 'Score F0 crispants carefully and compare against translation-blocking morpholino or double ohnolog KO if phenotype is unexpectedly mild.',
  };
}

// ─── 3. Morpholino vs. F0 Crispant vs. Stable Line Decision Matrix ───
export function computeDecisionMatrix(data) {
  const h = data?.human || {};
  const z = data?.selectedZebrafish || {};
  const mf = z.maternalFlag;
  const rf = h.rescueFeasibility;
  const comp = computeGeneticCompensationRisk(data);
  const hasWgd = Boolean(data?.hasOhnologDuplication);

  return [
    {
      method: 'F0 Crispant (Lin 2025)',
      timeline: '2–4 weeks',
      verdict: comp.level === 'high' ? 'Multiplex' : 'Recommended',
      tone: comp.level === 'high' ? 'warn' : 'good',
      bestFor: hasWgd ? 'Fast dual-ohnolog KO screening (1–2 gRNAs/gene)' : 'High-penetrance rapid LoF screening (1–2 ID gRNAs)',
      caveat: mf?.level === 'high' ? 'High maternal mRNA may delay onset past 3–4 dpf.' : 'Verify Lindel >75 & off-targets in CRISPOR.',
    },
    {
      method: 'Morpholino (ATG / Splice)',
      timeline: '1–2 weeks',
      verdict: mf?.level === 'high' ? 'Strong Control' : 'Orthogonal Only',
      tone: mf?.level === 'high' ? 'good' : 'neutral',
      bestFor: mf?.level === 'high' ? 'Blocks high maternal mRNA deposit (3–6 hpf)' : 'Transient knockdown validation alongside F0/stable KO',
      caveat: 'Always include p53 co-MO & mRNA rescue controls to rule out off-target toxicity.',
    },
    {
      method: 'Stable Mutant / UMAX KI',
      timeline: '6–9 months',
      verdict: rf?.level === 'hard' ? 'Preferred for Variant' : 'Gold Standard',
      tone: 'info',
      bestFor: 'Adult/late-onset phenotypes, exact patient missense variants, & reproducible cohorts',
      caveat: comp.level === 'high' ? 'Use promoter deletion or missense KI to avoid NMD adaptation.' : 'Longer generation time (F2 homozygous line).',
    },
  ];
}

// ─── 4. Zebrafish Transgenic Reporter Line Recommender ───
const REPORTER_CATALOG = [
  { key: 'neuro', match: /neuron|brain|cns|glia|astro|axon|synap|seizure|epilep|atax|cortex|cerebell|spinal/i, line: 'Tg(tuba1a:nls-Kal4FF;UAS:GCaMP7a)', purpose: 'Whole-brain neural activity & PTZ seizure Ca²⁺ imaging' },
  { key: 'motor', match: /motor|axon|peripheral|neuropath|charcot|cmt|neuromusc|mnx/i, line: 'Tg(olig2:DsRed2;mnx1:EGFP)', purpose: 'Motor neuron axons, oligodendrocytes & spinal cord' },
  { key: 'vascular', match: /vascul|endothel|blood|vessel|angio|hemorrh|stroke|artery/i, line: 'Tg(kdrl:EGFP)', purpose: 'Vascular endothelium, angiogenesis & blood-brain barrier' },
  { key: 'cartilage', match: /cartilag|craniofac|skeletal|bone|chondro|jaw|skull|achondro|fgfr/i, line: 'Tg(col2a1a:EGFP-CAAX)', purpose: 'Live craniofacial cartilage & skeletal morphogenesis' },
  { key: 'neuralcrest', match: /neural crest|melan|pigment|waardenburg|sox10|schwann/i, line: 'Tg(sox10:GFP)', purpose: 'Neural crest migration, glia, ear & craniofacial derivatives' },
  { key: 'cardiac', match: /cardiac|heart|myocard|arrhyth|valve|ventric|atrium/i, line: 'Tg(myl7:GFP)', purpose: 'Live cardiomyocyte imaging, looping & contractility' },
  { key: 'hearing', match: /hair cell|ear|otic|cochlea|vestib|neuromast|hearing|deaf/i, line: 'Tg(myo6b:GFP)', purpose: 'Lateral-line neuromast & inner-ear hair-cell viability' },
  { key: 'retina', match: /retina|eye|optic|photorecept|vision|blind/i, line: 'Tg(pax2a:GFP)', purpose: 'Optic stalk, mid-hindbrain boundary & inner ear' },
  { key: 'liver', match: /liver|hepat|bile|metab|lipid/i, line: 'Tg(fabp10a:dsRed)', purpose: 'Live hepatocyte morphology & steatosis assays' },
  { key: 'immune', match: /macrophag|microgli|immune|inflam|myeloid|neutro/i, line: 'Tg(mpeg1:GFP)', purpose: 'Macrophage & brain microglia surveillance/injury' },
];

export function recommendTransgenicLines(data, conc) {
  const dcTop = (data?.selectedZebrafish?.daniocell?.topClusters || []).map((c) => c.label || c.name || '').join(' ');
  const hpoTxt = (data?.human?.hpo?.items || []).slice(0, 20).map((x) => x.label || '').join(' ');
  const sysTxt = (conc?.rows || []).filter((r) => r.humanRelevant).map((r) => r.label || r.key).join(' ');
  const hay = `${dcTop} ${hpoTxt} ${sysTxt} ${data?.human?.symbol || ''}`;
  const hits = REPORTER_CATALOG.filter((r) => r.match.test(hay));
  return (hits.length ? hits : REPORTER_CATALOG.slice(0, 2)).slice(0, 4);
}

// ─── 5. Protein PTM & Disulfide Site Overlay ───
export function findPTMsNearVariant(features = [], pos = null) {
  if (!Array.isArray(features) || !pos) return [];
  const p = Number(pos);
  const ptmRe = /modified residue|glycosylation|disulfide bond|cross-link|lipidation|metal binding|active site|binding site/i;
  const hits = [];
  for (const f of features) {
    const type = String(f.type || '');
    if (!ptmRe.test(type)) continue;
    const s = Number(f.start ?? f.begin ?? 0);
    const e = Number(f.end ?? s);
    if (!s) continue;
    const dist = (p >= s && p <= e) ? 0 : Math.min(Math.abs(p - s), Math.abs(p - e));
    if (dist <= 3) {
      hits.push({
        type,
        start: s,
        end: e,
        dist,
        description: f.description || f.ligand?.name || type,
      });
    }
  }
  return hits.sort((a, b) => a.dist - b.dist).slice(0, 6);
}

// ─── 6. Tissue-Specific Essentiality / Embryonic Lethality Risk ───
export function computeEssentialityRisk(data) {
  const h = data?.human || {};
  const g = h.gnomad || {};
  const impc = data?.selectedMouse?.impc;
  const pLI = Number(g.pLI ?? 0);
  const loeuf = Number(g.oe_lof_upper ?? 1);
  const zfPhenos = (data?.selectedZebrafish?.phenotypes?.items || []).map((p) => (p.label || p.phenotype || '').toLowerCase()).join(' ');
  const mmPhenos = (data?.selectedMouse?.phenotypes?.items || []).map((p) => (p.label || p.phenotype || '').toLowerCase()).join(' ');

  const signals = [];
  let score = 0;
  if (impc?.lethalityFlag) { score += 45; signals.push(`IMPC viability: ${impc.lethalityFlag}`); }
  if (pLI >= 0.9 || loeuf <= 0.35) { score += 30; signals.push(`gnomAD LoF-intolerant (pLI ${pLI.toFixed(2)}, LOEUF ${loeuf.toFixed(2)})`); }
  if (/embryonic lethal|prenatal lethal|perinatal lethal|complete penetrance.*lethal/.test(mmPhenos)) { score += 20; signals.push('MGI reports embryonic/perinatal lethality'); }
  if (/lethal|dead|decreased viability|necrosis/.test(zfPhenos)) { score += 15; signals.push('ZFIN reports larval lethality/viability defect'); }

  const level = score >= 55 ? 'high' : score >= 25 ? 'moderate' : 'low';
  const label = level === 'high' ? 'High Embryonic Lethality Risk' : level === 'moderate' ? 'Moderate Essentiality Risk' : 'Likely Viable / Unflagged';
  const recommendation = level === 'high'
    ? 'Expect early lethality in constitutive nulls — plan conditional Cre/loxP (mouse), heterozygous/point-mutant KI, or larval-stage scoring (fish).'
    : level === 'moderate'
    ? 'Partial lethality possible — genotype Mendelian ratios early and prepare backup heterozygous/tissue-specific lines.'
    : 'No strong embryonic lethality signal — constitutive KO & F0 crispant lines are likely viable for post-embryonic phenotyping.';
  return { score: Math.min(100, score), level, label, signals, recommendation };
}

// ─── 7. ClinVar Conflicting / VUS Resolver ───
export function findClinVarVUSNearVariant(clinvarItems = [], pos = null, domains = []) {
  if (!Array.isArray(clinvarItems) || !clinvarItems.length || !pos) return [];
  const p = Number(pos);
  const vusRe = /uncertain|vus|conflicting/i;
  const hitDom = (domains || []).find((d) => p >= Number(d.start) && p <= Number(d.end));
  const out = [];
  for (const cv of clinvarItems) {
    const sig = String(cv.significance || cv.clinicalSignificance || '');
    if (!vusRe.test(sig)) continue;
    const cPos = Number(cv.position ?? 0);
    if (!cPos) continue;
    const sameCodon = cPos === p;
    const nearPos = Math.abs(cPos - p) <= 5;
    const inSameDomain = Boolean(hitDom && cPos >= Number(hitDom.start) && cPos <= Number(hitDom.end));
    if (sameCodon || nearPos || inSameDomain) {
      out.push({
        ...cv,
        relation: sameCodon ? 'Same codon' : nearPos ? `±${Math.abs(cPos - p)} aa` : `Same domain (${hitDom.name || 'domain'})`,
        priority: sameCodon ? 3 : nearPos ? 2 : 1,
      });
    }
  }
  return out.sort((a, b) => b.priority - a.priority || Math.abs(a.position - p) - Math.abs(b.position - p)).slice(0, 8);
}



// ─── Zero-PHI Client-Side VCF / Exome TSV Gene Extractor ───
export function extractGenesFromVcfText(text, maxGenes = 35) {
  const raw = String(text || '');
  const lines = raw.split(/\r?\n/);
  const geneCounts = new Map();
  let variantRows = 0;
  let format = 'vcf';

  let csqGeneIdx = -1;
  let tsvHeader = null;
  let tsvGeneIdx = -1;

  const addGene = (sym) => {
    const clean = String(sym || '').trim().toUpperCase().replace(/[^A-Z0-9._-]/g, '');
    if (!clean || clean.length < 2 || clean.length > 20) return;
    if (/^(NA|NONE|NULL|UNKNOWN|INTERGENIC|UPSTREAM|DOWNSTREAM|UTR|EXONIC|INTRONIC|SYNONYMOUS|MISSENSE|CHR\d+|\d+)$/.test(clean)) return;
    geneCounts.set(clean, (geneCounts.get(clean) || 0) + 1);
  };

  for (const line of lines) {
    if (!line) continue;
    if (line.startsWith('##INFO=<ID=CSQ,')) {
      const m = line.match(/Format:\s*([^">]+)/i);
      if (m) {
        const cols = m[1].split('|').map((c) => c.trim().toUpperCase());
        csqGeneIdx = cols.findIndex((c) => c === 'SYMBOL' || c === 'GENE' || c === 'GENE_SYMBOL');
      }
      continue;
    }
    if (line.startsWith('#')) continue;

    // Detect TSV/CSV exome table header on first non-comment line
    if (!tsvHeader && /^[^\t,]+[\t,]/.test(line) && /(gene|symbol|hgnc)/i.test(line) && !/^chr[0-9xyXYmMTt]*\t/.test(line)) {
      const delim = line.includes('\t') ? '\t' : ',';
      tsvHeader = line.split(delim).map((c) => c.replace(/^["']|["']$/g, '').trim().toLowerCase());
      tsvGeneIdx = tsvHeader.findIndex((c) => ['gene', 'symbol', 'gene_symbol', 'genesymbol', 'gene.refgene', 'hgnc_symbol', 'hgnc'].includes(c));
      if (tsvGeneIdx !== -1) {
        format = 'table';
        continue;
      }
      tsvHeader = null;
    }

    if (format === 'table' && tsvGeneIdx >= 0) {
      const delim = line.includes('\t') ? '\t' : ',';
      const parts = line.split(delim);
      variantRows++;
      const val = (parts[tsvGeneIdx] || '').replace(/^["']|["']$/g, '');
      for (const g of val.split(/[;,|]/)) addGene(g);
      continue;
    }

    // Standard VCF row
    const cols = line.split('\t');
    if (cols.length < 8) continue;
    variantRows++;
    const info = cols[7] || '';

    // 1. SnpEff ANN=Allele|Effect|Impact|Gene_Name|...
    const annM = info.match(/(?:^|;)ANN=([^;]+)/);
    if (annM) {
      for (const entry of annM[1].split(',').slice(0, 3)) {
        const f = entry.split('|');
        if (f[3]) addGene(f[3]);
      }
    }
    // 2. Ensembl VEP CSQ=
    const csqM = info.match(/(?:^|;)CSQ=([^;]+)/);
    if (csqM && csqGeneIdx >= 0) {
      for (const entry of csqM[1].split(',').slice(0, 3)) {
        const f = entry.split('|');
        if (f[csqGeneIdx]) addGene(f[csqGeneIdx]);
      }
    }
    // 3. Direct INFO tags: GENE=, SYMBOL=, Gene.refGene=
    const tagM = info.match(/(?:^|;)(?:GENE|SYMBOL|Gene\.refGene|RefGene|GENE_NAME)=([^;]+)/i);
    if (tagM) {
      for (const g of tagM[1].split(/[;,|]/)) addGene(g);
    }
  }

  const ranked = [...geneCounts.entries()]
    .sort((a, b) => b[1] - a[1] || a[0].localeCompare(b[0]));
  return {
    format,
    variantRows,
    totalUniqueGenes: ranked.length,
    genes: ranked.slice(0, maxGenes).map(([g]) => g),
    counts: Object.fromEntries(ranked.slice(0, maxGenes)),
  };
}

// ─── Annotated pCS2+ GenBank (.gb) Plasmid Generator ───
export const PCS2_VECTOR_SEQ = 'CGCCATTCTGCCTGGGGACGTCGGAGCAAGCTTGATTTAGGTGACACTATAGAATACAAGCTACTTGTTCTTTTTGCAGGATCCCATCGATTCGAATTCAAGGCCTCTCGAGCCTCTAGATTCTGCAGCCCTATAGTGAGTCGTATTACGTAGATCCAGACATGATAAGATACATTGATGAGTTTGGACAAACCACAACTAGAATGCAGTGAAAAAAATGCTTTATTTGTGAAATTTGTGATGCTATTGCTTTATTTGTAACCATTATAAGCTGCAATAAACAAGTTAACAACAACAATTGCATTCATTTTATGTTTCAGGTTCAGGGGGAGGTGTGGGAGGTTTTTTAATTCGCGGCCGCGGCGCCAATGCATTGGGCCCGGTACCCAGCTTTTGTTCCCTTTAGTGAGGGTTAATTGCGCGCTTGGCGTAATCATGGTCATAGCTGTTTCCTGTGTGAAATTGTTATCCGCTCACAATTCCACACAACATACGAGCCGGAAGCATAAAGTGTAAAGCCTGGGGTGCCTAATGAGTGAGCTAACTCACATTAATTGCGTTGCGCTCACTGCCCGCTTTCCAGTCGGGAAACCTGTCGTGCCAGCTGCATTAATGAATCGGCCAACGCGCGGGGAGAGGCGGTTTGCGTATTGGGCGCTCTTCCGCTTCCTCGCTCACTGACTCGCTGCGCTCGGTCGTTCGGCTGCGGCGAGCGGTATCAGCTCACTCAAAGGCGGTAATACGGTTATCCACAGAATCAGGGGATAACGCAGGAAAGAACATGTGAGCAAAAGGCCAGCAAAAGGCCAGGAACCGTAAAAAGGCCGCGTTGCTGGCGTTTTTCCATAGGCTCCGCCCCCCTGACGAGCATCACAAAAATCGACGCTCAAGTCAGAGGTGGCGAAACCCGACAGGACTATAAAGATACCAGGCGTTTCCCCCTGGAAGCTCCCTCGTGCGCTCTCCTGTTCCGACCCTGCCGCTTACCGGATACCTGTCCGCCTTTCTCCCTTCGGGAAGCGTGGCGCTTTCTCATAGCTCACGCTGTAGGTATCTCAGTTCGGTGTAGGTCGTTCGCTCCAAGCTGGGCTGTGTGCACGAACCCCCCGTTCAGCCCGACCGCTGCGCCTTATCCGGTAACTATCGTCTTGAGTCCAACCCGGTAAGACACGACTTATCGCCACTGGCAGCAGCCACTGGTAACAGGATTAGCAGAGCGAGGTATGTAGGCGGTGCTACAGAGTTCTTGAAGTGGTGGCCTAACTACGGCTACACTAGAAGGACAGTATTTGGTATCTGCGCTCTGCTGAAGCCAGTTACCTTCGGAAAAAGAGTTGGTAGCTCTTGATCCGGCAAACAAACCACCGCTGGTAGCGGTGGTTTTTTTGTTTGCAAGCAGCAGATTACGCGCAGAAAAAAAGGATCTCAAGAAGATCCTTTGATCTTTTCTACGGGGTCTGACGCTCAGTGGAACGAAAACTCACGTTAAGGGATTTTGGTCATGAGATTATCAAAAAGGATCTTCACCTAGATCCTTTTAAATTAAAAATGAAGTTTTAAATCAATCTAAAGTATATATGAGTAAACTTGGTCTGACAGTTACCAATGCTTAATCAGTGAGGCACCTATCTCAGCGATCTGTCTATTTCGTTCATCCATAGTTGCCTGACTCCCCGTCGTGTAGATAACTACGATACGGGAGGGCTTACCATCTGGCCCCAGTGCTGCAATGATACCGCGAGACCCACGCTCACCGGCTCCAGATTTATCAGCAATAAACCAGCCAGCCGGAAGGGCCGAGCGCAGAAGTGGTCCTGCAACTTTATCCGCCTCCATCCAGTCTATTAATTGTTGCCGGGAAGCTAGAGTAAGTAGTTCGCCAGTTAATAGTTTGCGCAACGTTGTTGCCATTGCTACAGGCATCGTGGTGTCACGCTCGTCGTTTGGTATGGCTTCATTCAGCTCCGGTTCCCAACGATCAAGGCGAGTTACATGATCCCCCATGTTGTGCAAAAAAGCGGTTAGCTCCTTCGGTCCTCCGATCGTTGTCAGAAGTAAGTTGGCCGCAGTGTTATCACTCATGGTTATGGCAGCACTGCATAATTCTCTTACTGTCATGCCATCCGTAAGATGCTTTTCTGTGACTGGTGAGTACTCAACCAAGTCATTCTGAGAATAGTGTATGCGGCGACCGAGTTGCTCTTGCCCGGCGTCAATACGGGATAATACCGCGCCACATAGCAGAACTTTAAAAGTGCTCATCATTGGAAAACGTTCTTCGGGGCGAAAACTCTCAAGGATCTTACCGCTGTTGAGATCCAGTTCGATGTAACCCACTCGTGCACCCAACTGATCTTCAGCATCTTTTACTTTCACCAGCGTTTCTGGGTGAGCAAAAACAGGAAGGCAAAATGCCGCAAAAAAGGGAATAAGGGCGACACGGAAATGTTGAATACTCATACTCTTCCTTTTTCAATATTATTGAAGCATTTATCAGGGTTATTGTCTCATGAGCGGATACATATTTGAATGTATTTAGAAAAATAAACAAATAGGGGTTCCGCGCACATTTCCCCGAAAAGTGCCACCTAAATTGTAAGCGTTAATATTTTGTTAAAATTCGCGTTAAATTTTTGTTAAATCAGCTCATTTTTTAACCAATAGGCCGAAATCGGCAAAATCCCTTATAAATCAAAAGAATAGACCGAGATAGGGTTGAGTGTTGTTCCAGTTTGGAACAAGAGTCCACTATTAAAGAACGTGGACTCCAACGTCAAAGGGCGAAAAACCGTCTATCAGGGCGATGGCCCACTACGTGAACCATCACCCTAATCAAGTTTTTTGGGGTCGAGGTGCCGTAAAGCACTAAATCGGAACCCTAAAGGGAGCCCCCGATTTAGAGCTTGACGGGGAAAGCCGGCGAACGTGGCGAGAAAGGAAGGGAAGAAAGCGAAAGGAGCGGGCGCTAGGGCGCTGGCAAGTGTAGCGGTCACGCTGCGCGTAACCACCACACCCGCCGCGCTTAATGCGCCGCTACAGGGCGCGTCCCATTCGCCATTCAGGCTGCGCAACTGTTGGGAAGGGCGATCGGTGCGGGCCTCTTCGCTATTACGCCAGTCGACCATAGCCAATTCAATATGGCGTATATGGACTCATGCCAATTCAATATGGTGGATCTGGACCTGTGCCAATTCAATATGGCGTATATGGACTCGTGCCAATTCAATATGGTGGATCTGGACCCCAGCCAATTCAATATGGCGGACTTGGCACCATGCCAATTCAATATGGCGGACTTGGCACTGTGCCAACTGGGGAGGGGTCTACTTGGCACGGTGCCAAGTTTGAGGAGGGGTCTTGGCCCTGTGCCAAGTCCGCCATATTGAATTGGCATGGTGCCAATAATGGCGGCCATATTGGCTATATGCCAGGATCAATATATAGGCAATATCCAATATGGCCCTATGCCAATATGGCTATTGGCCAGGTTCAATACTATGTATTGGCCCTATGCCATATAGTATTCCATATATGGGTTTTCCTATTGACGTAGATAGCCCCTCCCAATGGGCGGTCCCATATACCATATATGGGGCTTCCTAATACCGCCCATAGCCACTCCCCCATTGACGTCAATGGTCTCTATATATGGTCTTTCCTATTGACGTCATATGGGCGGTCCTATTGACGTATATGGCGCCTCCCCCATTGACGTCAATTACGGTAAATGGCCCGCCTGGCTCAATGCCCATTGACGTCAATAGGACCACCCACCATTGACGTCAATGGGATGGCTCATTGCCCATTCATATCCGTTCTCACGCCCCCTATTGACGTCAATGACGGTAAATGGCCCACTTGGCAGTACATCAATATCTATTAATAGTAACTTGGCAAGTACATTACTATTGGAAGGACGCCAGGGTACATTGGCAGTACTCCCATTGACGTCAATGGCGGTAAATGGCCCGCGATGGCTGCCAAGTACATCCCCATTGACGTCAATGGGGAGGGGCAATGACGCAAATGGGCGTTCCATTGACGTAAATGGGCGGTAGGCGTGCCTAATGGGAGGTCTATATAAGCAATGCTCGTTTAGGGAAC';

export function buildPcs2GenBank(pcs2) {
  if (!pcs2 || !pcs2.cdsFasta) return '';
  const cds = pcs2.cdsFasta.split(/\r?\n/).filter((l) => !l.startsWith('>')).join('').toUpperCase().replace(/[^ACGT]/g, '');
  const s5 = pcs2.selected5Prime;
  const s3 = pcs2.selected3Prime;
  if (!cds || !s5 || !s3) return '';
  const kozak = 'GCCACC';
  const left = PCS2_VECTOR_SEQ.slice(0, s5.pos + s5.seq.length);
  const right = PCS2_VECTOR_SEQ.slice(s3.pos);
  const seq = `${left}${kozak}${cds}${right}`;
  const shift = seq.length - PCS2_VECTOR_SEQ.length;
  const safeName = String(pcs2.symbol || 'gene').replace(/[^a-zA-Z0-9_]/g, '').slice(0, 16) || 'gene';
  const dateStr = new Date().toLocaleDateString('en-GB', { day: '2-digit', month: 'short', year: 'numeric' }).replace(/ /g, '-').toUpperCase();

  const cdsStart1 = left.length + kozak.length + 1;
  const cdsEnd1 = cdsStart1 + cds.length - 1;
  const lin = pcs2.recommendedLinearizer;
  const linFeature = lin
    ? `     misc_feature    ${lin.pos + shift + 1}..${lin.pos + shift + lin.seq.length}\n                     /label="${lin.name} (SP6 IVT linearize)"\n`
    : '';

  const lines = [
    `LOCUS       pCS2_${safeName.padEnd(11, ' ')} ${String(seq.length).padStart(6, ' ')} bp    DNA     circular SYN ${dateStr}`,
    `DEFINITION  pCS2+ SP6 rescue construct carrying zebrafish ${pcs2.symbol || safeName} CDS (${pcs2.txId || 'GRCz12tu'}) between ${s5.name} and ${s3.name}.`,
    `ACCESSION   tailfinbase_${safeName}`,
    `SOURCE      synthetic DNA construct (TailFinBase)`,
    `FEATURES             Location/Qualifiers`,
    `     source          1..${seq.length}`,
    `                     /organism="synthetic DNA construct"`,
    `                     /mol_type="other DNA"`,
    `     promoter        35..52`,
    `                     /label="SP6 promoter"`,
    `     misc_feature    ${s5.pos + 1}..${s5.pos + s5.seq.length}`,
    `                     /label="${s5.name} (5' cloning site)"`,
    `     RBS             ${left.length + 1}..${left.length + kozak.length}`,
    `                     /label="Kozak (GCCACC)"`,
    `     CDS             ${cdsStart1}..${cdsEnd1}`,
    `                     /gene="${pcs2.symbol || safeName}"`,
    `                     /note="Zebrafish ${pcs2.txId || 'GRCz12tu'} (${cds.length} bp)"`,
    `     misc_feature    ${cdsEnd1 + 1}..${cdsEnd1 + s3.seq.length}`,
    `                     /label="${s3.name} (3' cloning site)"`,
    `     polyA_signal    ${160 + shift}..${340 + shift}`,
    `                     /label="SV40 poly(A) signal"`,
    linFeature.trimEnd(),
    `ORIGIN`,
  ].filter(Boolean);

  const lower = seq.toLowerCase();
  for (let i = 0; i < lower.length; i += 60) {
    const chunk = lower.slice(i, i + 60);
    const groups = chunk.match(/.{1,10}/g) || [];
    lines.push(`${String(i + 1).padStart(9, ' ')} ${groups.join(' ')}`);
  }
  lines.push('//');
  return lines.join('\n') + '\n';
}

// ─── One-Click IDT / Twist Order Sheet CSV Builder ───
export function buildOrderSheetCsv({ symbol = 'gene', f0Guides = null, pcs2 = null, umax = null } = {}) {
  const escCsv = (v) => `"${String(v ?? '').replace(/"/g, '""')}"`;
  const rows = [['Name', 'Sequence', 'Scale', 'Purification', 'Category', 'Notes']];

  if (f0Guides?.topGuides?.length) {
    f0Guides.topGuides.slice(0, 4).forEach((g, idx) => {
      if (g.t7Oligo) {
        rows.push([
          `${symbol}_F0_g${idx + 1}_T7`,
          g.t7Oligo,
          '25nm',
          'STD',
          'F0 sgRNA (T7 IVT)',
          `Lin=${g.linScore ?? ''}${g.lindelScore != null ? ` Lindel=${g.lindelScore}` : ''} ${g.chrom || ''} ${g.strand || ''}`,
        ]);
      }
    });
    const pr = f0Guides.top1Primers;
    if (pr?.fwd) {
      rows.push([`${symbol}_F0_g1_M13F_Fwd`, pr.m13_fwd || pr.fwd, '25nm', 'STD', 'F0 Genotyping PCR', `Amplicon ${pr.amplicon_bp || ''} bp Tm=${pr.fwd_tm || ''}C`]);
    }
    if (pr?.rev) {
      rows.push([`${symbol}_F0_g1_Rev`, pr.rev, '25nm', 'STD', 'F0 Genotyping PCR', `Amplicon ${pr.amplicon_bp || ''} bp Tm=${pr.rev_tm || ''}C`]);
    }
  }

  if (pcs2?.primers) {
    const f = pcs2.primers.fwd;
    const r = pcs2.primers.rev;
    if (f) {
      rows.push([f.name, f.sequence, '25nm', 'STD', 'pCS2+ SP6 Rescue', `${pcs2.selected5Prime?.name || ''} + Kozak, anneal Tm=${f.annealTm}C`]);
    }
    if (r) {
      rows.push([r.name, r.sequence, '25nm', 'STD', 'pCS2+ SP6 Rescue', `${pcs2.selected3Prime?.name || ''}, anneal Tm=${r.annealTm}C, amp=${pcs2.primers.ampliconBp}bp`]);
    }
  }

  const uList = [
    ...(umax?.zebrafish?.slice(0, 2) || []),
    ...(umax?.human?.slice(0, 1) || []),
  ];
  uList.forEach((u, idx) => {
    rows.push([
      `${symbol}_${u.species}_${u.editor}_${idx + 1}`,
      u.spacer,
      '25nm',
      'STD',
      'UMAX Base-Editing Spacer',
      `${u.editLabel} PAM=${u.pam} ${u.chrom ? `${u.chrom}:${u.genomicStart}-${u.genomicEnd}(${u.genomicStrand || u.strand})` : ''} ${u.assembly || ''}`.trim(),
    ]);
  });

  return rows.map((r) => r.map(escCsv).join(',')).join('\n') + '\n';
}

// ─── Functional Analysis Suite (#1, #4, #5, #6, #7, #8, #9, #10) ───
const FA_CODON_TABLE = {
  TTT:'F', TTC:'F', TTA:'L', TTG:'L', TCT:'S', TCC:'S', TCA:'S', TCG:'S',
  TAT:'Y', TAC:'Y', TAA:'*', TAG:'*', TGT:'C', TGC:'C', TGA:'*', TGG:'W',
  CTT:'L', CTC:'L', CTA:'L', CTG:'L', CCT:'P', CCC:'P', CCA:'P', CCG:'P',
  CAT:'H', CAC:'H', CAA:'Q', CAG:'Q', CGT:'R', CGC:'R', CGA:'R', CGG:'R',
  ATT:'I', ATC:'I', ATA:'I', ATG:'M', ACT:'T', ACC:'T', ACA:'T', ACG:'T',
  AAT:'N', AAC:'N', AAA:'K', AAG:'K', AGT:'S', AGC:'S', AGA:'R', AGG:'R',
  GTT:'V', GTC:'V', GTA:'V', GTG:'V', GCT:'A', GCC:'A', GCA:'A', GCG:'A',
  GAT:'D', GAC:'D', GAA:'E', GAG:'E', GGT:'G', GGC:'G', GGA:'G', GGG:'G',
};

const AA_MW = {
  A:71.08, R:156.19, N:114.10, D:115.09, C:103.14, E:129.12, Q:128.13, G:57.05,
  H:137.14, I:113.16, L:113.16, K:128.17, M:131.19, F:147.18, P:97.12, S:87.08,
  T:101.11, W:186.21, Y:163.18, V:99.13,
};
const AA_KD = {
  I:4.5, V:4.2, L:3.8, F:2.8, C:2.5, M:1.9, A:1.8, G:-0.4, T:-0.7, S:-0.8,
  W:-0.9, Y:-1.3, P:-1.6, H:-3.2, E:-3.5, Q:-3.5, D:-3.5, N:-3.5, K:-3.9, R:-4.5,
};
const AA_SYN_CODONS = {};
for (const [cod, aa] of Object.entries(FA_CODON_TABLE)) {
  if (!AA_SYN_CODONS[aa]) AA_SYN_CODONS[aa] = [];
  AA_SYN_CODONS[aa].push(cod);
}

function faRc(seq) {
  const m = { A:'T', T:'A', G:'C', C:'G', N:'N' };
  return String(seq || '').toUpperCase().split('').reverse().map((c) => m[c] || 'N').join('');
}

function faTm(seq) {
  const s = String(seq || '').toUpperCase().replace(/[^ACGT]/g, '');
  if (!s.length) return 0;
  const gc = (s.match(/[GC]/g) || []).length;
  return Number((64.9 + (41 * (gc - 16.4)) / s.length).toFixed(1));
}

function faGc(seq) {
  const s = String(seq || '').toUpperCase().replace(/[^ACGT]/g, '');
  if (!s.length) return 0;
  return Math.round(((s.match(/[GC]/g) || []).length / s.length) * 100);
}

export function faTranslate(cds) {
  const s = String(cds || '').toUpperCase().replace(/[^ACGT]/g, '');
  let out = '';
  for (let i = 0; i + 2 < s.length; i += 3) {
    const aa = FA_CODON_TABLE[s.slice(i, i + 3)] || 'X';
    if (aa === '*') break;
    out += aa;
  }
  return out;
}

// #1: LoF vs. GoF / Dominant-Negative Mechanism Estimator
export function computeMechanismEstimate(data, parsedVariant = null) {
  const h = data?.human || {};
  const g = h.gnomad || {};
  const cg = h.clingenDosage || {};
  const cv = h.clinvarConservation || {};
  const pLI = Number(g.pLI ?? NaN);
  const loeuf = Number(g.oe_lof_upper ?? NaN);
  const misZ = Number(g.mis_z ?? NaN);

  let lof = 35;
  let gofDn = 35;
  const reasons = [];

  if (Number.isFinite(pLI) && pLI >= 0.9) { lof += 22; reasons.push(`High LoF constraint (pLI ${pLI.toFixed(2)})`); }
  else if (Number.isFinite(pLI) && pLI < 0.2) { gofDn += 12; reasons.push(`LoF-tolerant (pLI ${pLI.toFixed(2)})`); }
  if (Number.isFinite(loeuf) && loeuf < 0.35) { lof += 12; }
  if (Number.isFinite(misZ) && misZ >= 3.0) { gofDn += 18; reasons.push(`High missense constraint (mis Z ${misZ.toFixed(2)})`); }

  if (cg.hi === '3') { lof += 25; reasons.push('ClinGen HI=3 (haploinsufficient)'); }
  else if (cg.hi === '30') { lof += 18; reasons.push('ClinGen HI=30 (autosomal recessive LoF)'); }
  if (cg.ts === '3') { gofDn += 20; reasons.push('ClinGen TS=3 (triplosensitive)'); }

  const plpMis = cv.plpMissense?.total || 0;
  const plpNon = cv.plpNonsense?.total || 0;
  if (plpMis >= 5 && plpNon === 0) { gofDn += 22; reasons.push(`All ${plpMis} P/LP variants are missense (0 nonsense)`); }
  else if (plpNon > plpMis && plpNon >= 5) { lof += 20; reasons.push(`LoF-enriched ClinVar spectrum (${plpNon} nonsense vs ${plpMis} missense)`); }

  const vt = String(parsedVariant?.type || '').toLowerCase();
  if (vt === 'nonsense' || vt === 'frameshift' || vt === 'splice') { lof += 24; reasons.push(`Patient variant is truncating (${vt})`); }
  else if (vt === 'missense') { gofDn += 8; }

  const sum = Math.max(1, lof + gofDn);
  const lofPct = Math.round((lof / sum) * 100);
  const gofPct = 100 - lofPct;
  const call = lofPct >= 62 ? 'Loss-of-Function (LoF)' : gofPct >= 62 ? 'Gain-of-Function / Dominant-Negative' : 'Mixed / Unclear Mechanism';
  const experiment = lofPct >= 62
    ? 'F0 knockout (Lin 2025) + WT pCS2+ wobble mRNA rescue. Compare WT vs. patient-mutant rescue for hypomorphy.'
    : gofPct >= 62
    ? 'Dose-titrated mRNA overexpression (WT vs. patient mutant) and/or UMAX base-editing knock-in. F0 KO alone may miss phenotype.'
    : 'Run both F0 knockout (with WT rescue) AND WT vs. mutant mRNA titration to separate LoF from DN/GoF.';

  return { call, lofPct, gofPct, reasons: reasons.slice(0, 5), experiment };
}

// #4: CRISPR-Resistant Wobble Rescue CDS (silent mutations under F0 sgRNA spacer & PAM)
export function designWobbleRescueCds(cdsRaw, spacerRaw) {
  const cds = String(cdsRaw || '').toUpperCase().replace(/[^ACGT]/g, '');
  const spacer = String(spacerRaw || '').toUpperCase().replace(/[^ACGT]/g, '');
  if (cds.length < 60 || spacer.length !== 20) return null;

  let strand = '+';
  let pos = cds.indexOf(spacer);
  if (pos === -1) {
    const rcSp = faRc(spacer);
    pos = cds.indexOf(rcSp);
    strand = '-';
  }
  if (pos === -1) return null;

  // Target window spans spacer (20 nt) + PAM (3 nt downstream on + or upstream on -)
  const winStart = strand === '+' ? pos : Math.max(0, pos - 3);
  const winEnd = strand === '+' ? Math.min(cds.length, pos + 23) : pos + 20;

  const chars = cds.split('');
  const changes = [];
  const origProt = faTranslate(cds);

  const tryMutateCodon = (codStart, label) => {
    if (codStart < 0 || codStart + 3 > cds.length) return false;
    const oldCod = chars.slice(codStart, codStart + 3).join('');
    const aa = FA_CODON_TABLE[oldCod];
    if (!aa || aa === '*' || aa === 'M' || aa === 'W') return false;
    const alts = (AA_SYN_CODONS[aa] || []).filter((c) => c !== oldCod);
    if (!alts.length) return false;
    // Pick synonym with most nucleotide differences inside [winStart, winEnd)
    let best = null;
    let bestScore = -1;
    for (const alt of alts) {
      let sc = 0;
      for (let k = 0; k < 3; k++) {
        const gi = codStart + k;
        if (gi >= winStart && gi < winEnd && alt[k] !== oldCod[k]) sc++;
      }
      if (sc > bestScore) { bestScore = sc; best = alt; }
    }
    if (!best || bestScore <= 0) return false;
    for (let k = 0; k < 3; k++) {
      const gi = codStart + k;
      if (best[k] !== oldCod[k]) {
        changes.push({ ntPos: gi + 1, codonNum: Math.floor(codStart / 3) + 1, aa, from: oldCod[k], to: best[k], oldCodon: oldCod, newCodon: best, region: label });
        chars[gi] = best[k];
      }
    }
    return true;
  };

  // First mutate PAM codon(s), then PAM-proximal seed codons (max 6 silent edits total)
  const pamCoords = strand === '+' ? [pos + 20, pos + 21, pos + 22] : [pos - 3, pos - 2, pos - 1];
  const seedCoords = strand === '+'
    ? [pos + 18, pos + 15, pos + 12, pos + 9]
    : [pos + 1, pos + 4, pos + 7, pos + 10];

  const touched = new Set();
  for (const idx of pamCoords) {
    const cs = Math.floor(idx / 3) * 3;
    if (touched.has(cs)) continue;
    touched.add(cs);
    tryMutateCodon(cs, 'PAM');
  }
  for (const idx of seedCoords) {
    if (changes.length >= 5) break;
    const cs = Math.floor(idx / 3) * 3;
    if (touched.has(cs)) continue;
    touched.add(cs);
    tryMutateCodon(cs, 'Seed');
  }

  const mutatedCds = chars.join('');
  const newProt = faTranslate(mutatedCds);
  const pamSeqAfter = strand === '+' ? mutatedCds.slice(pos + 20, pos + 23) : faRc(mutatedCds.slice(Math.max(0, pos - 3), pos));
  const pamDisrupted = !/^[ACGT]GG$/.test(pamSeqAfter);
  const seedChanges = changes.filter((c) => c.region === 'Seed').length;

  return {
    spacer,
    strand,
    targetNtStart: pos + 1,
    pamDisrupted,
    pamAfter: pamSeqAfter,
    totalSilentEdits: changes.length,
    seedMismatches: seedChanges,
    proteinIdentical: origProt === newProt,
    changes,
    mutatedCds,
    snippetBefore: cds.slice(Math.max(0, winStart - 6), Math.min(cds.length, winEnd + 6)),
    snippetAfter: mutatedCds.slice(Math.max(0, winStart - 6), Math.min(cds.length, winEnd + 6)),
  };
}

// #5: Sanger / ICE Cut-Site & Repair-Outcome Reference
export function buildAmpliconRepairPreview(guide, top1Primers = null) {
  if (!guide?.context60bp || !guide?.spacer) return null;
  const ctx = String(guide.context60bp).toUpperCase();
  const sp = String(guide.spacer).toUpperCase();
  const idx = ctx.indexOf(sp);
  // In precomputed Lindel 60-bp context, cut site is always at index 30 (3 bp upstream of PAM at 33..36)
  const cutIdx = idx >= 0 ? idx + 17 : 30;
  const left = ctx.slice(0, cutIdx);
  const right = ctx.slice(cutIdx);
  const outcomes = [
    { indel: '-1 bp', type: 'Frameshift', note: 'High-efficiency PTC / NMD trigger' },
    { indel: '+1 bp', type: 'Frameshift', note: 'Common Cas9 staggered-cut fill-in' },
    { indel: '-2 bp', type: 'Frameshift', note: 'Out-of-frame deletion' },
    { indel: '-3 bp', type: 'In-frame', note: 'Single-aa loss — verify protein impact' },
    { indel: '-4 bp / -5 bp', type: 'Frameshift', note: 'Microhomology-mediated deletion' },
  ];
  return {
    left,
    right,
    annotated: `${left}▼${right}`,
    cutIdx,
    ampliconBp: top1Primers?.amplicon_bp || null,
    fwdPrimer: top1Primers?.fwd || '',
    revPrimer: top1Primers?.rev || '',
    lindelScore: guide.lindelScore ?? null,
    outcomes,
  };
}

// #6: N- vs. C-Terminal Tagging & Construct Safety Checker
export function analyzeConstructTagging(cdsRaw, uniprotFeatures = []) {
  const prot = faTranslate(cdsRaw);
  if (!prot.length) return null;
  let mwDa = 18.015; // H2O
  let posRes = 0;
  let negRes = 0;
  for (const aa of prot) {
    mwDa += AA_MW[aa] || 110;
    if (aa === 'K' || aa === 'R') posRes++;
    else if (aa === 'D' || aa === 'E') negRes++;
    else if (aa === 'H') posRes += 0.1;
  }
  const mwKda = Number((mwDa / 1000).toFixed(1));
  const netCharge7 = posRes - negRes;
  const estPi = Number((7.0 + Math.max(-3.0, Math.min(3.5, netCharge7 / Math.max(8, prot.length * 0.08)))).toFixed(1));

  // Kyte-Doolittle N-terminal signal peptide heuristic (avg hydropathy >= 1.6 in window of 12 aa within first 30 aa)
  let maxNtermKd = -5;
  const nHead = prot.slice(0, Math.min(32, prot.length));
  for (let i = 0; i <= nHead.length - 12; i++) {
    let s = 0;
    for (let j = i; j < i + 12; j++) s += AA_KD[nHead[j]] ?? 0;
    if (s / 12 > maxNtermKd) maxNtermKd = s / 12;
  }
  const hasSignalPeptideFeat = (uniprotFeatures || []).some((f) => /signal/i.test(f.type || ''));
  const hasSignalPeptide = hasSignalPeptideFeat || maxNtermKd >= 1.6;

  // C-terminal motif checks (ER retention KDEL/HDEL, PDZ ligand, CAAX prenylation)
  const tail = prot.slice(-4);
  const cTermMotif = /(KDEL|HDEL)$/.test(tail) ? 'ER retention (KDEL/HDEL)'
    : /^C[A-Z]{2}[A-Z]$/.test(tail) && /^[AILMV]/.test(tail[1]) ? 'CAAX lipidation/prenylation motif'
    : null;

  const tmCount = (uniprotFeatures || []).filter((f) => /transmembrane/i.test(f.type || '')).length;
  let recommendation = 'N- or C-terminal tag acceptable';
  let avoid = '';
  if (hasSignalPeptide && !cTermMotif) {
    recommendation = 'Prefer C-terminal tag (or insert tag after signal peptide cleavage site)';
    avoid = 'Avoid bare N-terminal tag — blocks ER translocation / cleavage';
  } else if (cTermMotif && !hasSignalPeptide) {
    recommendation = 'Prefer N-terminal tag';
    avoid = `Avoid C-terminal tag — disrupts ${cTermMotif}`;
  } else if (hasSignalPeptide && cTermMotif) {
    recommendation = 'Use internal flexible-loop tag (or untagged rescue + antibody)';
    avoid = `Both termini have trafficking motifs (signal peptide + ${cTermMotif})`;
  }

  return {
    aaLength: prot.length,
    mwKda,
    estPi,
    hasSignalPeptide,
    maxNtermKd: Number(maxNtermKd.toFixed(2)),
    cTermMotif,
    tmCount,
    recommendation,
    avoid,
  };
}

// #7: RT-qPCR Primer Designer (70–150 bp amplicon from zebrafish CDS)
export function designQpcrPrimers(cdsRaw, symbol = 'gene') {
  const cds = String(cdsRaw || '').toUpperCase().replace(/[^ACGT]/g, '');
  if (cds.length < 180) return null;
  const searchStart = Math.max(30, Math.floor(cds.length * 0.2));
  const searchEnd = Math.min(cds.length - 120, Math.floor(cds.length * 0.85));

  let best = null;
  for (let i = searchStart; i <= searchEnd; i += 3) {
    const fwd = cds.slice(i, i + 20);
    if (/TTTT|GGGG/.test(fwd)) continue;
    const fGc = faGc(fwd);
    const fTm = faTm(fwd);
    if (fGc < 35 || fGc > 65 || fTm < 45 || fTm > 68) continue;
    for (const amp of [95, 110, 125, 140]) {
      const rEnd = i + amp;
      if (rEnd > cds.length) continue;
      const rev = faRc(cds.slice(rEnd - 20, rEnd));
      if (/TTTT|GGGG/.test(rev)) continue;
      const rGc = faGc(rev);
      const rTm = faTm(rev);
      if (rGc < 35 || rGc > 65 || rTm < 45 || rTm > 68) continue;
      const tmDiff = Math.abs(fTm - rTm);
      if (tmDiff > 3.5) continue;
      const score = 100 - tmDiff * 10 - Math.abs(fTm - 56) * 2 - Math.abs(rTm - 56) * 2 + (/[GC]$/.test(fwd) ? 4 : 0) + (/[GC]$/.test(rev) ? 4 : 0);
      if (!best || score > best.score) {
        best = {
          symbol,
          fwd, fwdTm: fTm, fwdGc: fGc,
          rev, revTm: rTm, revGc: rGc,
          ampliconBp: amp,
          startNt: i + 1,
          score: Number(score.toFixed(1)),
        };
      }
    }
  }
  return best;
}

// #8: Ohnolog Co-Expression Partition (Daniocell)
export function computeOhnologCoexpression(zfOrthologs = [], ohnologDiff = null) {
  if (!Array.isArray(zfOrthologs) || zfOrthologs.length < 2 || !ohnologDiff) return null;
  const aSym = ohnologDiff.aSymbol || zfOrthologs[0]?.symbol || 'Ohnolog A';
  const bSym = ohnologDiff.bSymbol || zfOrthologs[1]?.symbol || 'Ohnolog B';
  const aSet = new Set((ohnologDiff.aOnly || []).map(String));
  const bSet = new Set((ohnologDiff.bOnly || []).map(String));
  const shared = (ohnologDiff.shared || []).map(String);
  const strategy = shared.length >= 2 || (ohnologDiff.overlapPct ?? 0) >= 40
    ? 'Co-expressed in key tissues — multiplex double KO (both ohnologs) recommended.'
    : 'Largely sub-functionalized — single KO can isolate tissue-specific phenotypes.';
  return { aSym, bSym, aOnly: [...aSet].slice(0, 6), bOnly: [...bSet].slice(0, 6), shared: shared.slice(0, 6), overlapPct: ohnologDiff.overlapPct ?? 0, strategy };
}

// #9: Developmental Assay Timeline Generator
export function buildDevAssayTimeline(daniocell, exprCalls = []) {
  const peak = String(daniocell?.peakStage || daniocell?.topStages?.[0]?.stage || '').toLowerCase();
  const early = /0-6|3-6|4-6|10-12|12-14|early|blastula|gastrula/.test(peak)
    || (exprCalls || []).some((c) => /zygote|cleavage|blastula|gastrula/i.test(c.stage || ''));
  const mid = /24|36|48|pharyngula/.test(peak);
  const late = /72|96|120|5 ?dpf|larva/.test(peak);
  return [
    { window: '0 hpf (1-cell)', action: 'Inject Cas9 RNP (± wobble rescue mRNA). Keep uninjected & Cas9-only sibling controls.' },
    { window: '6–12 hpf', action: early ? 'PRIORITY: Score gastrulation/epiboly defects (early onset detected in Daniocell).' : 'Check early toxicity/death (<15% in Cas9-only control).' },
    { window: '24–48 hpf', action: mid ? 'PRIORITY: Primary peak window — image gross morphology, heart rate, touch-evoked escape & neural markers.' : 'Baseline morphology screen: axis, brain ventricles, somites, edema, yolk extension.' },
    { window: '72 hpf – 5 dpf', action: late ? 'PRIORITY: Peak larval window — craniofacial (Alcian), otoliths/hair cells, swim bladder, locomotor tracking.' : 'Functional readout: behavior tracking, cardiac/renal edema, swim bladder inflation, collect DNA for ICE/Sanger.' },
    { window: 'Validation', action: 'Extract gDNA from ≥8 single embryos (cut efficiency) + RT-qPCR RNA (NMD / ohnolog compensation).' },
  ];
}

// #10: F0 + Rescue Injection Matrix & Two-Proportion Statistical Power Calculator
export function computeInjectionMatrix(cdsLengthBp = 1500, hasOhnolog = false, pCtrl = 0.05, pF0 = 0.65, power = 0.8) {
  const refLen = 1500;
  const lenRatio = Math.max(0.25, Math.min(4.0, (Number(cdsLengthBp) || refLen) / refLen));
  const mrnaPg = Math.round(100 * lenRatio);
  const zAlpha = 1.96; // two-sided alpha = 0.05
  const zBeta = power >= 0.9 ? 1.282 : 0.842;
  const pBar = (pCtrl + pF0) / 2;
  const num = Math.pow(zAlpha * Math.sqrt(2 * pBar * (1 - pBar)) + zBeta * Math.sqrt(pCtrl * (1 - pCtrl) + pF0 * (1 - pF0)), 2);
  const den = Math.max(0.001, Math.pow(pF0 - pCtrl, 2));
  const nPerArm = Math.max(8, Math.ceil(num / den));
  const bufferedN = Math.ceil(nPerArm * 1.25); // +25% injection survival buffer

  const arms = [
    { arm: 'Uninjected sibling', reagent: '—', dose: '—', n: bufferedN, purpose: 'Clutch health baseline' },
    { arm: 'Cas9-only control', reagent: 'SpCas9 protein', dose: '250–300 pg', n: bufferedN, purpose: 'Injection toxicity control' },
    { arm: 'F0 Single KO', reagent: '1–2 top sgRNAs + Cas9', dose: '~240 pg total RNP', n: bufferedN, purpose: 'Primary LoF phenotype' },
  ];
  if (hasOhnolog) {
    arms.push({ arm: 'F0 Double Ohnolog KO', reagent: 'Ohnolog A+B sgRNAs + Cas9', dose: '~240–300 pg RNP', n: bufferedN, purpose: 'Overcome teleost WGD redundancy' });
  }
  arms.push(
    { arm: 'F0 + WT Wobble Rescue', reagent: 'RNP + Cas9-resistant WT mRNA', dose: `${mrnaPg} pg mRNA`, n: bufferedN, purpose: 'Confirm specificity (on-target rescue)' },
    { arm: 'F0 + Patient-Mutant Rescue', reagent: 'RNP + mutant wobble mRNA', dose: `${mrnaPg} pg mRNA`, n: bufferedN, purpose: 'Test patient variant pathogenicity' },
  );
  return { cdsLengthBp: Number(cdsLengthBp) || refLen, mrnaPg, pCtrl, pF0, power, nPerArm, bufferedN, arms };
}

// ─── Gap-Filling Helpers (Non-coding variants, Fallback Models, Lit×Alleles, Single-Gene HPO Score, Phenopackets) ───

export function classifyVariantInput(raw) {
  const s = String(raw || '').trim();
  if (!s) return { kind: 'empty', raw: s, proteinVariant: null, isNonCoding: false, message: '' };
  const pv = parseProteinVariant(s);
  if (pv) {
    return { kind: 'protein', raw: s, proteinVariant: pv, isNonCoding: false, message: '' };
  }
  if (/^VCV\d{6,}/i.test(s)) {
    return { kind: 'vcv', raw: s, proteinVariant: null, isNonCoding: false, message: `ClinVar accession detected (${s}) — resolving to MANE protein/consequence…` };
  }
  if (/^rs\d{3,}$/i.test(s)) {
    return { kind: 'rsid', raw: s, proteinVariant: null, isNonCoding: false, message: `dbSNP rsID detected (${s}) — resolving to MANE protein/consequence…` };
  }
  if (/^(NC_\d+|chr[\dXYM]+)[:.]?g?\./i.test(s) || /^g\./i.test(s)) {
    return { kind: 'genomic', raw: s, proteinVariant: null, isNonCoding: false, message: `Genomic HGVS detected (${s}) — resolving to MANE transcript…` };
  }
  if (/^c\.\d+[+-]\d+/i.test(s) || /\d+[+-][12][ACGT]>[ACGT]/i.test(s)) {
    return { kind: 'splice', raw: s, proteinVariant: null, isNonCoding: true, message: `Splice-site variant (${s}) — not modellable as a coding amino-acid swap.` };
  }
  if (/^c\.(-\d+|\*\d+)/i.test(s)) {
    return { kind: 'utr', raw: s, proteinVariant: null, isNonCoding: true, message: `UTR / regulatory variant (${s}) — not modellable as a coding amino-acid swap.` };
  }
  if (/^(NM_|ENST|XM_)?[\d.]*:?c\./i.test(s) || /^c\./i.test(s)) {
    return { kind: 'cdna', raw: s, proteinVariant: null, isNonCoding: false, message: `cDNA HGVS detected (${s}) — resolving to MANE protein change…` };
  }
  return {
    kind: 'unknown',
    raw: s,
    proteinVariant: null,
    isNonCoding: false,
    message: `Could not parse "${s}". Accepted: p.R1648H, Arg175His, c.4338+1G>A, c.4943G>A, g.…, rsID, or ClinVar VCV.`,
  };
}

export function computeFallbackOrganisms(data, conc = null, suit = null) {
  const sym = String(data?.human?.symbol || '').toUpperCase();
  const desc = `${data?.human?.name || ''} ${data?.human?.summary || ''}`.toLowerCase();
  const zfScore = suit?.zebrafish?.total ?? 0;
  const mmScore = suit?.mouse?.total ?? 0;
  const bothWeak = (zfScore < 55 && mmScore < 55);
  const suggestions = [];

  // Channelopathies / excitable membrane genes -> iPSC neurons on MEA or Xenopus oocytes
  const isChannel = /^(SCN|KCN|CACN|GABR|GRIN|GRIA|CLCN|TRPV|RYR|ATP1A)/.test(sym) || /ion channel|voltage-gated|sodium channel|potassium channel|calcium channel|channelopathy/.test(desc);
  if (isChannel) {
    suggestions.push({
      model: 'Patient iPSC-derived neurons on MEA',
      priority: 'High',
      reason: `${sym} is an ion channel / excitable-membrane gene — human iPSC neurons on multi-electrode array (MEA) plus patch-clamp capture exact human firing kinetics and pharmacology directly.`,
    });
    suggestions.push({
      model: 'Xenopus laevis oocyte (TEVC electrophysiology)',
      priority: 'Medium',
      reason: 'Gold-standard heterologous readout for two-electrode voltage clamp (TEVC) biophysical characterization of missense variants (GoF vs LoF).',
    });
  }

  // Heart / cardiac rhythm / sarcomere
  const isCardiac = /^(MYH7|MYBPC3|TNNT2|TTN|LMNA|DSP|PKP2|PLN)/.test(sym) || /cardiomyopathy|arrhythmia|sarcomere/.test(desc);
  if (isCardiac) {
    suggestions.push({
      model: 'iPSC-derived cardiomyocytes (EHT / contractility)',
      priority: 'High',
      reason: 'Human engineered heart tissues (EHTs) resolve sarcomere mechanics and arrhythmia directly in human genetic background.',
    });
  }

  // Weak vertebrate scores -> invertebrate / rat / human cellular escape hatch
  if (bothWeak) {
    suggestions.push({
      model: 'Drosophila melanogaster / C. elegans (Alliance)',
      priority: 'High',
      reason: `Both zebrafish (${zfScore}/100) and mouse (${mmScore}/100) scores are below 55 — check rapid invertebrate genetics or humanized transgenics.`,
    });
    suggestions.push({
      model: 'Rattus norvegicus (rat) knockout / knock-in',
      priority: 'Medium',
      reason: 'Useful when mouse embryos fail to survive, pharmacokinetic/behavioral testing needs larger CNS, or cortical complexity is required.',
    });
    suggestions.push({
      model: 'Human cell-line / organoid functional assay',
      priority: 'High',
      reason: 'When vertebrate ortholog identity or phenotype transfer is poor, direct patient fibroblasts, HAP1/HEK293 knock-in, or iPSC organoids are the most faithful model.',
    });
  } else if (!suggestions.length) {
    suggestions.push({
      model: 'Rattus norvegicus / Xenopus / Drosophila (Alliance)',
      priority: 'Optional',
      reason: `Vertebrate models score well (ZF ${zfScore}, MM ${mmScore}). Consider Xenopus for rapid mRNA overexpression or Drosophila for high-throughput genetic modifier screens.`,
    });
  }

  return { bothWeak, zfScore, mmScore, isChannel, isCardiac, suggestions };
}

export function crossRefAllelesWithLit(alleles = [], literature = []) {
  const litArr = Array.isArray(literature) ? literature : [];
  if (!litArr.length) return (alleles || []).map((a) => ({ ...a, litMatches: [] }));

  return (alleles || []).map((a) => {
    const sym = String(a?.symbol || a?.name || '').trim();
    // Extract concise distinctive token (e.g. allele superscript like "s552", "em1", "tm1a", "R1648H")
    const supMatch = sym.match(/<([^>]+)>/);
    const tokenRaw = supMatch ? supMatch[1] : sym.replace(/^[^_]+_/, '');
    const tokens = [tokenRaw, sym].filter((t) => t && t.length >= 3);
    const litMatches = [];
    for (const p of litArr) {
      const hay = `${p?.title || ''} ${p?.abstract || ''}`.toLowerCase();
      if (tokens.some((t) => hay.includes(t.toLowerCase()))) {
        litMatches.push({
          pmid: p.pmid || p.id || '',
          title: p.title || '',
          year: p.year || '',
        });
      }
      if (litMatches.length >= 3) break;
    }
    return { ...a, litMatches };
  });
}

export function computeSingleGeneHpoConcordance(rawTerms, data) {
  const terms = parsePatientTerms(rawTerms || '');
  if (!terms.length) return { score: null, totalTerms: 0, matchedTerms: [], bySource: { hpo: 0, zfin: 0, mgi: 0, impc: 0, disease: 0 } };

  const hpoList = (data?.human?.hpo?.items || []).map((x) => x.name || x.term || '').filter(Boolean);
  const zfList = (data?.selectedZebrafish?.phenotypes?.items || []).map((x) => x.statement || x.phenotype || '').filter(Boolean);
  const mmList = (data?.selectedMouse?.phenotypes?.items || []).map((x) => x.statement || x.phenotype || '').filter(Boolean);
  const impcList = (data?.selectedMouse?.impc?.phenotypes || []).map((x) => x.mpTerm || '').filter(Boolean);
  const disList = [
    ...(data?.human?.diseases?.items || []).map((x) => `${x.name || ''} ${x.summary || ''}`),
    ...(data?.human?.orphadata?.items || []).map((x) => x.name || ''),
    ...(data?.human?.gencc?.items || []).map((x) => x.disease || ''),
  ].filter(Boolean);

  const bySource = { hpo: 0, zfin: 0, mgi: 0, impc: 0, disease: 0 };
  const matchedTerms = [];

  for (const t of terms) {
    const tArr = [t];
    const hitHpo = hpoList.some((s) => textMatchesPatient(s, tArr));
    const hitZf = zfList.some((s) => textMatchesPatient(s, tArr));
    const hitMm = mmList.some((s) => textMatchesPatient(s, tArr));
    const hitImpc = impcList.some((s) => textMatchesPatient(s, tArr));
    const hitDis = disList.some((s) => textMatchesPatient(s, tArr));
    if (hitHpo) bySource.hpo++;
    if (hitZf) bySource.zfin++;
    if (hitMm) bySource.mgi++;
    if (hitImpc) bySource.impc++;
    if (hitDis) bySource.disease++;
    if (hitHpo || hitZf || hitMm || hitImpc || hitDis) {
      matchedTerms.push({ term: t, hpo: hitHpo, zfin: hitZf, mgi: hitMm, impc: hitImpc, disease: hitDis });
    }
  }

  // Weight vertebrate model hits highest (ZFIN/MGI/IMPC), plus human HPO/disease support
  let pts = 0;
  for (const t of matchedTerms) {
    if (t.zfin || t.mgi || t.impc) pts += 1;
    else if (t.hpo || t.disease) pts += 0.5;
  }
  const score = Math.min(100, Math.round((pts / terms.length) * 100));
  return { score, totalTerms: terms.length, matchedTerms, bySource };
}

export function buildPhenopacketJson(data, hpoRaw = '', parsedVar = null, parsedVar2 = null) {
  const sym = data?.human?.symbol || 'UNKNOWN';
  const terms = parsePatientTerms(hpoRaw || '');
  const hpoItems = data?.human?.hpo?.items || [];
  const phenotypicFeatures = terms.map((label) => {
    const match = hpoItems.find((h) => textMatchesPatient(h.name || h.term || '', [label]));
    return {
      type: {
        id: match?.id || 'HP:0000118',
        label: match?.name || match?.term || label,
      },
    };
  });

  const genomicInterpretations = [];
  const pushVar = (pv, idx) => {
    if (!pv) return;
    genomicInterpretations.push({
      subjectOrBiosampleId: `proband-allele-${idx}`,
      interpretationStatus: 'CANDIDATE',
      variantInterpretation: {
        variationDescriptor: {
          id: `${sym}:${pv.label || pv.raw}`,
          geneContext: { symbol: sym, valueId: data?.human?.hgncId || '' },
          expressions: [{ syntax: 'hgvs.p', value: pv.label || pv.raw }],
          allelicState: parsedVar2 ? { id: 'GENO:0000135', label: 'heterozygous (compound het / in trans candidate)' } : undefined,
        },
      },
    });
  };
  pushVar(parsedVar, 1);
  pushVar(parsedVar2, 2);

  return {
    id: `tailfinbase-${sym.toLowerCase()}-${new Date().toISOString().slice(0, 10)}`,
    phenotypicFeatures,
    interpretations: [{
      id: `${sym}-interpretation`,
      progressStatus: 'SOLVED',
      diagnosis: { genomicInterpretations },
    }],
    metaData: {
      created: new Date().toISOString(),
      createdBy: 'TailFinBase',
      phenopacketSchemaVersion: '2.0',
      resources: [
        { id: 'hp', name: 'Human Phenotype Ontology', url: 'http://purl.obolibrary.org/obo/hp.owl', namespacePrefix: 'HP' },
      ],
    },
  };
}

export function parsePhenopacketJson(text) {
  const obj = typeof text === 'string' ? JSON.parse(text) : text;
  if (!obj || typeof obj !== 'object') throw new Error('Invalid Phenopacket JSON');
  const features = (obj.phenotypicFeatures || []).map((f) => f?.type?.label || f?.type?.id || '').filter(Boolean);
  let gene = '';
  const variants = [];
  for (const interp of (obj.interpretations || [])) {
    for (const gi of (interp?.diagnosis?.genomicInterpretations || [])) {
      const vd = gi?.variantInterpretation?.variationDescriptor;
      if (!gene && vd?.geneContext?.symbol) gene = vd.geneContext.symbol;
      const expr = (vd?.expressions || []).find((e) => /hgvs\.p|hgvs\.c/i.test(e?.syntax || ''))?.value;
      if (expr) variants.push(String(expr).includes(':') ? String(expr).split(':').pop() : String(expr));
    }
  }
  return {
    gene,
    variant1: variants[0] || '',
    variant2: variants[1] || '',
    hpoTerms: features,
    hpoRaw: features.join(', '),
  };
}

// ─── Wave 1 High-Impact Functional Helpers ───

/**
 * Rank a candidate gene by TRACTABILITY ("cost & time to prove"), orthogonal to pathogenicity.
 * Works on Batch Triage rows (or synthetic objects) without fabricating dollar quotes.
 */
export function computeTractabilityScore(row = {}) {
  const zfId = Number(row.zfId ?? 0);
  const mmId = Number(row.mmId ?? 0);
  const zfMult = Number(row.zfMult ?? 1);
  const zfAlleles = Number(row.zfAlleles ?? 0);
  const zfPhenos = Number(row.zfPhenos ?? 0);
  const mmAlleles = Number(row.mmAlleles ?? 0);
  const hasDaniocell = Boolean(row.hasDaniocell);
  const cdsBp = Number(row.cdsBp ?? 0);

  const factors = [];
  let score = 0;

  // 1. Orthology cleanliness (25 pts)
  if (zfId > 0 && zfMult === 1) { score += 25; factors.push('1:1 ZF ortholog (+25)'); }
  else if (zfId > 0 && zfMult === 2) { score += 12; factors.push('1:2 ohnolog (+12)'); }
  else if (zfId > 0) { score += 6; factors.push(`1:${zfMult} paralog (+6)`); }
  else if (mmId > 0) { score += 8; factors.push('Mouse-only ortholog (+8)'); }

  // 2. Sequence conservation (20 pts)
  const bestId = Math.max(zfId, mmId * 0.85);
  const consPts = Math.min(20, Math.round((bestId / 100) * 20));
  score += consPts;
  factors.push(`Conservation ${zfId || mmId}% (+${consPts})`);

  // 3. Existing stock / allele readiness (25 pts)
  if (zfAlleles > 0 && zfPhenos > 0) { score += 25; factors.push(`ZFIN line + phenos (+25)`); }
  else if (zfAlleles > 0) { score += 16; factors.push(`ZFIN allele exists (+16)`); }
  else if (mmAlleles > 0) { score += 12; factors.push(`MGI allele exists (+12)`); }
  else { factors.push('De novo build (0)'); }

  // 4. CDS / mRNA rescue tractability (15 pts)
  if (cdsBp > 0 && cdsBp <= 2500) { score += 15; factors.push(`Compact CDS ${cdsBp} bp (+15)`); }
  else if (cdsBp > 2500 && cdsBp <= 4500) { score += 9; factors.push(`Mid CDS ${cdsBp} bp (+9)`); }
  else if (cdsBp > 4500) { score += 3; factors.push(`Long CDS ${cdsBp} bp (+3)`); }
  else { score += 10; factors.push('Std F0/pCS2+ assumed (+10)'); }

  // 5. Atlas & assay readout readiness (15 pts)
  if (hasDaniocell) { score += 15; factors.push('Daniocell scRNA-seq (+15)'); }
  else if (zfPhenos > 0) { score += 10; factors.push('Known ZF phenos (+10)'); }
  else { score += 4; factors.push('Limited atlas (+4)'); }

  score = Math.min(100, Math.max(0, score));
  const timelineTier =
    score >= 78 ? '2-wk F0 / existing'
    : score >= 58 ? '2–4 mo rescue/stable'
    : score >= 38 ? '4–9 mo KI / dual KO'
    : '9–12+ mo mouse/fallback';

  return { score, timelineTier, factors };
}

export const CURATED_HPO_ASSAYS = [
  {
    id: 'seizure',
    domain: 'Neurological / Epilepsy',
    match: /seiz|epilep|convuls|status epilep|dravet|myoclon/i,
    assay: 'PTZ-induced locomotor & calcium seizure assay (EthoVision / DanioVision)',
    stage: '5–7 dpf',
    readout: 'High-speed burst count, distance moved, GCaMP6f synchrony',
    plateReadable: true,
    throughput: '96-well',
    protocol: 'Baraban et al., Neuroscience 2005 (standard PTZ zebrafish model)',
  },
  {
    id: 'hearing',
    domain: 'Auditory / Vestibular',
    match: /hear|deaf|auditory|sensorineural|cochlear|vestib|balance|hair cell|dfnb/i,
    assay: 'Acoustic startle / prepulse inhibition + DASPEI/FM1-43 lateral-line hair-cell staining',
    stage: '5–6 dpf',
    readout: 'Startle response amplitude/latency & neuromast hair-cell survival count',
    plateReadable: true,
    throughput: '96-well (imaging) / 24–96-well (behavior)',
    protocol: 'Zebrafish lateral-line hair-cell & acoustic startle assays',
  },
  {
    id: 'vision',
    domain: 'Ophthalmologic / Retinal',
    match: /retin|blind|vision|nystagm|macula|cone|rod|optic|photorecept|cataract|coloboma/i,
    assay: 'Optokinetic response (OKR) + Visual Motor Response (VMR) dark–light flash',
    stage: '5–7 dpf',
    readout: 'Saccade frequency/gain (OKR) & light-transition velocity (VMR)',
    plateReadable: true,
    throughput: '96-well (VMR) / Low–Med (OKR)',
    protocol: 'Emran et al., J Vis Exp 2008 (VMR) / Brockerhoff OKR assay',
  },
  {
    id: 'cardiac',
    domain: 'Cardiovascular',
    match: /cardio|heart|arrhythm|ventric|atrial|bradycard|tachycard|qt |myocard|sarcomer/i,
    assay: 'High-speed video heartbeat & fractional shortening + Tg(myl7:EGFP) morphology',
    stage: '2–5 dpf',
    readout: 'Heart rate (bpm), % fractional shortening, pericardial edema score',
    plateReadable: true,
    throughput: '96-well automated imaging',
    protocol: 'Standard zebrafish brightfield/Tg(myl7:EGFP) cardiac contractility assay',
  },
  {
    id: 'craniofacial',
    domain: 'Craniofacial / Skeletal',
    match: /cranio|cleft|palate|micrognath|dysmorph|skelet|bone|dwarf|achondro|short stature|scolios|craniosynost/i,
    assay: 'Alcian blue cartilage & Alizarin red bone staining (+ head-width/Meckel angle morphometry)',
    stage: '5–7 dpf (cartilage) / 14+ dpf (bone)',
    readout: 'Ceratohyal angle, jaw length ratio, craniofacial symmetry',
    plateReadable: true,
    throughput: '24–96-well imaging',
    protocol: 'Walker & Kimmel / standard Alcian blue–Alizarin red double stain',
  },
  {
    id: 'neuromuscular',
    domain: 'Neuromuscular / Motor',
    match: /myopath|musc|hypoton|ataxi|weak|motor|spastic|dystroph|paralys|gait|chorea/i,
    assay: 'Touch-evoked escape response (TEER) + polarized-light birefringence',
    stage: '2–5 dpf',
    readout: 'Escape distance/latency & sarcomere birefringence integrity score',
    plateReadable: true,
    throughput: '96-well (spontaneous coiling/swimming) / Med (birefringence)',
    protocol: 'Granato/Saint-Amant TEER & Smith et al. muscle birefringence assay',
  },
  {
    id: 'neurodev',
    domain: 'Neurodevelopmental / Brain',
    match: /microceph|macroceph|autism|intellect|develop.*delay|brain|cortical|hydroceph|corpus callos/i,
    assay: 'Brain-volume morphometry (Tg(elavl3:H2B-GCaMP6f) / HuC/D) + PH3/TUNEL proliferation-apoptosis',
    stage: '2–5 dpf',
    readout: 'Head/brain area ratio, neural progenitor count, apoptotic foci',
    plateReadable: true,
    throughput: '96-well confocal/brightfield',
    protocol: 'Standard larval CNS morphometry & cleaved-caspase-3/TUNEL assay',
  },
  {
    id: 'renal',
    domain: 'Renal / Ciliopathy',
    match: /renal|kidney|nephro|polycyst|proteinuria|glom|ciliop|hydroneph/i,
    assay: 'Pronephric cyst scoring + 10–70 kDa dextran clearance assay',
    stage: '2–4 dpf',
    readout: 'Pronephric dilation index, pericardial edema, glomerular filtration retention',
    plateReadable: false,
    throughput: 'Low–Med (microinjection required)',
    protocol: 'Drummond zebrafish pronephros cyst & dextran clearance assay',
  },
  {
    id: 'pigmentation',
    domain: 'Pigmentation / Neural Crest',
    match: /pigment|albin|melan|vitiligo|piebald|waardenburg|neural crest/i,
    assay: 'Melanophore count, patterning & melanin absorbance quantification',
    stage: '2–5 dpf',
    readout: 'Dorsal/lateral melanophore number & optical density',
    plateReadable: true,
    throughput: '96-well brightfield',
    protocol: 'Standard larval zebrafish pigmentation imaging screen',
  },
  {
    id: 'hematologic',
    domain: 'Hematologic / Vascular',
    match: /anemi|thrombocyt|neutropen|leukop|bleed|coagul|hemoph|erythro|heme|vascul|angiogen/i,
    assay: 'o-dianisidine hemoglobin stain / Tg(gata1:dsRed) flow + Tg(fli1a:EGFP) vasculature',
    stage: '2–4 dpf',
    readout: 'Erythrocyte hemoglobin density, ISV sprouting, blood-flow velocity',
    plateReadable: true,
    throughput: '96-well fluorescence',
    protocol: 'Standard o-dianisidine & Tg(fli1a:EGFP) vascular patterning assay',
  },
  {
    id: 'metabolic',
    domain: 'Metabolic / Hepatic / GI',
    match: /hepat|liver|cholesta|steatos|metabol|lipid|glucose|glycog|diabet|mitochond|lactat/i,
    assay: 'Oil Red O / Nile Red lipid stain + Seahorse OCR / liver-size morphometry (Tg(fabp10a:dsRed))',
    stage: '4–6 dpf',
    readout: 'Hepatic steatosis score, yolk-consumption rate, oxygen consumption rate (OCR)',
    plateReadable: true,
    throughput: '96-well (imaging / Seahorse XF)',
    protocol: 'Standard larval Oil Red O / Nile Red hepatic steatosis assay',
  },
];

export function mapHpoToConcreteAssays(hpoRaw = '', data = null) {
  const hayParts = [String(hpoRaw || '')];
  if (data?.human?.hpo?.items?.length) {
    hayParts.push(data.human.hpo.items.slice(0, 30).map((x) => x.name || x.term || '').join(' '));
  }
  if (data?.human?.diseases?.items?.length) {
    hayParts.push(data.human.diseases.items.slice(0, 12).map((x) => `${x.name || ''} ${x.summary || ''}`).join(' '));
  }
  if (data?.human?.orphadata?.items?.length) {
    hayParts.push(data.human.orphadata.items.slice(0, 12).map((x) => x.name || '').join(' '));
  }
  if (data?.human?.gencc?.items?.length) {
    hayParts.push(data.human.gencc.items.slice(0, 12).map((x) => x.disease || '').join(' '));
  }
  if (data?.selectedZebrafish?.phenotypes?.items?.length) {
    hayParts.push(data.selectedZebrafish.phenotypes.items.slice(0, 15).map((x) => x.statement || x.phenotype || '').join(' '));
  }
  if (data?.selectedMouse?.phenotypes?.items?.length) {
    hayParts.push(data.selectedMouse.phenotypes.items.slice(0, 15).map((x) => x.statement || x.phenotype || '').join(' '));
  }
  const hay = hayParts.join(' ');
  const matched = CURATED_HPO_ASSAYS.filter((a) => a.match.test(hay));
  return matched;
}

export function computeScreenabilityScore(assays = [], hasDaniocell = false, hasOhnolog = false) {
  if (!assays.length) {
    return {
      score: hasDaniocell ? 35 : 20,
      tier: 'Low / Unknown',
      rationale: 'No plate-readable HPO assay matched yet — add patient HPO terms to evaluate 96-well small-molecule screenability.',
    };
  }
  const plateCount = assays.filter((a) => a.plateReadable).length;
  let score = 30 + Math.min(45, plateCount * 22);
  if (hasDaniocell) score += 15;
  if (!hasOhnolog) score += 10;
  else score -= 10;
  score = Math.min(100, Math.max(0, score));
  const tier = score >= 75 ? 'High (96-well ready)' : score >= 50 ? 'Moderate (scalable)' : 'Low (specialized)';
  const rationale = plateCount > 0
    ? `${plateCount}/${assays.length} mapped assay(s) are 96-well larval plate-readable (${assays.filter((a) => a.plateReadable).slice(0, 2).map((a) => a.domain).join(', ')})${hasOhnolog ? '; account for ohnolog redundancy before screening.' : '.'}`
    : 'Mapped assay(s) require manual microinjection/imaging rather than standard 96-well screening.';
  return { score, tier, rationale };
}

export function computeHumanizeVsKnockIn({ percId = 0, hasOhnolog = false, conserved = false, knockInTier = '', cdsLengthBp = 0 } = {}) {
  const id = Number(percId || 0);
  if (knockInTier === 'base_edit_clean' && conserved) {
    return { strategy: 'Direct Base-Edit Knock-In', tone: 'good', reason: 'Clean ABE/CBE window at a conserved residue — fastest, cleanest endogenous variant install.' };
  }
  if (knockInTier === 'prime_edit' && conserved) {
    return { strategy: 'Prime-Edit Knock-In (pegRNA)', tone: 'info', reason: 'Conserved residue with nearby NGG nick; prime editing installs the exact missense without DSBs.' };
  }
  if (knockInTier === 'hdr_ssodn' && conserved && id >= 55) {
    return { strategy: 'Cas9 + ssODN HDR Knock-In', tone: 'warn', reason: 'Conserved ortholog pocket with close cut site; HDR installs the exact patient allele (expect lower efficiency than BE/PE).' };
  }
  if ((id < 45 || !conserved) && cdsLengthBp > 0 && cdsLengthBp <= 4000) {
    return { strategy: 'Humanize (WT vs. Mutant mRNA / cDNA Rescue)', tone: 'warn', reason: `Low overall identity (${id}%) or non-conserved residue — knock out endogenous gene and express human WT vs. patient-mutant cDNA/mRNA (in pCS2+ SP6 or knock-in cassette).` };
  }
  if (hasOhnolog) {
    return { strategy: 'Dual-Ohnolog KO + Human/ZF Rescue', tone: 'info', reason: 'Teleost 1:2 duplication risks compensation; target both ohnologs (ideally with a shared single guide if available) and rescue with WT vs. mutant mRNA.' };
  }
  return { strategy: 'F0 KO + WT/Mutant mRNA Rescue', tone: 'info', reason: 'When direct NGG knock-in is unreachable, F0 KO plus Cas9-resistant wobble WT vs. mutant mRNA rescue is the fastest functional test.' };
}

export function computeMaternalZygoticStrategy(daniocell = null, exprCalls = []) {
  const stages = [
    ...(daniocell?.stages || []).map((s) => `${s.stage || ''} ${s.tpm ?? s.mean ?? ''}`),
    ...(Array.isArray(exprCalls) ? exprCalls.map((c) => `${c.stage || ''} ${c.level || ''}`) : []),
  ].join(' ').toLowerCase();
  const earlyRe = /zygote|1-cell|2-cell|4-cell|8-cell|cleavage|blastula|sphere|dome|0\.?5?\s*hpf|1\s*hpf|2\s*hpf|3\s*hpf|4\s*hpf/;
  const hasMaternal = earlyRe.test(stages);
  if (hasMaternal) {
    return {
      maternalRisk: 'Elevated',
      tone: 'warn',
      recommendation: 'Early zygote/cleavage/blastula signal detected — maternal mRNA/protein may mask zygotic F0/KO phenotypes during 0–24 hpf. Plan maternal-zygotic (MZ) mutants via homozygous female incross (if viable), germline replacement (if zygotic-lethal), or pair F0 KO with translation-blocking MO (with standard Eisen & Smith p53/rescue controls).',
    };
  }
  return {
    maternalRisk: 'Standard / Unknown',
    tone: 'neutral',
    recommendation: 'No prominent maternal-stage signal flagged in loaded expression summaries. Standard zygotic F0 KO + rescue is appropriate unless early phenotypes appear unexpectedly mild.',
  };
}

// ─── BUDDY-Inspired Upgrades: 3-Species AlphaFold Superposition & VUS Triage Badges ───

function parseCaCoords(pdbText) {
  const map = new Map();
  const lines = String(pdbText || '').split(/\r?\n/);
  for (const l of lines) {
    if (!l.startsWith('ATOM  ')) continue;
    const atomName = l.slice(12, 16).trim();
    if (atomName !== 'CA') continue;
    const resi = Number(l.slice(22, 26).trim());
    if (!Number.isFinite(resi) || map.has(resi)) continue;
    const x = Number(l.slice(30, 38).trim());
    const y = Number(l.slice(38, 46).trim());
    const z = Number(l.slice(46, 54).trim());
    const b = Number(l.slice(60, 66).trim()) || 0;
    if (Number.isFinite(x) && Number.isFinite(y) && Number.isFinite(z)) {
      map.set(resi, [x, y, z, b]);
    }
  }
  return map;
}

function jacobi4x4(mat) {
  // Copy symmetric 4x4 matrix A and initialize V = I
  const A = mat.map((r) => r.slice());
  const V = [
    [1, 0, 0, 0],
    [0, 1, 0, 0],
    [0, 0, 1, 0],
    [0, 0, 0, 1],
  ];
  for (let iter = 0; iter < 50; iter++) {
    let p = 0; let q = 1; let maxOff = 0;
    for (let i = 0; i < 4; i++) {
      for (let j = i + 1; j < 4; j++) {
        const av = Math.abs(A[i][j]);
        if (av > maxOff) { maxOff = av; p = i; q = j; }
      }
    }
    if (maxOff < 1e-12) break;
    const app = A[p][p]; const aqq = A[q][q]; const apq = A[p][q];
    const phi = 0.5 * Math.atan2(2 * apq, aqq - app);
    const c = Math.cos(phi); const s = Math.sin(phi);
    for (let i = 0; i < 4; i++) {
      if (i !== p && i !== q) {
        const aip = A[i][p]; const aiq = A[i][q];
        A[i][p] = A[p][i] = c * aip - s * aiq;
        A[i][q] = A[q][i] = s * aip + c * aiq;
      }
    }
    A[p][p] = c * c * app - 2 * s * c * apq + s * s * aqq;
    A[q][q] = s * s * app + 2 * s * c * apq + c * c * aqq;
    A[p][q] = A[q][p] = 0;
    for (let i = 0; i < 4; i++) {
      const vip = V[i][p]; const viq = V[i][q];
      V[i][p] = c * vip - s * viq;
      V[i][q] = s * vip + c * viq;
    }
  }
  let best = 0;
  for (let i = 1; i < 4; i++) if (A[i][i] > A[best][best]) best = i;
  return [V[0][best], V[1][best], V[2][best], V[3][best]];
}

function quatToRot(q) {
  const [w, x, y, z] = q;
  return [
    [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
    [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
    [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)],
  ];
}

/**
 * Superpose target AlphaFold PDB onto human AlphaFold PDB using exact Horn quaternion
 * alignment over paired homologous Cα atoms from pairwise alignment (preferring pLDDT >= 70).
 */
export function superposePdbOntoHuman(humanPdb, targetPdb, alignHuman, alignTarget) {
  if (!humanPdb || !targetPdb || !alignHuman || !alignTarget) return null;
  const hCa = parseCaCoords(humanPdb);
  const tCa = parseCaCoords(targetPdb);
  const len = Math.min(alignHuman.length, alignTarget.length);
  const pairsHigh = [];
  const pairsAll = [];
  let hPos = 0; let tPos = 0;
  for (let i = 0; i < len; i++) {
    const hc = alignHuman[i]; const tc = alignTarget[i];
    if (hc !== '-') hPos++;
    if (tc !== '-') tPos++;
    if (hc !== '-' && tc !== '-') {
      const hp = hCa.get(hPos); const tp = tCa.get(tPos);
      if (hp && tp) {
        pairsAll.push([hp, tp]);
        if (hp[3] >= 70 && tp[3] >= 70) pairsHigh.push([hp, tp]);
      }
    }
  }
  const pairs = pairsHigh.length >= 25 ? pairsHigh : pairsAll;
  if (pairs.length < 6) return null;

  const n = pairs.length;
  const cH = [0, 0, 0]; const cT = [0, 0, 0];
  for (const [hp, tp] of pairs) {
    cH[0] += hp[0]; cH[1] += hp[1]; cH[2] += hp[2];
    cT[0] += tp[0]; cT[1] += tp[1]; cT[2] += tp[2];
  }
  cH[0] /= n; cH[1] /= n; cH[2] /= n;
  cT[0] /= n; cT[1] /= n; cT[2] /= n;

  // Cross-covariance S = sum(t' * h'^T)
  let sxx = 0, sxy = 0, sxz = 0, syx = 0, syy = 0, syz = 0, szx = 0, szy = 0, szz = 0;
  for (const [hp, tp] of pairs) {
    const tx = tp[0] - cT[0], ty = tp[1] - cT[1], tz = tp[2] - cT[2];
    const hx = hp[0] - cH[0], hy = hp[1] - cH[1], hz = hp[2] - cH[2];
    sxx += tx * hx; sxy += tx * hy; sxz += tx * hz;
    syx += ty * hx; syy += ty * hy; syz += ty * hz;
    szx += tz * hx; szy += tz * hy; szz += tz * hz;
  }
  const N = [
    [sxx + syy + szz, syz - szy, szx - sxz, sxy - syx],
    [syz - szy, sxx - syy - szz, sxy + syx, szx + sxz],
    [szx - sxz, sxy + syx, -sxx + syy - szz, syz + szy],
    [sxy - syx, szx + sxz, syz + szy, -sxx - syy + szz],
  ];
  const R = quatToRot(jacobi4x4(N));
  const rot = (x, y, z) => {
    const dx = x - cT[0], dy = y - cT[1], dz = z - cT[2];
    return [
      R[0][0] * dx + R[0][1] * dy + R[0][2] * dz + cH[0],
      R[1][0] * dx + R[1][1] * dy + R[1][2] * dz + cH[1],
      R[2][0] * dx + R[2][1] * dy + R[2][2] * dz + cH[2],
    ];
  };

  let sumSq = 0;
  for (const [hp, tp] of pairs) {
    const [rx, ry, rz] = rot(tp[0], tp[1], tp[2]);
    sumSq += (rx - hp[0]) ** 2 + (ry - hp[1]) ** 2 + (rz - hp[2]) ** 2;
  }
  const rmsd = Math.round(Math.sqrt(sumSq / n) * 100) / 100;

  // Rewrite ATOM/HETATM coordinates into human frame
  const fmt = (v) => v.toFixed(3).padStart(8, ' ');
  const rotatedLines = String(targetPdb).split(/\r?\n/).map((l) => {
    if (!(l.startsWith('ATOM  ') || l.startsWith('HETATM'))) return l;
    const x = Number(l.slice(30, 38));
    const y = Number(l.slice(38, 46));
    const z = Number(l.slice(46, 54));
    if (!Number.isFinite(x) || !Number.isFinite(y) || !Number.isFinite(z)) return l;
    const [rx, ry, rz] = rot(x, y, z);
    return l.slice(0, 30) + fmt(rx) + fmt(ry) + fmt(rz) + l.slice(54);
  });
  return {
    rotatedPdb: rotatedLines.join('\n'),
    rmsd,
    alignedPairs: n,
  };
}

/**
 * BUDDY-inspired ClinVar VUS triage badge classifier: flags Conflicting classifications,
 * high-submission/review-star variants, and ClinVar ↔ AlphaMissense discordance.
 */
export function classifyClinvarTriage(v, queriedPos = null, alphaMissenseScore = null) {
  const sig = String(v?.significance || '').toLowerCase();
  const isConflicting = /conflict/.test(sig);
  const isVus = /uncertain/.test(sig) || isConflicting;
  const subCount = Number(v?.submissions ?? v?.submitterCount ?? 0);
  const reviewStr = String(v?.reviewStatus || '').toLowerCase();
  const isHighSub = subCount >= 3 || /multiple submitters|expert panel|practice guideline/.test(reviewStr);

  let isDiscordant = false;
  let discordNote = '';
  if (queriedPos && v?.position === queriedPos && alphaMissenseScore != null) {
    const am = Number(alphaMissenseScore);
    if ((isVus || /benign/.test(sig)) && am >= 0.564) {
      isDiscordant = true;
      discordNote = `ClinVar "${v.significance}" vs AlphaMissense ${am.toFixed(2)} (Pathogenic)`;
    } else if (/pathogenic/.test(sig) && am < 0.34) {
      isDiscordant = true;
      discordNote = `ClinVar "${v.significance}" vs AlphaMissense ${am.toFixed(2)} (Benign)`;
    }
  }
  return { isConflicting, isVus, isHighSub, isDiscordant, discordNote };
}

// ─── Feature Batch: Zero-Key AI Prompt, RFLP Genotyping, Multi-Variant Matrix, 3D Divergence ───

export const RFLP_ENZYMES = [
  { name: 'EcoRI',   site: 'GAATTC', type: '6-cutter' },
  { name: 'HindIII', site: 'AAGCTT', type: '6-cutter' },
  { name: 'BamHI',   site: 'GGATCC', type: '6-cutter' },
  { name: 'XhoI',    site: 'CTCGAG', type: '6-cutter' },
  { name: 'XbaI',    site: 'TCTAGA', type: '6-cutter' },
  { name: 'PstI',    site: 'CTGCAG', type: '6-cutter' },
  { name: 'NcoI',    site: 'CCATGG', type: '6-cutter' },
  { name: 'NheI',    site: 'GCTAGC', type: '6-cutter' },
  { name: 'KpnI',    site: 'GGTACC', type: '6-cutter' },
  { name: 'SalI',    site: 'GTCGAC', type: '6-cutter' },
  { name: 'SacI',    site: 'GAGCTC', type: '6-cutter' },
  { name: 'BstUI',   site: 'CGCG',   type: '4-cutter' },
  { name: 'HaeIII',  site: 'GGCC',   type: '4-cutter' },
  { name: 'MspI',    site: 'CCGG',   type: '4-cutter' },
  { name: 'TaqI',    site: 'TCGA',   type: '4-cutter' },
  { name: 'AluI',    site: 'AGCT',   type: '4-cutter' },
];

/**
 * Detect cheap restriction-enzyme sites created (+ GAIN) or destroyed (− LOSS)
 * when installing a knock-in variant (+ optional silent PAM-kill) in a WT genomic window.
 */
export function findRflpSiteChanges(wtSeqRaw, mutSeqRaw) {
  const wt = String(wtSeqRaw || '').toUpperCase().replace(/[^ACGT]/g, '');
  const mut = String(mutSeqRaw || '').toUpperCase().replace(/[^ACGT]/g, '');
  if (wt.length < 20 || mut.length < 20) return [];
  const count = (seq, pat) => {
    let c = 0; let idx = 0;
    while ((idx = seq.indexOf(pat, idx)) !== -1) { c++; idx += 1; }
    return c;
  };
  const changes = [];
  for (const enz of RFLP_ENZYMES) {
    const wc = count(wt, enz.site);
    const mc = count(mut, enz.site);
    if (wc !== mc) {
      changes.push({
        name: enz.name,
        site: enz.site,
        type: enz.type,
        action: mc > wc ? 'GAIN' : 'LOSS',
        wtCount: wc,
        mutCount: mc,
        note: mc > wc
          ? `Creates ${enz.name} (${enz.site}) in KI allele — digest cuts mutant band`
          : `Destroys ${enz.name} (${enz.site}) in KI allele — WT band digested, KI uncut`,
      });
    }
  }
  // Prefer 6-cutters & clean 0↔1 transitions first
  changes.sort((a, b) => {
    const aClean = (a.wtCount === 0 || a.mutCount === 0) ? 0 : 1;
    const bClean = (b.wtCount === 0 || b.mutCount === 0) ? 0 : 1;
    if (aClean !== bClean) return aClean - bClean;
    return (b.site.length - a.site.length);
  });
  return changes;
}

/**
 * Compute per-residue Euclidean Cα distance (Å) from Human residues to superposed
 * Zebrafish and/or Mouse AlphaFold structures (after Horn quaternion superposition).
 */
export function computePerResidueDivergence(humanPdb, alignHuman, zfRotatedPdb, zfAlignTarget, mmRotatedPdb, mmAlignTarget) {
  const hCa = parseCaCoords(humanPdb);
  const zCa = zfRotatedPdb ? parseCaCoords(zfRotatedPdb) : null;
  const mCa = mmRotatedPdb ? parseCaCoords(mmRotatedPdb) : null;
  const dist = (a, b) => Math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2);

  const mapAlignDist = (alH, alT, tCa) => {
    const out = new Map();
    if (!alH || !alT || !tCa) return out;
    let hPos = 0; let tPos = 0;
    const len = Math.min(alH.length, alT.length);
    for (let i = 0; i < len; i++) {
      if (alH[i] !== '-') hPos++;
      if (alT[i] !== '-') tPos++;
      if (alH[i] !== '-' && alT[i] !== '-') {
        const hp = hCa.get(hPos); const tp = tCa.get(tPos);
        if (hp && tp) out.set(hPos, dist(hp, tp));
      }
    }
    return out;
  };

  const dZf = mapAlignDist(alignHuman, zfAlignTarget, zCa);
  const dMm = mapAlignDist(alignHuman, mmAlignTarget, mCa);
  const perResi = {};
  for (const hPos of hCa.keys()) {
    const zVal = dZf.get(hPos);
    const mVal = dMm.get(hPos);
    if (zVal != null && mVal != null) perResi[hPos] = (zVal + mVal) / 2;
    else if (zVal != null) perResi[hPos] = zVal;
    else if (mVal != null) perResi[hPos] = mVal;
  }
  return perResi;
}

/**
 * Build a side-by-side comparison matrix for 2–8 variants in the same gene.
 */
export function buildMultiVariantMatrix(rawList, data) {
  const tokens = String(rawList || '')
    .split(/[\s,;]+/)
    .map((t) => t.trim())
    .filter(Boolean)
    .slice(0, 8);
  const z = data?.selectedZebrafish;
  const m = data?.selectedMouse;
  const cvItems = data?.human?.clinvar?.items || [];

  return tokens.map((tok) => {
    const pv = parseProteinVariant(tok);
    if (!pv || !pv.pos) return { raw: tok, valid: false, label: tok };
    const zAln = z?.alignment ? analyzeAlignmentAt(z.alignment.alignHuman, z.alignment.alignTarget, pv.pos, pv.ref || '', 10, 'zebrafish') : null;
    const mAln = m?.alignment ? analyzeAlignmentAt(m.alignment.alignHuman, m.alignment.alignTarget, pv.pos, pv.ref || '', 10, 'mouse') : null;
    const cvHit = cvItems.find((c) => c.position === pv.pos && (!pv.alt || (c.proteinChange || '').toUpperCase().includes(pv.alt.toUpperCase())))
      || cvItems.find((c) => c.position === pv.pos)
      || null;
    const domain = (data?.human?.pfamDomains || []).find((d) => pv.pos >= d.start && pv.pos <= d.end);
    return {
      raw: tok,
      valid: true,
      label: pv.label || tok,
      pos: pv.pos,
      ref: pv.ref,
      alt: pv.alt,
      domain: domain?.name || '—',
      zfVerdict: zAln?.verdict || 'unmapped',
      zfAa: zAln?.hit?.fRes || '—',
      zfPos: zAln?.hit?.fPos || null,
      zfFlank: zAln?.flankPct ?? null,
      mmVerdict: mAln?.verdict || 'unmapped',
      mmAa: mAln?.hit?.fRes || '—',
      mmPos: mAln?.hit?.fPos || null,
      mmFlank: mAln?.flankPct ?? null,
      clinvarSig: cvHit?.significance || '—',
      clinvarAcc: cvHit?.accession || '',
    };
  });
}

/**
 * Zero-key structured AI experimental-design prompt builder (BUDDY-inspired).
 * Packages live TailFinBase results into a ready-to-paste prompt for any LLM.
 */
export function buildStructuredAiPrompt({ data, parsedVariant = null, f0Guides = null, knockIn = null, pcs2 = null, mavedb = null, assays = [], classroomSafe = false } = {}) {
  const h = data?.human || {};
  const z = data?.selectedZebrafish;
  const m = data?.selectedMouse;
  const pv = parsedVariant;
  const zAln = (pv?.pos && z?.alignment) ? analyzeAlignmentAt(z.alignment.alignHuman, z.alignment.alignTarget, pv.pos, pv.ref || '', 10, 'zebrafish') : null;
  const mAln = (pv?.pos && m?.alignment) ? analyzeAlignmentAt(m.alignment.alignHuman, m.alignment.alignTarget, pv.pos, pv.ref || '', 10, 'mouse') : null;
  const og = h.orthologyGroup;
  const ratio = og?.cnt ? `${og.cnt[0]}:${og.cnt[1]}:${og.cnt[2]}` : (data?.hasOhnologDuplication ? '1:1:2 (ohnolog)' : '1:1:1');

  const lines = [
    `You are an expert clinical geneticist and vertebrate disease-modeling biologist.`,
    `Design a rigorous, step-by-step functional validation plan using the TailFinBase data below.`,
    classroomSafe ? `CONSTRAINT — CLASSROOM / LAB-SAFE MODE: Avoid hazardous neurotoxins, volatile solvents, or high-biosafety reagents; prefer non-invasive larval imaging, morphology, pigmentation, heartbeat, or standard safe behavioral assays.` : `CONSTRAINT — FULL RESEARCH LAB MODE: Optimize for definitive mechanistic proof (pathogenic vs. benign, LoF vs. GoF/DN).`,
    ``,
    `## Gene & Orthology`,
    `- Human gene: ${h.symbol || 'UNKNOWN'} (${h.name || ''}) · gnomAD pLI: ${h.gnomad?.pLI ?? 'NA'}, LOEUF: ${h.gnomad?.oe_lof_upper ?? 'NA'}`,
    `- 3-species group ratio (H:M:Z): ${ratio}`,
    `- Zebrafish ortholog: ${z?.symbol || 'None'} (${z?.orthology?.percId ?? 'NA'}% ID; ${z?.alleles?.total ?? 0} ZFIN alleles, ${z?.phenotypes?.total ?? 0} phenos)`,
    `- Mouse ortholog: ${m?.symbol || 'None'} (${m?.orthology?.percId ?? 'NA'}% ID; ${m?.alleles?.total ?? 0} MGI alleles, IMPC: ${m?.impc?.pipelineState || 'not in pipeline'})`,
    pv ? `- Queried variant: ${pv.label || pv.raw}` : `- Queried variant: (gene-level analysis)`,
    zAln ? `- Aligned zebrafish residue: ${zAln.hit?.fRes || '?'}${zAln.hit?.fPos || '?'} (${zAln.verdict}, ±10 aa motif ${zAln.flankPct}%)` : '',
    mAln ? `- Aligned mouse residue: ${mAln.hit?.fRes || '?'}${mAln.hit?.fPos || '?'} (${mAln.verdict}, ±10 aa motif ${mAln.flankPct}%)` : '',
    ``,
    `## Existing Datasets & Prior Art`,
    `- MaveDB / DMS: ${mavedb?.total ? `${mavedb.total} experiment(s): ${(mavedb.experiments || []).slice(0, 3).map((e) => e.title).join('; ')}` : 'None found'}`,
    `- ClinVar conservation (local gene): ${h.clinvarConservation?.plpMissense?.total ? `${h.clinvarConservation.plpMissense.zfExact}/${h.clinvarConservation.plpMissense.total} (${h.clinvarConservation.plpMissense.zfPct}%) P/LP missense exact in ZF` : 'NA'}`,
    ``,
    `## Ready Reagents from TailFinBase`,
    f0Guides?.topGuides?.[0] ? `- Top F0 sgRNA (GRCz12tu): ${f0Guides.topGuides[0].spacer} (${f0Guides.topGuides[0].pam}, Lindel ${f0Guides.topGuides[0].lindelScore ?? 'NA'})` : `- Top F0 sgRNA: NA`,
    f0Guides?.top1Primers ? `- Flanking genotyping primers: Fwd ${f0Guides.top1Primers.fwd} (Tm ${f0Guides.top1Primers.fwd_tm}°C) / Rev ${f0Guides.top1Primers.rev} (Tm ${f0Guides.top1Primers.rev_tm}°C), ${f0Guides.top1Primers.amplicon_bp} bp` : '',
    knockIn?.zebrafish ? `- Zebrafish knock-in verdict: ${knockIn.zebrafish.verdict}` : '',
    pcs2 ? `- pCS2+ SP6 rescue construct: ${pcs2.selected5Prime?.name}+${pcs2.selected3Prime?.name}, ${pcs2.cdsLengthBp} bp (${pcs2.txId})` : '',
    assays.length ? `- Mapped zebrafish assays: ${assays.map((a) => `${a.domain} (${a.assay}, ${a.stage})`).join(' | ')}` : `- Mapped zebrafish assays: None auto-matched yet`,
    ``,
    `## Please Output`,
    `1. Recommended primary model (zebrafish vs. mouse vs. human iPSC/alternative) and rationale.`,
    `2. Exact experimental arms & controls (WT, uninjected, Cas9-only, F0 KO, WT vs. mutant rescue, ohnolog handling).`,
    `3. Primary quantitative readout(s), developmental timepoints, and expected direction of effect (LoF vs. GoF).`,
    `4. Key pitfalls (maternal deposition, NMD/genetic compensation, off-targets, bystander edits) and mitigation steps.`,
  ];
  return lines.filter((l) => l !== '').join('\n');
}




