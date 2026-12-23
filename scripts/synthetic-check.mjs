#!/usr/bin/env node
/**
 * Scheduled synthetic health check for TailFinBase.
 * Verifies 5 known-good genes + core computed endpoints never return empty or bad-Tm payloads.
 * Usage: node scripts/synthetic-check.mjs [baseUrl]
 */

const BASE = (process.argv[2] || process.env.TAILFINBASE_URL || 'https://tailfinbase-687573446748.us-east1.run.app').replace(/\/$/, '');

const CHECKS = [
  { label: 'health', path: '/api/health', assert: (j) => j.status === 'ok' },
  { label: 'atlas', path: '/api/modelability-atlas', assert: (j) => j.totalVariantsScanned === 3629364 && j.totalGenes > 18000 },
  { label: 'f0:tp53', path: '/api/f0-guides?symbol=tp53', assert: (j) => j.f0Guides?.topGuides?.length >= 1 && j.f0Guides?.top1Primers?.primerQuality === 'ok' },
  { label: 'f0:scn1lab', path: '/api/f0-guides?symbol=scn1lab', assert: (j) => j.f0Guides?.topGuides?.length >= 1 },
  { label: 'f0:kars1', path: '/api/f0-guides?symbol=kars1', assert: (j) => j.f0Guides?.topGuides?.length >= 1 },
  { label: 'f0:fgfr3', path: '/api/f0-guides?symbol=fgfr3', assert: (j) => j.f0Guides?.topGuides?.length >= 1 },
  { label: 'f0:shha', path: '/api/f0-guides?symbol=shha', assert: (j) => j.f0Guides?.topGuides?.length >= 1 },
  { label: 'pcs2:tp53', path: '/api/pcs2-primers?symbol=tp53', assert: (j) => j.pcs2?.cdsLengthBp === 1122 },
  { label: 'pcs2:kars1', path: '/api/pcs2-primers?symbol=kars1', assert: (j) => j.pcs2?.cdsLengthBp > 500 },
  { label: 'pcs2:fgfr3', path: '/api/pcs2-primers?symbol=fgfr3', assert: (j) => j.pcs2?.cdsLengthBp > 500 },
  { label: 'pcs2:scn1lab', path: '/api/pcs2-primers?symbol=scn1lab', assert: (j) => j.pcs2?.cdsLengthBp > 1000 },
  { label: 'paralogs:TP53', path: '/api/gene-family?ensg=ENSG00000141510&symbol=TP53', assert: (j) => (j.family?.humanParalogs || []).some((p) => p.symbol === 'TP73' || p.symbol === 'TP63') },
];

let failed = 0;
for (const c of CHECKS) {
  const t0 = Date.now();
  try {
    const res = await fetch(`${BASE}${c.path}`, { signal: AbortSignal.timeout(15000) });
    if (!res.ok) throw new Error(`HTTP ${res.status}`);
    const j = await res.json();
    if (!c.assert(j)) throw new Error('assertion failed');
    console.log(`PASS  ${c.label.padEnd(15)} (${Date.now() - t0} ms)`);
  } catch (err) {
    failed++;
    console.error(`FAIL  ${c.label.padEnd(15)} (${Date.now() - t0} ms) — ${err.message}`);
  }
}

if (failed > 0) {
  console.error(`\n${failed}/${CHECKS.length} synthetic checks FAILED against ${BASE}`);
  process.exit(1);
}
console.log(`\nAll ${CHECKS.length}/${CHECKS.length} synthetic checks PASSED against ${BASE}`);
