#!/usr/bin/env node
/**
 * TailFinBase — Repeatable Local Bulk-Data Sharder
 * Downloads and shards high-value public genomics datasets into data/<source>/g_<letter>.json
 * so gene pages & batch triage serve in milliseconds with zero external rate limits.
 *
 * Usage:
 *   node scripts/refresh-local-data.mjs              # Build/refresh all sources
 *   node scripts/refresh-local-data.mjs gnomad gtex  # Refresh specific source(s)
 *
 * Recommended schedule: every 1–2 weeks.
 */
import fs from 'node:fs/promises';
import fss from 'node:fs';
import path from 'node:path';
import readline from 'node:readline';
import zlib from 'node:zlib';
import { execFile } from 'node:child_process';
import { promisify } from 'node:util';
import { fileURLToPath } from 'node:url';

const execFileAsync = promisify(execFile);
const __dirname = path.dirname(fileURLToPath(import.meta.url));
const ROOT = path.resolve(__dirname, '..');
const DATA_DIR = path.join(ROOT, 'data');
const TMP_DIR = path.join(ROOT, '.tmp-refresh');

const only = new Set(process.argv.slice(2).map((s) => s.toLowerCase()));
const shouldRun = (name) => !only.size || only.has(name);

const shardOf = (key) => {
  const s = String(key || '').trim().toLowerCase();
  const curie = s.match(/^(hgnc|zfin|mgi):.*([a-z0-9])$/);
  if (curie) return `${curie[1]}_${curie[2]}`;
  const c = s.charAt(0);
  return /[a-z0-9]/.test(c) ? c : '_';
};

async function ensureDir(dir) {
  await fs.mkdir(dir, { recursive: true });
}

async function writeShards(dir, byKey, meta) {
  await ensureDir(dir);
  const buckets = new Map();
  for (const [k, v] of Object.entries(byKey)) {
    const sh = shardOf(k);
    if (!buckets.has(sh)) buckets.set(sh, {});
    buckets.get(sh)[k] = v;
  }
  for (const [sh, obj] of buckets.entries()) {
    await fs.writeFile(path.join(dir, `g_${sh}.json`), JSON.stringify(obj));
  }
  const fullMeta = {
    ...meta,
    updatedAt: new Date().toISOString(),
    geneCount: Object.keys(byKey).length,
    shardCount: buckets.size,
  };
  await fs.writeFile(path.join(dir, 'meta.json'), JSON.stringify(fullMeta, null, 2));
  return fullMeta;
}

async function downloadFile(url, dest) {
  await ensureDir(path.dirname(dest));
  console.log(`  ↓ Downloading ${url}`);
  await execFileAsync('curl', ['-fsSL', '--retry', '3', '-o', dest, url]);
  const st = await fs.stat(dest);
  console.log(`    saved ${(st.size / 1024 / 1024).toFixed(1)} MB -> ${path.basename(dest)}`);
}

const numOrNull = (v) => {
  if (v === '' || v == null || v === 'NA' || v === 'NaN') return null;
  const n = Number(v);
  return Number.isFinite(n) ? Math.round(n * 10000) / 10000 : null;
};

// ─── 1. gnomAD v4.1 Gene Constraint ───
async function buildGnomad() {
  console.log('\n[1/4] Building gnomAD v4.1 constraint index…');
  const url = 'https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv';
  const raw = path.join(TMP_DIR, 'gnomad_v4.1_constraint.tsv');
  await downloadFile(url, raw);

  const rl = readline.createInterface({ input: fss.createReadStream(raw), crlfDelay: Infinity });
  let header = null;
  const idx = {};
  const byGene = {};
  const priority = {};

  for await (const line of rl) {
    if (!header) {
      header = line.split('\t');
      header.forEach((h, i) => { idx[h] = i; });
      continue;
    }
    const cols = line.split('\t');
    const sym = (cols[idx.gene] || '').trim();
    if (!sym) continue;
    const geneId = (cols[idx.gene_id] || '').trim();
    const isMane = cols[idx.mane_select] === 'true';
    const isCanon = cols[idx.canonical] === 'true';
    const rank = isMane ? 3 : isCanon ? 2 : 1;
    const key = sym.toLowerCase();
    if (priority[key] && priority[key] >= rank) continue;
    priority[key] = rank;

    const pLI = numOrNull(cols[idx['lof.pLI']]);
    const oeLof = numOrNull(cols[idx['lof.oe']]);
    const oeLofUpper = numOrNull(cols[idx['lof.oe_ci.upper']]);
    const oeMis = numOrNull(cols[idx['mis.oe']]);
    const misZ = numOrNull(cols[idx['mis.z_score']]);
    if (pLI === null && oeLofUpper === null && misZ === null) continue;

    byGene[key] = {
      symbol: sym,
      geneId,
      pLI,
      oe_lof: oeLof,
      oe_lof_lower: numOrNull(cols[idx['lof.oe_ci.lower']]),
      oe_lof_upper: oeLofUpper,
      oe_mis: oeMis,
      oe_mis_lower: numOrNull(cols[idx['mis.oe_ci.lower']]),
      oe_mis_upper: numOrNull(cols[idx['mis.oe_ci.upper']]),
      lof_z: numOrNull(cols[idx['lof.z_score']]),
      mis_z: misZ,
      exp_lof: numOrNull(cols[idx['lof.exp']]),
      obs_lof: numOrNull(cols[idx['lof.obs']]),
      exp_mis: numOrNull(cols[idx['mis.exp']]),
      obs_mis: numOrNull(cols[idx['mis.obs']]),
    };
  }
  const meta = await writeShards(path.join(DATA_DIR, 'gnomad'), byGene, {
    source: 'gnomAD v4.1 Constraint',
    url: 'https://gnomad.broadinstitute.org/',
    version: '4.1',
  });
  console.log(`  ✓ gnomAD: ${meta.geneCount} genes across ${meta.shardCount} shards`);
  return meta;
}

// ─── 2. GTEx v8 Median TPM ───
async function buildGtex() {
  console.log('\n[2/4] Building GTEx v8 median TPM index…');
  const url = 'https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz';
  const raw = path.join(TMP_DIR, 'gtex_v8_median_tpm.gct.gz');
  await downloadFile(url, raw);

  const stream = fss.createReadStream(raw).pipe(zlib.createGunzip());
  const rl = readline.createInterface({ input: stream, crlfDelay: Infinity });
  let lineNo = 0;
  let tissues = [];
  const byGene = {};

  for await (const line of rl) {
    lineNo++;
    if (lineNo <= 2) continue; // GCT header lines (#1.2 and dims)
    const cols = line.split('\t');
    if (lineNo === 3) {
      tissues = cols.slice(2).map((t) => t.trim());
      continue;
    }
    const gencodeId = (cols[0] || '').trim();
    const sym = (cols[1] || '').trim();
    if (!sym && !gencodeId) continue;
    const rows = [];
    for (let i = 0; i < tissues.length; i++) {
      const val = Number(cols[i + 2]);
      if (Number.isFinite(val) && val > 0) {
        rows.push([tissues[i], Math.round(val * 100) / 100]);
      }
    }
    if (!rows.length) continue;
    rows.sort((a, b) => b[1] - a[1]);
    const entry = {
      g: gencodeId,
      n: rows.length,
      t: rows.slice(0, 25),
    };
    const key = sym.toLowerCase();
    // Prefer higher peak expression if duplicate gene symbol exists
    if (!byGene[key] || entry.t[0][1] > (byGene[key].t?.[0]?.[1] ?? -1)) {
      byGene[key] = entry;
    }
  }
  const meta = await writeShards(path.join(DATA_DIR, 'gtex'), byGene, {
    source: 'GTEx v8 Median TPM',
    url: 'https://gtexportal.org/',
    version: 'v8',
  });
  console.log(`  ✓ GTEx: ${meta.geneCount} genes across ${meta.shardCount} shards`);
  return meta;
}

// ─── 3. Human Protein Atlas (consensus TSV) ───
async function buildHpa() {
  console.log('\n[3/4] Building Human Protein Atlas index…');
  const url = 'https://www.proteinatlas.org/download/proteinatlas.tsv.zip';
  const rawZip = path.join(TMP_DIR, 'proteinatlas.tsv.zip');
  const rawTsv = path.join(TMP_DIR, 'proteinatlas.tsv');
  await downloadFile(url, rawZip);
  await execFileAsync('python3', ['-c', `
import zipfile
with zipfile.ZipFile(${JSON.stringify(rawZip)}) as z:
    name = z.namelist()[0]
    with z.open(name) as src, open(${JSON.stringify(rawTsv)}, 'wb') as dst:
        dst.write(src.read())
`]);

  const rl = readline.createInterface({ input: fss.createReadStream(rawTsv), crlfDelay: Infinity });
  let header = null;
  const idx = {};
  const byGene = {};
  const splitList = (s, max = 6) => String(s || '').split(/,\s*/).map((x) => x.trim()).filter(Boolean).slice(0, max);

  for await (const line of rl) {
    if (!header) {
      header = line.split('\t').map((h) => h.replace(/^"|"$/g, '').trim());
      header.forEach((h, i) => { idx[h] = i; });
      continue;
    }
    const cols = line.split('\t');
    const sym = (cols[idx['Gene']] || '').trim();
    const ensg = (cols[idx['Ensembl']] || '').trim();
    if (!ensg && !sym) continue;
    const entry = {
      ensemblId: ensg,
      symbol: sym,
      description: (cols[idx['Gene description']] || '').trim(),
      rnaSpecificity: (cols[idx['RNA tissue specificity']] || '').trim(),
      rnaDistribution: (cols[idx['RNA tissue distribution']] || '').trim(),
      subcellularLocation: splitList(cols[idx['Subcellular location']], 8),
      proteinClass: splitList(cols[idx['Protein class']], 8),
      biologicalProcess: splitList(cols[idx['Biological process']], 6),
      diseaseInvolvement: splitList(cols[idx['Disease involvement']], 6),
    };
    if (sym) byGene[sym.toLowerCase()] = entry;
  }
  const meta = await writeShards(path.join(DATA_DIR, 'hpa'), byGene, {
    source: 'Human Protein Atlas',
    url: 'https://www.proteinatlas.org/',
    version: 'current TSV',
  });
  console.log(`  ✓ HPA: ${meta.geneCount} genes across ${meta.shardCount} shards`);
  return meta;
}

// ─── 4. Orphanet Gene–Disorder Associations (en_product6.xml) ───
async function buildOrphanet() {
  console.log('\n[4/4] Building Orphanet gene–disorder index…');
  const url = 'https://www.orphadata.com/data/xml/en_product6.xml';
  const rawXml = path.join(TMP_DIR, 'en_product6.xml');
  await downloadFile(url, rawXml);

  const outJson = path.join(TMP_DIR, 'orphanet_parsed.json');
  await execFileAsync('python3', ['-c', `
import xml.etree.ElementTree as ET, json
tree = ET.parse(${JSON.stringify(rawXml)})
root = tree.getroot()
by_gene = {}
for dis in root.findall('.//Disorder'):
    code = (dis.findtext('OrphaCode') or '').strip()
    name = (dis.findtext('Name') or '').strip()
    if not code or not name:
        continue
    for assoc in dis.findall('.//DisorderGeneAssociation'):
        sym = (assoc.findtext('.//Gene/Smb') or assoc.findtext('.//Gene/Symbol') or '').strip()
        if not sym:
            continue
        atype = (assoc.findtext('./Type/Name') or assoc.findtext('.//DisorderGeneAssociationType/Name') or '').strip()
        status = (assoc.findtext('./Status/Name') or assoc.findtext('.//DisorderGeneAssociationStatus/Name') or '').strip()
        key = sym.lower()
        lst = by_gene.setdefault(key, [])
        if not any(x['orphaCode'] == code for x in lst):
            lst.append({
                'orphaCode': code,
                'name': name,
                'associationType': atype,
                'status': status,
                'url': f'https://www.orpha.net/en/disease/detail/{code}',
            })
with open(${JSON.stringify(outJson)}, 'w') as f:
    json.dump(by_gene, f)
`]);

  const byGene = JSON.parse(await fs.readFile(outJson, 'utf-8'));
  const meta = await writeShards(path.join(DATA_DIR, 'orphanet'), byGene, {
    source: 'Orphanet / Orphadata (en_product6.xml)',
    url: 'https://www.orphadata.com/',
    version: 'CC-BY-4.0',
  });
  console.log(`  ✓ Orphanet: ${meta.geneCount} genes across ${meta.shardCount} shards`);
  return meta;
}

// ─── 5. Alliance of Genome Resources Orthology (Human ↔ Zebrafish ↔ Mouse) ───
async function buildAllianceOrthology() {
  console.log('\n[5/6] Building Alliance orthology index (Human ↔ ZF ↔ MM)…');
  const url = 'https://download.alliancegenome.org/9.0.0/ORTHOLOGY-ALLIANCE/COMBINED/ORTHOLOGY-ALLIANCE_COMBINED_13.tsv.gz';
  const raw = path.join(TMP_DIR, 'alliance_orthology.tsv.gz');
  await downloadFile(url, raw);

  const stream = fss.createReadStream(raw).pipe(zlib.createGunzip());
  const rl = readline.createInterface({ input: stream, crlfDelay: Infinity });
  let header = null;
  const byCurie = {};
  const addEntry = (srcId, entry) => {
    const k = srcId.toLowerCase();
    if (!byCurie[k]) byCurie[k] = [];
    if (!byCurie[k].some((x) => x.id === entry.id)) byCurie[k].push(entry);
  };

  for await (const line of rl) {
    if (!line || line.startsWith('#')) continue;
    if (!header) { header = line.split('\t'); continue; }
    const c = line.split('\t');
    const id1 = c[0], sym1 = c[1], tax1 = c[2], sp1 = c[3];
    const id2 = c[4], sym2 = c[5], tax2 = c[6], sp2 = c[7];
    const isH1 = tax1 === 'NCBITaxon:9606';
    const isH2 = tax2 === 'NCBITaxon:9606';
    const isMod1 = tax1 === 'NCBITaxon:7955' || tax1 === 'NCBITaxon:10090';
    const isMod2 = tax2 === 'NCBITaxon:7955' || tax2 === 'NCBITaxon:10090';
    if (!((isH1 && isMod2) || (isMod1 && isH2))) continue;

    const algos = (c[8] || '').split('|').filter(Boolean);
    const matchCount = Number(c[9] || algos.length);
    const totalCount = Number(c[10] || matchCount);
    const strict = c[11] === 'Yes' && c[12] === 'Yes';
    const moderate = c[11] === 'Yes' || c[12] === 'Yes';

    if (isH1 && isMod2) {
      addEntry(id1, { id: id2, symbol: sym2, species: sp2, matchedMethods: algos, score: matchCount, totalMethods: totalCount, strictBest: strict, moderateBest: moderate });
    } else if (isMod1 && isH2) {
      addEntry(id1, { id: id2, symbol: sym2, species: sp2, matchedMethods: algos, score: matchCount, totalMethods: totalCount, strictBest: strict, moderateBest: moderate });
    }
  }
  const meta = await writeShards(path.join(DATA_DIR, 'orthology'), byCurie, {
    source: 'Alliance Orthology (v9.0.0 Combined)',
    url: 'https://www.alliancegenome.org/',
    version: '9.0.0',
  });
  console.log(`  ✓ Alliance orthology: ${meta.geneCount} genes across ${meta.shardCount} shards`);
  return meta;
}

// ─── 6. Alliance Gene Descriptions (Zebrafish & Mouse synopses) ───
async function buildAllianceDescriptions() {
  console.log('\n[6/6] Building Alliance gene descriptions (ZFIN & MGI)…');
  const sources = [
    ['https://download.alliancegenome.org/9.1.0/GENE-DESCRIPTION-TSV/ZFIN/GENE-DESCRIPTION-TSV_ZFIN_16.tsv.gz', 'desc_zfin.tsv.gz'],
    ['https://download.alliancegenome.org/9.1.0/GENE-DESCRIPTION-TSV/MGI/GENE-DESCRIPTION-TSV_MGI_16.tsv.gz', 'desc_mgi.tsv.gz'],
  ];
  const byCurie = {};
  for (const [url, fname] of sources) {
    const raw = path.join(TMP_DIR, fname);
    await downloadFile(url, raw);
    const stream = fss.createReadStream(raw).pipe(zlib.createGunzip());
    const rl = readline.createInterface({ input: stream, crlfDelay: Infinity });
    for await (const line of rl) {
      if (!line || line.startsWith('#')) continue;
      const c = line.split('\t');
      const curie = (c[0] || '').trim();
      const name = (c[1] || '').trim();
      const desc = (c[2] || '').trim();
      if (!curie || !desc || /^(?:zfin|mgi):/i.test(curie) === false) continue;
      byCurie[curie.toLowerCase()] = { curie, name, synopsis: desc };
    }
  }
  const meta = await writeShards(path.join(DATA_DIR, 'descriptions'), byCurie, {
    source: 'Alliance Gene Descriptions (ZFIN & MGI v9.1.0)',
    url: 'https://www.alliancegenome.org/',
    version: '9.1.0',
  });
  console.log(`  ✓ Alliance descriptions: ${meta.geneCount} genes across ${meta.shardCount} shards`);
  return meta;
}

async function main() {
  const t0 = Date.now();
  await ensureDir(TMP_DIR);
  const manifestPath = path.join(DATA_DIR, 'manifest.json');
  let manifest = { sources: {} };
  try {
    manifest = JSON.parse(await fs.readFile(manifestPath, 'utf-8'));
  } catch {}

  const tasks = [
    ['gnomad', buildGnomad],
    ['gtex', buildGtex],
    ['hpa', buildHpa],
    ['orphanet', buildOrphanet],
    ['orthology', buildAllianceOrthology],
    ['descriptions', buildAllianceDescriptions],
  ];

  for (const [name, fn] of tasks) {
    if (!shouldRun(name)) continue;
    try {
      manifest.sources[name] = await fn();
    } catch (err) {
      console.error(`  ✕ Failed ${name}: ${err.message}`);
    }
  }

  manifest.updatedAt = new Date().toISOString();
  manifest.recommendedRefreshDays = 14;
  await ensureDir(DATA_DIR);
  await fs.writeFile(manifestPath, JSON.stringify(manifest, null, 2));

  // Cleanup temp downloads so the Cloud Run upload stays lean
  await fs.rm(TMP_DIR, { recursive: true, force: true });
  console.log(`\nDone in ${((Date.now() - t0) / 1000).toFixed(1)}s. Manifest written to data/manifest.json`);
}

main().catch((err) => {
  console.error(err);
  process.exit(1);
});
