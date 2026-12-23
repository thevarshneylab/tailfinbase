import http from 'node:http';
import fs from 'node:fs/promises';
import path from 'node:path';
import zlib from 'node:zlib';
import { promisify } from 'node:util';
import { fileURLToPath } from 'node:url';
import crypto from 'node:crypto';

const gunzipAsync = promisify(zlib.gunzip);
const __dirname = path.dirname(fileURLToPath(import.meta.url));
const PUBLIC_DIR = path.join(__dirname, 'public');
const PORT = Number(process.env.PORT || 3000);

const SECURITY_HEADERS = {
  'X-Content-Type-Options': 'nosniff',
  'Referrer-Policy': 'strict-origin-when-cross-origin',
  'X-Frame-Options': 'DENY',
};

function sendCompressed(res, status, headers, bodyBuf) {
  const buf = Buffer.isBuffer(bodyBuf) ? bodyBuf : Buffer.from(String(bodyBuf));
  const acceptGzip = String(res.req?.headers?.['accept-encoding'] || '').includes('gzip');
  const outHeaders = { ...SECURITY_HEADERS, ...headers };
  if (acceptGzip && buf.length >= 1024) {
    outHeaders['Content-Encoding'] = 'gzip';
    outHeaders['Vary'] = 'Accept-Encoding';
    zlib.gzip(buf, (err, gz) => {
      if (err) {
        delete outHeaders['Content-Encoding'];
        res.writeHead(status, outHeaders);
        return res.end(buf);
      }
      res.writeHead(status, outHeaders);
      res.end(gz);
    });
    return;
  }
  res.writeHead(status, outHeaders);
  res.end(buf);
}

// ─── In-Memory TTL Cache (15 min) ───
const CACHE_TTL_MS = 15 * 60 * 1000;
const cache = new Map();
const MAX_CACHE = 200;

function getCache(key) {
  const entry = cache.get(key);
  if (!entry) return null;
  if (Date.now() > entry.exp) {
    cache.delete(key);
    return null;
  }
  return entry.val;
}

function setCache(key, val) {
  if (cache.size >= MAX_CACHE) {
    const oldest = cache.keys().next().value;
    cache.delete(oldest);
  }
  cache.set(key, { val, exp: Date.now() + CACHE_TTL_MS });
}

// ─── Local Daniocell Single-Cell Pseudobulk Index (Lazy Sharded Reader) ───
const DANIOCELL_DIR = path.join(__dirname, 'data', 'daniocell');
let dcMetaCache = null;
const dcShardCache = new Map();

async function loadDaniocellMeta() {
  if (dcMetaCache !== null) return dcMetaCache;
  try {
    dcMetaCache = JSON.parse(await fs.readFile(path.join(DANIOCELL_DIR, 'meta.json'), 'utf-8'));
  } catch {
    dcMetaCache = false;
  }
  return dcMetaCache;
}

function dcShardName(sym) {
  const ch = (sym || '')[0]?.toLowerCase() || '';
  if (ch >= 'a' && ch <= 'z') return ch;
  if (ch >= '0' && ch <= '9') return 'num';
  return 'other';
}

async function lookupDaniocell(symbol, aliases = []) {
  const meta = await loadDaniocellMeta();
  if (!meta) return null;
  const candidates = [symbol, ...(Array.isArray(aliases) ? aliases : [])].filter(Boolean);
  for (const sym of candidates) {
    const sh = dcShardName(sym);
    let shard = dcShardCache.get(sh);
    if (shard === undefined) {
      try {
        shard = JSON.parse(await fs.readFile(path.join(DANIOCELL_DIR, `g_${sh}.json`), 'utf-8'));
      } catch {
        shard = null;
      }
      dcShardCache.set(sh, shard);
    }
    const rec = shard?.[sym.toLowerCase()];
    if (rec) {
      return {
        source: meta.source,
        url: meta.url,
        totalCells: meta.totalCells,
        matchedSymbol: rec.g,
        markers: rec.m || [],
        stages: meta.stages,
        stageMean: rec.s || [],
        stagePct: rec.sp || [],
        topTissues: (rec.ti || []).map(([idx, pct, mean]) => ({
          name: meta.tissues[idx]?.name || '',
          cells: meta.tissues[idx]?.cells || 0,
          pct,
          mean,
        })),
        topCellTypes: (rec.t || []).map(([idx, pct, mean]) => {
          const ct = meta.cellTypes[idx] || {};
          return {
            name: ct.name || '',
            tissue: ct.tissue || '',
            subset: ct.subset || '',
            zfa: ct.zfa || '',
            stage: ct.stage || '',
            cells: ct.cells || 0,
            pct,
            mean,
          };
        }),
      };
    }
  }
  return null;
}

// ─── Local GenCC Gene-Disease Validity Index (Lazy Sharded Reader) ───
const GENCC_DIR = path.join(__dirname, 'data', 'gencc');
let genccMetaCache = null;
const genccShardCache = new Map();

async function loadGenCCMeta() {
  if (genccMetaCache !== null) return genccMetaCache;
  try {
    genccMetaCache = JSON.parse(await fs.readFile(path.join(GENCC_DIR, 'meta.json'), 'utf-8'));
  } catch {
    genccMetaCache = false;
  }
  return genccMetaCache;
}

async function lookupGenCC(symbol, aliases = []) {
  const meta = await loadGenCCMeta();
  if (!meta) return null;
  const candidates = [...new Set([symbol, ...(Array.isArray(aliases) ? aliases : [])].filter(Boolean))];
  for (const sym of candidates) {
    const sh = dcShardName(sym);
    let shard = genccShardCache.get(sh);
    if (shard === undefined) {
      try {
        shard = JSON.parse(await fs.readFile(path.join(GENCC_DIR, `g_${sh}.json`), 'utf-8'));
      } catch {
        shard = null;
      }
      genccShardCache.set(sh, shard);
    }
    const recs = shard?.[sym.toLowerCase()];
    if (recs?.length) {
      return {
        source: meta.source,
        url: meta.url,
        matchedSymbol: sym,
        total: recs.length,
        items: recs.map((r) => ({
          hgnc: r.h,
          diseaseId: r.d,
          originalId: r.o,
          diseaseTitle: r.t,
          classification: r.c,
          moi: r.m,
          submitter: r.b,
          date: r.dt,
          reportUrl: r.u,
        })),
      };
    }
  }
  return null;
}

// ─── Generic Local-First Shard Lookup (gnomad, gtex, hpa, orphanet) ───
const localShardCaches = new Map();
async function lookupLocalShard(dataset, symbol, aliases = []) {
  const candidates = [...new Set([symbol, ...(Array.isArray(aliases) ? aliases : [])].filter(Boolean))];
  if (!candidates.length) return null;
  if (!localShardCaches.has(dataset)) localShardCaches.set(dataset, new Map());
  const dCache = localShardCaches.get(dataset);

  for (const sym of candidates) {
    const low = String(sym).trim().toLowerCase();
    const curie = low.match(/^(hgnc|zfin|mgi):.*([a-z0-9])$/);
    const sh = curie ? `${curie[1]}_${curie[2]}` : (/[a-z0-9]/.test(low.charAt(0)) ? low.charAt(0) : '_');
    let shard = dCache.get(sh);
    if (shard === undefined) {
      const base = path.join(__dirname, 'data', dataset, `g_${sh}.json`);
      try {
        shard = JSON.parse(await fs.readFile(base, 'utf-8'));
      } catch {
        try {
          const gz = await fs.readFile(`${base}.gz`);
          shard = JSON.parse((await gunzipAsync(gz)).toString('utf-8'));
        } catch {
          shard = null;
        }
      }
      dCache.set(sh, shard);
    }
    const rec = shard?.[low];
    if (rec) return rec;
  }
  return null;
}

// ─── Timed Fetch Helper ───
async function fetchJSON(url, options = {}, timeoutMs = 8000) {
  const t0 = performance.now();
  const res = await fetch(url, {
    ...options,
    headers: {
      Accept: 'application/json',
      'User-Agent': 'TailFinBase/1.0 (Zebrafish & Mouse Clinical Variant Explorer)',
      ...(options.headers || {}),
    },
    signal: AbortSignal.timeout(timeoutMs),
  });
  if (!res.ok) {
    throw new Error(`HTTP ${res.status} for ${url}`);
  }
  const data = await res.json();
  return { data, ms: Math.round(performance.now() - t0) };
}

// ─── NCBI E-utilities Rate Limiter (3 req/s limit without API key) ───
let ncbiChain = Promise.resolve();
let lastNcbiAt = 0;

function fetchNCBI(url, timeoutMs = 8500) {
  const run = async () => {
    const wait = Math.max(0, 380 - (Date.now() - lastNcbiAt));
    if (wait > 0) await new Promise((r) => setTimeout(r, wait));
    lastNcbiAt = Date.now();
    try {
      return await fetchJSON(url, {}, timeoutMs);
    } catch (err) {
      if (String(err.message).includes('HTTP 429')) {
        await new Promise((r) => setTimeout(r, 900));
        lastNcbiAt = Date.now();
        return await fetchJSON(url, {}, timeoutMs);
      }
      throw err;
    }
  };
  const next = ncbiChain.then(run, run);
  ncbiChain = next.catch(() => {});
  return next;
}

// ─── InterPro / Pfam Rate Limiter & Retry (prevents HTTP 429 on bursts) ───
let interproChain = Promise.resolve();
let lastInterproAt = 0;

function fetchInterPro(url, timeoutMs = 12000) {
  const run = async () => {
    for (let attempt = 0; attempt < 3; attempt++) {
      const wait = Math.max(0, 350 - (Date.now() - lastInterproAt));
      if (wait > 0) await new Promise((r) => setTimeout(r, wait));
      lastInterproAt = Date.now();
      try {
        return await fetchJSON(url, {}, timeoutMs);
      } catch (err) {
        const msg = String(err.message || '');
        const retryable = /HTTP (429|502|503|504)|aborted|timeout|fetch failed|ECONNRESET|ETIMEDOUT/i.test(msg);
        if (retryable && attempt < 2) {
          await new Promise((r) => setTimeout(r, 700 * (attempt + 1)));
          continue;
        }
        throw err;
      }
    }
  };
  const next = interproChain.then(run, run);
  interproChain = next.catch(() => {});
  return next;
}

async function tracked(sourceMap, key, meta, fn) {
  const t0 = performance.now();
  try {
    const value = await fn();
    const ms = Math.round(performance.now() - t0);
    const hasData =
      value !== null &&
      value !== undefined &&
      (Array.isArray(value) ? value.length > 0 : typeof value === 'object' ? Object.keys(value).length > 0 : true);
    sourceMap[key] = { ...meta, status: hasData ? 'ok' : 'empty', ms };
    return value;
  } catch (err) {
    const ms = Math.round(performance.now() - t0);
    sourceMap[key] = { ...meta, status: 'error', ms, error: err.message };
    return null;
  }
}

// ─── Pairwise Amino Acid Alignment Fallback (Banded Needleman-Wunsch) ───
const BLOSUM_GROUPS = {
  G: 'a', A: 'a', V: 'h', L: 'h', I: 'h', M: 'h',
  F: 'r', Y: 'r', W: 'r',
  S: 'p', T: 'p', C: 'p', P: 'p', N: 'p', Q: 'p',
  D: 'n', E: 'n',
  K: 'k', R: 'k', H: 'k',
};

function aaScore(a, b) {
  if (a === b) return 4;
  if (BLOSUM_GROUPS[a] && BLOSUM_GROUPS[a] === BLOSUM_GROUPS[b]) return 1;
  return -2;
}

function bandedAlign(seqA, seqB) {
  if (!seqA || !seqB) return null;
  const n = seqA.length;
  const m = seqB.length;
  // Cap very large titin-like sequences (> 4500 aa) to keep memory/time bounded
  if (n > 4500 || m > 4500) {
    const len = Math.min(n, m);
    let matches = 0;
    for (let i = 0; i < len; i++) if (seqA[i] === seqB[i]) matches++;
    return { alignA: seqA, alignB: seqB, percId: (matches / Math.max(n, m)) * 100 };
  }
  const gap = -4;
  const band = Math.max(80, Math.abs(n - m) + 60);
  // Sparse banded DP using Int32Array rows indexed by offset from expected diagonal
  const width = band * 2 + 1;
  const NEG_INF = -1e9;
  const scores = new Int32Array((n + 1) * width).fill(NEG_INF);
  const trace = new Uint8Array((n + 1) * width); // 1=diag, 2=up(gapB), 3=left(gapA)

  const colStart = (i) => Math.round((i * m) / Math.max(1, n)) - band;
  const idx = (i, j) => {
    const off = j - colStart(i);
    if (off < 0 || off >= width) return -1;
    return i * width + off;
  };

  const z0 = idx(0, 0);
  if (z0 >= 0) scores[z0] = 0;

  for (let i = 0; i <= n; i++) {
    const cs = Math.max(0, colStart(i));
    const ce = Math.min(m, colStart(i) + width - 1);
    for (let j = cs; j <= ce; j++) {
      if (i === 0 && j === 0) continue;
      const cur = idx(i, j);
      if (cur < 0) continue;
      let best = NEG_INF;
      let dir = 0;
      if (i > 0 && j > 0) {
        const d = idx(i - 1, j - 1);
        if (d >= 0 && scores[d] > NEG_INF / 2) {
          const val = scores[d] + aaScore(seqA[i - 1], seqB[j - 1]);
          if (val > best) { best = val; dir = 1; }
        }
      }
      if (i > 0) {
        const u = idx(i - 1, j);
        if (u >= 0 && scores[u] > NEG_INF / 2) {
          const val = scores[u] + gap;
          if (val > best) { best = val; dir = 2; }
        }
      }
      if (j > 0) {
        const l = idx(i, j - 1);
        if (l >= 0 && scores[l] > NEG_INF / 2) {
          const val = scores[l] + gap;
          if (val > best) { best = val; dir = 3; }
        }
      }
      scores[cur] = best;
      trace[cur] = dir;
    }
  }

  let i = n, j = m;
  const endIdx = idx(n, m);
  if (endIdx < 0 || scores[endIdx] < NEG_INF / 2) return null;

  const outA = [];
  const outB = [];
  let matches = 0;
  let alignedLen = 0;
  while (i > 0 || j > 0) {
    const cur = idx(i, j);
    const dir = cur >= 0 ? trace[cur] : 0;
    if (dir === 1 || (i > 0 && j > 0 && dir === 0)) {
      const a = seqA[i - 1], b = seqB[j - 1];
      outA.push(a);
      outB.push(b);
      if (a === b) matches++;
      alignedLen++;
      i--; j--;
    } else if (dir === 2 || (i > 0 && j === 0)) {
      outA.push(seqA[i - 1]);
      outB.push('-');
      i--;
    } else {
      outA.push('-');
      outB.push(seqB[j - 1]);
      j--;
    }
  }
  outA.reverse();
  outB.reverse();
  const alignA = outA.join('');
  const alignB = outB.join('');
  return {
    alignA,
    alignB,
    percId: n > 0 ? (matches / n) * 100 : 0,
    percIdTarget: m > 0 ? (matches / m) * 100 : 0,
    alignedLen,
  };
}

// ─── Normalize MyGene Fields ───
function firstEnsemblGene(ens) {
  if (!ens) return null;
  if (Array.isArray(ens)) return ens[0]?.gene || null;
  return ens.gene || null;
}

function firstEnsemblProteins(ens) {
  if (!ens) return [];
  const arr = Array.isArray(ens) ? ens : [ens];
  return arr.flatMap((e) => (Array.isArray(e.protein) ? e.protein : e.protein ? [e.protein] : []));
}

function normalizeGO(go) {
  if (!go) return { BP: [], MF: [], CC: [] };
  const pick = (items) => {
    const list = Array.isArray(items) ? items : items ? [items] : [];
    const seen = new Set();
    const out = [];
    for (const item of list) {
      const term = item.term || item.name;
      if (!term || seen.has(term)) continue;
      seen.add(term);
      out.push({ id: item.id || '', term, evidence: item.evidence || '' });
      if (out.length >= 24) break;
    }
    return out;
  };
  return { BP: pick(go.BP), MF: pick(go.MF), CC: pick(go.CC) };
}

function normalizeMyGene(hit) {
  if (!hit) return null;
  const posList = Array.isArray(hit.genomic_pos) ? hit.genomic_pos : hit.genomic_pos ? [hit.genomic_pos] : [];
  // Prefer canonical numbered chromosome over patch/scaffold contigs
  const pos = posList.find((p) => /^(?:\d{1,2}|X|Y|MT)$/i.test(String(p?.chr || ''))) || posList[0] || null;
  const hgncRaw = hit.HGNC;
  const hgncId = hgncRaw ? (String(hgncRaw).startsWith('HGNC:') ? String(hgncRaw) : `HGNC:${hgncRaw}`) : null;
  const zfinRaw = hit.ZFIN;
  const zfinId = zfinRaw ? (String(zfinRaw).startsWith('ZFIN:') ? String(zfinRaw) : `ZFIN:${zfinRaw}`) : null;
  const mgiRaw = hit.MGI;
  const mgiId = mgiRaw ? (String(mgiRaw).startsWith('MGI:') ? String(mgiRaw) : `MGI:${mgiRaw}`) : null;
  const ensList = Array.isArray(hit.ensembl) ? hit.ensembl : hit.ensembl ? [hit.ensembl] : [];
  const primaryEns = ensList.find((e) => /^ENS(G|DARG|MUSG)\d+$/i.test(e?.gene || '')) || ensList[0] || null;
  return {
    entrezId: hit.entrezgene ? String(hit.entrezgene) : String(hit._id || ''),
    symbol: hit.symbol || '',
    name: hit.name || '',
    taxid: hit.taxid || null,
    summary: hit.summary || '',
    aliases: Array.isArray(hit.alias) ? hit.alias.slice(0, 14) : hit.alias ? [hit.alias] : [],
    ensemblId: primaryEns?.gene || firstEnsemblGene(hit.ensembl),
    ensemblProteins: firstEnsemblProteins(hit.ensembl),
    hgncId,
    zfinId,
    mgiId,
    omim: hit.MIM ? (Array.isArray(hit.MIM) ? hit.MIM.slice(0, 5) : [hit.MIM]) : [],
    chromosome: pos?.chr || null,
    start: pos?.start || null,
    end: pos?.end || null,
    strand: pos?.strand || null,
    go: normalizeGO(hit.go),
    interpro: (Array.isArray(hit.interpro) ? hit.interpro : hit.interpro ? [hit.interpro] : []).slice(0, 16),
  };
}

// ─── MyGene Query Helpers ───
const MYGENE_FIELDS = 'symbol,name,alias,entrezgene,taxid,summary,HGNC,ZFIN,MGI,MIM,ensembl.gene,ensembl.protein,genomic_pos,go,interpro';

async function fetchMyGeneById(entrezId) {
  const { data } = await fetchJSON(`https://mygene.info/v3/gene/${encodeURIComponent(entrezId)}?fields=${MYGENE_FIELDS}`);
  return normalizeMyGene(data);
}

async function resolveInitialGene(rawQuery) {
  const q = rawQuery.trim();
  const isZfin = /^ZDB-GENE-/i.test(q) || /^ZFIN:ZDB-GENE-/i.test(q);
  const isMgi = /^MGI:\d+/i.test(q);
  const isEnsdarg = /^ENSDARG\d+/i.test(q);
  const isEnsmusg = /^ENSMUSG\d+/i.test(q);
  const isEnsg = /^ENSG\d+/i.test(q);

  let queryStr;
  let species = '9606,7955,10090';
  if (isZfin) {
    const clean = q.replace(/^ZFIN:/i, '').toUpperCase();
    queryStr = `ZFIN:${clean}`;
    species = '7955';
  } else if (isMgi) {
    queryStr = `MGI:${q.replace(/^MGI:/i, '')}`;
    species = '10090';
  } else if (isEnsdarg) {
    queryStr = `ensembl.gene:${q.toUpperCase()}`;
    species = '7955';
  } else if (isEnsmusg) {
    queryStr = `ensembl.gene:${q.toUpperCase()}`;
    species = '10090';
  } else if (isEnsg) {
    queryStr = `ensembl.gene:${q.toUpperCase()}`;
    species = '9606';
  } else {
    queryStr = `symbol:${q} OR alias:${q}`;
  }

  const { data } = await fetchJSON(
    `https://mygene.info/v3/query?q=${encodeURIComponent(queryStr)}&species=${species}&fields=${MYGENE_FIELDS}&size=15`
  );
  let hits = data?.hits || [];

  if (!hits.length) {
    const fb = await fetchJSON(
      `https://mygene.info/v3/query?q=${encodeURIComponent(q)}&species=${species}&fields=${MYGENE_FIELDS}&size=15`
    );
    hits = fb.data?.hits || [];
  }
  if (!hits.length) return null;

  const qLower = q.toLowerCase();
  const exactHuman = hits.find((h) => h.taxid === 9606 && h.symbol?.toLowerCase() === qLower);
  const exactFish = hits.find((h) => h.taxid === 7955 && h.symbol?.toLowerCase() === qLower);
  const exactMouse = hits.find((h) => h.taxid === 10090 && h.symbol?.toLowerCase() === qLower);

  // Respect explicit casing hints when ambiguous (e.g. TP53 -> human, scn1lab -> fish, Trp53 -> mouse)
  if (exactFish && !exactHuman && !exactMouse) return normalizeMyGene(exactFish);
  if (exactMouse && !exactHuman && !exactFish) return normalizeMyGene(exactMouse);
  if (exactMouse && q === exactMouse.symbol && q !== q.toUpperCase() && q !== qLower) return normalizeMyGene(exactMouse);
  if (exactHuman && exactFish && q === qLower && /[a-z]/.test(q) && q !== q.toUpperCase() && !exactMouse) return normalizeMyGene(exactFish);
  if (exactHuman) return normalizeMyGene(exactHuman);
  if (exactMouse) return normalizeMyGene(exactMouse);
  if (exactFish) return normalizeMyGene(exactFish);
  return normalizeMyGene(hits[0]);
}

async function lookupZebrafishByEnsemblOrZfin(id, isZfin = false) {
  const field = isZfin ? `ZFIN:${id.replace(/^ZFIN:/i, '')}` : `ensembl.gene:${id}`;
  try {
    const { data } = await fetchJSON(
      `https://mygene.info/v3/query?q=${encodeURIComponent(field)}&species=7955&fields=${MYGENE_FIELDS}&size=1`
    );
    return normalizeMyGene(data?.hits?.[0] || null);
  } catch {
    return null;
  }
}

async function lookupMouseByEnsemblOrMgi(id, isMgi = false) {
  const clean = isMgi ? (String(id).startsWith('MGI:') ? String(id) : `MGI:${id}`) : id;
  const field = isMgi ? `MGI:${clean.replace(/^MGI:/i, '')}` : `ensembl.gene:${clean}`;
  try {
    const { data } = await fetchJSON(
      `https://mygene.info/v3/query?q=${encodeURIComponent(field)}&species=10090&fields=${MYGENE_FIELDS}&size=1`
    );
    return normalizeMyGene(data?.hits?.[0] || null);
  } catch {
    return null;
  }
}

async function lookupHumanByHgncOrEnsembl(id, isHgnc = false) {
  const clean = isHgnc ? id.replace(/^HGNC:/i, '') : id;
  const field = isHgnc ? `HGNC:${clean}` : `ensembl.gene:${clean}`;
  try {
    const { data } = await fetchJSON(
      `https://mygene.info/v3/query?q=${encodeURIComponent(field)}&species=9606&fields=${MYGENE_FIELDS}&size=1`
    );
    return normalizeMyGene(data?.hits?.[0] || null);
  } catch {
    return null;
  }
}

// ─── Upstream API Fetchers ───
async function fetchEnsemblOrthologs(humanSymbol, humanEnsg, targetSpecies = 'danio_rerio') {
  const urls = [];
  if (humanEnsg) {
    urls.push(`https://rest.ensembl.org/homology/id/human/${encodeURIComponent(humanEnsg)}?target_species=${targetSpecies};type=orthologues;content-type=application/json`);
  }
  if (humanSymbol) {
    urls.push(`https://rest.ensembl.org/homology/symbol/human/${encodeURIComponent(humanSymbol)}?target_species=${targetSpecies};type=orthologues;content-type=application/json`);
  }
  for (const url of urls) {
    try {
      const { data } = await fetchJSON(url, {}, 6500);
      const homs = data?.data?.[0]?.homologies || [];
      if (homs.length > 0) return homs;
    } catch {
      // try next URL
    }
  }
  return [];
}

async function fetchEnsemblHumanFromModel(symbol, ensemblId, sourceSpecies = 'danio_rerio') {
  const urls = [];
  if (ensemblId) {
    urls.push(`https://rest.ensembl.org/homology/id/${sourceSpecies}/${encodeURIComponent(ensemblId)}?target_species=homo_sapiens;type=orthologues;content-type=application/json`);
  }
  if (symbol) {
    urls.push(`https://rest.ensembl.org/homology/symbol/${sourceSpecies}/${encodeURIComponent(symbol)}?target_species=homo_sapiens;type=orthologues;content-type=application/json`);
  }
  for (const url of urls) {
    try {
      const { data } = await fetchJSON(url, {}, 8000);
      const homs = data?.data?.[0]?.homologies || [];
      if (homs.length > 0) return homs;
    } catch {
      // try next
    }
  }
  return [];
}

async function fetchAllianceOrthologs(curie) {
  if (!curie) return [];
  const local = await lookupLocalShard('orthology', curie);
  if (Array.isArray(local) && local.length) {
    return local.map((r) => ({
      id: r.id || '',
      symbol: r.symbol || '',
      name: '',
      species: r.species || '',
      matchedMethods: r.matchedMethods || [],
      notMatchedMethods: [],
      score: r.score || 0,
      totalMethods: r.totalMethods || 0,
      strictBest: Boolean(r.strictBest),
      moderateBest: Boolean(r.moderateBest),
      hasDisease: false,
      hasExpression: false,
      source: 'local',
    }));
  }
  const { data } = await fetchJSON(
    `https://www.alliancegenome.org/api/gene/${encodeURIComponent(curie)}/orthologs?limit=40`,
    {},
    7500
  );
  return (data?.results || []).map((r) => {
    const g = r.geneToGeneOrthologyGenerated || r.geneToGeneOrthology || {};
    const obj = g.objectGene || {};
    const matched = (g.predictionMethodsMatched || []).map((m) => m.name).filter(Boolean);
    const notMatched = (g.predictionMethodsNotMatched || []).map((m) => m.name).filter(Boolean);
    const taxon = obj.taxon?.name || '';
    return {
      id: obj.primaryExternalId || '',
      symbol: obj.geneSymbol?.displayText || '',
      name: obj.geneFullName?.displayText || '',
      species: taxon,
      matchedMethods: matched,
      notMatchedMethods: notMatched,
      score: matched.length,
      totalMethods: matched.length + notMatched.length,
      strictBest: Boolean(g.strictFilter),
      moderateBest: Boolean(g.moderateFilter),
      hasDisease: Boolean(r.geneAnnotationsMap?.[obj.primaryExternalId]?.hasDiseaseAnnotations),
      hasExpression: Boolean(r.geneAnnotationsMap?.[obj.primaryExternalId]?.hasExpressionAnnotations),
    };
  });
}

async function fetchAllianceGeneSummary(zfinId) {
  if (!zfinId) return null;
  const local = await lookupLocalShard('descriptions', zfinId);
  if (local?.synopsis) {
    return {
      curie: local.curie || zfinId,
      symbol: '',
      name: local.name || '',
      synopsis: local.synopsis,
      soTerm: '',
      chrom: null,
      source: 'local',
    };
  }
  const { data } = await fetchJSON(`https://www.alliancegenome.org/api/gene/${encodeURIComponent(zfinId)}`, {}, 3800);
  const g = data?.gene || {};
  return {
    curie: g.primaryExternalId || zfinId,
    symbol: g.geneSymbol?.displayText || '',
    name: g.geneFullName?.displayText || '',
    synopsis: g.geneSynopsis || g.automatedGeneSynopsis || '',
    soTerm: g.geneType?.name || '',
    chrom: g.genomeLocations?.[0]?.chromosome || null,
  };
}

async function fetchAllianceParalogs(zfinId) {
  if (!zfinId) return [];
  const { data } = await fetchJSON(`https://www.alliancegenome.org/api/gene/${encodeURIComponent(zfinId)}/paralogs?limit=20`, {}, 3800);
  return (data?.results || []).map((r) => {
    const p = r.geneToGeneParalogy || {};
    const obj = p.objectGene || {};
    const methods = (p.predictionMethodsMatched || []).map((m) => m.name).filter(Boolean);
    return {
      id: obj.primaryExternalId || '',
      symbol: obj.geneSymbol?.displayText || '',
      name: obj.geneFullName?.displayText || '',
      methods,
    };
  });
}

async function fetchAllianceAlleles(modId, isMouse = false) {
  if (!modId) return { total: 0, items: [] };
  const mapItem = (r) => {
    const a = r.allele || {};
    const v = r.variantList?.[0] || {};
    const loc = v.curatedVariantGenomicLocations?.[0] || {};
    return {
      id: a.primaryExternalId || a.curie || '',
      symbol: a.alleleSymbol?.displayText || a.curie || '',
      synonyms: (a.alleleSynonyms || []).map((s) => s.displayText).filter(Boolean).slice(0, 6),
      alterationType: r.alterationType || '',
      variantType: v.variantType?.name?.replace(/_/g, ' ') || '',
      hasPhenotype: Boolean(r.hasPhenotype),
      hasDisease: Boolean(r.hasDisease),
      chromosome: loc.chromosome || loc.variantGenomicLocationAssociationObject?.name || null,
      start: loc.start || null,
      end: loc.end || null,
      assembly: loc.assembly || null,
    };
  };
  const { data } = await fetchJSON(`https://www.alliancegenome.org/api/gene/${encodeURIComponent(modId)}/alleles?limit=50${isMouse ? '&filter.hasPhenotype=true' : ''}`, {}, 4200);
  let total = data?.total ?? 0;
  let items = (data?.results || []).filter((r) => !isMouse || r.category === 'allele_summary' || r.allele?.alleleSymbol?.displayText).map(mapItem);
  // If mouse has 0 phenotype-filtered alleles, fetch unfiltered to show total count / alleles
  if (isMouse && !items.length) {
    const fb = await fetchJSON(`https://www.alliancegenome.org/api/gene/${encodeURIComponent(modId)}/alleles?limit=30`, {}, 3500);
    total = fb.data?.total ?? 0;
    items = (fb.data?.results || []).filter((r) => r.allele?.alleleSymbol?.displayText).map(mapItem);
  }
  return { total, items };
}

async function fetchAlliancePhenotypes(zfinId) {
  if (!zfinId) return { total: 0, items: [] };
  const { data } = await fetchJSON(`https://www.alliancegenome.org/api/gene/${encodeURIComponent(zfinId)}/phenotypes?limit=50`, {}, 4200);
  const items = (data?.results || []).map((r) => {
    const pub = (r.references || []).find((x) => x.shortCitation || x.referenceID) || r.references?.[0] || {};
    const pmidRaw = pub.referenceID || pub.crossReferences?.find((c) => c.referencedCurie?.startsWith('PMID:'))?.referencedCurie || '';
    const pmid = pmidRaw.replace(/^PMID:/i, '');
    return {
      statement: r.phenotypeStatement || '',
      citation: (pub.shortCitation || '').replace(/\(\s*\)/g, ''),
      pmid: pmid || null,
      zfinPub: pub.pubModID ? pub.pubModID.replace(/^ZFIN:/i, '') : null,
      count: Array.isArray(r.primaryAnnotations) ? r.primaryAnnotations.length : 1,
    };
  });
  return { total: data?.total ?? items.length, items };
}

async function fetchAllianceModels(zfinId) {
  if (!zfinId) return { total: 0, items: [] };
  const { data } = await fetchJSON(`https://www.alliancegenome.org/api/gene/${encodeURIComponent(zfinId)}/models?limit=30`, {}, 4200);
  const items = (data?.results || []).map((r) => {
    const m = r.model || {};
    return {
      id: m.primaryExternalId || '',
      name: m.agmFullName?.displayText || '',
      subtype: m.subtype?.name || 'fish',
      phenotypes: (r.associatedPhenotype || []).slice(0, 12),
    };
  });
  return { total: data?.total ?? items.length, items };
}

async function fetchGnomadConstraint(humanSymbol) {
  if (!humanSymbol) return null;
  const local = await lookupLocalShard('gnomad', humanSymbol);
  if (local) return { ...local, source: 'local' };
  const query = `{
    gene(gene_symbol: ${JSON.stringify(humanSymbol)}, reference_genome: GRCh38) {
      gene_id
      symbol
      gnomad_constraint {
        pLI
        oe_lof
        oe_lof_lower
        oe_lof_upper
        oe_mis
        oe_mis_lower
        oe_mis_upper
        lof_z
        mis_z
        exp_lof
        obs_lof
        exp_mis
        obs_mis
      }
    }
  }`;
  const { data } = await fetchJSON(
    'https://gnomad.broadinstitute.org/api',
    {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({ query }),
    },
    8000
  );
  const g = data?.data?.gene;
  if (!g?.gnomad_constraint) return null;
  return { geneId: g.gene_id, symbol: g.symbol, ...g.gnomad_constraint };
}

const OT_DS_LABELS = {
  eva: 'ClinVar',
  eva_somatic: 'ClinVar Som.',
  uniprot_variants: 'UniProt Var',
  uniprot_literature: 'UniProt Lit',
  gene2phenotype: 'G2P',
  orphanet: 'Orphanet',
  clingen: 'ClinGen',
  genomics_england: 'PanelApp',
  cancer_gene_census: 'CGC',
  intogen: 'IntOGen',
  europepmc: 'Literature',
  ot_genetics_portal: 'GWAS',
  impc: 'IMPC',
};

const OT_STAGE_RANK = {
  APPROVAL: 1,
  PHASE_3: 2,
  PHASE_2_3: 3,
  PHASE_2: 4,
  PHASE_1_2: 5,
  PHASE_1: 6,
  EARLY_PHASE_1: 7,
  PRECLINICAL: 8,
};

const OT_STAGE_LABEL = {
  APPROVAL: 'Approved',
  PHASE_3: 'Phase 3',
  PHASE_2_3: 'Phase 2/3',
  PHASE_2: 'Phase 2',
  PHASE_1_2: 'Phase 1/2',
  PHASE_1: 'Phase 1',
  EARLY_PHASE_1: 'Early Phase 1',
  PRECLINICAL: 'Preclinical',
};

async function fetchOpenTargetsDiseases(humanEnsg) {
  if (!humanEnsg) return { total: 0, rows: [], drugs: { total: 0, approvedCount: 0, items: [] } };
  const query = `{
    target(ensemblId: ${JSON.stringify(humanEnsg)}) {
      approvedSymbol
      associatedDiseases(page: { index: 0, size: 15 }) {
        count
        rows {
          score
          disease { id name description dbXRefs }
          datasourceScores { id score }
        }
      }
      drugAndClinicalCandidates {
        count
        rows {
          maxClinicalStage
          drug { id name drugType maximumClinicalStage }
          diseases { disease { id name } }
        }
      }
    }
  }`;
  const { data } = await fetchJSON(
    'https://api.platform.opentargets.org/api/v4/graphql',
    {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({ query }),
    },
    8500
  );
  const target = data?.data?.target;
  const assoc = target?.associatedDiseases;
  const rawDrugs = target?.drugAndClinicalCandidates;

  const seenDrug = new Set();
  const drugItems = [];
  for (const r of rawDrugs?.rows || []) {
    const id = r.drug?.id || '';
    const name = r.drug?.name || '';
    if (!id || !name || seenDrug.has(id)) continue;
    seenDrug.add(id);
    const stageKey = r.maxClinicalStage || r.drug?.maximumClinicalStage || '';
    const indications = [...new Set((r.diseases || []).map((d) => d?.disease?.name).filter(Boolean))].slice(0, 3);
    drugItems.push({
      id,
      name,
      drugType: r.drug?.drugType || '',
      stageKey,
      stage: OT_STAGE_LABEL[stageKey] || stageKey || 'Clinical',
      indications,
    });
  }
  drugItems.sort((a, b) => (OT_STAGE_RANK[a.stageKey] || 99) - (OT_STAGE_RANK[b.stageKey] || 99) || a.name.localeCompare(b.name));
  const approvedCount = drugItems.filter((d) => d.stageKey === 'APPROVAL').length;

  return {
    total: assoc?.count || 0,
    rows: (assoc?.rows || []).map((r) => {
      const xrefs = r.disease?.dbXRefs || [];
      const omimIds = xrefs.filter((x) => x.startsWith('OMIM:')).map((x) => x.replace(/^OMIM:/, '')).slice(0, 3);
      const orphaIds = xrefs.filter((x) => x.startsWith('Orphanet:')).map((x) => x.replace(/^Orphanet:/, '')).slice(0, 2);
      const evidence = (r.datasourceScores || [])
        .filter((s) => s.score >= 0.2 && s.id !== 'europepmc')
        .sort((a, b) => b.score - a.score)
        .slice(0, 4)
        .map((s) => ({ id: s.id, label: OT_DS_LABELS[s.id] || s.id, score: Number(s.score) }));
      return {
        id: r.disease?.id || '',
        name: r.disease?.name || '',
        description: r.disease?.description || '',
        omimIds,
        orphaIds,
        evidence,
        score: Number(r.score || 0),
      };
    }),
    drugs: {
      total: rawDrugs?.count || drugItems.length,
      approvedCount,
      items: drugItems.slice(0, 24),
    },
  };
}

async function fetchClinVarVariants(humanSymbol) {
  if (!humanSymbol) return { total: 0, items: [] };
  const term = `${humanSymbol}[gene] AND (pathogenic[clinsig] OR "likely pathogenic"[clinsig] OR "uncertain significance"[clinsig])`;
  const searchUrl = `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=clinvar&term=${encodeURIComponent(term)}&retmax=35&sort=relevance&retmode=json`;
  const { data: sd } = await fetchNCBI(searchUrl, 8500);
  const total = Number(sd?.esearchresult?.count || 0);
  const ids = sd?.esearchresult?.idlist || [];
  if (!ids.length) return { total, items: [] };

  const sumUrl = `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=clinvar&id=${ids.join(',')}&retmode=json`;
  const { data: cd } = await fetchNCBI(sumUrl, 8500);
  const items = [];
  for (const id of ids) {
    const rec = cd?.result?.[id];
    if (!rec) continue;
    const gc = rec.germline_classification || {};
    const traits = (gc.trait_set || []).map((t) => t.trait_name).filter((t) => t && t !== 'not provided' && t !== 'not specified');
    const pChangeRaw = rec.protein_change || '';
    // Prefer canonical transcript protein change from rec.title e.g. "(p.Arg175His)" or "(p.Glu254Ter)"
    const titleP = (rec.title || '').match(/\(p\.([A-Za-z]{3}\d+(?:[A-Za-z]{3}|\*|Ter|fs|del|dup)?)\)/i);
    const AA3_MAP = { ala:'A',arg:'R',asn:'N',asp:'D',cys:'C',gln:'Q',glu:'E',gly:'G',his:'H',ile:'I',leu:'L',lys:'K',met:'M',phe:'F',pro:'P',ser:'S',thr:'T',trp:'W',tyr:'Y',val:'V',ter:'*' };
    let firstP = '';
    if (titleP) {
      const m3 = titleP[1].match(/^([A-Za-z]{3})(\d+)([A-Za-z]{3}|\*|fs|del|dup)?$/i);
      if (m3 && AA3_MAP[m3[1].toLowerCase()]) {
        const ref = AA3_MAP[m3[1].toLowerCase()];
        const altRaw = m3[3] || '';
        const alt = AA3_MAP[altRaw.toLowerCase()] || altRaw;
        firstP = `${ref}${m3[2]}${alt}`;
      }
    }
    const cleanList = pChangeRaw.split(',').map((s) => s.trim()).filter(Boolean);
    if (!firstP && cleanList.length) firstP = cleanList[0];
    const pm = firstP.match(/^[A-Z*][a-z]{0,2}(\d+)/);
    const pos = pm ? Number(pm[1]) : null;
    items.push({
      id: rec.uid || id,
      accession: rec.accession || '',
      title: rec.title || '',
      proteinChange: firstP || null,
      allProteinChanges: cleanList.join(', '),
      position: pos,
      consequence: (rec.molecular_consequence_list || []).slice(0, 3),
      significance: gc.description || rec.clinical_significance?.description || 'Unknown',
      reviewStatus: gc.review_status || '',
      traits: [...new Set(traits)].slice(0, 2),
      objType: rec.obj_type || '',
    });
  }
  return { total, items };
}

function reconcileClinVarWithUniProt(clinvar, seq) {
  if (!clinvar?.items?.length || !seq) return clinvar;
  const items = clinvar.items.map((v) => {
    const candidates = [v.proteinChange, ...(v.allProteinChanges || '').split(',').map((s) => s.trim())].filter(Boolean);
    const uniq = [...new Set(candidates)];
    if (!uniq.length) return v;
    const match = uniq.find((c) => {
      const m = c.match(/^([A-Z])(\d+)/);
      if (!m) return false;
      const pos = Number(m[2]);
      return pos >= 1 && pos <= seq.length && seq[pos - 1] === m[1];
    });
    const chosen = match || uniq[0];
    const pm = chosen.match(/^[A-Z*][a-z]{0,2}(\d+)/);
    return {
      ...v,
      proteinChange: chosen,
      position: pm ? Number(pm[1]) : v.position,
      canonicalMatched: Boolean(match),
    };
  });
  return { ...clinvar, items };
}

async function fetchPfamDomains(uniprotAcc) {
  if (!uniprotAcc) return [];
  const url = `https://www.ebi.ac.uk/interpro/api/entry/pfam/protein/uniprot/${encodeURIComponent(uniprotAcc)}?page_size=40`;
  const { data } = await fetchInterPro(url, 2800);
  const out = [];
  for (const r of data?.results || []) {
    const pfamId = r.metadata?.accession || '';
    const name = r.metadata?.name || pfamId;
    const locs = r.proteins?.[0]?.entry_protein_locations || [];
    for (const loc of locs) {
      for (const frag of loc.fragments || []) {
        if (!frag.start || !frag.end) continue;
        out.push({
          type: 'Pfam',
          source: 'Pfam',
          id: pfamId,
          description: name,
          start: Number(frag.start),
          end: Number(frag.end),
        });
      }
    }
  }
  out.sort((a, b) => a.start - b.start || (b.end - b.start) - (a.end - a.start));
  return out;
}

async function fetchUniProt(symbol, taxid) {
  if (!symbol) return null;
  const query = `(gene_exact:${symbol}) AND (organism_id:${taxid})`;
  const url = `https://rest.uniprot.org/uniprotkb/search?query=${encodeURIComponent(query)}&format=json&size=3`;
  const { data } = await fetchJSON(url, {}, 8500);
  const results = data?.results || [];
  if (!results.length) return null;
  results.sort((a, b) => {
    const revA = a.entryType?.includes('reviewed (Swiss-Prot)') ? 1 : 0;
    const revB = b.entryType?.includes('reviewed (Swiss-Prot)') ? 1 : 0;
    if (revA !== revB) return revB - revA;
    return (b.annotationScore || 0) - (a.annotationScore || 0);
  });
  const u = results[0];
  const interestingTypes = new Set(['Domain', 'Region', 'Active site', 'Binding site', 'Motif', 'Zinc finger', 'DNA binding', 'Transmembrane', 'Repeat']);
  const rawFeats = (u.features || [])
    .filter((f) => interestingTypes.has(f.type) && f.location?.start?.value && f.location?.end?.value)
    .map((f) => {
      const ligand = f.ligand?.name || '';
      const desc = f.description || (ligand ? `${ligand} binding site` : f.type);
      return {
        type: f.type,
        source: 'UniProt',
        description: ligand && !desc.toLowerCase().includes(ligand.toLowerCase()) ? `${ligand}: ${desc}` : desc,
        start: Number(f.location.start.value),
        end: Number(f.location.end.value),
      };
    });
  // Prioritize structural features over noisy interaction Region bars, keeping up to 80 features (all 24 TM helices on SCN1A!)
  const featPriority = ['Domain', 'DNA binding', 'Zinc finger', 'Repeat', 'Transmembrane', 'Active site', 'Binding site', 'Motif', 'Region'];
  rawFeats.sort((a, b) => featPriority.indexOf(a.type) - featPriority.indexOf(b.type) || a.start - b.start);
  const features = rawFeats.slice(0, 80);

  const fnComment = (u.comments || []).find((c) => c.commentType === 'FUNCTION');
  const locComment = (u.comments || []).find((c) => c.commentType === 'SUBCELLULAR LOCATION');
  const subLocations = (locComment?.subcellularLocations || [])
    .map((s) => s.location?.value)
    .filter(Boolean)
    .slice(0, 5);

  const diseases = taxid === 9606
    ? (u.comments || [])
        .filter((c) => c.commentType === 'DISEASE' && c.disease?.diseaseId)
        .map((c) => {
          const dis = c.disease;
          const noteText = c.note?.texts?.[0]?.value || '';
          const pmids = [...new Set((dis.evidences || []).filter((e) => e.source === 'PubMed' && e.id).map((e) => String(e.id)))].slice(0, 3);
          return {
            name: dis.diseaseId,
            acronym: dis.acronym || '',
            mim: dis.diseaseCrossReference?.database === 'MIM' ? String(dis.diseaseCrossReference.id) : '',
            description: dis.description || '',
            note: /^The disease is caused by variants affecting the gene represented in this entry\.?$/i.test(noteText.trim()) ? '' : noteText,
            pmids,
          };
        })
        .slice(0, 12)
    : [];

  return {
    accession: u.primaryAccession,
    entryType: u.entryType?.includes('Swiss-Prot') ? 'Reviewed (Swiss-Prot)' : 'Unreviewed (TrEMBL)',
    proteinName: u.proteinDescription?.recommendedName?.fullName?.value || u.proteinDescription?.submissionNames?.[0]?.fullName?.value || '',
    length: u.sequence?.length || 0,
    sequence: u.sequence?.value || '',
    function: fnComment?.texts?.[0]?.value || '',
    subcellularLocations: subLocations,
    features,
    diseases,
  };
}

async function fetchBgeeExpression(ensemblId, speciesId = 7955) {
  if (!ensemblId) return { calls: [], total: 0 };
  const url = `https://www.bgee.org/api/?page=gene&action=expression&gene_id=${encodeURIComponent(ensemblId)}&species_id=${speciesId}&data_type=RNA_SEQ&cond_param=anat_entity&cond_param=dev_stage&display_type=json`;
  const { data } = await fetchJSON(url, {}, 4200);
  const rawCalls = data?.data?.calls || [];
  const calls = rawCalls.map((c) => ({
    anatId: c.condition?.anatEntity?.id || '',
    anatomy: c.condition?.anatEntity?.name || 'unknown',
    stageId: c.condition?.devStage?.id || '',
    stage: (c.condition?.devStage?.name || 'unknown').replace(/\s*\((Danio|mouse)\)\s*$/i, ''),
    score: Number(c.expressionScore?.expressionScore ?? 0),
    confidence: c.expressionScore?.expressionScoreConfidence || '',
    quality: c.expressionQuality || '',
    pValue: c.pValue || '',
    dataTypes: c.dataTypesWithData || [],
  }));
  calls.sort((a, b) => b.score - a.score);
  return { total: calls.length, calls: calls.slice(0, 80) };
}

async function fetchStringInteractions(symbol, speciesId = 7955) {
  if (!symbol) return [];
  const url = `https://string-db.org/api/json/interaction_partners?identifiers=${encodeURIComponent(symbol)}&species=${speciesId}&limit=12`;
  const { data } = await fetchJSON(url, {}, 8000);
  if (!Array.isArray(data)) return [];
  return data.map((item) => ({
    partner: item.preferredName_B || '',
    source: item.preferredName_A || symbol,
    score: Number(item.score || 0),
    experimental: Number(item.escore || 0),
    database: Number(item.dscore || 0),
    coexpression: Number(item.ascore || 0),
    textmining: Number(item.tscore || 0),
  }));
}

async function fetchPubMedModel(modelSymbol, humanSymbol, speciesTerm = 'zebrafish') {
  const sym = modelSymbol || humanSymbol;
  if (!sym) return { total: 0, items: [] };
  const speciesClause = speciesTerm === 'mouse' ? '(mouse OR mice OR "Mus musculus")' : 'zebrafish';
  const term = modelSymbol && humanSymbol && modelSymbol.toLowerCase() !== humanSymbol.toLowerCase()
    ? `("${modelSymbol}"[Title/Abstract] OR "${humanSymbol}"[Title/Abstract]) AND ${speciesClause}`
    : `"${sym}"[Title/Abstract] AND ${speciesClause}`;
  const esUrl = `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&term=${encodeURIComponent(term)}&sort=pub_date&retmax=12&retmode=json`;
  const { data: sd } = await fetchNCBI(esUrl, 8500);
  const total = Number(sd?.esearchresult?.count || 0);
  const ids = sd?.esearchresult?.idlist || [];
  if (!ids.length) return { total, items: [] };
  const sumUrl = `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&id=${ids.join(',')}&retmode=json`;
  const { data: pd } = await fetchNCBI(sumUrl, 8500);
  const items = [];
  for (const id of ids) {
    const rec = pd?.result?.[id];
    if (!rec) continue;
    items.push({
      pmid: id,
      title: (rec.title || '').replace(/<\/?[^>]+(>|$)/g, ''),
      journal: rec.fulljournalname || rec.source || '',
      pubDate: rec.pubdate || '',
      authors: (rec.authors || []).slice(0, 4).map((a) => a.name).filter(Boolean),
      authorCount: (rec.authors || []).length,
      doi: (rec.articleids || []).find((a) => a.idtype === 'doi')?.value || null,
    });
  }
  return { total, items };
}

// ─── Extended Clinical & Structural Genomics Fetchers ───
async function fetchIMPC(mouseSymbol, mgiId) {
  if (!mouseSymbol && !mgiId) return null;
  const qGene = mgiId ? `mgi_accession_id:"${mgiId}"` : `marker_symbol:"${mouseSymbol}"`;
  const qGp = mgiId ? `marker_accession_id:"${mgiId}"` : `marker_symbol:"${mouseSymbol}"`;
  const [geneRes, gpRes] = await Promise.allSettled([
    fetchJSON(`https://www.ebi.ac.uk/mi/impc/solr/gene/select?q=${encodeURIComponent(qGene)}&rows=1&wt=json`, {}, 7500),
    fetchJSON(`https://www.ebi.ac.uk/mi/impc/solr/genotype-phenotype/select?q=${encodeURIComponent(qGp)}&rows=40&wt=json`, {}, 7500),
  ]);
  const gDoc = geneRes.status === 'fulfilled' ? geneRes.value.data?.response?.docs?.[0] : null;
  const gpResp = gpRes.status === 'fulfilled' ? gpRes.value.data?.response : null;
  const gpDocs = gpResp?.docs || [];
  if (!gDoc && !gpDocs.length) return null;

  const phenotypes = gpDocs.map((d) => ({
    allele: d.allele_symbol || '',
    zygosity: d.zygosity || '',
    mpId: d.mp_term_id || '',
    mpTerm: d.mp_term_name || '',
    topLevel: Array.isArray(d.top_level_mp_term_name) ? d.top_level_mp_term_name : [],
    pValue: d.p_value != null ? Number(d.p_value) : null,
    lifeStage: d.life_stage_name || '',
    sex: d.sex || '',
  }));

  const lethalHit = phenotypes.find((p) => /lethal|viability/i.test(p.mpTerm));
  const phenoStatus = gDoc?.phenotype_status || '';
  const assignStatus = gDoc?.assignment_status || '';
  const mouseProd = gDoc?.mouse_production_status || '';
  const esProd = gDoc?.es_cell_production_status || '';
  const crisprProd = gDoc?.crispr_allele_production_status || '';
  const nullProd = gDoc?.null_allele_production_status || '';
  const notSigSystems = Array.isArray(gDoc?.not_significant_top_level_mp_terms) ? gDoc.not_significant_top_level_mp_terms : [];
  const sigSystems = Array.isArray(gDoc?.significant_top_level_mp_terms) ? gDoc.significant_top_level_mp_terms : [];
  const phenoDataAvail = Boolean(gDoc?.phenotyping_data_available);
  const totalCalls = gpResp?.numFound ?? phenotypes.length;

  let pipelineState = 'not_in_pipeline';
  const combinedStatus = `${phenoStatus} ${assignStatus} ${mouseProd} ${crisprProd} ${nullProd}`.toLowerCase();
  if (totalCalls > 0) {
    pipelineState = 'has_phenotypes';
  } else if (phenoDataAvail || /phenotyping complete|phenotyping started/.test(combinedStatus) || notSigSystems.length > 0) {
    pipelineState = 'tested_no_phenotype';
  } else if (/withdrawn|aborted|inactive/.test(combinedStatus)) {
    pipelineState = 'withdrawn';
  } else if (/in progress|micro-injection|genotype confirmed|breeding|production|assigned/.test(combinedStatus) || (gDoc?.allele_name || []).length > 0) {
    pipelineState = 'in_production';
  } else if (/planned|selected|conflict|registered/.test(combinedStatus)) {
    pipelineState = 'planned';
  }

  return {
    mgiId: gDoc?.mgi_accession_id || mgiId || '',
    phenotypeStatus: phenoStatus || (phenotypes.length ? 'Phenotyping data available' : (pipelineState === 'tested_no_phenotype' ? 'Tested — no significant calls' : 'Not yet phenotyped')),
    assignmentStatus: assignStatus,
    mouseProductionStatus: mouseProd || crisprProd || nullProd || esProd || '',
    pipelineState,
    phenotypingDataAvailable: phenoDataAvail,
    alleleNames: (gDoc?.allele_name || []).slice(0, 12),
    significantSystems: sigSystems,
    notSignificantSystems: notSigSystems,
    totalCalls,
    lethalityFlag: lethalHit ? `${lethalHit.mpTerm} (${lethalHit.zygosity})` : null,
    phenotypes: phenotypes.slice(0, 35),
  };
}

async function fetchGTEx(humanSymbol, humanEnsg = '', aliases = []) {
  const local = await lookupLocalShard('gtex', humanSymbol, aliases);
  if (local?.t?.length) {
    return {
      gencodeId: local.g || humanEnsg || humanSymbol,
      dataset: 'GTEx v8 (local)',
      total: local.n || local.t.length,
      tissues: local.t.map(([tissueId, tpm]) => ({
        tissueId,
        tissue: String(tissueId || '').replace(/_/g, ' '),
        ontologyId: '',
        tpm: Number(tpm || 0),
      })),
    };
  }
  const candidates = [humanEnsg, humanSymbol, ...(Array.isArray(aliases) ? aliases : [])].filter(Boolean);
  let gencodeId = null;
  for (const id of candidates.slice(0, 4)) {
    try {
      const refRes = await fetchJSON(
        `https://gtexportal.org/api/v2/reference/gene?geneId=${encodeURIComponent(id)}&page=0&itemsPerPage=1`,
        {},
        6000
      );
      gencodeId = refRes.data?.data?.[0]?.gencodeId || null;
      if (gencodeId) break;
    } catch {
      // try next candidate
    }
  }
  if (!gencodeId) return null;
  const exprRes = await fetchJSON(
    `https://gtexportal.org/api/v2/expression/medianGeneExpression?gencodeId=${encodeURIComponent(gencodeId)}&datasetId=gtex_v8&itemsPerPage=60`,
    {},
    8000
  );
  const rows = (exprRes.data?.data || []).map((r) => ({
    tissueId: r.tissueSiteDetailId || '',
    tissue: (r.tissueSiteDetailId || '').replace(/_/g, ' '),
    ontologyId: r.ontologyId || '',
    tpm: Number(r.median ?? 0),
  }));
  rows.sort((a, b) => b.tpm - a.tpm);
  return { gencodeId, dataset: 'GTEx v8', total: rows.length, tissues: rows.slice(0, 30) };
}

async function fetchHPA(humanEnsg, humanSymbol = '') {
  if (humanSymbol) {
    const local = await lookupLocalShard('hpa', humanSymbol);
    if (local) return { ...local, ensemblId: local.ensemblId || humanEnsg, source: 'local' };
  }
  if (!humanEnsg) return null;
  const { data } = await fetchJSON(`https://www.proteinatlas.org/${encodeURIComponent(humanEnsg)}.json`, {}, 8000);
  if (!data || !data.Gene) return null;
  return {
    ensemblId: data.Ensembl || humanEnsg,
    description: data['Gene description'] || '',
    rnaSpecificity: data['RNA tissue specificity'] || '',
    rnaDistribution: data['RNA tissue distribution'] || '',
    rnaNTX: data['RNA tissue specific nTPM'] || null,
    subcellularLocation: Array.isArray(data['Subcellular location']) ? data['Subcellular location'].slice(0, 8) : [],
    proteinClass: Array.isArray(data['Protein class']) ? data['Protein class'].slice(0, 8) : [],
    biologicalProcess: Array.isArray(data['Biological process']) ? data['Biological process'].slice(0, 8) : [],
    diseaseInvolvement: Array.isArray(data['Disease involvement']) ? data['Disease involvement'].slice(0, 6) : [],
  };
}

async function fetchAlphaFold(uniprotAcc) {
  if (!uniprotAcc) return null;
  const { data } = await fetchJSON(`https://alphafold.ebi.ac.uk/api/prediction/${encodeURIComponent(uniprotAcc)}`, {}, 7500);
  const a = Array.isArray(data) ? data[0] : null;
  if (!a) return null;
  return {
    uniprotAcc,
    modelEntityId: a.modelEntityId || `AF-${uniprotAcc}-F1`,
    globalPlddt: a.globalMetricValue != null ? Number(a.globalMetricValue) : null,
    veryHigh: a.fractionPlddtVeryHigh != null ? Number(a.fractionPlddtVeryHigh) : 0,
    confident: a.fractionPlddtConfident != null ? Number(a.fractionPlddtConfident) : 0,
    low: a.fractionPlddtLow != null ? Number(a.fractionPlddtLow) : 0,
    veryLow: a.fractionPlddtVeryLow != null ? Number(a.fractionPlddtVeryLow) : 0,
    cifUrl: a.cifUrl || '',
    pdbUrl: a.pdbUrl || '',
    entryUrl: `https://alphafold.ebi.ac.uk/entry/${encodeURIComponent(uniprotAcc)}`,
  };
}

async function fetchReactome(uniprotAcc) {
  if (!uniprotAcc) return [];
  const { data } = await fetchJSON(
    `https://reactome.org/ContentService/data/mapping/UniProt/${encodeURIComponent(uniprotAcc)}/pathways?species=9606`,
    {},
    7500
  );
  if (!Array.isArray(data)) return [];
  const seen = new Set();
  const out = [];
  for (const p of data) {
    if (!p?.stId || seen.has(p.stId)) continue;
    seen.add(p.stId);
    out.push({ id: p.stId, name: p.displayName || p.name?.[0] || '', isInDisease: Boolean(p.isInDisease) });
    if (out.length >= 24) break;
  }
  return out;
}

async function fetchMonarchHPO(hgncId) {
  if (!hgncId) return { total: 0, items: [] };
  const { data } = await fetchJSON(
    `https://api.monarchinitiative.org/v3/api/association?subject=${encodeURIComponent(hgncId)}&category=biolink:GeneToPhenotypicFeatureAssociation&limit=40`,
    {},
    4200
  );
  const seen = new Set();
  const items = [];
  for (const it of data?.items || []) {
    const id = it.object || '';
    const label = it.object_label || '';
    if (!id || !label || seen.has(id)) continue;
    seen.add(id);
    items.push({ id, label, frequency: it.frequency_qualifier_label || '' });
  }
  return { total: data?.total ?? items.length, items };
}

async function fetchManeSelect(humanEnsg) {
  if (!humanEnsg) return null;
  const { data } = await fetchJSON(
    `https://rest.ensembl.org/lookup/id/${encodeURIComponent(humanEnsg)}?expand=1;mane=1;content-type=application/json`,
    {},
    8000
  );
  const txs = data?.Transcript || [];
  const maneTx = txs.find((t) => (t.MANE || []).some((m) => m.type === 'MANE_Select')) || txs.find((t) => t.is_canonical === 1) || null;
  if (!maneTx) return null;
  const maneEntry = (maneTx.MANE || []).find((m) => m.type === 'MANE_Select') || null;
  return {
    transcriptId: maneTx.id ? `${maneTx.id}${maneTx.version ? `.${maneTx.version}` : ''}` : '',
    transcriptBaseId: maneTx.id || '',
    refseqId: maneEntry?.refseq_match || '',
    proteinId: maneTx.Translation?.id || '',
    proteinLength: maneTx.Translation?.length || null,
    exonCount: Array.isArray(maneTx.Exon) ? maneTx.Exon.length : null,
    chrom: data.seq_region_name || '',
    start: maneTx.start || null,
    end: maneTx.end || null,
    strand: maneTx.strand || null,
    isManeSelect: Boolean(maneEntry),
  };
}

async function fetchMonarchModelTermIds(modId, limit = 25) {
  if (!modId) return [];
  const curie = String(modId).startsWith('ZDB-') ? `ZFIN:${modId}` : String(modId);
  const { data } = await fetchJSON(
    `https://api.monarchinitiative.org/v3/api/association?subject=${encodeURIComponent(curie)}&category=biolink:GeneToPhenotypicFeatureAssociation&limit=${limit}`,
    {},
    6500
  );
  return [...new Set((data?.items || []).map((it) => it.object).filter((id) => id && /^(MP|ZP|HP):\d+/.test(id)))];
}

async function compareSemsim(hpoIds, modelIds) {
  if (!hpoIds.length || !modelIds.length) return null;
  const { data } = await fetchJSON(
    'https://api.monarchinitiative.org/v3/api/semsim/compare',
    {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({
        subjects: hpoIds.slice(0, 18),
        objects: modelIds.slice(0, 25),
        metric: 'ancestor_information_content',
      }),
    },
    7500
  );
  const matches = Object.values(data?.subject_best_matches || {})
    .map((m) => ({
      humanId: m.match_source || '',
      humanLabel: m.match_source_label || '',
      modelId: m.match_target || '',
      modelLabel: m.match_target_label || '',
      ancestorLabel: m.match_subsumer_label || m.similarity?.ancestor_label || '',
      score: Number(m.score ?? m.similarity?.ancestor_information_content ?? 0),
      jaccard: m.similarity?.jaccard_similarity != null ? Number(m.similarity.jaccard_similarity) : null,
      phenodigm: m.similarity?.phenodigm_score != null ? Number(m.similarity.phenodigm_score) : null,
    }))
    .filter((m) => m.humanLabel && m.modelLabel && m.score > 0)
    .sort((a, b) => b.score - a.score);
  return {
    averageScore: data?.average_score != null ? Number(data.average_score) : null,
    bestScore: data?.best_score != null ? Number(data.best_score) : null,
    modelTermCount: modelIds.length,
    humanTermCount: hpoIds.length,
    topMatches: matches.slice(0, 6),
  };
}

async function fetchMonarchSemsim(hpoItems, zfModId, mmModId) {
  const hpoIds = [...new Set((hpoItems || []).map((p) => p.id).filter((id) => /^HP:\d+/.test(id)))].slice(0, 18);
  if (!hpoIds.length || (!zfModId && !mmModId)) return null;
  const [zfIdsRes, mmIdsRes] = await Promise.allSettled([
    zfModId ? fetchMonarchModelTermIds(zfModId, 25) : Promise.resolve([]),
    mmModId ? fetchMonarchModelTermIds(mmModId, 25) : Promise.resolve([]),
  ]);
  const zfIds = zfIdsRes.status === 'fulfilled' ? zfIdsRes.value : [];
  const mmIds = mmIdsRes.status === 'fulfilled' ? mmIdsRes.value : [];
  const [zfSimRes, mmSimRes] = await Promise.allSettled([
    zfIds.length ? compareSemsim(hpoIds, zfIds) : Promise.resolve(null),
    mmIds.length ? compareSemsim(hpoIds, mmIds) : Promise.resolve(null),
  ]);
  const zebrafish = zfSimRes.status === 'fulfilled' ? zfSimRes.value : null;
  const mouse = mmSimRes.status === 'fulfilled' ? mmSimRes.value : null;
  if (!zebrafish && !mouse) return null;
  return { zebrafish, mouse, metric: 'uPheno Ancestor IC' };
}

function normalizeMoi(raw) {
  const s = String(raw || '').toUpperCase();
  if (!s) return '';
  if (s.includes('BOTH MONOALLELIC AND BIALLELIC')) return 'AD / AR';
  if (s.includes('BIALLELIC')) return 'Autosomal recessive';
  if (s.includes('MONOALLELIC')) return 'Autosomal dominant';
  if (s.includes('X-LINKED')) return 'X-linked';
  if (s.includes('MITOCHONDRIAL')) return 'Mitochondrial';
  return raw.split(',')[0].trim();
}

async function fetchPanelApp(humanSymbol, aliases = []) {
  const candidates = [...new Set([humanSymbol, ...(Array.isArray(aliases) ? aliases : [])].filter(Boolean))].slice(0, 5);
  let results = [];
  let matchedSymbol = '';
  for (const sym of candidates) {
    try {
      const { data } = await fetchJSON(
        `https://panelapp.genomicsengland.co.uk/api/v1/genes/${encodeURIComponent(sym)}/`,
        {},
        7500
      );
      if (Array.isArray(data?.results) && data.results.length > 0) {
        results = data.results;
        matchedSymbol = sym;
        break;
      }
    } catch {
      // try next alias
    }
  }
  if (!results.length) return null;

  const geneOmim = results[0]?.gene_data?.omim_gene?.[0] || '';
  const seenPanel = new Set();
  const panels = [];
  const moiSet = new Set();
  const mopSet = new Set();
  let greenCount = 0;
  let amberCount = 0;
  let redCount = 0;

  for (const r of results) {
    const pid = r.panel?.id;
    if (pid && seenPanel.has(pid)) continue;
    if (pid) seenPanel.add(pid);
    const conf = String(r.confidence_level || '');
    const status = conf === '3' ? 'Green' : conf === '2' ? 'Amber' : 'Red';
    if (status === 'Green') greenCount++;
    else if (status === 'Amber') amberCount++;
    else redCount++;
    const moi = normalizeMoi(r.mode_of_inheritance);
    if (moi && status === 'Green') moiSet.add(moi);
    const mop = (r.mode_of_pathogenicity || '').trim();
    if (mop && status === 'Green') mopSet.add(mop);
    panels.push({
      id: pid || '',
      name: r.panel?.name || '',
      confidence: conf,
      status,
      moi,
      mop,
      phenotypes: (r.phenotypes || []).map((p) => String(p).replace(/\t+/g, ' ')).slice(0, 4),
    });
  }
  panels.sort((a, b) => Number(b.confidence) - Number(a.confidence) || a.name.localeCompare(b.name));
  // Fallback MOI from all panels if no Green panel had one
  if (!moiSet.size) {
    panels.forEach((p) => { if (p.moi) moiSet.add(p.moi); });
  }

  return {
    matchedSymbol,
    geneOmim,
    totalPanels: panels.length,
    greenCount,
    amberCount,
    redCount,
    modesOfInheritance: [...moiSet].slice(0, 4),
    modesOfPathogenicity: [...mopSet].slice(0, 3),
    panels: panels.slice(0, 12),
  };
}

async function fetchOrphadataDisorders(humanSymbol, aliases = []) {
  const local = await lookupLocalShard('orphanet', humanSymbol, aliases);
  if (Array.isArray(local) && local.length) {
    return {
      source: 'Orphanet / Orphadata (local en_product6.xml, CC-BY-4.0)',
      total: local.length,
      disorders: local.slice(0, 12).map((d) => ({
        orphaCode: d.orphaCode,
        name: d.name,
        associationType: d.associationType || '',
        status: d.status || '',
        inheritance: [],
        onset: [],
        url: d.url || `https://www.orpha.net/en/disease/detail/${d.orphaCode}`,
      })),
    };
  }
  const candidates = [...new Set([humanSymbol, ...(Array.isArray(aliases) ? aliases : [])].filter(Boolean))].slice(0, 3);
  let results = [];
  for (const sym of candidates) {
    try {
      const { data } = await fetchJSON(
        `https://api.orphadata.com/rd-associated-genes/genes/symbols/${encodeURIComponent(sym)}`,
        {},
        7500
      );
      if (Array.isArray(data?.data?.results) && data.data.results.length > 0) {
        results = data.data.results;
        break;
      }
    } catch {
      // try next alias
    }
  }
  if (!results.length) return null;

  let omimGeneId = '';
  for (const r of results) {
    const refs = r.DisorderGeneAssociation?.[0]?.Gene?.ExternalReference || [];
    const hit = refs.find((x) => x.Source === 'OMIM' && x.Reference);
    if (hit) { omimGeneId = String(hit.Reference); break; }
  }

  const top = results.slice(0, 5);
  const enriched = await Promise.all(
    top.map(async (r) => {
      const code = r.ORPHAcode;
      let inheritance = [];
      let onset = [];
      try {
        const { data: nh } = await fetchJSON(`https://api.orphadata.com/rd-natural_history/orphacodes/${code}`, {}, 5500);
        const res = nh?.data?.results || {};
        inheritance = Array.isArray(res.TypeOfInheritance) ? res.TypeOfInheritance.filter(Boolean) : [];
        onset = Array.isArray(res.AverageAgeOfOnset) ? res.AverageAgeOfOnset.filter(Boolean) : [];
      } catch {
        // optional enrichment
      }
      return {
        orphaCode: String(code || ''),
        name: r['Preferred term'] || '',
        url: r.OrphanetURL || (code ? `https://www.orpha.net/en/disease/detail/${code}` : ''),
        inheritance,
        onset,
      };
    })
  );

  const skipNoise = (v) => v && !/^(no data available|not applicable|unknown)$/i.test(v.trim());
  const allInheritance = [...new Set(enriched.flatMap((d) => d.inheritance).filter(skipNoise))].slice(0, 4);
  const allOnset = [...new Set(enriched.flatMap((d) => d.onset).filter(skipNoise))].slice(0, 4);

  return {
    total: results.length,
    omimGeneId,
    inheritance: allInheritance,
    onset: allOnset,
    disorders: enriched,
  };
}

// ─── Variant Parser (HGVS 1-letter or 3-letter) ───
const AA3_TO_1 = {
  ala: 'A', arg: 'R', asn: 'N', asp: 'D', cys: 'C', gln: 'Q', glu: 'E', gly: 'G',
  his: 'H', ile: 'I', leu: 'L', lys: 'K', met: 'M', phe: 'F', pro: 'P', ser: 'S',
  thr: 'T', trp: 'W', tyr: 'Y', val: 'V', ter: '*', stop: '*',
};

function numMax(v) {
  if (v == null) return null;
  const arr = Array.isArray(v) ? v : [v];
  const nums = arr.map((x) => Number(x)).filter((x) => Number.isFinite(x));
  return nums.length ? Math.max(...nums) : null;
}

function numMin(v) {
  if (v == null) return null;
  const arr = Array.isArray(v) ? v : [v];
  const nums = arr.map((x) => Number(x)).filter((x) => Number.isFinite(x));
  return nums.length ? Math.min(...nums) : null;
}

function pickPred(v, order = ['P', 'LP', 'D', 'A', 'B', 'LB', 'T', 'N']) {
  if (v == null) return '';
  const arr = (Array.isArray(v) ? v : [v]).map((x) => String(x || '').trim()).filter(Boolean);
  if (!arr.length) return '';
  arr.sort((a, b) => {
    const ia = order.indexOf(a);
    const ib = order.indexOf(b);
    return (ia === -1 ? 99 : ia) - (ib === -1 ? 99 : ib);
  });
  return arr[0];
}

async function fetchVariantScores(gene, variantStr, aliases = []) {
  const parsed = parseProteinVariant(variantStr);
  if (!parsed || !parsed.ref || !parsed.pos || !parsed.alt || parsed.alt.length !== 1 || parsed.alt === '*') {
    return null;
  }
  const cacheKey = `varscore:${gene.toLowerCase()}:${parsed.ref}${parsed.pos}${parsed.alt}`;
  const hit = getCache(cacheKey);
  if (hit !== null) return hit;

  const names = [...new Set([gene, ...aliases].filter((s) => s && /^[A-Za-z0-9-]+$/.test(s)))].slice(0, 4);
  const geneClause = names.length > 1 ? `(${names.join(' OR ')})` : names[0];
  const q = `dbnsfp.genename:${geneClause} AND dbnsfp.aa.ref:${parsed.ref} AND dbnsfp.aa.pos:${parsed.pos} AND dbnsfp.aa.alt:${parsed.alt}`;
  const fields = 'dbnsfp.revel,dbnsfp.alphamissense,dbnsfp.cadd,dbnsfp.sift,dbnsfp.polyphen2,dbnsfp.aa.ref,dbnsfp.aa.pos,dbnsfp.aa.alt,gnomad_exome.af,gnomad_genome.af,clinvar.rcv';
  const url = `https://myvariant.info/v1/query?q=${encodeURIComponent(q)}&assembly=hg38&fields=${fields}&size=3`;
  const { data } = await fetchJSON(url, {}, 8000);
  const h = data?.hits?.[0];
  if (!h) {
    setCache(cacheKey, false);
    return null;
  }
  const db = h.dbnsfp || {};
  const result = {
    hgvsGenomic: h._id || '',
    assembly: 'GRCh38',
    change: `p.${parsed.ref}${parsed.pos}${parsed.alt}`,
    alphaMissense: db.alphamissense ? {
      score: numMax(db.alphamissense.score),
      pred: pickPred(db.alphamissense.pred, ['P', 'LP', 'A', 'LB', 'B']),
    } : null,
    revel: db.revel ? { score: numMax(db.revel.score) } : null,
    cadd: db.cadd ? { phred: numMax(db.cadd.phred) } : null,
    sift: db.sift ? {
      score: numMin(db.sift.score),
      pred: pickPred(db.sift.pred, ['D', 'T']),
    } : null,
    polyphen2: db.polyphen2?.hdiv ? {
      score: numMax(db.polyphen2.hdiv.score),
      pred: pickPred(db.polyphen2.hdiv.pred, ['D', 'P', 'B']),
    } : null,
    gnomadExomeAf: typeof h.gnomad_exome?.af?.af === 'number' ? h.gnomad_exome.af.af : null,
    gnomadGenomeAf: typeof h.gnomad_genome?.af?.af === 'number' ? h.gnomad_genome.af.af : null,
    gnomadAf: (typeof h.gnomad_exome?.af?.af === 'number' || typeof h.gnomad_genome?.af?.af === 'number')
      ? Math.max(h.gnomad_exome?.af?.af || 0, h.gnomad_genome?.af?.af || 0)
      : null,
  };
  setCache(cacheKey, result);
  return result;
}

function parseProteinVariant(str) {
  if (!str) return null;
  const s = str.trim().replace(/^p\./i, '');
  // 3-letter format: Arg175His or Arg175Ter or Arg175*
  let m = s.match(/^([A-Za-z]{3})(\d+)([A-Za-z]{3}|\*|fs|del|dup)?$/);
  if (m) {
    const ref = AA3_TO_1[m[1].toLowerCase()];
    const alt = m[3] ? (AA3_TO_1[m[3].toLowerCase()] || (m[3] === '*' ? '*' : m[3])) : '';
    if (ref) return { raw: str.trim(), ref, pos: Number(m[2]), alt };
  }
  // 1-letter format: R175H, R3381*, R175
  m = s.match(/^([A-Za-z*])(\d+)([A-Za-z*]|fs|del|dup)?$/);
  if (m) {
    return {
      raw: str.trim(),
      ref: m[1].toUpperCase(),
      pos: Number(m[2]),
      alt: m[3] ? (m[3].length === 1 ? m[3].toUpperCase() : m[3]) : '',
    };
  }
  // Pure numeric position: 175
  m = s.match(/^(\d+)$/);
  if (m) return { raw: str.trim(), ref: '', pos: Number(m[1]), alt: '' };
  return null;
}

// ─── Shared Helpers for Zebrafish & Mouse Ortholog Resolution ───
function buildUnifiedOrthologs({ ensOrthologs, allianceList, speciesName, modKey, ensemblLookup, startingModel }) {
  const map = new Map();
  for (const h of ensOrthologs || []) {
    const ensId = h.target?.id || '';
    map.set(ensId, {
      ensemblId: ensId,
      proteinId: h.target?.protein_id || null,
      humanProteinId: h.source?.protein_id || null,
      modId: null,
      zfinId: null,
      mgiId: null,
      symbol: null,
      name: null,
      orthologyType: h.type || 'ortholog',
      percId: Number(h.source?.perc_id ?? 0),
      percIdTarget: Number(h.target?.perc_id ?? 0),
      percPos: Number(h.source?.perc_pos ?? 0),
      dnDs: h.dn_ds ?? null,
      alignSeqHuman: h.source?.align_seq || '',
      alignSeqTarget: h.target?.align_seq || '',
      alignmentSource: h.source?.align_seq ? 'Ensembl Compara' : null,
      allianceScore: null,
      allianceTotal: null,
      allianceMethods: [],
    });
  }
  const allianceMatches = (allianceList || []).filter((o) => o.species === speciesName);

  return Promise.all(
    [...map.values()].map(async (o) => {
      const mg = await ensemblLookup(o.ensemblId, false);
      if (mg) {
        const modId = mg[modKey] || null;
        o.modId = modId;
        o[modKey] = modId;
        o.symbol = mg.symbol;
        o.name = mg.name;
        o._mg = mg;
      }
      const match = allianceMatches.find((af) => af.id === o.modId || (o.symbol && af.symbol.toLowerCase() === o.symbol.toLowerCase()));
      if (match) {
        o.allianceScore = match.score;
        o.allianceTotal = match.totalMethods;
        o.allianceMethods = match.matchedMethods;
      }
      return o;
    })
  ).then(async (list) => {
    for (const af of allianceMatches) {
      const exists = list.some((o) => o.modId === af.id || (o.symbol && o.symbol.toLowerCase() === af.symbol.toLowerCase()));
      if (!exists) {
        const mg = await ensemblLookup(af.id, true);
        const modId = af.id || mg?.[modKey] || null;
        list.push({
          ensemblId: mg?.ensemblId || null,
          proteinId: mg?.ensemblProteins?.[0] || null,
          humanProteinId: null,
          modId,
          zfinId: modKey === 'zfinId' ? modId : null,
          mgiId: modKey === 'mgiId' ? modId : null,
          symbol: af.symbol || mg?.symbol || af.id,
          name: af.name || mg?.name || '',
          orthologyType: allianceMatches.length > 1 ? 'ortholog_one2many' : 'ortholog_one2one',
          percId: 0,
          percIdTarget: 0,
          percPos: 0,
          dnDs: null,
          alignSeqHuman: '',
          alignSeqTarget: '',
          alignmentSource: null,
          allianceScore: af.score,
          allianceTotal: af.totalMethods,
          allianceMethods: af.matchedMethods,
          _mg: mg,
        });
      }
    }
    if (!list.length && startingModel) {
      const modId = startingModel[modKey] || null;
      list.push({
        ensemblId: startingModel.ensemblId,
        proteinId: startingModel.ensemblProteins?.[0] || null,
        humanProteinId: null,
        modId,
        zfinId: modKey === 'zfinId' ? modId : null,
        mgiId: modKey === 'mgiId' ? modId : null,
        symbol: startingModel.symbol,
        name: startingModel.name,
        orthologyType: 'direct_query',
        percId: 0,
        percIdTarget: 0,
        percPos: 0,
        dnDs: null,
        alignSeqHuman: '',
        alignSeqTarget: '',
        alignmentSource: null,
        allianceScore: null,
        allianceTotal: null,
        allianceMethods: [],
        _mg: startingModel,
      });
    }
    list.sort((a, b) => {
      const scoreDiff = (b.allianceScore || 0) - (a.allianceScore || 0);
      if (scoreDiff !== 0) return scoreDiff;
      const idDiff = (b.percId || 0) - (a.percId || 0);
      if (idDiff !== 0) return idDiff;
      return (a.symbol || '').localeCompare(b.symbol || '');
    });
    return list;
  });
}

async function fetchModelBundle({ selectedOrtho, fallbackInfo, humanInfo, humanUniProt, speciesConfig, sources }) {
  if (!selectedOrtho) return null;
  const { key, label, taxid, speciesTerm, modKey, isMouse } = speciesConfig;
  const info = selectedOrtho._mg || fallbackInfo || null;
  const modId = selectedOrtho.modId || info?.[modKey] || null;
  const ensemblId = selectedOrtho.ensemblId || info?.ensemblId || null;
  const symbol = selectedOrtho.symbol || info?.symbol || '';

  const [uniProt, allianceSummary, allianceOrthAll, paralogs, alleles, phenotypes, models, expression, interactions, literature, impc] =
    await Promise.all([
      tracked(sources, `uniprot_${key}`, { label: `UniProt (${label})`, url: 'https://www.uniprot.org/' }, () =>
        symbol ? fetchUniProt(symbol, taxid) : Promise.resolve(null)
      ),
      modId ? fetchAllianceGeneSummary(modId).catch(() => null) : Promise.resolve(null),
      modId ? fetchAllianceOrthologs(modId).catch(() => []) : Promise.resolve([]),
      modId ? fetchAllianceParalogs(modId).catch(() => []) : Promise.resolve([]),
      modId ? fetchAllianceAlleles(modId, isMouse).catch(() => ({ total: 0, items: [] })) : Promise.resolve({ total: 0, items: [] }),
      modId ? fetchAlliancePhenotypes(modId).catch(() => ({ total: 0, items: [] })) : Promise.resolve({ total: 0, items: [] }),
      modId ? fetchAllianceModels(modId).catch(() => ({ total: 0, items: [] })) : Promise.resolve({ total: 0, items: [] }),
      tracked(sources, `bgee_${key}`, { label: `Bgee v2 (${label})`, url: 'https://www.bgee.org/' }, () =>
        ensemblId ? fetchBgeeExpression(ensemblId, taxid) : Promise.resolve(null)
      ),
      tracked(sources, `string_${key}`, { label: `STRING (${label})`, url: 'https://string-db.org/' }, () =>
        symbol ? fetchStringInteractions(symbol, taxid) : Promise.resolve([])
      ),
      tracked(sources, `pubmed_${key}`, { label: `PubMed (${label})`, url: 'https://pubmed.ncbi.nlm.nih.gov/' }, () =>
        fetchPubMedModel(symbol, humanInfo?.symbol, speciesTerm)
      ),
      isMouse
        ? tracked(sources, 'impc', { label: 'IMPC (mousephenotype.org)', url: 'https://www.mousephenotype.org/' }, () =>
            fetchIMPC(symbol, modId)
          )
        : Promise.resolve(null),
    ]);

  // AlphaFold structure summary for this model organism (uses UniProt accession)
  const [alphaFold, daniocell] = await Promise.all([
    uniProt?.accession ? fetchAlphaFold(uniProt.accession).catch(() => null) : Promise.resolve(null),
    !isMouse
      ? tracked(sources, 'daniocell', { label: 'Daniocell (scRNA-Seq)', url: 'https://daniocell.nichd.nih.gov/' }, () =>
          lookupDaniocell(symbol, info?.aliases || [])
        )
      : Promise.resolve(null),
  ]);

  // Alignment fallback via UniProt + banded global Needleman-Wunsch if Ensembl Compara omitted the pair
  if (!selectedOrtho.alignSeqHuman && humanUniProt?.sequence && uniProt?.sequence) {
    const aln = bandedAlign(humanUniProt.sequence, uniProt.sequence);
    if (aln) {
      selectedOrtho.alignSeqHuman = aln.alignA;
      selectedOrtho.alignSeqTarget = aln.alignB;
      selectedOrtho.percId = aln.percId;
      selectedOrtho.percIdTarget = aln.percIdTarget;
      selectedOrtho.alignmentSource = 'UniProt + Banded Global Alignment';
    }
  }

  const order = ['Homo sapiens', 'Mus musculus', 'Danio rerio', 'Rattus norvegicus', 'Xenopus tropicalis', 'Drosophila melanogaster', 'Caenorhabditis elegans', 'Saccharomyces cerevisiae'];
  const crossSpecies = (allianceOrthAll || []).sort((a, b) => {
    const ia = order.indexOf(a.species);
    const ib = order.indexOf(b.species);
    if (ia !== ib) return (ia === -1 ? 99 : ia) - (ib === -1 ? 99 : ib);
    return b.score - a.score;
  });

  const cleanUP = (u) => (u ? { ...u, sequence: undefined } : null);

  return {
    speciesKey: key,
    speciesLabel: label,
    taxid,
    symbol,
    name: info?.name || selectedOrtho.name || '',
    modId,
    zfinId: modKey === 'zfinId' ? modId : null,
    mgiId: modKey === 'mgiId' ? modId : null,
    ensemblId,
    entrezId: info?.entrezId || null,
    chromosome: info?.chromosome || allianceSummary?.chrom || null,
    start: info?.start || null,
    end: info?.end || null,
    strand: info?.strand || null,
    aliases: info?.aliases || [],
    summary: allianceSummary?.synopsis || info?.summary || '',
    go: info?.go || { BP: [], MF: [], CC: [] },
    orthology: {
      orthologyType: selectedOrtho.orthologyType,
      proteinId: selectedOrtho.proteinId || null,
      humanProteinId: selectedOrtho.humanProteinId || null,
      percId: selectedOrtho.percId,
      percIdTarget: selectedOrtho.percIdTarget,
      dnDs: selectedOrtho.dnDs,
      allianceScore: selectedOrtho.allianceScore,
      allianceTotal: selectedOrtho.allianceTotal,
      allianceMethods: selectedOrtho.allianceMethods,
      alignmentSource: selectedOrtho.alignmentSource,
      alignSeqHuman: selectedOrtho.alignSeqHuman || '',
      alignSeqTarget: selectedOrtho.alignSeqTarget || '',
      alignSeqFish: selectedOrtho.alignSeqTarget || '',
    },
    uniprot: cleanUP(uniProt),
    alphaFold,
    impc: impc || null,
    daniocell: daniocell || null,
    crossSpeciesOrthologs: crossSpecies,
    paralogs: paralogs || [],
    alleles: alleles || { total: 0, items: [] },
    phenotypes: phenotypes || { total: 0, items: [] },
    models: models || { total: 0, items: [] },
    expression: expression || { total: 0, calls: [] },
    interactions: interactions || [],
    literature: literature || { total: 0, items: [] },
  };
}

// ─── Signature Features: Maternal Flag, Ohnolog Diff, Rescue Length, Micro-MSA, Base-Editing/PAM, Partner Models ───
function computeMaternalFlag(daniocell, bgeeCalls = []) {
  let dcEarlyMean = 0;
  let dcEarlyPct = 0;
  let dcPeakMean = 0;
  let earlyStages = [];
  if (daniocell?.stages?.length) {
    daniocell.stages.forEach((st, i) => {
      const m = Number(daniocell.stageMean?.[i] || 0);
      const p = Number(daniocell.stagePct?.[i] || 0);
      if (m > dcPeakMean) dcPeakMean = m;
      if (/^(3-4|5-6)$/.test(String(st))) {
        earlyStages.push({ stage: `${st} hpf`, mean: m, pct: p });
        if (m > dcEarlyMean) dcEarlyMean = m;
        if (p > dcEarlyPct) dcEarlyPct = p;
      }
    });
  }
  const bgeeEarly = (bgeeCalls || []).filter((c) => /zygote|cleavage|blastula/i.test(c.stage || ''));
  const bgeeEarlyMax = bgeeEarly.reduce((mx, c) => Math.max(mx, Number(c.score || 0)), 0);
  const ratio = dcPeakMean > 0.05 ? dcEarlyMean / dcPeakMean : 0;
  const highMaternal = (dcEarlyPct >= 25 || (dcEarlyMean >= 0.3 && ratio >= 0.45) || bgeeEarlyMax >= 75);
  const modMaternal = !highMaternal && (dcEarlyPct >= 10 || bgeeEarlyMax >= 55);
  if (!highMaternal && !modMaternal) {
    return { level: 'low', label: 'Low maternal deposition', dcEarlyMean, dcEarlyPct, bgeeEarlyMax, earlyStages };
  }
  return {
    level: highMaternal ? 'high' : 'moderate',
    label: highMaternal ? 'High maternal mRNA risk' : 'Moderate maternal transcript',
    dcEarlyMean: Number(dcEarlyMean.toFixed(2)),
    dcEarlyPct: Number(dcEarlyPct.toFixed(1)),
    bgeeEarlyMax: Number(bgeeEarlyMax.toFixed(1)),
    earlyStages,
    note: highMaternal
      ? 'Strong maternal deposit (3–6 hpf / zygote–blastula) can mask zygotic null phenotypes in early embryos. Consider translation-blocking morpholino, maternal-zygotic (MZ) mutant, or F0 phenotyping past 3–4 dpf.'
      : 'Detectable early transcript may partially buffer early zygotic phenotypes. Monitor larvae through 4–5 dpf when maternal mRNA clears.',
  };
}

function computeRescueFeasibility(aaLen) {
  if (!aaLen) return null;
  const cdsKb = Number(((aaLen * 3) / 1000).toFixed(1));
  if (aaLen > 1800) {
    return {
      level: 'hard',
      aaLen,
      cdsKb,
      label: 'Oversized for mRNA rescue',
      note: `Coding length ~${cdsKb} kb (${aaLen} aa) exceeds typical zebrafish capped-mRNA injection limits (~5–6 kb). Prefer CRISPR knock-in, base editing, minigene, or F0 crispant + transgenic rescue.`,
    };
  }
  if (aaLen > 1200) {
    return {
      level: 'moderate',
      aaLen,
      cdsKb,
      label: 'Challenging mRNA length',
      note: `Coding length ~${cdsKb} kb (${aaLen} aa) is near upper in-vitro transcription efficiency limits. Optimize poly-A/cap1 synthesis or consider Tol2 plasmid/BAC rescue alongside knock-in.`,
    };
  }
  return {
    level: 'feasible',
    aaLen,
    cdsKb,
    label: 'mRNA rescue feasible',
    note: `Coding length ~${cdsKb} kb (${aaLen} aa) fits well inside standard zebrafish 1-cell human WT vs. mutant mRNA rescue assays.`,
  };
}

async function computeOhnologDiff(zfOrthologs) {
  if (!Array.isArray(zfOrthologs) || zfOrthologs.length < 2) return null;
  const a = zfOrthologs[0];
  const b = zfOrthologs[1];
  const [dcA, dcB] = await Promise.all([
    lookupDaniocell(a.symbol, a._mg?.aliases || []),
    lookupDaniocell(b.symbol, b._mg?.aliases || []),
  ]);
  if (!dcA && !dcB) return null;

  const mapCT = (dc) => {
    const m = new Map();
    for (const c of dc?.topCellTypes || []) m.set(c.name, c);
    return m;
  };
  const ctA = mapCT(dcA);
  const ctB = mapCT(dcB);
  const allNames = [...new Set([...ctA.keys(), ...ctB.keys()])];
  const cellTypes = allNames.map((name) => {
    const ca = ctA.get(name);
    const cb = ctB.get(name);
    const pa = ca?.pct || 0;
    const pb = cb?.pct || 0;
    return {
      name,
      tissue: ca?.tissue || cb?.tissue || '',
      aPct: pa,
      aMean: ca?.mean || 0,
      bPct: pb,
      bMean: cb?.mean || 0,
      diff: Number((pa - pb).toFixed(1)),
    };
  }).sort((x, y) => Math.max(y.aPct, y.bPct) - Math.max(x.aPct, x.bPct)).slice(0, 14);

  const shared = cellTypes.filter((c) => c.aPct >= 5 && c.bPct >= 5).length;
  const denom = Math.max(1, cellTypes.filter((c) => c.aPct >= 5 || c.bPct >= 5).length);
  const overlapPct = Math.round((shared / denom) * 100);
  const stages = dcA?.stages || dcB?.stages || [];

  let verdict = 'subfunctionalized';
  let verdictText = `${a.symbol} and ${b.symbol} show largely distinct cell-type expression (${overlapPct}% top-cell overlap). A single knockout of the disease-tissue ohnolog is often informative.`;
  if (overlapPct >= 60) {
    verdict = 'redundant';
    verdictText = `${a.symbol} and ${b.symbol} are strongly co-expressed (${overlapPct}% top-cell overlap). Consider double knockout / multiplexed F0 crispants to avoid genetic compensation.`;
  } else if (!dcB) {
    verdict = 'dominant';
    verdictText = `Only ${a.symbol} is detected in the Daniocell 2023 atlas (${b.symbol} undetected or below threshold). Single perturbation of ${a.symbol} is strongly favored.`;
  } else if (!dcA) {
    verdict = 'dominant';
    verdictText = `Only ${b.symbol} is detected in the Daniocell 2023 atlas (${a.symbol} undetected or below threshold). Consider switching to ${b.symbol}.`;
  }

  return {
    geneA: { symbol: a.symbol, zfinId: a.zfinId || null, percId: a.percId ? Number(a.percId.toFixed(1)) : null, found: Boolean(dcA), stageMean: dcA?.stageMean || [], stagePct: dcA?.stagePct || [] },
    geneB: { symbol: b.symbol, zfinId: b.zfinId || null, percId: b.percId ? Number(b.percId.toFixed(1)) : null, found: Boolean(dcB), stageMean: dcB?.stageMean || [], stagePct: dcB?.stagePct || [] },
    stages,
    cellTypes,
    overlapPct,
    verdict,
    verdictText,
  };
}

function projectToHumanAxis(alignH, alignT) {
  if (!alignH || !alignT) return '';
  const out = [];
  const len = Math.min(alignH.length, alignT.length);
  for (let i = 0; i < len; i++) {
    if (alignH[i] !== '-') out.push(alignT[i] || '-');
  }
  return out.join('');
}

async function fetchMicroMSA(humanEnsg, humanSymbol = '') {
  if (!humanEnsg) return null;
  const ck = `msa1:${humanEnsg}`;
  const hit = getCache(ck);
  if (hit !== null) return hit;

  const targets = [
    { code: 'Mmu', name: 'Mouse', sp: 'mus_musculus' },
    { code: 'Rno', name: 'Rat', sp: 'rattus_norvegicus' },
    { code: 'Xtr', name: 'Xenopus', sp: 'xenopus_tropicalis' },
    { code: 'Dre', name: 'Zebrafish', sp: 'danio_rerio' },
    { code: 'Dme', name: 'Drosophila', sp: 'drosophila_melanogaster' },
  ];
  const results = await Promise.allSettled(
    targets.map((t) =>
      fetchJSON(
        `https://rest.ensembl.org/homology/id/human/${encodeURIComponent(humanEnsg)}?target_species=${t.sp};type=orthologues;content-type=application/json`,
        {},
        8500
      )
    )
  );

  let humanSeq = '';
  const rows = [];
  results.forEach((res, idx) => {
    const t = targets[idx];
    if (res.status !== 'fulfilled') return;
    const homs = (res.value.data?.data?.[0]?.homologies || []).slice().sort((a, b) => (b.source?.perc_id || 0) - (a.source?.perc_id || 0));
    const h = homs[0];
    if (!h?.source?.align_seq || !h?.target?.align_seq) return;
    const hClean = h.source.align_seq.replace(/-/g, '');
    if (!humanSeq) humanSeq = hClean;
    // Project only if same canonical human sequence length as anchor
    const proj = projectToHumanAxis(h.source.align_seq, h.target.align_seq);
    if (proj.length === humanSeq.length) {
      rows.push({
        code: t.code,
        name: t.name,
        targetId: h.target?.id || '',
        percId: Number((h.source?.perc_id || 0).toFixed(1)),
        seq: proj,
      });
    }
  });

  if (!humanSeq || !rows.length) {
    setCache(ck, false);
    return null;
  }
  const out = {
    hLen: humanSeq.length,
    species: [{ code: 'Hsa', name: humanSymbol || 'Human', targetId: humanEnsg, percId: 100, seq: humanSeq }, ...rows],
  };
  setCache(ck, out);
  return out;
}

const GENETIC_CODE = {
  TTT:'F',TTC:'F',TTA:'L',TTG:'L',CTT:'L',CTC:'L',CTA:'L',CTG:'L',
  ATT:'I',ATC:'I',ATA:'I',ATG:'M',GTT:'V',GTC:'V',GTA:'V',GTG:'V',
  TCT:'S',TCC:'S',TCA:'S',TCG:'S',CCT:'P',CCC:'P',CCA:'P',CCG:'P',
  ACT:'T',ACC:'T',ACA:'T',ACG:'T',GCT:'A',GCC:'A',GCA:'A',GCG:'A',
  TAT:'Y',TAC:'Y',TAA:'*',TAG:'*',CAT:'H',CAC:'H',CAA:'Q',CAG:'Q',
  AAT:'N',AAC:'N',AAA:'K',AAG:'K',GAT:'D',GAC:'D',GAA:'E',GAG:'E',
  TGT:'C',TGC:'C',TGA:'*',TGG:'W',CGT:'R',CGC:'R',CGA:'R',CGG:'R',
  AGT:'S',AGC:'S',AGA:'R',AGG:'R',GGT:'G',GGC:'G',GGA:'G',GGG:'G',
};

function revComp(s) {
  const m = { A:'T', T:'A', C:'G', G:'C', N:'N' };
  return s.split('').reverse().map((c) => m[c] || c).join('');
}

async function fetchCdsFromEnsemblProteinOrTx(txId, protId) {
  try {
    let targetTx = txId || '';
    if (!targetTx && protId) {
      const lk = await fetchJSON(`https://rest.ensembl.org/lookup/id/${encodeURIComponent(protId)}?content-type=application/json`, {}, 7000);
      targetTx = lk.data?.Parent || '';
    }
    if (!targetTx) return '';
    const res = await fetchJSON(`https://rest.ensembl.org/sequence/id/${encodeURIComponent(targetTx)}?type=cds;content-type=application/json`, {}, 7500);
    return (res.data?.seq || '').toUpperCase();
  } catch {
    return '';
  }
}

async function fetchGenomicVariantContext(ensemblSpecies, txId, protId, aaPos, flank = 35) {
  const pos = Number(aaPos || 0);
  if (!ensemblSpecies || (!txId && !protId) || pos < 1) return null;
  try {
    let targetTx = txId || '';
    if (!targetTx && protId) {
      const lk = await fetchJSON(`https://rest.ensembl.org/lookup/id/${encodeURIComponent(protId)}?content-type=application/json`, {}, 7000);
      targetTx = lk.data?.Parent || '';
    }
    if (!targetTx) return null;
    const c1 = (pos - 1) * 3 + 1;
    const c2 = pos * 3;
    const [cdsRes, mapRes] = await Promise.all([
      fetchJSON(`https://rest.ensembl.org/sequence/id/${encodeURIComponent(targetTx)}?type=cds;content-type=application/json`, {}, 7500),
      fetchJSON(`https://rest.ensembl.org/map/cds/${encodeURIComponent(targetTx)}/${c1}..${c2}?content-type=application/json`, {}, 7500),
    ]);
    const cds = (cdsRes.data?.seq || '').toUpperCase().replace(/[^ACGT]/g, '');
    const mappings = mapRes.data?.mappings || [];
    if (!cds || c2 > cds.length || !mappings.length) return null;

    const mp = mappings[0];
    const txStrand = Number(mp.strand) === -1 ? -1 : 1;
    const chrom = mp.seq_region_name;
    const assembly = mp.assembly_name || '';
    // Map genomic window centered on the codon in 5'→3' coding orientation
    const gWinStart = mp.start - flank;
    const gWinEnd = mp.end + flank;
    const regRes = await fetchJSON(
      `https://rest.ensembl.org/sequence/region/${encodeURIComponent(ensemblSpecies)}/${encodeURIComponent(chrom)}:${gWinStart}..${gWinEnd}:${txStrand}?content-type=application/json`,
      {},
      7500
    );
    const genomicSeq = (regRes.data?.seq || '').toUpperCase().replace(/[^ACGT]/g, '');
    if (genomicSeq.length < flank * 2 + 3) return null;

    // Exact codon start index inside genomicSeq (always `flank` in coding 5'→3' orientation)
    const codonOffsetInWin = txStrand === 1
      ? (mp.start - gWinStart)
      : (gWinEnd - mp.end);
    const wtCodon = cds.slice(c1 - 1, c2);
    const splitCodon = mappings.length > 1;
    // Build exonic mask by extending outward from the codon while matching CDS
    const isExonic = new Array(genomicSeq.length).fill(false);
    if (!splitCodon && genomicSeq.slice(codonOffsetInWin, codonOffsetInWin + 3) === wtCodon) {
      isExonic[codonOffsetInWin] = true;
      isExonic[codonOffsetInWin + 1] = true;
      isExonic[codonOffsetInWin + 2] = true;
      for (let d = 1; d <= flank; d++) {
        const gIdx = codonOffsetInWin - d;
        const cIdx = (c1 - 1) - d;
        if (gIdx >= 0 && cIdx >= 0 && genomicSeq[gIdx] === cds[cIdx]) isExonic[gIdx] = true;
        else break;
      }
      for (let d = 1; d <= flank; d++) {
        const gIdx = codonOffsetInWin + 2 + d;
        const cIdx = (c2 - 1) + d;
        if (gIdx < genomicSeq.length && cIdx < cds.length && genomicSeq[gIdx] === cds[cIdx]) isExonic[gIdx] = true;
        else break;
      }
    }

    return {
      cds,
      txId: targetTx,
      chrom,
      assembly,
      txStrand,
      gWinStart,
      gWinEnd,
      genomicSeq,
      codonOffsetInWin,
      cdsCodonStart: c1 - 1,
      wtCodon,
      splitCodon,
      isExonic,
    };
  } catch {
    return null;
  }
}

function analyzeBaseEditingWindow(cds, aaPos, altAA, speciesLabel) {
  if (!cds || !aaPos || aaPos < 1 || aaPos * 3 > cds.length) return null;
  const cStart = (aaPos - 1) * 3;
  const wtCodon = cds.slice(cStart, cStart + 3);
  const wtAA = GENETIC_CODE[wtCodon] || '?';
  const winStart = Math.max(0, cStart - 27);
  const winEnd = Math.min(cds.length, cStart + 30);
  const windowSeq = cds.slice(winStart, winEnd);
  const codonRelStart = cStart - winStart;

  // Scan NGG and NG PAM sites on + and - strands whose editing window (positions 4..8 from PAM-distal 20nt) overlaps the codon
  const pams = [];
  for (let p = 0; p <= windowSeq.length - 3; p++) {
    const tri = windowSeq.slice(p, p + 3);
    // Plus strand: protospacer is [p-20..p-1], editing window is [p-17..p-13] (pos 4..8)
    if (/^[ATCG]GG$/.test(tri)) {
      const edStart = p - 17;
      const edEnd = p - 12;
      const overlapsCodon = edEnd > codonRelStart && edStart < codonRelStart + 3;
      if (overlapsCodon) pams.push({ strand: '+', pam: tri, type: 'NGG (SpCas9)', pos: p });
    } else if (/^[ATCG]G$/.test(tri.slice(0, 2))) {
      const edStart = p - 17;
      const edEnd = p - 12;
      const overlapsCodon = edEnd > codonRelStart && edStart < codonRelStart + 3;
      if (overlapsCodon) pams.push({ strand: '+', pam: tri.slice(0, 2), type: 'NG (SpRY/NG)', pos: p });
    }
    // Minus strand: PAM CCN at [p..p+2], protospacer is [p+3..p+22], editing window [p+15..p+19]
    if (/^CC[ATCG]$/.test(tri)) {
      const edStart = p + 15;
      const edEnd = p + 20;
      const overlapsCodon = edEnd > codonRelStart && edStart < codonRelStart + 3;
      if (overlapsCodon) pams.push({ strand: '-', pam: tri, type: 'CCN (SpCas9)', pos: p });
    } else if (/^C[ATCG]$/.test(tri.slice(0, 2))) {
      const edStart = p + 15;
      const edEnd = p + 20;
      const overlapsCodon = edEnd > codonRelStart && edStart < codonRelStart + 3;
      if (overlapsCodon) pams.push({ strand: '-', pam: tri.slice(0, 2), type: 'CN (SpRY/NG)', pos: p });
    }
  }

  // Determine exact single-nt editability for target altAA
  const editOptions = [];
  if (altAA && altAA.length === 1) {
    for (const [cod, aa] of Object.entries(GENETIC_CODE)) {
      if (aa !== altAA) continue;
      let diffs = [];
      for (let i = 0; i < 3; i++) {
        if (cod[i] !== wtCodon[i]) diffs.push({ idx: i, from: wtCodon[i], to: cod[i] });
      }
      if (diffs.length === 1) {
        const d = diffs[0];
        const pair = `${d.from}>${d.to}`;
        const editor = (pair === 'C>T' || pair === 'G>A') ? 'CBE (C→T / G→A)'
          : (pair === 'A>G' || pair === 'T>C') ? 'ABE (A→G / T→C)'
          : 'Prime / HDR';
        editOptions.push({ mutCodon: cod, sub: pair, posInCodon: d.idx + 1, editor });
      }
    }
  }
  const bestEdit = editOptions.find((e) => e.editor.startsWith('ABE') || e.editor.startsWith('CBE')) || editOptions[0] || { mutCodon: '', sub: '', posInCodon: 0, editor: 'Prime / HDR' };
  const hasNGG = pams.some((p) => p.type.includes('SpCas9'));
  const hasNG = pams.some((p) => p.type.includes('SpRY'));

  return {
    species: speciesLabel,
    aaPos,
    wtCodon,
    wtAA,
    altAA: altAA || '',
    windowSeq,
    codonRelStart,
    bestEdit,
    hasNGG,
    hasNG,
    pamCount: pams.length,
    nggCount: pams.filter((p) => p.type.includes('SpCas9')).length,
    strategy: (bestEdit.editor.startsWith('ABE') || bestEdit.editor.startsWith('CBE')) && hasNGG
      ? `${bestEdit.editor.split(' ')[0]} + NGG Cas9`
      : (bestEdit.editor.startsWith('ABE') || bestEdit.editor.startsWith('CBE')) && hasNG
      ? `${bestEdit.editor.split(' ')[0]} + NG/SpRY`
      : hasNGG
      ? 'Prime Edit / HDR (NGG PAM available)'
      : 'HDR / Prime Edit (SpRY PAM)',
  };
}

// ─── Lin et al. 2025 (NAR, PMC11915512) F0 Crispant Guide Designer ───
const LIN_T7_PREFIX = 'ttaatacgactcactata';
const LIN_T7_SUFFIX = 'gttttagagctagaa';

function designLin2025F0Guides(cds, domStartAa, domEndAa, domName = 'Functional domain', speciesLabel = 'Zebrafish', geneSymbol = '') {
  const seq = String(cds || '').toUpperCase().replace(/[^ACGT]/g, '');
  const totalAa = Math.floor(seq.length / 3);
  if (seq.length < 60 || totalAa < 20) return null;

  const hasDomain = Number(domStartAa) >= 1 && Number(domEndAa) > Number(domStartAa);
  const dStart = hasDomain ? Math.max(1, Math.min(totalAa - 5, Number(domStartAa))) : 1;
  const dEnd = hasDomain ? Math.max(dStart + 5, Math.min(totalAa, Number(domEndAa))) : Math.min(totalAa, Math.max(30, Math.floor(totalAa * 0.5)));
  const halfEnd = dStart + Math.floor((dEnd - dStart) / 2);
  const cdsEndCutoff = Math.floor(totalAa * 0.85);

  const ntStart = (dStart - 1) * 3;
  const ntHalfEnd = Math.min(seq.length, halfEnd * 3);
  const ntFullEnd = Math.min(seq.length, dEnd * 3);

  const candidates = [];
  const rcSeq = (s) => s.split('').reverse().map((c) => ({ A: 'T', T: 'A', G: 'C', C: 'G' }[c] || 'N')).join('');

  // Forward strand: 20-nt spacer followed by NGG (index i..i+22)
  for (let i = Math.max(0, ntStart - 10); i <= Math.min(seq.length - 23, ntFullEnd - 3); i++) {
    const pam = seq.slice(i + 20, i + 23);
    if (pam[1] === 'G' && pam[2] === 'G') {
      const cutNt = i + 17;
      const cutAa = Math.floor(cutNt / 3) + 1;
      if (cutAa < dStart || cutAa > dEnd) continue;
      candidates.push({ strand: '+', spacer: seq.slice(i, i + 20), pam, cutNt, cutAa });
    }
  }
  // Reverse strand: CCN followed by 20-nt reverse-complement spacer (index i..i+22)
  for (let i = Math.max(0, ntStart - 10); i <= Math.min(seq.length - 23, ntFullEnd - 3); i++) {
    const rcPam = seq.slice(i, i + 3);
    if (rcPam[0] === 'C' && rcPam[1] === 'C') {
      const cutNt = i + 6;
      const cutAa = Math.floor(cutNt / 3) + 1;
      if (cutAa < dStart || cutAa > dEnd) continue;
      candidates.push({ strand: '-', spacer: rcSeq(seq.slice(i + 3, i + 23)), pam: rcSeq(rcPam), cutNt, cutAa });
    }
  }

  const scored = candidates.map((c) => {
    const sp = c.spacer;
    const gc = Math.round(((sp.match(/[GC]/g) || []).length / 20) * 100);
    const hasPolyT = /TTTT/.test(sp);
    const near3pEnd = c.cutAa > cdsEndCutoff;
    const inFirstHalf = c.cutAa <= halfEnd;
    const t7Start = sp.slice(0, 2);
    const t7Tier = t7Start === 'GG' ? 'GG (Optimal T7)' : (t7Start[0] === 'G' || t7Start[1] === 'G') ? `${t7Start} (Good T7)` : `${t7Start} (Synthetic preferred)`;
    const t7Score = t7Start === 'GG' ? 20 : (t7Start[0] === 'G' || t7Start[1] === 'G') ? 12 : 0;

    let score = 0;
    const reasons = [];
    if (inFirstHalf) { score += 40; reasons.push('First-half domain'); }
    else { score += 15; reasons.push('Second-half domain'); }
    score += t7Score;
    if (gc >= 40 && gc <= 65) { score += 15; reasons.push(`GC ${gc}%`); }
    else if (gc >= 35 && gc <= 70) { score += 7; }
    if (!hasPolyT) { score += 10; } else { score -= 25; reasons.push('Poly-T tract'); }
    if (near3pEnd) { score -= 20; reasons.push('Near 3′ CDS end'); }
    else { score += 10; }
    // Small bonus for G at pos 20 (often favors Cas9 cleavage)
    if (sp[19] === 'G') score += 5;

    return {
      ...c,
      gcPct: gc,
      hasPolyT,
      near3pEnd,
      inFirstHalf,
      t7Tier,
      linScore: Math.max(0, Math.min(100, score)),
      t7Oligo: `${LIN_T7_PREFIX}${sp.toLowerCase()}${LIN_T7_SUFFIX}`,
      reasons,
    };
  });

  scored.sort((a, b) => b.linScore - a.linScore || (a.inFirstHalf === b.inFirstHalf ? a.cutAa - b.cutAa : a.inFirstHalf ? -1 : 1));
  const topGuides = scored.slice(0, 6);

  // Pick optimal 2-guide pair with cut-site spacing >= 100 bp (per Lin et al. 2025 rx3/slc45a2 finding)
  let recommendedPair = null;
  for (let i = 0; i < Math.min(12, scored.length); i++) {
    for (let j = i + 1; j < Math.min(20, scored.length); j++) {
      const dist = Math.abs(scored[i].cutNt - scored[j].cutNt);
      if (dist >= 100) {
        recommendedPair = {
          guide1: scored[i],
          guide2: scored[j],
          distanceBp: dist,
          bothFirstHalf: scored[i].inFirstHalf && scored[j].inFirstHalf,
        };
        break;
      }
    }
    if (recommendedPair) break;
  }

  // First-half domain CDS FASTA for 1-click CRISPOR handoff (Lindel > 75 / FORECasT > 70 / off-targets)
  const fastaSeq = seq.slice(Math.max(0, ntStart - 15), Math.min(seq.length, ntHalfEnd + 15));
  const fastaHeader = `>${geneSymbol || speciesLabel}_first_half_${String(domName).replace(/\s+/g, '_')}_aa${dStart}-${halfEnd}`;

  return {
    species: speciesLabel,
    domainName: hasDomain ? domName : 'N-terminal 50% CDS (no domain mapped)',
    hasAnnotatedDomain: hasDomain,
    domainStartAa: dStart,
    domainEndAa: dEnd,
    firstHalfEndAa: halfEnd,
    totalAa,
    totalCandidates: scored.length,
    firstHalfCandidates: scored.filter((g) => g.inFirstHalf).length,
    topGuides,
    recommendedPair,
    crisporFasta: `${fastaHeader}\n${fastaSeq}`,
  };
}

// ─── Precomputed Zebrafish GRCz12tu F0 Crispant DB (Lin et al. 2025 + shendurelab/Lindel) ───
const F0_DB_DIR = path.join(__dirname, 'data', 'f0_db');
const f0ShardCache = new Map();
let f0MetaCache = null;

async function loadF0DbMeta() {
  if (f0MetaCache) return f0MetaCache;
  try {
    f0MetaCache = JSON.parse(await fs.readFile(path.join(F0_DB_DIR, 'meta.json'), 'utf-8'));
    return f0MetaCache;
  } catch {
    return null;
  }
}

async function loadPrecomputedF0Guides(symbol) {
  const key = String(symbol || '').trim().toLowerCase();
  if (!key) return null;
  const bucket = /^[a-z0-9]/.test(key) ? key[0] : '_';
  let shard = f0ShardCache.get(bucket);
  if (!shard) {
    const base = path.join(F0_DB_DIR, `g_${bucket}.json`);
    try {
      shard = JSON.parse(await fs.readFile(base, 'utf-8'));
    } catch {
      try {
        const gz = await fs.readFile(`${base}.gz`);
        shard = JSON.parse((await gunzipAsync(gz)).toString('utf-8'));
      } catch {
        shard = {};
      }
    }
    f0ShardCache.set(bucket, shard);
  }
  const rec = shard[key];
  if (!rec || !Array.isArray(rec.guides) || !rec.guides.length) return null;

  const meta = await loadF0DbMeta();
  const t7Label = (tier) => {
    const t = String(tier || '');
    if (t === 'GG') return 'GG (Optimal T7)';
    if (t.includes('G')) return `${t} (Good T7)`;
    return `${t} (Synthetic preferred)`;
  };
  const topGuides = rec.guides.map((g) => ({
    strand: g.strand,
    spacer: g.spacer,
    pam: g.pam,
    chrom: g.chrom,
    cutNt: g.cut_pos,
    cutAa: g.aa_pos,
    gcPct: g.gc_pct,
    hasPolyT: Boolean(g.has_polyt),
    near3pEnd: false,
    inFirstHalf: Boolean(g.in_first_half),
    t7Tier: t7Label(g.t7_tier),
    linScore: g.score,
    lindelScore: g.lindel_score ?? null,
    lindelPass: Boolean(g.lindel_pass),
    exactChrHits: g.exact_chr_hits ?? null,
    t7Oligo: g.t7_oligo,
    context60bp: g.context_60bp || '',
    reasons: [
      g.in_first_half ? 'First-half domain' : 'Second-half domain',
      g.lindel_score != null ? `Lindel ${g.lindel_score}` : null,
      g.exact_chr_hits === 1 ? 'Unique chr hit' : null,
    ].filter(Boolean),
  }));

  let recommendedPair = null;
  if (rec.pair) {
    const g1 = topGuides.find((g) => g.spacer === rec.pair.g1) || { spacer: rec.pair.g1, cutAa: null, cutNt: rec.pair.g1_pos, lindelScore: rec.pair.g1_lindel };
    const g2 = topGuides.find((g) => g.spacer === rec.pair.g2) || { spacer: rec.pair.g2, cutAa: null, cutNt: rec.pair.g2_pos, lindelScore: rec.pair.g2_lindel };
    recommendedPair = {
      guide1: g1,
      guide2: g2,
      distanceBp: rec.pair.spacing_bp,
      bothFirstHalf: Boolean(rec.pair.both_first_half),
      bothLindel75: Boolean(rec.pair.both_lindel_75),
    };
  }

  const dStart = Array.isArray(rec.domain_range) ? rec.domain_range[0] : 1;
  const dEnd = Array.isArray(rec.domain_range) ? rec.domain_range[1] : rec.total_aa;
  const fastaBlocks = topGuides.slice(0, 4)
    .filter((g) => g.context60bp)
    .map((g, idx) => `>${rec.symbol}_g${idx + 1}_${g.chrom}:${g.cutNt}_Lindel${g.lindelScore ?? 'NA'}\n${g.context60bp}`)
    .join('\n');

  // Ensure deterministic ordering by composite Lin Score (with Lindel tie-break)
  if (Array.isArray(topGuides)) {
    topGuides.sort((a, b) => (Number(b.linScore || 0) - Number(a.linScore || 0)) || (Number(b.lindelScore || 0) - Number(a.lindelScore || 0)));
  }
  const rawPr = rec.top1_primers || null;
  let checkedPrimers = rawPr;
  if (rawPr && rawPr.fwd_tm != null && rawPr.rev_tm != null) {
    const fTm = Number(rawPr.fwd_tm);
    const rTm = Number(rawPr.rev_tm);
    const dTm = Math.abs(fTm - rTm);
    const lowTm = fTm < 55 || rTm < 55;
    const highDelta = dTm > 5;
    if (lowTm || highDelta) {
      // Attempt to SOLVE automatically using local GRCz12tu CDS (150–400 bp, Tm 56–65°C, ΔTm ≤ 4°C)
      let solved = null;
      try {
        const cdsRec = await loadLocalZfCds(rec.symbol);
        const targetGuide = recommendedPair?.guide1 || topGuides[0] || null;
        const targetSp = targetGuide?.spacer || '';
        const targetCutAa = targetGuide?.cutAa || 0;
        if (cdsRec?.cds && (targetSp || targetCutAa)) {
          solved = redesignCdsFlankingPrimers(cdsRec.cds, targetSp, targetCutAa);
        }
      } catch { /* fall through to warning */ }
      if (solved) {
        checkedPrimers = solved;
      } else {
        checkedPrimers = {
          ...rawPr,
          delta_tm: Math.round(dTm * 10) / 10,
          primerQuality: 'unusable_tm',
          primerWarning: `Do not order as-is: ${lowTm ? `Tm < 55°C (Fwd ${fTm}°C / Rev ${rTm}°C)` : ''}${lowTm && highDelta ? ' · ' : ''}${highDelta ? `ΔTm ${dTm.toFixed(1)}°C > 5°C` : ''}. No valid CDS-only pair found in 150–400 bp — design genomic flanking primers in Primer3.`,
        };
      }
    } else {
      checkedPrimers = {
        ...rawPr,
        delta_tm: Math.round(dTm * 10) / 10,
        primerQuality: 'ok',
        primerWarning: null,
      };
    }
  }

  return {
    species: 'Zebrafish',
    symbol: rec.symbol,
    txId: rec.tx_id,
    chrom: rec.chrom,
    precomputed: true,
    assembly: meta?.assembly || 'GRCz12tu (GCF_049306965.2)',
    lindelEnabled: true,
    domainName: rec.domain_name || 'N-terminal CDS (domain proxy)',
    hasAnnotatedDomain: Boolean(rec.has_domain),
    domainStartAa: dStart,
    domainEndAa: dEnd,
    firstHalfEndAa: rec.first_half_end,
    totalAa: rec.total_aa,
    totalCandidates: rec.total_candidates,
    firstHalfCandidates: rec.first_half_candidates,
    topGuides,
    recommendedPair,
    top1Primers: checkedPrimers,
    crisporFasta: fastaBlocks || `>${rec.symbol}_GRCz12tu\n${topGuides[0].spacer}${topGuides[0].pam}`,
  };
}

// ─── Local Gzipped Zebrafish CDS Store (GRCz12tu) + pCS2+ SP6 Rescue Cloning Designer ───
const ZF_CDS_DIR = path.join(__dirname, 'data', 'zf_cds');
const zfCdsShardCache = new Map();

async function loadLocalZfCds(symbol) {
  const key = String(symbol || '').trim().toLowerCase();
  if (!key) return null;
  const bucket = /^[a-z0-9]/.test(key) ? key[0] : '_';
  let shard = zfCdsShardCache.get(bucket);
  if (!shard) {
    try {
      const gz = await fs.readFile(path.join(ZF_CDS_DIR, `cds_${bucket}.json.gz`));
      const raw = (await gunzipAsync(gz)).toString('utf-8');
      shard = JSON.parse(raw);
    } catch {
      shard = {};
    }
    zfCdsShardCache.set(bucket, shard);
  }
  const rec = shard[key];
  if (!rec || !rec.s) return null;
  return { symbol: key, txId: rec.tx, chrom: rec.chr, cds: rec.s.toUpperCase(), source: 'local_GRCz12tu' };
}

function redesignCdsFlankingPrimers(cds, spacer, cutAa = 0) {
  const seq = String(cds || '').toUpperCase();
  const sp = String(spacer || '').toUpperCase();
  if (seq.length < 180) return null;
  let cutIdx = sp.length >= 18 ? seq.indexOf(sp) : -1;
  let anchorMode = 'exact_spacer';
  if (cutIdx !== -1) cutIdx += Math.max(0, sp.length - 3);
  else if (sp.length >= 18) {
    const rc = revComp(sp);
    const ri = seq.indexOf(rc);
    if (ri !== -1) {
      cutIdx = ri + 3;
    } else if (cutAa > 0) {
      cutIdx = Math.min(seq.length - 60, Math.max(30, cutAa * 3));
      anchorMode = 'aa_pos_cdna';
    } else {
      return null;
    }
  } else if (cutAa > 0) {
    cutIdx = Math.min(seq.length - 60, Math.max(30, cutAa * 3));
    anchorMode = 'aa_pos_cdna';
  } else {
    return null;
  }
  const gcPct = (s) => Math.round((([...s].filter((c) => c === 'G' || c === 'C').length) / s.length) * 1000) / 10;
  const pickCands = (start, end) => {
    const lo = Math.max(0, start);
    const hi = Math.min(seq.length, end);
    const cands = [];
    for (let pos = lo; pos < hi - 18; pos += 2) {
      for (const len of [20, 22, 19, 21, 23, 24, 18]) {
        if (pos + len > hi) continue;
        const sub = seq.slice(pos, pos + len);
        if (/AAAA|TTTT|CCCC|GGGG/.test(sub)) continue;
        const tm = calcOligoTm(sub);
        const gc = gcPct(sub);
        if (tm < 56 || tm > 65 || gc < 38 || gc > 65) continue;
        const penalty = Math.abs(tm - 60) * 2 + Math.abs(gc - 52) * 0.15;
        cands.push({ pos, len, seq: sub, tm, gc, penalty });
      }
    }
    cands.sort((a, b) => a.penalty - b.penalty);
    return cands.slice(0, 18);
  };
  const fwdCands = pickCands(cutIdx - 220, Math.max(25, cutIdx - 20));
  const revCands = pickCands(cutIdx + 30, cutIdx + 280);
  let best = null;
  for (const f of fwdCands) {
    for (const r of revCands) {
      const amp = (r.pos + r.len) - f.pos;
      if (amp < 150 || amp > 400) continue;
      const dTm = Math.abs(f.tm - r.tm);
      if (dTm > 4.0) continue;
      const score = f.penalty + r.penalty + dTm * 2.5 + Math.abs(amp - 240) * 0.02;
      if (!best || score < best.score) best = { f, r, amp, dTm, score };
    }
  }
  if (!best) return null;
  const revSeq = revComp(best.r.seq);
  return {
    fwd: best.f.seq,
    fwd_gc: best.f.gc,
    fwd_tm: best.f.tm,
    m13_fwd: `TGTAAAACGACGGCCAGT${best.f.seq}`,
    rev: revSeq,
    rev_gc: best.r.gc,
    rev_tm: best.r.tm,
    delta_tm: Math.round(best.dTm * 10) / 10,
    amplicon_bp: best.amp,
    primerQuality: 'ok',
    redesigned: true,
    anchorMode,
    source: anchorMode === 'exact_spacer' ? 'GRCz12tu_CDS_auto_redesigned' : 'GRCz12tu_CDS_aa_anchored_cDNA',
    primerWarning: null,
  };
}

const PCS2_VECTOR_LENGTH = 4104;
const PCS2_SP6_POS = 34; // ATTTAGGTGACACTATAG
const PCS2_MCS = [
  { name: 'BamHI', seq: 'GGATCC', pos: 78,  type: '5′ sticky', clamp: 'GAGA', preferred: 5 },
  { name: 'ClaI',  seq: 'ATCGAT', pos: 85,  type: '5′ sticky', clamp: 'GAGA', preferred: 0 },
  { name: 'EcoRI', seq: 'GAATTC', pos: 93,  type: '5′ sticky', clamp: 'GAGA', preferred: 0 },
  { name: 'StuI',  seq: 'AGGCCT', pos: 100, type: 'blunt',     clamp: 'GAGA', preferred: 0 },
  { name: 'XhoI',  seq: 'CTCGAG', pos: 106, type: '5′ sticky', clamp: 'GAGA', preferred: 0 },
  { name: 'XbaI',  seq: 'TCTAGA', pos: 114, type: '5′ sticky', clamp: 'GAGA', preferred: 3 },
  { name: 'PstI',  seq: 'CTGCAG', pos: 122, type: '3′ sticky', clamp: 'GAGA', preferred: 0 },
  { name: 'SnaBI', seq: 'TACGTA', pos: 146, type: 'blunt',     clamp: 'GAGA', preferred: 0 },
];
const PCS2_LINEARIZERS = [
  { name: 'NotI', seq: 'GCGGCCGC', pos: 353 },
  { name: 'ApaI', seq: 'GGGCCC',   pos: 375 },
  { name: 'KpnI', seq: 'GGTACC',   pos: 381 },
];

function countPcs2Site(seq, motif) {
  let n = 0;
  let idx = 0;
  while ((idx = seq.indexOf(motif, idx)) !== -1) {
    n++;
    idx += 1;
  }
  return n;
}

function calcOligoTm(seq) {
  const s = String(seq || '').toUpperCase().replace(/[^ACGT]/g, '');
  if (!s.length) return 0;
  const gc = (s.match(/[GC]/g) || []).length;
  return Number((64.9 + (41 * (gc - 16.4)) / s.length).toFixed(1));
}

function calcGcPct(seq) {
  const s = String(seq || '').toUpperCase().replace(/[^ACGT]/g, '');
  if (!s.length) return 0;
  return Math.round(((s.match(/[GC]/g) || []).length / s.length) * 100);
}

function tuneAnnealingSeq(seq, targetTm = 60, minLen = 18, maxLen = 28) {
  let best = seq.slice(0, minLen);
  let bestDiff = Math.abs(calcOligoTm(best) - targetTm);
  for (let len = minLen; len <= Math.min(maxLen, seq.length); len++) {
    const sub = seq.slice(0, len);
    const diff = Math.abs(calcOligoTm(sub) - targetTm);
    if (diff < bestDiff) { best = sub; bestDiff = diff; }
  }
  return best;
}

function designPcs2Primers(cdsRaw, meta = {}) {
  const cds = String(cdsRaw || '').toUpperCase().replace(/[^ACGT]/g, '');
  if (cds.length < 60) return null;
  const rcBase = (b) => ({ A: 'T', T: 'A', G: 'C', C: 'G' }[b] || 'N');
  const rcStr = (s) => s.split('').reverse().map(rcBase).join('');

  const mcsStatus = PCS2_MCS.map((e) => ({
    name: e.name,
    seq: e.seq,
    pos: e.pos,
    type: e.type,
    cutsInCds: countPcs2Site(cds, e.seq),
    uniqueForCloning: countPcs2Site(cds, e.seq) === 0,
  }));

  const free = mcsStatus.filter((e) => e.cutsInCds === 0);
  // Choose best 5'→3' pair: strictly prefer BamHI + XbaI if both are free!
  let site5 = null;
  let site3 = null;
  const bamFree = free.find((e) => e.name === 'BamHI');
  const xbaFree = free.find((e) => e.name === 'XbaI');
  if (bamFree && xbaFree) {
    site5 = bamFree;
    site3 = xbaFree;
  } else {
    const pairs = [];
    for (let i = 0; i < free.length; i++) {
      for (let j = i + 1; j < free.length; j++) {
        const a = free[i];
        const b = free[j];
        if (a.pos >= b.pos) continue;
        let score = 0;
        if (a.name === 'BamHI') score += 50;
        if (b.name === 'XbaI') score += 50;
        if (a.type.includes('sticky')) score += 15;
        if (b.type.includes('sticky')) score += 15;
        if (a.name === 'EcoRI' || a.name === 'ClaI' || a.name === 'XhoI') score += 6;
        if (b.name === 'XhoI' || b.name === 'EcoRI' || b.name === 'PstI') score += 6;
        // Prefer keeping sites closer to SP6 promoter & SV40 polyA
        score += Math.max(0, 10 - i) + Math.max(0, 10 - (free.length - 1 - j));
        pairs.push({ a, b, score });
      }
    }
    pairs.sort((x, y) => y.score - x.score);
    if (pairs[0]) { site5 = pairs[0].a; site3 = pairs[0].b; }
  }

  const linearizers = PCS2_LINEARIZERS.map((e) => ({
    name: e.name,
    seq: e.seq,
    pos: e.pos,
    cutsInCds: countPcs2Site(cds, e.seq),
    safe: countPcs2Site(cds, e.seq) === 0,
  }));
  const recommendedLinearizer = linearizers.find((e) => e.safe) || null;

  const hasStartAtg = cds.startsWith('ATG');
  const fwdBind = tuneAnnealingSeq(cds, 60, 18, 28);
  const revBind = tuneAnnealingSeq(rcStr(cds), 60, 18, 28);
  const kozak = 'GCCACC';
  const fwdFull = site5 ? `GAGA${site5.seq}${kozak}${fwdBind}` : '';
  const revFull = site3 ? `GAGA${site3.seq}${revBind}` : '';

  const fallbackUsed = !(bamFree && xbaFree);
  return {
    symbol: meta.symbol || '',
    txId: meta.txId || '',
    chrom: meta.chrom || '',
    source: meta.source || 'Ensembl',
    vector: 'pCS2+ (SP6 promoter, 4,104 bp)',
    vectorLength: PCS2_VECTOR_LENGTH,
    sp6Pos: PCS2_SP6_POS,
    cdsLengthBp: cds.length,
    proteinLengthAa: Math.floor(cds.length / 3),
    hasStartAtg,
    preferredPairAvailable: !fallbackUsed,
    selected5Prime: site5,
    selected3Prime: site3,
    recommendedLinearizer,
    linearizers,
    mcsStatus,
    primers: site5 && site3 ? {
      fwd: {
        name: `${meta.symbol || 'gene'}_pCS2_${site5.name}_F`,
        sequence: fwdFull,
        clamp: 'GAGA',
        site: site5.seq,
        kozak,
        annealSeq: fwdBind,
        length: fwdFull.length,
        annealTm: calcOligoTm(fwdBind),
        annealGc: calcGcPct(fwdBind),
        fullGc: calcGcPct(fwdFull),
      },
      rev: {
        name: `${meta.symbol || 'gene'}_pCS2_${site3.name}_R`,
        sequence: revFull,
        clamp: 'GAGA',
        site: site3.seq,
        annealSeq: revBind,
        length: revFull.length,
        annealTm: calcOligoTm(revBind),
        annealGc: calcGcPct(revBind),
        fullGc: calcGcPct(revFull),
      },
      ampliconBp: cds.length + 20 + kozak.length,
    } : null,
    cdsFasta: `>${meta.symbol || 'zf_gene'}_${meta.txId || 'CDS'}_${cds.length}bp\n${cds.replace(/(.{70})/g, '$1\n').trim()}`,
  };
}

// ─── Varshney Lab UMAX Base-Editing Engine (github.com/thevarshneylab/umax-guide-designer) ───
const UMAX_EDITORS = [
  // Adenine (A→G) — Qin et al. 2024
  { id: 'ABE-Umax', family: 'ABE', base: 'A', alts: ['G'], pam: 'NGG', win: [3, 9], peak: [4, 8], activity: 1.0, ref: 'Qin et al. 2024' },
  { id: 'ABE-Umax-ex1', family: 'ABE', base: 'A', alts: ['G'], pam: 'NGG', win: [4, 12], peak: [4, 8], activity: 0.95, ref: 'Qin et al. 2024' },
  { id: 'ABE-Umax-ex2', family: 'ABE', base: 'A', alts: ['G'], pam: 'NGG', win: [8, 16], peak: [12, 15], activity: 0.92, ref: 'Qin et al. 2024' },
  { id: 'ABE-Umax-rest1', family: 'ABE', base: 'A', alts: ['G'], pam: 'NGG', win: [5, 6], peak: [5, 6], activity: 0.55, ref: 'Qin et al. 2024' },
  { id: 'ABE-Umax-ex1-rest1', family: 'ABE', base: 'A', alts: ['G'], pam: 'NGG', win: [4, 6], peak: [4, 6], activity: 0.55, ref: 'Qin et al. 2024' },
  { id: 'ABE-Umax-ex2-rest1', family: 'ABE', base: 'A', alts: ['G'], pam: 'NGG', win: [12, 15], peak: [12, 15], activity: 0.55, ref: 'Qin et al. 2024' },
  { id: 'ABE-Umax-SpRY', family: 'ABE', base: 'A', alts: ['G'], pam: 'NNN', win: [3, 9], peak: [4, 8], activity: 0.78, ref: 'Qin et al. 2024' },
  // Cytosine (C→T) — Qin et al. 2026
  { id: 'TCBE-Umax', family: 'CBE', base: 'C', alts: ['T'], pam: 'NGG', win: [4, 10], peak: [4, 8], activity: 1.0, ref: 'Qin et al. 2026' },
  { id: 'TCBE-Umax-ex1', family: 'CBE', base: 'C', alts: ['T'], pam: 'NGG', win: [3, 12], peak: [4, 10], activity: 0.96, ref: 'Qin et al. 2026' },
  { id: 'TCBE-Umax-ex2', family: 'CBE', base: 'C', alts: ['T'], pam: 'NGG', win: [4, 16], peak: [13, 15], activity: 0.9, ref: 'Qin et al. 2026' },
  { id: 'TCBE-Umax2', family: 'CBE', base: 'C', alts: ['T'], pam: 'NGG', win: [4, 10], peak: [4, 8], activity: 0.95, ref: 'Qin et al. 2026' },
  { id: 'TCBE-Umax-rest1', family: 'CBE', base: 'C', alts: ['T'], pam: 'NGG', win: [5, 7], peak: [5, 7], activity: 0.44, ref: 'Qin et al. 2026' },
  { id: 'TCBE-Umax-rest2', family: 'CBE', base: 'C', alts: ['T'], pam: 'NGG', win: [4, 7], peak: [4, 7], activity: 0.75, ref: 'Qin et al. 2026' },
  { id: 'TCBE-Umax-SpG', family: 'CBE', base: 'C', alts: ['T'], pam: 'NGN', win: [4, 10], peak: [4, 8], activity: 0.85, ref: 'Qin et al. 2026' },
  { id: 'TCBE-Umax-NG', family: 'CBE', base: 'C', alts: ['T'], pam: 'NGN', win: [4, 10], peak: [4, 8], activity: 0.84, ref: 'Qin et al. 2026' },
  { id: 'TCBE-Umax-SpRY', family: 'CBE', base: 'C', alts: ['T'], pam: 'NNN', win: [4, 10], peak: [4, 8], activity: 0.76, ref: 'Qin et al. 2026' },
  // Adenine transversion (A→C / A→T) — zAYE-1028 (manuscript in prep)
  { id: 'zAYE-1028', family: 'AYE', base: 'A', alts: ['C', 'T'], pam: 'NGG', win: [6, 8], peak: [7, 7], activity: 0.8, ref: 'zAYE-1028 (unpub.)' },
  { id: 'zAYE-1028-SpG', family: 'AYE', base: 'A', alts: ['C', 'T'], pam: 'NGN', win: [6, 8], peak: [7, 7], activity: 0.72, ref: 'zAYE-1028 (unpub.)' },
  { id: 'zAYE-1028-SpRY', family: 'AYE', base: 'A', alts: ['C', 'T'], pam: 'NNN', win: [6, 8], peak: [7, 7], activity: 0.62, ref: 'zAYE-1028 (unpub.)' },
];

function umaxPamTier(pamSeq, editor) {
  const p = String(pamSeq || '').toUpperCase();
  if (p.length !== 3) return null;
  const isNGG = p[1] === 'G' && p[2] === 'G';
  const isNGN = p[1] === 'G';
  const isNAN = p[1] === 'A';
  if (editor.pam === 'NGG') return isNGG ? { tier: 'NGG', score: 25 } : null;
  if (editor.pam === 'NGN') return isNGG ? { tier: 'NGG', score: 25 } : isNGN ? { tier: 'NGN', score: 19 } : null;
  // Relaxed PAM tiering for SpRY matching umax-guide-designer README
  if (isNGG) return { tier: 'NGG', score: 22 };
  if (isNGN) return { tier: 'NGN', score: editor.family === 'ABE' ? 16 : 12 };
  if (isNAN) return { tier: 'NAN', score: 11 };
  return { tier: 'NYN', score: 5 };
}

const CODON_TABLE = {
  TTT:'F', TTC:'F', TTA:'L', TTG:'L', TCT:'S', TCC:'S', TCA:'S', TCG:'S',
  TAT:'Y', TAC:'Y', TAA:'*', TAG:'*', TGT:'C', TGC:'C', TGA:'*', TGG:'W',
  CTT:'L', CTC:'L', CTA:'L', CTG:'L', CCT:'P', CCC:'P', CCA:'P', CCG:'P',
  CAT:'H', CAC:'H', CAA:'Q', CAG:'Q', CGT:'R', CGC:'R', CGA:'R', CGG:'R',
  ATT:'I', ATC:'I', ATA:'I', ATG:'M', ACT:'T', ACC:'T', ACA:'T', ACG:'T',
  AAT:'N', AAC:'N', AAA:'K', AAG:'K', AGT:'S', AGC:'S', AGA:'R', AGG:'R',
  GTT:'V', GTC:'V', GTA:'V', GTG:'V', GCT:'A', GCC:'A', GCA:'A', GCG:'A',
  GAT:'D', GAC:'D', GAA:'E', GAG:'E', GGT:'G', GGC:'G', GGA:'G', GGG:'G',
};

function designUmaxGuides(cds, aaPos, altAA, speciesLabel, genomicCtx = null) {
  const useGenomic = Boolean(genomicCtx && genomicCtx.genomicSeq && !genomicCtx.splitCodon);
  const seq = useGenomic
    ? String(genomicCtx.genomicSeq).toUpperCase().replace(/[^ACGT]/g, '')
    : String(cds || '').toUpperCase().replace(/[^ACGT]/g, '');
  const pos = Number(aaPos || 0);
  const targetAA = String(altAA || '').toUpperCase().slice(0, 1);
  if (!seq || pos < 1 || !targetAA) return [];
  const codonStart = useGenomic ? genomicCtx.codonOffsetInWin : (pos - 1) * 3;
  if (codonStart < 0 || codonStart + 3 > seq.length) return [];

  const wtCodon = useGenomic ? genomicCtx.wtCodon : seq.slice(codonStart, codonStart + 3);
  const wtAA = CODON_TABLE[wtCodon] || '?';
  const rcBase = (b) => ({ A: 'T', T: 'A', G: 'C', C: 'G' }[b] || 'N');
  const rcStr = (s) => s.split('').reverse().map(rcBase).join('');

  const results = [];
  const seenKey = new Set();

  for (let offset = 0; offset < 3; offset++) {
    const ntIdx = codonStart + offset;
    const refTop = seq[ntIdx];
    const refBot = rcBase(refTop);

    for (const strand of ['+', '-']) {
      const refOnStrand = strand === '+' ? refTop : refBot;
      const eligibleEditors = UMAX_EDITORS.filter((ed) => ed.base === refOnStrand);
      if (!eligibleEditors.length) continue;

      for (const ed of eligibleEditors) {
        // Test whether at least one allowed alt base produces targetAA
        const matchingAlts = [];
        for (const altOnStrand of ed.alts) {
          const altTop = strand === '+' ? altOnStrand : rcBase(altOnStrand);
          const mutCodon = wtCodon.slice(0, offset) + altTop + wtCodon.slice(offset + 1);
          const mutAA = CODON_TABLE[mutCodon] || '?';
          if (mutAA === targetAA) matchingAlts.push({ altOnStrand, mutCodon, mutAA });
        }
        if (!matchingAlts.length) continue;

        for (let wPos = ed.win[0]; wPos <= ed.win[1]; wPos++) {
          let spacer = '';
          let pam = '';
          let spacerStart = 0;
          let targetStart = 0; // 23-nt span start (spacer + PAM) in seq
          if (strand === '+') {
            spacerStart = ntIdx - (wPos - 1);
            if (spacerStart < 0 || spacerStart + 23 > seq.length) continue;
            spacer = seq.slice(spacerStart, spacerStart + 20);
            pam = seq.slice(spacerStart + 20, spacerStart + 23);
            targetStart = spacerStart;
          } else {
            const p0 = ntIdx + (wPos - 1) - 19;
            if (p0 - 3 < 0 || p0 + 20 > seq.length) continue;
            spacerStart = p0;
            spacer = rcStr(seq.slice(p0, p0 + 20));
            pam = rcStr(seq.slice(p0 - 3, p0));
            targetStart = p0 - 3;
          }
          const pamInfo = umaxPamTier(pam, ed);
          if (!pamInfo) continue;

          // Flag whether this 23-nt genomic target extends into an intron (still 100% real genomic DNA!)
          let spansIntron = false;
          if (useGenomic && Array.isArray(genomicCtx.isExonic)) {
            for (let k = targetStart; k < targetStart + 23; k++) {
              if (!genomicCtx.isExonic[k]) { spansIntron = true; break; }
            }
          }

          // Reading-frame-aware bystander scan across editor activity window
          let silentBystanders = 0;
          let missenseBystanders = 0;
          let intronicBystanders = 0;
          for (let bPos = ed.win[0]; bPos <= ed.win[1]; bPos++) {
            if (bPos === wPos) continue;
            if (spacer[bPos - 1] !== ed.base) continue;
            const bNt = strand === '+' ? spacerStart + (bPos - 1) : spacerStart + 19 - (bPos - 1);
            if (useGenomic && Array.isArray(genomicCtx.isExonic) && !genomicCtx.isExonic[bNt]) {
              intronicBystanders++;
              continue;
            }
            const relFromCodon = bNt - codonStart;
            const absCdsNt = useGenomic ? (genomicCtx.cdsCodonStart + relFromCodon) : bNt;
            const bCodStart = Math.floor(absCdsNt / 3) * 3;
            const bOff = absCdsNt - bCodStart;
            const frameSrc = useGenomic ? genomicCtx.cds : seq;
            if (bCodStart < 0 || bCodStart + 3 > frameSrc.length) continue;
            const bWtCodon = frameSrc.slice(bCodStart, bCodStart + 3);
            const bWtAA = CODON_TABLE[bWtCodon] || '?';
            const bAltTop = strand === '+' ? ed.alts[0] : rcBase(ed.alts[0]);
            const bMutCodon = bWtCodon.slice(0, bOff) + bAltTop + bWtCodon.slice(bOff + 1);
            const bMutAA = CODON_TABLE[bMutCodon] || '?';
            if (bMutAA === bWtAA) silentBystanders++;
            else missenseBystanders++;
          }

          // Trinucleotide context around target base (especially CAG/CAA for zAYE-1028)
          const leftB = wPos > 1 ? spacer[wPos - 2] : 'N';
          const rightB = wPos < 20 ? spacer[wPos] : 'N';
          const trinuc = `${leftB}${ed.base}${rightB}`;
          const contextBonus = ed.family === 'AYE' ? (trinuc === 'CAG' || trinuc === 'CAA' ? 12 : 0) : 0;

          const inPeak = wPos >= ed.peak[0] && wPos <= ed.peak[1];
          const gcPct = Math.round(((spacer.match(/[GC]/g) || []).length / 20) * 100);
          const hasPolyT = /TTTT/.test(spacer);

          let score = 0;
          score += inPeak ? 28 : 16;
          score += pamInfo.score;
          score += Math.round(ed.activity * 20);
          score += contextBonus;
          score -= missenseBystanders * 12;
          score -= intronicBystanders * 8;
          score -= silentBystanders * 1; // silent bystanders discounted almost to nothing
          if (gcPct >= 35 && gcPct <= 70) score += 8;
          if (hasPolyT) score -= 18;
          score = Math.max(1, Math.min(100, score));

          // Deduplicate same editor + spacer
          const dKey = `${ed.id}:${spacer}`;
          if (seenKey.has(dKey)) continue;
          seenKey.add(dKey);

          const bestAlt = matchingAlts[0];
          const ayeProducts = ed.family === 'AYE'
            ? ['C', 'T', 'G'].map((b) => {
                const t = strand === '+' ? b : rcBase(b);
                const mc = wtCodon.slice(0, offset) + t + wtCodon.slice(offset + 1);
                return `A→${b}: ${CODON_TABLE[mc] || '?'}`;
              })
            : null;

          // Compute exact genomic coordinates (1-based inclusive) on reference chromosome
          let genomicStart = null;
          let genomicEnd = null;
          let genomicStrand = strand;
          if (useGenomic) {
            if (genomicCtx.txStrand === 1) {
              genomicStart = genomicCtx.gWinStart + targetStart;
              genomicEnd = genomicStart + 22;
              genomicStrand = strand;
            } else {
              genomicEnd = genomicCtx.gWinEnd - targetStart;
              genomicStart = genomicEnd - 22;
              genomicStrand = strand === '+' ? '-' : '+';
            }
          }

          results.push({
            species: speciesLabel,
            editor: ed.id,
            family: ed.family,
            ref: ed.ref,
            spacer,
            pam,
            pamTier: pamInfo.tier,
            strand,
            genomicStrand,
            genomicVerified: useGenomic,
            spansIntron,
            chrom: useGenomic ? `chr${genomicCtx.chrom}` : null,
            genomicStart,
            genomicEnd,
            assembly: useGenomic ? genomicCtx.assembly : null,
            windowPos: wPos,
            inPeak,
            editLabel: `${refOnStrand}${wPos}→${bestAlt.altOnStrand}`,
            wtCodon,
            mutCodon: bestAlt.mutCodon,
            wtAA,
            mutAA: bestAlt.mutAA,
            trinuc,
            silentBystanders,
            missenseBystanders,
            intronicBystanders,
            gcPct,
            hasPolyT,
            activityPct: Math.round(ed.activity * 100),
            ayeProducts,
            score,
          });
        }
      }
    }
  }

  // Sort best first, keeping diversity across editor families
  results.sort((a, b) => b.score - a.score || a.missenseBystanders - b.missenseBystanders);
  return results.slice(0, 8);
}

async function fetchPartnerModels(partners, species = 'zebrafish') {
  const isMouse = species === 'mouse';
  const taxid = isMouse ? 10090 : 7955;
  const list = [...new Set((partners || []).map((s) => String(s || '').trim()).filter(Boolean))].slice(0, 6);
  if (!list.length) return [];
  const ck = `partners1:${species}:${list.map((s) => s.toLowerCase()).sort().join(',')}`;
  const hit = getCache(ck);
  if (hit) return hit;

  const out = await Promise.all(
    list.map(async (sym) => {
      try {
        const mg = await fetchJSON(
          `https://mygene.info/v3/query?q=${encodeURIComponent(`symbol:${sym}`)}&species=${taxid}&fields=symbol,name,ZFIN,MGI&size=1`,
          {},
          5000
        );
        const h = mg.data?.hits?.[0];
        if (!h) return null;
        const modId = isMouse ? h.MGI : (h.ZFIN ? (String(h.ZFIN).startsWith('ZFIN:') ? h.ZFIN : `ZFIN:${h.ZFIN}`) : '');
        if (!modId) return { symbol: h.symbol || sym, name: h.name || '', modId: '', alleles: 0, phenotypes: 0 };
        const [al, ph] = await Promise.all([
          fetchAllianceAlleles(modId, isMouse).catch(() => ({ total: 0 })),
          fetchAlliancePhenotypes(modId).catch(() => ({ total: 0 })),
        ]);
        return {
          symbol: h.symbol || sym,
          name: h.name || '',
          modId,
          alleles: al.total || 0,
          phenotypes: ph.total || 0,
        };
      } catch {
        return null;
      }
    })
  );
  const clean = out.filter(Boolean).sort((a, b) => (b.phenotypes + b.alleles) - (a.phenotypes + a.alleles));
  setCache(ck, clean);
  return clean;
}

// ─── Splice-Site & Exon-Context Warning (Ensembl Transcript Exon Coordinates) ───
async function fetchExonContext(txId, hPos) {
  const cleanTx = String(txId || '').split('.')[0].trim();
  const pos = Number(hPos || 0);
  if (!cleanTx || !pos || pos < 1) return null;
  const ck = `exonctx1:${cleanTx}:${pos}`;
  const hit = getCache(ck);
  if (hit) return hit;

  const { data } = await fetchJSON(
    `https://rest.ensembl.org/lookup/id/${encodeURIComponent(cleanTx)}?expand=1`,
    { headers: { Accept: 'application/json' } },
    8000
  );
  if (!data?.Exon?.length) return null;

  const strand = Number(data.strand || 1);
  const exons = [...data.Exon].sort((a, b) => (strand === -1 ? b.start - a.start : a.start - b.start));
  const trans = data.Translation;
  if (!trans?.start || !trans?.end) return null;

  // Map exons strictly overlapping coding sequence (CDS)
  let cdnaCursor = 0;
  let codingExons = [];
  for (let i = 0; i < exons.length; i++) {
    const ex = exons[i];
    const ovStart = Math.max(ex.start, trans.start);
    const ovEnd = Math.min(ex.end, trans.end);
    if (ovEnd >= ovStart) {
      const cdsLen = ovEnd - ovStart + 1;
      codingExons.push({
        exonNumber: i + 1,
        totalExons: exons.length,
        id: ex.id,
        start: ex.start,
        end: ex.end,
        cdsStart: cdnaCursor + 1,
        cdsEnd: cdnaCursor + cdsLen,
        cdsLen,
        has5pSplice: i > 0,
        has3pSplice: i < exons.length - 1,
      });
      cdnaCursor += cdsLen;
    }
  }

  const ntStart = (pos - 1) * 3 + 1;
  const ntEnd = pos * 3;
  const match = codingExons.find((e) => ntStart <= e.cdsEnd && ntEnd >= e.cdsStart);
  if (!match) return null;

  const dist5p = match.has5pSplice ? Math.max(0, ntStart - match.cdsStart) : null;
  const dist3p = match.has3pSplice ? Math.max(0, match.cdsEnd - ntEnd) : null;
  const minDist = [dist5p, dist3p].filter((d) => d !== null).sort((a, b) => a - b)[0] ?? null;
  const splitsCodon = ntStart < match.cdsStart || ntEnd > match.cdsEnd;
  const isNearSplice = splitsCodon || (minDist !== null && minDist <= 10);
  const isExtremeBoundary = splitsCodon || (minDist !== null && minDist <= 3);

  let warning = '';
  let level = 'safe';
  if (isExtremeBoundary) {
    level = 'high';
    warning = splitsCodon
      ? `Codon splits across an exon junction (Exon ${match.exonNumber}). High risk of aberrant splicing; verify RT-PCR splicing before assuming missense mechanism.`
      : `Within ${minDist} bp of Exon ${match.exonNumber} splice junction. Strong risk of splice disruption — consider minigene/RT-PCR assay alongside cDNA rescue.`;
  } else if (isNearSplice) {
    level = 'moderate';
    warning = `Within ${minDist} bp of Exon ${match.exonNumber} splice boundary (potential ESE/ESS motif). Caution with morpholino splice-blockers or cDNA-only assumptions.`;
  }

  const res = {
    transcriptId: cleanTx,
    exonNumber: match.exonNumber,
    totalExons: match.totalExons,
    exonId: match.id,
    exonCdsLength: match.cdsLen,
    codonNtStart: ntStart,
    codonNtEnd: ntEnd,
    dist5p,
    dist3p,
    nearestBoundaryBp: minDist,
    splitsCodon,
    isNearSplice,
    level,
    warning,
    strand,
    totalCodingAa: Math.floor(cdnaCursor / 3),
  };
  setCache(ck, res);
  return res;
}

// ─── Exact Human-to-Fish/Mouse cDNA SDM Primer Designer (No gRNA) ───
const PREFERRED_CODON = {
  A: 'GCC', R: 'CGG', N: 'AAC', D: 'GAC', C: 'TGC',
  Q: 'CAG', E: 'GAG', G: 'GGC', H: 'CAC', I: 'ATC',
  L: 'CTG', K: 'AAG', M: 'ATG', F: 'TTC', P: 'CCC',
  S: 'AGC', T: 'ACC', W: 'TGG', Y: 'TAC', V: 'GTG',
  '*': 'TGA',
};

function reverseComplement(seq) {
  const map = { A: 'T', T: 'A', G: 'C', C: 'G', N: 'N' };
  return seq.split('').reverse().map((c) => map[c] || 'N').join('');
}

function calcPrimerStats(seq) {
  const s = seq.toUpperCase();
  const len = s.length || 1;
  const gc = (s.match(/[GC]/g) || []).length;
  const at = (s.match(/[AT]/g) || []).length;
  const gcPct = Math.round((gc / len) * 1000) / 10;
  // Salt-adjusted basic Tm approximation (valid for 25–45 nt SDM primers)
  const tm = len > 13
    ? Math.round((64.9 + 41 * ((gc - 16.4) / len)) * 10) / 10
    : Math.round((4 * gc + 2 * at) * 10) / 10;
  const hasHomopolymer = /([ACGT])\1{4,}/.test(s);
  return { length: s.length, gcPct, tm, hasHomopolymer };
}

function designSdmPrimers(cds, pos, altAA, speciesLabel) {
  if (!cds || !pos || pos < 1) return null;
  const cleanCds = String(cds).toUpperCase().replace(/[^ACGT]/g, '');
  const idx = (pos - 1) * 3;
  if (idx + 3 > cleanCds.length) return null;

  const refCodon = cleanCds.slice(idx, idx + 3);
  const alt = String(altAA || '').toUpperCase().slice(0, 1);
  const altCodon = PREFERRED_CODON[alt] || refCodon;

  // Target ~15–18 nt flanking arms around the mutant codon for QuikChange-style SDM
  const flank = 16;
  const leftStart = Math.max(0, idx - flank);
  const rightEnd = Math.min(cleanCds.length, idx + 3 + flank);
  const leftArm = cleanCds.slice(leftStart, idx);
  const rightArm = cleanCds.slice(idx + 3, rightEnd);

  const fwd = `${leftArm}${altCodon}${rightArm}`;
  const rev = reverseComplement(fwd);
  const stats = calcPrimerStats(fwd);

  const flags = [];
  if (leftArm.length < 12 || rightArm.length < 12) flags.push('Near cDNA end — extend vector overhang for cloning');
  if (stats.gcPct > 65) flags.push(`High GC (${stats.gcPct}%) — add 3–5% DMSO or Q5 High-GC enhancer`);
  if (stats.gcPct < 35) flags.push(`Low GC (${stats.gcPct}%) — extend flanking arms by 3–5 nt`);
  if (stats.hasHomopolymer) flags.push('Homopolymer run (≥5 nt) — check slippage during sequencing');
  if (altCodon === refCodon && alt) flags.push('Target codon unchanged — confirm alt residue');

  return {
    species: speciesLabel,
    pos,
    refCodon,
    altCodon,
    altAA: alt || '?',
    forward: fwd,
    reverse: rev,
    ...stats,
    flags,
    nearEnd: leftArm.length < 12 || rightArm.length < 12,
  };
}

// ─── Endogenous Genotyping Assay Designer (Flanking PCR + RFLP Gained/Lost) ───
const RESTRICTION_ENZYMES = [
  { name: 'EcoRI', site: 'GAATTC' },
  { name: 'BamHI', site: 'GGATCC' },
  { name: 'HindIII', site: 'AAGCTT' },
  { name: 'XbaI', site: 'TCTAGA' },
  { name: 'XhoI', site: 'CTCGAG' },
  { name: 'KpnI', site: 'GGTACC' },
  { name: 'SacI', site: 'GAGCTC' },
  { name: 'SalI', site: 'GTCGAC' },
  { name: 'NcoI', site: 'CCATGG' },
  { name: 'PstI', site: 'CTGCAG' },
  { name: 'BglII', site: 'AGATCT' },
  { name: 'NotI', site: 'GCGGCCGC' },
  { name: 'MspI/HpaII', site: 'CCGG' },
  { name: 'HhaI', site: 'GCGC' },
  { name: 'TaqI', site: 'TCGA' },
  { name: 'AluI', site: 'AGCT' },
  { name: 'HaeIII', site: 'GGCC' },
  { name: 'RsaI', site: 'GTAC' },
  { name: 'MboI/DpnI', site: 'GATC' },
  { name: 'NlaIII', site: 'CATG' },
  { name: 'BsaHI', site: 'GRCGYC' },
  { name: 'FokI', site: 'GGATG' },
  { name: 'BsmBI', site: 'CGTCTC' },
  { name: 'BsaI', site: 'GGTCTC' },
];

function countSite(seq, motif) {
  const re = new RegExp(motif.replace(/R/g, '[AG]').replace(/Y/g, '[CT]'), 'g');
  let c = 0;
  let m;
  while ((m = re.exec(seq)) !== null) {
    c++;
    re.lastIndex = m.index + 1;
  }
  return c;
}

function designGenotypingAssay(cds, aaPos, altAA = '', speciesLabel = 'Zebrafish') {
  const seq = String(cds || '').toUpperCase().replace(/[^ACGT]/g, '');
  const pos = Number(aaPos || 0);
  if (seq.length < 90 || pos < 1) return null;
  const center = (pos - 1) * 3;
  if (center + 3 > seq.length) return null;

  // Target ~180–250 bp amplicon centered on the target codon/cut site for ICE / CRISPResso2 / capillary CE
  const halfAmp = 105;
  const ampStart = Math.max(0, center - halfAmp);
  const ampEnd = Math.min(seq.length, center + 3 + halfAmp);
  if (ampEnd - ampStart < 80) return null;

  // Pick 20–22 nt forward and reverse primers with balanced GC% (40–65%)
  const pickPrimer = (startIdx, isRev) => {
    let best = null;
    for (const len of [20, 21, 22, 19, 23]) {
      const s0 = isRev ? Math.max(ampStart + 40, startIdx - len) : Math.max(0, startIdx);
      const raw = seq.slice(s0, Math.min(seq.length, s0 + len));
      if (raw.length < 18) continue;
      const pSeq = isRev ? reverseComplement(raw) : raw;
      const st = calcPrimerStats(pSeq);
      const gcPenalty = Math.abs(st.gcPct - 50) + (st.hasHomopolymer ? 20 : 0);
      if (!best || gcPenalty < best.penalty) {
        best = { seq: pSeq, ...st, penalty: gcPenalty };
      }
    }
    return best;
  };

  const fwd = pickPrimer(ampStart, false);
  const rev = pickPrimer(ampEnd, true);
  if (!fwd || !rev) return null;

  // Compare WT vs. Mutant local sequence (±10 bp around codon) for RFLP sites gained or lost
  const wtCodon = seq.slice(center, center + 3);
  const alt = String(altAA || '').toUpperCase().slice(0, 1);
  const mutCodon = PREFERRED_CODON[alt] || wtCodon;
  const winStart = Math.max(0, center - 10);
  const winEnd = Math.min(seq.length, center + 3 + 10);
  const wtWin = seq.slice(winStart, winEnd);
  const rel = center - winStart;
  const mutWin = wtWin.slice(0, rel) + mutCodon + wtWin.slice(rel + 3);

  const rflp = [];
  if (mutCodon !== wtCodon) {
    for (const enz of RESTRICTION_ENZYMES) {
      const wtC = countSite(wtWin, enz.site);
      const mutC = countSite(mutWin, enz.site);
      if (mutC > wtC) rflp.push({ enzyme: enz.name, site: enz.site, change: 'gained' });
      else if (mutC < wtC) rflp.push({ enzyme: enz.name, site: enz.site, change: 'lost' });
    }
  }

  // M13F-tagged forward primer for low-cost Sanger/fragment capillary CE (Lin et al. 2025 protocol)
  const m13Fwd = `TGTAAAACGACGGCCAGT${fwd.seq}`;

  return {
    species: speciesLabel,
    aaPos: pos,
    ampliconBp: ampEnd - ampStart,
    wtCodon,
    mutCodon,
    forward: fwd,
    reverse: rev,
    m13Forward: m13Fwd,
    rflp: rflp.slice(0, 6),
    note: 'Designed from CDS coordinates — verify intron–exon boundaries in Ensembl before ordering genomic DNA primers.',
  };
}

// ─── Variant-in-Model Literature Matcher (PubMed E-utilities) ───
async function fetchVariantLiterature(gene, variantToken, species = 'both') {
  const g = String(gene || '').trim();
  const v = String(variantToken || '').replace(/^p\./i, '').trim();
  if (!g || !v) return { zebrafish: [], mouse: [] };
  const ck = `varlit1:${g.toLowerCase()}:${v.toLowerCase()}:${species}`;
  const hit = getCache(ck);
  if (hit) return hit;

  const queryOne = async (spTerm) => {
    try {
      const term = `(${g}[Title/Abstract]) AND (${v}[Title/Abstract]) AND (${spTerm})`;
      const s = await fetchJSON(
        `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&retmode=json&retmax=5&sort=pub+date&term=${encodeURIComponent(term)}`,
        {},
        6000
      );
      const ids = s.data?.esearchresult?.idlist || [];
      if (!ids.length) return [];
      const sum = await fetchJSON(
        `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id=${ids.join(',')}`,
        {},
        6000
      );
      const resObj = sum.data?.result || {};
      return ids
        .map((id) => resObj[id])
        .filter(Boolean)
        .map((p) => ({
          pmid: p.uid,
          title: p.title || '',
          journal: p.fulljournalname || p.source || '',
          pubDate: p.pubdate || '',
          url: `https://pubmed.ncbi.nlm.nih.gov/${p.uid}/`,
        }));
    } catch {
      return [];
    }
  };

  const [zebrafish, mouse] = await Promise.all([
    species === 'mouse' ? Promise.resolve([]) : queryOne('zebrafish[Title/Abstract] OR "Danio rerio"[Title/Abstract]'),
    species === 'zebrafish' ? Promise.resolve([]) : queryOne('mouse[Title/Abstract] OR mice[Title/Abstract] OR "Mus musculus"[Title/Abstract] OR knock-in[Title/Abstract]'),
  ]);
  const out = { zebrafish, mouse };
  setCache(ck, out);
  return out;
}

// ─── Full 3-Species Gene-Family / Paralog Tree (Ensembl Compara) ───
let localEnsgToSymbolCache = null;
async function getLocalEnsgToSymbolMap() {
  if (localEnsgToSymbolCache) return localEnsgToSymbolCache;
  const map = new Map();
  try {
    const dir = path.join(__dirname, 'data', 'orthology_3sp');
    const files = (await fs.readdir(dir)).filter((f) => f.startsWith('g_') && f.endsWith('.json'));
    for (const f of files) {
      const d = JSON.parse(await fs.readFile(path.join(dir, f), 'utf-8'));
      for (const rec of Object.values(d)) {
        if (rec?.ensg && rec?.symbol) map.set(rec.ensg, rec.symbol);
      }
    }
  } catch {
    // ignore if unavailable
  }
  localEnsgToSymbolCache = map;
  return map;
}

async function fetchGeneFamily(humanEnsg, humanSymbol = '') {
  const ensg = String(humanEnsg || '').trim();
  if (!ensg) return null;
  const ck = `genefam1:${ensg}`;
  const hit = getCache(ck);
  if (hit) return hit;

  const { data } = await fetchJSON(
    `https://rest.ensembl.org/homology/id/human/${encodeURIComponent(ensg)}?type=paralogues;sequence=none;aligned=0`,
    { headers: { Accept: 'application/json' } },
    9000
  );
  const homs = data?.data?.[0]?.homologies || [];
  const seen = new Set([ensg]);
  const rawParalogs = [];
  for (const h of homs) {
    const t = h.target;
    if (!t?.id || seen.has(t.id) || !t.id.startsWith('ENSG')) continue;
    seen.add(t.id);
    rawParalogs.push({
      ensemblId: t.id,
      pctId: Math.round((t.perc_id || 0) * 10) / 10,
      taxonomyLevel: h.taxonomy_level || '',
      type: h.type || 'within_species_paralog',
    });
  }
  rawParalogs.sort((a, b) => b.pctId - a.pctId);
  const topIds = rawParalogs.slice(0, 10);

  // Batch resolve Ensembl IDs → HGNC gene symbols & descriptions (with local 3-sp orthology fallback)
  let idMeta = {};
  if (topIds.length) {
    try {
      const look = await fetchJSON(
        'https://rest.ensembl.org/lookup/id',
        {
          method: 'POST',
          headers: { 'Content-Type': 'application/json', Accept: 'application/json' },
          body: JSON.stringify({ ids: topIds.map((p) => p.ensemblId) }),
        },
        7000
      );
      idMeta = look.data || {};
    } catch {
      idMeta = {};
    }
  }
  const localEnsgMap = await getLocalEnsgToSymbolMap();

  const humanParalogs = topIds
    .map((p) => {
      const m = idMeta[p.ensemblId] || {};
      const localSym = localEnsgMap.get(p.ensemblId) || '';
      return {
        symbol: m.display_name || localSym || p.ensemblId,
        ensemblId: p.ensemblId,
        description: (m.description || '').replace(/\s*\[Source:.*\]\s*$/, ''),
        pctId: p.pctId,
        taxonomyLevel: p.taxonomy_level || p.taxonomyLevel,
      };
    })
    .filter((p) => p.symbol && p.symbol.toUpperCase() !== humanSymbol.toUpperCase());

  const out = {
    humanSymbol: humanSymbol || ensg,
    humanEnsg: ensg,
    totalFound: rawParalogs.length,
    humanParalogs,
  };
  setCache(ck, out);
  return out;
}

// ─── Mouse Developmental Stage Expression (Bgee v2 API, lightweight) ───
async function fetchMouseDevExpression(mmEnsg, mmSymbol = '') {
  const ensg = String(mmEnsg || '').trim();
  if (!ensg) return null;
  const ck = `mmdev1:${ensg}`;
  const hit = getCache(ck);
  if (hit) return hit;

  const url = `https://www.bgee.org/api/?page=data&action=expr_calls&data_type=RNA_SEQ&gene_id=${encodeURIComponent(ensg)}&species_id=10090&cond_param=anat_entity&cond_param=dev_stage&get_results=true&limit=200`;
  const { data } = await fetchJSON(url, {}, 14000);
  const calls = data?.data?.expressionData?.expressionCalls || [];
  if (!calls.length) return null;

  const BUCKETS = [
    { key: 'early', label: 'E6.5–E10.5', match: /theiler stage (?:9|10|11|12|13|14|15|16|17)|embryonic day (?:6|7|8|9|10)\b|blastula|gastrula|neurula|organogenesis|early embryo/i },
    { key: 'mid', label: 'E11.5–E14.5', match: /theiler stage (?:18|19|20|21|22)|embryonic day (?:11|12|13|14)\b|mid embryo/i },
    { key: 'late', label: 'E15.5–E18.5', match: /theiler stage (?:23|24|25|26)|embryonic day (?:15|16|17|18)\b|late embryo|fetal|embryo stage/i },
    { key: 'postnatal', label: 'P0–P21', match: /theiler stage (?:27|28)|newborn|neonate|suckling|postnatal|infant|juvenile|weaning|post-embryonic|\b(?:1|2|3|4|5|6|7|10|14|21)-day-old/i },
    { key: 'adult', label: 'Adult', match: /adult|aged|mature|post-juvenile|fully formed|month-old|week-old/i },
  ];

  const bucketStats = {};
  for (const b of BUCKETS) bucketStats[b.key] = { key: b.key, label: b.label, calls: 0, scoreSum: 0, topTissues: {} };

  for (const c of calls) {
    const stName = c?.condition?.devStage?.name || '';
    const anat = c?.condition?.anatEntity?.name || '';
    const rawScore = Number(c?.expressionScore?.expressionScore ?? c?.expressionScore ?? 0);
    if (!stName || !anat) continue;
    const bucket = BUCKETS.find((b) => b.match.test(stName));
    if (!bucket) continue;
    const bs = bucketStats[bucket.key];
    bs.calls += 1;
    bs.scoreSum += rawScore;
    if (!bs.topTissues[anat] || rawScore > bs.topTissues[anat]) {
      bs.topTissues[anat] = rawScore;
    }
  }

  const stages = BUCKETS.map((b) => {
    const bs = bucketStats[b.key];
    const top = Object.entries(bs.topTissues)
      .sort((a, b2) => b2[1] - a[1])
      .slice(0, 4)
      .map(([name, score]) => ({ name, score: Math.round(score * 10) / 10 }));
    return {
      key: b.key,
      label: b.label,
      calls: bs.calls,
      meanScore: bs.calls ? Math.round((bs.scoreSum / bs.calls) * 10) / 10 : 0,
      topTissues: top,
    };
  });

  const out = {
    symbol: mmSymbol || ensg,
    ensemblId: ensg,
    totalCalls: calls.length,
    stages,
  };
  setCache(ck, out);
  return out;
}

// ─── Main Dual-Vertebrate Aggregation Handler ───
async function aggregateGene(rawQuery, preferredZf = '', preferredMm = '') {
  const cacheKey = `gene9:${rawQuery.trim().toLowerCase()}:${preferredZf.trim().toLowerCase()}:${preferredMm.trim().toLowerCase()}`;
  const cached = getCache(cacheKey);
  if (cached) return { ...cached, fromCache: true };

  const sources = {};
  const tStart = performance.now();

  // 1. Resolve starting gene (Human, Zebrafish, or Mouse) via MyGene
  const initialGene = await tracked(
    sources,
    'mygene',
    { label: 'MyGene.info', url: 'https://mygene.info/' },
    () => resolveInitialGene(rawQuery)
  );
  if (!initialGene) {
    return { error: `No human, zebrafish, or mouse gene found matching "${rawQuery}".`, code: 404 };
  }

  let humanInfo = null;
  let startingFishInfo = null;
  let startingMouseInfo = null;

  if (initialGene.taxid === 9606) {
    humanInfo = initialGene;
  } else {
    const isMouseStart = initialGene.taxid === 10090;
    if (isMouseStart) startingMouseInfo = initialGene;
    else startingFishInfo = initialGene;

    const startModId = isMouseStart ? initialGene.mgiId : initialGene.zfinId;
    const sourceSp = isMouseStart ? 'mus_musculus' : 'danio_rerio';
    const [allianceOrth, ensHuman] = await Promise.all([
      startModId ? fetchAllianceOrthologs(startModId).catch(() => []) : Promise.resolve([]),
      fetchEnsemblHumanFromModel(initialGene.symbol, initialGene.ensemblId, sourceSp).catch(() => []),
    ]);
    const humanCandidates = allianceOrth.filter((o) => o.species === 'Homo sapiens');
    const lowSym = (initialGene.symbol || '').toLowerCase();
    humanCandidates.sort((a, b) => {
      if (b.score !== a.score) return b.score - a.score;
      const aSim = lowSym.startsWith((a.symbol || '').toLowerCase().slice(0, 4)) ? 1 : 0;
      const bSim = lowSym.startsWith((b.symbol || '').toLowerCase().slice(0, 4)) ? 1 : 0;
      if (bSim !== aSim) return bSim - aSim;
      return (a.symbol || '').localeCompare(b.symbol || '');
    });
    if (humanCandidates[0]?.id) {
      humanInfo = await lookupHumanByHgncOrEnsembl(humanCandidates[0].id, true);
    }
    if (!humanInfo && ensHuman.length > 0) {
      humanInfo = await lookupHumanByHgncOrEnsembl(ensHuman[0].target.id, false);
    }
  }

  // 2+3. Run Orthology (Ensembl/Alliance) AND Human clinical/expression datasets concurrently to eliminate waterfall delay
  const humanClinicalPromise = Promise.all([
    tracked(sources, 'uniprotHuman', { label: 'UniProt (Human)', url: 'https://www.uniprot.org/' }, () =>
      humanInfo ? fetchUniProt(humanInfo.symbol, 9606) : Promise.resolve(null)
    ),
    tracked(sources, 'gnomad', { label: 'gnomAD v4', url: 'https://gnomad.broadinstitute.org/' }, () =>
      humanInfo ? fetchGnomadConstraint(humanInfo.symbol) : Promise.resolve(null)
    ),
    tracked(sources, 'opentargets', { label: 'OpenTargets v4', url: 'https://platform.opentargets.org/' }, () =>
      humanInfo ? fetchOpenTargetsDiseases(humanInfo.ensemblId) : Promise.resolve(null)
    ),
    tracked(sources, 'clinvar', { label: 'NCBI ClinVar', url: 'https://www.ncbi.nlm.nih.gov/clinvar/' }, () =>
      humanInfo ? fetchClinVarVariants(humanInfo.symbol) : Promise.resolve(null)
    ),
    tracked(sources, 'gtex', { label: 'GTEx v8', url: 'https://gtexportal.org/' }, () =>
      humanInfo ? fetchGTEx(humanInfo.symbol, humanInfo.ensemblId, humanInfo.aliases) : Promise.resolve(null)
    ),
    tracked(sources, 'hpa', { label: 'Human Protein Atlas', url: 'https://www.proteinatlas.org/' }, () =>
      humanInfo ? fetchHPA(humanInfo.ensemblId, humanInfo.symbol) : Promise.resolve(null)
    ),
    tracked(sources, 'monarch', { label: 'Monarch HPO', url: 'https://monarchinitiative.org/' }, () =>
      humanInfo?.hgncId ? fetchMonarchHPO(humanInfo.hgncId) : Promise.resolve({ total: 0, items: [] })
    ),
    tracked(sources, 'panelapp', { label: 'PanelApp (GEL)', url: 'https://panelapp.genomicsengland.co.uk/' }, () =>
      humanInfo ? fetchPanelApp(humanInfo.symbol, humanInfo.aliases) : Promise.resolve(null)
    ),
    tracked(sources, 'orphadata', { label: 'Orphanet / Orphadata', url: 'https://www.orpha.net/' }, () =>
      humanInfo ? fetchOrphadataDisorders(humanInfo.symbol, humanInfo.aliases) : Promise.resolve(null)
    ),
    tracked(sources, 'gencc', { label: 'GenCC Validity', url: 'https://search.thegencc.org/' }, () =>
      humanInfo ? lookupGenCC(humanInfo.symbol, humanInfo.aliases) : Promise.resolve(null)
    ),
    humanInfo?.ensemblId ? fetchManeSelect(humanInfo.ensemblId).catch(() => null) : Promise.resolve(null),
  ]);

  const [ensFish, ensMouse, humanAllianceOrthologs] = await Promise.all([
    tracked(sources, 'ensembl', { label: 'Ensembl Compara', url: 'https://rest.ensembl.org/' }, () =>
      humanInfo ? fetchEnsemblOrthologs(humanInfo.symbol, humanInfo.ensemblId, 'danio_rerio') : Promise.resolve([])
    ),
    humanInfo ? fetchEnsemblOrthologs(humanInfo.symbol, humanInfo.ensemblId, 'mus_musculus').catch(() => []) : Promise.resolve([]),
    humanInfo?.hgncId ? fetchAllianceOrthologs(humanInfo.hgncId).catch(() => []) : Promise.resolve([]),
  ]);

  const [zfOrthologs, mmOrthologs] = await Promise.all([
    buildUnifiedOrthologs({
      ensOrthologs: ensFish,
      allianceList: humanAllianceOrthologs,
      speciesName: 'Danio rerio',
      modKey: 'zfinId',
      ensemblLookup: lookupZebrafishByEnsemblOrZfin,
      startingModel: startingFishInfo,
    }),
    buildUnifiedOrthologs({
      ensOrthologs: ensMouse,
      allianceList: humanAllianceOrthologs,
      speciesName: 'Mus musculus',
      modKey: 'mgiId',
      ensemblLookup: lookupMouseByEnsemblOrMgi,
      startingModel: startingMouseInfo,
    }),
  ]);

  const pickPreferred = (list, prefRaw, startInfo, modKey) => {
    const p = prefRaw.trim().toLowerCase();
    return (
      (p && list.find((o) => o.symbol?.toLowerCase() === p || o.modId?.toLowerCase() === p || o.ensemblId?.toLowerCase() === p)) ||
      (startInfo && list.find((o) => o.modId === startInfo[modKey] || o.symbol?.toLowerCase() === startInfo.symbol?.toLowerCase())) ||
      list[0] ||
      null
    );
  };

  const selectedZfOrtho = pickPreferred(zfOrthologs, preferredZf, startingFishInfo, 'zfinId');
  const selectedMmOrtho = pickPreferred(mmOrthologs, preferredMm, startingMouseInfo, 'mgiId');

  const [humanUniProt, gnomad, diseases, clinvar, gtex, hpa, hpo, panelApp, orphadata, gencc, maneSelect] = await humanClinicalPromise;

  // 4. Fetch Zebrafish, Mouse, Human AlphaFold, Reactome pathways, Pfam domains & Monarch uPheno semsim in parallel
  const tWave4 = performance.now();
  const [selectedZebrafish, selectedMouse, humanAlphaFold, reactome, pfamDomains, phenotypeSimilarity] = await Promise.all([
    fetchModelBundle({
      selectedOrtho: selectedZfOrtho,
      fallbackInfo: startingFishInfo,
      humanInfo,
      humanUniProt,
      speciesConfig: { key: 'fish', label: 'Zebrafish', taxid: 7955, speciesTerm: 'zebrafish', modKey: 'zfinId', isMouse: false },
      sources,
    }),
    fetchModelBundle({
      selectedOrtho: selectedMmOrtho,
      fallbackInfo: startingMouseInfo,
      humanInfo,
      humanUniProt,
      speciesConfig: { key: 'mouse', label: 'Mouse', taxid: 10090, speciesTerm: 'mouse', modKey: 'mgiId', isMouse: true },
      sources,
    }),
    tracked(sources, 'alphafold', { label: 'AlphaFold DB', url: 'https://alphafold.ebi.ac.uk/' }, () =>
      humanUniProt?.accession ? fetchAlphaFold(humanUniProt.accession) : Promise.resolve(null)
    ),
    tracked(sources, 'reactome', { label: 'Reactome Pathways', url: 'https://reactome.org/' }, () =>
      humanUniProt?.accession ? fetchReactome(humanUniProt.accession) : Promise.resolve([])
    ),
    tracked(sources, 'pfam', { label: 'InterPro / Pfam', url: 'https://www.ebi.ac.uk/interpro/' }, () =>
      humanUniProt?.accession ? fetchPfamDomains(humanUniProt.accession) : Promise.resolve([])
    ),
    tracked(sources, 'semsim', { label: 'Monarch uPheno', url: 'https://monarchinitiative.org/' }, () =>
      fetchMonarchSemsim(hpo?.items || [], selectedZfOrtho?.zfinId || startingFishInfo?.zfinId, selectedMmOrtho?.mgiId || startingMouseInfo?.mgiId)
    ),
  ]);

  const hasAlliance = Boolean(
    selectedZebrafish?.alleles?.total || selectedZebrafish?.phenotypes?.total ||
    selectedMouse?.alleles?.total || selectedMouse?.phenotypes?.total
  );
  sources.alliance = { label: 'Alliance (ZFIN & MGI)', url: 'https://www.alliancegenome.org/', status: hasAlliance ? 'ok' : 'empty', ms: Math.round(performance.now() - tWave4) };

  const stripPrivate = (list) => list.map(({ _mg, alignSeqHuman, alignSeqTarget, ...rest }) => rest);
  const cleanUP = (u) => (u ? { ...u, sequence: undefined, diseases: undefined } : null);
  const omimGeneId = panelApp?.geneOmim || orphadata?.omimGeneId || '';
  const [ohnologDiff, orthology3sp] = await Promise.all([
    computeOhnologDiff(zfOrthologs),
    humanInfo?.symbol ? lookupLocalShard('orthology_3sp', humanInfo.symbol, humanInfo.aliases || []) : Promise.resolve(null),
  ]);
  let orthologyGroup = null;
  if (orthology3sp?.groupId) {
    const gid = orthology3sp.groupId;
    const gChar = /[a-z0-9]/i.test(gid.slice(-1)) ? gid.slice(-1).toLowerCase() : '_';
    if (!localShardCaches.has('orthology_groups')) localShardCaches.set('orthology_groups', new Map());
    const gCache = localShardCaches.get('orthology_groups');
    let gShard = gCache.get(gChar);
    if (gShard === undefined) {
      try {
        gShard = JSON.parse(await fs.readFile(path.join(__dirname, 'data', 'orthology_groups', `grp_${gChar}.json`), 'utf-8'));
      } catch {
        gShard = null;
      }
      gCache.set(gChar, gShard);
    }
    orthologyGroup = gShard?.[gid] || null;
  }
  let clinvarConservation = null;
  if (humanInfo?.symbol) {
    try {
      let cvMap = localShardCaches.get('__clinvar_gene_cons__');
      if (!cvMap) {
        const gz = await fs.readFile(path.join(__dirname, 'data', 'clinvar_gene_conservation.json.gz'));
        cvMap = JSON.parse((await gunzipAsync(gz)).toString('utf-8'));
        localShardCaches.set('__clinvar_gene_cons__', cvMap);
      }
      const arr = cvMap[humanInfo.symbol.toUpperCase()];
      if (Array.isArray(arr) && arr.length === 10) {
        const [plpN, plpMm, plpZf, plpBoth, vusN, vusZf, blbN, blbZf, nonPlpN, nonPlpZf] = arr;
        const pct = (num, den) => (den > 0 ? Math.round((1000 * num) / den) / 10 : null);
        clinvarConservation = {
          plpMissense: { total: plpN, mmExact: plpMm, zfExact: plpZf, bothExact: plpBoth, mmPct: pct(plpMm, plpN), zfPct: pct(plpZf, plpN), bothPct: pct(plpBoth, plpN) },
          vusMissense: { total: vusN, zfExact: vusZf, zfPct: pct(vusZf, vusN) },
          blbMissense: { total: blbN, zfExact: blbZf, zfPct: pct(blbZf, blbN) },
          plpNonsense: { total: nonPlpN, zfExact: nonPlpZf, zfPct: pct(nonPlpZf, nonPlpN) },
        };
      }
    } catch {
      clinvarConservation = null;
    }
  }
  let clingenDosage = null;
  if (humanInfo?.symbol) {
    try {
      let cgMap = localShardCaches.get('__clingen_dosage__');
      if (!cgMap) {
        const gz = await fs.readFile(path.join(__dirname, 'data', 'clingen_dosage.json.gz'));
        cgMap = JSON.parse((await gunzipAsync(gz)).toString('utf-8'));
        localShardCaches.set('__clingen_dosage__', cgMap);
      }
      clingenDosage = cgMap[humanInfo.symbol.toUpperCase()] || null;
    } catch {
      clingenDosage = null;
    }
  }
  if (selectedZebrafish) {
    selectedZebrafish.maternalFlag = computeMaternalFlag(selectedZebrafish.daniocell, selectedZebrafish.expression?.calls || []);
  }
  const rescueFeasibility = computeRescueFeasibility(humanUniProt?.length || maneSelect?.proteinLength || 0);

  const payload = {
    query: rawQuery,
    totalMs: Math.round(performance.now() - tStart),
    fetchedAt: new Date().toISOString(),
    hasOhnologDuplication: zfOrthologs.length > 1,
    hasMouseDuplication: mmOrthologs.length > 1,
    ohnologDiff: ohnologDiff || null,
    phenotypeSimilarity: phenotypeSimilarity || null,
    human: humanInfo
      ? {
          ...humanInfo,
          omimGeneId,
          maneSelect: maneSelect || null,
          rescueFeasibility: rescueFeasibility || null,
          orthology3sp: orthology3sp || null,
          orthologyGroup: orthologyGroup || null,
          clinvarConservation: clinvarConservation || null,
          clingenDosage: clingenDosage || null,
          omimDiseases: humanUniProt?.diseases || [],
          panelApp: panelApp || null,
          orphadata: orphadata || null,
          gencc: gencc || null,
          uniprot: cleanUP(humanUniProt),
          pfamDomains: pfamDomains || [],
          alphaFold: humanAlphaFold || null,
          gnomad,
          diseases: diseases ? { total: diseases.total, rows: diseases.rows } : { total: 0, rows: [] },
          drugs: diseases?.drugs || { total: 0, approvedCount: 0, items: [] },
          clinvar: reconcileClinVarWithUniProt(clinvar, humanUniProt?.sequence) || { total: 0, items: [] },
          gtex: gtex || null,
          hpa: hpa || null,
          hpo: hpo || { total: 0, items: [] },
          reactome: reactome || [],
        }
      : null,
    zebrafishOrthologs: stripPrivate(zfOrthologs),
    mouseOrthologs: stripPrivate(mmOrthologs),
    selectedZebrafish,
    selectedMouse,
    sources,
  };

  const coreErrors = ['monarch', 'opentargets', 'clinvar', 'uniprotHuman'].filter((k) => sources[k]?.status === 'error').length;
  if ((zfOrthologs.length > 0 || mmOrthologs.length > 0) && coreErrors < 3) {
    setCache(cacheKey, payload);
  }
  return payload;
}

// ─── MIME Types & Static File Serving ───
const MIME = {
  '.html': 'text/html; charset=utf-8',
  '.css': 'text/css; charset=utf-8',
  '.js': 'text/javascript; charset=utf-8',
  '.json': 'application/json; charset=utf-8',
  '.svg': 'image/svg+xml',
  '.png': 'image/png',
  '.ico': 'image/x-icon',
};

function sendJSON(res, status, obj) {
  sendCompressed(
    res,
    status,
    {
      'Content-Type': 'application/json; charset=utf-8',
      'Cache-Control': 'no-store',
      'Access-Control-Allow-Origin': '*',
      'Access-Control-Allow-Methods': 'GET, POST, OPTIONS',
      'Access-Control-Allow-Headers': 'Content-Type',
    },
    JSON.stringify(obj)
  );
}

async function readJsonBody(req, maxBytes = 64 * 1024) {
  let body = '';
  for await (const chunk of req) {
    body += chunk;
    if (body.length > maxBytes) throw new Error('Request body too large');
  }
  return JSON.parse(body || '{}');
}

function summarizeTriageFromFull(data) {
  const h = data.human || {};
  const z = data.selectedZebrafish || {};
  const m = data.selectedMouse || {};
  const g = h.gnomad || {};
  const zMult = data.zebrafishOrthologs?.length || 0;
  const mMult = data.mouseOrthologs?.length || 0;
  const zId = Math.round(z.orthology?.percId || 0);
  const mId = Math.round(m.orthology?.percId || 0);
  const zAlleles = z.alleles?.total ?? 0;
  const mAlleles = m.alleles?.total ?? 0;
  const zPhenos = z.phenotypes?.total ?? 0;
  const mPhenos = m.phenotypes?.total ?? 0;
  const zScore = Math.min(100, Math.round(
    (zId * 0.30) +
    (zMult === 1 ? 18 : zMult > 1 ? 8 : 0) +
    Math.min(16, Math.log10(zAlleles + 1) * 10) +
    Math.min(14, Math.log10(zPhenos + 1) * 9) +
    (z.daniocell ? 10 : 0) +
    (z.orthology?.allianceScore ? Math.min(12, z.orthology.allianceScore) : 0)
  ));
  const mScore = Math.min(100, Math.round(
    (mId * 0.30) +
    (mMult === 1 ? 18 : mMult > 1 ? 8 : 0) +
    Math.min(16, Math.log10(mAlleles + 1) * 10) +
    Math.min(14, Math.log10(mPhenos + 1) * 9) +
    (m.impc ? 10 : 0) +
    (m.orthology?.allianceScore ? Math.min(12, m.orthology.allianceScore) : 0)
  ));
  const rec = (zMult > 1 && mMult === 1) ? 'Mouse (1:1)'
    : mScore > zScore + 12 ? 'Mouse'
    : zScore > mScore + 12 ? 'Zebrafish'
    : 'Dual (Tiered)';
  return {
    query: data.query,
    symbol: h.symbol || data.query,
    omimGeneId: h.omimGeneId || '',
    pLI: g.pLI ?? null,
    loeuf: g.oe_lof_upper ?? null,
    misZ: g.mis_z ?? null,
    zfSymbol: z.symbol || '',
    zfMult: zMult,
    zfId: zId || null,
    zfAlleles: zAlleles,
    zfPhenos: zPhenos,
    hasDaniocell: Boolean(z.daniocell),
    mmSymbol: m.symbol || '',
    mmMult: mMult,
    mmId: mId || null,
    mmAlleles: mAlleles,
    mmPhenos: mPhenos,
    impcLethal: m.impc?.lethalityFlag || null,
    genccTop: h.gencc?.items?.[0]?.classification || null,
    panelAppGreen: h.panelApp?.greenCount ?? null,
    zfScore: zScore,
    mmScore: mScore,
    recommended: rec,
    error: null,
  };
}

async function triageGene(rawSymbol) {
  const q = String(rawSymbol || '').trim();
  if (!q) return null;
  const fullHit = getCache(`gene9:${q.toLowerCase()}::`);
  if (fullHit) return summarizeTriageFromFull(fullHit);
  const ck = `triage2:${q.toLowerCase()}`;
  const hit = getCache(ck);
  if (hit) return hit;

  try {
    const init = await resolveInitialGene(q);
    if (!init) return { query: q, symbol: q, error: 'Not found' };
    let h = init.taxid === 9606 ? init : null;
    if (!h && init.taxid !== 9606) {
      const modId = init.taxid === 10090 ? init.mgiId : init.zfinId;
      const ao = modId ? await fetchAllianceOrthologs(modId).catch(() => []) : [];
      const hCand = ao.find((o) => o.species === 'Homo sapiens');
      if (hCand?.id) h = await lookupHumanByHgncOrEnsembl(hCand.id, true);
    }
    if (!h) return { query: q, symbol: init.symbol || q, error: 'No human ortholog' };

    const [ensFish, ensMouse, allianceAll, gnomad, gencc, panelApp] = await Promise.all([
      fetchEnsemblOrthologs(h.symbol, h.ensemblId, 'danio_rerio').catch(() => []),
      fetchEnsemblOrthologs(h.symbol, h.ensemblId, 'mus_musculus').catch(() => []),
      h.hgncId ? fetchAllianceOrthologs(h.hgncId).catch(() => []) : Promise.resolve([]),
      fetchGnomadConstraint(h.symbol).catch(() => null),
      lookupGenCC(h.symbol, h.aliases).catch(() => null),
      fetchPanelApp(h.symbol, h.aliases).catch(() => null),
    ]);

    const zfAll = allianceAll.filter((o) => o.species === 'Danio rerio').sort((a, b) => b.score - a.score);
    const mmAll = allianceAll.filter((o) => o.species === 'Mus musculus').sort((a, b) => b.score - a.score);
    const zfTopEns = ensFish.slice().sort((a, b) => (b.source?.perc_id || 0) - (a.source?.perc_id || 0))[0];
    const mmTopEns = ensMouse.slice().sort((a, b) => (b.source?.perc_id || 0) - (a.source?.perc_id || 0))[0];
    const zfSym = zfAll[0]?.symbol || '';
    const mmSym = mmAll[0]?.symbol || '';
    const zfIdCurie = zfAll[0]?.id || '';
    const mmIdCurie = mmAll[0]?.id || '';
    const zfMult = Math.max(ensFish.length, zfAll.length);
    const mmMult = Math.max(ensMouse.length, mmAll.length);

    const [zfAlleles, zfPhenos, mmAlleles, mmPhenos, impc, dc] = await Promise.all([
      zfIdCurie ? fetchAllianceAlleles(zfIdCurie, false).catch(() => ({ total: 0 })) : Promise.resolve({ total: 0 }),
      zfIdCurie ? fetchAlliancePhenotypes(zfIdCurie).catch(() => ({ total: 0 })) : Promise.resolve({ total: 0 }),
      mmIdCurie ? fetchAllianceAlleles(mmIdCurie, true).catch(() => ({ total: 0 })) : Promise.resolve({ total: 0 }),
      mmIdCurie ? fetchAlliancePhenotypes(mmIdCurie).catch(() => ({ total: 0 })) : Promise.resolve({ total: 0 }),
      (mmSym || mmIdCurie) ? fetchIMPC(mmSym, mmIdCurie).catch(() => null) : Promise.resolve(null),
      zfSym ? lookupDaniocell(zfSym).catch(() => null) : Promise.resolve(null),
    ]);

    const zId = Math.round(zfTopEns?.source?.perc_id || 0);
    const mId = Math.round(mmTopEns?.source?.perc_id || 0);
    const zScore = Math.min(100, Math.round(
      (zId * 0.30) +
      (zfMult === 1 ? 18 : zfMult > 1 ? 8 : 0) +
      Math.min(16, Math.log10((zfAlleles.total || 0) + 1) * 10) +
      Math.min(14, Math.log10((zfPhenos.total || 0) + 1) * 9) +
      (dc ? 10 : 0) +
      (zfAll[0]?.score ? Math.min(12, zfAll[0].score) : 0)
    ));
    const mScore = Math.min(100, Math.round(
      (mId * 0.30) +
      (mmMult === 1 ? 18 : mmMult > 1 ? 8 : 0) +
      Math.min(16, Math.log10((mmAlleles.total || 0) + 1) * 10) +
      Math.min(14, Math.log10((mmPhenos.total || 0) + 1) * 9) +
      (impc ? 10 : 0) +
      (mmAll[0]?.score ? Math.min(12, mmAll[0].score) : 0)
    ));
    const rec = (zfMult > 1 && mmMult === 1) ? 'Mouse (1:1)'
      : mScore > zScore + 12 ? 'Mouse'
      : zScore > mScore + 12 ? 'Zebrafish'
      : 'Dual (Tiered)';

    const row = {
      query: q,
      symbol: h.symbol,
      omimGeneId: panelApp?.geneOmim || '',
      pLI: gnomad?.pLI ?? null,
      loeuf: gnomad?.oe_lof_upper ?? null,
      misZ: gnomad?.mis_z ?? null,
      zfSymbol: zfSym,
      zfMult,
      zfId: zId || null,
      zfAlleles: zfAlleles.total || 0,
      zfPhenos: zfPhenos.total || 0,
      hasDaniocell: Boolean(dc),
      mmSymbol: mmSym,
      mmMult,
      mmId: mId || null,
      mmAlleles: mmAlleles.total || 0,
      mmPhenos: mmPhenos.total || 0,
      impcLethal: impc?.lethalityFlag || null,
      genccTop: gencc?.items?.[0]?.classification || null,
      panelAppGreen: panelApp?.greenCount ?? null,
      zfScore: zScore,
      mmScore: mScore,
      recommended: rec,
      error: null,
    };
    setCache(ck, row);
    return row;
  } catch (err) {
    return { query: q, symbol: q, error: err.message || 'Lookup failed' };
  }
}

const SNAPSHOT_DIR = path.join(__dirname, 'data', 'snapshots');
const SNAPSHOT_MEM = new Map();

function aaCodons(aa) {
  const target = String(aa || '').toUpperCase();
  return Object.entries(CODON_TABLE).filter(([, v]) => v === target).map(([k]) => k);
}

function chooseBestAltCodon(wtCodon, altAA) {
  const cands = aaCodons(altAA);
  if (!cands.length) return null;
  // Prefer minimal Hamming distance from WT codon (simplest edit)
  cands.sort((a, b) => {
    const da = (a[0] !== wtCodon[0] ? 1 : 0) + (a[1] !== wtCodon[1] ? 1 : 0) + (a[2] !== wtCodon[2] ? 1 : 0);
    const db = (b[0] !== wtCodon[0] ? 1 : 0) + (b[1] !== wtCodon[1] ? 1 : 0) + (b[2] !== wtCodon[2] ? 1 : 0);
    return da - db;
  });
  return cands[0];
}

function designKnockInPlan(genomicCtx, aaPos, altAA, umaxGuides = [], baseEdit = null, speciesLabel = 'Zebrafish') {
  if (!genomicCtx || !genomicCtx.genomicSeq || !aaPos || genomicCtx.splitCodon) {
    return {
      species: speciesLabel,
      reachable: false,
      tier: 'unavailable',
      verdict: genomicCtx?.splitCodon
        ? `Target codon spans an exon–intron boundary in ${speciesLabel} — cannot target cleanly with a single coding-window editor; consider mRNA rescue with mutant construct or splice-region HDR.`
        : `No verified Ensembl genomic window available for ${speciesLabel} at aligned codon ${aaPos || '?'}.`,
      baseEditSummary: null,
      pegRNA: null,
      ssODN: null,
    };
  }

  const gSeq = genomicCtx.genomicSeq.toUpperCase();
  const cStart = genomicCtx.codonOffsetInWin; // 0-based index of codon nt 1 in gSeq
  const wtCodon = gSeq.slice(cStart, cStart + 3);
  const wtAA = CODON_TABLE[wtCodon] || '?';
  const alt = String(altAA || '').toUpperCase();
  const altCodon = (alt && alt !== wtAA) ? chooseBestAltCodon(wtCodon, alt) : null;

  // 1) Base-editing feasibility (ABE/CBE via existing real-genomic UMAX guides)
  const cleanBe = (umaxGuides || []).find((g) => g.bystanders === 0 || g.bystanderCount === 0 || /clean/i.test(g.verdict || ''));
  const anyBe = (umaxGuides || [])[0] || null;
  const beSummary = {
    available: Boolean(umaxGuides && umaxGuides.length),
    cleanAvailable: Boolean(cleanBe),
    topEditor: anyBe?.editor || null,
    topSpacer: anyBe?.spacer || null,
    topPam: anyBe?.pam || null,
    bystanderNote: anyBe
      ? (cleanBe
        ? `Clean edit available (${cleanBe.editor}, 0 coding bystanders)`
        : `${anyBe.editor} reaches codon with bystander risk (${anyBe.bystanders ?? anyBe.bystanderCount ?? 'check'} nearby editable base(s))`)
      : 'No ABE/CBE PAM places this exact substitution inside a canonical editing window.',
    candidateCount: (umaxGuides || []).length,
  };

  // 2) Scan real genomic window for closest SpCas9 NGG PAM (both strands) for pegRNA & ssODN HDR
  const nggHits = [];
  for (let i = 20; i <= gSeq.length - 3; i++) {
    if (gSeq[i + 1] === 'G' && gSeq[i + 2] === 'G') {
      const nick = i - 3; // SpCas9 nick 3 nt upstream of NGG on coding(+) strand
      const dist = nick - cStart;
      nggHits.push({ strand: '+', spacer: gSeq.slice(i - 20, i), pam: gSeq.slice(i, i + 3), pamIdx: i, nick, dist });
    }
  }
  for (let i = 0; i <= gSeq.length - 23; i++) {
    if (gSeq[i] === 'C' && gSeq[i + 1] === 'C') {
      const nick = i + 6; // SpCas9 nick 3 nt upstream of PAM on revcomp strand
      const dist = nick - cStart;
      nggHits.push({ strand: '-', spacer: revComp(gSeq.slice(i + 3, i + 23)), pam: revComp(gSeq.slice(i, i + 3)), pamIdx: i, nick, dist });
    }
  }
  nggHits.sort((a, b) => Math.abs(a.dist) - Math.abs(b.dist));
  const bestNick = nggHits[0] || null;

  // 3) Prime-editing pegRNA (PBS 13 nt + RTT spanning nick to codon +4 nt)
  let pegRNA = null;
  if (bestNick && altCodon && Math.abs(bestNick.dist) <= 22) {
    const mutG = gSeq.slice(0, cStart) + altCodon + gSeq.slice(cStart + 3);
    const pbsLen = 13;
    const isPlus = bestNick.strand === '+';
    if (isPlus && bestNick.nick >= pbsLen && cStart + 6 <= mutG.length && bestNick.nick <= cStart + 2) {
      const pbs = revComp(gSeq.slice(bestNick.nick - pbsLen, bestNick.nick));
      const rttEnd = Math.min(mutG.length, Math.max(cStart + 7, bestNick.nick + 12));
      const rtt = revComp(mutG.slice(bestNick.nick, rttEnd));
      pegRNA = {
        strand: '+',
        spacer: bestNick.spacer,
        pam: bestNick.pam,
        nickToCodonBp: bestNick.dist,
        pbs,
        pbsLen: pbs.length,
        rtt,
        rttLen: rtt.length,
        extension3Prime: `${rtt}${pbs}`,
        wtCodon,
        altCodon,
        note: `PE3/PEmax candidate: NGG nick at ${bestNick.dist >= 0 ? '+' : ''}${bestNick.dist} bp from codon nt1; RTT encodes ${wtCodon}→${altCodon} (${wtAA}→${alt}).`,
      };
    } else if (!isPlus && bestNick.nick + pbsLen <= gSeq.length && bestNick.nick >= cStart - 2) {
      const pbs = gSeq.slice(bestNick.nick, bestNick.nick + pbsLen);
      const rttStart = Math.max(0, Math.min(cStart - 4, bestNick.nick - 12));
      const rtt = mutG.slice(rttStart, bestNick.nick);
      pegRNA = {
        strand: '-',
        spacer: bestNick.spacer,
        pam: bestNick.pam,
        nickToCodonBp: bestNick.dist,
        pbs,
        pbsLen: pbs.length,
        rtt,
        rttLen: rtt.length,
        extension3Prime: `${revComp(rtt)}${pbs}`,
        wtCodon,
        altCodon,
        note: `PE3/PEmax candidate (antisense nick): nick at ${bestNick.dist >= 0 ? '+' : ''}${bestNick.dist} bp from codon nt1; RTT encodes ${wtCodon}→${altCodon} (${wtAA}→${alt}).`,
      };
    } else {
      // Fallback symmetric pegRNA info when nick is just past codon
      pegRNA = {
        strand: bestNick.strand,
        spacer: bestNick.spacer,
        pam: bestNick.pam,
        nickToCodonBp: bestNick.dist,
        pbs: null,
        rtt: null,
        wtCodon,
        altCodon,
        note: `Closest NGG nick is ${bestNick.dist} bp from codon (requires PEmax with extended RTT or alternative PAM variant like SpRY/SpG).`,
      };
    }
  }

  // 4) ssODN HDR template with optional silent PAM-kill (using exact genomicSeq)
  let ssODN = null;
  if (altCodon && gSeq.length >= 60) {
    const chars = gSeq.split('');
    chars[cStart] = altCodon[0];
    chars[cStart + 1] = altCodon[1];
    chars[cStart + 2] = altCodon[2];
    let pamKilled = false;
    let pamKillNote = 'No nearby coding NGG PAM required silent disruption.';
    if (bestNick && Math.abs(bestNick.dist) <= 15 && genomicCtx.isExonic) {
      // Check if mutating target codon already disrupted the PAM
      const origPam = bestNick.strand === '+' ? gSeq.slice(bestNick.pamIdx, bestNick.pamIdx + 3) : gSeq.slice(bestNick.pamIdx, bestNick.pamIdx + 3);
      const newPam = bestNick.strand === '+' ? chars.slice(bestNick.pamIdx, bestNick.pamIdx + 3).join('') : chars.slice(bestNick.pamIdx, bestNick.pamIdx + 3).join('');
      if (newPam !== origPam) {
        pamKilled = true;
        pamKillNote = `Variant install itself disrupts PAM (${origPam} → ${newPam}).`;
      } else {
        // Try a synonymous 3rd-position change inside PAM GG/CC bases that stays exonic & preserves AA
        const pamPositions = bestNick.strand === '+' ? [bestNick.pamIdx + 1, bestNick.pamIdx + 2] : [bestNick.pamIdx, bestNick.pamIdx + 1];
        for (const pIdx of pamPositions) {
          if (!genomicCtx.isExonic[pIdx]) continue;
          const relCodon = Math.floor((pIdx - cStart) / 3);
          const codStart = cStart + relCodon * 3;
          if (codStart < 0 || codStart + 3 > chars.length) continue;
          if (codStart === cStart) continue; // don't alter target codon
          const curCodon = chars.slice(codStart, codStart + 3).join('');
          const curAA = CODON_TABLE[curCodon];
          if (!curAA) continue;
          const posInCodon = pIdx - codStart;
          for (const b of ['A', 'C', 'G', 'T']) {
            if (b === curCodon[posInCodon]) continue;
            const trial = curCodon.slice(0, posInCodon) + b + curCodon.slice(posInCodon + 1);
            if (CODON_TABLE[trial] === curAA) {
              chars[pIdx] = b;
              pamKilled = true;
              pamKillNote = `Silent PAM-kill installed at genomic win[${pIdx}] (${curCodon}→${trial}, ${curAA}=${curAA}).`;
              break;
            }
          }
          if (pamKilled) break;
        }
        if (!pamKilled) pamKillNote = 'Could not place a coding silent PAM-kill on the GG/CC dinucleotide — verify manually or shift donor asymmetry.';
      }
    }
    const leftArm = chars.slice(0, cStart).join('');
    const mutMid = chars.slice(cStart, cStart + 3).join('');
    const rightArm = chars.slice(cStart + 3).join('');
    ssODN = {
      lengthNt: chars.length,
      leftArmNt: leftArm.length,
      rightArmNt: rightArm.length,
      sequence: chars.join(''),
      wtCodon,
      altCodon,
      pamKilled,
      pamKillNote,
      cutToVariantBp: bestNick ? Math.abs(bestNick.dist) : null,
      guideSpacer: bestNick?.spacer || null,
      guidePam: bestNick?.pam || null,
    };
  }

  // 5) Blunt reachability verdict
  let tier = 'unreachable';
  let reachable = false;
  let verdict = '';
  if (cleanBe) {
    tier = 'base_edit_clean';
    reachable = true;
    verdict = `Reachable in ${speciesLabel} via ${cleanBe.editor} (clean window, no coding bystander edits).`;
  } else if (anyBe) {
    tier = 'base_edit_bystander';
    reachable = true;
    verdict = `Reachable in ${speciesLabel} via ${anyBe.editor}, but check bystander edits in the editing window before ordering.`;
  } else if (pegRNA?.pbs && pegRNA?.rtt) {
    tier = 'prime_edit';
    reachable = true;
    verdict = `No clean ABE/CBE fits — prime editing (pegRNA below) is the best direct knock-in option in ${speciesLabel}.`;
  } else if (ssODN && ssODN.cutToVariantBp !== null && ssODN.cutToVariantBp <= 15) {
    tier = 'hdr_ssodn';
    reachable = true;
    verdict = `No base/prime editor fits cleanly — use Cas9 + ssODN HDR knock-in (cut ${ssODN.cutToVariantBp} bp from codon${ssODN.pamKilled ? ', silent PAM-kill included' : ''}).`;
  } else {
    tier = 'unreachable';
    reachable = false;
    verdict = `This residue is not cleanly reachable by current NGG editors in ${speciesLabel} (no BE window, pegRNA nick >22 bp, or no close HDR cut). Use mRNA rescue with mutant construct in an F0 KO background (or SpRY/SpG PAM-less editor) instead.`;
  }

  return {
    species: speciesLabel,
    chrom: `chr${genomicCtx.chrom}`,
    assembly: genomicCtx.assembly,
    strand: genomicCtx.txStrand === -1 ? '-' : '+',
    wtCodon,
    wtAA,
    altCodon,
    altAA: alt || null,
    reachable,
    tier,
    verdict,
    baseEditSummary: beSummary,
    pegRNA,
    ssODN,
    legacyBaseEdit: baseEdit ? { hasNGG: Boolean(baseEdit.hasPam || baseEdit.guides?.length) } : null,
  };
}

function classifyNonProteinLocal(raw) {
  const s = String(raw || '').trim();
  if (!s) return { kind: 'empty', raw: s };
  if (/^VCV\d{6,}/i.test(s)) return { kind: 'vcv', raw: s };
  if (/^rs\d{3,}$/i.test(s)) return { kind: 'rsid', raw: s };
  if (/^(NC_\d+|chr[\dXYM]+)[:.]?g?\./i.test(s) || /^g\./i.test(s)) return { kind: 'genomic', raw: s };
  if (/^c\.\d+[+-]\d+/i.test(s) || /\d+[+-][12][ACGT]>[ACGT]/i.test(s)) return { kind: 'splice', raw: s };
  if (/^c\.(-\d+|\*\d+)/i.test(s)) return { kind: 'utr', raw: s };
  if (/^(NM_|ENST|XM_)?[\d.]*:?c\./i.test(s) || /^c\./i.test(s)) return { kind: 'cdna', raw: s };
  return { kind: 'unknown', raw: s };
}

function recommendedNonCodingAssays(kind) {
  if (kind === 'splice') {
    return [
      { tool: 'Minigene splice assay (HEK293 / patient RNA)', rationale: 'Tests exon skipping, cryptic donor/acceptor activation, or intron retention directly.' },
      { tool: 'Zebrafish splice-blocking morpholino (with p53 co-MO & rescue)', rationale: 'Phenocopies exon skipping in vivo at 0–5 dpf; apply standard Eisen & Smith MO controls.' },
      { tool: 'CRISPR splice-site disruption (orthologous intron junction)', rationale: 'If intron/exon boundary is conserved in GRCz12tu/GRCm39, target donor (+1/+2) or acceptor (-1/-2) directly.' },
    ];
  }
  if (kind === 'utr') {
    return [
      { tool: 'Dual-luciferase 5′/3′ UTR reporter assay', rationale: 'Quantifies translation efficiency, uORF creation, or mRNA stability / miRNA-binding loss.' },
      { tool: 'RNA-seq / qPCR allelic imbalance check', rationale: 'Detects NMD or altered transcript abundance in patient-derived cells.' },
    ];
  }
  return [
    { tool: 'Conserved-enhancer / regulatory deletion check', rationale: 'Check ENCODE/VISTA conservation; test in zebrafish enhancer-GFP reporter or mouse LacZ/CRISPR deletion.' },
    { tool: 'RT-PCR / RNA-seq from patient tissue', rationale: 'Confirms whether the variant causes loss of expression, splicing defect, or balanced transcript.' },
  ];
}

async function resolveNonProteinVariant(raw, geneSymbol = '') {
  const cls = classifyNonProteinLocal(raw);
  const base = {
    raw,
    kind: cls.kind,
    normalized: raw,
    hgvsc: cls.kind === 'cdna' || cls.kind === 'splice' || cls.kind === 'utr' ? raw : '',
    hgvsp: '',
    consequence: '',
    isSpliceOrNonCoding: cls.kind === 'splice' || cls.kind === 'utr',
    proteinVariant: null,
    recommendedAssays: recommendedNonCodingAssays(cls.kind),
    source: 'local-classifier',
    message: '',
  };

  if (cls.kind === 'splice') {
    base.message = `Canonical/extended splice-site variant (${raw}) — not modellable as a single amino-acid substitution. Use a minigene splice assay, splice-blocking MO, or orthologous splice-junction KO.`;
    return base;
  }
  if (cls.kind === 'utr') {
    base.message = `UTR / regulatory variant (${raw}) — not modellable as a coding residue swap. Use a luciferase reporter, qPCR/RNA-seq, or conserved-enhancer test.`;
    return base;
  }

  // Try MyVariant.info for rsID / VCV / c. / g. HGVS lookup (fast, free, public)
  try {
    let q = '';
    if (cls.kind === 'rsid') q = `dbsnp.rsid:${raw}`;
    else if (cls.kind === 'vcv') q = `clinvar.variant_id:${raw.replace(/^VCV0*/i, '')}`;
    else if (cls.kind === 'cdna' && geneSymbol) q = `dbnsfp.hgvsc:"${raw}" AND dbnsfp.genename:${geneSymbol}`;
    else if (cls.kind === 'genomic') q = `"${raw}"`;
    else q = geneSymbol ? `${geneSymbol} "${raw}"` : `"${raw}"`;

    const mv = await fetchJSON(`https://myvariant.info/v1/query?q=${encodeURIComponent(q)}&fields=clinvar,dbnsfp.hgvsp,dbnsfp.hgvsc,snpeff,cadd.consequence&size=1`, {}, 5500);
    const hit = mv?.data?.hits?.[0];
    if (hit) {
      const hgvspRaw =
        (Array.isArray(hit.clinvar?.hgvs?.protein) ? hit.clinvar.hgvs.protein[0] : hit.clinvar?.hgvs?.protein) ||
        (Array.isArray(hit.dbnsfp?.hgvsp) ? hit.dbnsfp.hgvsp[0] : hit.dbnsfp?.hgvsp) ||
        (Array.isArray(hit.snpeff?.ann) ? hit.snpeff.ann[0]?.hgvs_p : hit.snpeff?.ann?.hgvs_p) ||
        '';
      const hgvscRaw =
        (Array.isArray(hit.clinvar?.hgvs?.coding) ? hit.clinvar.hgvs.coding[0] : hit.clinvar?.hgvs?.coding) ||
        (Array.isArray(hit.dbnsfp?.hgvsc) ? hit.dbnsfp.hgvsc[0] : hit.dbnsfp?.hgvsc) ||
        '';
      const cons =
        hit.cadd?.consequence ||
        (Array.isArray(hit.snpeff?.ann) ? hit.snpeff.ann[0]?.effect : hit.snpeff?.ann?.effect) ||
        '';
      const pClean = String(hgvspRaw || '').includes(':') ? String(hgvspRaw).split(':').pop() : String(hgvspRaw || '');
      const pv = pClean ? parseProteinVariant(pClean) : null;
      const isNonCoding = /splice|intron|utr|upstream|downstream|intergenic/i.test(String(cons));
      return {
        ...base,
        normalized: hgvscRaw || hit._id || raw,
        hgvsc: hgvscRaw || base.hgvsc,
        hgvsp: pClean || '',
        consequence: Array.isArray(cons) ? cons.join(', ') : String(cons || ''),
        isSpliceOrNonCoding: isNonCoding || (!pv && Boolean(cons)),
        proteinVariant: pv,
        recommendedAssays: recommendedNonCodingAssays(/splice/i.test(String(cons)) ? 'splice' : /utr/i.test(String(cons)) ? 'utr' : cls.kind),
        source: 'myvariant.info',
        clinvarSig: hit.clinvar?.rcv?.clinical_significance || (Array.isArray(hit.clinvar?.rcv) ? hit.clinvar.rcv[0]?.clinical_significance : '') || '',
        message: pv
          ? `Normalized ${raw} → ${pv.label}${hgvscRaw ? ` (${hgvscRaw})` : ''} via MyVariant.info.`
          : `Resolved ${raw}${cons ? ` (${cons})` : ''} via MyVariant.info — no coding protein swap found; use non-coding/splice assays below.`,
      };
    }
  } catch {
    // Fall through to Ensembl REST for rsID
  }

  if (cls.kind === 'rsid') {
    try {
      const en = await fetchJSON(`https://rest.ensembl.org/variation/human/${encodeURIComponent(raw)}?content-type=application/json`, {}, 5000);
      const cons = en?.data?.most_severe_consequence || '';
      if (cons) {
        return {
          ...base,
          consequence: cons,
          isSpliceOrNonCoding: /splice|intron|utr|regulatory|intergenic/i.test(cons),
          source: 'ensembl-variation',
          message: `Ensembl reports ${raw} as "${cons}" — no direct coding protein substitution extracted; verify transcript HGVS or use splice/non-coding assays.`,
        };
      }
    } catch {
      // ignore
    }
  }

  base.message = cls.kind === 'unknown'
    ? `Could not parse "${raw}" as protein (p.R1648H), cDNA (c.4943G>A / c.4338+1G>A), genomic (g.), rsID, or ClinVar VCV accession.`
    : `Could not resolve ${raw} to a canonical protein change online (MyVariant/Ensembl lookup returned no coding hit). Check transcript/build or enter the p. notation directly.`;
  return base;
}

async function saveSnapshot(payload) {
  const createdAt = new Date().toISOString();
  const body = {
    version: '1.0',
    app: 'TailFinBase',
    frozenAt: createdAt,
    pinnedSources: {
      zebrafishAssembly: 'GRCz12tu (GCF_049306965.2)',
      mouseAssembly: 'GRCm39',
      humanAssembly: 'GRCh38 / MANE Select v1.5',
      f0Db: 'Lin et al. 2025 + Lindel (local)',
      clinvarDb: 'ClinVar 3-species conservation (local)',
      orthologyDb: '3-species curated orthology & gene groups (local)',
    },
    payload,
  };
  const serialized = JSON.stringify(body);
  const id = crypto.createHash('sha256').update(serialized).digest('hex').slice(0, 12);
  body.id = id;
  SNAPSHOT_MEM.set(id, body);
  try {
    await fs.mkdir(SNAPSHOT_DIR, { recursive: true });
    await fs.writeFile(path.join(SNAPSHOT_DIR, `${id}.json`), JSON.stringify(body));
  } catch {
    // Cloud Run container disk may be constrained; keep in-memory fallback
  }
  return body;
}

async function loadSnapshot(id) {
  if (!/^[a-f0-9]{12}$/.test(String(id || ''))) return null;
  if (SNAPSHOT_MEM.has(id)) return SNAPSHOT_MEM.get(id);
  try {
    const txt = await fs.readFile(path.join(SNAPSHOT_DIR, `${id}.json`), 'utf-8');
    const parsed = JSON.parse(txt);
    SNAPSHOT_MEM.set(id, parsed);
    return parsed;
  } catch {
    return null;
  }
}

async function readBody(req, maxBytes = 6 * 1024 * 1024) {
  const chunks = [];
  let total = 0;
  for await (const chunk of req) {
    total += chunk.length;
    if (total > maxBytes) throw new Error('Request payload exceeds size limit');
    chunks.push(chunk);
  }
  return Buffer.concat(chunks).toString('utf-8');
}

const server = http.createServer(async (req, res) => {
  const url = new URL(req.url, `http://${req.headers.host || 'localhost'}`);

  // Health check
  if (url.pathname === '/api/health') {
    return sendJSON(res, 200, {
      status: 'ok',
      service: 'TailFinBase (Zebrafish & Mouse Model Explorer)',
      models: ['Danio rerio (zebrafish)', 'Mus musculus (mouse)'],
      cacheEntries: cache.size,
      sources: [
        'MyGene.info v3',
        'Alliance of Genome Resources (ZFIN & MGI)',
        'IMPC (mousephenotype.org)',
        'GTEx v8',
        'Human Protein Atlas',
        'AlphaFold DB',
        'Monarch Initiative v3 (HPO & uPheno semsim)',
        'Ensembl MANE Select & Compara REST',
        'Reactome Pathways',
        'gnomAD v4 GraphQL',
        'OpenTargets Platform v4',
        'UniProt Disease (OMIM Summaries)',
        'Genomics England PanelApp',
        'GenCC Validity (local sharded index)',
        'OpenTargets Drugs & Clinical Candidates',
        'MyVariant.info (AlphaMissense, REVEL, CADD, SIFT, PolyPhen-2, gnomAD AF)',
        'Orphanet / Orphadata (CC-BY-4.0)',
        'NCBI ClinVar E-utilities',
        'UniProtKB REST',
        'InterPro / Pfam REST',
        'Daniocell 2023 (Sur et al. scRNA-Seq)',
        'Bgee v2 RNA-Seq (Zebrafish & Mouse)',
        'STRING DB v12 (Zebrafish & Mouse)',
        'NCBI PubMed E-utilities',
      ],
    });
  }

  // Autocomplete suggest endpoint (Human, Zebrafish, Mouse)
  if (url.pathname === '/api/suggest') {
    const q = (url.searchParams.get('q') || '').trim();
    if (q.length < 2) return sendJSON(res, 200, { suggestions: [] });
    const ck = `suggest2:${q.toLowerCase()}`;
    const hit = getCache(ck);
    if (hit) return sendJSON(res, 200, { suggestions: hit });
    try {
      const { data } = await fetchJSON(
        `https://mygene.info/v3/query?q=${encodeURIComponent(`symbol:${q}* OR symbol:${q}`)}&species=9606,7955,10090&fields=symbol,name,taxid,ZFIN,HGNC,MGI&size=15`,
        {},
        4000
      );
      const seen = new Set();
      const suggestions = [];
      for (const h of data?.hits || []) {
        const key = `${h.taxid}:${h.symbol}`;
        if (!h.symbol || seen.has(key)) continue;
        seen.add(key);
        const species = h.taxid === 9606 ? 'human' : h.taxid === 10090 ? 'mouse' : 'zebrafish';
        const id = h.taxid === 7955 ? h.ZFIN || '' : h.taxid === 10090 ? h.MGI || '' : h.HGNC ? `HGNC:${String(h.HGNC).replace(/^HGNC:/i, '')}` : '';
        suggestions.push({ symbol: h.symbol, name: h.name || '', species, id });
        if (suggestions.length >= 9) break;
      }
      setCache(ck, suggestions);
      return sendJSON(res, 200, { suggestions });
    } catch {
      return sendJSON(res, 200, { suggestions: [] });
    }
  }

  // Main gene aggregation endpoint
  if (url.pathname === '/api/gene') {
    const q = (url.searchParams.get('q') || '').trim();
    const zf = (url.searchParams.get('zf') || '').trim();
    const mm = (url.searchParams.get('mm') || '').trim();
    if (!q) return sendJSON(res, 400, { error: 'Missing required query parameter `q`.' });
    try {
      const data = await aggregateGene(q, zf, mm);
      if (data.error) return sendJSON(res, data.code || 404, data);
      return sendJSON(res, 200, data);
    } catch (err) {
      return sendJSON(res, 500, { error: err.message || 'Internal server error' });
    }
  }

  // Standalone Daniocell single-cell expression endpoint
  if (url.pathname === '/api/daniocell') {
    const q = (url.searchParams.get('q') || '').trim();
    if (!q) return sendJSON(res, 400, { error: 'Missing required query parameter `q`.' });
    const data = await lookupDaniocell(q);
    if (!data) return sendJSON(res, 404, { error: `Gene "${q}" not found in Daniocell index.` });
    return sendJSON(res, 200, data);
  }

  // Batch gene-list candidate triage endpoint (up to 35 genes)
  if (url.pathname === '/api/batch' && req.method === 'POST') {
    try {
      const body = await readJsonBody(req);
      const rawList = Array.isArray(body?.genes) ? body.genes : String(body?.text || '').split(/[\s,;]+/);
      const genes = [...new Set(rawList.map((s) => String(s || '').trim()).filter((s) => s.length >= 2 && s.length <= 40))].slice(0, 35);
      if (!genes.length) return sendJSON(res, 400, { error: 'Provide at least one gene symbol.' });
      const t0 = performance.now();
      const results = new Array(genes.length);
      let cursor = 0;
      const worker = async () => {
        while (cursor < genes.length) {
          const i = cursor++;
          results[i] = await triageGene(genes[i]);
        }
      };
      await Promise.all(Array.from({ length: Math.min(4, genes.length) }, worker));
      return sendJSON(res, 200, {
        totalMs: Math.round(performance.now() - t0),
        count: results.length,
        rows: results.filter(Boolean),
      });
    } catch (err) {
      return sendJSON(res, 400, { error: err.message || 'Invalid batch request' });
    }
  }

  // Standalone GenCC validity lookup endpoint
  if (url.pathname === '/api/gencc') {
    const q = (url.searchParams.get('q') || '').trim();
    if (!q) return sendJSON(res, 400, { error: 'Missing required query parameter `q`.' });
    const data = await lookupGenCC(q);
    if (!data) return sendJSON(res, 404, { error: `Gene "${q}" not found in GenCC index.` });
    return sendJSON(res, 200, data);
  }

  // Live variant-level in-silico pathogenicity & gnomAD AF endpoint (MyVariant.info GRCh38)
  if (url.pathname === '/api/variant') {
    const gene = (url.searchParams.get('gene') || '').trim();
    const v = (url.searchParams.get('v') || '').trim();
    const aliases = (url.searchParams.get('aliases') || '').split(',').map((s) => s.trim()).filter(Boolean);
    if (!gene || !v) return sendJSON(res, 400, { error: 'Missing required `gene` or `v` parameter.' });
    try {
      const scores = await fetchVariantScores(gene, v, aliases);
      return sendJSON(res, 200, { scores });
    } catch (err) {
      return sendJSON(res, 502, { error: err.message || 'Failed to fetch variant scores' });
    }
  }

  // CORS-safe AlphaFold PDB proxy for the embedded 3Dmol.js viewer
  if (url.pathname === '/api/alphafold-pdb') {
    const acc = (url.searchParams.get('acc') || '').trim();
    if (!/^[A-Z0-9]{4,12}(-\d+)?$/i.test(acc)) {
      return sendJSON(res, 400, { error: 'Invalid UniProt accession.' });
    }
    try {
      const ck = `afpdb:${acc.toUpperCase()}`;
      const hit = getCache(ck);
      let pdbText = hit;
      if (!pdbText) {
        const af = await fetchAlphaFold(acc.toUpperCase());
        const pdbUrl = af?.pdbUrl || '';
        if (!pdbUrl.startsWith('https://alphafold.ebi.ac.uk/files/')) {
          return sendJSON(res, 404, { error: 'No AlphaFold PDB file available for this accession.' });
        }
        const pr = await fetch(pdbUrl, {
          headers: { 'User-Agent': 'TailFinBase/1.0 (Zebrafish & Mouse Clinical Variant Explorer)' },
          signal: AbortSignal.timeout(12000),
        });
        if (!pr.ok) throw new Error(`HTTP ${pr.status} fetching AlphaFold PDB`);
        pdbText = await pr.text();
        setCache(ck, pdbText);
      }
      res.writeHead(200, {
        'Content-Type': 'text/plain; charset=utf-8',
        'Cache-Control': 'public, max-age=86400',
      });
      return res.end(pdbText);
    } catch (err) {
      return sendJSON(res, 502, { error: err.message || 'Failed to load AlphaFold PDB' });
    }
  }

  // 6-species Micro-MSA endpoint (Hsa, Mmu, Rno, Xtr, Dre, Dme projected onto Human residue axis)
  if (url.pathname === '/api/msa') {
    const ensg = (url.searchParams.get('ensg') || '').trim();
    const sym = (url.searchParams.get('symbol') || '').trim();
    if (!ensg) return sendJSON(res, 400, { error: 'Missing required `ensg` parameter.' });
    try {
      const msa = await fetchMicroMSA(ensg, sym);
      return sendJSON(res, 200, { msa: msa || null });
    } catch (err) {
      return sendJSON(res, 502, { error: err.message || 'MSA fetch failed' });
    }
  }

  // Base-Editing & Knock-In PAM feasibility endpoint (Human, Zebrafish, Mouse — true Ensembl genomic DNA)
  if (url.pathname === '/api/editing') {
    const hTx = (url.searchParams.get('hTx') || '').trim();
    const zfProt = (url.searchParams.get('zfProt') || '').trim();
    const mmProt = (url.searchParams.get('mmProt') || '').trim();
    const hPos = Number(url.searchParams.get('hPos') || 0);
    const zfPos = Number(url.searchParams.get('zfPos') || 0);
    const mmPos = Number(url.searchParams.get('mmPos') || 0);
    const altAA = (url.searchParams.get('alt') || '').trim().toUpperCase();
    if (!hPos) return sendJSON(res, 400, { error: 'Missing required `hPos` parameter.' });
    try {
      const [gH, gZ, gM] = await Promise.all([
        hTx ? fetchGenomicVariantContext('human', hTx, '', hPos) : Promise.resolve(null),
        (zfProt && zfPos) ? fetchGenomicVariantContext('danio_rerio', '', zfProt, zfPos) : Promise.resolve(null),
        (mmProt && mmPos) ? fetchGenomicVariantContext('mus_musculus', '', mmProt, mmPos) : Promise.resolve(null),
      ]);
      const cdsH = gH?.cds || (hTx ? await fetchCdsFromEnsemblProteinOrTx(hTx, '') : '');
      const cdsZ = gZ?.cds || ((zfProt && zfPos) ? await fetchCdsFromEnsemblProteinOrTx('', zfProt) : '');
      const cdsM = gM?.cds || ((mmProt && mmPos) ? await fetchCdsFromEnsemblProteinOrTx('', mmProt) : '');
      const human = analyzeBaseEditingWindow(cdsH, hPos, altAA, 'Human');
      const zebrafish = analyzeBaseEditingWindow(cdsZ, zfPos, altAA, 'Zebrafish');
      const mouse = analyzeBaseEditingWindow(cdsM, mmPos, altAA, 'Mouse');
      const umax = {
        human: (altAA && gH && !gH.splitCodon) ? designUmaxGuides(cdsH, hPos, altAA, 'Human', gH) : [],
        zebrafish: (altAA && gZ && !gZ.splitCodon) ? designUmaxGuides(cdsZ, zfPos, altAA, 'Zebrafish', gZ) : [],
        mouse: (altAA && gM && !gM.splitCodon) ? designUmaxGuides(cdsM, mmPos, altAA, 'Mouse', gM) : [],
      };
      const knockIn = {
        human: designKnockInPlan(gH, hPos, altAA, umax.human, human, 'Human'),
        zebrafish: designKnockInPlan(gZ, zfPos, altAA, umax.zebrafish, zebrafish, 'Zebrafish'),
        mouse: designKnockInPlan(gM, mmPos, altAA, umax.mouse, mouse, 'Mouse'),
      };
      return sendJSON(res, 200, {
        editing: { human, zebrafish, mouse },
        umax,
        knockIn,
        genomicWindowMeta: {
          human: gH ? { chrom: `chr${gH.chrom}`, assembly: gH.assembly, strand: gH.txStrand === -1 ? '-' : '+', codonStart: gH.gWinStart + 35, splitCodon: gH.splitCodon } : null,
          zebrafish: gZ ? { chrom: `chr${gZ.chrom}`, assembly: gZ.assembly, strand: gZ.txStrand === -1 ? '-' : '+', codonStart: gZ.gWinStart + 35, splitCodon: gZ.splitCodon } : null,
          mouse: gM ? { chrom: `chr${gM.chrom}`, assembly: gM.assembly, strand: gM.txStrand === -1 ? '-' : '+', codonStart: gM.gWinStart + 35, splitCodon: gM.splitCodon } : null,
        },
      });
    } catch (err) {
      return sendJSON(res, 502, { error: err.message || 'Base editing check failed' });
    }
  }

  // Lin et al. 2025 (NAR, PMC11915512) F0 Crispant Guide Designer endpoint
  if (url.pathname === '/api/f0-guides') {
    const prot = (url.searchParams.get('prot') || '').trim();
    const tx = (url.searchParams.get('tx') || '').trim();
    const domStart = Number(url.searchParams.get('domStart') || 0);
    const domEnd = Number(url.searchParams.get('domEnd') || 0);
    const domName = (url.searchParams.get('domName') || 'Functional domain').trim();
    const species = (url.searchParams.get('species') || 'Zebrafish').trim();
    const symbol = (url.searchParams.get('symbol') || '').trim();
    if (!prot && !tx && !symbol) return sendJSON(res, 400, { error: 'Missing required `prot`, `tx`, or `symbol` parameter.' });
    try {
      // Fast path (<1 ms): serve precomputed gapless GRCz12tu + shendurelab/Lindel guides for zebrafish
      if (symbol && /zebra|danio/i.test(species)) {
        const pre = await loadPrecomputedF0Guides(symbol);
        if (pre) return sendJSON(res, 200, { f0Guides: pre });
      }
      if (!prot && !tx) return sendJSON(res, 404, { error: `No precomputed F0 guides found for ${symbol}.` });
      const cds = await fetchCdsFromEnsemblProteinOrTx(tx, prot);
      if (!cds) return sendJSON(res, 404, { error: 'No CDS sequence available for this protein/transcript.' });
      const design = designLin2025F0Guides(cds, domStart, domEnd, domName, species, symbol);
      return sendJSON(res, 200, { f0Guides: design });
    } catch (err) {
      return sendJSON(res, 502, { error: err.message || 'F0 guide design failed' });
    }
  }

  // Endogenous Genotyping PCR + RFLP Assay Designer endpoint
  if (url.pathname === '/api/genotyping') {
    const hTx = (url.searchParams.get('hTx') || '').trim();
    const zfProt = (url.searchParams.get('zfProt') || '').trim();
    const mmProt = (url.searchParams.get('mmProt') || '').trim();
    const hPos = Number(url.searchParams.get('hPos') || 0);
    const zfPos = Number(url.searchParams.get('zfPos') || 0);
    const mmPos = Number(url.searchParams.get('mmPos') || 0);
    const altAA = (url.searchParams.get('alt') || '').trim().toUpperCase();
    if (!hPos && !zfPos && !mmPos) return sendJSON(res, 400, { error: 'Missing required position parameter.' });
    try {
      const [cdsH, cdsZ, cdsM] = await Promise.all([
        (hTx && hPos) ? fetchCdsFromEnsemblProteinOrTx(hTx, '') : Promise.resolve(''),
        (zfProt && zfPos) ? fetchCdsFromEnsemblProteinOrTx('', zfProt) : Promise.resolve(''),
        (mmProt && mmPos) ? fetchCdsFromEnsemblProteinOrTx('', mmProt) : Promise.resolve(''),
      ]);
      return sendJSON(res, 200, {
        genotyping: {
          human: designGenotypingAssay(cdsH, hPos, altAA, 'Human'),
          zebrafish: designGenotypingAssay(cdsZ, zfPos, altAA, 'Zebrafish'),
          mouse: designGenotypingAssay(cdsM, mmPos, altAA, 'Mouse'),
        },
      });
    } catch (err) {
      return sendJSON(res, 502, { error: err.message || 'Genotyping assay design failed' });
    }
  }

  // Complex / pathway partner fallback models (ZFIN / MGI mutant availability for STRING interactors)
  if (url.pathname === '/api/partner-models') {
    const partners = (url.searchParams.get('partners') || '').split(',').map((s) => s.trim()).filter(Boolean);
    const species = url.searchParams.get('species') === 'mouse' ? 'mouse' : 'zebrafish';
    if (!partners.length) return sendJSON(res, 200, { species, models: [] });
    try {
      const models = await fetchPartnerModels(partners, species);
      return sendJSON(res, 200, { species, models });
    } catch (err) {
      return sendJSON(res, 502, { error: err.message || 'Partner model lookup failed' });
    }
  }

  // Variant parse helper endpoint
  if (url.pathname === '/api/parse-variant') {
    const v = (url.searchParams.get('v') || '').trim();
    return sendJSON(res, 200, { variant: parseProteinVariant(v) });
  }

  // Non-protein variant resolver (c., g., splice, UTR, rsID, ClinVar VCV)
  if (url.pathname === '/api/resolve-variant') {
    const v = (url.searchParams.get('v') || '').trim();
    const gene = (url.searchParams.get('gene') || '').trim();
    if (!v) return sendJSON(res, 400, { error: 'Missing required `v` parameter.' });
    const pv = parseProteinVariant(v);
    if (pv) {
      return sendJSON(res, 200, {
        raw: v,
        kind: 'protein',
        normalized: pv.label,
        isSpliceOrNonCoding: false,
        proteinVariant: pv,
        recommendedAssays: [],
        source: 'local-parser',
        message: `Parsed protein variant ${pv.label}.`,
      });
    }
    try {
      const resolved = await resolveNonProteinVariant(v, gene);
      return sendJSON(res, 200, resolved);
    } catch (err) {
      return sendJSON(res, 502, { error: err.message || 'Variant resolution failed' });
    }
  }

  // Frozen report snapshot endpoints (citable pinned snapshots)
  if (url.pathname === '/api/snapshot' && req.method === 'POST') {
    try {
      const body = await readBody(req, 6 * 1024 * 1024);
      const parsed = JSON.parse(body || '{}');
      if (!parsed || typeof parsed !== 'object' || !parsed.data) {
        return sendJSON(res, 400, { error: 'Missing `data` payload to freeze.' });
      }
      const snap = await saveSnapshot(parsed);
      return sendJSON(res, 201, {
        id: snap.id,
        frozenAt: snap.frozenAt,
        pinnedSources: snap.pinnedSources,
        url: `/?snap=${snap.id}`,
      });
    } catch (err) {
      return sendJSON(res, 400, { error: err.message || 'Could not save snapshot' });
    }
  }

  const snapMatch = url.pathname.match(/^\/api\/snapshot\/([a-f0-9]{12})$/);
  if (snapMatch && req.method === 'GET') {
    const snap = await loadSnapshot(snapMatch[1]);
    if (!snap) return sendJSON(res, 404, { error: 'Snapshot not found (it may have expired after a container restart — load the downloaded JSON backup instead).' });
    return sendJSON(res, 200, snap);
  }

  // Clean REST alias: GET /api/gene/:symbol
  const geneSlugMatch = url.pathname.match(/^\/api\/gene\/([A-Za-z0-9_.:-]+)$/);
  if (geneSlugMatch && req.method === 'GET') {
    const q = decodeURIComponent(geneSlugMatch[1]).trim();
    const zf = (url.searchParams.get('zf') || '').trim();
    const mm = (url.searchParams.get('mm') || '').trim();
    try {
      const data = await aggregateGene(q, zf, mm);
      if (data.error) return sendJSON(res, data.code || 404, data);
      return sendJSON(res, 200, data);
    } catch (err) {
      return sendJSON(res, 500, { error: err.message || 'Internal server error' });
    }
  }

  // Splice-site & exon-context warning endpoint
  if (url.pathname === '/api/exon-context') {
    const txId = (url.searchParams.get('txId') || '').trim();
    const hPos = Number(url.searchParams.get('hPos') || 0);
    if (!txId || !hPos) return sendJSON(res, 400, { error: 'Missing required `txId` or `hPos` parameter.' });
    try {
      const ctx = await fetchExonContext(txId, hPos);
      return sendJSON(res, 200, { exonContext: ctx });
    } catch (err) {
      return sendJSON(res, 502, { error: err.message || 'Exon context lookup failed' });
    }
  }

  // Human / Zebrafish / Mouse cDNA SDM mutagenesis primer designer (NOT gRNA design)
  if (url.pathname === '/api/primers') {
    const hTx = (url.searchParams.get('hTx') || '').trim();
    const zfProt = (url.searchParams.get('zfProt') || '').trim();
    const mmProt = (url.searchParams.get('mmProt') || '').trim();
    const hPos = Number(url.searchParams.get('hPos') || 0);
    const zfPos = Number(url.searchParams.get('zfPos') || 0);
    const mmPos = Number(url.searchParams.get('mmPos') || 0);
    const altAA = (url.searchParams.get('alt') || '').trim().toUpperCase();
    if (!hPos) return sendJSON(res, 400, { error: 'Missing required `hPos` parameter.' });
    try {
      const [cdsH, cdsZ, cdsM] = await Promise.all([
        hTx ? fetchCdsFromEnsemblProteinOrTx(hTx, '') : Promise.resolve(''),
        (zfProt && zfPos) ? fetchCdsFromEnsemblProteinOrTx('', zfProt) : Promise.resolve(''),
        (mmProt && mmPos) ? fetchCdsFromEnsemblProteinOrTx('', mmProt) : Promise.resolve(''),
      ]);
      return sendJSON(res, 200, {
        primers: {
          human: designSdmPrimers(cdsH, hPos, altAA, 'Human'),
          zebrafish: designSdmPrimers(cdsZ, zfPos, altAA, 'Zebrafish'),
          mouse: designSdmPrimers(cdsM, mmPos, altAA, 'Mouse'),
        },
      });
    } catch (err) {
      return sendJSON(res, 502, { error: err.message || 'SDM primer design failed' });
    }
  }

  // Zebrafish pCS2+ SP6 rescue construct cloning primer designer (BamHI / XbaI preferred, auto-fallback)
  if (url.pathname === '/api/pcs2-primers') {
    const symbol = (url.searchParams.get('symbol') || '').trim();
    const prot = (url.searchParams.get('prot') || '').trim();
    const tx = (url.searchParams.get('tx') || '').trim();
    if (!symbol && !prot && !tx) return sendJSON(res, 400, { error: 'Missing required `symbol`, `prot`, or `tx` parameter.' });
    try {
      let rec = symbol ? await loadLocalZfCds(symbol) : null;
      if (!rec && (prot || tx)) {
        const cds = await fetchCdsFromEnsemblProteinOrTx(tx, prot);
        if (cds) rec = { symbol, txId: tx || prot, chrom: '', cds, source: 'Ensembl' };
      }
      if (!rec) return sendJSON(res, 404, { error: `No zebrafish CDS available for ${symbol || tx || prot}.` });
      const design = designPcs2Primers(rec.cds, rec);
      if (!design) return sendJSON(res, 422, { error: 'Zebrafish CDS too short for cloning primer design.' });
      return sendJSON(res, 200, { pcs2: design });
    } catch (err) {
      return sendJSON(res, 502, { error: err.message || 'pCS2+ cloning primer design failed' });
    }
  }

  // Single-guide dual-ohnolog targeting scanner (local GRCz12tu CDS)
  if (url.pathname === '/api/dual-ohnolog-guides') {
    const a = (url.searchParams.get('a') || '').trim();
    const b = (url.searchParams.get('b') || '').trim();
    if (!a || !b) return sendJSON(res, 400, { error: 'Missing required `a` and `b` zebrafish ohnolog symbols.' });
    try {
      const [recA, recB] = await Promise.all([loadLocalZfCds(a), loadLocalZfCds(b)]);
      if (!recA || !recB) {
        return sendJSON(res, 404, { error: `Local GRCz12tu CDS missing for ${!recA ? a : ''}${!recA && !recB ? ' and ' : ''}${!recB ? b : ''}.` });
      }
      const extractGuides = (cds) => {
        const map = new Map();
        const len = cds.length;
        for (let i = 20; i <= len - 3; i++) {
          if (cds[i + 1] === 'G' && cds[i + 2] === 'G') {
            const sp = cds.slice(i - 20, i);
            if (!map.has(sp)) map.set(sp, { spacer: sp, pam: cds.slice(i, i + 3), strand: '+', pos: i - 20, pct: Math.round(((i - 20) / len) * 100) });
          }
        }
        for (let i = 0; i <= len - 23; i++) {
          if (cds[i] === 'C' && cds[i + 1] === 'C') {
            const sp = revComp(cds.slice(i + 3, i + 23));
            if (!map.has(sp)) map.set(sp, { spacer: sp, pam: revComp(cds.slice(i, i + 3)), strand: '-', pos: i, pct: Math.round((i / len) * 100) });
          }
        }
        return map;
      };
      const mapA = extractGuides(recA.cds);
      const mapB = extractGuides(recB.cds);
      const shared = [];
      for (const [sp, ga] of mapA.entries()) {
        const gb = mapB.get(sp);
        if (!gb) continue;
        const gc = Math.round((([...sp].filter((c) => c === 'G' || c === 'C').length) / 20) * 100);
        const hasPolyT = sp.includes('TTTT');
        const score = Math.round(100 - Math.abs(gc - 55) * 0.8 - (ga.pct + gb.pct) * 0.25 - (hasPolyT ? 25 : 0));
        shared.push({
          spacer: sp,
          pamA: ga.pam,
          pamB: gb.pam,
          strandA: ga.strand,
          strandB: gb.strand,
          posA: ga.pos,
          posB: gb.pos,
          pctA: ga.pct,
          pctB: gb.pct,
          gcPct: gc,
          hasPolyT,
          score,
        });
      }
      shared.sort((x, y) => y.score - x.score);
      return sendJSON(res, 200, {
        a: { symbol: recA.symbol, txId: recA.txId, chrom: recA.chrom, cdsBp: recA.cds.length },
        b: { symbol: recB.symbol, txId: recB.txId, chrom: recB.chrom, cdsBp: recB.cds.length },
        sharedCount: shared.length,
        guides: shared.slice(0, 12),
        note: shared.length
          ? `${shared.length} exact 20-nt+NGG spacer(s) target both ${recA.symbol} and ${recB.symbol} — a single sgRNA may eliminate an entire microinjection arm.`
          : `No exact shared 20-nt+NGG coding spacer found between ${recA.symbol} and ${recB.symbol} — co-inject separate guides for each ohnolog.`,
      });
    } catch (err) {
      return sendJSON(res, 502, { error: err.message || 'Dual-ohnolog guide scan failed' });
    }
  }

  // Variant-in-model PubMed literature matcher
  if (url.pathname === '/api/variant-lit') {
    const gene = (url.searchParams.get('gene') || '').trim();
    const v = (url.searchParams.get('v') || '').trim();
    const sp = (url.searchParams.get('species') || 'both').trim();
    if (!gene || !v) return sendJSON(res, 400, { error: 'Missing required `gene` or `v` parameter.' });
    try {
      const lit = await fetchVariantLiterature(gene, v, sp);
      return sendJSON(res, 200, { literature: lit });
    } catch (err) {
      return sendJSON(res, 502, { error: err.message || 'Variant literature lookup failed' });
    }
  }

  // Full 3-species gene-family / paralog tree endpoint
  if (url.pathname === '/api/gene-family') {
    const ensg = (url.searchParams.get('ensg') || '').trim();
    const sym = (url.searchParams.get('symbol') || '').trim();
    if (!ensg) return sendJSON(res, 400, { error: 'Missing required `ensg` parameter.' });
    try {
      const family = await fetchGeneFamily(ensg, sym);
      return sendJSON(res, 200, { family });
    } catch (err) {
      return sendJSON(res, 502, { error: err.message || 'Gene family lookup failed' });
    }
  }

  // Mouse developmental stage expression matrix (Bgee v2 API)
  if (url.pathname === '/api/mouse-dev') {
    const ensg = (url.searchParams.get('ensg') || '').trim();
    const sym = (url.searchParams.get('symbol') || '').trim();
    if (!ensg) return sendJSON(res, 400, { error: 'Missing required `ensg` parameter.' });
    try {
      const mouseDev = await fetchMouseDevExpression(ensg, sym);
      return sendJSON(res, 200, { mouseDev });
    } catch (err) {
      return sendJSON(res, 502, { error: err.message || 'Mouse developmental expression lookup failed' });
    }
  }

  // Machine-readable API schema & REST documentation endpoint
  if (url.pathname === '/api/schema') {
    return sendJSON(res, 200, {
      name: 'TailFinBase REST API',
      version: '1.2.0',
      description: 'Clinical zebrafish (Danio rerio) and mouse (Mus musculus) rare-variant & gene exploration API.',
      baseUrl: `${url.protocol}//${url.host}`,
      endpoints: [
        { method: 'GET', path: '/api/health', params: [], description: 'Service status, cache count, and integrated data sources.' },
        { method: 'GET', path: '/api/gene/:symbol', params: ['zf', 'mm'], description: 'Full dual-vertebrate aggregated JSON payload for a human, zebrafish, or mouse gene.' },
        { method: 'GET', path: '/api/gene', params: ['q (required)', 'zf', 'mm'], description: 'Query-param form of the main gene aggregation endpoint.' },
        { method: 'POST', path: '/api/batch', params: ['body: { genes: string[] } | { text: string }'], description: 'Triage up to 35 candidate genes in parallel with suitability scores.' },
        { method: 'GET', path: '/api/suggest', params: ['q'], description: 'Autocomplete gene symbols across Human, Zebrafish, and Mouse.' },
        { method: 'GET', path: '/api/variant', params: ['gene', 'v', 'aliases'], description: 'Live GRCh38/dbNSFP pathogenicity scores (AlphaMissense, REVEL, CADD, gnomAD AF).' },
        { method: 'GET', path: '/api/variant-lit', params: ['gene', 'v', 'species'], description: 'PubMed literature check for exact variant models in zebrafish/mouse.' },
        { method: 'GET', path: '/api/exon-context', params: ['txId', 'hPos'], description: 'Exon number, codon coordinates, and splice-junction distance warning.' },
        { method: 'GET', path: '/api/primers', params: ['hTx', 'zfProt', 'mmProt', 'hPos', 'zfPos', 'mmPos', 'alt'], description: 'QuikChange-style cDNA SDM mutagenesis primer pairs with GC%/Tm flags.' },
        { method: 'GET', path: '/api/editing', params: ['hTx', 'zfProt', 'mmProt', 'hPos', 'zfPos', 'mmPos', 'alt'], description: 'Base-editing PAM window + 19-editor Varshney Lab UMAX ranked variant guides.' },
        { method: 'GET', path: '/api/f0-guides', params: ['prot', 'tx', 'domStart', 'domEnd', 'domName', 'species', 'symbol'], description: 'Lin et al. 2025 (PMC11915512) F0 crispant guide designer (first-half domain rule, ≥100 bp pair spacing, T7 oligos).' },
        { method: 'GET', path: '/api/genotyping', params: ['hTx', 'zfProt', 'mmProt', 'hPos', 'zfPos', 'mmPos', 'alt'], description: 'Flanking PCR genotyping primers (incl. M13F tag) and RFLP restriction sites gained/lost.' },
        { method: 'GET', path: '/api/msa', params: ['ensg', 'symbol'], description: '6-species micro-MSA conservation block (Hsa, Mmu, Rno, Xtr, Dre, Dme).' },
        { method: 'GET', path: '/api/gene-family', params: ['ensg', 'symbol'], description: 'Human paralog family from Ensembl Compara with % identity.' },
        { method: 'GET', path: '/api/mouse-dev', params: ['ensg', 'symbol'], description: 'Mouse developmental stage expression matrix (E6.5–Adult) from Bgee v2.' },
        { method: 'GET', path: '/api/daniocell', params: ['q'], description: 'Local sharded Daniocell 2023 scRNA-seq profile (3–120 hpf).' },
        { method: 'GET', path: '/api/gencc', params: ['q'], description: 'Local sharded GenCC gene–disease validity assertions.' },
        { method: 'GET', path: '/api/partner-models', params: ['partners', 'species'], description: 'ZFIN/MGI allele & phenotype counts for STRING complex partners.' },
        { method: 'GET', path: '/api/alphafold-pdb', params: ['acc'], description: 'CORS-safe AlphaFold PDB proxy for 3Dmol.js viewer.' },
        { method: 'GET', path: '/api/local-manifest', params: [], description: 'Build timestamps, gene counts, and refresh cadence for local sharded indexes.' },
        { method: 'GET', path: '/api/schema', params: [], description: 'This OpenAPI-lite JSON schema document.' },
      ],
    });
  }

  // Local sharded dataset manifest & refresh schedule endpoint
  if (url.pathname === '/api/local-manifest') {
    try {
      const m = JSON.parse(await fs.readFile(path.join(__dirname, 'data', 'manifest.json'), 'utf-8'));
      return sendJSON(res, 200, m);
    } catch {
      return sendJSON(res, 404, { error: 'No data/manifest.json found. Run `npm run refresh-data`.' });
    }
  }

  // Global ClinVar AA conservation benchmark (3.63M coding variants: MANE v1.5 ↔ GRCm39 ↔ GRCz12tu)
  if (url.pathname === '/api/clinvar-conservation') {
    try {
      const s = JSON.parse(await fs.readFile(path.join(__dirname, 'data', 'clinvar_conservation_stats.json'), 'utf-8'));
      return sendJSON(res, 200, s);
    } catch {
      return sendJSON(res, 404, { error: 'No data/clinvar_conservation_stats.json found.' });
    }
  }

  // Precomputed Vertebrate Modelability Atlas (3.63M ClinVar variants: conservation + PAM + orthology + LoF constraint)
  if (url.pathname === '/api/modelability-atlas') {
    try {
      const s = JSON.parse(await fs.readFile(path.join(__dirname, 'data', 'modelability_atlas_summary.json'), 'utf-8'));
      return sendJSON(res, 200, s);
    } catch {
      return sendJSON(res, 404, { error: 'No data/modelability_atlas_summary.json found.' });
    }
  }
  if (url.pathname === '/api/modelability-atlas/download') {
    try {
      const buf = await fs.readFile(path.join(__dirname, 'data', 'modelability_atlas_genes.csv.gz'));
      res.writeHead(200, {
        ...SECURITY_HEADERS,
        'Content-Type': 'application/gzip',
        'Content-Disposition': 'attachment; filename="tailfinbase_vertebrate_modelability_atlas_genes.csv.gz"',
        'Content-Length': buf.length,
        'Cache-Control': 'public, max-age=86400',
      });
      return res.end(buf);
    } catch {
      return sendJSON(res, 404, { error: 'No data/modelability_atlas_genes.csv.gz found.' });
    }
  }

  // MaveDB Deep Mutational Scanning (DMS) lookup (BUDDY-inspired)
  if (url.pathname === '/api/mavedb') {
    const symbol = (url.searchParams.get('symbol') || '').trim().toUpperCase();
    if (!symbol) return sendJSON(res, 400, { error: 'Missing required `symbol` parameter.' });
    const ck = `mavedb:${symbol}`;
    const hit = getCache(ck);
    if (hit) return sendJSON(res, 200, hit);
    try {
      const mave = await fetchJSON(
        'https://api.mavedb.org/api/v1/experiments/search',
        {
          method: 'POST',
          headers: { 'Content-Type': 'application/json', Accept: 'application/json' },
          body: JSON.stringify({ text: symbol }),
        },
        7000
      );
      const rawArr = Array.isArray(mave?.data) ? mave.data : [];
      const symRe = new RegExp(`\\b${symbol.replace(/[.*+?^${}()|[\]\\]/g, '\\$&')}\\b`, 'i');
      // Include matches mentioning exact symbol OR top 3 if TP53/p53 style alias matches
      const filtered = rawArr.filter((e) => {
        const hay = `${e.title || ''} ${e.shortDescription || ''} ${(e.targetGenes || []).map((t) => t?.name || '').join(' ')}`;
        return symRe.test(hay) || (symbol === 'TP53' && /\bp53\b/i.test(hay));
      });
      const exps = (filtered.length ? filtered : rawArr.slice(0, 0)).slice(0, 6).map((e) => ({
        urn: e.urn || '',
        title: e.title || 'Untitled MaveDB experiment',
        shortDescription: String(e.shortDescription || '').slice(0, 220),
        scoreSetUrns: Array.isArray(e.scoreSetUrns) ? e.scoreSetUrns : [],
        url: e.urn ? `https://www.mavedb.org/experiments/${encodeURIComponent(e.urn)}` : `https://www.mavedb.org/search/?search=${encodeURIComponent(symbol)}`,
      }));
      const out = { symbol, total: filtered.length, experiments: exps };
      setCache(ck, out);
      return sendJSON(res, 200, out);
    } catch (err) {
      return sendJSON(res, 502, { error: err.message || 'MaveDB lookup failed' });
    }
  }

  // Offline ClinVar P/LP per-variant AA conservation lookup (151,355 missense/nonsense variants)
  if (url.pathname === '/api/clinvar-variant') {
    const gene = (url.searchParams.get('gene') || '').trim().toLowerCase();
    const rawVar = (url.searchParams.get('var') || '').trim();
    if (!gene || !rawVar) return sendJSON(res, 400, { error: 'Missing required `gene` and `var` parameters.' });
    const aa3 = { Ala:'A',Arg:'R',Asn:'N',Asp:'D',Cys:'C',Gln:'Q',Glu:'E',Gly:'G',His:'H',Ile:'I',Leu:'L',Lys:'K',Met:'M',Phe:'F',Pro:'P',Ser:'S',Thr:'T',Trp:'W',Tyr:'Y',Val:'V',Ter:'*',Stop:'*' };
    const norm = (x) => aa3[x] || x.toUpperCase();
    const m = rawVar.replace(/^p\./i, '').match(/^([A-Za-z]{1,3})(\d+)([A-Za-z*]{1,4})$/);
    if (!m) return sendJSON(res, 400, { error: 'Unrecognized protein variant format.' });
    const vkey = `${norm(m[1])}${m[2]}${norm(m[3])}`;
    const bucket = /^[a-z0-9]/.test(gene) ? gene[0] : '_';
    try {
      if (!localShardCaches.has('clinvar_plp')) localShardCaches.set('clinvar_plp', new Map());
      const cache = localShardCaches.get('clinvar_plp');
      let shard = cache.get(bucket);
      if (shard === undefined) {
        const gz = await fs.readFile(path.join(__dirname, 'data', 'clinvar_plp', `cv_${bucket}.json.gz`));
        shard = JSON.parse((await gunzipAsync(gz)).toString('utf-8'));
        cache.set(bucket, shard);
      }
      const gMap = shard?.[gene];
      const rec = gMap?.[vkey];
      if (!rec) return sendJSON(res, 404, { error: `Variant ${vkey} not found in offline ClinVar P/LP index for ${gene.toUpperCase()}.` });
      const [mmPos, mmAa, mmExact, mmFlank, zfPos, zfAa, zfExact, zfFlank, cat, stars, vid] = rec;
      return sendJSON(res, 200, {
        gene: gene.toUpperCase(),
        variant: vkey,
        variationId: vid,
        clinCat: cat,
        reviewStars: stars,
        mouse: { pos: mmPos, aa: mmAa, exact: Boolean(mmExact), flankPct: mmFlank },
        zebrafish: { pos: zfPos, aa: zfAa, exact: Boolean(zfExact), flankPct: zfFlank },
        bothExact: Boolean(mmExact && zfExact),
      });
    } catch {
      return sendJSON(res, 500, { error: 'Offline ClinVar P/LP lookup failed.' });
    }
  }

  // HPO-First ("Reverse") Gene Search — Exomiser-lite via Monarch v3 + local conservation enrichment
  if (url.pathname === '/api/hpo-search') {
    const q = (url.searchParams.get('q') || '').trim();
    if (!q) return sendJSON(res, 400, { error: 'Missing required `q` parameter (comma-separated phenotypes or HP IDs).' });
    const terms = q.split(/[,;\n]+/).map((t) => t.trim()).filter(Boolean).slice(0, 5);
    try {
      // Resolve each term to an HP:xxxxxxx ID
      const resolved = [];
      for (const term of terms) {
        if (/^HP:\d{7}$/i.test(term)) {
          resolved.push({ id: term.toUpperCase(), label: term.toUpperCase() });
          continue;
        }
        const sr = await fetchJSON(`https://api.monarchinitiative.org/v3/api/search?q=${encodeURIComponent(term)}&category=biolink:PhenotypicFeature&limit=10`, {}, 5000);
        const hit = (sr.data?.items || []).find((x) => x.id && x.id.startsWith('HP:'));
        if (hit) {
          resolved.push({ id: hit.id, label: hit.name || term });
        }
      }
      if (!resolved.length) return sendJSON(res, 200, { terms: [], results: [] });

      // Query human genes associated with each HPO term
      const geneHits = new Map();
      await Promise.all(resolved.map(async (hp) => {
        const ar = await fetchJSON(`https://api.monarchinitiative.org/v3/api/association?category=biolink:GeneToPhenotypicFeatureAssociation&object=${encodeURIComponent(hp.id)}&subject_taxon=NCBITaxon:9606&limit=60`, {}, 6000);
        for (const item of (ar.data?.items || [])) {
          const sym = (item.subject_label || '').trim().toUpperCase();
          if (!sym) continue;
          const prev = geneHits.get(sym) || { symbol: sym, id: item.subject || '', matchedTerms: [], matchCount: 0 };
          if (!prev.matchedTerms.includes(hp.label)) {
            prev.matchedTerms.push(hp.label);
            prev.matchCount++;
          }
          geneHits.set(sym, prev);
        }
      }));

      // Enrich top candidates with local ClinVar conservation & 3-species orthology
      let cvMap = localShardCaches.get('__clinvar_gene_cons__');
      if (!cvMap) {
        try {
          const gz = await fs.readFile(path.join(__dirname, 'data', 'clinvar_gene_conservation.json.gz'));
          cvMap = JSON.parse((await gunzipAsync(gz)).toString('utf-8'));
          localShardCaches.set('__clinvar_gene_cons__', cvMap);
        } catch { cvMap = {}; }
      }
      const ranked = [...geneHits.values()]
        .sort((a, b) => b.matchCount - a.matchCount || a.symbol.localeCompare(b.symbol))
        .slice(0, 40);

      const results = await Promise.all(ranked.map(async (g) => {
        const o3 = await lookupLocalShard('orthology_3sp', g.symbol, []);
        const cv = cvMap?.[g.symbol];
        const plpN = cv?.[0] || 0;
        const plpZf = cv?.[2] || 0;
        const plpZfPct = plpN > 0 ? Math.round((1000 * plpZf) / plpN) / 10 : null;
        return {
          symbol: g.symbol,
          matchCount: g.matchCount,
          matchedTerms: g.matchedTerms,
          zfSupported: Boolean(o3?.zfSupported),
          zfStructOnly: Boolean(o3?.zfStructOnly),
          mmSupported: Boolean(o3?.mmSupported),
          zfSymbols: o3?.zfSymbols?.slice(0, 2) || [],
          mmSymbols: o3?.mmSymbols?.slice(0, 2) || [],
          plpTotal: plpN,
          plpZfExact: plpZf,
          plpZfPct,
        };
      }));

      results.sort((a, b) =>
        b.matchCount - a.matchCount
        || (b.zfSupported ? 1 : 0) - (a.zfSupported ? 1 : 0)
        || (b.plpZfPct ?? -1) - (a.plpZfPct ?? -1)
        || a.symbol.localeCompare(b.symbol)
      );

      return sendJSON(res, 200, { terms: resolved, results: results.slice(0, 25) });
    } catch (err) {
      return sendJSON(res, 502, { error: err.message || 'HPO reverse search failed.' });
    }
  }

  // TailFinBase-MCP Discovery & Streamable JSON-RPC 2.0 Endpoint
  const MCP_TOOLS = [
    { name: 'get_gene_report', description: 'Get integrated human, zebrafish, and mouse clinical/orthology/expression report for a gene.', inputSchema: { type: 'object', properties: { symbol: { type: 'string' } }, required: ['symbol'] } },
    { name: 'get_f0_guides', description: 'Get precomputed gapless GRCz12tu Lin et al. 2025 + shendurelab/Lindel F0 knockout sgRNAs for a zebrafish gene.', inputSchema: { type: 'object', properties: { symbol: { type: 'string' } }, required: ['symbol'] } },
    { name: 'get_pcs2_cloning_primers', description: 'Design pCS2+ SP6 rescue cloning primers (BamHI+XbaI preferred, auto-fallback) from local GRCz12tu CDS.', inputSchema: { type: 'object', properties: { symbol: { type: 'string' } }, required: ['symbol'] } },
    { name: 'get_clinvar_conservation', description: 'Return the global 3.63M-variant ClinVar amino-acid conservation benchmark across MANE v1.5, GRCm39, and GRCz12tu.', inputSchema: { type: 'object', properties: {} } },
    { name: 'get_clinvar_variant', description: 'Offline lookup of a ClinVar P/LP missense/nonsense variant for exact mouse and zebrafish residue conservation.', inputSchema: { type: 'object', properties: { gene: { type: 'string' }, variant: { type: 'string' } }, required: ['gene', 'variant'] } },
    { name: 'get_clingen_dosage', description: 'Return ClinGen GRCh38 haploinsufficiency (HI) and triplosensitivity (TS) curations for a human gene.', inputSchema: { type: 'object', properties: { symbol: { type: 'string' } }, required: ['symbol'] } },
  ];

  if (url.pathname === '/api/mcp-info') {
    return sendJSON(res, 200, {
      name: 'tailfinbase-mcp',
      version: '1.0.0',
      protocol: 'MCP JSON-RPC 2.0 (Streamable HTTP)',
      endpoint: '/mcp',
      tools: MCP_TOOLS,
    });
  }

  if (url.pathname === '/mcp' && req.method === 'POST') {
    let body = '';
    for await (const chunk of req) body += chunk;
    let rpc;
    try { rpc = JSON.parse(body || '{}'); } catch { return sendJSON(res, 400, { jsonrpc: '2.0', error: { code: -32700, message: 'Parse error' }, id: null }); }
    const { id = null, method, params = {} } = rpc;
    if (method === 'initialize') {
      return sendJSON(res, 200, { jsonrpc: '2.0', id, result: { protocolVersion: '2024-11-05', serverInfo: { name: 'tailfinbase-mcp', version: '1.0.0' }, capabilities: { tools: {} } } });
    }
    if (method === 'tools/list') {
      return sendJSON(res, 200, { jsonrpc: '2.0', id, result: { tools: MCP_TOOLS } });
    }
    if (method === 'tools/call') {
      const tName = params.name;
      const args = params.arguments || {};
      try {
        let payload = null;
        if (tName === 'get_gene_report') {
          const d = await aggregateGene(String(args.symbol || '').trim());
          payload = { human: { symbol: d.human?.symbol, gnomad: d.human?.gnomad, orthology3sp: d.human?.orthology3sp, orthologyGroup: d.human?.orthologyGroup, clinvarConservation: d.human?.clinvarConservation, clingenDosage: d.human?.clingenDosage }, zebrafish: d.selectedZebrafish?.symbol, mouse: d.selectedMouse?.symbol };
        } else if (tName === 'get_f0_guides') {
          payload = await loadPrecomputedF0Guides(String(args.symbol || '').trim());
        } else if (tName === 'get_pcs2_cloning_primers') {
          const rec = await loadLocalZfCds(String(args.symbol || '').trim());
          payload = rec ? designPcs2Primers(rec.cds, rec) : null;
        } else if (tName === 'get_clinvar_conservation') {
          payload = JSON.parse(await fs.readFile(path.join(__dirname, 'data', 'clinvar_conservation_stats.json'), 'utf-8'));
        } else if (tName === 'get_clinvar_variant') {
          const gene = String(args.gene || '').trim().toLowerCase();
          const m = String(args.variant || '').replace(/^p\./i, '').match(/^([A-Z])(\d+)([A-Z*])$/i);
          if (gene && m) {
            const b = /^[a-z0-9]/.test(gene) ? gene[0] : '_';
            const gz = await fs.readFile(path.join(__dirname, 'data', 'clinvar_plp', `cv_${b}.json.gz`));
            const sh = JSON.parse((await gunzipAsync(gz)).toString('utf-8'));
            payload = sh?.[gene]?.[`${m[1].toUpperCase()}${m[2]}${m[3].toUpperCase()}`] || null;
          }
        } else if (tName === 'get_clingen_dosage') {
          const gz = await fs.readFile(path.join(__dirname, 'data', 'clingen_dosage.json.gz'));
          const cg = JSON.parse((await gunzipAsync(gz)).toString('utf-8'));
          payload = cg[String(args.symbol || '').trim().toUpperCase()] || null;
        } else {
          return sendJSON(res, 200, { jsonrpc: '2.0', id, error: { code: -32601, message: `Unknown tool: ${tName}` } });
        }
        return sendJSON(res, 200, { jsonrpc: '2.0', id, result: { content: [{ type: 'text', text: JSON.stringify(payload, null, 2) }] } });
      } catch (err) {
        return sendJSON(res, 200, { jsonrpc: '2.0', id, result: { isError: true, content: [{ type: 'text', text: String(err.message || err) }] } });
      }
    }
    return sendJSON(res, 200, { jsonrpc: '2.0', id, error: { code: -32601, message: `Method not found: ${method}` } });
  }

  // Static files (with SSR hydration when requesting /?q=...)
  let filePath = url.pathname === '/' ? '/index.html' : url.pathname;
  const safePath = path.normalize(filePath).replace(/^(\.\.[/\\])+/, '');
  const absPath = path.join(PUBLIC_DIR, safePath);
  if (!absPath.startsWith(PUBLIC_DIR)) {
    res.writeHead(403);
    return res.end('Forbidden');
  }
  const renderIndex = async () => {
    let indexHtml = await fs.readFile(path.join(PUBLIC_DIR, 'index.html'), 'utf-8');
    const q = (url.searchParams.get('q') || '').trim();
    const zf = (url.searchParams.get('zf') || '').trim();
    const mm = (url.searchParams.get('mm') || '').trim();
    const vParam = (url.searchParams.get('v') || '').trim();
    if (q) {
      try {
        const data = await aggregateGene(q, zf, mm);
        let initVar = null;
        if (vParam && data?.human?.symbol) {
          try {
            initVar = await fetchVariantScores(data.human.symbol, vParam, data.human.aliases || []);
          } catch {
            initVar = null;
          }
        }
        const safeJson = JSON.stringify(data).replace(/</g, '\\u003c').replace(/>/g, '\\u003e');
        const safeVar = JSON.stringify(initVar).replace(/</g, '\\u003c').replace(/>/g, '\\u003e');
        indexHtml = indexHtml.replace(
          '</head>',
          `<script>window.__INITIAL_GENE__ = ${safeJson};window.__INITIAL_VARIANT__ = ${safeVar};</script></head>`
        );
      } catch (err) {
        const safeErr = JSON.stringify({ error: err.message || 'Failed to load gene' }).replace(/</g, '\\u003c');
        indexHtml = indexHtml.replace(
          '</head>',
          `<script>window.__INITIAL_GENE__ = ${safeErr};</script></head>`
        );
      }
    }
    sendCompressed(res, 200, { 'Content-Type': 'text/html; charset=utf-8', 'Cache-Control': 'no-store' }, indexHtml);
  };
  if (url.pathname === '/' || url.pathname === '/index.html') {
    try {
      return await renderIndex();
    } catch {
      res.writeHead(500, SECURITY_HEADERS);
      return res.end('Internal server error');
    }
  }
  try {
    const content = await fs.readFile(absPath);
    const ext = path.extname(absPath);
    const compressible = /\.(js|css|html|svg|json|txt)$/i.test(ext);
    const headers = {
      'Content-Type': MIME[ext] || 'application/octet-stream',
      'Cache-Control': /\.(svg|png|ico|woff2?)$/i.test(ext) ? 'public, max-age=86400' : 'no-cache',
    };
    if (compressible) sendCompressed(res, 200, headers, content);
    else {
      res.writeHead(200, { ...SECURITY_HEADERS, ...headers });
      res.end(content);
    }
  } catch {
    try {
      return await renderIndex();
    } catch {
      res.writeHead(404, SECURITY_HEADERS);
      res.end('Not found');
    }
  }
});

server.listen(PORT, '0.0.0.0', () => {
  console.log(`TailFinBase listening on http://localhost:${PORT}`);
  if (process.env.PREWARM === '1') {
    setTimeout(async () => {
      for (const sym of ['KARS1', 'FGFR3', 'SCN1A']) {
        try { await aggregateGene(sym); } catch {}
      }
    }, 1500).unref();
  }
});

for (const sig of ['SIGTERM', 'SIGINT']) {
  process.on(sig, () => {
    console.log(`Received ${sig}, shutting down TailFinBase gracefully…`);
    server.close(() => process.exit(0));
    setTimeout(() => process.exit(0), 5000).unref();
  });
}
