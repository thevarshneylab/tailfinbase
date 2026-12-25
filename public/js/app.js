import {
  esc, sanitizeZfinHtml, fmtNum, fmtDec, fmtAF, EXAMPLE_GENES, AA1_TO_3,
  parseProteinVariant, analyzeAlignmentAt, computeDomainConservation,
  computePhenotypeConcordance, computeSuitabilityScore, detectIsoformOffset,
  parsePatientTerms, textMatchesPatient, formatBatchCSV,
  computePdbProximity, computeACMGEvidence, computeTissueCrosswalk, computeAssayPlan,
  matchModelAllelesToVariant, enrichDrugForZebrafish,
  DEV_STAGE_ANCHORS, computeDevStageMapping,
  buildMethodsParagraph, buildCitationsBundle,
  computeInheritanceModelMap, computeGeneticCompensationRisk,
  computeDecisionMatrix, recommendTransgenicLines,
  findPTMsNearVariant, computeEssentialityRisk, findClinVarVUSNearVariant,
  extractGenesFromVcfText, buildPcs2GenBank, buildOrderSheetCsv,
  computeMechanismEstimate, designWobbleRescueCds, buildAmpliconRepairPreview,
  analyzeConstructTagging, designQpcrPrimers, computeOhnologCoexpression,
  buildDevAssayTimeline, computeInjectionMatrix,
  classifyVariantInput, DEFAULT_SUITABILITY_WEIGHTS, SUITABILITY_CALIBRATION_BENCHMARK,
  computeFallbackOrganisms, crossRefAllelesWithLit,
  computeSingleGeneHpoConcordance, buildPhenopacketJson, parsePhenopacketJson,
  computeTractabilityScore, mapHpoToConcreteAssays, computeScreenabilityScore,
  computeHumanizeVsKnockIn, computeMaternalZygoticStrategy,
  superposePdbOntoHuman, classifyClinvarTriage,
  findRflpSiteChanges, computePerResidueDivergence, buildMultiVariantMatrix, buildStructuredAiPrompt,
  clinSigTone, formatMarkdownReport,
} from './utils.js';
import {
  renderDomainTrackSVG, mergePrimaryDomains, renderAlignmentStrip,
  renderExpressionHeatmap, renderStringNetworkSVG,
  renderDaniocellDotPlot, renderDaniocellTimecourseSVG,
  renderOhnologDualTimecourseSVG, renderMicroMSABlock,
  buildFigAConservationSVG, buildFigBPcs2ConstructSVG, buildFigCExperimentalPlanSVG,
} from './visuals.js';

function loadSavedSuitabilityWeights() {
  try {
    const raw = localStorage.getItem('tfb_suit_weights');
    if (raw) {
      const p = JSON.parse(raw);
      if (p && typeof p === 'object') return { ...DEFAULT_SUITABILITY_WEIGHTS, ...p };
    }
  } catch { /* ignore */ }
  return { ...DEFAULT_SUITABILITY_WEIGHTS };
}

// ─── State ───
const state = {
  data: null,
  query: '',
  variantRaw: '',
  parsedVariant: null,
  variantNotice: null, // resolution result or error message for c./g./rsID/VCV
  variant2Raw: '',
  parsedVariant2: null,
  variantNotice2: null,
  moiOverride: '',
  suitabilityWeights: loadSavedSuitabilityWeights(),
  suitWeightsOpen: false,
  frozenSnapshot: null, // { id, frozenAt, pinnedSources }
  genotypingData: null,
  genotypingKey: '',
  genotypingLoading: false,
  variantScores: null,
  variantScoresKey: '',
  variantScoresLoading: false,
  msaData: null,
  msaKey: '',
  msaLoading: false,
  editingData: null,
  editingKey: '',
  editingLoading: false,
  umaxData: null,
  knockInData: null,
  f0Guides: null,
  f0GuidesKey: '',
  f0GuidesLoading: false,
  pcs2: null,
  pcs2Key: '',
  pcs2Loading: false,
  dualOhnologData: null,
  dualOhnologKey: '',
  dualOhnologLoading: false,
  exonContext: null,
  exonContextKey: '',
  exonContextLoading: false,
  primersData: null,
  primersKey: '',
  primersLoading: false,
  variantLit: null,
  variantLitKey: '',
  variantLitLoading: false,
  geneFamily: null,
  geneFamilyKey: '',
  geneFamilyLoading: false,
  mouseDev: null,
  mouseDevKey: '',
  mouseDevLoading: false,
  devStagePct: 55,
  pdbProx: null,
  af3dShowOverlay: true,
  partnerModels: [],
  partnerModelsKey: '',
  partnerModelsLoading: false,
  af3dOpen: false,
  af3dColorMode: 'plddt',
  af3dSuperpose: false,
  af3dDivergenceColor: false,
  af3dRmsd: null,
  af3dSpin: false,
  aiClassroomSafe: false,
  multiVarRaw: '',
  mavedb: null,
  mavedbKey: '',
  mavedbLoading: false,
  mavedbError: null,
  patientPhenoRaw: '',
  batchText: 'KARS1\nSCN1A\nTP53\nSHH\nNF1\nSOX10\nCHD7\nFGFR3\nDMD',
  batchRows: [],
  batchSort: { key: 'zfScore', dir: -1 },
  batchLoading: false,
  activeSpecies: 'zebrafish', // 'zebrafish' | 'mouse' (active species for deep-dive tabs)
  activeTab: 'overview',
  alleleFilter: 'all',
  alleleSearch: '',
  phenoSearch: '',
  clinvarFilter: 'all',
  exprFilter: '',
  bookmarks: loadBookmarks(),
};

const BM_KEY = 'tailfinbase_bookmarks_v1';
const THEME_KEY = 'tailfinbase_theme_v1';

function loadBookmarks() {
  try {
    return JSON.parse(localStorage.getItem(BM_KEY) || localStorage.getItem('daniomarrvel_bookmarks_v1') || '[]');
  } catch { return []; }
}
function saveBookmarks() {
  localStorage.setItem(BM_KEY, JSON.stringify(state.bookmarks));
  renderBookmarksBadge();
}

const $ = (id) => document.getElementById(id);

function showToast(msg) {
  const el = $('toast');
  el.textContent = msg;
  el.classList.add('show');
  clearTimeout(showToast._t);
  showToast._t = setTimeout(() => el.classList.remove('show'), 2600);
}

// ─── Active Model Helpers ───
function getModel(speciesKey = state.activeSpecies) {
  const d = state.data;
  if (!d) return null;
  if (speciesKey === 'mouse') return d.selectedMouse || d.selectedZebrafish || null;
  return d.selectedZebrafish || d.selectedMouse || null;
}

function modDbInfo(model) {
  const isMouse = model?.speciesKey === 'mouse';
  return {
    isMouse,
    label: isMouse ? 'Mouse' : 'Zebrafish',
    latin: isMouse ? 'Mus musculus' : 'Danio rerio',
    db: isMouse ? 'MGI' : 'ZFIN',
    taxid: isMouse ? 10090 : 7955,
    ensemblSpecies: isMouse ? 'Mus_musculus' : 'Danio_rerio',
    geneUrl: (id) => isMouse
      ? `https://www.informatics.jax.org/marker/${encodeURIComponent(id)}`
      : `https://zfin.org/${encodeURIComponent(String(id).replace(/^ZFIN:/, ''))}`,
    alleleUrl: (id) => isMouse
      ? (String(id).startsWith('MGI:') ? `https://www.informatics.jax.org/accession/${encodeURIComponent(id)}` : `https://www.alliancegenome.org/allele/${encodeURIComponent(id)}`)
      : `https://zfin.org/${encodeURIComponent(String(id).replace(/^ZFIN:/, ''))}`,
    modelUrl: (id) => isMouse
      ? `https://www.alliancegenome.org/gene/${encodeURIComponent(model.modId || '')}`
      : `https://zfin.org/${encodeURIComponent(String(id).replace(/^ZFIN:/, ''))}`,
  };
}

function getAlignmentFor(model) {
  if (!model?.orthology?.alignSeqHuman) return null;
  const targetSeq = model.orthology.alignSeqTarget || model.orthology.alignSeqFish;
  if (!targetSeq || !state.parsedVariant) return null;
  return analyzeAlignmentAt(
    model.orthology.alignSeqHuman,
    targetSeq,
    state.parsedVariant.pos,
    state.parsedVariant.ref,
    20,
    model.speciesKey === 'mouse' ? 'mouse' : 'zebrafish'
  );
}

// ─── Theme ───
function applyTheme(theme) {
  document.documentElement.setAttribute('data-theme', theme);
  localStorage.setItem(THEME_KEY, theme);
  const dark = theme === 'dark';
  $('theme-icon-moon').classList.toggle('hidden', dark);
  $('theme-icon-sun').classList.toggle('hidden', !dark);
}
function initTheme() {
  applyTheme(localStorage.getItem(THEME_KEY) || localStorage.getItem('daniomarrvel_theme_v1') || 'light');
}

// ─── URL Sync & Dynamic Share Link ───
function syncURL() {
  const params = new URLSearchParams();
  if (state.query) params.set('q', state.query);
  if (state.variantRaw) params.set('v', state.variantRaw);
  const zfSym = state.data?.selectedZebrafish?.symbol;
  if (zfSym && state.data?.hasOhnologDuplication) params.set('zf', zfSym);
  if (state.activeSpecies === 'mouse') params.set('sp', 'mouse');
  if (state.patientPhenoRaw.trim()) params.set('hpo', state.patientPhenoRaw.trim());
  const qs = params.toString();
  history.replaceState(null, '', qs ? `/?${qs}` : '/');
}

function copyShareLink() {
  syncURL();
  const url = window.location.href;
  navigator.clipboard?.writeText(url)
    .then(() => showToast('Copied shareable variant-board link!'))
    .catch(() => showToast(url));
}

// ─── Autocomplete ───
function bindAutocomplete(inputEl, menuEl, onSelect) {
  let timer = null;
  let items = [];
  let activeIdx = -1;
  const close = () => { menuEl.classList.remove('open'); menuEl.innerHTML = ''; activeIdx = -1; };

  inputEl.addEventListener('input', () => {
    clearTimeout(timer);
    const q = inputEl.value.trim();
    if (q.length < 2) { close(); return; }
    timer = setTimeout(async () => {
      try {
        const res = await fetch(`/api/suggest?q=${encodeURIComponent(q)}`);
        const json = await res.json();
        items = json.suggestions || [];
        if (!items.length || document.activeElement !== inputEl) { close(); return; }
        activeIdx = -1;
        menuEl.innerHTML = items.map((s, i) => {
          const cls = s.species === 'human' ? 'tag-human' : s.species === 'mouse' ? 'tag-mouse' : 'tag-fish';
          const lbl = s.species === 'human' ? 'Human' : s.species === 'mouse' ? 'Mouse' : 'Zebrafish';
          return `<button type="button" class="suggest-item" data-idx="${i}" role="option">
            <span class="suggest-main">
              <span class="suggest-sym">${esc(s.symbol)}</span>
              <span class="suggest-name">${esc(s.name)}</span>
            </span>
            <span class="suggest-tag ${cls}">${lbl}</span>
          </button>`;
        }).join('');
        menuEl.classList.add('open');
      } catch {
        close();
      }
    }, 180);
  });

  menuEl.addEventListener('mousedown', (e) => {
    const btn = e.target.closest('.suggest-item');
    if (!btn) return;
    e.preventDefault();
    const item = items[Number(btn.dataset.idx)];
    if (item) {
      inputEl.value = item.symbol;
      close();
      onSelect(item.symbol);
    }
  });

  inputEl.addEventListener('keydown', (e) => {
    if (!menuEl.classList.contains('open')) return;
    if (e.key === 'ArrowDown') { e.preventDefault(); activeIdx = (activeIdx + 1) % items.length; }
    else if (e.key === 'ArrowUp') { e.preventDefault(); activeIdx = (activeIdx - 1 + items.length) % items.length; }
    else if (e.key === 'Enter' && activeIdx >= 0) {
      e.preventDefault();
      const item = items[activeIdx];
      inputEl.value = item.symbol;
      close();
      onSelect(item.symbol);
      return;
    } else if (e.key === 'Escape') { close(); return; }
    else return;
    menuEl.querySelectorAll('.suggest-item').forEach((el, i) => el.classList.toggle('active', i === activeIdx));
  });

  inputEl.addEventListener('blur', () => setTimeout(close, 140));
}

// ─── Navigation / Loading ───
function showHero() {
  state.data = null;
  state.query = '';
  state.variantRaw = '';
  state.parsedVariant = null;
  $('hero-view').classList.remove('hidden');
  $('workspace-view').classList.add('hidden');
  $('batch-view')?.classList.add('hidden');
  $('topbar-search-form').classList.add('hidden');
  $('export-toggle').classList.add('hidden');
  document.title = 'TailFinBase — Zebrafish & Mouse Model Explorer';
  syncURL();
}

function applyLoadedGene(json, q, variant, zfPreferred, mmPreferred) {
  state.data = json;
  state.query = q;
  state.variantRaw = (variant || '').trim();
  state.parsedVariant = parseProteinVariant(state.variantRaw);
  state.variantNotice = null;
  if (state.variantRaw && !state.parsedVariant) {
    resolveVariantInputIfNeeded(state.variantRaw, 1);
  }
  if (!json.selectedZebrafish && json.selectedMouse) state.activeSpecies = 'mouse';
  else if (!json.selectedMouse && json.selectedZebrafish) state.activeSpecies = 'zebrafish';

  $('hero-view').classList.add('hidden');
  $('batch-view')?.classList.add('hidden');
  $('workspace-view').classList.remove('hidden');
  $('topbar-search-form').classList.remove('hidden');
  $('topbar-gene-input').value = q;
  $('topbar-variant-input').value = state.variantRaw;
  $('hero-gene-input').value = q;
  $('hero-variant-input').value = state.variantRaw;

  if (!zfPreferred && !mmPreferred) {
    state.alleleFilter = 'all';
    state.alleleSearch = '';
    state.phenoSearch = '';
    state.clinvarFilter = 'all';
    state.exprFilter = '';
  }

  const hSym = json.human?.symbol || q;
  const parts = [];
  if (json.selectedZebrafish?.symbol) parts.push(json.selectedZebrafish.symbol);
  if (json.selectedMouse?.symbol) parts.push(json.selectedMouse.symbol);
  document.title = `${hSym}${parts.length ? ` (${parts.join(' · ')})` : ''} — TailFinBase`;
  $('export-toggle').classList.remove('hidden');
  $('share-link-btn')?.classList.remove('hidden');
  $('provenance-toggle')?.classList.remove('hidden');
  $('loading-state').classList.add('hidden');
  $('error-state').classList.add('hidden');
  state.pdbProx = null;
  state.f0Guides = null; state.f0GuidesKey = ''; state.f0GuidesError = null;
  state.pcs2 = null; state.pcs2Key = ''; state.pcs2Error = null;
  state.dualOhnologData = null; state.dualOhnologKey = '';
  state.mavedb = null; state.mavedbKey = ''; state.mavedbError = null;
  state.af3dRmsd = null;
  syncURL();
  ensureF0Guides();
  ensurePcs2Primers();
  ensureDualOhnologGuides();
  ensureMaveDB();
  renderReport();
  ensureVariantScores();
  ensureMicroMSA();
  ensureBaseEditing();
  ensurePartnerModels();
  ensureExonContext();
  ensurePrimers();
  ensureVariantLit();
  ensureGeneFamily();
  ensureMouseDev();
  ensureGenotyping();
}

let af3dViewerInstance = null;
let af3dCachedAcc = '';
let af3dCachedPdb = '';

async function ensureVariantScores() {
  const h = state.data?.human;
  const pv = state.parsedVariant;
  if (!h?.symbol || !pv || !pv.ref || !pv.pos || !pv.alt || pv.alt.length !== 1 || pv.alt === '*') {
    state.variantScores = null;
    state.variantScoresKey = '';
    state.variantScoresLoading = false;
    return;
  }
  const key = `${h.symbol}:${pv.ref}${pv.pos}${pv.alt}`;
  if (state.variantScoresKey === key && !state.variantScoresLoading) return;
  state.variantScoresKey = key;
  state.variantScoresLoading = true;
  state.variantScores = null;
  const stripSlot = document.getElementById('insilico-slot');
  if (stripSlot) stripSlot.innerHTML = renderVariantScoresStrip();
  try {
    const aliases = (h.aliases || []).slice(0, 4).join(',');
    const res = await fetch(`/api/variant?gene=${encodeURIComponent(h.symbol)}&v=${encodeURIComponent(`${pv.ref}${pv.pos}${pv.alt}`)}&aliases=${encodeURIComponent(aliases)}`);
    if (!res.ok) throw new Error(`HTTP ${res.status}`);
    const j = await res.json();
    if (state.variantScoresKey === key) state.variantScores = j.scores || false;
  } catch {
    if (state.variantScoresKey === key) state.variantScores = false;
  } finally {
    if (state.variantScoresKey === key) {
      state.variantScoresLoading = false;
      const slot = document.getElementById('insilico-slot');
      if (slot) slot.innerHTML = renderVariantScoresStrip();
    }
  }
}

async function ensureMicroMSA() {
  const h = state.data?.human;
  if (!h?.ensemblId) { state.msaData = null; state.msaKey = ''; return; }
  const key = h.ensemblId;
  if (state.msaKey === key && !state.msaLoading) return;
  state.msaKey = key;
  state.msaLoading = true;
  state.msaData = null;
  try {
    const res = await fetch(`/api/msa?ensg=${encodeURIComponent(h.ensemblId)}&symbol=${encodeURIComponent(h.symbol || '')}`);
    if (!res.ok) throw new Error(`HTTP ${res.status}`);
    const j = await res.json();
    if (state.msaKey === key) state.msaData = j.msa || false;
  } catch {
    if (state.msaKey === key) state.msaData = false;
  } finally {
    if (state.msaKey === key) {
      state.msaLoading = false;
      const slot = document.getElementById('msa-slot');
      if (slot) slot.innerHTML = renderMicroMSASlot();
    }
  }
}

async function ensureBaseEditing() {
  const h = state.data?.human;
  const pv = state.parsedVariant;
  if (!h || !pv?.pos) {
    state.editingData = null;
    state.editingKey = '';
    state.editingLoading = false;
    return;
  }
  const z = state.data?.selectedZebrafish;
  const m = state.data?.selectedMouse;
  const zAln = getAlignmentFor(z);
  const mAln = getAlignmentFor(m);
  const hTx = h.maneSelect?.transcriptBaseId || '';
  const zfProt = z?.orthology?.proteinId || '';
  const mmProt = m?.orthology?.proteinId || '';
  const zfPos = zAln && !zAln.outOfRange ? (zAln.hit?.fPos || 0) : 0;
  const mmPos = mAln && !mAln.outOfRange ? (mAln.hit?.fPos || 0) : 0;
  const alt = pv.alt || '';
  const key = `${h.symbol}:${pv.pos}:${alt}:${zfPos}:${mmPos}`;
  if (state.editingKey === key && !state.editingLoading) return;
  state.editingKey = key;
  state.editingLoading = true;
  state.editingData = null;
  state.umaxData = null;
  state.knockInData = null;
  const s0 = document.getElementById('editing-slot');
  if (s0) s0.innerHTML = renderEditingSlot();
  try {
    const url = `/api/editing?hTx=${encodeURIComponent(hTx)}&zfProt=${encodeURIComponent(zfProt)}&mmProt=${encodeURIComponent(mmProt)}&hPos=${pv.pos}&zfPos=${zfPos}&mmPos=${mmPos}&alt=${encodeURIComponent(alt)}`;
    const res = await fetch(url);
    if (!res.ok) throw new Error(`HTTP ${res.status}`);
    const j = await res.json();
    if (state.editingKey === key) {
      state.editingData = j.editing || false;
      state.umaxData = j.umax || null;
      state.knockInData = j.knockIn || null;
    }
  } catch {
    if (state.editingKey === key) { state.editingData = false; state.umaxData = null; state.knockInData = null; }
  } finally {
    if (state.editingKey === key) {
      state.editingLoading = false;
      const slot = document.getElementById('editing-slot');
      if (slot) slot.innerHTML = renderEditingSlot();
    }
  }
}

async function resolveVariantInputIfNeeded(raw, slot = 1) {
  const cls = classifyVariantInput(raw);
  if (cls.kind === 'empty') {
    if (slot === 1) { state.variantNotice = null; state.parsedVariant = null; }
    else { state.variantNotice2 = null; state.parsedVariant2 = null; }
    return;
  }
  if (cls.kind === 'protein') {
    if (slot === 1) { state.variantNotice = null; state.parsedVariant = cls.proteinVariant; }
    else { state.variantNotice2 = null; state.parsedVariant2 = cls.proteinVariant; }
    return;
  }
  // Immediately surface non-silent notice before network lookup
  if (slot === 1) { state.parsedVariant = null; state.variantNotice = { ...cls, resolving: !cls.isNonCoding && cls.kind !== 'unknown' }; }
  else { state.parsedVariant2 = null; state.variantNotice2 = { ...cls, resolving: !cls.isNonCoding && cls.kind !== 'unknown' }; }
  if (state.data) renderReport();

  if (cls.kind === 'unknown') return;
  try {
    const gene = state.data?.human?.symbol || state.query || '';
    const res = await fetch(`/api/resolve-variant?gene=${encodeURIComponent(gene)}&v=${encodeURIComponent(raw)}`);
    if (!res.ok) throw new Error(`HTTP ${res.status}`);
    const j = await res.json();
    const curRaw = slot === 1 ? state.variantRaw : state.variant2Raw;
    if (curRaw.trim() !== raw.trim()) return;
    if (slot === 1) {
      state.variantNotice = { ...j, resolving: false };
      if (j.proteinVariant) {
        state.parsedVariant = j.proteinVariant;
      }
    } else {
      state.variantNotice2 = { ...j, resolving: false };
      if (j.proteinVariant) state.parsedVariant2 = j.proteinVariant;
    }
    if (state.data) {
      renderReport();
      if (slot === 1 && j.proteinVariant) ensureEditing();
    }
  } catch {
    if (slot === 1 && state.variantNotice) state.variantNotice.resolving = false;
    if (slot === 2 && state.variantNotice2) state.variantNotice2.resolving = false;
    if (state.data) renderReport();
  }
}

async function ensureF0Guides() {
  const d = state.data;
  const z = d?.selectedZebrafish;
  const prot = z?.orthology?.proteinId || '';
  if (!prot) { state.f0Guides = null; state.f0GuidesKey = ''; return; }

  // Find best functional domain on human protein and project onto zebrafish length
  const h = d?.human || {};
  const pfam = h.pfamDomains || [];
  const uniDoms = (h.uniprot?.features || []).filter((f) => /domain|repeat|zinc finger|homeobox|dna binding/i.test(f.type || '') && f.end > f.start);
  const bestDom = pfam[0] || uniDoms[0] || null;
  const hLen = h.uniprot?.length || 0;
  const zLen = z?.uniprot?.length || hLen || 0;
  let domStart = 0;
  let domEnd = 0;
  let domName = '';
  if (bestDom && hLen > 0 && zLen > 0) {
    const scale = zLen / hLen;
    domStart = Math.max(1, Math.round(bestDom.start * scale));
    domEnd = Math.min(zLen, Math.round(bestDom.end * scale));
    domName = bestDom.name || bestDom.description || bestDom.type || 'Functional domain';
  }
  const key = `${prot}:${domStart}-${domEnd}`;
  if (state.f0GuidesKey === key && !state.f0GuidesLoading && !state.f0GuidesError) return;
  state.f0GuidesKey = key;
  state.f0GuidesLoading = true;
  state.f0GuidesError = null;
  state.f0Guides = null;
  try {
    const p = new URLSearchParams({
      prot,
      domStart: String(domStart),
      domEnd: String(domEnd),
      domName: domName || 'Functional domain',
      species: 'Zebrafish',
      symbol: z.symbol || h.symbol || '',
    });
    const j = await fetchJsonWithRetry(`/api/f0-guides?${p.toString()}`, 2);
    if (state.f0GuidesKey === key) state.f0Guides = j.f0Guides || null;
  } catch (err) {
    if (state.f0GuidesKey === key) {
      state.f0Guides = null;
      state.f0GuidesError = err?.message || 'Guide index unreachable';
    }
  } finally {
    if (state.f0GuidesKey === key) {
      state.f0GuidesLoading = false;
      const slot = document.getElementById('f0-guides-slot');
      if (slot) slot.innerHTML = renderF0GuidesInner();
      const pSlot = document.getElementById('pcs2-slot');
      if (pSlot && state.pcs2) pSlot.innerHTML = renderPcs2Inner();
    }
  }
}

async function fetchJsonWithRetry(url, retries = 2) {
  let lastErr;
  for (let attempt = 0; attempt <= retries; attempt++) {
    try {
      const res = await fetch(url);
      if (!res.ok) {
        if (res.status === 404 || res.status === 400 || res.status === 422) {
          throw new Error(`HTTP ${res.status}`);
        }
        throw new Error(`HTTP ${res.status}`);
      }
      return await res.json();
    } catch (err) {
      lastErr = err;
      if (attempt < retries) {
        await new Promise((r) => setTimeout(r, 400 * (attempt + 1)));
      }
    }
  }
  throw lastErr || new Error('Request failed');
}

async function ensurePcs2Primers() {
  const d = state.data;
  const z = d?.selectedZebrafish;
  const symbol = z?.symbol || '';
  const prot = z?.orthology?.proteinId || '';
  if (!symbol && !prot) { state.pcs2 = null; state.pcs2Key = ''; state.pcs2Error = null; return; }
  const key = `${symbol}:${prot}`;
  if (state.pcs2Key === key && !state.pcs2Loading && !state.pcs2Error) return;
  state.pcs2Key = key;
  state.pcs2Loading = true;
  state.pcs2Error = null;
  state.pcs2 = null;
  try {
    const p = new URLSearchParams({ symbol, prot });
    const j = await fetchJsonWithRetry(`/api/pcs2-primers?${p.toString()}`, 2);
    if (state.pcs2Key === key) state.pcs2 = j.pcs2 || null;
  } catch (err) {
    if (state.pcs2Key === key) {
      state.pcs2 = null;
      state.pcs2Error = err?.message || 'CDS index unreachable';
    }
  } finally {
    if (state.pcs2Key === key) {
      state.pcs2Loading = false;
      const slot = document.getElementById('pcs2-slot');
      if (slot) slot.innerHTML = renderPcs2Inner();
      document.querySelectorAll('[data-download-fig="B"]').forEach((b) => {
        b.disabled = !state.pcs2;
        if (state.pcs2) b.removeAttribute('title');
        else b.setAttribute('title', state.pcs2Error ? `Fetch failed (${state.pcs2Error}) — retry pCS2+` : 'No zebrafish pCS2+ CDS available');
      });
    }
  }
}

async function ensureDualOhnologGuides() {
  const zfs = state.data?.zebrafishOrthologs || [];
  if (zfs.length < 2) { state.dualOhnologData = null; state.dualOhnologKey = ''; return; }
  const a = zfs[0]?.symbol || '';
  const b = zfs[1]?.symbol || '';
  if (!a || !b) { state.dualOhnologData = null; state.dualOhnologKey = ''; return; }
  const key = `${a}:${b}`;
  if (state.dualOhnologKey === key && !state.dualOhnologLoading) return;
  state.dualOhnologKey = key;
  state.dualOhnologLoading = true;
  state.dualOhnologData = null;
  try {
    const res = await fetch(`/api/dual-ohnolog-guides?a=${encodeURIComponent(a)}&b=${encodeURIComponent(b)}`);
    if (!res.ok) throw new Error(`HTTP ${res.status}`);
    const j = await res.json();
    if (state.dualOhnologKey === key) state.dualOhnologData = j;
  } catch {
    if (state.dualOhnologKey === key) state.dualOhnologData = null;
  } finally {
    if (state.dualOhnologKey === key) {
      state.dualOhnologLoading = false;
      const slot = document.getElementById('dual-ohnolog-slot');
      if (slot) slot.innerHTML = renderDualOhnologInner();
    }
  }
}

function renderDualOhnologInner() {
  if (state.dualOhnologLoading) return `<div style="font-size:12px;color:var(--muted);">Scanning local GRCz12tu CDS for shared spacers…</div>`;
  const dd = state.dualOhnologData;
  if (!dd) return `<div style="font-size:12px;color:var(--muted);">No local CDS pair scan available for these ohnologs.</div>`;
  if (!dd.sharedCount) {
    return `<div style="font-size:12px;color:var(--ink-2);">${esc(dd.note)}</div>`;
  }
  return `
    <div style="font-size:12px;color:var(--emerald);font-weight:600;margin-bottom:5px;">${esc(dd.note)}</div>
    <div class="table-wrap">
      <table class="data-table" style="font-size:11.5px;">
        <thead><tr><th>Shared 20-nt Spacer</th><th>${esc(dd.a.symbol)}</th><th>${esc(dd.b.symbol)}</th><th>GC%</th><th></th></tr></thead>
        <tbody>
          ${(dd.guides || []).slice(0, 4).map((g) => `
            <tr>
              <td class="mono">${esc(g.spacer)}</td>
              <td class="mono">${g.pctA}% (${esc(g.pamA)})</td>
              <td class="mono">${g.pctB}% (${esc(g.pamB)})</td>
              <td class="mono">${g.gcPct}%${g.hasPolyT ? ' <span style="color:var(--crimson);">TTTT</span>' : ''}</td>
              <td><button type="button" class="btn btn-sm" style="padding:0 5px;font-size:11px;" data-copy-text="${esc(g.spacer)}">Copy</button></td>
            </tr>
          `).join('')}
        </tbody>
      </table>
    </div>
  `;
}

async function ensureMaveDB() {
  const sym = state.data?.human?.symbol || '';
  if (!sym) { state.mavedb = null; state.mavedbKey = ''; state.mavedbError = null; return; }
  const key = sym.toUpperCase();
  if (state.mavedbKey === key && !state.mavedbLoading && !state.mavedbError) return;
  state.mavedbKey = key;
  state.mavedbLoading = true;
  state.mavedbError = null;
  state.mavedb = null;
  try {
    const j = await fetchJsonWithRetry(`/api/mavedb?symbol=${encodeURIComponent(key)}`, 1);
    if (state.mavedbKey === key) state.mavedb = j;
  } catch (err) {
    if (state.mavedbKey === key) {
      state.mavedb = null;
      state.mavedbError = err?.message || 'MaveDB unreachable';
    }
  } finally {
    if (state.mavedbKey === key) {
      state.mavedbLoading = false;
      const slot = document.getElementById('mavedb-slot');
      if (slot) slot.innerHTML = renderMaveDBInner();
    }
  }
}

function renderMaveDBInner() {
  const sym = state.data?.human?.symbol || '';
  if (state.mavedbLoading) return `<span style="font-size:12px;color:var(--muted);">Checking MaveDB for published DMS / saturation mutagenesis datasets for ${esc(sym)}…</span>`;
  if (state.mavedbError) return `<span style="font-size:12px;color:var(--amber);">MaveDB lookup unavailable (${esc(state.mavedbError)}) — check <a href="https://www.mavedb.org/search/?search=${encodeURIComponent(sym)}" target="_blank" rel="noopener">mavedb.org ↗</a>.</span>`;
  const m = state.mavedb;
  if (!m || !m.experiments?.length) {
    return `<span style="font-size:12px;color:var(--muted);"><strong>MaveDB / DMS:</strong> No published saturation-mutagenesis score set matched <strong>${esc(sym)}</strong> — variant likely untested at scale (<a href="https://www.mavedb.org/search/?search=${encodeURIComponent(sym)}" target="_blank" rel="noopener">search MaveDB ↗</a>).</span>`;
  }
  return `
    <div style="font-size:12px;margin-bottom:5px;">
      <span class="pill pill-good" style="font-size:11px;">✓ ${m.total} MaveDB DMS experiment${m.total === 1 ? '' : 's'}</span>
      <strong style="margin-left:5px;">Existing deep mutational scanning datasets for ${esc(sym)}:</strong>
      <span style="color:var(--muted);">(check before duplicating a variant in vivo!)</span>
    </div>
    <div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(240px,1fr));gap:6px;">
      ${m.experiments.slice(0, 4).map((e) => `
        <a href="${esc(e.url)}" target="_blank" rel="noopener" style="display:block;padding:6px 8px;border-radius:6px;background:var(--surface);border:1px solid var(--border);text-decoration:none;color:inherit;">
          <div style="font-size:12px;font-weight:600;color:var(--accent);">${esc(e.title)} ↗</div>
          ${e.shortDescription ? `<div style="font-size:11.5px;color:var(--muted);margin-top:2px;">${esc(e.shortDescription.slice(0, 120))}${e.shortDescription.length > 120 ? '…' : ''}</div>` : ''}
          <div class="mono" style="font-size:11px;color:var(--muted);margin-top:2px;">${esc(e.urn)}${e.scoreSetUrns?.length ? ` · ${e.scoreSetUrns.length} score set${e.scoreSetUrns.length === 1 ? '' : 's'}` : ''}</div>
        </a>
      `).join('')}
    </div>
  `;
}

async function ensureGenotyping() {
  const d = state.data;
  const pv = state.parsedVariant;
  const h = d?.human;
  if (!pv?.pos || !h) { state.genotypingData = null; state.genotypingKey = ''; return; }
  const hTx = h.maneSelect?.transcriptBaseId || h.maneSelect?.transcriptId || '';
  const zfAlign = d?.selectedZebrafish?.alignment ? analyzeAlignmentAt(d.selectedZebrafish.alignment, pv.pos) : null;
  const mmAlign = d?.selectedMouse?.alignment ? analyzeAlignmentAt(d.selectedMouse.alignment, pv.pos) : null;
  const zfProt = d?.selectedZebrafish?.orthology?.proteinId || '';
  const mmProt = d?.selectedMouse?.orthology?.proteinId || '';
  const key = `${hTx}:${pv.pos}:${pv.alt || ''}:${zfAlign?.modelPos || 0}:${mmAlign?.modelPos || 0}`;
  if (state.genotypingKey === key && !state.genotypingLoading) return;
  state.genotypingKey = key;
  state.genotypingLoading = true;
  state.genotypingData = null;
  const s0 = document.getElementById('genotyping-slot');
  if (s0) s0.innerHTML = renderGenotypingSlot();
  try {
    const p = new URLSearchParams({
      hTx,
      hPos: String(pv.pos),
      alt: pv.alt || '',
      zfProt,
      zfPos: String(zfAlign?.modelPos || 0),
      mmProt,
      mmPos: String(mmAlign?.modelPos || 0),
    });
    const res = await fetch(`/api/genotyping?${p.toString()}`);
    const j = await res.json();
    if (state.genotypingKey === key) state.genotypingData = j.genotyping || null;
  } catch {
    if (state.genotypingKey === key) state.genotypingData = null;
  } finally {
    if (state.genotypingKey === key) {
      state.genotypingLoading = false;
      const slot = document.getElementById('genotyping-slot');
      if (slot) slot.innerHTML = renderGenotypingSlot();
    }
  }
}

async function ensurePartnerModels() {
  const m = getModel();
  const partners = (m?.interactions || []).slice(0, 6).map((p) => p.partner).filter(Boolean);
  const species = m?.speciesKey === 'mouse' ? 'mouse' : 'zebrafish';
  const key = `${species}:${partners.join(',')}`;
  if (!partners.length) { state.partnerModels = []; state.partnerModelsKey = ''; return; }
  if (state.partnerModelsKey === key && !state.partnerModelsLoading) return;
  state.partnerModelsKey = key;
  state.partnerModelsLoading = true;
  state.partnerModels = [];
  try {
    const res = await fetch(`/api/partner-models?species=${species}&partners=${encodeURIComponent(partners.join(','))}`);
    if (!res.ok) throw new Error(`HTTP ${res.status}`);
    const j = await res.json();
    if (state.partnerModelsKey === key) state.partnerModels = j.models || [];
  } catch {
    if (state.partnerModelsKey === key) state.partnerModels = [];
  } finally {
    if (state.partnerModelsKey === key) {
      state.partnerModelsLoading = false;
      const slot = document.getElementById('partner-models-slot');
      if (slot) slot.innerHTML = renderPartnerModelsInner();
    }
  }
}

async function ensureExonContext() {
  const h = state.data?.human;
  const pv = state.parsedVariant;
  const txId = h?.maneSelect?.transcriptBaseId || h?.maneSelect?.transcriptId || '';
  if (!txId || !pv?.pos) { state.exonContext = null; state.exonContextKey = ''; return; }
  const key = `${txId}:${pv.pos}`;
  if (state.exonContextKey === key && !state.exonContextLoading) return;
  state.exonContextKey = key;
  state.exonContextLoading = true;
  state.exonContext = null;
  const s0 = document.getElementById('exon-context-slot');
  if (s0) s0.innerHTML = renderExonContextSlot();
  try {
    const res = await fetch(`/api/exon-context?txId=${encodeURIComponent(txId)}&hPos=${pv.pos}`);
    const j = await res.json();
    if (state.exonContextKey === key) state.exonContext = j.exonContext || null;
  } catch {
    if (state.exonContextKey === key) state.exonContext = null;
  } finally {
    if (state.exonContextKey === key) {
      state.exonContextLoading = false;
      const slot = document.getElementById('exon-context-slot');
      if (slot) slot.innerHTML = renderExonContextSlot();
    }
  }
}

async function ensurePrimers() {
  const d = state.data;
  const pv = state.parsedVariant;
  const h = d?.human;
  const hTx = h?.maneSelect?.transcriptBaseId || h?.maneSelect?.transcriptId || '';
  if (!pv?.pos || !pv?.alt || !hTx) { state.primersData = null; state.primersKey = ''; return; }
  const zfAlign = d?.selectedZebrafish?.alignment ? analyzeAlignmentAt(d.selectedZebrafish.alignment, pv.pos) : null;
  const mmAlign = d?.selectedMouse?.alignment ? analyzeAlignmentAt(d.selectedMouse.alignment, pv.pos) : null;
  const zfProt = d?.selectedZebrafish?.orthology?.proteinId || '';
  const mmProt = d?.selectedMouse?.orthology?.proteinId || '';
  const key = `${hTx}:${pv.pos}:${pv.alt}:${zfAlign?.modelPos || 0}:${mmAlign?.modelPos || 0}`;
  if (state.primersKey === key && !state.primersLoading) return;
  state.primersKey = key;
  state.primersLoading = true;
  state.primersData = null;
  const s0 = document.getElementById('primers-slot');
  if (s0) s0.innerHTML = renderPrimersSlot();
  try {
    const p = new URLSearchParams({
      hTx,
      hPos: String(pv.pos),
      alt: pv.alt,
      zfProt,
      zfPos: String(zfAlign?.modelPos || 0),
      mmProt,
      mmPos: String(mmAlign?.modelPos || 0),
    });
    const res = await fetch(`/api/primers?${p.toString()}`);
    const j = await res.json();
    if (state.primersKey === key) state.primersData = j.primers || null;
  } catch {
    if (state.primersKey === key) state.primersData = null;
  } finally {
    if (state.primersKey === key) {
      state.primersLoading = false;
      const slot = document.getElementById('primers-slot');
      if (slot) slot.innerHTML = renderPrimersSlot();
    }
  }
}

async function ensureVariantLit() {
  const h = state.data?.human;
  const pv = state.parsedVariant;
  if (!h?.symbol || !pv?.ref || !pv?.pos || !pv?.alt) { state.variantLit = null; state.variantLitKey = ''; return; }
  const tok = `${pv.ref}${pv.pos}${pv.alt}`;
  const key = `${h.symbol}:${tok}`;
  if (state.variantLitKey === key && !state.variantLitLoading) return;
  state.variantLitKey = key;
  state.variantLitLoading = true;
  state.variantLit = null;
  const s0 = document.getElementById('var-matcher-slot');
  if (s0) s0.innerHTML = renderVariantModelMatcherSlot();
  try {
    const res = await fetch(`/api/variant-lit?gene=${encodeURIComponent(h.symbol)}&v=${encodeURIComponent(tok)}`);
    const j = await res.json();
    if (state.variantLitKey === key) state.variantLit = j.literature || { zebrafish: [], mouse: [] };
  } catch {
    if (state.variantLitKey === key) state.variantLit = { zebrafish: [], mouse: [] };
  } finally {
    if (state.variantLitKey === key) {
      state.variantLitLoading = false;
      const slot = document.getElementById('var-matcher-slot');
      if (slot) slot.innerHTML = renderVariantModelMatcherSlot();
    }
  }
}

async function ensureGeneFamily() {
  const h = state.data?.human;
  if (!h?.ensemblId) { state.geneFamily = null; state.geneFamilyKey = ''; return; }
  const key = h.ensemblId;
  if (state.geneFamilyKey === key && !state.geneFamilyLoading) return;
  state.geneFamilyKey = key;
  state.geneFamilyLoading = true;
  state.geneFamily = null;
  try {
    const res = await fetch(`/api/gene-family?ensg=${encodeURIComponent(h.ensemblId)}&symbol=${encodeURIComponent(h.symbol || '')}`);
    const j = await res.json();
    if (state.geneFamilyKey === key) state.geneFamily = j.family || null;
  } catch {
    if (state.geneFamilyKey === key) state.geneFamily = null;
  } finally {
    if (state.geneFamilyKey === key) {
      state.geneFamilyLoading = false;
      const slot = document.getElementById('gene-family-slot');
      if (slot) slot.innerHTML = renderGeneFamilyInner();
    }
  }
}

async function ensureMouseDev() {
  const m = state.data?.selectedMouse;
  const ensg = m?.ensemblId || '';
  if (!ensg) { state.mouseDev = null; state.mouseDevKey = ''; return; }
  const key = ensg;
  if (state.mouseDevKey === key && !state.mouseDevLoading) return;
  state.mouseDevKey = key;
  state.mouseDevLoading = true;
  state.mouseDev = null;
  try {
    const res = await fetch(`/api/mouse-dev?ensg=${encodeURIComponent(ensg)}&symbol=${encodeURIComponent(m.symbol || '')}`);
    const j = await res.json();
    if (state.mouseDevKey === key) state.mouseDev = j.mouseDev || null;
  } catch {
    if (state.mouseDevKey === key) state.mouseDev = null;
  } finally {
    if (state.mouseDevKey === key) {
      state.mouseDevLoading = false;
      const slot = document.getElementById('mouse-dev-slot');
      if (slot) slot.innerHTML = renderMouseDevInner();
    }
  }
}

async function loadGene(query, variant = '', zfPreferred = '', keepTab = false, mmPreferred = '') {
  const q = (query || '').trim();
  if (!q) return;
  state.query = q;
  state.variantRaw = (variant || '').trim();
  state.parsedVariant = parseProteinVariant(state.variantRaw);
  if (!keepTab) state.activeTab = 'overview';

  $('hero-view').classList.add('hidden');
  $('batch-view')?.classList.add('hidden');
  $('workspace-view').classList.remove('hidden');
  $('topbar-search-form').classList.remove('hidden');
  $('topbar-gene-input').value = q;
  $('topbar-variant-input').value = state.variantRaw;
  $('hero-gene-input').value = q;
  $('hero-variant-input').value = state.variantRaw;

  $('loading-state').classList.remove('hidden');
  $('loading-title').textContent = `Aggregating human, zebrafish & mouse data for ${q}…`;
  $('error-state').classList.add('hidden');
  $('report-root').classList.add('hidden');
  $('export-toggle').classList.add('hidden');

  try {
    const params = new URLSearchParams({ q });
    if (zfPreferred) params.set('zf', zfPreferred);
    if (mmPreferred) params.set('mm', mmPreferred);
    const res = await fetch(`/api/gene?${params.toString()}`);
    if (res.status === 403 || !res.headers.get('content-type')?.includes('application/json')) {
      const navParams = new URLSearchParams({ q });
      if (state.variantRaw) navParams.set('v', state.variantRaw);
      if (zfPreferred) navParams.set('zf', zfPreferred);
      if (mmPreferred) navParams.set('mm', mmPreferred);
      if (state.activeSpecies === 'mouse') navParams.set('sp', 'mouse');
      window.location.href = `/?${navParams.toString()}`;
      return;
    }
    const json = await res.json();
    if (!res.ok || json.error) throw new Error(json.error || `Request failed (${res.status})`);
    applyLoadedGene(json, q, state.variantRaw, zfPreferred, mmPreferred);
  } catch (err) {
    $('error-state').innerHTML = `<strong>Unable to load gene:</strong> ${esc(err.message)} <div style="margin-top:10px;"><button type="button" class="btn btn-sm" id="retry-home-btn">Back to search</button></div>`;
    $('error-state').classList.remove('hidden');
    $('retry-home-btn')?.addEventListener('click', showHero);
    $('loading-state').classList.add('hidden');
  }
}

// ─── Bookmarks ───
function isBookmarked(sym) {
  return state.bookmarks.some((b) => b.symbol.toLowerCase() === (sym || '').toLowerCase());
}

function toggleBookmark() {
  const d = state.data;
  if (!d) return;
  const sym = d.human?.symbol || d.selectedZebrafish?.symbol || d.selectedMouse?.symbol || state.query;
  const idx = state.bookmarks.findIndex((b) => b.symbol.toLowerCase() === sym.toLowerCase());
  if (idx >= 0) {
    state.bookmarks.splice(idx, 1);
    showToast(`Removed ${sym} from saved panel`);
  } else {
    state.bookmarks.unshift({
      symbol: sym,
      zfSymbol: d.selectedZebrafish?.symbol || '',
      mmSymbol: d.selectedMouse?.symbol || '',
      variant: state.variantRaw || '',
      hasWgd: Boolean(d.hasOhnologDuplication),
      zfId: d.selectedZebrafish?.orthology?.percId || 0,
      mmId: d.selectedMouse?.orthology?.percId || 0,
    });
    showToast(`Saved ${sym} to your panel`);
  }
  saveBookmarks();
  renderReport();
}

function renderBookmarksBadge() {
  $('bookmarks-count').textContent = String(state.bookmarks.length);
  const list = $('bookmarks-list');
  if (!state.bookmarks.length) {
    list.innerHTML = '<div class="empty-state">No genes saved yet.<br/>Open any gene and click <strong>Save to Panel</strong> to build a candidate shortlist.</div>';
    return;
  }
  list.innerHTML = state.bookmarks.map((b, i) => `
    <div class="bookmark-item">
      <div style="min-width:0;">
        <div style="display:flex;align-items:center;gap:6px;flex-wrap:wrap;">
          <strong class="mono" style="font-size:13.5px;">${esc(b.symbol)}</strong>
          ${b.variant ? `<span class="pill pill-accent mono">${esc(b.variant)}</span>` : ''}
          ${b.hasWgd ? `<span class="pill pill-warn">WGD</span>` : ''}
        </div>
        <div style="font-size:12.5px;color:var(--muted);margin-top:4px;">
          ${b.zfSymbol ? `Zebrafish <em>${esc(b.zfSymbol)}</em>${b.zfId ? ` (${b.zfId.toFixed(0)}%)` : ''}` : ''}
          ${b.zfSymbol && b.mmSymbol ? ' · ' : ''}
          ${b.mmSymbol ? `Mouse <em>${esc(b.mmSymbol)}</em>${b.mmId ? ` (${b.mmId.toFixed(0)}%)` : ''}` : ''}
        </div>
      </div>
      <div style="display:flex;gap:4px;flex-shrink:0;">
        <button type="button" class="btn btn-sm btn-primary" data-bm-open="${i}">Open</button>
        <button type="button" class="btn btn-sm btn-ghost" data-bm-del="${i}" aria-label="Remove bookmark">✕</button>
      </div>
    </div>
  `).join('');
}

// ─── Side-by-Side Vertebrate Comparison Card ───
function renderComparisonCard() {
  const d = state.data;
  const h = d.human || {};
  const z = d.selectedZebrafish;
  const m = d.selectedMouse;
  const zAln = getAlignmentFor(z);
  const mAln = getAlignmentFor(m);
  const conc = computePhenotypeConcordance(
    h.hpo?.items || [],
    z?.phenotypes?.items || [],
    m?.phenotypes?.items || [],
    m?.impc?.phenotypes || []
  );
  const suitability = computeSuitabilityScore(d, zAln, mAln, conc, state.suitabilityWeights);

  const buildCol = (model, aln, isMouse) => {
    const db = isMouse ? 'MGI' : 'ZFIN';
    const spName = isMouse ? 'Mouse (Mus musculus)' : 'Zebrafish (Danio rerio)';
    const mult = isMouse ? (d.mouseOrthologs?.length || 0) : (d.zebrafishOrthologs?.length || 0);
    const hasDup = !isMouse && d.hasOhnologDuplication;
    const suit = isMouse ? suitability.mouse : suitability.zebrafish;
    const suitCol = suit.total >= 75 ? 'var(--emerald)' : suit.total >= 55 ? 'var(--accent)' : 'var(--amber)';
    if (!model) {
      const o3 = d.human?.orthology3sp;
      const structOnly = isMouse ? o3?.mmStructOnly : o3?.zfStructOnly;
      const syms = isMouse ? (o3?.mmSymbols || []) : (o3?.zfSymbols || []);
      const hint = structOnly
        ? `<div class="empty-state">No sequence-based ortholog resolved.<div style="margin-top:6px;"><span class="pill pill-warn" style="font-size:11.5px;">Structural candidate only</span> in 3-species curated table.</div></div>`
        : syms.length
        ? `<div class="empty-state">No Alliance ortholog resolved.<div style="margin-top:6px;font-size:12.5px;color:var(--ink-2);">3-species curated match: <code class="mono">${esc(syms.slice(0, 4).join(', '))}</code></div></div>`
        : `<div class="empty-state">No ortholog resolved.</div>`;
      return `<div class="comp-card ${isMouse ? 'sp-mm' : 'sp-zf'}"><div class="comp-card-head"><span class="comp-species">${spName}</span></div>${hint}</div>`;
    }
    const varLabel = !state.parsedVariant
      ? (model.orthology?.percId ? `${model.orthology.percId.toFixed(1)}% id` : '—')
      : (!aln || aln.outOfRange ? '—' : `${aln.hit.hAA}${aln.hit.hPos}→${aln.hit.fAA}${aln.hit.fPos ?? 'gap'}`);
    const varTone = !aln || aln.outOfRange ? '' : aln.verdict === 'conserved' ? 'var(--emerald)' : aln.verdict === 'similar' ? 'var(--amber)' : 'var(--crimson)';
    const varSub = !state.parsedVariant
      ? 'Overall aa identity'
      : (!aln || aln.outOfRange ? 'No aligned residue' : `${aln.verdictTitle.split(' ')[0]} · ${aln.flankPct}% ±10aa`);

    const note = isMouse
      ? `<strong>Strengths:</strong> Mammalian physiology &amp; organ fidelity, conditional/Cre alleles in MGI, generally higher sequence identity.`
      : `<strong>Strengths:</strong> Rapid embryonic/larval assays, optical transparency, scalable small-molecule drug screens.${hasDup ? ` <strong>Watch:</strong> 1:${mult} teleost WGD duplication.` : ''}`;

    const suitHTML = `
      <div class="suit-box">
        <div class="suit-head">
          <span style="font-size:12px;font-weight:700;text-transform:uppercase;letter-spacing:0.04em;color:var(--muted);">Suitability Score</span>
          <span class="suit-score-num" style="color:${suitCol};">${suit.total}<span style="font-size:12px;color:var(--subtle);font-weight:500;">/100</span></span>
        </div>
        <div class="suit-bars">
          ${suit.parts.map((p) => `
            <div class="suit-row" title="${esc(p.label)}: ${p.score}/${p.max} (${esc(p.note)})">
              <span class="suit-lbl">${esc(p.label)}</span>
              <span class="suit-track"><span class="suit-fill" style="width:${Math.round((p.score / p.max) * 100)}%;background:${suitCol};"></span></span>
              <span class="mono" style="text-align:right;font-weight:600;">${p.score}/${p.max}</span>
              <span class="suit-note">${esc(p.note)}</span>
            </div>
          `).join('')}
        </div>
      </div>
    `;

    return `
      <div class="comp-card ${isMouse ? 'sp-mm' : 'sp-zf'}${state.activeSpecies === (isMouse ? 'mouse' : 'zebrafish') ? ' is-active' : ''}">
        <div class="comp-card-head">
          <div>
            <div class="comp-species"><span class="sp-dot ${isMouse ? 'sp-dot-mm' : 'sp-dot-zf'}"></span>${spName}</div>
            <div class="comp-gene">${esc(model.symbol || '—')} <span style="font-style:normal;font-size:12.5px;color:var(--muted);">${esc(model.modId || '')}</span></div>
          </div>
          <button type="button" class="btn btn-sm ${state.activeSpecies === (isMouse ? 'mouse' : 'zebrafish') ? 'btn-primary' : ''}" data-set-species="${isMouse ? 'mouse' : 'zebrafish'}">
            Inspect ${isMouse ? 'Mouse' : 'Zebrafish'}
          </button>
        </div>
        <div class="comp-stats">
          <div class="comp-stat">
            <div class="comp-stat-lbl">Ortholog / WGD</div>
            <div class="comp-stat-val" style="color:${hasDup ? 'var(--amber)' : 'var(--emerald)'};">1 : ${mult}</div>
            <div style="font-size:12px;color:var(--muted);">${model.orthology?.allianceScore != null ? `${model.orthology.allianceScore}/${model.orthology.allianceTotal} algos` : esc(model.orthology?.orthologyType || '')}</div>
          </div>
          <div class="comp-stat">
            <div class="comp-stat-lbl">${state.parsedVariant ? `Variant ${esc(state.parsedVariant.label)}` : 'Protein Identity'}</div>
            <div class="comp-stat-val" style="color:${varTone || 'var(--ink)'};font-size:${state.parsedVariant ? '13.5px' : '15px'};">${esc(varLabel)}</div>
            <div style="font-size:12px;color:var(--muted);">${esc(varSub)}</div>
          </div>
          <div class="comp-stat">
            <div class="comp-stat-lbl">Curated Alleles</div>
            <div class="comp-stat-val">${fmtNum(model.alleles?.total ?? 0)}</div>
            <div style="font-size:12px;color:var(--muted);">${db} records</div>
          </div>
          <div class="comp-stat">
            <div class="comp-stat-lbl">Phenotypes / Models</div>
            <div class="comp-stat-val">${fmtNum(model.phenotypes?.total ?? 0)} <span style="font-weight:400;color:var(--muted);font-size:13px;">/ ${fmtNum(model.models?.total ?? 0)}</span></div>
            <div style="font-size:12px;color:var(--muted);">${isMouse ? 'MP ontology' : 'ZFA/EQ ontology'}</div>
          </div>
        </div>
        ${suitHTML}
        <div class="comp-note">${note}</div>
      </div>
    `;
  };

  // Clinical modeling guidance
  let recText = '';
  const zCons = zAln && !zAln.outOfRange && zAln.verdict === 'conserved';
  const mCons = mAln && !mAln.outOfRange && mAln.verdict === 'conserved';
  const zId = z?.orthology?.percId || 0;
  const mId = m?.orthology?.percId || 0;

  if (state.parsedVariant && mCons && !zCons) {
    recText = `<strong>Clinical Model Recommendation:</strong> <strong>Mouse (<em>${esc(m.symbol)}</em>)</strong> is preferred for modeling <code>${esc(state.parsedVariant.label)}</code> — the exact residue is conserved in mouse (${mAln.flankPct}% local motif) but divergent/gapped in zebrafish.`;
  } else if (d.hasOhnologDuplication && m && !d.hasMouseDuplication) {
    recText = `<strong>Clinical Model Recommendation:</strong> <strong>Mouse (<em>${esc(m.symbol)}</em>)</strong> offers a clean 1:1 ortholog (${mId.toFixed(1)}% identity) avoiding zebrafish's 1:${d.zebrafishOrthologs.length} teleost duplication (${d.zebrafishOrthologs.map((o) => o.symbol).join(', ')}). Zebrafish remains valuable for rapid larval/drug screening when ohnolog expression is non-overlapping.`;
  } else if (zCons && mCons) {
    recText = `<strong>Clinical Model Recommendation:</strong> Both vertebrate models conserve <code>${esc(state.parsedVariant.label)}</code>! Consider a <strong>tiered strategy</strong>: fast F0 crispant or human-mRNA rescue assays in zebrafish (<em>${esc(z.symbol)}</em>, ${zId.toFixed(1)}% id), followed by mammalian validation in mouse (<em>${esc(m.symbol)}</em>, ${mId.toFixed(1)}% id).`;
  } else {
    recText = `<strong>Clinical Model Recommendation:</strong> Compare <strong>zebrafish</strong> (${zId ? `${zId.toFixed(1)}%` : '—'} identity, ${fmtNum(z?.alleles?.total ?? 0)} ZFIN alleles) and <strong>mouse</strong> (${mId ? `${mId.toFixed(1)}%` : '—'} identity, ${fmtNum(m?.alleles?.total ?? 0)} MGI alleles). Together they bridge rapid developmental phenotyping with mammalian organ fidelity.`;
  }

  const mf = z?.maternalFlag;
  const rf = h?.rescueFeasibility;
  const flagStripHTML = (mf || rf) ? `
    <div class="flag-strip">
      ${mf ? `<div class="flag-card ${esc(mf.level)}">
        <div class="flag-card-title">${mf.level === 'high' ? '⚠' : mf.level === 'moderate' ? '●' : '✓'} Maternal mRNA Trap: ${esc(mf.label)}</div>
        <div style="color:var(--ink-2);line-height:1.4;">${esc(mf.note || `Low early deposit (3–6 hpf ${mf.dcEarlyPct ? `${mf.dcEarlyPct}% cells` : 'low'}, Bgee early ${mf.bgeeEarlyMax || 0}). Standard zygotic knockout readouts are less likely to be masked.`)}</div>
      </div>` : ''}
      ${rf ? `<div class="flag-card ${esc(rf.level)}">
        <div class="flag-card-title">${rf.level === 'hard' ? '⚠' : rf.level === 'moderate' ? '●' : '✓'} Human mRNA Rescue: ${esc(rf.label)} (${rf.cdsKb} kb)</div>
        <div style="color:var(--ink-2);line-height:1.4;">${esc(rf.note)}</div>
      </div>` : ''}
    </div>
  ` : '';

  return `
    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">Vertebrate Model Comparison: Zebrafish vs. Mouse</h2>
          <span class="panel-sub">Side-by-side translational suitability for <strong>${esc(h.symbol || d.query)}</strong>${state.parsedVariant ? ` (${esc(state.parsedVariant.label)})` : ''}</span>
        </div>
      </div>
      <div class="panel-body">
        <div class="comp-grid">
          ${buildCol(z, zAln, false)}
          ${buildCol(m, mAln, true)}
        </div>
        <div class="comp-rec">${recText}</div>
        ${flagStripHTML}
      </div>
    </section>
  `;
}

// ─── Variant Panel (Dual-Species Alignment!) ───
function renderVariantPanel(compact = false) {
  const d = state.data;
  const h = d.human || {};
  const z = d.selectedZebrafish;
  const m = d.selectedMouse;
  const pfam = h.pfamDomains || [];
  const uniFeats = h.uniprot?.features || [];
  const primaryDomains = mergePrimaryDomains(pfam, uniFeats);
  const zAln = getAlignmentFor(z);
  const mAln = getAlignmentFor(m);
  const hLen = h.uniprot?.length || zAln?.maxHumanPos || mAln?.maxHumanPos || 0;
  const clinvarItems = h.clinvar?.items || [];
  const selPos = state.parsedVariant?.pos || null;
  const hitDomains = selPos ? primaryDomains.filter((dom) => selPos >= dom.start && selPos <= dom.end) : [];

  const renderVerdictBox = (model, aln, label) => {
    if (!model?.orthology?.alignSeqHuman) return '';
    if (!state.parsedVariant || !aln) return '';
    if (aln.outOfRange) {
      return `<div class="variant-verdict divergent">
        <div class="verdict-pair">${esc(label)}</div>
        <div class="verdict-detail"><h4>Position ${state.parsedVariant.pos} out of range for ${esc(label)} alignment</h4><p>Canonical aligned length: 1–${aln.maxHumanPos} aa.</p></div>
      </div>`;
    }
    const { hit, refMatchesSeq, expectedRef, flankPct, verdict, verdictTitle, verdictDetail } = aln;
    const refWarn = !refMatchesSeq
      ? `<div style="margin-top:3px;font-size:12.5px;color:var(--crimson);"><strong>Isoform note:</strong> Entered ref <code>${esc(expectedRef)}</code>, canonical position ${hit.hPos} is <code>${esc(hit.hAA)}</code>.</div>`
      : '';
    const domBadges = hitDomains.length
      ? `<div style="margin-top:5px;display:flex;flex-wrap:wrap;gap:5px;">${hitDomains.slice(0, 3).map((dom) => {
          const domId = computeDomainConservation(model.orthology.alignSeqHuman, model.orthology.alignSeqTarget || model.orthology.alignSeqFish, dom.start, dom.end);
          return `<span class="pill pill-info">Inside ${esc(dom.description)} (${dom.start}–${dom.end})${domId != null ? ` · ${domId}% id` : ''}</span>`;
        }).join('')}</div>`
      : '';
    return `<div class="variant-verdict ${verdict}" style="margin-bottom:10px;">
      <div class="verdict-pair">${esc(hit.hAA)}${hit.hPos} → ${esc(hit.fAA)}${hit.fPos ?? 'gap'}</div>
      <div class="verdict-detail">
        <h4>${esc(label)} (<em>${esc(model.symbol)}</em>): ${esc(verdictTitle)}</h4>
        <p>${esc(verdictDetail)}</p>${refWarn}${domBadges}
      </div>
      <div><span class="pill ${verdict === 'conserved' ? 'pill-good' : verdict === 'similar' ? 'pill-warn' : 'pill-bad'}">${flankPct}% ±10aa</span></div>
    </div>`;
  };

  // Pick missense pathogenic ClinVar chips first for quick-try
  const quickVars = [...clinvarItems]
    .filter((v) => v.position && v.position <= hLen)
    .sort((a, b) => {
      const s = (v) => (clinSigTone(v.significance) === 'bad' ? 0 : 1) + (/fs|\*|del|dup/i.test(v.proteinChange || '') ? 2 : 0);
      return s(a) - s(b);
    })
    .slice(0, 4);

  const domainTableHTML = primaryDomains.length ? `
    <div style="margin-top:14px;">
      <div class="field-label" style="margin-bottom:6px;">Annotated Functional Domains &amp; Vertebrate Conservation (${primaryDomains.length})</div>
      <div class="table-wrap" style="border:1px solid var(--border);border-radius:var(--r-md);">
        <table class="data-table">
          <thead><tr><th>Domain</th><th>Source</th><th>Range (aa)</th><th>Zebrafish % ID</th><th>Mouse % ID</th><th></th></tr></thead>
          <tbody>${primaryDomains.slice(0, compact ? 6 : 24).map((dom) => {
            const zPct = z?.orthology?.alignSeqHuman ? computeDomainConservation(z.orthology.alignSeqHuman, z.orthology.alignSeqTarget || z.orthology.alignSeqFish, dom.start, dom.end) : null;
            const mPct = m?.orthology?.alignSeqHuman ? computeDomainConservation(m.orthology.alignSeqHuman, m.orthology.alignSeqTarget || m.orthology.alignSeqFish, dom.start, dom.end) : null;
            const isHit = selPos && selPos >= dom.start && selPos <= dom.end;
            const mid = Math.round((dom.start + dom.end) / 2);
            return `<tr style="${isHit ? 'background:var(--accent-soft);' : ''}">
              <td style="font-weight:600;">${esc(dom.description || dom.type)} ${isHit ? '<span class="pill pill-accent" style="margin-left:4px;">Variant here</span>' : ''}</td>
              <td class="mono" style="font-size:12.5px;white-space:nowrap;">${dom.id ? `<a href="https://www.ebi.ac.uk/interpro/entry/pfam/${encodeURIComponent(dom.id)}" target="_blank" rel="noopener">${esc(dom.source)} ${esc(dom.id)}</a>` : esc(dom.source)}</td>
              <td class="mono" style="white-space:nowrap;font-size:13px;">${dom.start}–${dom.end} <span style="color:var(--muted);">(${dom.end - dom.start + 1})</span></td>
              <td>${zPct != null ? `<span class="score-bar-inline"><span class="score-track"><span class="score-fill" style="width:${zPct}%;background:${zPct >= 75 ? 'var(--emerald)' : zPct >= 50 ? 'var(--accent)' : 'var(--amber)'};"></span></span><span class="mono">${zPct}%</span></span>` : '—'}</td>
              <td>${mPct != null ? `<span class="score-bar-inline"><span class="score-track"><span class="score-fill" style="width:${mPct}%;background:${mPct >= 85 ? 'var(--emerald)' : mPct >= 60 ? 'var(--accent)' : 'var(--amber)'};"></span></span><span class="mono">${mPct}%</span></span>` : '—'}</td>
              <td><button type="button" class="btn btn-sm" data-align-pos="${mid}">Jump</button></td>
            </tr>`;
          }).join('')}</tbody>
        </table>
      </div>
    </div>
  ` : '';

  const isoMatch = state.parsedVariant && ((zAln && !zAln.outOfRange && !zAln.refMatchesSeq) || (mAln && !mAln.outOfRange && !mAln.refMatchesSeq) || (zAln?.outOfRange && mAln?.outOfRange))
    ? detectIsoformOffset(state.parsedVariant, clinvarItems)
    : null;
  const isoBannerHTML = isoMatch ? `
    <div class="isoform-alert" role="status">
      <span><strong>Isoform offset detected:</strong> <code>${esc(isoMatch.entered)}</code> maps to an alternate transcript (<strong>${isoMatch.offset > 0 ? `+${isoMatch.offset}` : isoMatch.offset} aa</strong> vs. canonical ${h.maneSelect?.refseqId ? `MANE Select <code>${esc(h.maneSelect.refseqId)}</code>` : `UniProt <code>${esc(h.uniprot?.accession || '')}</code>`}). Canonical equivalent: <strong><code>p.${esc(isoMatch.canonical)}</code></strong>${isoMatch.accession ? ` (${esc(isoMatch.accession)})` : ''}.</span>
      <button type="button" class="btn btn-primary btn-sm" data-set-variant="p.${esc(isoMatch.canonical)}">Switch to p.${esc(isoMatch.canonical)}</button>
    </div>
  ` : '';

  const wetlabStripHTML = (z?.symbol || m?.symbol) ? `
    <div class="wetlab-strip">
      <span class="clinical-strip-lbl">Wet-Lab Design &amp; Stocks:</span>
      ${z?.symbol ? `<a class="btn btn-sm" href="https://chopchop.cbu.uib.no/?species=danRer11&amp;gene=${encodeURIComponent(z.symbol)}" target="_blank" rel="noopener">CHOPCHOP (Fish) ↗</a>` : ''}
      ${z?.symbol ? `<a class="btn btn-sm" href="https://www.crisprscan.org/?gene=${encodeURIComponent(z.symbol)}" target="_blank" rel="noopener">CRISPRscan ↗</a>` : ''}
      ${m?.symbol ? `<a class="btn btn-sm" href="https://chopchop.cbu.uib.no/?species=mm39&amp;gene=${encodeURIComponent(m.symbol)}" target="_blank" rel="noopener">CHOPCHOP (Mouse) ↗</a>` : ''}
      ${z?.zfinId ? `<a class="btn btn-sm" href="https://zebrafish.org/fish/lineAll.php?t=ZFIN_ID&amp;s=${encodeURIComponent(z.zfinId.replace(/^ZFIN:/, ''))}" target="_blank" rel="noopener">Order at ZIRC ↗</a>` : ''}
      ${m?.mgiId ? `<a class="btn btn-sm" href="https://www.findmice.org/summary?gaccid=${encodeURIComponent(m.mgiId)}" target="_blank" rel="noopener">Order at IMSR/JAX ↗</a>` : ''}
      ${h.maneSelect?.transcriptBaseId ? `<a class="btn btn-sm" href="https://www.ensembl.org/Homo_sapiens/Transcript/Exons?t=${encodeURIComponent(h.maneSelect.transcriptBaseId)}" target="_blank" rel="noopener">Ensembl Exons (${h.maneSelect.exonCount ?? ''}) ↗</a>` : ''}
    </div>
  ` : '';

  return `
    <section class="panel" id="panel-variant">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">Variant Conservation &amp; Protein Domain Mapper</h2>
          <span class="panel-sub">Map human variants across <strong>Pfam / InterPro</strong> domains, active sites, TM helices &amp; <strong>Zebrafish / Mouse</strong> alignments</span>
        </div>
        ${compact ? `<button type="button" class="btn btn-sm" data-goto-tab="variant">Full alignment view →</button>` : ''}
      </div>
      <div class="panel-body">
        <form class="variant-toolbar" id="inline-variant-form" autocomplete="off">
          <input id="inline-variant-input" class="input mono" style="max-width:210px;" type="text" value="${esc(state.variantRaw)}" placeholder="Variant 1 (e.g. p.R175H)" aria-label="Protein variant" />
          <input id="inline-variant2-input" class="input mono" style="max-width:200px;" type="text" value="${esc(state.variant2Raw)}" placeholder="Comp-het var 2 (optional)" aria-label="Optional second biallelic variant" />
          <button type="submit" class="btn btn-primary btn-sm">Check Both Models</button>
          ${quickVars.map((v) => `
            <button type="button" class="chip-btn mono" data-set-variant="${esc(v.proteinChange || String(v.position))}" title="${esc(v.significance)}">
              ${esc(v.proteinChange || `pos ${v.position}`)}
            </button>
          `).join('')}
        </form>
        ${isoBannerHTML}
        ${renderVerdictBox(z, zAln, 'Zebrafish')}
        ${renderVerdictBox(m, mAln, 'Mouse')}
        <div id="insilico-slot">${renderVariantScoresStrip()}</div>
        ${renderDomainTrackSVG({
          length: hLen,
          pfamDomains: pfam,
          features: uniFeats,
          clinvarItems,
          selectedPos: selPos,
          humanSymbol: h.symbol || 'Human',
          fishLength: z?.uniprot?.length || 0,
          mouseLength: m?.uniprot?.length || 0,
        })}
        ${(zAln && !zAln.outOfRange) || (mAln && !mAln.outOfRange) ? `
          <div class="dual-align-stack">
            ${zAln && !zAln.outOfRange ? renderAlignmentStrip(zAln, h.symbol || 'Human', `${z.symbol} (zebrafish)`) : ''}
            ${mAln && !mAln.outOfRange ? renderAlignmentStrip(mAln, h.symbol || 'Human', `${m.symbol} (mouse)`) : ''}
          </div>
        ` : ''}
        ${domainTableHTML}
        <div id="msa-slot">${renderMicroMSASlot()}</div>
        <div id="editing-slot">${renderEditingSlot()}</div>
        <div id="var-matcher-slot">${renderVariantModelMatcherSlot()}</div>
        <div id="exon-context-slot">${renderExonContextSlot()}</div>
        <div id="primers-slot">${renderPrimersSlot()}</div>
        <div id="genotyping-slot">${renderGenotypingSlot()}</div>
        ${renderCompHetSlot()}
        ${renderPtmAndVusSlot()}
        ${wetlabStripHTML}
      </div>
    </section>
  `;
}

function renderGenotypingSlot() {
  const pv = state.parsedVariant;
  if (!pv?.pos) return '';
  if (state.genotypingLoading) {
    return `<div class="msa-box" style="font-size:13px;color:var(--muted);">Designing flanking genotyping PCR primers &amp; scanning RFLP restriction sites…</div>`;
  }
  const gt = state.genotypingData;
  if (!gt || (!gt.human && !gt.zebrafish && !gt.mouse)) return '';
  const card = (info, label) => {
    if (!info) return '';
    const rflpHtml = info.rflp?.length
      ? info.rflp.map((r) => `<span class="pill ${r.change === 'gained' ? 'pill-good' : 'pill-warn'}" style="font-size:11px;">${esc(r.enzyme)} ${r.change === 'gained' ? '+GAINED' : '−LOST'} (${esc(r.site)})</span>`).join(' ')
      : `<span style="font-size:11.5px;color:var(--muted);">No common RFLP site gained/lost — use fragment CE or ICE/CRISPResso2</span>`;
    return `
      <div class="edit-card">
        <div style="display:flex;justify-content:space-between;align-items:center;gap:4px;">
          <span class="insilico-lbl">${label} (~${info.ampliconBp} bp)</span>
          <span class="pill pill-info" style="font-size:11px;">F ${info.forward.gcPct}% / R ${info.reverse.gcPct}% GC</span>
        </div>
        <div style="display:flex;align-items:center;gap:4px;margin-top:4px;">
          <span class="mono" style="font-size:11.5px;background:var(--surface-2);padding:2px 5px;border-radius:4px;overflow-x:auto;white-space:nowrap;flex:1;">F: ${esc(info.forward.seq)} (${info.forward.tm}°C)</span>
          <button type="button" class="btn btn-sm" style="padding:1px 5px;font-size:11px;" data-copy-text="${esc(info.forward.seq)}">Copy</button>
          <button type="button" class="btn btn-sm" style="padding:1px 5px;font-size:11px;" data-copy-text="${esc(info.m13Forward)}" title="M13F-tagged forward primer for capillary CE">M13F</button>
        </div>
        <div style="display:flex;align-items:center;gap:4px;margin-top:3px;">
          <span class="mono" style="font-size:11.5px;background:var(--surface-2);padding:2px 5px;border-radius:4px;overflow-x:auto;white-space:nowrap;flex:1;">R: ${esc(info.reverse.seq)} (${info.reverse.tm}°C)</span>
          <button type="button" class="btn btn-sm" style="padding:1px 5px;font-size:11px;" data-copy-text="${esc(info.reverse.seq)}">Copy</button>
        </div>
        <div style="margin-top:5px;display:flex;flex-wrap:wrap;gap:4px;align-items:center;">${rflpHtml}</div>
      </div>
    `;
  };
  return `
    <div class="msa-box">
      <div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:6px;flex-wrap:wrap;gap:6px;">
        <strong style="font-size:12.5px;">Endogenous Genotyping PCR &amp; RFLP Assay Designer</strong>
        <span style="font-size:11.5px;color:var(--muted);">Amplicon for ICE / CRISPResso2 / capillary CE · verify exon boundaries before ordering</span>
      </div>
      <div class="edit-grid">
        ${card(gt.zebrafish, 'Zebrafish')}
        ${card(gt.mouse, 'Mouse')}
        ${card(gt.human, 'Human')}
      </div>
    </div>
  `;
}

function renderCompHetSlot() {
  const pv1 = state.parsedVariant;
  const pv2 = state.parsedVariant2;
  if (!pv1?.pos || !pv2?.pos) return '';
  const d = state.data || {};
  const z = d.selectedZebrafish;
  const m = d.selectedMouse;
  const doms = mergePrimaryDomains(d.human?.pfamDomains || [], d.human?.uniprot?.features || []);
  const findDom = (pos) => doms.find((dm) => pos >= Number(dm.start) && pos <= Number(dm.end))?.name || 'Inter-domain';
  const d1 = findDom(pv1.pos);
  const d2 = findDom(pv2.pos);
  const sameDom = d1 === d2 && d1 !== 'Inter-domain';
  const z1 = z?.alignment ? analyzeAlignmentAt(z.alignment, pv1.pos) : null;
  const z2 = z?.alignment ? analyzeAlignmentAt(z.alignment, pv2.pos) : null;
  const m1 = m?.alignment ? analyzeAlignmentAt(m.alignment, pv1.pos) : null;
  const m2 = m?.alignment ? analyzeAlignmentAt(m.alignment, pv2.pos) : null;
  return `
    <div class="msa-box" style="border-color:var(--accent-border);background:var(--accent-soft);">
      <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:6px;margin-bottom:6px;">
        <strong style="font-size:12.5px;">Compound Heterozygous (<em>in trans</em>) Comparison</strong>
        <span class="pill ${sameDom ? 'pill-warn' : 'pill-info'}" style="font-size:11.5px;">${sameDom ? `Both in ${esc(d1)}` : 'Different domains / regions'} · Δ${Math.abs(pv1.pos - pv2.pos)} aa</span>
      </div>
      <div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(220px,1fr));gap:8px;font-size:12.5px;">
        <div class="edit-card">
          <strong class="mono">Allele 1: ${esc(pv1.label || state.variantRaw)}</strong>
          <div>Domain: <strong>${esc(d1)}</strong></div>
          <div>ZF: ${z1?.conserved ? '✓ conserved' : 'divergent'} · MM: ${m1?.conserved ? '✓ conserved' : 'divergent'}</div>
        </div>
        <div class="edit-card">
          <strong class="mono">Allele 2: ${esc(pv2.label || state.variant2Raw)}</strong>
          <div>Domain: <strong>${esc(d2)}</strong></div>
          <div>ZF: ${z2?.conserved ? '✓ conserved' : 'divergent'} · MM: ${m2?.conserved ? '✓ conserved' : 'divergent'}</div>
        </div>
      </div>
      <div style="font-size:12px;color:var(--ink-2);margin-top:6px;"><strong>Biallelic assay tip:</strong> In F0 zebrafish KO rescue, test <em>Allele 1 alone</em>, <em>Allele 2 alone</em>, and <em>50:50 co-injection</em> to detect hypomorphic vs. complete-loss synergy.</div>
    </div>
  `;
}

function renderPtmAndVusSlot() {
  const pv = state.parsedVariant;
  if (!pv?.pos) return '';
  const h = state.data?.human || {};
  const ptms = findPTMsNearVariant(h.uniprot?.features || [], pv.pos);
  const doms = mergePrimaryDomains(h.pfamDomains || [], h.uniprot?.features || []);
  const vus = findClinVarVUSNearVariant(h.clinvar?.items || [], pv.pos, doms);
  if (!ptms.length && !vus.length) return '';
  return `
    <div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(260px,1fr));gap:10px;margin-top:8px;">
      ${ptms.length ? `
        <div class="msa-box" style="margin-top:0;border-color:color-mix(in srgb, var(--amber) 45%, transparent);">
          <strong style="font-size:13px;">PTM / Disulfide / Active-Site Overlay (±3 aa)</strong>
          <div style="display:flex;flex-direction:column;gap:4px;margin-top:5px;font-size:12px;">
            ${ptms.map((p) => `<div><span class="pill ${p.dist === 0 ? 'pill-bad' : 'pill-warn'}" style="font-size:11px;">${p.dist === 0 ? 'DIRECT HIT' : `±${p.dist} aa`}</span> <strong>${esc(p.type)}</strong> (aa ${p.start}${p.end > p.start ? `–${p.end}` : ''}): ${esc(p.description)}</div>`).join('')}
          </div>
        </div>
      ` : ''}
      ${vus.length ? `
        <div class="msa-box" style="margin-top:0;">
          <strong style="font-size:13px;">ClinVar Conflicting / VUS Resolver (${vus.length} nearby)</strong>
          <div style="display:flex;flex-direction:column;gap:4px;margin-top:5px;font-size:12px;">
            ${vus.slice(0, 5).map((v) => `<div><code class="mono">${esc(v.proteinChange || `pos ${v.position}`)}</code> <span class="pill pill-neutral" style="font-size:11px;">${esc(v.relation)}</span> — <span style="color:var(--muted);">${esc(v.significance)}</span></div>`).join('')}
          </div>
        </div>
      ` : ''}
    </div>
  `;
}

function renderMicroMSASlot() {
  const pos = state.parsedVariant?.pos;
  if (!pos) return '';
  if (state.msaLoading) {
    return `<div class="msa-box" style="font-size:13px;color:var(--muted);">Loading 6-species evolutionary alignment (Human, Mouse, Rat, <em>Xenopus</em>, Zebrafish, <em>Drosophila</em>)…</div>`;
  }
  if (!state.msaData) return '';
  return renderMicroMSABlock(state.msaData, pos, 12);
}

function renderVariantModelMatcherSlot() {
  const d = state.data;
  const pv = state.parsedVariant;
  if (!pv?.pos) return '';
  const zfAlign = d?.selectedZebrafish?.alignment ? analyzeAlignmentAt(d.selectedZebrafish.alignment, pv.pos) : null;
  const mmAlign = d?.selectedMouse?.alignment ? analyzeAlignmentAt(d.selectedMouse.alignment, pv.pos) : null;
  const zfMatches = matchModelAllelesToVariant(d?.selectedZebrafish?.alleles || [], zfAlign?.modelPos, pv.pos, pv.ref, pv.alt);
  const mmMatches = matchModelAllelesToVariant(d?.selectedMouse?.alleles || [], mmAlign?.modelPos, pv.pos, pv.ref, pv.alt);
  const lit = state.variantLit;
  const hasLit = (lit?.zebrafish?.length || 0) + (lit?.mouse?.length || 0) > 0;
  const hasAlleles = zfMatches.length + mmMatches.length > 0;

  if (state.variantLitLoading && !hasAlleles) {
    return `<div class="msa-box" style="font-size:13px;color:var(--muted);">Checking ZFIN/MGI stock alleles &amp; PubMed for existing ${esc(pv.raw || `p.${pv.ref}${pv.pos}${pv.alt}`)} models…</div>`;
  }
  if (!hasAlleles && !hasLit) return '';

  const alleleChip = (a, sp) => `<span class="pill ${a.matchType === 'exact' ? 'pill-good' : 'pill-warn'}" style="font-size:11.5px;">${sp}: ${sanitizeZfinHtml(a.symbol)}${a.matchType === 'exact' ? ' (exact residue!)' : ' (same position)'}</span>`;
  return `
    <div class="msa-box" style="border-color:var(--emerald);background:color-mix(in srgb, var(--emerald) 6%, var(--surface));">
      <div style="display:flex;justify-content:space-between;align-items:center;gap:8px;flex-wrap:wrap;margin-bottom:6px;">
        <strong style="font-size:12.5px;">Existing Variant-in-Model Stock &amp; Literature Matcher</strong>
        <span class="pill pill-good" style="font-size:11.5px;">${hasAlleles ? `${zfMatches.length + mmMatches.length} allele match` : `${(lit?.zebrafish?.length || 0) + (lit?.mouse?.length || 0)} PubMed hit`}</span>
      </div>
      ${hasAlleles ? `<div style="display:flex;flex-wrap:wrap;gap:6px;margin-bottom:${hasLit ? '8px' : '0'};">${zfMatches.map((a) => alleleChip(a, 'Zebrafish')).join('')}${mmMatches.map((a) => alleleChip(a, 'Mouse')).join('')}</div>` : ''}
      ${hasLit ? `
        <div style="display:flex;flex-direction:column;gap:4px;font-size:12.5px;">
          ${(lit.mouse || []).slice(0, 3).map((p) => `<div><span class="pill pill-info" style="font-size:11px;margin-right:4px;">Mouse</span><a href="${esc(p.url)}" target="_blank" rel="noopener">${esc(p.title)}</a> <span style="color:var(--muted);">(${esc(p.journal)}, ${esc(p.pubDate)})</span></div>`).join('')}
          ${(lit.zebrafish || []).slice(0, 3).map((p) => `<div><span class="pill pill-good" style="font-size:11px;margin-right:4px;">Zebrafish</span><a href="${esc(p.url)}" target="_blank" rel="noopener">${esc(p.title)}</a> <span style="color:var(--muted);">(${esc(p.journal)}, ${esc(p.pubDate)})</span></div>`).join('')}
        </div>
      ` : ''}
    </div>
  `;
}

function renderExonContextSlot() {
  const pv = state.parsedVariant;
  if (!pv?.pos) return '';
  if (state.exonContextLoading) {
    return `<div class="msa-box" style="font-size:13px;color:var(--muted);">Checking MANE Select exon coordinates &amp; splice-junction distance…</div>`;
  }
  const ex = state.exonContext;
  if (!ex) return '';
  const tone = ex.level === 'high' ? 'pill-bad' : ex.level === 'moderate' ? 'pill-warn' : 'pill-good';
  const borderColor = ex.level === 'high' ? 'var(--crimson)' : ex.level === 'moderate' ? 'var(--amber)' : 'var(--border)';
  return `
    <div class="msa-box" style="border-color:${borderColor};">
      <div style="display:flex;justify-content:space-between;align-items:center;gap:8px;flex-wrap:wrap;">
        <strong style="font-size:12.5px;">Exon &amp; Splice-Junction Context (${esc(ex.transcriptId)})</strong>
        <span class="pill ${tone}" style="font-size:11.5px;">Exon ${ex.exonNumber} of ${ex.totalExons}${ex.nearestBoundaryBp !== null ? ` · ${ex.nearestBoundaryBp} bp to splice` : ''}</span>
      </div>
      <div style="font-size:12.5px;color:var(--ink-2);margin-top:4px;">
        Coding nt <code class="mono">${ex.codonNtStart}–${ex.codonNtEnd}</code> (${esc(ex.exonId)}, ${ex.exonCdsLength} coding bp)
        ${ex.dist5p !== null ? ` · 5' junction: <strong>${ex.dist5p} bp</strong>` : ''}
        ${ex.dist3p !== null ? ` · 3' junction: <strong>${ex.dist3p} bp</strong>` : ''}
      </div>
      ${ex.warning ? `<div style="margin-top:6px;font-size:12.5px;color:${ex.level === 'high' ? 'var(--crimson)' : 'var(--amber)'};font-weight:600;">⚠ ${esc(ex.warning)}</div>` : `<div style="margin-top:4px;font-size:12.5px;color:var(--muted);">Interior exonic residue (&gt;10 bp from canonical exon–intron boundaries) — cDNA/mRNA rescue strategy is structurally clean.</div>`}
    </div>
  `;
}

function renderPrimersSlot() {
  const pv = state.parsedVariant;
  if (!pv?.pos || !pv?.alt) return '';
  if (state.primersLoading) {
    return `<div class="msa-box" style="font-size:13px;color:var(--muted);">Designing cDNA site-directed mutagenesis (SDM) primer pairs across Human, Zebrafish &amp; Mouse…</div>`;
  }
  const pr = state.primersData;
  if (!pr || (!pr.human && !pr.zebrafish && !pr.mouse)) return '';
  const card = (info, label) => {
    if (!info) return '';
    return `
      <div class="edit-card">
        <div style="display:flex;justify-content:space-between;align-items:center;gap:4px;">
          <span class="insilico-lbl">${label} (pos ${info.pos})</span>
          <span class="pill ${info.flags.length ? 'pill-warn' : 'pill-good'}" style="font-size:11px;">${info.gcPct}% GC · Tm ${info.tm}°C</span>
        </div>
        <div style="font-size:12px;color:var(--muted);margin:3px 0;">Codon: <code>${esc(info.refCodon)}</code> → <code>${esc(info.altCodon)}</code> (${esc(info.altAA)}) · ${info.length} nt</div>
        <div style="display:flex;align-items:center;gap:4px;margin-top:3px;">
          <span class="mono" style="font-size:11.5px;background:var(--surface-2);padding:2px 5px;border-radius:4px;overflow-x:auto;white-space:nowrap;flex:1;" title="Forward 5'→3'">F: ${esc(info.forward)}</span>
          <button type="button" class="btn btn-sm" style="padding:2px 6px;font-size:11.5px;" data-copy-text="${esc(info.forward)}">Copy</button>
        </div>
        <div style="display:flex;align-items:center;gap:4px;margin-top:3px;">
          <span class="mono" style="font-size:11.5px;background:var(--surface-2);padding:2px 5px;border-radius:4px;overflow-x:auto;white-space:nowrap;flex:1;" title="Reverse 5'→3'">R: ${esc(info.reverse)}</span>
          <button type="button" class="btn btn-sm" style="padding:2px 6px;font-size:11.5px;" data-copy-text="${esc(info.reverse)}">Copy</button>
        </div>
        ${info.flags.length ? `<div style="font-size:11.5px;color:var(--amber);margin-top:4px;">${esc(info.flags.join(' · '))}</div>` : ''}
      </div>
    `;
  };
  return `
    <div class="msa-box">
      <div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:6px;flex-wrap:wrap;gap:6px;">
        <strong style="font-size:12.5px;">cDNA Cloning &amp; Site-Directed Mutagenesis (SDM) Primers</strong>
        <span style="font-size:11.5px;color:var(--muted);">QuikChange-style overlapping pair (not gRNA) · verify Tm with your polymerase</span>
      </div>
      <div class="edit-grid">
        ${card(pr.human, 'Human cDNA')}
        ${card(pr.zebrafish, 'Zebrafish cDNA')}
        ${card(pr.mouse, 'Mouse cDNA')}
      </div>
    </div>
  `;
}

function renderEditingSlot() {
  const pv = state.parsedVariant;
  if (!pv?.pos) return '';
  if (state.editingLoading) {
    return `<div class="msa-box" style="font-size:13px;color:var(--muted);">Checking coding DNA windows &amp; CRISPR/base-editing PAM sites across Human, Zebrafish &amp; Mouse…</div>`;
  }
  const ed = state.editingData;
  if (!ed || (!ed.human && !ed.zebrafish && !ed.mouse)) return '';
  const card = (info, label) => {
    if (!info) return `<div class="edit-card"><div class="insilico-lbl">${label}</div><div style="color:var(--muted);margin-top:4px;">No mapped CDS codon available.</div></div>`;
    const isBE = info.strategy.startsWith('ABE') || info.strategy.startsWith('CBE');
    return `<div class="edit-card">
      <div style="display:flex;justify-content:space-between;align-items:center;">
        <span class="insilico-lbl">${label} (pos ${info.aaPos})</span>
        <span class="pill ${isBE ? 'pill-good' : 'pill-neutral'}" style="font-size:11px;">${info.nggCount} NGG · ${info.pamCount} total PAM</span>
      </div>
      <div class="edit-strategy">${esc(info.strategy)}</div>
      <div style="font-size:12px;color:var(--muted);">
        Codon: <code style="font-weight:700;">${esc(info.wtCodon)}</code> (${esc(info.wtAA)})${info.bestEdit?.mutCodon ? ` → <code>${esc(info.bestEdit.mutCodon)}</code> (${esc(info.bestEdit.sub)})` : ''}
      </div>
    </div>`;
  };
  const umax = state.umaxData;
  const umaxBlocks = [
    ['Zebrafish', umax?.zebrafish || []],
    ['Mouse', umax?.mouse || []],
    ['Human', umax?.human || []],
  ].filter(([, list]) => list.length > 0);
  const famTone = (f) => (f === 'ABE' ? 'pill-info' : f === 'CBE' ? 'pill-good' : 'pill-warn');
  const umaxHTML = umaxBlocks.length ? `
    <div class="msa-box" style="margin-top:10px;border-color:var(--accent-border);">
      <div style="display:flex;justify-content:space-between;align-items:center;gap:8px;flex-wrap:wrap;margin-bottom:6px;">
        <div>
          <strong style="font-size:12.5px;">UMAX Variant-Specific Base-Editing Guides (19 Editors)</strong>
          <span style="font-size:12px;color:var(--muted);margin-left:6px;">ABE-Umax (2024) · TCBE-Umax (2026) · zAYE-1028</span>
        </div>
        <div style="display:flex;gap:5px;flex-wrap:wrap;">
          <a href="https://github.com/thevarshneylab/umax-guide-designer" target="_blank" rel="noopener" class="btn btn-sm" style="font-size:11.5px;">umax-guide-designer ↗</a>
          <a href="https://www.addgene.org/browse/article/28248191/" target="_blank" rel="noopener" class="btn btn-sm" style="font-size:11.5px;">Addgene #222138–144 ↗</a>
          <a href="https://crispor.gi.ucsc.edu/" target="_blank" rel="noopener" class="btn btn-sm" style="font-size:11.5px;">CRISPOR ↗</a>
        </div>
      </div>
      ${umaxBlocks.map(([sp, list]) => {
        const asm = list[0]?.assembly || '';
        return `
        <div style="margin-top:8px;">
          <div style="font-size:12px;font-weight:700;color:var(--ink-2);margin-bottom:4px;display:flex;align-items:center;gap:6px;flex-wrap:wrap;">
            <span>${esc(sp)} — Top Ranked UMAX Guides</span>
            ${list[0]?.genomicVerified ? `<span class="pill pill-good" style="font-size:11px;">✓ Genomic DNA (${esc(asm || 'Ensembl')})</span>` : ''}
          </div>
          <div class="table-wrap">
            <table class="data-table" style="font-size:12px;">
              <thead><tr><th>Score</th><th>Editor</th><th>20-nt Spacer (5′→3′)</th><th>PAM / Locus</th><th>Edit &amp; Pos</th><th>Bystanders (Frame)</th><th>GC%</th></tr></thead>
              <tbody>
                ${list.slice(0, 4).map((g) => `
                  <tr>
                    <td><strong class="mono">${g.score}</strong></td>
                    <td><span class="pill ${famTone(g.family)}" style="font-size:11px;">${esc(g.editor)}</span><div style="font-size:11px;color:var(--muted);">${g.activityPct}% act.</div></td>
                    <td>
                      <div style="display:flex;align-items:center;gap:4px;">
                        <code class="mono" style="font-size:11.5px;">${esc(g.spacer)}</code>
                        <button type="button" class="btn btn-sm" style="padding:1px 5px;font-size:11px;" data-copy-text="${esc(g.spacer)}">Copy</button>
                      </div>
                      ${g.spansIntron ? `<div style="font-size:11px;color:var(--info, #3b82f6);">Spans exon+intron (true genomic seq)</div>` : ''}
                      ${g.ayeProducts ? `<div style="font-size:11px;color:var(--amber);">Context ${esc(g.trinuc)} · Mixed: ${esc(g.ayeProducts.join(', '))}</div>` : ''}
                    </td>
                    <td class="mono">${esc(g.pam)} <span style="font-size:11px;color:var(--muted);">(${esc(g.pamTier)})</span>${g.chrom && g.genomicStart ? `<div style="font-size:11px;color:var(--muted);">${esc(g.chrom)}:${g.genomicStart}–${g.genomicEnd} (${esc(g.genomicStrand || g.strand)})</div>` : ''}</td>
                    <td><code class="mono">${esc(g.editLabel)}</code>${g.inPeak ? ' <span class="pill pill-good" style="font-size:11px;">peak</span>' : ''}<div style="font-size:11px;color:var(--muted);">${esc(g.wtCodon)}→${esc(g.mutCodon)} (${esc(g.wtAA)}→${esc(g.mutAA)})</div></td>
                    <td><span style="color:${g.missenseBystanders ? 'var(--amber)' : 'var(--emerald)'};font-weight:600;">${g.missenseBystanders} missense</span>, ${g.silentBystanders} silent${g.intronicBystanders ? `, <span style="color:var(--amber);">${g.intronicBystanders} intronic</span>` : ''}</td>
                    <td class="mono">${g.gcPct}%${g.hasPolyT ? ' <span style="color:var(--crimson);">TTTT</span>' : ''}</td>
                  </tr>
                `).join('')}
              </tbody>
            </table>
          </div>
        </div>
      `; }).join('')}
      <div style="font-size:11.5px;color:var(--muted);margin-top:6px;">Designed directly on Ensembl genomic DNA (<code>GRCh38</code> / <code>GRCz11</code> / <code>GRCm39</code>) with true intronic flanks—no exon-junction artifacts. Silent bystanders are discounted in ranking. Screen top spacers in CRISPOR / Cas-OFFinder (up to 4 mismatches) before ordering.</div>
    </div>
  ` : (pv.alt ? `<div class="msa-box" style="margin-top:8px;font-size:12.5px;color:var(--muted);">No direct single-base transition/transversion UMAX guide matches <strong>${esc(pv.wt || pv.ref || '')}${pv.pos}${esc(pv.alt)}</strong> — use Prime Editing or HDR knock-in. <a href="https://github.com/thevarshneylab/umax-guide-designer" target="_blank" rel="noopener">umax-guide-designer ↗</a></div>` : '');

  const ki = state.knockInData || {};
  const kiEntries = [
    ['Zebrafish', ki.zebrafish],
    ['Mouse', ki.mouse],
    ['Human', ki.human],
  ].filter(([, k]) => k);
  const kiTone = (tier) => tier === 'base_edit_clean' ? 'pill-good' : tier === 'base_edit_bystander' || tier === 'prime_edit' ? 'pill-info' : tier === 'hdr_ssodn' ? 'pill-warn' : 'pill-bad';
  const kiHTML = kiEntries.length ? `
    <div class="msa-box" style="margin-top:10px;border-left:3px solid var(--accent);">
      <div style="display:flex;align-items:center;justify-content:space-between;gap:8px;flex-wrap:wrap;margin-bottom:8px;">
        <strong>Knock-In Feasibility Checker (Install Patient Variant)</strong>
        <span class="pill pill-info" style="font-size:11.5px;">ABE/CBE · Prime Edit pegRNA · ssODN HDR</span>
      </div>
      <div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(260px,1fr));gap:10px;">
        ${kiEntries.map(([label, k]) => `
          <div style="padding:10px;border-radius:8px;border:1px solid var(--border);background:var(--surface);">
            <div style="display:flex;align-items:center;justify-content:space-between;gap:6px;margin-bottom:6px;">
              <strong>${label}${k.chrom ? ` <span class="mono" style="font-size:11.5px;color:var(--muted);">(${esc(k.chrom)})</span>` : ''}</strong>
              <span class="pill ${kiTone(k.tier)}" style="font-size:11px;">${k.reachable ? esc(k.tier.replace(/_/g, ' ')) : 'Unreachable (NGG)'}</span>
            </div>
            <div style="font-size:12.5px;color:${k.reachable ? 'var(--ink-2)' : 'var(--crimson)'};font-weight:${k.reachable ? '400' : '600'};margin-bottom:6px;">${esc(k.verdict)}</div>
            ${k.baseEditSummary ? `<div style="font-size:11.5px;margin-bottom:4px;"><strong>ABE/CBE:</strong> ${esc(k.baseEditSummary.bystanderNote)}</div>` : ''}
            ${k.pegRNA ? `
              <div style="font-size:11.5px;margin-bottom:4px;padding:5px 6px;border-radius:5px;background:var(--surface-2);">
                <strong>Prime Editing pegRNA:</strong> spacer <code class="mono">${esc(k.pegRNA.spacer)}</code> (${esc(k.pegRNA.pam)})
                ${k.pegRNA.pbs ? `<div>PBS (${k.pegRNA.pbsLen} nt): <code class="mono">${esc(k.pegRNA.pbs)}</code> <button type="button" class="btn btn-sm" style="padding:0 4px;font-size:11px;" data-copy-text="${esc(k.pegRNA.pbs)}">Copy</button></div>` : ''}
                ${k.pegRNA.rtt ? `<div>RTT (${k.pegRNA.rttLen} nt): <code class="mono">${esc(k.pegRNA.rtt)}</code> <button type="button" class="btn btn-sm" style="padding:0 4px;font-size:11px;" data-copy-text="${esc(k.pegRNA.rtt)}">Copy</button></div>` : ''}
                <div style="font-size:11px;color:var(--muted);">${esc(k.pegRNA.note)}</div>
              </div>` : ''}
            ${k.ssODN ? `
              <div style="font-size:11.5px;padding:5px 6px;border-radius:5px;background:var(--surface-2);">
                <strong>ssODN HDR (${k.ssODN.lengthNt} nt, ${k.ssODN.leftArmNt}/${k.ssODN.rightArmNt} arms):</strong>
                <span class="pill ${k.ssODN.pamKilled ? 'pill-good' : 'pill-warn'}" style="font-size:11px;margin-left:4px;">${k.ssODN.pamKilled ? 'PAM-kill ✓' : 'Check PAM'}</span>
                <div style="display:flex;align-items:center;gap:4px;margin-top:3px;">
                  <code class="mono" style="font-size:11px;word-break:break-all;flex:1;">${esc(k.ssODN.sequence)}</code>
                  <button type="button" class="btn btn-sm" style="padding:1px 5px;font-size:11px;flex-shrink:0;" data-copy-text="${esc(k.ssODN.sequence)}">Copy</button>
                </div>
                <div style="font-size:11px;color:var(--muted);margin-top:2px;">${esc(k.ssODN.pamKillNote)}</div>
                ${(() => {
                  const s = k.ssODN.sequence || '';
                  const la = Number(k.ssODN.leftArmNt ?? 0);
                  const wtSeq = (k.ssODN.wtCodon && s.length > la + 3) ? (s.slice(0, la) + k.ssODN.wtCodon + s.slice(la + 3)) : '';
                  const rflp = wtSeq ? findRflpSiteChanges(wtSeq, s) : [];
                  if (!rflp.length) return `<div style="font-size:11px;color:var(--muted);margin-top:3px;"><strong>RFLP Digest Check:</strong> No common 4/6-cutter site gained/lost at codon (use Sanger/ICE or allele-specific PCR).</div>`;
                  return `<div style="font-size:11px;margin-top:4px;display:flex;flex-wrap:wrap;gap:4px;align-items:center;">
                    <strong>Gel RFLP:</strong>
                    ${rflp.slice(0, 4).map((e) => `<span class="pill ${e.action === 'GAIN' ? 'pill-good' : 'pill-warn'}" style="font-size:11px;" title="${esc(e.note)}">${e.action === 'GAIN' ? '+' : '−'} ${esc(e.name)} (${esc(e.site)})</span>`).join('')}
                  </div>`;
                })()}
              </div>` : ''}
          </div>
        `).join('')}
      </div>
    </div>
  ` : '';

  return `
    <div style="margin-top:12px;">
      <div class="field-label" style="margin-bottom:4px;">Base-Editing &amp; Knock-In PAM Feasibility (Ensembl CDS ±27 bp window)</div>
      <div class="edit-grid">
        ${card(ed.human, 'Human')}
        ${card(ed.zebrafish, 'Zebrafish')}
        ${card(ed.mouse, 'Mouse')}
      </div>
      ${kiHTML}
      ${umaxHTML}
    </div>
  `;
}

function renderVariantScoresStrip() {
  const pv = state.parsedVariant;
  if (!pv || !pv.ref || !pv.pos || !pv.alt || pv.alt.length !== 1 || pv.alt === '*') return '';
  if (state.variantScoresLoading) {
    return `<div class="insilico-wrap"><div class="insilico-head"><strong>In-Silico Pathogenicity &amp; Population Frequency (${esc(pv.label)})</strong><span>Loading MyVariant.info / dbNSFP…</span></div></div>`;
  }
  const s = state.variantScores;
  if (!s) return '';

  const amScore = s.alphaMissense?.score;
  const amPred = s.alphaMissense?.pred || '';
  const amTone = amScore == null ? '' : amScore >= 0.564 ? 'tone-bad' : amScore >= 0.34 ? 'tone-warn' : 'tone-good';
  const amLabel = { P: 'Pathogenic', LP: 'Likely Path.', A: 'Ambiguous', LB: 'Likely Benign', B: 'Benign' }[amPred] || amPred || 'dbNSFP';

  const rev = s.revel?.score;
  const revTone = rev == null ? '' : rev >= 0.75 ? 'tone-bad' : rev >= 0.5 ? 'tone-warn' : 'tone-good';
  const revSub = rev == null ? '—' : rev >= 0.75 ? 'Likely Path. (≥0.75)' : rev >= 0.5 ? 'Moderate (0.5–0.75)' : 'Benign-leaning';

  const cadd = s.cadd?.phred;
  const caddTone = cadd == null ? '' : cadd >= 25 ? 'tone-bad' : cadd >= 20 ? 'tone-warn' : 'tone-good';
  const caddSub = cadd == null ? '—' : cadd >= 25 ? 'Top 0.3% (≥25)' : cadd >= 20 ? 'Top 1% (≥20)' : 'Lower impact';

  const sift = s.sift?.score;
  const siftPred = s.sift?.pred || '';
  const siftTone = siftPred === 'D' ? 'tone-bad' : siftPred === 'T' ? 'tone-good' : '';

  const pp = s.polyphen2?.score;
  const ppPred = s.polyphen2?.pred || '';
  const ppTone = ppPred === 'D' ? 'tone-bad' : ppPred === 'P' ? 'tone-warn' : ppPred === 'B' ? 'tone-good' : '';
  const ppLabel = { D: 'Probably dam.', P: 'Possibly dam.', B: 'Benign' }[ppPred] || 'HDIV';

  const af = s.gnomadAf;
  const afTone = af == null || af === 0 ? 'tone-good' : af < 0.0001 ? 'tone-good' : af < 0.01 ? 'tone-warn' : 'tone-bad';

  return `
    <div class="insilico-wrap">
      <div class="insilico-head">
        <span><strong>In-Silico Pathogenicity &amp; Population Frequency</strong> · <span class="mono">${esc(s.change)}</span>${s.hgvsGenomic ? ` · <span class="mono">${esc(s.hgvsGenomic)}</span> (${esc(s.assembly)})` : ''}</span>
        <span>Source: MyVariant.info (dbNSFP &amp; gnomAD)</span>
      </div>
      <div class="insilico-grid">
        <div class="insilico-card ${amTone}">
          <span class="insilico-lbl">AlphaMissense</span>
          <span class="insilico-val">${amScore != null ? amScore.toFixed(3) : '—'}</span>
          <span class="insilico-sub">${esc(amLabel)}</span>
        </div>
        <div class="insilico-card ${revTone}">
          <span class="insilico-lbl">REVEL</span>
          <span class="insilico-val">${rev != null ? rev.toFixed(3) : '—'}</span>
          <span class="insilico-sub">${esc(revSub)}</span>
        </div>
        <div class="insilico-card ${caddTone}">
          <span class="insilico-lbl">CADD Phred</span>
          <span class="insilico-val">${cadd != null ? cadd.toFixed(1) : '—'}</span>
          <span class="insilico-sub">${esc(caddSub)}</span>
        </div>
        <div class="insilico-card ${siftTone}">
          <span class="insilico-lbl">SIFT</span>
          <span class="insilico-val">${sift != null ? sift.toFixed(3) : '—'}</span>
          <span class="insilico-sub">${siftPred === 'D' ? 'Deleterious' : siftPred === 'T' ? 'Tolerated' : '—'}</span>
        </div>
        <div class="insilico-card ${ppTone}">
          <span class="insilico-lbl">PolyPhen-2</span>
          <span class="insilico-val">${pp != null ? pp.toFixed(3) : '—'}</span>
          <span class="insilico-sub">${esc(ppLabel)}</span>
        </div>
        <div class="insilico-card ${afTone}">
          <span class="insilico-lbl">gnomAD Pop AF</span>
          <span class="insilico-val" style="font-size:${af == null ? '13.5px' : '13px'};">${esc(fmtAF(af))}</span>
          <span class="insilico-sub">${af == null || af === 0 ? 'Ultra-rare / absent' : af < 0.0001 ? 'Ultra-rare (<1e-4)' : af < 0.01 ? 'Rare (<1%)' : 'Common (≥1%)'}</span>
        </div>
      </div>
    </div>
  `;
}

// ─── Human Constraint & Diseases & ClinVar ───
function renderGnomadPanel() {
  const h = state.data.human || {};
  const g = h.gnomad;
  if (!g) {
    return `<section class="panel"><div class="panel-head"><h2 class="panel-title">Human Constraint (gnomAD v4)</h2></div><div class="panel-body"><div class="empty-state">No gnomAD constraint metrics returned for ${esc(h.symbol || 'this gene')}.</div></div></section>`;
  }
  const pLI = Number(g.pLI ?? 0);
  const oeLof = Number(g.oe_lof ?? 1);
  const loeuf = Number(g.oe_lof_upper ?? 1);
  const oeMis = Number(g.oe_mis ?? 1);
  const misZ = Number(g.mis_z ?? 0);
  const pLIColor = pLI >= 0.9 ? 'var(--crimson)' : pLI >= 0.5 ? 'var(--amber)' : 'var(--emerald)';
  const loeufColor = loeuf <= 0.35 ? 'var(--crimson)' : loeuf <= 0.6 ? 'var(--amber)' : 'var(--emerald)';
  const misZColor = misZ >= 3.09 ? 'var(--crimson)' : misZ >= 2 ? 'var(--amber)' : 'var(--accent)';
  const interpretation = pLI >= 0.9 || loeuf <= 0.35
    ? 'Strongly LoF-intolerant (haploinsufficient). Heterozygous and homozygous knockouts in vertebrate models are highly informative.'
    : misZ >= 3.09
    ? 'Intolerant of missense variation. Prioritize knock-in point mutants or human WT vs. mutant rescue assays.'
    : 'Moderately tolerant to heterozygous LoF. Consider homozygous null mutants or dominant-negative/GoF variant modeling.';

  return `
    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">Human Constraint (gnomAD v4)</h2>
          <span class="panel-sub">Population intolerance to LoF and missense variation</span>
        </div>
        <a class="btn btn-sm" href="https://gnomad.broadinstitute.org/gene/${encodeURIComponent(h.symbol)}?dataset=gnomad_r4" target="_blank" rel="noopener">gnomAD ↗</a>
      </div>
      <div class="panel-body">
        <div class="constraint-grid">
          <div class="meter">
            <div class="meter-top"><span class="meter-label">pLI (LoF intolerance)</span><span class="meter-val" style="color:${pLIColor};">${fmtDec(pLI, 3)}</span></div>
            <div class="meter-bar"><div class="meter-fill" style="width:${Math.min(100, Math.round(pLI * 100))}%;background:${pLIColor};"></div></div>
            <div class="meter-note">≥ 0.90 indicates extreme LoF intolerance</div>
          </div>
          <div class="meter">
            <div class="meter-top"><span class="meter-label">LOEUF (o/e LoF upper)</span><span class="meter-val" style="color:${loeufColor};">${fmtDec(loeuf, 2)}</span></div>
            <div class="meter-bar"><div class="meter-fill" style="width:${Math.max(4, Math.min(100, Math.round((1 - Math.min(loeuf, 1.5) / 1.5) * 100)))}%;background:${loeufColor};"></div></div>
            <div class="meter-note">o/e LoF: ${fmtDec(oeLof, 2)} · obs ${fmtNum(g.obs_lof)} / exp ${fmtDec(g.exp_lof, 1)}</div>
          </div>
          <div class="meter">
            <div class="meter-top"><span class="meter-label">o/e Missense</span><span class="meter-val">${fmtDec(oeMis, 2)}</span></div>
            <div class="meter-bar"><div class="meter-fill" style="width:${Math.max(4, Math.min(100, Math.round((1 - Math.min(oeMis, 1.5) / 1.5) * 100)))}%;background:var(--accent);"></div></div>
            <div class="meter-note">obs ${fmtNum(g.obs_mis)} / exp ${fmtDec(g.exp_mis, 1)}</div>
          </div>
          <div class="meter">
            <div class="meter-top"><span class="meter-label">Missense Z-score</span><span class="meter-val" style="color:${misZColor};">${fmtDec(misZ, 2)}</span></div>
            <div class="meter-bar"><div class="meter-fill" style="width:${Math.max(4, Math.min(100, Math.round((Math.max(0, misZ) / 6) * 100)))}%;background:${misZColor};"></div></div>
            <div class="meter-note">≥ 3.09 strongly missense-constrained</div>
          </div>
        </div>
        <div style="margin-top:12px;padding:10px 12px;background:var(--accent-soft);border:1px solid var(--accent-border);border-radius:var(--r-sm);font-size:12.5px;color:var(--accent-ink);">
          <strong>Modeling takeaway:</strong> ${esc(interpretation)}
          <div style="display:flex;flex-wrap:wrap;gap:6px;margin-top:8px;">
            <span class="pill ${pLI >= 0.9 || loeuf <= 0.35 ? 'pill-bad' : 'pill-neutral'}" style="font-size:11.5px;">PVS1/LoF Context: ${pLI >= 0.9 || loeuf <= 0.35 ? 'Haploinsufficient' : 'Moderate/Tolerant'}</span>
            <span class="pill ${misZ >= 3.09 ? 'pill-warn' : 'pill-neutral'}" style="font-size:11.5px;">ACMG PP2 Hint: ${misZ >= 3.09 ? 'Missense constrained (Z ≥ 3.09)' : 'Unremarkable missense Z'}</span>
            <span class="pill pill-info" style="font-size:11.5px;">ACMG PM2: Check variant AF in Variant Mapper</span>
          </div>
        </div>
      </div>
    </section>
  `;
}

function renderHumanDiseaseSummaryPanel(compact = false) {
  const h = state.data.human || {};
  const omimList = h.omimDiseases || [];
  const pa = h.panelApp || null;
  const orp = h.orphadata || null;
  if (!omimList.length && !pa && !orp && !h.omimGeneId) {
    return compact ? '' : `<section class="panel"><div class="panel-head"><div class="panel-title-wrap"><h2 class="panel-title">Human Mendelian Diseases (OMIM / PanelApp / Orphanet)</h2><span class="panel-sub">Curated rare-disease summaries, inheritance modes &amp; clinical panels</span></div></div><div class="panel-body"><div class="empty-state">No curated Mendelian disease summaries returned for ${esc(h.symbol || 'this gene')}.</div></div></section>`;
  }

  const inheritance = pa?.modesOfInheritance?.length ? pa.modesOfInheritance : (orp?.inheritance || []);
  const onset = orp?.onset || [];
  const shownDiseases = compact ? omimList.slice(0, 4) : omimList;

  const stripParts = [];
  if (h.omimGeneId) {
    stripParts.push(`<a class="omim-link" href="https://omim.org/entry/${encodeURIComponent(h.omimGeneId)}" target="_blank" rel="noopener">OMIM Gene: ${esc(h.omimGeneId)} ↗</a>`);
  }
  if (inheritance.length) {
    stripParts.push(`<span class="clinical-strip-lbl">Inheritance:</span>${inheritance.map((m) => `<span class="pill pill-accent">${esc(m)}</span>`).join('')}`);
  }
  if (onset.length) {
    stripParts.push(`<span class="clinical-strip-lbl" style="margin-left:4px;">Onset:</span>${onset.map((o) => `<span class="pill pill-neutral">${esc(o)}</span>`).join('')}`);
  }
  if (pa) {
    const tone = pa.greenCount > 0 ? 'pill-good' : pa.amberCount > 0 ? 'pill-warn' : 'pill-bad';
    stripParts.push(`<span class="pill ${tone}" style="margin-left:auto;"><span class="panelapp-dot ${pa.greenCount > 0 ? 'green' : pa.amberCount > 0 ? 'amber' : 'red'}"></span>PanelApp: ${pa.greenCount} Green / ${pa.totalPanels} panels</span>`);
  }

  const cardsHTML = shownDiseases.length ? `
    <div class="disease-card-grid">
      ${shownDiseases.map((d) => `
        <article class="disease-card">
          <div class="disease-card-head">
            <h3 class="disease-card-title">${esc(d.name)}</h3>
            ${d.acronym ? `<span class="disease-acronym">${esc(d.acronym)}</span>` : ''}
          </div>
          ${d.description ? `<p class="disease-desc">${esc(d.description)}</p>` : ''}
          ${d.note ? `<div style="font-size:12.5px;color:var(--muted);font-style:italic;">Note: ${esc(d.note)}</div>` : ''}
          <div class="disease-meta-row">
            ${d.mim ? `<a class="omim-link" href="https://omim.org/entry/${encodeURIComponent(d.mim)}" target="_blank" rel="noopener">OMIM:${esc(d.mim)} ↗</a>` : ''}
            ${(d.pmids || []).slice(0, 2).map((pmid) => `<a class="ev-chip" href="https://pubmed.ncbi.nlm.nih.gov/${encodeURIComponent(pmid)}/" target="_blank" rel="noopener">PMID:${esc(pmid)} ↗</a>`).join('')}
          </div>
        </article>
      `).join('')}
    </div>
  ` : (orp?.disorders?.length ? `<div class="chip-list">${orp.disorders.map((d) => `<a class="omim-link" href="${esc(d.url)}" target="_blank" rel="noopener">ORPHA:${esc(d.orphaCode)} · ${esc(d.name)} ↗</a>`).join('')}</div>` : '');

  const panelAppTableHTML = !compact && pa?.panels?.length ? `
    <div style="margin-top:16px;">
      <div class="field-label" style="margin-bottom:6px;">Genomics England PanelApp Diagnostic Panels (${pa.greenCount} Green, ${pa.amberCount} Amber, ${pa.redCount} Red)</div>
      <div class="table-wrap" style="border:1px solid var(--border);border-radius:var(--r-md);">
        <table class="data-table">
          <thead><tr><th>Panel</th><th>Status</th><th>Inheritance</th><th>Phenotypes</th></tr></thead>
          <tbody>${pa.panels.map((p) => {
            const dotCls = p.status === 'Green' ? 'green' : p.status === 'Amber' ? 'amber' : 'red';
            const pillCls = p.status === 'Green' ? 'pill-good' : p.status === 'Amber' ? 'pill-warn' : 'pill-bad';
            return `<tr>
              <td style="font-weight:600;"><a href="https://panelapp.genomicsengland.co.uk/panels/${encodeURIComponent(p.id)}/" target="_blank" rel="noopener">${esc(p.name)} ↗</a></td>
              <td><span class="pill ${pillCls}"><span class="panelapp-dot ${dotCls}"></span>${esc(p.status)}</span></td>
              <td style="font-size:13px;">${esc(p.moi || '—')}${p.mop ? `<div style="font-size:12px;color:var(--muted);">${esc(p.mop)}</div>` : ''}</td>
              <td style="font-size:13px;color:var(--ink-2);">${esc(p.phenotypes.join('; ') || '—')}</td>
            </tr>`;
          }).join('')}</tbody>
        </table>
      </div>
    </div>
  ` : '';

  const orphaChipsHTML = !compact && orp?.disorders?.length ? `
    <div style="margin-top:14px;">
      <div class="field-label" style="margin-bottom:6px;">Orphanet Rare Disease Entries (${orp.total})</div>
      <div class="chip-list">
        ${orp.disorders.map((d) => `<a class="omim-link" href="${esc(d.url)}" target="_blank" rel="noopener" title="${esc([...d.inheritance, ...d.onset].join(' · '))}">ORPHA:${esc(d.orphaCode)} · ${esc(d.name)} ↗</a>`).join('')}
      </div>
    </div>
  ` : '';

  return `
    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">Human Mendelian Diseases &amp; Clinical Summary${omimList.length ? ` (${omimList.length})` : ''}</h2>
          <span class="panel-sub">Concise OMIM-linked clinical summaries (via UniProt), inheritance &amp; onset (Orphanet), and diagnostic panels (PanelApp)</span>
        </div>
        <div style="display:flex;gap:6px;flex-wrap:wrap;">
          ${h.omimGeneId ? `<a class="btn btn-sm" href="https://omim.org/entry/${encodeURIComponent(h.omimGeneId)}" target="_blank" rel="noopener">OMIM ↗</a>` : ''}
          ${compact && (omimList.length > 4 || pa?.panels?.length) ? `<button type="button" class="btn btn-sm" data-goto-tab="clinical">All syndromes &amp; panels →</button>` : ''}
        </div>
      </div>
      <div class="panel-body">
        ${stripParts.length ? `<div class="clinical-strip">${stripParts.join('')}</div>` : ''}
        ${cardsHTML}
        ${panelAppTableHTML}
        ${orphaChipsHTML}
      </div>
    </section>
  `;
}

function renderDiseasesPanel(limit = 15) {
  const h = state.data.human || {};
  const rows = h.diseases?.rows || [];
  const total = h.diseases?.total || 0;
  return `
    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">Human Disease Associations (OpenTargets)</h2>
          <span class="panel-sub">${fmtNum(total)} total associated traits &amp; disorders · with OMIM links &amp; evidence sources</span>
        </div>
        ${h.ensemblId ? `<a class="btn btn-sm" href="https://platform.opentargets.org/target/${encodeURIComponent(h.ensemblId)}/associations" target="_blank" rel="noopener">OpenTargets ↗</a>` : ''}
      </div>
      ${rows.length ? `<div class="table-wrap"><table class="data-table">
        <thead><tr><th>Disease / Phenotype</th><th>Evidence</th><th>Score</th></tr></thead>
        <tbody>${rows.slice(0, limit).map((r) => `
          <tr>
            <td>
              <div style="font-weight:600;color:var(--ink);">${esc(r.name)}</div>
              <div style="display:flex;flex-wrap:wrap;gap:4px;margin-top:4px;align-items:center;">
                <span class="mono" style="font-size:11.5px;color:var(--muted);">${esc(r.id)}</span>
                ${(r.omimIds || []).slice(0, 2).map((m) => `<a class="omim-link" href="https://omim.org/entry/${encodeURIComponent(m)}" target="_blank" rel="noopener">OMIM:${esc(m)} ↗</a>`).join('')}
                ${(r.orphaIds || []).slice(0, 1).map((o) => `<a class="ev-chip" href="https://www.orpha.net/en/disease/detail/${encodeURIComponent(o)}" target="_blank" rel="noopener">ORPHA:${esc(o)}</a>`).join('')}
              </div>
            </td>
            <td><div style="display:flex;flex-wrap:wrap;gap:4px;">${(r.evidence || []).length ? r.evidence.map((e) => `<span class="ev-chip" title="OpenTargets evidence score: ${e.score.toFixed(2)}">${esc(e.label)}</span>`).join('') : '<span style="font-size:12px;color:var(--subtle);">—</span>'}</div></td>
            <td><span class="score-bar-inline"><span class="score-track"><span class="score-fill" style="width:${Math.round(r.score * 100)}%;"></span></span><span class="mono" style="font-size:12.5px;">${r.score.toFixed(2)}</span></span></td>
          </tr>
        `).join('')}</tbody>
      </table></div>` : `<div class="panel-body"><div class="empty-state">No disease associations returned.</div></div>`}
    </section>
  `;
}

function renderClinVarPanel(limit = 35) {
  const h = state.data.human || {};
  const all = h.clinvar?.items || [];
  const total = h.clinvar?.total || 0;
  const qPos = state.parsedVariant?.pos || null;
  const amScore = state.variantScores?.alphaMissense?.score ?? null;
  const annotated = all.map((v) => ({ v, triage: classifyClinvarTriage(v, qPos, amScore) }));
  const filtered = annotated.filter(({ v, triage }) => {
    if (state.clinvarFilter === 'path') return clinSigTone(v.significance) === 'bad';
    if (state.clinvarFilter === 'vus') return triage.isVus;
    if (state.clinvarFilter === 'conflicting') return triage.isConflicting;
    if (state.clinvarFilter === 'highsub') return triage.isHighSub;
    return true;
  }).slice(0, limit);

  return `
    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">ClinVar Variants (${fmtNum(total)})</h2>
          <span class="panel-sub">Click any row to map the residue across both zebrafish and mouse · BUDDY-style VUS triage badges</span>
        </div>
        <div class="filter-chips">
          ${[['all', 'All'], ['path', 'Pathogenic / LP'], ['vus', 'VUS / Conflicting'], ['conflicting', 'Conflicting'], ['highsub', 'High-Sub']].map(([k, lbl]) => `
            <button type="button" class="chip-btn ${state.clinvarFilter === k ? 'active' : ''}" data-clinvar-filter="${k}">${lbl}</button>
          `).join('')}
        </div>
      </div>
      ${filtered.length ? `<div class="table-wrap"><table class="data-table">
        <thead><tr><th>Variant</th><th>Protein Change</th><th>Significance &amp; Triage</th><th>Condition</th><th>Action</th></tr></thead>
        <tbody>${filtered.map(({ v, triage }) => {
          const tone = clinSigTone(v.significance);
          return `<tr class="${v.position ? 'clickable' : ''}" ${v.position ? `data-set-variant="${esc(v.proteinChange || String(v.position))}"` : ''}>
            <td><a class="mono" style="font-size:13px;" href="https://www.ncbi.nlm.nih.gov/clinvar/variation/${encodeURIComponent(v.id)}/" target="_blank" rel="noopener" onclick="event.stopPropagation();">${esc(v.accession || v.id)}</a><div style="font-size:12px;color:var(--muted);max-width:280px;overflow:hidden;text-overflow:ellipsis;white-space:nowrap;" title="${esc(v.title)}">${esc(v.title)}</div></td>
            <td class="mono" style="font-weight:600;white-space:nowrap;">${esc(v.proteinChange || '—')}</td>
            <td>
              <span class="pill pill-${tone}">${esc(v.significance)}</span>
              ${triage.isConflicting ? ` <span class="pill pill-warn" style="font-size:11px;">Conflicting</span>` : ''}
              ${triage.isHighSub ? ` <span class="pill pill-info" style="font-size:11px;" title="${esc(v.reviewStatus || 'Multiple submitters')}">High-sub</span>` : ''}
              ${triage.isDiscordant ? ` <span class="pill pill-bad" style="font-size:11px;" title="${esc(triage.discordNote)}">AM Discordant</span>` : ''}
            </td>
            <td style="font-size:13px;color:var(--ink-2);">${esc(v.traits?.join('; ') || '—')}</td>
            <td>${v.position ? `<button type="button" class="btn btn-sm" data-set-variant="${esc(v.proteinChange || String(v.position))}">Align →</button>` : '<span style="color:var(--subtle);font-size:12px;">Non-coding</span>'}</td>
          </tr>`;
        }).join('')}</tbody>
      </table></div>` : `<div class="panel-body"><div class="empty-state">No ClinVar variants match this filter.</div></div>`}
    </section>
  `;
}

// ─── Per-Species Reusable Inline Switcher ───
function renderInlineSpeciesSwitch() {
  const z = state.data.selectedZebrafish;
  const m = state.data.selectedMouse;
  if (!z && !m) return '';
  return `<div class="species-seg" role="tablist" aria-label="Choose model organism">
    ${z ? `<button type="button" class="species-btn ${state.activeSpecies === 'zebrafish' ? 'active' : ''}" data-set-species="zebrafish">Zebrafish <small>${esc(z.symbol)}</small></button>` : ''}
    ${m ? `<button type="button" class="species-btn ${state.activeSpecies === 'mouse' ? 'active' : ''}" data-set-species="mouse">Mouse <small>${esc(m.symbol)}</small></button>` : ''}
  </div>`;
}

// ─── Orthology & Paralogs ───
function renderOrthologyPanel() {
  const m = getModel();
  const db = modDbInfo(m);
  const cross = m?.crossSpeciesOrthologs || [];
  const paralogs = m?.paralogs || [];
  const zfOrthos = state.data.zebrafishOrthologs || [];
  const o3 = state.data.human?.orthology3sp;
  const og = state.data.human?.orthologyGroup;
  const ratioLabel = og?.cnt ? `${og.cnt[0]}:${og.cnt[1]}:${og.cnt[2]}` : '';
  const ratioBadge = ratioLabel
    ? `<span class="pill ${ratioLabel === '1:1:1' ? 'pill-good' : ratioLabel === '1:1:2' ? 'pill-info' : 'pill-warn'}" style="font-size:11.5px;" title="Human : Mouse : Zebrafish gene count ratio">H:M:Z ${ratioLabel}</span>`
    : '';
  const famHTML = og && (og.h?.length > 1 || og.m?.length > 1 || og.z?.length > 2) ? `
    <div style="grid-column:1 / -1;padding:8px 10px;border-radius:var(--r-sm);background:var(--surface-2,rgba(148,163,184,0.08));border:1px solid var(--border);font-size:12.5px;">
      <div style="font-weight:700;margin-bottom:4px;">Family Cluster Members (${og.cnt[0]} Human · ${og.cnt[1]} Mouse · ${og.cnt[2]} Zebrafish)${og.addedStructFish ? ' · <span style="color:var(--amber);">includes structure-only fish member(s)</span>' : ''}</div>
      ${og.h?.length ? `<div style="margin-bottom:3px;"><span style="color:var(--muted);">Human:</span> ${og.h.slice(0, 18).map((s) => `<button type="button" class="algo-chip" style="cursor:pointer;border:1px solid var(--border);" data-quick-gene="${esc(s)}">${esc(s)}</button>`).join(' ')}${og.h.length > 18 ? ` <span style="color:var(--muted);">+${og.h.length - 18} more</span>` : ''}</div>` : ''}
      ${og.m?.length > 1 ? `<div style="margin-bottom:3px;"><span style="color:var(--muted);">Mouse:</span> <code>${esc(og.m.slice(0, 16).join(', '))}${og.m.length > 16 ? ` (+${og.m.length - 16})` : ''}</code></div>` : ''}
      ${og.z?.length > 1 ? `<div><span style="color:var(--muted);">Zebrafish:</span> <code>${esc(og.z.slice(0, 16).join(', '))}${og.z.length > 16 ? ` (+${og.z.length - 16})` : ''}</code></div>` : ''}
    </div>
  ` : '';
  const o3Card = o3 ? `
    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">3-Species Curated &amp; Structural Orthology Summary</h2>
          <span class="panel-sub">Human–Mouse–Zebrafish local index · ${esc((o3.groupType || 'ungrouped').replace(/_/g, ' '))}${o3.groupId ? ` · Group <code>${esc(o3.groupId)}</code>` : ''}</span>
        </div>
        <div style="display:flex;gap:6px;align-items:center;flex-wrap:wrap;">
          ${ratioBadge}
          <span class="pill ${o3.matchCat === 'both_mouse_and_zebrafish' ? 'pill-good' : o3.matchCat === 'no_supported_match' ? 'pill-neutral' : 'pill-info'}">${esc((o3.matchCat || '').replace(/_/g, ' '))}</span>
        </div>
      </div>
      <div class="panel-body" style="display:grid;grid-template-columns:repeat(auto-fit,minmax(260px,1fr));gap:10px;font-size:13px;">
        <div class="edit-card">
          <div style="display:flex;justify-content:space-between;align-items:center;gap:6px;">
            <strong>Zebrafish (<em>D. rerio</em>)</strong>
            <span class="pill ${o3.zfSupported ? 'pill-good' : o3.zfStructOnly ? 'pill-warn' : 'pill-neutral'}" style="font-size:11px;">${o3.zfSupported ? 'Supported' : o3.zfStructOnly ? 'Structural candidate only' : 'No match'}</span>
          </div>
          <div style="margin-top:4px;color:var(--ink-2);">Symbols: <code>${esc(o3.zfSymbols?.join(', ') || '—')}</code></div>
          ${o3.zfRefSeqTxs?.length ? `<div style="margin-top:3px;font-size:12px;color:var(--muted);">RefSeq tx: <code>${esc(o3.zfRefSeqTxs.slice(0, 4).join(', '))}${o3.zfRefSeqTxs.length > 4 ? ` (+${o3.zfRefSeqTxs.length - 4})` : ''}</code></div>` : ''}
          ${o3.zfRefSeqProts?.length ? `<div style="margin-top:2px;font-size:12px;color:var(--muted);">RefSeq prot: <code>${esc(o3.zfRefSeqProts.slice(0, 4).join(', '))}${o3.zfRefSeqProts.length > 4 ? ` (+${o3.zfRefSeqProts.length - 4})` : ''}</code></div>` : ''}
        </div>
        <div class="edit-card">
          <div style="display:flex;justify-content:space-between;align-items:center;gap:6px;">
            <strong>Mouse (<em>M. musculus</em>)</strong>
            <span class="pill ${o3.mmSupported ? 'pill-good' : o3.mmStructOnly ? 'pill-warn' : 'pill-neutral'}" style="font-size:11px;">${o3.mmSupported ? 'Supported' : o3.mmStructOnly ? 'Structural candidate only' : 'No match'}</span>
          </div>
          <div style="margin-top:4px;color:var(--ink-2);">Symbols: <code>${esc(o3.mmSymbols?.join(', ') || '—')}</code></div>
          ${o3.mmIds?.length ? `<div style="margin-top:3px;font-size:12px;color:var(--muted);">Ensembl: <code>${esc(o3.mmIds.slice(0, 4).join(', '))}${o3.mmIds.length > 4 ? ` (+${o3.mmIds.length - 4})` : ''}</code></div>` : ''}
        </div>
        ${famHTML}
      </div>
    </section>
  ` : '';

  return `
    ${o3Card}
    ${zfOrthos.length > 1 ? `
      <section class="panel">
        <div class="panel-head">
          <div class="panel-title-wrap">
            <h2 class="panel-title">Zebrafish Ohnologs (Teleost Whole-Genome Duplication)</h2>
            <span class="panel-sub">Click an ohnolog to switch the zebrafish comparison column</span>
          </div>
        </div>
        <div class="table-wrap"><table class="data-table">
          <thead><tr><th>Symbol</th><th>ZFIN ID</th><th>Type</th><th>AA Identity</th><th>Alliance Score</th><th></th></tr></thead>
          <tbody>${zfOrthos.map((o) => `
            <tr>
              <td class="mono" style="font-style:italic;font-weight:700;">${esc(o.symbol || o.ensemblId)}</td>
              <td class="mono" style="font-size:13px;">${o.zfinId ? `<a href="https://zfin.org/${encodeURIComponent(o.zfinId.replace(/^ZFIN:/, ''))}" target="_blank" rel="noopener">${esc(o.zfinId)}</a>` : esc(o.ensemblId || '—')}</td>
              <td><span class="pill pill-warn">${esc(o.orthologyType.replace('ortholog_', ''))}</span></td>
              <td class="mono">${o.percId ? `${o.percId.toFixed(1)}%` : '—'}</td>
              <td class="mono">${o.allianceScore != null ? `${o.allianceScore}/${o.allianceTotal}` : '—'}</td>
              <td>${o.symbol === state.data.selectedZebrafish?.symbol ? '<span class="pill pill-accent">Selected</span>' : `<button type="button" class="btn btn-sm btn-primary" data-switch-zf="${esc(o.symbol || o.zfinId || o.ensemblId)}">Switch</button>`}</td>
            </tr>
          `).join('')}</tbody>
        </table></div>
      </section>
    ` : ''}

    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">Cross-Species Ortholog Consensus (Alliance / DIOPT-style)</h2>
          <span class="panel-sub">Multi-algorithm prediction consensus anchored on ${db.label} <em>${esc(m?.symbol || '')}</em></span>
        </div>
        ${renderInlineSpeciesSwitch()}
      </div>
      ${cross.length ? `<div class="table-wrap"><table class="data-table">
        <thead><tr><th>Species</th><th>Gene</th><th>Consensus</th><th>Matched Algorithms</th></tr></thead>
        <tbody>${cross.slice(0, 12).map((o) => `
          <tr>
            <td style="font-style:italic;white-space:nowrap;">${esc(o.species)}</td>
            <td class="mono" style="font-weight:600;">${esc(o.symbol)}<div style="font-size:12px;font-weight:400;color:var(--muted);">${esc(o.id)}</div></td>
            <td style="white-space:nowrap;"><span class="score-bar-inline"><span class="score-track"><span class="score-fill" style="width:${o.totalMethods ? Math.round((o.score / o.totalMethods) * 100) : 0}%;background:${o.strictBest ? 'var(--emerald)' : 'var(--accent)'};"></span></span><span class="mono" style="font-weight:700;">${o.score}/${o.totalMethods}</span></span>${o.strictBest ? ' <span class="pill pill-good" style="margin-left:4px;">Best</span>' : ''}</td>
            <td><div class="chip-list">${o.matchedMethods.map((al) => `<span class="algo-chip">${esc(al)}</span>`).join('')}</div></td>
          </tr>
        `).join('')}</tbody>
      </table></div>` : `<div class="panel-body"><div class="empty-state">No cross-species Alliance ortholog records returned.</div></div>`}
    </section>

    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">${db.label} Paralogs (<em>${db.latin}</em>)</h2>
          <span class="panel-sub">Check closely related paralogs that may compensate for knockouts</span>
        </div>
      </div>
      ${paralogs.length ? `<div class="table-wrap"><table class="data-table">
        <thead><tr><th>Paralog</th><th>ID</th><th>Name</th><th>Algorithms</th><th></th></tr></thead>
        <tbody>${paralogs.map((p) => `
          <tr>
            <td class="mono" style="font-style:italic;font-weight:700;">${esc(p.symbol)}</td>
            <td class="mono" style="font-size:13px;">${esc(p.id)}</td>
            <td style="color:var(--ink-2);">${esc(p.name)}</td>
            <td><div class="chip-list">${p.methods.slice(0, 4).map((al) => `<span class="algo-chip">${esc(al)}</span>`).join('')}</div></td>
            <td><button type="button" class="btn btn-sm" data-jump-gene="${esc(p.symbol)}">Explore →</button></td>
          </tr>
        `).join('')}</tbody>
      </table></div>` : `<div class="panel-body"><div class="empty-state">No paralogs recorded in Alliance for <em>${esc(m?.symbol || '')}</em>.</div></div>`}
    </section>
  `;
}

// ─── Alleles, Phenotypes & Models (ZFIN or MGI) ───
function renderAllelesAndModelsPanel(compact = false) {
  const model = getModel();
  const db = modDbInfo(model);
  const allelesAll = model?.alleles?.items || [];
  const totalAlleles = model?.alleles?.total || 0;
  const searchLower = state.alleleSearch.toLowerCase();
  const filteredAlleles = allelesAll.filter((a) => {
    if (state.alleleFilter === 'pheno' && !a.hasPhenotype) return false;
    if (state.alleleFilter === 'disease' && !a.hasDisease) return false;
    if (state.alleleFilter === 'point' && !a.variantType.includes('point')) return false;
    if (searchLower && !(`${a.symbol} ${a.synonyms.join(' ')} ${a.variantType}`).toLowerCase().includes(searchLower)) return false;
    return true;
  });

  const phenosAll = model?.phenotypes?.items || [];
  const totalPhenos = model?.phenotypes?.total || 0;
  const pSearch = state.phenoSearch.toLowerCase();
  const filteredPhenos = phenosAll.filter((p) => !pSearch || p.statement.toLowerCase().includes(pSearch) || p.citation.toLowerCase().includes(pSearch));
  const modelsList = model?.models?.items || [];
  const totalModels = model?.models?.total || 0;

  return `
    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">${db.db} Mutant &amp; Variant Alleles — ${db.label} <em>${esc(model?.symbol || '')}</em> (${fmtNum(totalAlleles)})</h2>
          <span class="panel-sub">Curated ${db.isMouse ? 'MGI alleles (phenotype-annotated prioritized)' : 'ZFIN alleles with phenotype & disease model flags'}</span>
        </div>
        <div class="table-controls">
          ${renderInlineSpeciesSwitch()}
          <input id="allele-search-input" class="input" style="width:155px;padding:5px 9px;font-size:13px;" type="text" value="${esc(state.alleleSearch)}" placeholder="Filter allele…" />
          <div class="filter-chips">
            ${[['all', 'All'], ['pheno', 'Phenotype'], ['disease', 'Disease'], ['point', 'Point Mut']].map(([k, lbl]) => `
              <button type="button" class="chip-btn ${state.alleleFilter === k ? 'active' : ''}" data-allele-filter="${k}">${lbl}</button>
            `).join('')}
          </div>
        </div>
      </div>
      ${filteredAlleles.length ? `<div class="table-wrap"><table class="data-table">
        <thead><tr><th>Allele</th><th>Synonyms / Change</th><th>Type</th><th>Annotations</th><th>Locus</th></tr></thead>
        <tbody>${filteredAlleles.slice(0, compact ? 8 : 60).map((a) => `
          <tr>
            <td><a class="mono" style="font-weight:700;font-style:italic;" href="${db.alleleUrl(a.id)}" target="_blank" rel="noopener">${sanitizeZfinHtml(a.symbol)}</a><div style="font-size:12px;color:var(--muted);">${esc(a.id)}</div></td>
            <td class="mono" style="font-size:13px;color:var(--ink-2);">${sanitizeZfinHtml(a.synonyms.filter((s) => s !== a.symbol).join(', ') || '—')}</td>
            <td><span class="pill pill-neutral">${esc(a.variantType || a.alterationType || 'allele')}</span></td>
            <td><div style="display:flex;gap:4px;flex-wrap:wrap;">${a.hasPhenotype ? '<span class="pill pill-good">Phenotype</span>' : ''}${a.hasDisease ? '<span class="pill pill-info">Disease</span>' : ''}${!a.hasPhenotype && !a.hasDisease ? '<span style="color:var(--subtle);font-size:12px;">Unannotated</span>' : ''}</div></td>
            <td class="mono" style="font-size:12.5px;color:var(--muted);white-space:nowrap;">${a.chromosome && a.start ? `chr${esc(a.chromosome)}:${fmtNum(a.start)}` : '—'}</td>
          </tr>
        `).join('')}</tbody>
      </table></div>` : `<div class="panel-body"><div class="empty-state">No ${db.db} alleles match the current filter.</div></div>`}
      ${compact && totalAlleles > 8 ? `<div style="padding:10px 18px;border-top:1px solid var(--border);text-align:right;"><button type="button" class="btn btn-sm" data-goto-tab="models">View all ${fmtNum(totalAlleles)} alleles, phenotypes &amp; models →</button></div>` : ''}
    </section>

    ${compact ? '' : `
      <div class="grid-2">
        <section class="panel">
          <div class="panel-head">
            <div class="panel-title-wrap">
              <h2 class="panel-title">${db.isMouse ? 'Mammalian Phenotypes (MP)' : 'Curated Phenotypes (ZFA/EQ)'} (${fmtNum(totalPhenos)})</h2>
              <span class="panel-sub">${db.db} ontology statements with PubMed references</span>
            </div>
            <input id="pheno-search-input" class="input" style="width:160px;padding:5px 9px;font-size:13px;" type="text" value="${esc(state.phenoSearch)}" placeholder="Filter phenotypes…" />
          </div>
          ${filteredPhenos.length ? `<div class="table-wrap"><table class="data-table">
            <thead><tr><th>Phenotype Statement</th><th>Reference</th></tr></thead>
            <tbody>${filteredPhenos.slice(0, 45).map((p) => {
              const ptHit = textMatchesPatient(p.statement, parsePatientTerms(state.patientPhenoRaw));
              return `<tr class="${ptHit ? 'pt-match-row' : ''}">
                <td style="font-weight:500;">${sanitizeZfinHtml(p.statement)}${ptHit ? ' <span class="pill pill-good" style="margin-left:4px;">Match</span>' : ''}</td>
                <td style="font-size:12.5px;color:var(--muted);white-space:nowrap;">
                  ${p.pmid ? `<a href="https://pubmed.ncbi.nlm.nih.gov/${encodeURIComponent(p.pmid)}/" target="_blank" rel="noopener">${esc(p.citation || `PMID:${p.pmid}`)}</a>` : esc(p.citation || '—')}
                </td>
              </tr>`;
            }).join('')}</tbody>
          </table></div>` : `<div class="panel-body"><div class="empty-state">No phenotype annotations match this filter.</div></div>`}
        </section>

        <section class="panel">
          <div class="panel-head">
            <div class="panel-title-wrap">
              <h2 class="panel-title">${db.label} Disease &amp; Mutant Models (${fmtNum(totalModels)})</h2>
              <span class="panel-sub">Curated genotypes &amp; strains from ${db.db} via Alliance</span>
            </div>
          </div>
          ${modelsList.length ? `<div class="table-wrap"><table class="data-table">
            <thead><tr><th>Genotype / Line</th><th>Associated Phenotypes</th></tr></thead>
            <tbody>${modelsList.slice(0, 30).map((mod) => `
              <tr>
                <td><a class="mono" style="font-size:13px;font-weight:600;" href="${db.modelUrl(mod.id)}" target="_blank" rel="noopener">${sanitizeZfinHtml(mod.name)}</a><div style="font-size:11.5px;color:var(--muted);">${esc(mod.id)}</div></td>
                <td style="font-size:13px;color:var(--ink-2);">${sanitizeZfinHtml(mod.phenotypes.join('; ') || '—')}</td>
              </tr>
            `).join('')}</tbody>
          </table></div>` : `<div class="panel-body"><div class="empty-state">No ${db.label.toLowerCase()} models listed for <em>${esc(model?.symbol || '')}</em>.</div></div>`}
        </section>
      </div>
    `}
  `;
}

// ─── Expression Atlas (Zebrafish ZFS or Mouse Theiler stages) ───
function renderExpressionPanel() {
  const model = getModel();
  const db = modDbInfo(model);
  const calls = model?.expression?.calls || [];
  const flt = state.exprFilter.toLowerCase();
  const filtered = calls.filter((c) => !flt || c.anatomy.toLowerCase().includes(flt) || c.stage.toLowerCase().includes(flt));

  return `
    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">Spatiotemporal Expression Matrix — ${db.label} <em>${esc(model?.symbol || '')}</em> (Bgee v2)</h2>
          <span class="panel-sub">${db.isMouse ? 'Mouse Theiler developmental stage' : 'Zebrafish developmental stage'} × anatomy RNA-Seq intensity</span>
        </div>
        <div style="display:flex;gap:8px;align-items:center;flex-wrap:wrap;">
          ${renderInlineSpeciesSwitch()}
          ${model?.ensemblId ? `<a class="btn btn-sm" href="https://www.bgee.org/gene/${encodeURIComponent(model.ensemblId)}" target="_blank" rel="noopener">Bgee ↗</a>` : ''}
        </div>
      </div>
      <div class="panel-body">${renderExpressionHeatmap(calls)}</div>
    </section>

    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">Top Expression Calls (${calls.length})</h2>
          <span class="panel-sub">Ranked by normalized Bgee expression score (0–100)</span>
        </div>
        <input id="expr-search-input" class="input" style="width:190px;padding:5px 9px;font-size:13px;" type="text" value="${esc(state.exprFilter)}" placeholder="Filter tissue or stage…" />
      </div>
      <div class="panel-body">
        ${filtered.length ? filtered.slice(0, 28).map((c) => `
          <div class="expr-row">
            <div><div class="expr-anat">${esc(c.anatomy)}</div><div class="expr-stage">${esc(c.stage)}</div></div>
            <div class="expr-bar-bg"><div class="expr-bar-fill" style="width:${Math.max(3, Math.min(100, c.score))}%;background:${c.score >= 80 ? 'var(--accent)' : c.score >= 60 ? '#2b8a96' : '#76bac3'};"></div></div>
            <div class="expr-score">${c.score.toFixed(1)} ${c.quality === 'gold' ? '<span style="color:var(--emerald);font-size:11.5px;">●</span>' : ''}</div>
          </div>
        `).join('') : '<div class="empty-state">No expression calls match this filter.</div>'}
      </div>
    </section>
  `;
}

// ─── Network, GO & Literature ───
function renderNetworkAndLitPanel() {
  const h = state.data.human || {};
  const model = getModel();
  const db = modDbInfo(model);
  const partners = model?.interactions || [];
  const lit = model?.literature?.items || [];
  const totalLit = model?.literature?.total || 0;

  return `
    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">${db.label} Protein-Protein Interaction Network (STRING)</h2>
          <span class="panel-sub"><em>${db.latin}</em> (taxid ${db.taxid}) high-confidence interactors for <em>${esc(model?.symbol || '')}</em></span>
        </div>
        <div style="display:flex;gap:8px;align-items:center;flex-wrap:wrap;">
          ${renderInlineSpeciesSwitch()}
          ${model?.symbol ? `<a class="btn btn-sm" href="https://string-db.org/network/${db.taxid}.${encodeURIComponent(model.symbol)}" target="_blank" rel="noopener">STRING ↗</a>` : ''}
        </div>
      </div>
      <div class="panel-body">
        <div class="network-wrap">
          ${renderStringNetworkSVG(model?.symbol || '', partners)}
          <div>
            ${partners.length ? `<div class="table-wrap"><table class="data-table">
              <thead><tr><th>Partner</th><th>Combined</th><th>Exp</th><th>DB</th></tr></thead>
              <tbody>${partners.map((p) => `
                <tr class="clickable" data-jump-gene="${esc(p.partner)}">
                  <td class="mono" style="font-style:italic;font-weight:600;color:var(--accent);">${esc(p.partner)}</td>
                  <td class="mono" style="font-weight:700;">${p.score.toFixed(3)}</td>
                  <td class="mono" style="color:var(--muted);">${p.experimental.toFixed(2)}</td>
                  <td class="mono" style="color:var(--muted);">${p.database.toFixed(2)}</td>
                </tr>
              `).join('')}</tbody>
            </table></div>` : '<div class="empty-state">No STRING partners found.</div>'}
          </div>
        </div>
      </div>
    </section>

    <div class="grid-2">
      <section class="panel">
        <div class="panel-head">
          <div class="panel-title-wrap">
            <h2 class="panel-title">Gene Ontology Comparison</h2>
            <span class="panel-sub">Biological process, molecular function &amp; localization</span>
          </div>
        </div>
        <div class="panel-body">
          ${['BP', 'MF', 'CC'].map((cat) => {
            const label = cat === 'BP' ? 'Biological Process' : cat === 'MF' ? 'Molecular Function' : 'Cellular Component';
            const terms = model?.go?.[cat]?.length ? model.go[cat] : (h.go?.[cat] || []);
            const srcTag = model?.go?.[cat]?.length ? db.label : 'Human fallback';
            return `<div style="margin-bottom:14px;">
              <div style="font-size:12.5px;font-weight:700;text-transform:uppercase;letter-spacing:0.04em;color:var(--muted);margin-bottom:6px;">${label} <span style="font-weight:500;">(${srcTag})</span></div>
              <div class="chip-list">${terms.length ? terms.slice(0, 10).map((t) => `<span class="go-chip" title="${esc(t.id)}">${esc(t.term)}</span>`).join('') : '<span style="font-size:13px;color:var(--subtle);">None annotated</span>'}</div>
            </div>`;
          }).join('')}
        </div>
      </section>

      <section class="panel">
        <div class="panel-head">
          <div class="panel-title-wrap">
            <h2 class="panel-title">Recent ${db.label} Literature (PubMed)</h2>
            <span class="panel-sub">${fmtNum(totalLit)} publications mentioning this gene &amp; ${db.label.toLowerCase()}</span>
          </div>
        </div>
        <div class="panel-body">
          ${lit.length ? lit.slice(0, 8).map((p) => `
            <article class="lit-item">
              <a class="lit-title" href="https://pubmed.ncbi.nlm.nih.gov/${encodeURIComponent(p.pmid)}/" target="_blank" rel="noopener">${esc(p.title)}</a>
              <div class="lit-meta">
                <span>${esc(p.authors.join(', '))}${p.authorCount > 4 ? ' et al.' : ''}</span>
                <span><strong>${esc(p.journal)}</strong></span>
                <span>${esc(p.pubDate)}</span>
                <span class="mono">PMID:${esc(p.pmid)}</span>
              </div>
            </article>
          `).join('') : `<div class="empty-state">No recent ${db.label.toLowerCase()} PubMed papers found.</div>`}
        </div>
      </section>
    </div>
  `;
}

// ─── New Clinical, Expression & Structural Panels ───
function renderIMPCPanel(compact = false) {
  const m = state.data.selectedMouse;
  const impc = m?.impc;
  const mgiAlleleCount = m?.alleles?.total ?? 0;
  const mgiRedirect = mgiAlleleCount > 0
    ? `<div style="margin-top:8px;padding:7px 10px;border-radius:6px;background:var(--surface-2);border:1px solid var(--border);font-size:13px;">
         <strong>Where the mouse evidence actually lives:</strong> MGI curates <strong>${fmtNum(mgiAlleleCount)}</strong> published allele${mgiAlleleCount === 1 ? '' : 's'} for <em>${esc(m?.symbol || 'this gene')}</em>.
         <button type="button" class="btn btn-sm" style="margin-left:8px;padding:2px 8px;font-size:12px;" data-jump-tab="mouse">Open Mouse / MGI Alleles →</button>
       </div>`
    : '';

  if (!impc) {
    return compact ? '' : `<section class="panel"><div class="panel-head"><div class="panel-title-wrap"><h2 class="panel-title">IMPC Standardized Knockout Phenotyping <span class="pill pill-neutral" style="margin-left:6px;font-size:11.5px;">Not in IMPC pipeline</span></h2><span class="panel-sub">mousephenotype.org — International Mouse Phenotyping Consortium</span></div></div><div class="panel-body"><div class="empty-state"><strong>Not tested in IMPC yet</strong> — no knockout phenotyping line is currently recorded for <em>${esc(m?.symbol || 'this gene')}</em>. Absence of an IMPC record does <strong>not</strong> mean absence of mouse phenotype.</div>${mgiRedirect}</div></section>`;
  }

  const pState = impc.pipelineState || (impc.totalCalls > 0 ? 'has_phenotypes' : 'not_in_pipeline');
  const phenos = impc.phenotypes || [];
  const stateBadge =
    pState === 'has_phenotypes' ? `<span class="pill pill-good" style="margin-left:6px;font-size:11.5px;">Tested · ${fmtNum(impc.totalCalls)} significant</span>`
    : pState === 'tested_no_phenotype' ? `<span class="pill pill-info" style="margin-left:6px;font-size:11.5px;">Tested · No significant phenotype</span>`
    : pState === 'in_production' ? `<span class="pill pill-warn" style="margin-left:6px;font-size:11.5px;">In production · Not yet tested</span>`
    : pState === 'planned' ? `<span class="pill pill-neutral" style="margin-left:6px;font-size:11.5px;">Planned · Not yet tested</span>`
    : pState === 'withdrawn' ? `<span class="pill pill-bad" style="margin-left:6px;font-size:11.5px;">Line withdrawn · Not tested</span>`
    : `<span class="pill pill-neutral" style="margin-left:6px;font-size:11.5px;">Not tested in IMPC</span>`;
  const headingLabel = pState === 'has_phenotypes'
    ? `IMPC Knockout Mouse Phenotyping (${fmtNum(impc.totalCalls)} significant calls)`
    : `IMPC Knockout Mouse Phenotyping`;

  return `
    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">${headingLabel}${stateBadge}</h2>
          <span class="panel-sub"><em>${esc(m.symbol)}</em> · ${esc(impc.phenotypeStatus)}${impc.mouseProductionStatus ? ` · Prod: ${esc(impc.mouseProductionStatus)}` : ''}${impc.alleleNames?.length ? ` · ${impc.alleleNames.length} IMPC alleles` : ''}</span>
        </div>
        ${impc.mgiId ? `<a class="btn btn-sm" href="https://www.mousephenotype.org/data/genes/${encodeURIComponent(impc.mgiId)}" target="_blank" rel="noopener">IMPC ↗</a>` : ''}
      </div>
      <div class="panel-body">
        ${impc.lethalityFlag ? `<div class="impc-alert">⚠ Viability / Lethality Finding: ${esc(impc.lethalityFlag)}</div>` : ''}
        ${impc.significantSystems?.length ? `<div style="margin-bottom:10px;"><span style="font-size:12px;font-weight:600;color:var(--muted);text-transform:uppercase;letter-spacing:0.04em;margin-right:6px;">Significant Systems:</span>${impc.significantSystems.map((s) => `<span class="pill pill-info" style="margin-right:4px;">${esc(s)}</span>`).join('')}</div>` : ''}
        ${phenos.length ? `<div class="table-wrap"><table class="data-table">
          <thead><tr><th>Significant MP Phenotype</th><th>Zygosity</th><th>Allele</th><th>Life Stage</th></tr></thead>
          <tbody>${phenos.slice(0, compact ? 6 : 25).map((p) => {
            const ptHit = textMatchesPatient(p.mpTerm, parsePatientTerms(state.patientPhenoRaw));
            return `<tr class="${ptHit ? 'pt-match-row' : ''}">
              <td style="font-weight:500;">${esc(p.mpTerm)} <span class="mono" style="font-size:11.5px;color:var(--muted);">${esc(p.mpId)}</span>${ptHit ? ' <span class="pill pill-good" style="margin-left:4px;">Match</span>' : ''}</td>
              <td><span class="pill ${/lethal/i.test(p.mpTerm) ? 'pill-bad' : 'pill-neutral'}">${esc(p.zygosity || '—')}</span></td>
              <td class="mono" style="font-size:12.5px;">${esc(p.allele).replace(/&lt;([^&]+)&gt;/g, '<sup>$1</sup>')}</td>
              <td style="font-size:12.5px;color:var(--muted);">${esc(p.lifeStage || '—')}</td>
            </tr>`;
          }).join('')}</tbody>
        </table></div>` : (
          pState === 'tested_no_phenotype'
            ? `<div style="font-size:12.5px;color:var(--ink-2);"><strong>Tested with no significant phenotype calls</strong> across ${impc.notSignificantSystems?.length || 'standard'} IMPC organ-system pipeline screens. ${impc.notSignificantSystems?.length ? `<div style="margin-top:6px;display:flex;gap:4px;flex-wrap:wrap;">${impc.notSignificantSystems.slice(0, 12).map((s) => `<span class="pill pill-neutral" style="font-size:11.5px;">${esc(s)}</span>`).join('')}</div>` : ''}</div>${mgiRedirect}`
            : `<div style="font-size:12.5px;color:var(--ink-2);"><strong>Not yet phenotyped in IMPC</strong> (${esc(impc.phenotypeStatus || pState)}). Do <em>not</em> interpret absence of IMPC hits as absence of phenotype.</div>${mgiRedirect}`
        )}
      </div>
    </section>
  `;
}

function renderAlphaFoldPanel(allow3D = false) {
  const h = state.data.human;
  const z = state.data.selectedZebrafish;
  const m = state.data.selectedMouse;
  const entries = [
    { label: 'Human', sym: h?.symbol, af: h?.alphaFold },
    { label: 'Zebrafish', sym: z?.symbol, af: z?.alphaFold },
    { label: 'Mouse', sym: m?.symbol, af: m?.alphaFold },
  ];
  if (!entries.some((e) => e.af)) return '';

  const humanAf = h?.alphaFold;
  const selPos = state.parsedVariant?.pos || null;
  const viewerHTML = allow3D && humanAf?.uniprotAcc ? `
    <div class="af3d-shell">
      <div class="af3d-toolbar">
        <div style="display:flex;align-items:center;gap:8px;flex-wrap:wrap;">
          <strong>Interactive 3D Structure</strong>
          <span class="mono" style="font-size:12px;color:var(--muted);">${esc(humanAf.modelEntityId || humanAf.uniprotAcc)}</span>
          ${selPos ? `<span class="pill pill-accent">Highlight: pos ${selPos}</span>` : ''}
        </div>
        <div style="display:flex;gap:6px;flex-wrap:wrap;align-items:center;">
          ${state.af3dOpen ? `
            <button type="button" class="chip-btn ${state.af3dColorMode === 'plddt' ? 'active' : ''}" data-af3d-color="plddt">pLDDT</button>
            <button type="button" class="chip-btn ${state.af3dColorMode === 'domain' ? 'active' : ''}" data-af3d-color="domain">Domains</button>
            <button type="button" class="chip-btn ${state.af3dSuperpose ? 'active' : ''}" data-af3d-superpose="1" title="Superpose Mouse and Zebrafish AlphaFold structures onto Human via Horn quaternion Cα alignment">3-Species Overlay</button>
            ${state.af3dSuperpose ? `<button type="button" class="chip-btn ${state.af3dDivergenceColor ? 'active' : ''}" data-af3d-divergence="1" title="Color Human residues by local Cα backbone distance (Å) to superposed Zebrafish/Mouse orthologs">Divergence (Å)</button>` : ''}
            <button type="button" class="chip-btn ${state.af3dShowOverlay ? 'active' : ''}" data-af3d-overlay="1">Hotspots &amp; Sites</button>
            <button type="button" class="chip-btn ${state.af3dSpin ? 'active' : ''}" data-af3d-spin="1">Spin</button>
            ${selPos ? `<button type="button" class="btn btn-sm" data-af3d-zoom="1">Zoom Variant</button>` : ''}
            <button type="button" class="btn btn-sm" data-af3d-toggle="0">Hide 3D</button>
          ` : `<button type="button" class="btn" data-af3d-toggle="1" style="padding:8px 16px;font-size:13px;font-weight:700;background:#4f46e5;color:#ffffff;border-color:#4338ca;box-shadow:0 2px 6px rgba(79,70,229,0.32);">Load Interactive 3D Viewer</button>`}
        </div>
      </div>
      ${state.af3dOpen ? `
        <div id="af3d-rmsd-slot" style="padding:${state.af3dSuperpose ? '6px 12px' : '0'};font-size:12px;color:var(--ink-2);display:${state.af3dSuperpose ? 'flex' : 'none'};gap:10px;flex-wrap:wrap;align-items:center;border-bottom:1px solid var(--border);background:var(--surface-2);">
          <span><strong style="color:#4f46e5;">● Human</strong> (${esc(h?.symbol || '')})</span>
          ${state.af3dRmsd?.zf ? `<span><strong style="color:#059669;">● Zebrafish</strong> (${esc(z?.symbol || '')}) · RMSD <strong>${state.af3dRmsd.zf.rmsd} Å</strong> (${state.af3dRmsd.zf.alignedPairs} Cα)</span>` : ''}
          ${state.af3dRmsd?.mm ? `<span><strong style="color:#d97706;">● Mouse</strong> (${esc(m?.symbol || '')}) · RMSD <strong>${state.af3dRmsd.mm.rmsd} Å</strong> (${state.af3dRmsd.mm.alignedPairs} Cα)</span>` : ''}
        </div>
        <div id="af3d-viewport" class="af3d-viewport">
          <div id="af3d-status" class="af3d-overlay">Loading AlphaFold 3D coordinates…</div>
        </div>
        <div id="prox-slot">${renderProximityStrip()}</div>
      ` : ''}
    </div>
  ` : '';

  return `
    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">AlphaFold 3D Structural Confidence (pLDDT)</h2>
          <span class="panel-sub">High pLDDT (&gt;70) indicates folded domains where missense variants are more likely disruptive</span>
        </div>
        ${!allow3D && humanAf ? `<button type="button" class="btn" data-open-af3d="1" style="padding:8px 16px;font-size:13px;font-weight:700;background:#4f46e5;color:#ffffff;border-color:#4338ca;box-shadow:0 2px 6px rgba(79,70,229,0.32);">Open 3D Viewer →</button>` : ''}
      </div>
      <div class="panel-body">
        <div class="af-grid">
          ${entries.map((e) => {
            if (!e.af) return `<div class="af-card"><div class="af-head"><strong>${e.label}</strong><span class="mono">—</span></div><div style="font-size:13px;color:var(--muted);">No AlphaFold model returned.</div></div>`;
            const a = e.af;
            const vh = Math.round((a.veryHigh || 0) * 100);
            const c = Math.round((a.confident || 0) * 100);
            const l = Math.round((a.low || 0) * 100);
            const vl = Math.round((a.veryLow || 0) * 100);
            return `<div class="af-card">
              <div class="af-head">
                <div><strong>${e.label}</strong> <span class="mono" style="font-style:italic;color:var(--accent);font-size:13px;">${esc(e.sym || '')}</span></div>
                <span class="af-score">${a.globalPlddt != null ? a.globalPlddt.toFixed(1) : '—'}</span>
              </div>
              <div class="plddt-bar" title="Very high >90: ${vh}% | Confident 70-90: ${c}% | Low 50-70: ${l}% | Very low <50: ${vl}%">
                <span class="plddt-vh" style="width:${vh}%;"></span>
                <span class="plddt-c" style="width:${c}%;"></span>
                <span class="plddt-l" style="width:${l}%;"></span>
                <span class="plddt-vl" style="width:${vl}%;"></span>
              </div>
              <div style="display:flex;justify-content:space-between;align-items:center;font-size:12px;color:var(--muted);margin-top:6px;">
                <span class="mono">${vh + c}% folded (≥70)</span>
                <a href="${esc(a.entryUrl)}" target="_blank" rel="noopener">AlphaFold DB ↗</a>
              </div>
            </div>`;
          }).join('')}
        </div>
        <div class="domain-legend" style="margin-top:10px;">
          <span><span class="legend-dot" style="background:#0053d6;"></span>Very high (&gt;90)</span>
          <span><span class="legend-dot" style="background:#65cbf3;"></span>Confident (70–90)</span>
          <span><span class="legend-dot" style="background:#ffdb13;"></span>Low (50–70)</span>
          <span><span class="legend-dot" style="background:#ff7d45;"></span>Very low / disordered (&lt;50)</span>
        </div>
        ${viewerHTML}
      </div>
    </section>
  `;
}

function renderProximityStrip() {
  const px = state.pdbProx;
  if (!px) return '';
  const parts = [];
  if (px.nearestSite) {
    parts.push(`<span class="pill ${px.nearestSite.dist <= 6 ? 'pill-bad' : px.nearestSite.dist <= 10 ? 'pill-warn' : 'pill-neutral'}">Nearest site: ${esc(px.nearestSite.label)} (${px.nearestSite.dist} Å)</span>`);
  }
  if (px.nearestPath) {
    parts.push(`<span class="pill ${px.nearestPath.dist <= 8 ? 'pill-bad' : 'pill-info'}">Nearest ClinVar P/LP: ${esc(px.nearestPath.label)} (${px.nearestPath.dist} Å)</span>`);
  }
  if (px.pathsWithin8A > 0) {
    parts.push(`<span class="mono" style="color:var(--crimson);font-weight:700;">${px.pathsWithin8A} P/LP within 8 Å (PM1 support)</span>`);
  }
  if (!parts.length) return '';
  return `<div class="prox-strip"><strong>3D Proximity:</strong>${parts.join('')}<span style="margin-left:auto;color:var(--muted);">Red = ClinVar P/LP · Orange = Active/Binding site · Magenta = Queried</span></div>`;
}

async function mountAlphaFold3D() {
  if (!state.af3dOpen) return;
  const el = document.getElementById('af3d-viewport');
  const statusEl = document.getElementById('af3d-status');
  const humanAf = state.data?.human?.alphaFold;
  if (!el || !humanAf?.uniprotAcc) return;

  if (!window.$3Dmol) {
    if (statusEl) statusEl.textContent = '3Dmol.js viewer library failed to load (network blocked). Use AlphaFold DB link above.';
    return;
  }

  try {
    let pdb = af3dCachedAcc === humanAf.uniprotAcc ? af3dCachedPdb : '';
    if (!pdb) {
      let res = await fetch(`/api/alphafold-pdb?acc=${encodeURIComponent(humanAf.uniprotAcc)}`).catch(() => null);
      if ((!res || !res.ok) && humanAf.pdbUrl) {
        res = await fetch(humanAf.pdbUrl).catch(() => null);
      }
      if (!res || !res.ok) throw new Error('Unable to load AlphaFold PDB coordinates');
      pdb = await res.text();
      af3dCachedAcc = humanAf.uniprotAcc;
      af3dCachedPdb = pdb;
    }

    if (statusEl) statusEl.remove();
    const isDark = document.documentElement.getAttribute('data-theme') === 'dark';
    const viewer = window.$3Dmol.createViewer(el, { backgroundColor: isDark ? '#0f172a' : '#f8fafc' });
    af3dViewerInstance = viewer;
    viewer.addModel(pdb, 'pdb');

    if (state.af3dSuperpose) {
      viewer.setStyle({ model: 0 }, { cartoon: { color: '#4f46e5', opacity: 0.92 } });
      const z = state.data?.selectedZebrafish;
      const m = state.data?.selectedMouse;
      const rmsdInfo = {};
      const fetchOrthPdb = async (af) => {
        if (!af?.uniprotAcc) return null;
        let r = await fetch(`/api/alphafold-pdb?acc=${encodeURIComponent(af.uniprotAcc)}`).catch(() => null);
        if ((!r || !r.ok) && af.pdbUrl) r = await fetch(af.pdbUrl).catch(() => null);
        return (r && r.ok) ? await r.text() : null;
      };
      const [zPdb, mPdb] = await Promise.all([fetchOrthPdb(z?.alphaFold), fetchOrthPdb(m?.alphaFold)]);
      let supZ = null;
      let supM = null;
      if (zPdb && z?.alignment?.alignHuman && z?.alignment?.alignTarget) {
        supZ = superposePdbOntoHuman(pdb, zPdb, z.alignment.alignHuman, z.alignment.alignTarget);
        if (supZ) {
          const mz = viewer.addModel(supZ.rotatedPdb, 'pdb');
          viewer.setStyle({ model: mz }, { cartoon: { color: '#059669', opacity: state.af3dDivergenceColor ? 0.25 : 0.78 } });
          rmsdInfo.zf = { rmsd: supZ.rmsd, alignedPairs: supZ.alignedPairs };
        }
      }
      if (mPdb && m?.alignment?.alignHuman && m?.alignment?.alignTarget) {
        supM = superposePdbOntoHuman(pdb, mPdb, m.alignment.alignHuman, m.alignment.alignTarget);
        if (supM) {
          const mm = viewer.addModel(supM.rotatedPdb, 'pdb');
          viewer.setStyle({ model: mm }, { cartoon: { color: '#d97706', opacity: state.af3dDivergenceColor ? 0.22 : 0.74 } });
          rmsdInfo.mm = { rmsd: supM.rmsd, alignedPairs: supM.alignedPairs };
        }
      }
      if (state.af3dDivergenceColor && (supZ || supM)) {
        const divMap = computePerResidueDivergence(
          pdb,
          z?.alignment?.alignHuman || m?.alignment?.alignHuman || '',
          supZ?.rotatedPdb || null,
          z?.alignment?.alignTarget || '',
          supM?.rotatedPdb || null,
          m?.alignment?.alignTarget || ''
        );
        viewer.setStyle({ model: 0 }, {
          cartoon: {
            colorfunc: (atom) => {
              const d = divMap[atom.resi];
              if (d == null) return '#94a3b8';
              if (d <= 1.0) return '#0284c7';   // conserved pocket (<1 Å)
              if (d <= 2.5) return '#10b981';   // closely aligned (1–2.5 Å)
              if (d <= 4.5) return '#f59e0b';   // moderate shift (2.5–4.5 Å)
              return '#dc2626';                  // divergent loop (>4.5 Å)
            },
            opacity: 0.96,
          },
        });
      }
      state.af3dRmsd = rmsdInfo;
      const rmsdSlot = document.getElementById('af3d-rmsd-slot');
      if (rmsdSlot) {
        rmsdSlot.innerHTML = state.af3dDivergenceColor
          ? `<span><strong>3D Divergence (Human Cα→ZF/MM):</strong></span> <span style="color:#0284c7;font-weight:700;">● ≤1.0 Å</span> <span style="color:#10b981;font-weight:700;">● 1–2.5 Å</span> <span style="color:#f59e0b;font-weight:700;">● 2.5–4.5 Å</span> <span style="color:#dc2626;font-weight:700;">● &gt;4.5 Å</span> <span style="color:var(--muted);">● gap</span>`
          : `
            <span><strong style="color:#4f46e5;">● Human</strong> (${esc(state.data?.human?.symbol || '')})</span>
            ${rmsdInfo.zf ? `<span><strong style="color:#059669;">● Zebrafish</strong> (${esc(z?.symbol || '')}) · RMSD <strong>${rmsdInfo.zf.rmsd} Å</strong> (${rmsdInfo.zf.alignedPairs} Cα)</span>` : '<span style="color:var(--muted);">ZF AlphaFold unavailable</span>'}
            ${rmsdInfo.mm ? `<span><strong style="color:#d97706;">● Mouse</strong> (${esc(m?.symbol || '')}) · RMSD <strong>${rmsdInfo.mm.rmsd} Å</strong> (${rmsdInfo.mm.alignedPairs} Cα)</span>` : '<span style="color:var(--muted);">MM AlphaFold unavailable</span>'}
          `;
      }
    } else if (state.af3dColorMode === 'domain') {
      const palette = ['#0b6b78', '#175cd3', '#059669', '#d97706', '#7c3aed', '#0891b2', '#be123c'];
      viewer.setStyle({}, { cartoon: { color: '#94a3b8', opacity: 0.72 } });
      const pfam = state.data?.human?.pfamDomains || [];
      pfam.forEach((d, idx) => {
        viewer.setStyle({ resi: `${d.start}-${d.end}` }, { cartoon: { color: palette[idx % palette.length] } });
      });
    } else {
      viewer.setStyle({}, {
        cartoon: {
          colorfunc: (atom) => {
            const b = atom.b || 0;
            if (b >= 90) return '#0053d6';
            if (b >= 70) return '#65cbf3';
            if (b >= 50) return '#ffdb13';
            return '#ff7d45';
          },
        },
      });
    }

    const pos = state.parsedVariant?.pos;
    if (pos) {
      const prox = computePdbProximity(pdb, pos, state.data?.human?.clinvar?.items || [], state.data?.human?.uniprot?.features || []);
      state.pdbProx = prox;
      const proxSlot = document.getElementById('prox-slot');
      if (proxSlot) proxSlot.innerHTML = renderProximityStrip();
      const acmgSlot = document.getElementById('acmg-slot');
      if (acmgSlot) acmgSlot.innerHTML = renderACMGInner();

      if (state.af3dShowOverlay && prox) {
        if (prox.pathPositions?.length) {
          viewer.addStyle({ resi: prox.pathPositions }, { sphere: { color: '#dc2626', radius: 0.65, opacity: 0.85 } });
        }
        if (prox.sitePositions?.length) {
          viewer.addStyle({ resi: prox.sitePositions }, { stick: { color: '#ea580c', radius: 0.28 }, sphere: { color: '#f97316', radius: 0.62, opacity: 0.82 } });
        }
      }

      viewer.addStyle({ resi: pos }, { stick: { colorscheme: 'magentaCarbon', radius: 0.38 }, sphere: { color: '#db2777', radius: 0.82, opacity: 0.92 } });
      viewer.addLabel(`${state.parsedVariant.label || `pos ${pos}`}`, {
        fontSize: 12,
        fontColor: '#ffffff',
        backgroundColor: '#be185d',
        backgroundOpacity: 0.92,
        borderRadius: 4,
      }, { resi: pos });
      viewer.zoomTo({ resi: pos }, 400);
      viewer.zoom(0.55, 400);
    } else {
      viewer.zoomTo();
    }
    viewer.spin(state.af3dSpin);
    viewer.render();
  } catch (err) {
    if (statusEl) statusEl.textContent = `Could not display 3D model: ${err.message}. Use the AlphaFold DB link above.`;
  }
}

// ─── #1 Ohnolog Sub-functionalization Diff (gene-a vs gene-b) ───
function renderOhnologDiffPanel() {
  const diff = state.data?.ohnologDiff;
  if (!diff) return '';
  const vTone = diff.verdict === 'redundant' ? 'pill-bad' : diff.verdict === 'dominant' ? 'pill-good' : 'pill-accent';
  return `
    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">Ohnolog Sub-functionalization Diff: <em>${esc(diff.geneA.symbol)}</em> vs. <em>${esc(diff.geneB.symbol)}</em></h2>
          <span class="panel-sub">Head-to-head single-cell expression comparison from Daniocell 2023 (489,686 cells · 3–120 hpf)</span>
        </div>
        <span class="pill ${vTone}">${esc(diff.verdict)} · ${diff.overlapPct}% top-cell overlap</span>
      </div>
      <div class="panel-body">
        <div style="margin-bottom:12px;padding:9px 12px;border-radius:var(--r-sm);background:var(--surface-2);border:1px solid var(--border);font-size:12.5px;color:var(--ink-2);">
          ${esc(diff.verdictText)}
        </div>
        <div class="grid-2" style="margin-top:0;">
          <div>
            <div class="field-label" style="margin-bottom:4px;">Developmental Timecourse (3–120 hpf)</div>
            ${renderOhnologDualTimecourseSVG(diff)}
          </div>
          <div class="table-wrap" style="border:1px solid var(--border);border-radius:var(--r-md);">
            <table class="data-table">
              <thead><tr><th>Top Cell Type</th><th style="color:#0b6b78;"><em>${esc(diff.geneA.symbol)}</em></th><th style="color:#b45309;"><em>${esc(diff.geneB.symbol)}</em></th><th>Bias</th></tr></thead>
              <tbody>${diff.cellTypes.slice(0, 8).map((c) => `
                <tr>
                  <td><div style="font-weight:600;font-size:13px;">${esc(c.name)}</div><div style="font-size:11.5px;color:var(--muted);">${esc(c.tissue)}</div></td>
                  <td class="mono" style="font-size:12.5px;">${c.aPct.toFixed(1)}%</td>
                  <td class="mono" style="font-size:12.5px;">${c.bPct.toFixed(1)}%</td>
                  <td class="mono" style="font-size:12px;white-space:nowrap;">${Math.abs(c.diff) < 5 ? '<span style="color:var(--muted);">Shared</span>' : c.diff > 0 ? `<span style="color:#0b6b78;font-weight:700;">${esc(diff.geneA.symbol)} +${c.diff}%</span>` : `<span style="color:#b45309;font-weight:700;">${esc(diff.geneB.symbol)} +${Math.abs(c.diff).toFixed(1)}%</span>`}</td>
                </tr>
              `).join('')}</tbody>
            </table>
          </div>
        </div>
      </div>
    </section>
  `;
}

// ─── #5 ACMG/AMP Functional Evidence Organizer ───
function renderACMGInner() {
  const criteria = computeACMGEvidence(state.data, state.parsedVariant, state.variantScores, state.pdbProx);
  return `<div class="acmg-grid">
    ${criteria.map((c) => `
      <div class="acmg-card ${esc(c.status)}">
        <div style="display:flex;justify-content:space-between;align-items:center;">
          <span class="acmg-code">${esc(c.code)}</span>
          <span class="pill ${c.status === 'supporting' ? 'pill-good' : c.status === 'partial' ? 'pill-warn' : c.status === 'against' ? 'pill-bad' : 'pill-neutral'}" style="font-size:11px;">${c.status === 'supporting' ? 'Supporting' : c.status === 'partial' ? 'Review' : c.status === 'against' ? 'Against' : 'Pending'}</span>
        </div>
        <div class="acmg-title">${esc(c.title)}</div>
        <div class="acmg-note">${esc(c.note)}</div>
      </div>
    `).join('')}
  </div>`;
}

function renderACMGPanel() {
  return `
    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">ACMG/AMP Evidence Organizer</h2>
          <span class="panel-sub">Research decision-support summary only — never a standalone clinical classification</span>
        </div>
      </div>
      <div class="panel-body" id="acmg-slot">${renderACMGInner()}</div>
    </section>
  `;
}

// ─── #8 Expression-to-Tissue Crosswalk (GTEx ↔ Daniocell ↔ Mouse Bgee) ───
function renderTissueCrosswalkPanel() {
  const h = state.data.human || {};
  const z = state.data.selectedZebrafish;
  const m = state.data.selectedMouse;
  const rows = computeTissueCrosswalk(h.gtex, z?.daniocell, z?.expression?.calls || [], m?.expression?.calls || []);
  if (!rows.length) return '';
  return `
    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">Expression-to-Tissue Crosswalk (Human ↔ Zebrafish ↔ Mouse)</h2>
          <span class="panel-sub">Aligns GTEx v8 adult human tissues with Daniocell single-cell types and Bgee RNA-Seq</span>
        </div>
      </div>
      <div class="table-wrap">
        <table class="data-table">
          <thead><tr><th>Organ System</th><th>Human GTEx (median TPM)</th><th>Zebrafish Daniocell (% cells)</th><th>Zebrafish Bgee</th><th>Mouse Bgee</th></tr></thead>
          <tbody>${rows.map((r) => `
            <tr>
              <td style="font-weight:600;white-space:nowrap;">${esc(r.label)}</td>
              <td style="font-size:13px;">${r.gtex ? `<strong>${r.gtex.tpm.toFixed(1)}</strong> <span style="color:var(--muted);">(${esc(r.gtex.tissue)})</span>` : '—'}</td>
              <td style="font-size:13px;">${r.dc ? `<strong>${r.dc.pct.toFixed(1)}%</strong> <span style="color:var(--muted);">(${esc(r.dc.name)})</span>` : '—'}</td>
              <td class="mono" style="font-size:12.5px;">${r.zf ? `${r.zf.score.toFixed(0)} <span style="color:var(--muted);font-family:var(--font-sans);">(${esc(r.zf.stage)})</span>` : '—'}</td>
              <td class="mono" style="font-size:12.5px;">${r.mm ? `${r.mm.score.toFixed(0)} <span style="color:var(--muted);font-family:var(--font-sans);">(${esc(r.mm.stage)})</span>` : '—'}</td>
            </tr>
          `).join('')}</tbody>
        </table>
      </div>
    </section>
  `;
}

// ─── #9 Complex / Pathway Partner Fallback Models ───
function renderPartnerModelsInner() {
  const m = getModel();
  const db = modDbInfo(m);
  if (state.partnerModelsLoading) {
    return `<div style="font-size:13px;color:var(--muted);">Checking existing ${db.db} mutants &amp; phenotypes across top STRING binding partners…</div>`;
  }
  const rows = state.partnerModels || [];
  if (!rows.length) return `<div class="empty-state">No STRING partner mutant summaries returned for ${db.label}.</div>`;
  return `
    <div class="table-wrap">
      <table class="data-table">
        <thead><tr><th>Partner (${db.label})</th><th>${db.db} ID</th><th>Curated Alleles</th><th>Phenotypes</th><th></th></tr></thead>
        <tbody>${rows.map((p) => `
          <tr class="clickable" data-jump-gene="${esc(p.symbol)}">
            <td class="mono" style="font-style:italic;font-weight:700;color:var(--accent);">${esc(p.symbol)}</td>
            <td class="mono" style="font-size:12.5px;color:var(--muted);">${esc(p.modId || '—')}</td>
            <td class="mono" style="font-weight:600;">${fmtNum(p.alleles)}</td>
            <td class="mono" style="font-weight:600;color:${p.phenotypes > 0 ? 'var(--emerald)' : 'var(--muted)'};">${fmtNum(p.phenotypes)}</td>
            <td><button type="button" class="btn btn-sm" data-jump-gene="${esc(p.symbol)}">Explore →</button></td>
          </tr>
        `).join('')}</tbody>
      </table>
    </div>
  `;
}

function renderPartnerModelsPanel() {
  const m = getModel();
  if (!m?.interactions?.length) return '';
  const db = modDbInfo(m);
  return `
    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">Complex / Pathway Partner Fallback Models (${db.label})</h2>
          <span class="panel-sub">Useful when your target gene lacks knockouts — check existing ${db.db} alleles &amp; phenotypes in top STRING interactors</span>
        </div>
      </div>
      <div class="panel-body" id="partner-models-slot">${renderPartnerModelsInner()}</div>
    </section>
  `;
}

// ─── #10 Mechanism-Aware Assay & Timeline Planner ───
function renderAssayPlannerPanel() {
  const h = state.data.human || {};
  const z = state.data.selectedZebrafish;
  const m = state.data.selectedMouse;
  const conc = computePhenotypeConcordance(h.hpo?.items || [], z?.phenotypes?.items || [], m?.phenotypes?.items || [], m?.impc?.phenotypes || []);
  const plan = computeAssayPlan(state.data, state.parsedVariant, conc);
  return `
    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">Mechanism-Aware Assay &amp; Timeline Planner</h2>
          <span class="panel-sub">Actionable wet-lab plan combining inheritance/mechanism, Daniocell peak stage (${esc(plan.peakStage)}), and human organ systems</span>
        </div>
        <span class="pill pill-accent">${esc(plan.mechanism)}</span>
      </div>
      <div class="panel-body">
        <div class="planner-grid">
          <div class="planner-card">
            <div style="display:flex;justify-content:space-between;align-items:center;">
              <strong style="color:#0b6b78;">Zebrafish Strategy (<em>${esc(z?.symbol || '—')}</em>)</strong>
              <span class="pill pill-accent">${esc(plan.fishTimeline)}</span>
            </div>
            <ul>${plan.fishSteps.map((s) => `<li>${esc(s)}</li>`).join('')}</ul>
            <div style="margin-top:8px;font-size:12.5px;"><strong>Suggested Readouts:</strong> ${esc(plan.readouts.join(' · '))}</div>
          </div>
          <div class="planner-card">
            <div style="display:flex;justify-content:space-between;align-items:center;">
              <strong style="color:#b45309;">Mouse Strategy (<em>${esc(m?.symbol || '—')}</em>)</strong>
              <span class="pill pill-warn">${esc(plan.mouseTimeline)}</span>
            </div>
            <ul>${plan.mouseSteps.map((s) => `<li>${esc(s)}</li>`).join('')}</ul>
          </div>
        </div>
      </div>
    </section>
  `;
}

function renderPhenotypeConcordancePanel() {
  const h = state.data.human || {};
  const z = state.data.selectedZebrafish;
  const m = state.data.selectedMouse;
  const conc = computePhenotypeConcordance(
    h.hpo?.items || [],
    z?.phenotypes?.items || [],
    m?.phenotypes?.items || [],
    m?.impc?.phenotypes || []
  );
  if (!conc.rows.length) return '';

  const cellHtml = (obj, cls) => {
    if (!obj.count) return `<td class="concord-cell"><span class="concord-pill miss">—</span></td>`;
    return `<td class="concord-cell" title="${esc(obj.samples.join(' · '))}"><span class="concord-pill ${cls}">● ${obj.count}</span></td>`;
  };

  const ptTerms = parsePatientTerms(state.patientPhenoRaw);
  const sim = state.data.phenotypeSimilarity;
  const renderSimCard = (label, s, cls) => {
    if (!s) return `<div class="semsim-card"><div style="display:flex;justify-content:space-between;align-items:center;"><strong style="font-size:13px;">${label}</strong><span class="pill pill-neutral">No uPheno terms</span></div><div style="font-size:12px;color:var(--muted);margin-top:4px;">No Monarch ontology terms available for semantic comparison.</div></div>`;
    return `<div class="semsim-card">
      <div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:5px;">
        <strong style="font-size:13px;">${label} <span style="font-weight:400;color:var(--muted);">(${s.modelTermCount} terms)</span></strong>
        <span class="pill ${cls}">Avg IC ${s.averageScore != null ? s.averageScore.toFixed(1) : '—'} · Best ${s.bestScore != null ? s.bestScore.toFixed(1) : '—'}</span>
      </div>
      ${(s.topMatches || []).slice(0, 3).map((mt) => `
        <div class="semsim-match">
          <span style="min-width:0;overflow:hidden;text-overflow:ellipsis;white-space:nowrap;" title="${esc(`${mt.humanLabel} ↔ ${mt.modelLabel}${mt.ancestorLabel ? ` (shared: ${mt.ancestorLabel})` : ''}`)}">${esc(mt.humanLabel)} ↔ <em>${esc(mt.modelLabel)}</em></span>
          <span class="mono" style="font-weight:700;color:var(--accent);flex-shrink:0;">${mt.score.toFixed(1)}</span>
        </div>
      `).join('')}
    </div>`;
  };
  const semsimHTML = (sim?.zebrafish || sim?.mouse) ? `
    <div class="semsim-grid">
      ${renderSimCard(`Zebrafish (${esc(z?.symbol || '')}) · uPheno`, sim.zebrafish, 'pill-accent')}
      ${renderSimCard(`Mouse (${esc(m?.symbol || '')}) · uPheno`, sim.mouse, 'pill-warn')}
    </div>
  ` : '';

  return `
    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">Cross-Species Phenotype Concordance &amp; Ontology Similarity</h2>
          <span class="panel-sub">Monarch uPheno semantic similarity (Ancestor IC) + organ-system overlap across Human (HPO), Zebrafish (ZFIN) &amp; Mouse (MGI/IMPC)</span>
        </div>
        ${conc.totalHumanSystems ? `
          <div style="display:flex;gap:6px;flex-wrap:wrap;">
            <span class="pill pill-accent">Zebrafish: ${conc.zfOverlap}/${conc.totalHumanSystems} systems</span>
            <span class="pill pill-warn">Mouse: ${conc.mmOverlap}/${conc.totalHumanSystems} systems</span>
          </div>
        ` : ''}
      </div>
      ${semsimHTML}
      <div class="table-wrap">
        <table class="data-table">
          <thead>
            <tr>
              <th>Organ System</th>
              <th style="text-align:center;">Human (HPO)</th>
              <th style="text-align:center;">Zebrafish (ZFIN)</th>
              <th style="text-align:center;">Mouse (MGI/IMPC)</th>
              <th>Sample Matched Terms</th>
            </tr>
          </thead>
          <tbody>
            ${conc.rows.map((r) => {
              const sample = [...r.human.samples.slice(0, 1), ...r.zebrafish.samples.slice(0, 1), ...r.mouse.samples.slice(0, 1)].filter(Boolean);
              const ptHit = ptTerms.length && (textMatchesPatient(r.label, ptTerms) || sample.some((s) => textMatchesPatient(s, ptTerms)));
              return `<tr class="${ptHit ? 'pt-match-row' : ''}" style="${!ptHit && r.humanRelevant && (r.zebrafish.count || r.mouse.count) ? 'background:var(--surface-2);' : ''}">
                <td style="font-weight:600;white-space:nowrap;">${esc(r.label)}${ptHit ? ' <span class="pill pill-good" style="margin-left:4px;">Patient match</span>' : ''}</td>
                ${cellHtml(r.human, 'hit-h')}
                ${cellHtml(r.zebrafish, 'hit-z')}
                ${cellHtml(r.mouse, 'hit-m')}
                <td style="font-size:12.5px;color:var(--muted);max-width:340px;">${esc(sample.join(' · ') || '—')}</td>
              </tr>`;
            }).join('')}
          </tbody>
        </table>
      </div>
    </section>
  `;
}

function renderGenCCPanel() {
  const gencc = state.data.human?.gencc;
  if (!gencc?.items?.length) return '';
  const clsTone = (c) => {
    const s = String(c || '').toLowerCase();
    if (s === 'definitive') return 'pill-good';
    if (s === 'strong') return 'pill-accent';
    if (s === 'moderate') return 'pill-info';
    if (s === 'limited' || s === 'supportive') return 'pill-warn';
    if (s.includes('disputed') || s.includes('refuted')) return 'pill-bad';
    return 'pill-neutral';
  };
  return `
    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">GenCC Gene–Disease Validity Assertions (${gencc.total})</h2>
          <span class="panel-sub">Curated consensus across ClinGen, G2P, PanelApp, Invitae, Ambry &amp; LMM (hosted index)</span>
        </div>
        <a class="btn btn-sm" href="https://search.thegencc.org/genes/${encodeURIComponent(gencc.items[0]?.hgnc || '')}" target="_blank" rel="noopener">GenCC ↗</a>
      </div>
      <div class="table-wrap">
        <table class="data-table">
          <thead><tr><th>Classification</th><th>Disease</th><th>Inheritance</th><th>Submitter</th><th>Date</th></tr></thead>
          <tbody>${gencc.items.slice(0, 15).map((it) => `
            <tr>
              <td><span class="pill ${clsTone(it.classification)}">${esc(it.classification)}</span></td>
              <td>
                <div style="font-weight:600;">${esc(it.diseaseTitle)}</div>
                <div class="mono" style="font-size:11.5px;color:var(--muted);">${esc(it.diseaseId)}${it.originalId && it.originalId !== it.diseaseId ? ` · ${esc(it.originalId)}` : ''}</div>
              </td>
              <td style="font-size:13px;">${esc(it.moi || '—')}</td>
              <td style="font-size:13px;">${it.reportUrl ? `<a href="${esc(it.reportUrl)}" target="_blank" rel="noopener">${esc(it.submitter)} ↗</a>` : esc(it.submitter)}</td>
              <td class="mono" style="font-size:12.5px;color:var(--muted);white-space:nowrap;">${esc(it.date || '—')}</td>
            </tr>
          `).join('')}</tbody>
        </table>
      </div>
    </section>
  `;
}

function renderDrugsPanel(compact = false) {
  const drugs = state.data.human?.drugs;
  if (!drugs?.items?.length) {
    return compact ? '' : `<section class="panel"><div class="panel-head"><div class="panel-title-wrap"><h2 class="panel-title">Approved Drugs &amp; Clinical Candidates (OpenTargets)</h2><span class="panel-sub">Therapeutics &amp; tool compounds targeting this human protein</span></div></div><div class="panel-body"><div class="empty-state">No approved drugs or clinical trial candidates listed in OpenTargets for ${esc(state.data.human?.symbol || 'this target')}.</div></div></section>`;
  }
  const h = state.data.human || {};
  const z = state.data.selectedZebrafish || {};
  const m = state.data.selectedMouse || {};
  const conc = computePhenotypeConcordance(
    h.hpo?.items || [],
    z.phenotypes?.items || [],
    m.phenotypes?.items || [],
    m.impc?.phenotypes || []
  );
  const stageTone = (k) => (k === 'APPROVAL' ? 'pill-good' : /PHASE_3|PHASE_2/.test(k) ? 'pill-info' : 'pill-neutral');
  const assayTone = (a) => (a === 'High' ? 'pill-good' : a === 'Moderate' ? 'pill-warn' : 'pill-neutral');
  return `
    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">Drug Repurposing &amp; Zebrafish Chemical-Screen Shortlist (${fmtNum(drugs.total)})</h2>
          <span class="panel-sub">${drugs.approvedCount ? `${drugs.approvedCount} approved · ` : ''}OpenTargets compounds annotated with zebrafish larval screen assayability &amp; endpoints</span>
        </div>
        ${state.data.human?.ensemblId ? `<a class="btn btn-sm" href="https://platform.opentargets.org/target/${encodeURIComponent(state.data.human.ensemblId)}/associations" target="_blank" rel="noopener">OpenTargets ↗</a>` : ''}
      </div>
      <div class="table-wrap">
        <table class="data-table">
          <thead><tr><th>Compound</th><th>Stage</th><th>ZF Screenability</th><th>Suggested Endpoint &amp; Hints</th><th>Indications</th></tr></thead>
          <tbody>${drugs.items.slice(0, compact ? 6 : 20).map((d) => {
            const zf = enrichDrugForZebrafish(d, conc);
            return `
            <tr>
              <td style="font-weight:600;"><a href="https://platform.opentargets.org/drug/${encodeURIComponent(d.id)}" target="_blank" rel="noopener">${esc(d.name)} ↗</a><div class="mono" style="font-size:11.5px;color:var(--muted);">${esc(d.id)} · ${esc(d.drugType || '—')}</div></td>
              <td><span class="pill ${stageTone(d.stageKey)}">${esc(d.stage)}</span></td>
              <td><span class="pill ${assayTone(zf.assayability)}">${esc(zf.assayability)}</span></td>
              <td style="font-size:12.5px;color:var(--ink-2);"><div>${esc(zf.endpoint)}</div><div style="font-size:11.5px;color:var(--muted);margin-top:2px;">${esc(zf.deliveryHint)} · ${esc(zf.bbbHint)}</div></td>
              <td style="font-size:13px;color:var(--muted);">${esc(d.indications?.join('; ') || '—')}</td>
            </tr>`;
          }).join('')}</tbody>
        </table>
      </div>
    </section>
  `;
}

function renderGTExAndHPAPanel(compact = false) {
  const h = state.data.human || {};
  const gtex = h.gtex;
  const hpa = h.hpa;
  const maxTpm = gtex?.tissues?.[0]?.tpm || 1;

  return `
    <div class="grid-2">
      <section class="panel">
        <div class="panel-head">
          <div class="panel-title-wrap">
            <h2 class="panel-title">Human Adult Tissue Expression (GTEx v8)</h2>
            <span class="panel-sub">${gtex ? `${gtex.total} tissues · median TPM (${esc(gtex.gencodeId)})` : 'Compare adult human tissue expression with Zebrafish & Mouse'}</span>
          </div>
          ${h.symbol ? `<a class="btn btn-sm" href="https://gtexportal.org/home/gene/${encodeURIComponent(h.symbol)}" target="_blank" rel="noopener">GTEx ↗</a>` : ''}
        </div>
        <div class="panel-body">
          ${gtex?.tissues?.length ? gtex.tissues.slice(0, compact ? 8 : 22).map((t) => `
            <div class="expr-row" style="grid-template-columns:175px 1fr 68px;">
              <div class="expr-anat" style="font-size:13px;">${esc(t.tissue)}</div>
              <div class="expr-bar-bg"><div class="expr-bar-fill" style="width:${Math.max(2, Math.min(100, (t.tpm / maxTpm) * 100))}%;background:#175cd3;"></div></div>
              <div class="expr-score">${t.tpm.toFixed(1)}</div>
            </div>
          `).join('') : '<div class="empty-state">No GTEx v8 median TPM data found.</div>'}
        </div>
      </section>

      <section class="panel">
        <div class="panel-head">
          <div class="panel-title-wrap">
            <h2 class="panel-title">Human Protein Atlas (HPA)</h2>
            <span class="panel-sub">Specificity, subcellular localization &amp; protein classes</span>
          </div>
          ${h.ensemblId ? `<a class="btn btn-sm" href="https://www.proteinatlas.org/${encodeURIComponent(h.ensemblId)}" target="_blank" rel="noopener">HPA ↗</a>` : ''}
        </div>
        <div class="panel-body">
          ${hpa ? `
            <div style="display:grid;gap:12px;">
              <div class="comp-stats">
                <div class="comp-stat"><div class="comp-stat-lbl">RNA Specificity</div><div style="font-size:13px;font-weight:600;margin-top:3px;">${esc(hpa.rnaSpecificity || '—')}</div></div>
                <div class="comp-stat"><div class="comp-stat-lbl">Tissue Distribution</div><div style="font-size:13px;font-weight:600;margin-top:3px;">${esc(hpa.rnaDistribution || '—')}</div></div>
              </div>
              ${hpa.subcellularLocation?.length ? `<div><div class="field-label">Subcellular Localization</div><div class="chip-list">${hpa.subcellularLocation.map((s) => `<span class="pill pill-accent">${esc(s)}</span>`).join('')}</div></div>` : ''}
              ${hpa.proteinClass?.length ? `<div><div class="field-label">Protein Class</div><div class="chip-list">${hpa.proteinClass.map((c) => `<span class="go-chip">${esc(c)}</span>`).join('')}</div></div>` : ''}
              ${hpa.diseaseInvolvement?.length ? `<div><div class="field-label">Disease Involvement</div><div class="chip-list">${hpa.diseaseInvolvement.map((c) => `<span class="pill pill-warn">${esc(c)}</span>`).join('')}</div></div>` : ''}
            </div>
          ` : '<div class="empty-state">No Human Protein Atlas summary available.</div>'}
        </div>
      </section>
    </div>
  `;
}

function renderHPOPanel() {
  const h = state.data.human || {};
  const hpo = h.hpo || { total: 0, items: [] };
  if (!hpo.items?.length) return '';
  const ptTerms = parsePatientTerms(state.patientPhenoRaw);
  return `
    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">Human Phenotype Ontology — HPO (Monarch Initiative)</h2>
          <span class="panel-sub">${fmtNum(hpo.total)} clinical phenotype features — compare directly against Zebrafish (ZFA/EQ) and Mouse (MP)</span>
        </div>
        ${h.hgncId ? `<a class="btn btn-sm" href="https://monarchinitiative.org/${encodeURIComponent(h.hgncId)}" target="_blank" rel="noopener">Monarch ↗</a>` : ''}
      </div>
      <div class="panel-body">
        <div class="chip-list">
          ${hpo.items.slice(0, 32).map((p) => `<span class="hpo-chip ${textMatchesPatient(p.label, ptTerms) ? 'pt-match' : ''}" title="${esc(p.id)}">${esc(p.label)}</span>`).join('')}
        </div>
      </div>
    </section>
  `;
}

function renderReactomePanel() {
  const pathways = state.data.human?.reactome || [];
  if (!pathways.length) return '';
  return `
    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">Canonical Pathways (Reactome)</h2>
          <span class="panel-sub">${pathways.length} curated signaling &amp; metabolic pathways (red = disease pathway)</span>
        </div>
      </div>
      <div class="panel-body">
        <div class="pathway-list">
          ${pathways.map((p) => `<a class="pathway-chip ${p.isInDisease ? 'disease' : ''}" href="https://reactome.org/content/detail/${encodeURIComponent(p.id)}" target="_blank" rel="noopener">${esc(p.name)}</a>`).join('')}
        </div>
      </div>
    </section>
  `;
}

function renderExternalResourcesPanel() {
  const d = state.data;
  const h = d.human || {};
  const z = d.selectedZebrafish || {};
  const m = d.selectedMouse || {};
  const links = [
    { name: 'Daniocell', sub: 'Zebrafish single-cell RNA-seq atlas', url: `https://daniocell.nichd.nih.gov/` },
    h.hgncId && { name: 'ClinGen', sub: 'Gene validity & dosage sensitivity', url: `https://search.clinicalgenome.org/kb/genes/${encodeURIComponent(h.hgncId)}` },
    h.omim?.[0] && { name: 'OMIM', sub: `MIM #${h.omim[0]} inheritance & summary`, url: `https://omim.org/entry/${encodeURIComponent(h.omim[0])}` },
    h.symbol && { name: 'DECIPHER', sub: 'Human CNVs & rare variants', url: `https://www.deciphergenomics.org/gene/${encodeURIComponent(h.symbol)}/overview/protein-info` },
    h.symbol && { name: 'Orphanet', sub: 'Rare disease nomenclature', url: `https://www.orpha.net/en/disease/gene/${encodeURIComponent(h.symbol)}` },
    z.zfinId && { name: 'ZIRC / ZFIN', sub: 'Order zebrafish mutant lines', url: `https://zfin.org/${encodeURIComponent(z.zfinId.replace(/^ZFIN:/, ''))}` },
    m.symbol && { name: 'IMSR / JAX', sub: 'Order mouse strains & ES cells', url: `https://www.findmice.org/summary?query=${encodeURIComponent(m.symbol)}` },
    m.mgiId && { name: 'IMPC', sub: 'Knockout mouse phenotyping', url: `https://www.mousephenotype.org/data/genes/${encodeURIComponent(m.mgiId)}` },
    h.symbol && { name: 'gnomAD v4', sub: 'Population variants & constraint', url: `https://gnomad.broadinstitute.org/gene/${encodeURIComponent(h.symbol)}?dataset=gnomad_r4` },
    h.symbol && { name: 'UCSC Browser', sub: 'Vertebrate tracks & phyloP', url: `https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=${encodeURIComponent(h.symbol)}` },
    h.uniprot?.accession && { name: 'AlphaFold DB', sub: '3D structure & pLDDT viewer', url: `https://alphafold.ebi.ac.uk/entry/${encodeURIComponent(h.uniprot.accession)}` },
    z.symbol && { name: 'GTEx / HPA', sub: 'Human tissue expression atlas', url: `https://gtexportal.org/home/gene/${encodeURIComponent(h.symbol || '')}` },
  ].filter(Boolean);

  return `
    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">Clinical Curation, Single-Cell &amp; Stock Ordering Hub</h2>
          <span class="panel-sub">Direct one-click links to Daniocell, ClinGen, OMIM, DECIPHER, ZIRC, JAX/IMSR &amp; genome browsers</span>
        </div>
      </div>
      <div class="panel-body">
        <div class="resource-grid">
          ${links.map((l) => `<a class="resource-card" href="${esc(l.url)}" target="_blank" rel="noopener"><strong>${esc(l.name)} ↗</strong><span>${esc(l.sub)}</span></a>`).join('')}
        </div>
      </div>
    </section>
  `;
}

function renderDaniocellPanel(compact = false) {
  const z = state.data.selectedZebrafish;
  const dc = z?.daniocell;
  if (!dc) return '';
  const maxTisMean = Math.max(0.05, ...(dc.topTissues || []).map((t) => t.mean));
  return `
    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">Daniocell Single-Cell Expression — <em>${esc(dc.matchedSymbol || z.symbol)}</em></h2>
          <span class="panel-sub">${fmtNum(dc.totalCells)} single cells · 3–120 hpf zebrafish atlas (Sur et al., <em>Dev Cell</em> 2023)</span>
        </div>
        <div style="display:flex;gap:8px;align-items:center;">
          ${compact ? `<button type="button" class="btn btn-sm" data-goto-tab="expression">Full scRNA-seq view →</button>` : ''}
          <a class="btn btn-sm" href="https://daniocell.nichd.nih.gov/" target="_blank" rel="noopener">Daniocell ↗</a>
        </div>
      </div>
      <div class="panel-body">
        ${dc.markers?.length ? `<div class="dc-marker-row"><strong>Top cluster marker for:</strong>${dc.markers.map((mk) => `<span class="pill pill-good">${esc(mk)}</span>`).join('')}</div>` : ''}
        <div class="dc-grid">
          <div class="dc-box">
            <div class="field-label" style="margin-bottom:6px;">Top Expressing Cell Types (Dot Plot)</div>
            ${renderDaniocellDotPlot(dc.topCellTypes || [], compact)}
          </div>
          <div style="display:flex;flex-direction:column;gap:12px;">
            <div class="dc-box">
              <div class="field-label" style="margin-bottom:6px;">Developmental Timecourse (3–120 hpf)</div>
              ${renderDaniocellTimecourseSVG(dc.stages || [], dc.stageMean || [], dc.stagePct || [])}
            </div>
            ${compact ? '' : `
              <div class="dc-box">
                <div class="field-label" style="margin-bottom:6px;">Major Tissue Compartments (20)</div>
                ${(dc.topTissues || []).slice(0, 10).map((t) => `
                  <div class="expr-row" style="grid-template-columns:130px 1fr 90px;padding:4px 0;">
                    <div class="expr-anat" style="font-size:12.5px;text-transform:capitalize;">${esc(t.name)}</div>
                    <div class="expr-bar-bg" style="height:10px;"><div class="expr-bar-fill" style="width:${Math.max(2, Math.min(100, (t.mean / maxTisMean) * 100))}%;background:var(--accent);"></div></div>
                    <div class="expr-score" style="font-size:11.5px;">${t.pct.toFixed(0)}% · ${t.mean.toFixed(2)}</div>
                  </div>
                `).join('') || '<div class="empty-state">No compartment calls above threshold.</div>'}
              </div>
            `}
          </div>
        </div>
      </div>
    </section>
  `;
}

function renderProvenancePanel() {
  const sources = state.data.sources || {};
  return `
    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">Live Data Provenance</h2>
          <span class="panel-sub">Total aggregation time: ${fmtNum(state.data.totalMs)} ms${state.data.fromCache ? ' (served from in-memory cache)' : ' (live fetch)'}</span>
        </div>
      </div>
      <div class="panel-body">
        <div class="provenance-grid">
          ${Object.entries(sources).map(([, s]) => `
            <a class="prov-item" href="${esc(s.url)}" target="_blank" rel="noopener">
              <span class="prov-name">${esc(s.label)}</span>
              <span class="prov-meta" style="color:${s.status === 'ok' ? 'var(--emerald)' : s.status === 'empty' ? 'var(--muted)' : 'var(--crimson)'};">
                ${s.status === 'ok' ? `● ${s.ms}ms` : s.status === 'empty' ? '○ empty' : '✕ err'}
              </span>
            </a>
          `).join('')}
        </div>
      </div>
    </section>
  `;
}

function renderGeneFamilyInner() {
  const d = state.data || {};
  const hSym = d.human?.symbol || state.query;
  const fam = state.geneFamily;
  const zfParalogs = d.zebrafishOrthologs || [];
  const mmParalogs = d.mouseOrthologs || [];
  if (state.geneFamilyLoading) {
    return `<div style="font-size:12.5px;color:var(--muted);">Loading human paralog family from Ensembl Compara…</div>`;
  }
  const humanChips = (fam?.humanParalogs || []).map((p) => (
    `<button type="button" class="id-chip" data-load-gene="${esc(p.symbol)}" title="${esc(p.description || '')}"><span>${Math.round(p.pctId)}%</span>${esc(p.symbol)}</button>`
  )).join('');
  const zfChips = zfParalogs.map((o) => (
    `<span class="id-chip" style="border-color:var(--accent-border);"><span>ZF${o.percId ? ` ${Math.round(o.percId)}%` : ''}</span>${esc(o.symbol || o.ensemblId)}</span>`
  )).join('');
  const mmChips = mmParalogs.map((o) => (
    `<span class="id-chip" style="border-color:color-mix(in srgb, var(--amber) 45%, transparent);"><span>MM${o.percId ? ` ${Math.round(o.percId)}%` : ''}</span>${esc(o.symbol || o.ensemblId)}</span>`
  )).join('');
  return `
    <div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(220px,1fr));gap:12px;">
      <div class="edit-card">
        <div class="insilico-lbl">Human Paralogs (${fam?.humanParalogs?.length || 0}${fam?.totalFound > 10 ? ` of ${fam.totalFound}` : ''})</div>
        <div style="font-size:12px;color:var(--muted);margin:3px 0 6px;">Click any paralog to evaluate redundancy in TailFinBase:</div>
        <div class="id-chips">${humanChips || `<span style="font-size:12.5px;color:var(--muted);">No human paralogs returned for ${esc(hSym)}.</span>`}</div>
      </div>
      <div class="edit-card">
        <div class="insilico-lbl">Zebrafish Orthologs / Ohnologs (${zfParalogs.length})</div>
        <div style="font-size:12px;color:var(--muted);margin:3px 0 6px;">Teleost 3R duplication context (<em>Danio rerio</em>):</div>
        <div class="id-chips">${zfChips || `<span style="font-size:12.5px;color:var(--muted);">None mapped</span>`}</div>
      </div>
      <div class="edit-card">
        <div class="insilico-lbl">Mouse Orthologs / Paralogs (${mmParalogs.length})</div>
        <div style="font-size:12px;color:var(--muted);margin:3px 0 6px;">Mammalian ortholog context (<em>Mus musculus</em>):</div>
        <div class="id-chips">${mmChips || `<span style="font-size:12.5px;color:var(--muted);">None mapped</span>`}</div>
      </div>
    </div>
  `;
}

function renderGeneFamilyPanel() {
  return `
    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">Gene-Family &amp; 3-Species Paralog Tree</h2>
          <span class="panel-sub">Functional compensation check across human paralogs (Ensembl Compara), zebrafish ohnologs &amp; mouse orthologs</span>
        </div>
      </div>
      <div class="panel-body" id="gene-family-slot">${renderGeneFamilyInner()}</div>
    </section>
  `;
}

function renderMouseDevInner() {
  const m = state.data?.selectedMouse;
  const md = state.mouseDev;
  if (state.mouseDevLoading) {
    return `<div style="font-size:12.5px;color:var(--muted);">Querying Bgee v2 mouse developmental expression (E6.5–Adult)…</div>`;
  }
  if (!md?.stages?.some((s) => s.calls > 0)) {
    return `<div class="empty-state">No staged mouse RNA-seq expression calls returned for ${esc(m?.symbol || 'this gene')} from Bgee v2.</div>`;
  }
  const maxScore = Math.max(...md.stages.map((s) => s.meanScore), 1);
  return `
    <div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(170px,1fr));gap:10px;">
      ${md.stages.map((s) => {
        const pct = Math.max(s.calls ? 8 : 0, Math.round((s.meanScore / maxScore) * 100));
        return `
          <div class="edit-card">
            <div style="display:flex;justify-content:space-between;align-items:center;">
              <strong style="font-size:13px;">${esc(s.label)}</strong>
              <span class="mono" style="font-size:11.5px;color:var(--muted);">${s.calls} calls</span>
            </div>
            <div class="meter-bar" style="margin:6px 0;"><div class="meter-fill" style="width:${pct}%;background:var(--amber);"></div></div>
            <div style="font-size:11.5px;color:var(--ink-2);line-height:1.35;">
              ${s.topTissues.length ? s.topTissues.map((t) => esc(t.name)).join(', ') : '<span style="color:var(--muted);">No calls in window</span>'}
            </div>
          </div>
        `;
      }).join('')}
    </div>
  `;
}

function renderMouseDevPanel() {
  const m = state.data?.selectedMouse;
  if (!m) return '';
  return `
    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">Mouse Developmental Stage Expression (${esc(m.symbol)}, E6.5–Adult)</h2>
          <span class="panel-sub">Staged Bgee v2 RNA-seq companion to zebrafish Daniocell (3–120 hpf)</span>
        </div>
        <a class="btn btn-sm" href="https://www.bgee.org/gene/${encodeURIComponent(m.ensemblId || '')}" target="_blank" rel="noopener">Bgee Mouse ↗</a>
      </div>
      <div class="panel-body" id="mouse-dev-slot">${renderMouseDevInner()}</div>
    </section>
  `;
}

function renderF0GuidesInner() {
  const z = state.data?.selectedZebrafish;
  const fg = state.f0Guides;
  if (state.f0GuidesLoading) {
    return `<div style="font-size:12.5px;color:var(--muted);">Scanning zebrafish ${esc(z?.symbol || '')} CDS under Lin et al. 2025 first-half functional domain rules…</div>`;
  }
  if (state.f0GuidesError) {
    return `<div style="padding:10px 12px;border-radius:8px;background:#fef2f2;border:1px solid #fca5a5;font-size:13px;display:flex;align-items:center;justify-content:space-between;gap:8px;flex-wrap:wrap;">
      <span><strong>Could not reach F0 guide index</strong> (${esc(state.f0GuidesError)}) — this is a transient fetch error, not an absence of guides.</span>
      <button type="button" class="btn btn-sm btn-primary" data-retry-f0="1">Retry</button>
    </div>`;
  }
  if (!fg?.topGuides?.length) {
    return `<div class="empty-state">No SpCas9 (<code>NGG</code>) F0 guide candidates mapped for ${esc(z?.symbol || 'this zebrafish ortholog')}.</div>`;
  }
  const pair = fg.recommendedPair;
  const ohnoNote = state.data?.hasOhnologDuplication
    ? `<div style="margin-top:6px;padding:7px 10px;background:var(--amber-soft,rgba(245,158,11,0.1));border:1px solid color-mix(in srgb, var(--amber) 40%, transparent);border-radius:var(--r-sm);font-size:12.5px;"><strong>Ohnolog Multiplex Tip:</strong> Lin et al. 2025 achieved 95% triple-KO penetrance with 1 optimized guide per gene. Combine 1 top guide for <code>${esc(z?.symbol || '')}</code> with 1 for its ohnolog partner.</div>`
    : '';
  const preBadge = fg.precomputed
    ? `<span class="pill pill-good" style="font-size:11.5px;" title="${esc(fg.assembly || 'GRCz12tu')} · ${esc(fg.txId || '')} (${esc(fg.chrom || '')})">✓ Precomputed GRCz12tu · Lindel</span>`
    : '';
  const hasLindel = fg.topGuides.some((g) => g.lindelScore != null);
  const pr = fg.top1Primers;
  return `
    <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:10px;">
      <div style="font-size:13px;color:var(--ink-2);display:flex;align-items:center;gap:6px;flex-wrap:wrap;">
        ${preBadge}
        <span>Target zone: <strong>${esc(fg.domainName)}</strong> (aa <code>${fg.domainStartAa}–${fg.firstHalfEndAa}</code>, first 50% of <code>${fg.domainStartAa}–${fg.domainEndAa}</code>) · <strong>${fg.firstHalfCandidates}</strong> first-half <code>NGG</code> sites${fg.chrom ? ` · <code>${esc(fg.chrom)}</code>` : ''}${fg.txId ? ` (<code>${esc(fg.txId)}</code>)` : ''}</span>
      </div>
      <div style="display:flex;gap:6px;flex-wrap:wrap;">
        <button type="button" class="btn btn-sm" data-copy-text="${esc(fg.crisporFasta)}">${fg.precomputed ? 'Copy 60-bp Contexts' : 'Copy Domain FASTA'}</button>
        <a href="https://crispor.gi.ucsc.edu/" target="_blank" rel="noopener" class="btn btn-sm">Verify in CRISPOR ↗</a>
        <a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC11915512/" target="_blank" rel="noopener" class="btn btn-sm">Lin et al. 2025 ↗</a>
      </div>
    </div>
    ${pair ? `
      <div style="margin-bottom:10px;padding:9px 11px;background:color-mix(in srgb, var(--emerald) 7%, var(--surface));border:1px solid color-mix(in srgb, var(--emerald) 35%, transparent);border-radius:var(--r-sm);font-size:13px;">
        <strong>Recommended 2-Guide F0 Pair:</strong> <code>${esc(pair.guide1.spacer)}</code> (aa ${pair.guide1.cutAa ?? '—'}${pair.guide1.lindelScore != null ? `, Lindel <strong>${pair.guide1.lindelScore}</strong>` : ''}) + <code>${esc(pair.guide2.spacer)}</code> (aa ${pair.guide2.cutAa ?? '—'}${pair.guide2.lindelScore != null ? `, Lindel <strong>${pair.guide2.lindelScore}</strong>` : ''}) — cut-site spacing: <strong>${pair.distanceBp.toLocaleString()} bp</strong> (${pair.distanceBp >= 100 ? '✓ ≥100 bp rule met' : 'check spacing'}${pair.bothLindel75 ? ' · ✓ both Lindel ≥75' : ''})
      </div>
    ` : ''}
    <div class="table-wrap">
      <table class="data-table" style="font-size:12.5px;">
        <thead><tr><th title="Composite Lin et al. 2025 heuristic score (sorted descending; Lindel tie-break)">Lin Score</th>${hasLindel ? '<th title="Predicted frameshift probability (shendurelab/Lindel, target ≥75)">Lindel</th>' : ''}<th>20-nt Spacer (5′→3′)</th><th>PAM / Pos</th><th>T7 IVT Motif</th><th>GC%</th><th>53-nt T7 Oligo (IVT)</th></tr></thead>
        <tbody>
          ${fg.topGuides.map((g) => `
            <tr>
              <td><strong class="mono">${g.linScore}</strong><div style="font-size:11px;color:${g.inFirstHalf ? 'var(--emerald)' : 'var(--amber)'};">${g.inFirstHalf ? '1st half' : '2nd half'}</div></td>
              ${hasLindel ? `<td><strong class="mono" style="color:${g.lindelPass ? 'var(--emerald)' : 'var(--amber)'};">${g.lindelScore != null ? g.lindelScore : '—'}</strong>${g.exactChrHits != null ? `<div style="font-size:11px;color:var(--muted);">${g.exactChrHits} chr hit${g.exactChrHits === 1 ? '' : 's'}</div>` : ''}</td>` : ''}
              <td>
                <div style="display:flex;align-items:center;gap:4px;">
                  <code class="mono" style="font-size:11.5px;">${esc(g.spacer)}</code>
                  <button type="button" class="btn btn-sm" style="padding:1px 5px;font-size:11px;" data-copy-text="${esc(g.spacer)}">Copy</button>
                </div>
              </td>
              <td class="mono">${esc(g.pam)} (${esc(g.strand)})<div style="font-size:11px;color:var(--muted);">aa ${g.cutAa ?? '—'}</div></td>
              <td><span class="pill ${g.t7Tier.startsWith('GG') ? 'pill-good' : g.t7Tier.includes('Good') ? 'pill-info' : 'pill-neutral'}" style="font-size:11px;">${esc(g.t7Tier)}</span></td>
              <td class="mono">${g.gcPct}%${g.hasPolyT ? ' <span style="color:var(--crimson);">TTTT</span>' : ''}</td>
              <td>
                <button type="button" class="btn btn-sm" style="font-size:11.5px;padding:2px 7px;" data-copy-text="${esc(g.t7Oligo)}" title="${esc(g.t7Oligo)}">Copy 53-nt T7 Oligo</button>
              </td>
            </tr>
          `).join('')}
        </tbody>
      </table>
    </div>
    ${(() => {
      const primaryGuide = pair?.guide1 || fg.topGuides[0];
      const guideTag = `${primaryGuide.cutAa != null ? `aa ${primaryGuide.cutAa}` : primaryGuide.spacer.slice(0, 8)}${primaryGuide.lindelScore != null ? `, Lindel ${primaryGuide.lindelScore}` : ''}`;
      const rp = buildAmpliconRepairPreview(primaryGuide, pr);
      return `
        ${pr ? `
          <div style="margin-top:8px;padding:8px 11px;background:var(--surface-2,rgba(148,163,184,0.08));border:1px solid var(--border);border-radius:var(--r-sm);font-size:12.5px;display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;">
            <div><strong>Flanking Genotyping Primers (${esc(guideTag)})</strong> (${pr.amplicon_bp} bp amplicon): Fwd <code>${esc(pr.fwd)}</code> (<span style="color:${pr.fwd_tm < 55 ? 'var(--crimson);font-weight:700' : 'inherit'};">Tm ${pr.fwd_tm}°C</span>) · Rev <code>${esc(pr.rev)}</code> (<span style="color:${pr.rev_tm < 55 ? 'var(--crimson);font-weight:700' : 'inherit'};">Tm ${pr.rev_tm}°C</span>)${pr.delta_tm != null ? ` · ΔTm ${pr.delta_tm}°C` : ''}</div>
            ${pr.primerWarning ? `<div style="width:100%;margin-top:4px;padding:6px 8px;border-radius:6px;background:#fef2f2;border:1px solid #fca5a5;color:#991b1b;font-size:12px;"><strong>⚠ ${esc(pr.primerWarning)}</strong></div>` : ''}
            <div style="display:flex;gap:5px;flex-wrap:wrap;">
              <button type="button" class="btn btn-sm" style="font-size:11.5px;padding:2px 6px;" data-copy-text="${esc(pr.m13_fwd || pr.fwd)}" ${pr.primerWarning ? 'disabled title="Disabled: Tm/ΔTm out of range — redesign primers"' : ''}>Copy M13F-Fwd</button>
              <button type="button" class="btn btn-sm" style="font-size:11.5px;padding:2px 6px;" data-copy-text="${esc(pr.rev)}" ${pr.primerWarning ? 'disabled title="Disabled: Tm/ΔTm out of range — redesign primers"' : ''}>Copy Rev</button>
            </div>
          </div>
        ` : ''}
        ${rp ? `
          <div style="margin-top:8px;padding:8px 11px;background:var(--surface-2,rgba(148,163,184,0.06));border:1px solid var(--border);border-radius:var(--r-sm);font-size:12px;">
            <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:6px;margin-bottom:4px;">
              <strong>Sanger / ICE Cut-Site Reference (${esc(guideTag)} · <code class="mono">${esc(primaryGuide.spacer)}</code>)</strong>
              <button type="button" class="btn btn-sm" style="font-size:11px;padding:1px 6px;" data-copy-text="${esc(rp.left + rp.right)}">Copy 60-bp Ref</button>
            </div>
            <div class="mono" style="font-size:11.5px;word-break:break-all;margin-bottom:5px;">${esc(rp.left)}<span style="color:var(--crimson);font-weight:800;">▼</span>${esc(rp.right)}</div>
            <div style="display:flex;flex-wrap:wrap;gap:5px;">
              ${rp.outcomes.map((o) => `<span class="pill ${o.type === 'Frameshift' ? 'pill-good' : 'pill-warn'}" style="font-size:11px;" title="${esc(o.note)}">${esc(o.indel)} ${esc(o.type)}</span>`).join('')}
            </div>
          </div>
        ` : ''}
      `;
    })()}
    <div style="font-size:11.5px;color:var(--muted);margin-top:6px;">
      T7 template format: <code>ttaatacgactcactata</code> + 20-nt spacer + <code>gttttagagctagaa</code> (Lin et al., <em>NAR</em> 2025). ${fg.precomputed ? 'Scores precomputed on gapless <strong>GRCz12tu</strong> using official <code>shendurelab/Lindel</code> with per-chromosome exact off-target counts.' : 'Always verify <strong>Lindel &gt; 75</strong> / <strong>FORECasT &gt; 70</strong> and off-targets in CRISPOR (<em>danRer11</em>) before ordering.'}
    </div>
    ${ohnoNote}
  `;
}

function renderF0GuidesPanel() {
  const z = state.data?.selectedZebrafish;
  if (!z) return '';
  return `
    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">F0 Crispant gRNA Designer — Lin et al. 2025 (${esc(z.symbol)})</h2>
          <span class="panel-sub">GRCz12tu + real shendurelab/Lindel frameshift scoring · ≥100 bp spacing · 53-nt T7 IVT oligos · flanking PCR primers</span>
        </div>
      </div>
      <div class="panel-body" id="f0-guides-slot">${renderF0GuidesInner()}</div>
    </section>
  `;
}

function renderPcs2Inner() {
  const z = state.data?.selectedZebrafish;
  const p = state.pcs2;
  if (state.pcs2Loading) {
    return `<div style="font-size:12.5px;color:var(--muted);">Checking zebrafish ${esc(z?.symbol || '')} CDS against pCS2+ MCS sites (BamHI/XbaI preferred, SP6 IVT)…</div>`;
  }
  if (state.pcs2Error) {
    return `<div style="padding:10px 12px;border-radius:8px;background:#fef2f2;border:1px solid #fca5a5;font-size:13px;display:flex;align-items:center;justify-content:space-between;gap:8px;flex-wrap:wrap;">
      <span><strong>Could not reach zebrafish CDS index</strong> (${esc(state.pcs2Error)}) — this is a transient fetch error, not a missing transcript.</span>
      <button type="button" class="btn btn-sm btn-primary" data-retry-pcs2="1">Retry</button>
    </div>`;
  }
  if (!p) {
    return `<div class="empty-state">No zebrafish CDS available for pCS2+ cloning primer design.</div>`;
  }
  const s5 = p.selected5Prime;
  const s3 = p.selected3Prime;
  const lin = p.recommendedLinearizer;
  const pairBadge = p.preferredPairAvailable
    ? `<span class="pill pill-good" style="font-size:11.5px;">✓ Preferred BamHI + XbaI (0 internal cuts)</span>`
    : (s5 && s3 ? `<span class="pill pill-warn" style="font-size:11.5px;">Auto-selected unique pair: ${esc(s5.name)} + ${esc(s3.name)}</span>` : `<span class="pill pill-bad" style="font-size:11.5px;">No unique 2-enzyme MCS pair</span>`);
  const srcBadge = p.source === 'local_GRCz12tu'
    ? `<span class="pill pill-info" style="font-size:11.5px;">Local GRCz12tu CDS</span>`
    : `<span class="pill pill-neutral" style="font-size:11.5px;">${esc(p.source)}</span>`;

  return `
    <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:10px;">
      <div style="display:flex;gap:6px;align-items:center;flex-wrap:wrap;font-size:13px;">
        ${pairBadge}
        ${srcBadge}
        <span style="color:var(--muted);"><code>${esc(p.txId)}</code> · <strong>${p.cdsLengthBp.toLocaleString()} bp</strong> (${p.proteinLengthAa} aa)${p.hasStartAtg ? ' · ATG ✓' : ' · <span style="color:var(--amber);">check ATG</span>'}</span>
      </div>
      <div style="display:flex;gap:6px;flex-wrap:wrap;">
        <button type="button" class="btn btn-sm btn-primary" data-download-gb="1">Download pCS2+_${esc(p.symbol || 'gene')}.gb</button>
        <button type="button" class="btn btn-sm" data-download-order-csv="1">Download IDT Order Sheet (.csv)</button>
        <button type="button" class="btn btn-sm" data-copy-text="${esc(p.cdsFasta)}">Copy CDS FASTA</button>
      </div>
    </div>
    ${p.primers ? `
      <div class="table-wrap" style="margin-bottom:10px;">
        <table class="data-table" style="font-size:12.5px;">
          <thead><tr><th>Primer</th><th>Site / Features</th><th>Sequence (5′→3′)</th><th>Len / Anneal Tm</th><th></th></tr></thead>
          <tbody>
            <tr>
              <td><strong>${esc(p.primers.fwd.name)}</strong><div style="font-size:11px;color:var(--muted);">5′ Forward</div></td>
              <td><span class="pill pill-good" style="font-size:11px;">${esc(s5.name)}</span> <span class="pill pill-info" style="font-size:11px;">Kozak</span></td>
              <td><code class="mono" style="font-size:11.5px;word-break:break-all;">${esc(p.primers.fwd.clamp)}<u>${esc(p.primers.fwd.site)}</u><b>${esc(p.primers.fwd.kozak)}</b>${esc(p.primers.fwd.annealSeq)}</code></td>
              <td class="mono">${p.primers.fwd.length} nt<div style="font-size:11px;color:var(--muted);">Tm ${p.primers.fwd.annealTm}°C · GC ${p.primers.fwd.annealGc}%</div></td>
              <td><button type="button" class="btn btn-sm" style="font-size:11.5px;padding:2px 6px;" data-copy-text="${esc(p.primers.fwd.sequence)}">Copy</button></td>
            </tr>
            <tr>
              <td><strong>${esc(p.primers.rev.name)}</strong><div style="font-size:11px;color:var(--muted);">3′ Reverse</div></td>
              <td><span class="pill pill-good" style="font-size:11px;">${esc(s3.name)}</span></td>
              <td><code class="mono" style="font-size:11.5px;word-break:break-all;">${esc(p.primers.rev.clamp)}<u>${esc(p.primers.rev.site)}</u>${esc(p.primers.rev.annealSeq)}</code></td>
              <td class="mono">${p.primers.rev.length} nt<div style="font-size:11px;color:var(--muted);">Tm ${p.primers.rev.annealTm}°C · GC ${p.primers.rev.annealGc}%</div></td>
              <td><button type="button" class="btn btn-sm" style="font-size:11.5px;padding:2px 6px;" data-copy-text="${esc(p.primers.rev.sequence)}">Copy</button></td>
            </tr>
          </tbody>
        </table>
      </div>
    ` : ''}
    <div style="display:flex;flex-wrap:wrap;gap:6px;align-items:center;margin-bottom:6px;font-size:12px;">
      <strong style="color:var(--ink-2);">pCS2+ MCS cuts in CDS:</strong>
      ${p.mcsStatus.map((e) => `<span class="pill ${e.cutsInCds === 0 ? 'pill-good' : 'pill-bad'}" style="font-size:11px;" title="${esc(e.seq)} · ${esc(e.type)}">${esc(e.name)}: ${e.cutsInCds}</span>`).join('')}
    </div>
    <div style="font-size:12px;color:var(--muted);">
      <strong>SP6 IVT linearization (3′ of SV40 polyA):</strong>
      ${lin ? `<span style="color:var(--emerald);font-weight:700;">${esc(lin.name)}</span> (0 internal cuts in CDS)` : `<span style="color:var(--amber);font-weight:700;">All 3 standard linearizers (NotI/ApaI/KpnI) cut inside CDS — verify alternative!</span>`}
      · Other checks: ${p.linearizers.map((l) => `${esc(l.name)}=${l.cutsInCds}`).join(', ')} · Underlined = RE site, <b>bold</b> = <code>GCCACC</code> Kozak, 5′ clamp = <code>GAGA</code> · Amplicon: <strong>${p.primers ? p.primers.ampliconBp.toLocaleString() : '—'} bp</strong>.
    </div>
    ${(() => {
      const cdsStr = (p.cdsFasta || '').split(/\r?\n/).filter((l) => !l.startsWith('>')).join('');
      const topSp = state.f0Guides?.topGuides?.[0]?.spacer || '';
      const wob = topSp ? designWobbleRescueCds(cdsStr, topSp) : null;
      const qp = designQpcrPrimers(cdsStr, p.symbol || 'gene');
      const tag = analyzeConstructTagging(cdsStr, state.data?.human?.uniprot?.features || []);
      return `
        <div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(260px,1fr));gap:10px;margin-top:10px;padding-top:10px;border-top:1px solid var(--border);font-size:12.5px;">
          ${wob ? `
            <div class="edit-card">
              <div style="display:flex;justify-content:space-between;align-items:center;gap:6px;margin-bottom:4px;">
                <strong>CRISPR-Resistant Wobble Rescue</strong>
                <span class="pill ${wob.proteinIdentical && wob.pamDisrupted ? 'pill-good' : 'pill-warn'}" style="font-size:11px;">${wob.pamDisrupted ? 'PAM disrupted ✓' : 'Seed edited'} · aa identical</span>
              </div>
              <div style="font-size:11.5px;color:var(--muted);margin-bottom:4px;">Target: <code>${esc(wob.spacer)}</code> (${esc(wob.strand)}) · <strong>${wob.totalSilentEdits}</strong> silent edits (${wob.seedMismatches} seed)</div>
              <div style="font-size:11.5px;color:var(--ink-2);margin-bottom:6px;">${wob.changes.map((c) => `<code>${esc(c.oldCodon)}→${esc(c.newCodon)}</code> (${esc(c.aa)}${c.codonNum}, ${esc(c.region)})`).join(' · ')}</div>
              <button type="button" class="btn btn-sm" style="font-size:11.5px;padding:2px 7px;" data-copy-text="${esc(`>${p.symbol}_wobble_rescue_Cas9_resistant\n${wob.mutatedCds}`)}">Copy Wobble Rescue CDS</button>
            </div>
          ` : ''}
          ${qp ? `
            <div class="edit-card">
              <div style="display:flex;justify-content:space-between;align-items:center;gap:6px;margin-bottom:4px;">
                <strong>RT-qPCR Validation Pair (${qp.ampliconBp} bp)</strong>
                <span class="pill pill-info" style="font-size:11px;">Tm ${qp.fwdTm}/${qp.revTm}°C</span>
              </div>
              <div style="font-size:11.5px;margin-bottom:2px;">Fwd: <code class="mono">${esc(qp.fwd)}</code> <span style="color:var(--muted);">(${qp.fwdGc}% GC)</span></div>
              <div style="font-size:11.5px;margin-bottom:6px;">Rev: <code class="mono">${esc(qp.rev)}</code> <span style="color:var(--muted);">(${qp.revGc}% GC)</span></div>
              <div style="display:flex;gap:5px;flex-wrap:wrap;">
                <button type="button" class="btn btn-sm" style="font-size:11.5px;padding:2px 6px;" data-copy-text="${esc(qp.fwd)}">Copy Fwd</button>
                <button type="button" class="btn btn-sm" style="font-size:11.5px;padding:2px 6px;" data-copy-text="${esc(qp.rev)}">Copy Rev</button>
              </div>
            </div>
          ` : ''}
          ${tag ? `
            <div class="edit-card">
              <div style="display:flex;justify-content:space-between;align-items:center;gap:6px;margin-bottom:4px;">
                <strong>Tagging &amp; Construct Safety</strong>
                <span class="pill pill-neutral" style="font-size:11px;">${tag.mwKda} kDa · pI ${tag.estPi}</span>
              </div>
              <div style="font-size:11.5px;margin-bottom:3px;"><strong>${esc(tag.recommendation)}</strong></div>
              <div style="font-size:11.5px;color:var(--muted);">Signal peptide: <strong>${tag.hasSignalPeptide ? 'YES' : 'No'}</strong> (N-term KD ${tag.maxNtermKd}) · TM helices: <strong>${tag.tmCount}</strong>${tag.cTermMotif ? ` · C-term: <strong>${esc(tag.cTermMotif)}</strong>` : ''}</div>
              ${tag.avoid ? `<div style="font-size:11.5px;color:var(--amber);margin-top:3px;">⚠ ${esc(tag.avoid)}</div>` : ''}
            </div>
          ` : ''}
        </div>
      `;
    })()}
  `;
}

function renderPcs2Panel() {
  const z = state.data?.selectedZebrafish;
  if (!z) return '';
  return `
    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">pCS2+ SP6 Rescue Cloning Primer Designer (${esc(z.symbol)})</h2>
          <span class="panel-sub">BamHI + XbaI preferred (auto-fallback to unique MCS pair) · Kozak GCCACC · NotI/ApaI/KpnI IVT linearizer check</span>
        </div>
      </div>
      <div class="panel-body" id="pcs2-slot">${renderPcs2Inner()}</div>
    </section>
  `;
}

function renderClinvarConservationPanel() {
  const h = state.data?.human;
  const z = state.data?.selectedZebrafish;
  const m = state.data?.selectedMouse;
  const cc = h?.clinvarConservation;
  const cg = h?.clingenDosage;
  if (!cc && !cg) return '';
  const plp = cc?.plpMissense || {};
  const vus = cc?.vusMissense || {};
  const blb = cc?.blbMissense || {};
  const non = cc?.plpNonsense || {};
  const sym = h?.symbol || '';
  const zSym = z?.symbol || sym;
  const mSym = m?.symbol || sym;
  const o3 = h?.orthology3sp;
  const og = h?.orthologyGroup;
  const gmBrief = [
    `TailFinBase Brief — ${sym}`,
    og?.cnt ? `Orthology H:M:Z = ${og.cnt[0]}:${og.cnt[1]}:${og.cnt[2]} (${og.type})` : (o3?.matchCat ? `Orthology: ${o3.matchCat}` : ''),
    cg ? `ClinGen Dosage (GRCh38): HI=${cg.hi} (${cg.hiDesc || 'n/a'}) · TS=${cg.ts} (${cg.tsDesc || 'n/a'})` : '',
    plp.total ? `ClinVar P/LP Missense Conservation: Mouse ${plp.mmExact}/${plp.total} (${plp.mmPct}%) · Zebrafish ${plp.zfExact}/${plp.total} (${plp.zfPct}%)` : '',
    z ? `Zebrafish: ${z.symbol} (${z.alleles?.total ?? 0} ZFIN alleles, ${z.phenotypes?.total ?? 0} phenotypes)` : '',
    m ? `Mouse: ${m.symbol} (${m.alleles?.total ?? 0} MGI alleles, ${m.phenotypes?.total ?? 0} phenotypes)` : '',
    `Report: ${typeof window !== 'undefined' ? window.location.href : 'https://tailfinbase-687573446748.us-east1.run.app'}`,
  ].filter(Boolean).join('\n');

  const bar = (pct, color) => pct == null
    ? `<span style="color:var(--muted);">—</span>`
    : `<div style="display:flex;align-items:center;gap:6px;"><div style="flex:1;height:6px;background:var(--border);border-radius:99px;overflow:hidden;"><div style="width:${Math.min(100, pct)}%;height:100%;background:${color};"></div></div><strong class="mono" style="font-size:12.5px;min-width:42px;text-align:right;">${pct.toFixed(1)}%</strong></div>`;
  return `
    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">ClinVar AA Conservation, ClinGen Dosage &amp; Stocks (${esc(sym)})</h2>
          <span class="panel-sub">MANE v1.5 ↔ GRCm39 ↔ GRCz12tu (3.63M variants) · ClinGen HI/TS · ZIRC / JAX / Addgene / DECIPHER</span>
        </div>
        <div style="display:flex;gap:6px;align-items:center;flex-wrap:wrap;">
          ${cg ? `<span class="pill ${cg.hi === '3' ? 'pill-bad' : cg.hi === '2' ? 'pill-warn' : cg.hi === '30' ? 'pill-info' : 'pill-neutral'}" style="font-size:11.5px;" title="${esc(cg.hiDesc || '')}">ClinGen HI:${esc(cg.hi)} / TS:${esc(cg.ts)}</span>` : ''}
          ${plp.total ? `<span class="pill ${plp.zfPct >= 75 ? 'pill-good' : plp.zfPct >= 50 ? 'pill-info' : 'pill-warn'}">${plp.zfExact}/${plp.total} P/LP in ZF (${plp.zfPct}%)</span>` : ''}
        </div>
      </div>
      <div class="panel-body">
        ${cc ? `
          <div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(210px,1fr));gap:10px;font-size:13px;">
            <div class="edit-card">
              <div style="font-weight:700;margin-bottom:4px;">P/LP Missense <span style="color:var(--muted);font-weight:400;">(n=${plp.total || 0})</span></div>
              <div style="font-size:11.5px;color:var(--muted);margin-bottom:2px;">Mouse exact (${plp.mmExact || 0}/${plp.total || 0} · global 97.4%)</div>
              ${bar(plp.mmPct, 'var(--accent)')}
              <div style="font-size:11.5px;color:var(--muted);margin:6px 0 2px;">Zebrafish exact (${plp.zfExact || 0}/${plp.total || 0} · global 86.8%)</div>
              ${bar(plp.zfPct, 'var(--emerald)')}
              <div style="font-size:11.5px;color:var(--muted);margin:6px 0 2px;">Both exact (${plp.bothExact || 0}/${plp.total || 0} · global 85.7%)</div>
              ${bar(plp.bothPct, '#0ea5e9')}
            </div>
            <div class="edit-card">
              <div style="font-weight:700;margin-bottom:4px;">VUS Missense <span style="color:var(--muted);font-weight:400;">(n=${vus.total || 0})</span></div>
              <div style="font-size:11.5px;color:var(--muted);margin-bottom:2px;">Zebrafish exact (${vus.zfExact || 0}/${vus.total || 0} · global 49.3%)</div>
              ${bar(vus.zfPct, 'var(--amber)')}
              <div style="font-weight:700;margin:10px 0 4px;">B/LB Missense <span style="color:var(--muted);font-weight:400;">(n=${blb.total || 0})</span></div>
              <div style="font-size:11.5px;color:var(--muted);margin-bottom:2px;">Zebrafish exact (${blb.zfExact || 0}/${blb.total || 0} · global 27.7–36.1%)</div>
              ${bar(blb.zfPct, 'var(--subtle, #94a3b8)')}
            </div>
            <div class="edit-card">
              <div style="font-weight:700;margin-bottom:4px;">P/LP Nonsense <span style="color:var(--muted);font-weight:400;">(n=${non.total || 0})</span></div>
              <div style="font-size:11.5px;color:var(--muted);margin-bottom:2px;">Zebrafish exact (${non.zfExact || 0}/${non.total || 0} · global 58–61%)</div>
              ${bar(non.zfPct, 'var(--accent)')}
              <div style="font-size:12px;color:var(--muted);margin-top:10px;line-height:1.45;">
                Across <strong>2.57M</strong> ClinVar missense variants, zebrafish conserves <strong>86.8–88.3%</strong> of P/LP vs. <strong>27.7–36.1%</strong> of B/LB (<strong>&gt;50 pt</strong> gap).
              </div>
            </div>
          </div>
        ` : ''}
        <div style="margin-top:10px;padding:9px 12px;border-radius:8px;background:var(--surface-2);border:1px solid var(--border);font-size:12.5px;display:flex;align-items:center;justify-content:space-between;gap:10px;flex-wrap:wrap;">
          <div style="flex:1;min-width:260px;">
            <strong>Vertebrate Modelability Atlas (3,629,364 ClinVar coding variants · 18,644 genes):</strong>
            Of <strong>2,166,173</strong> missense VUS, <strong>80.3%</strong> are exact in mouse (<strong>79.7%</strong> [1,726,935] with GRCm39 NGG/CCN PAM ±20 nt) and <strong>49.3%</strong> in zebrafish (<strong>48.8%</strong> [1,056,142] with GRCz12tu PAM ±20 nt; <strong>31.0%</strong> [670,733] also in a clean 1:1:1 ortholog). Among <strong>57,946</strong> P/LP missense variants, <strong>96.9%</strong> in mouse and <strong>86.0%</strong> in zebrafish are conserved + PAM-reachable.
          </div>
          <a class="btn btn-sm btn-primary" href="/api/modelability-atlas/download" download>Download Atlas (CSV.gz)</a>
        </div>
        <div id="mavedb-slot" style="margin-top:8px;padding:8px 11px;border-radius:8px;background:var(--surface-2);border:1px solid var(--border);">${renderMaveDBInner()}</div>
        <div style="margin-top:10px;padding-top:9px;border-top:1px solid var(--border);display:flex;flex-wrap:wrap;gap:6px;align-items:center;font-size:12px;">
          <strong style="color:var(--ink-2);">Stocks &amp; Clinical Portals:</strong>
          <a class="btn btn-sm" href="https://zebrafish.org/search/search.php?q=${encodeURIComponent(zSym)}" target="_blank" rel="noopener">ZIRC Fish Lines ↗</a>
          <a class="btn btn-sm" href="https://www.jax.org/strain/search?q=${encodeURIComponent(mSym)}" target="_blank" rel="noopener">JAX Mice ↗</a>
          <a class="btn btn-sm" href="https://www.mmrrc.org/catalog/globalSearch.php?search=${encodeURIComponent(mSym)}" target="_blank" rel="noopener">MMRRC ↗</a>
          <a class="btn btn-sm" href="https://www.addgene.org/search/catalog/plasmids/?q=${encodeURIComponent(sym)}" target="_blank" rel="noopener">Addgene Clones ↗</a>
          <a class="btn btn-sm" href="https://www.ncbi.nlm.nih.gov/projects/dbvar/clingen/clingen_gene.cgi?sym=${encodeURIComponent(sym)}" target="_blank" rel="noopener">ClinGen Dosage ↗</a>
          <a class="btn btn-sm" href="https://www.deciphergenomics.org/gene/${encodeURIComponent(sym)}/overview/clinical-info" target="_blank" rel="noopener">DECIPHER ↗</a>
          <a class="btn btn-sm" href="https://geno2mp.gs.washington.edu/Geno2MP/#/search?q=${encodeURIComponent(sym)}" target="_blank" rel="noopener">Geno2MP ↗</a>
        </div>
      </div>
    </section>
  `;
}

function renderFunctionalAnalysisPanel() {
  const d = state.data;
  if (!d?.human) return '';
  const mech = computeMechanismEstimate(d, state.parsedVariant);
  const ohno = computeOhnologCoexpression(d.zebrafishOrthologs, d.ohnologDiff);
  const timeline = buildDevAssayTimeline(d.selectedZebrafish?.daniocell, d.selectedZebrafish?.expression?.calls || []);
  const cdsLen = state.pcs2?.cdsLengthBp || (d.human.uniprot?.length ? d.human.uniprot.length * 3 : 1500);
  const inj = computeInjectionMatrix(cdsLen, Boolean(d.hasOhnologDuplication));

  return `
    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">Functional Analysis &amp; Experiment Execution (${esc(d.selectedZebrafish?.symbol || d.human.symbol)})</h2>
          <span class="panel-sub">LoF vs. GoF/DN mechanism · ohnolog co-expression · developmental assay timeline · copy-number-normalized injection &amp; power matrix</span>
        </div>
        <span class="pill ${mech.lofPct >= 62 ? 'pill-info' : mech.gofPct >= 62 ? 'pill-warn' : 'pill-neutral'}" style="font-size:11.5px;">${esc(mech.call)}</span>
      </div>
      <div class="panel-body">
        <div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(280px,1fr));gap:10px;margin-bottom:10px;font-size:12.5px;">
          <div class="edit-card">
            <div style="font-weight:700;margin-bottom:5px;">Mechanism Estimate (In-App Computed)</div>
            <div style="display:flex;height:10px;border-radius:99px;overflow:hidden;border:1px solid var(--border);margin-bottom:4px;">
              <div style="width:${mech.lofPct}%;background:var(--accent);" title="LoF ${mech.lofPct}%"></div>
              <div style="width:${mech.gofPct}%;background:var(--amber);" title="GoF/DN ${mech.gofPct}%"></div>
            </div>
            <div style="display:flex;justify-content:space-between;font-size:11.5px;margin-bottom:5px;">
              <span><strong>LoF: ${mech.lofPct}%</strong></span>
              <span><strong>GoF / DN: ${mech.gofPct}%</strong></span>
            </div>
            <div style="font-size:11.5px;color:var(--muted);margin-bottom:5px;">${mech.reasons.map((r) => `• ${esc(r)}`).join('<br/>')}</div>
            <div style="font-size:11.5px;padding:5px 7px;background:var(--surface-2,rgba(148,163,184,0.08));border-radius:var(--r-sm);"><strong>Recommended:</strong> ${esc(mech.experiment)}</div>
          </div>

          <div class="edit-card">
            <div style="font-weight:700;margin-bottom:5px;">Developmental Assay Timeline (Daniocell-Guided)</div>
            <div style="display:flex;flex-direction:column;gap:5px;font-size:11.5px;">
              ${timeline.map((t) => `
                <div style="display:flex;gap:6px;align-items:flex-start;">
                  <span class="pill ${t.action.startsWith('PRIORITY') ? 'pill-good' : 'pill-neutral'}" style="font-size:11px;white-space:nowrap;">${esc(t.window)}</span>
                  <span style="color:var(--ink-2);line-height:1.35;">${esc(t.action)}</span>
                </div>
              `).join('')}
            </div>
          </div>
        </div>

        ${ohno ? `
          <div class="edit-card" style="margin-bottom:10px;font-size:12.5px;">
            <div style="display:flex;justify-content:space-between;align-items:center;gap:6px;flex-wrap:wrap;margin-bottom:4px;">
              <strong>Ohnolog Co-Expression Partition (${esc(ohno.aSym)} vs ${esc(ohno.bSym)})</strong>
              <span class="pill pill-info" style="font-size:11px;">${ohno.overlapPct}% overlap</span>
            </div>
            <div style="font-size:11.5px;color:var(--ink-2);margin-bottom:4px;">
              <strong>Co-expressed (double KO):</strong> ${esc(ohno.shared.join(', ') || 'none in top clusters')} ·
              <strong>${esc(ohno.aSym)} only:</strong> ${esc(ohno.aOnly.join(', ') || 'none')} ·
              <strong>${esc(ohno.bSym)} only:</strong> ${esc(ohno.bOnly.join(', ') || 'none')}
            </div>
            <div style="font-size:11.5px;color:var(--muted);"><strong>Strategy:</strong> ${esc(ohno.strategy)}</div>
          </div>
        ` : ''}

        <div class="table-wrap">
          <div id="inj-cds-label" style="font-size:12.5px;font-weight:700;margin-bottom:4px;">F0 + Rescue Injection Matrix &amp; Power Calculator <span style="font-weight:400;color:var(--muted);">(${state.pcs2?.cdsLengthBp ? `zebrafish pCS2+ CDS ${esc(state.pcs2.txId || '')}` : `human canonical est. (${esc(d.human.symbol)})`}, ${inj.cdsLengthBp.toLocaleString()} bp · normalized dose ${inj.mrnaPg} pg/embryo · 80% power, α=0.05, n=${inj.nPerArm} + 25% buffer = <strong>${inj.bufferedN} embryos/arm</strong>)</span></div>
          <table class="data-table" style="font-size:12px;">
            <thead><tr><th>Arm</th><th>Reagent</th><th>Dose / Embryo</th><th>n (buffered)</th><th>Purpose</th></tr></thead>
            <tbody>
              ${inj.arms.map((a) => `
                <tr>
                  <td><strong>${esc(a.arm)}</strong></td>
                  <td>${esc(a.reagent)}</td>
                  <td class="mono">${esc(a.dose)}</td>
                  <td class="mono"><strong>${a.n}</strong></td>
                  <td style="color:var(--muted);">${esc(a.purpose)}</td>
                </tr>
              `).join('')}
            </tbody>
          </table>
        </div>
        <div style="margin-top:10px;padding-top:9px;border-top:1px solid var(--border);display:flex;flex-wrap:wrap;gap:6px;align-items:center;font-size:12px;">
          <strong style="color:var(--ink-2);">Manuscript Figure Pack (Vector SVG):</strong>
          <button type="button" class="btn btn-sm btn-primary" data-download-fig="A">Fig A: Domains &amp; Conservation (.svg)</button>
          <button type="button" class="btn btn-sm" data-download-fig="B" ${state.pcs2 ? '' : 'disabled title="Waiting for zebrafish pCS2+ CDS"'}>Fig B: pCS2+ Construct (.svg)</button>
          <button type="button" class="btn btn-sm" data-download-fig="C">Fig C: Injection &amp; Timeline (.svg)</button>
        </div>
      </div>
    </section>
  `;
}

function renderStrategyWorkbenchPanel() {
  const d = state.data;
  if (!d) return '';
  const h = d.human || {};
  const z = d.selectedZebrafish || {};
  const m = d.selectedMouse || {};
  const conc = computePhenotypeConcordance(h.hpo?.items || [], z.phenotypes?.items || [], m.phenotypes?.items || [], m.impc?.phenotypes || []);
  const moi = computeInheritanceModelMap(d, state.moiOverride);
  const comp = computeGeneticCompensationRisk(d);
  const ess = computeEssentialityRisk(d);
  const matrix = computeDecisionMatrix(d);
  const lines = recommendTransgenicLines(d, conc);
  const toneCls = (lvl) => (lvl === 'high' ? 'pill-bad' : lvl === 'moderate' ? 'pill-warn' : 'pill-good');

  return `
    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">Experimental Strategy, Risk &amp; Reporter Workbench</h2>
          <span class="panel-sub">Inheritance-to-model mapping · NMD genetic compensation · embryonic essentiality · MO vs. F0 vs. stable · transgenic lines</span>
        </div>
        <div style="display:flex;align-items:center;gap:6px;">
          <label for="moi-override-select" style="font-size:12px;color:var(--muted);font-weight:600;">MOI:</label>
          <select id="moi-override-select" class="input" style="padding:3px 8px;font-size:12.5px;width:auto;">
            <option value="" ${!state.moiOverride ? 'selected' : ''}>Auto (${esc(moi.detected)})</option>
            <option value="AD" ${state.moiOverride === 'AD' ? 'selected' : ''}>AD (Dominant)</option>
            <option value="AR" ${state.moiOverride === 'AR' ? 'selected' : ''}>AR (Recessive)</option>
            <option value="X-linked" ${state.moiOverride === 'X-linked' ? 'selected' : ''}>X-linked</option>
            <option value="de novo" ${state.moiOverride === 'de novo' ? 'selected' : ''}>De novo</option>
          </select>
        </div>
      </div>
      <div class="panel-body">
        <div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(240px,1fr));gap:10px;margin-bottom:12px;">
          <div class="edit-card">
            <div style="display:flex;justify-content:space-between;align-items:center;gap:4px;">
              <span class="insilico-lbl">MOI → Model Strategy</span>
              <span class="pill pill-info" style="font-size:11px;">${esc(moi.label)}</span>
            </div>
            <div style="font-size:12.5px;margin-top:5px;"><strong>Zebrafish:</strong> ${esc(moi.fish)}</div>
            <div style="font-size:12.5px;margin-top:3px;"><strong>Mouse:</strong> ${esc(moi.mouse)}</div>
            <div style="font-size:11.5px;color:var(--muted);margin-top:4px;">${esc(moi.rationale)}</div>
          </div>
          <div class="edit-card">
            <div style="display:flex;justify-content:space-between;align-items:center;gap:4px;">
              <span class="insilico-lbl">Genetic Compensation (NMD)</span>
              <span class="pill ${toneCls(comp.level)}" style="font-size:11px;">${esc(comp.label)}</span>
            </div>
            <div style="font-size:12.5px;margin-top:5px;">${esc(comp.reason)}</div>
            <div style="font-size:11.5px;color:var(--muted);margin-top:4px;"><strong>Action:</strong> ${esc(comp.mitigation)}</div>
          </div>
          <div class="edit-card">
            <div style="display:flex;justify-content:space-between;align-items:center;gap:4px;">
              <span class="insilico-lbl">Embryonic Essentiality Risk</span>
              <span class="pill ${toneCls(ess.level)}" style="font-size:11px;">${esc(ess.label)}</span>
            </div>
            <div style="font-size:12.5px;margin-top:5px;">${esc(ess.signals.join(' · ') || 'No lethality flags detected')}</div>
            <div style="font-size:11.5px;color:var(--muted);margin-top:4px;"><strong>Plan:</strong> ${esc(ess.recommendation)}</div>
          </div>
        </div>

        <div class="table-wrap" style="margin-bottom:12px;">
          <table class="data-table" style="font-size:12.5px;">
            <thead><tr><th>Approach</th><th>Timeline</th><th>Fit</th><th>Best For</th><th>Key Caveat / Control</th></tr></thead>
            <tbody>
              ${matrix.map((r) => `
                <tr>
                  <td style="font-weight:600;white-space:nowrap;">${esc(r.method)}</td>
                  <td class="mono" style="white-space:nowrap;">${esc(r.timeline)}</td>
                  <td><span class="pill pill-${r.tone}" style="font-size:11px;">${esc(r.verdict)}</span></td>
                  <td>${esc(r.bestFor)}</td>
                  <td style="color:var(--muted);">${esc(r.caveat)}</td>
                </tr>
              `).join('')}
            </tbody>
          </table>
        </div>

        <div style="display:flex;flex-wrap:wrap;gap:8px;align-items:center;">
          <span class="insilico-lbl" style="margin-right:4px;">Suggested Zebrafish Reporters:</span>
          ${lines.map((l) => `<span class="id-chip" title="${esc(l.purpose)}"><span>${esc(l.key)}</span><code>${esc(l.line)}</code></span>`).join('')}
        </div>
      </div>
    </section>
  `;
}

function renderDevTimingSliderPanel() {
  const cur = computeDevStageMapping(state.devStagePct);
  const dc = state.data?.selectedZebrafish?.daniocell;
  let peakLabel = '';
  if (dc?.stages?.length && dc?.stageMean?.length) {
    let best = 0;
    dc.stageMean.forEach((v, i) => { if (v > dc.stageMean[best]) best = i; });
    peakLabel = `${dc.stages[best]} hpf`;
  }
  return `
    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">Developmental Timing Equivalent Slider</h2>
          <span class="panel-sub">Map human clinical onset to equivalent zebrafish (<em>hpf/dpf</em>) and mouse (<em>E#/P#</em>) stages${peakLabel ? ` · Daniocell peak: <strong>${esc(peakLabel)}</strong>` : ''}</span>
        </div>
      </div>
      <div class="panel-body">
        <input id="dev-stage-slider" type="range" min="0" max="100" step="1" value="${state.devStagePct}" style="width:100%;accent-color:var(--accent);cursor:pointer;" aria-label="Developmental timing slider" />
        <div style="display:flex;justify-content:space-between;font-size:11.5px;color:var(--muted);margin-top:2px;">
          ${DEV_STAGE_ANCHORS.map((a) => `<span>${esc(a.zf.split(' ')[0])}</span>`).join('')}
        </div>
        <div id="dev-stage-readout" style="display:grid;grid-template-columns:repeat(auto-fit,minmax(190px,1fr));gap:10px;margin-top:12px;">
          <div class="edit-card"><div class="insilico-lbl">Human Clinical Window</div><div style="font-size:13px;font-weight:700;margin-top:3px;">${esc(cur.human)}</div></div>
          <div class="edit-card"><div class="insilico-lbl" style="color:var(--accent);">Zebrafish Equivalent</div><div style="font-size:13px;font-weight:700;margin-top:3px;">${esc(cur.zf)}</div></div>
          <div class="edit-card"><div class="insilico-lbl" style="color:var(--amber);">Mouse Equivalent</div><div style="font-size:13px;font-weight:700;margin-top:3px;">${esc(cur.mouse)}</div></div>
        </div>
        <div id="dev-stage-note" style="font-size:12.5px;color:var(--muted);margin-top:8px;">${esc(cur.note)}</div>
      </div>
    </section>
  `;
}

// ─── Main Report Renderer ───
function renderWave1Panel() {
  const d = state.data;
  if (!d) return '';
  const z = d.selectedZebrafish;
  const zAln = getAlignmentFor(z);
  const zfs = d.zebrafishOrthologs || [];
  const hasOhnolog = zfs.length >= 2;
  const assays = mapHpoToConcreteAssays(state.patientPhenoRaw, d);
  const screen = computeScreenabilityScore(assays, Boolean(z?.daniocell), hasOhnolog);
  const hvki = computeHumanizeVsKnockIn({
    percId: Number(z?.orthology?.percId || 0),
    hasOhnolog,
    conserved: zAln?.verdict === 'conserved',
    knockInTier: state.knockInData?.zebrafish?.tier || '',
    cdsLengthBp: state.pcs2?.cdsLengthBp || 0,
  });
  const mz = computeMaternalZygoticStrategy(z?.daniocell, z?.expression?.calls || []);

  return `
    <section class="panel" style="margin-top:12px;">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">Assay Mapping, Screenability &amp; Strategy Routing</h2>
          <span class="panel-sub">HPO → concrete zebrafish assays · 96-well screenability · Humanize vs. knock-in · Maternal-zygotic${hasOhnolog ? ' · Dual-ohnolog single-guide' : ''}</span>
        </div>
        <span class="pill ${screen.score >= 75 ? 'pill-good' : screen.score >= 50 ? 'pill-info' : 'pill-neutral'}" style="font-size:11.5px;">Screenability: ${screen.score}/100 (${esc(screen.tier)})</span>
      </div>
      <div class="panel-body">
        <div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(260px,1fr));gap:10px;margin-bottom:10px;">
          <div style="padding:10px;border-radius:8px;border:1px solid var(--border);background:var(--surface);">
            <div style="display:flex;align-items:center;justify-content:space-between;margin-bottom:4px;">
              <strong style="font-size:13px;">Humanize vs. Knock-In</strong>
              <span class="pill pill-${esc(hvki.tone)}" style="font-size:11px;">${esc(hvki.strategy)}</span>
            </div>
            <div style="font-size:12px;color:var(--ink-2);">${esc(hvki.reason)}</div>
          </div>
          <div style="padding:10px;border-radius:8px;border:1px solid var(--border);background:var(--surface);">
            <div style="display:flex;align-items:center;justify-content:space-between;margin-bottom:4px;">
              <strong style="font-size:13px;">Maternal–Zygotic (MZ) Check</strong>
              <span class="pill pill-${esc(mz.tone)}" style="font-size:11px;">${esc(mz.maternalRisk)}</span>
            </div>
            <div style="font-size:12px;color:var(--ink-2);">${esc(mz.recommendation)}</div>
          </div>
          <div style="padding:10px;border-radius:8px;border:1px solid var(--border);background:var(--surface);">
            <div style="display:flex;align-items:center;justify-content:space-between;margin-bottom:4px;">
              <strong style="font-size:13px;">Drug-Screen Readiness</strong>
              <span class="pill ${screen.score >= 75 ? 'pill-good' : 'pill-neutral'}" style="font-size:11px;">${screen.score}/100</span>
            </div>
            <div style="font-size:12px;color:var(--ink-2);">${esc(screen.rationale)}</div>
          </div>
        </div>

        ${hasOhnolog ? `
          <div style="padding:10px;border-radius:8px;border:1px solid var(--border);background:var(--surface);margin-bottom:10px;">
            <strong style="font-size:13px;display:block;margin-bottom:5px;">Single-Guide Dual-Ohnolog Targeting (${esc(zfs[0]?.symbol)} + ${esc(zfs[1]?.symbol)})</strong>
            <div id="dual-ohnolog-slot">${renderDualOhnologInner()}</div>
          </div>` : ''}

        <div>
          <strong style="font-size:13px;display:block;margin-bottom:6px;">HPO → Concrete Zebrafish Assays (${assays.length} mapped)</strong>
          ${assays.length ? `
            <div class="table-wrap">
              <table class="data-table" style="font-size:12.5px;">
                <thead><tr><th>Domain</th><th>Assay</th><th>Stage</th><th>Primary Readout</th><th>Throughput</th><th>Protocol Ref</th></tr></thead>
                <tbody>
                  ${assays.map((a) => `
                    <tr>
                      <td><strong>${esc(a.domain)}</strong></td>
                      <td>${esc(a.assay)}</td>
                      <td class="mono" style="white-space:nowrap;">${esc(a.stage)}</td>
                      <td style="font-size:12px;">${esc(a.readout)}</td>
                      <td><span class="pill ${a.plateReadable ? 'pill-good' : 'pill-neutral'}" style="font-size:11px;">${esc(a.throughput)}</span></td>
                      <td style="font-size:11.5px;color:var(--muted);">${esc(a.protocol)}</td>
                    </tr>
                  `).join('')}
                </tbody>
              </table>
            </div>
          ` : `<div style="font-size:12.5px;color:var(--muted);">No curated assay matched yet — enter patient phenotypes above (e.g. <code>seizure</code>, <code>hearing</code>, <code>cardiomyopathy</code>, <code>retinal</code>, <code>ataxia</code>, <code>craniofacial</code>) to map directly to named zebrafish assays.</div>`}
        </div>

        <div style="margin-top:12px;padding-top:10px;border-top:1px solid var(--border);display:flex;align-items:center;justify-content:space-between;gap:8px;flex-wrap:wrap;">
          <div style="display:flex;align-items:center;gap:10px;flex-wrap:wrap;">
            <strong style="font-size:13px;">Zero-Key AI Design Prompt (BUDDY-style):</strong>
            <label style="font-size:12px;display:inline-flex;align-items:center;gap:4px;cursor:pointer;">
              <input type="checkbox" id="chk-ai-classroom-safe" ${state.aiClassroomSafe ? 'checked' : ''} />
              Classroom / Lab-Safe assays only
            </label>
          </div>
          <button type="button" class="btn btn-sm btn-primary" id="btn-copy-ai-prompt">Copy Structured AI Design Prompt</button>
        </div>

        <div style="margin-top:12px;padding-top:10px;border-top:1px solid var(--border);">
          <div style="display:flex;align-items:center;gap:8px;flex-wrap:wrap;margin-bottom:6px;">
            <strong style="font-size:13px;">Multi-Variant Comparison Matrix (Compound-Het / VUS Panel)</strong>
            <input type="text" id="multi-var-input" class="input input-mono" style="flex:1;min-width:220px;padding:4px 8px;font-size:12.5px;" placeholder="e.g. p.R175H, p.R248Q, p.R273H" value="${esc(state.multiVarRaw)}" />
            <button type="button" class="btn btn-sm" id="btn-multi-var-run">Compare</button>
          </div>
          ${(() => {
            if (!state.multiVarRaw.trim()) return `<div style="font-size:11.5px;color:var(--muted);">Enter 2–8 variants in <strong>${esc(d.human?.symbol || '')}</strong> separated by commas to compare conservation (ZF/MM), domain, and ClinVar side-by-side.</div>`;
            const rows = buildMultiVariantMatrix(state.multiVarRaw, d);
            const vTone = (v) => v === 'conserved' ? 'pill-good' : v === 'similar' ? 'pill-info' : v === 'divergent' ? 'pill-warn' : 'pill-neutral';
            return `<div class="table-wrap"><table class="data-table" style="font-size:12px;">
              <thead><tr><th>Variant</th><th>Domain</th><th>Zebrafish</th><th>ZF Motif</th><th>Mouse</th><th>MM Motif</th><th>ClinVar</th><th></th></tr></thead>
              <tbody>
                ${rows.map((r) => !r.valid
                  ? `<tr><td class="mono">${esc(r.raw)}</td><td colspan="7" style="color:var(--muted);">Could not parse protein variant</td></tr>`
                  : `<tr>
                      <td class="mono"><strong>${esc(r.label)}</strong></td>
                      <td style="font-size:11.5px;">${esc(r.domain)}</td>
                      <td><span class="pill ${vTone(r.zfVerdict)}" style="font-size:11px;">${esc(r.zfAa)}${r.zfPos || ''} · ${esc(r.zfVerdict)}</span></td>
                      <td class="mono">${r.zfFlank != null ? `${r.zfFlank}%` : '—'}</td>
                      <td><span class="pill ${vTone(r.mmVerdict)}" style="font-size:11px;">${esc(r.mmAa)}${r.mmPos || ''} · ${esc(r.mmVerdict)}</span></td>
                      <td class="mono">${r.mmFlank != null ? `${r.mmFlank}%` : '—'}</td>
                      <td style="font-size:11.5px;">${esc(r.clinvarSig)}</td>
                      <td><button type="button" class="btn btn-sm" style="font-size:11px;padding:1px 6px;" data-set-variant="${esc(r.label)}">Inspect →</button></td>
                    </tr>`
                ).join('')}
              </tbody>
            </table></div>`;
          })()}
        </div>
      </div>
    </section>
  `;
}

function renderGapFillInsightsPanel() {
  const d = state.data;
  if (!d) return '';
  const h = d.human || {};
  const z = d.selectedZebrafish;
  const m = d.selectedMouse;
  const zAln = getAlignmentFor(z);
  const mAln = getAlignmentFor(m);
  const conc = computePhenotypeConcordance(h.hpo?.items || [], z?.phenotypes?.items || [], m?.phenotypes?.items || [], m?.impc?.phenotypes || []);
  const suit = computeSuitabilityScore(d, zAln, mAln, conc, state.suitabilityWeights);
  const fb = computeFallbackOrganisms(d, conc, suit);

  const zfLit = crossRefAllelesWithLit(z?.alleles?.items || [], z?.literature?.items || []).filter((a) => a.litMatches?.length);
  const mmLit = crossRefAllelesWithLit(m?.alleles?.items || [], m?.literature?.items || []).filter((a) => a.litMatches?.length);
  const litHits = [...zfLit.slice(0, 4).map((a) => ({ sp: 'ZFIN', ...a })), ...mmLit.slice(0, 4).map((a) => ({ sp: 'MGI', ...a }))];

  const w = state.suitabilityWeights || DEFAULT_SUITABILITY_WEIGHTS;
  const sliderRow = (key, label) => `
    <label style="display:flex;align-items:center;gap:8px;font-size:12px;">
      <span style="width:105px;font-weight:600;">${label}</span>
      <input type="range" min="0" max="60" step="5" value="${Number(w[key] ?? DEFAULT_SUITABILITY_WEIGHTS[key])}" data-suit-weight="${key}" style="flex:1;" />
      <span class="mono" style="width:32px;text-align:right;">${suit.weights?.[key] ?? 0}%</span>
    </label>`;

  return `
    <section class="panel" style="margin-top:12px;">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">Model Feasibility, Alternatives &amp; Calibration</h2>
          <span class="panel-sub">Fallback organisms · Alleles × PubMed model-existence check · Adjustable suitability weights</span>
        </div>
      </div>
      <div class="panel-body" style="display:grid;grid-template-columns:repeat(auto-fit,minmax(270px,1fr));gap:12px;">
        <div style="padding:10px;border-radius:8px;border:1px solid var(--border);background:var(--surface);">
          <div style="display:flex;align-items:center;justify-content:space-between;margin-bottom:6px;">
            <strong style="font-size:12.5px;">Should you use fish or mouse at all?</strong>
            <span class="pill ${fb.bothWeak ? 'pill-warn' : 'pill-info'}" style="font-size:11px;">${fb.bothWeak ? 'Consider fallback' : 'Vertebrates viable'}</span>
          </div>
          ${fb.suggestions.map((s) => `
            <div style="margin-top:6px;padding:6px 8px;border-radius:6px;background:var(--surface-2);font-size:12.5px;">
              <strong>${esc(s.model)}</strong> <span class="pill pill-neutral" style="font-size:11px;">${esc(s.priority)}</span>
              <div style="color:var(--muted);font-size:11.5px;margin-top:2px;">${esc(s.reason)}</div>
            </div>
          `).join('')}
        </div>

        <div style="padding:10px;border-radius:8px;border:1px solid var(--border);background:var(--surface);">
          <div style="display:flex;align-items:center;justify-content:space-between;margin-bottom:6px;">
            <strong style="font-size:12.5px;">Already Made? (Curated Alleles)</strong>
            <span class="pill ${((z?.alleles?.total || 0) + (m?.alleles?.total || 0)) > 0 ? 'pill-good' : 'pill-neutral'}" style="font-size:11px;">${fmtNum(z?.alleles?.total || 0)} ZFIN · ${fmtNum(m?.alleles?.total || 0)} MGI</span>
          </div>
          ${(() => {
            const zTop = (z?.alleles?.items || []).slice(0, 4);
            const mTop = (m?.alleles?.items || []).slice(0, 4);
            if (!zTop.length && !mTop.length) {
              return `<div style="font-size:12.5px;color:var(--muted);">No curated alleles returned yet from ZFIN or MGI for <em>${esc(z?.symbol || '')}</em> / <em>${esc(m?.symbol || '')}</em>.</div>`;
            }
            const renderList = (label, list, total, sp) => list.length ? `
              <div style="margin-top:6px;">
                <div style="display:flex;align-items:center;justify-content:space-between;font-size:11.5px;color:var(--muted);margin-bottom:3px;">
                  <strong>${label} (${fmtNum(total)} curated)</strong>
                  <button type="button" class="btn btn-sm" style="padding:0 5px;font-size:11px;" data-jump-tab="${sp === 'mouse' ? 'mouse' : 'models'}">View all →</button>
                </div>
                <div style="display:flex;flex-wrap:wrap;gap:4px;">
                  ${list.map((a) => `<span class="pill pill-info" style="font-size:11.5px;" title="${esc(a.category || a.type || 'Curated allele')}">${sanitizeZfinHtml(a.symbol || a.name)}</span>`).join('')}
                </div>
              </div>` : '';
            return renderList('Zebrafish / ZFIN', zTop, z?.alleles?.total || zTop.length, 'zebrafish') +
                   renderList('Mouse / MGI', mTop, m?.alleles?.total || mTop.length, 'mouse') +
                   `<div style="font-size:11.5px;color:var(--muted);margin-top:6px;">Allele symbols sourced directly from Alliance (ZFIN/MGI) curated records — open the allele tabs for allele-specific references rather than gene-level PubMed matches.</div>`;
          })()}
        </div>

        <div style="padding:10px;border-radius:8px;border:1px solid var(--border);background:var(--surface);">
          <div style="display:flex;align-items:center;justify-content:space-between;margin-bottom:6px;">
            <strong style="font-size:12.5px;">Suitability Weights (ZF ${suit.zebrafish.total} · MM ${suit.mouse.total})</strong>
            <button type="button" id="btn-reset-suit-weights" class="btn btn-sm" style="font-size:11px;padding:1px 6px;">Reset</button>
          </div>
          <div style="display:flex;flex-direction:column;gap:5px;">
            ${sliderRow('seq', 'Conservation')}
            ${sliderRow('ortho', 'Orthology')}
            ${sliderRow('models', 'Alleles/Models')}
            ${sliderRow('conc', 'Concordance')}
            ${sliderRow('expr', 'Atlas Depth')}
          </div>
          <details style="margin-top:8px;font-size:11.5px;color:var(--muted);">
            <summary style="cursor:pointer;font-weight:600;color:var(--ink-2);">Calibration &amp; provenance</summary>
            <p style="margin:5px 0;">${esc(SUITABILITY_CALIBRATION_BENCHMARK.provenance)}</p>
            <ul style="margin:4px 0 0 14px;padding:0;">
              ${SUITABILITY_CALIBRATION_BENCHMARK.retrospectivePanel.map((r) => `<li><strong>${esc(r.gene)}:</strong> ${esc(r.outcome)} (${esc(r.expectedLeader)})</li>`).join('')}
            </ul>
          </details>
        </div>
      </div>
    </section>
  `;
}

function renderReport() {
  const d = state.data;
  if (!d) return;
  const h = d.human || {};
  const z = d.selectedZebrafish;
  const m = d.selectedMouse;
  const active = getModel();
  const db = modDbInfo(active);
  const g = h.gnomad || {};
  const saved = isBookmarked(h.symbol || active?.symbol || state.query);

  const wgdBanner = d.hasOhnologDuplication ? `
    <div class="wgd-banner" role="alert">
      <div class="wgd-text">
        <strong>Teleost Whole-Genome Duplication Alert:</strong> Human <code>${esc(h.symbol)}</code> maps to <strong>${d.zebrafishOrthologs.length} zebrafish ohnologs</strong> (Mouse has <strong>${d.mouseOrthologs?.length || 0}</strong>). Switch zebrafish ohnologs to compare conservation &amp; expression.
      </div>
      <div class="ohnolog-tabs">
        ${d.zebrafishOrthologs.map((o) => `
          <button type="button" class="ohnolog-btn ${o.symbol === z?.symbol ? 'active' : ''}" data-switch-zf="${esc(o.symbol || o.zfinId || o.ensemblId)}">
            ${esc(o.symbol || o.ensemblId)}${o.percId ? `<small>${Math.round(o.percId)}%</small>` : ''}
          </button>
        `).join('')}
      </div>
    </div>
  ` : '';

  const tabs = [
    ['overview', 'Overview', null],
    ['variant', 'Variant & Alignment', state.parsedVariant ? state.parsedVariant.label : null],
    ['clinical', 'Human Clinical', h.clinvar?.total ?? null],
    ['orthology', 'Orthology & Paralogs', (d.zebrafishOrthologs?.length || 0) + (d.mouseOrthologs?.length || 0)],
    ['models', 'Alleles & Models', active?.alleles?.total ?? null],
    ['expression', 'Expression Atlas', active?.expression?.total ?? null],
    ['network', 'Network & Pathways', active?.literature?.total ?? null],
  ];

  let bodyHTML = '';
  if (state.activeTab === 'overview') {
    bodyHTML = `
      ${renderComparisonCard()}
      ${renderStrategyWorkbenchPanel()}
      ${renderDevTimingSliderPanel()}
      ${renderAssayPlannerPanel()}
      ${renderF0GuidesPanel()}
      ${renderPcs2Panel()}
      ${renderClinvarConservationPanel()}
      ${renderFunctionalAnalysisPanel()}
      ${renderGapFillInsightsPanel()}
      ${renderWave1Panel()}
      ${renderOhnologDiffPanel()}
      ${renderGeneFamilyPanel()}
      ${renderHumanDiseaseSummaryPanel(true)}
      ${renderPhenotypeConcordancePanel()}
      ${renderIMPCPanel(true)}
      ${renderVariantPanel(true)}
      ${renderACMGPanel()}
      ${renderAlphaFoldPanel(false)}
      <div class="grid-3">
        ${renderGnomadPanel()}
        ${renderDiseasesPanel(6)}
      </div>
      ${renderDrugsPanel(true)}
      ${renderAllelesAndModelsPanel(true)}
      ${renderDaniocellPanel(true)}
      ${renderMouseDevPanel()}
      ${renderTissueCrosswalkPanel()}
      ${renderGTExAndHPAPanel(true)}
      ${renderExternalResourcesPanel()}
      ${renderProvenancePanel()}
    `;
  } else if (state.activeTab === 'variant') {
    bodyHTML = `${renderVariantPanel(false)}${renderACMGPanel()}${renderAlphaFoldPanel(true)}${renderClinVarPanel(20)}`;
  } else if (state.activeTab === 'clinical') {
    bodyHTML = `${renderHumanDiseaseSummaryPanel(false)}${renderACMGPanel()}${renderGenCCPanel()}${renderPhenotypeConcordancePanel()}<div class="grid-2">${renderGnomadPanel()}${renderDiseasesPanel(15)}</div>${renderHPOPanel()}${renderClinVarPanel(35)}`;
  } else if (state.activeTab === 'orthology') {
    bodyHTML = `${renderGeneFamilyPanel()}${renderOhnologDiffPanel()}${renderOrthologyPanel()}`;
  } else if (state.activeTab === 'models') {
    bodyHTML = `
      <nav class="section-jumpbar" aria-label="Models and design section navigation">
        <span class="jumpbar-lbl">Jump to:</span>
        <a class="jump-pill" href="#sec-strategy">Strategy</a>
        <a class="jump-pill" href="#sec-assays">Assays</a>
        <a class="jump-pill" href="#sec-f0">F0 gRNA</a>
        <a class="jump-pill" href="#sec-pcs2">pCS2+</a>
        <a class="jump-pill" href="#sec-atlas">Atlas</a>
        <a class="jump-pill" href="#sec-functional">Functional</a>
        <a class="jump-pill" href="#sec-phenotypes">Phenotypes</a>
        <a class="jump-pill" href="#sec-alleles">Alleles</a>
      </nav>
      <div id="sec-strategy" class="jump-anchor">${renderStrategyWorkbenchPanel()}${renderDevTimingSliderPanel()}</div>
      <div id="sec-assays" class="jump-anchor">${renderAssayPlannerPanel()}</div>
      <div id="sec-f0" class="jump-anchor">${renderF0GuidesPanel()}</div>
      <div id="sec-pcs2" class="jump-anchor">${renderPcs2Panel()}</div>
      <div id="sec-atlas" class="jump-anchor">${renderClinvarConservationPanel()}</div>
      <div id="sec-functional" class="jump-anchor">${renderFunctionalAnalysisPanel()}</div>
      <div id="sec-phenotypes" class="jump-anchor">${renderPhenotypeConcordancePanel()}${renderIMPCPanel(false)}</div>
      <div id="sec-alleles" class="jump-anchor">${renderPartnerModelsPanel()}${renderAllelesAndModelsPanel(false)}</div>
    `;
  } else if (state.activeTab === 'expression') {
    bodyHTML = `${renderDevTimingSliderPanel()}${renderOhnologDiffPanel()}${renderTissueCrosswalkPanel()}${renderDaniocellPanel(false)}${renderMouseDevPanel()}${renderExpressionPanel()}${renderGTExAndHPAPanel(false)}`;
  } else if (state.activeTab === 'network') {
    bodyHTML = `${renderPartnerModelsPanel()}${renderDrugsPanel(false)}${renderReactomePanel()}${renderNetworkAndLitPanel()}`;
  }

  $('report-root').innerHTML = `
    <header class="gene-header">
      <div class="gene-header-top">
        <div style="min-width:0;flex:1;">
          <div class="gene-title-row">
            <h1 class="gene-h1">${esc(h.symbol || state.query)}</h1>
            ${z?.symbol ? `<span class="gene-arrow">↔</span><span class="gene-zf-title" style="color:#0891b2;">${esc(z.symbol)}</span>` : ''}
            ${m?.symbol ? `<span class="gene-arrow">·</span><span class="gene-zf-title" style="color:#ea580c;">${esc(m.symbol)}</span>` : ''}
            ${d.hasOhnologDuplication ? `<span class="pill pill-warn">${d.zebrafishOrthologs.length} zebrafish ohnologs</span>` : ''}
          </div>
          <div class="gene-fullname" style="margin-bottom:0;">${esc(h.name || active?.name || '')}</div>
        </div>
        <div class="gene-header-actions">
          <button type="button" id="bookmark-gene-btn" class="btn ${saved ? 'btn-primary' : ''}">
            <svg width="14" height="14" viewBox="0 0 24 24" fill="${saved ? 'currentColor' : 'none'}" stroke="currentColor" stroke-width="2"><path d="M19 21l-7-5-7 5V5a2 2 0 0 1 2-2h10a2 2 0 0 1 2 2z"/></svg>
            ${saved ? 'Saved in Panel' : 'Save to Panel'}
          </button>
          <button type="button" id="share-inline-btn" class="btn">Share Link</button>
          <button type="button" id="citations-inline-btn" class="btn">Cite / Methods</button>
          <button type="button" id="casenote-inline-btn" class="btn">Case-Note PDF</button>
          <button type="button" id="copy-md-inline" class="btn">Copy Summary</button>
        </div>
      </div>
      <div class="id-chips" style="margin-top:12px;width:100%;">
        ${h.hgncId ? `<a class="id-chip" href="https://www.genenames.org/data/gene-symbol-report/#!/hgnc_id/${encodeURIComponent(h.hgncId)}" target="_blank" rel="noopener"><span>HGNC</span>${esc(h.hgncId.replace(/^HGNC:/, ''))}</a>` : ''}
        ${h.omimGeneId ? `<a class="id-chip" href="https://omim.org/entry/${encodeURIComponent(h.omimGeneId)}" target="_blank" rel="noopener"><span>OMIM</span>${esc(h.omimGeneId)}</a>` : ''}
        ${h.maneSelect?.refseqId ? `<a class="id-chip" href="https://www.ensembl.org/Homo_sapiens/Transcript/Summary?t=${encodeURIComponent(h.maneSelect.transcriptBaseId)}" target="_blank" rel="noopener" title="${esc(`${h.maneSelect.transcriptId} · ${h.maneSelect.proteinLength || '?'} aa · ${h.maneSelect.exonCount || '?'} exons`)}"><span>MANE</span>${esc(h.maneSelect.refseqId)}</a>` : ''}
        ${z?.zfinId ? `<a class="id-chip" href="https://zfin.org/${encodeURIComponent(z.zfinId.replace(/^ZFIN:/, ''))}" target="_blank" rel="noopener"><span>ZFIN</span>${esc(z.zfinId.replace(/^ZFIN:/, ''))}</a>` : ''}
        ${m?.mgiId ? `<a class="id-chip" href="https://www.informatics.jax.org/marker/${encodeURIComponent(m.mgiId)}" target="_blank" rel="noopener"><span>MGI</span>${esc(m.mgiId)}</a>` : ''}
        ${h.chromosome ? `<span class="id-chip"><span>Human</span>chr${esc(h.chromosome)}</span>` : ''}
        ${z?.chromosome ? `<span class="id-chip"><span>Fish</span>chr${esc(z.chromosome)}</span>` : ''}
        ${m?.chromosome ? `<span class="id-chip"><span>Mouse</span>chr${esc(m.chromosome)}</span>` : ''}
      </div>
      ${h.summary || active?.summary ? `<div class="gene-summary">${esc(h.summary || active.summary)}</div>` : ''}
      ${wgdBanner}
    </header>

    <div class="species-bar">
      <div style="font-size:13px;color:var(--muted);font-weight:600;text-transform:uppercase;letter-spacing:0.04em;">Active Deep-Dive Model:</div>
      ${renderInlineSpeciesSwitch()}
    </div>

    ${(() => {
      const ptTerms = parsePatientTerms(state.patientPhenoRaw);
      let summaryHTML = '';
      if (ptTerms.length) {
        const hpoN = (d.human?.hpo?.items || []).filter((p) => textMatchesPatient(p.label, ptTerms)).length;
        const zfN = (d.selectedZebrafish?.phenotypes?.items || []).filter((p) => textMatchesPatient(p.statement, ptTerms)).length;
        const mmN = (d.selectedMouse?.phenotypes?.items || []).filter((p) => textMatchesPatient(p.statement, ptTerms)).length;
        const impcN = (d.selectedMouse?.impc?.phenotypes || []).filter((p) => textMatchesPatient(p.mpTerm, ptTerms)).length;
        const disN = (d.human?.diseases?.rows || []).filter((r) => textMatchesPatient(r.name, ptTerms)).length
          + (d.human?.omimDiseases || []).filter((r) => textMatchesPatient(r.name || r.title, ptTerms)).length
          + (d.human?.orphadata?.disorders || []).filter((r) => textMatchesPatient(r.name, ptTerms)).length
          + (d.human?.gencc?.assertions || []).filter((r) => textMatchesPatient(r.diseaseTitle || r.disease, ptTerms)).length
          + (d.human?.panelApp?.panels || []).filter((r) => textMatchesPatient(r.name, ptTerms)).length;
        const totalN = hpoN + zfN + mmN + impcN + disN;
        const jumpPill = (label, n, tab, sp) => n > 0
          ? `<button type="button" class="pill pill-good" style="cursor:pointer;border:none;font-size:11.5px;" data-pt-jump="${tab}" ${sp ? `data-pt-sp="${sp}"` : ''}>${label}: ${n}</button>`
          : '';
        summaryHTML = `
          <div style="width:100%;display:flex;align-items:center;gap:6px;flex-wrap:wrap;margin-top:6px;font-size:12.5px;">
            ${totalN > 0
              ? `<span style="color:var(--emerald);font-weight:700;">✓ ${totalN} match${totalN === 1 ? '' : 'es'}:</span>
                 ${jumpPill('HPO', hpoN, 'disease', '')}
                 ${jumpPill('ZFIN', zfN, 'models', 'zebrafish')}
                 ${jumpPill('MGI', mmN, 'models', 'mouse')}
                 ${jumpPill('IMPC', impcN, 'models', 'mouse')}
                 ${jumpPill('Disease', disN, 'disease', '')}`
              : `<span class="pill pill-warn" style="font-size:11.5px;">0 direct matches for "${esc(ptTerms.join(', '))}"</span>`}
            <button type="button" id="patient-hpo-reverse" class="btn btn-sm" style="margin-left:auto;font-size:11.5px;padding:2px 8px;">Find other genes matching these phenotypes →</button>
          </div>
        `;
      }
      const singleConc = computeSingleGeneHpoConcordance(state.patientPhenoRaw, state.data);
      const hpoSuggestions = (h.hpo?.items || []).slice(0, 8).map((x) => x.name || x.term || '').filter(Boolean);
      const snapBanner = state.frozenSnapshot ? `
        <div style="margin-bottom:8px;padding:7px 12px;border-radius:8px;background:#eff6ff;border:1px solid #93c5fd;font-size:12.5px;display:flex;align-items:center;justify-content:space-between;gap:8px;flex-wrap:wrap;">
          <span><strong>Frozen Snapshot:</strong> <code class="mono">${esc(state.frozenSnapshot.id)}</code> · Pinned ${esc((state.frozenSnapshot.frozenAt || '').slice(0, 19).replace('T', ' '))} UTC · ${esc(state.frozenSnapshot.pinnedSources?.zebrafishAssembly || 'GRCz12tu')} / ${esc(state.frozenSnapshot.pinnedSources?.mouseAssembly || 'GRCm39')}</span>
          <button type="button" class="btn btn-sm" id="btn-download-snapshot-json" style="font-size:11.5px;padding:2px 8px;">Download JSON Backup</button>
        </div>` : '';
      const vn = state.variantNotice;
      const vnBanner = vn ? `
        <div style="margin-bottom:8px;padding:9px 12px;border-radius:8px;background:${vn.proteinVariant ? '#f0fdf4' : vn.isNonCoding ? '#fffbeb' : '#fef2f2'};border:1px solid ${vn.proteinVariant ? '#86efac' : vn.isNonCoding ? '#fcd34d' : '#fca5a5'};font-size:13px;">
          <div style="display:flex;align-items:center;justify-content:space-between;gap:8px;flex-wrap:wrap;">
            <strong>${vn.resolving ? 'Resolving variant…' : vn.proteinVariant ? 'Variant Normalized' : vn.isNonCoding ? 'Non-Coding / Splice Variant — Not a Residue Swap' : 'Variant Input Notice'}</strong>
            <span class="pill ${vn.proteinVariant ? 'pill-good' : vn.isNonCoding ? 'pill-warn' : 'pill-bad'}" style="font-size:11.5px;">${esc(vn.kind || 'notice')}${vn.source ? ` · ${esc(vn.source)}` : ''}</span>
          </div>
          <div style="margin-top:4px;font-size:12.5px;">${esc(vn.message || '')}</div>
          ${Array.isArray(vn.recommendedAssays) && vn.recommendedAssays.length && !vn.proteinVariant ? `
            <div style="margin-top:6px;display:grid;grid-template-columns:repeat(auto-fit,minmax(220px,1fr));gap:6px;">
              ${vn.recommendedAssays.map((a) => `<div style="padding:5px 8px;border-radius:5px;background:rgba(255,255,255,0.7);border:1px solid var(--border);font-size:12px;"><strong>${esc(a.tool)}</strong><div style="color:var(--muted);font-size:11.5px;">${esc(a.rationale)}</div></div>`).join('')}
            </div>` : ''}
        </div>` : '';
      return `
        ${snapBanner}
        ${vnBanner}
        <div class="patient-hpo-bar" style="flex-wrap:wrap;">
          <span class="clinical-strip-lbl">Patient Features:</span>
          <input id="patient-hpo-input" class="input" style="flex:1;min-width:210px;padding:5px 10px;font-size:13px;" type="text" value="${esc(state.patientPhenoRaw)}" placeholder="Highlight &amp; score HPO terms (e.g. seizure, hearing, ataxia)" aria-label="Patient phenotypes to highlight" />
          <button type="button" id="patient-hpo-apply" class="btn btn-sm btn-primary">Match</button>
          ${singleConc.score !== null ? `<span class="pill ${singleConc.score >= 60 ? 'pill-good' : singleConc.score >= 30 ? 'pill-info' : 'pill-warn'}" style="font-size:11.5px;">Score ${singleConc.score}%</span>` : ''}
          ${ptTerms.length ? `<button type="button" id="patient-hpo-clear" class="btn btn-sm">Clear</button>` : ''}
          <button type="button" id="btn-export-phenopacket" class="btn btn-sm" style="font-size:11.5px;padding:3px 8px;" title="Export GA4GH Phenopacket v2 JSON">Export Phenopacket</button>
          <label class="btn btn-sm" style="font-size:11.5px;padding:3px 8px;cursor:pointer;" title="Import GA4GH Phenopacket v2 JSON">Import Phenopacket<input type="file" id="input-import-phenopacket" accept=".json,application/json" style="display:none;" /></label>
          <button type="button" id="btn-freeze-snapshot" class="btn btn-sm" style="font-size:11.5px;padding:3px 8px;" title="Pin current report data &amp; source versions to a citable snapshot">Freeze Snapshot</button>
          ${hpoSuggestions.length ? `<div style="width:100%;display:flex;gap:4px;flex-wrap:wrap;align-items:center;margin-top:4px;">
            <span style="font-size:11.5px;color:var(--muted);">Quick HPO picker:</span>
            ${hpoSuggestions.map((lbl) => `<button type="button" class="btn btn-sm" style="font-size:11.5px;padding:1px 6px;" data-add-hpo="${esc(lbl)}">+ ${esc(lbl)}</button>`).join('')}
          </div>` : ''}
          ${summaryHTML}
        </div>
      `;
    })()}

    <nav class="section-tabs" aria-label="Report sections">
      ${tabs.map(([id, label, count]) => `
        <button type="button" class="tab-btn ${state.activeTab === id ? 'active' : ''}" data-tab="${id}">
          <span>${esc(label)}</span>
          ${count !== null && count !== undefined ? `<span class="tab-count">${typeof count === 'number' ? fmtNum(count) : esc(count)}</span>` : ''}
        </button>
      `).join('')}
    </nav>

    <div id="tab-content">${bodyHTML}</div>
  `;

  $('report-root').classList.remove('hidden');
  bindReportEvents();
  if (state.af3dOpen && state.activeTab === 'variant') {
    mountAlphaFold3D();
  }
}

function bindReportEvents() {
  const root = $('report-root');

  const rerenderKeepScroll = () => {
    const y = window.scrollY;
    renderReport();
    window.scrollTo({ top: y, behavior: 'instant' });
    requestAnimationFrame(() => window.scrollTo({ top: y, behavior: 'instant' }));
  };

  root.querySelectorAll('[data-af3d-toggle]').forEach((btn) => {
    btn.addEventListener('click', () => {
      state.af3dOpen = btn.dataset.af3dToggle === '1';
      rerenderKeepScroll();
    });
  });
  root.querySelectorAll('[data-af3d-color]').forEach((btn) => {
    btn.addEventListener('click', () => {
      state.af3dColorMode = btn.dataset.af3dColor;
      state.af3dSuperpose = false;
      rerenderKeepScroll();
    });
  });
  root.querySelectorAll('[data-af3d-superpose]').forEach((btn) => {
    btn.addEventListener('click', () => {
      state.af3dSuperpose = !state.af3dSuperpose;
      if (!state.af3dSuperpose) state.af3dDivergenceColor = false;
      state.af3dRmsd = null;
      rerenderKeepScroll();
    });
  });
  root.querySelectorAll('[data-af3d-divergence]').forEach((btn) => {
    btn.addEventListener('click', () => {
      state.af3dDivergenceColor = !state.af3dDivergenceColor;
      rerenderKeepScroll();
    });
  });
  root.querySelector('#chk-ai-classroom-safe')?.addEventListener('change', (e) => {
    state.aiClassroomSafe = Boolean(e.target.checked);
  });
  root.querySelector('#btn-copy-ai-prompt')?.addEventListener('click', async (e) => {
    const btn = e.currentTarget;
    if (!state.data) return;
    const prompt = buildStructuredAiPrompt({
      data: state.data,
      parsedVariant: state.parsedVariant,
      f0Guides: state.f0Guides,
      knockIn: state.knockInData,
      pcs2: state.pcs2,
      mavedb: state.mavedb,
      assays: mapHpoToConcreteAssays(state.patientPhenoRaw, state.data),
      classroomSafe: state.aiClassroomSafe,
    });
    try {
      await navigator.clipboard.writeText(prompt);
      const orig = btn.textContent;
      btn.textContent = 'Copied!';
      setTimeout(() => { btn.textContent = orig; }, 1800);
      if (typeof toast === 'function') toast('Structured AI design prompt copied to clipboard');
    } catch {
      const ta = document.createElement('textarea');
      ta.value = prompt;
      document.body.appendChild(ta);
      ta.select();
      document.execCommand('copy');
      document.body.removeChild(ta);
      const orig = btn.textContent;
      btn.textContent = 'Copied!';
      setTimeout(() => { btn.textContent = orig; }, 1800);
      if (typeof toast === 'function') toast('Structured AI design prompt copied to clipboard');
    }
  });
  const runMultiVar = () => {
    const inp = root.querySelector('#multi-var-input');
    if (!inp) return;
    state.multiVarRaw = inp.value;
    rerenderKeepScroll();
  };
  root.querySelector('#btn-multi-var-run')?.addEventListener('click', runMultiVar);
  root.querySelector('#multi-var-input')?.addEventListener('keydown', (e) => {
    if (e.key === 'Enter') {
      e.preventDefault();
      runMultiVar();
    }
  });
  root.querySelectorAll('[data-af3d-overlay]').forEach((btn) => {
    btn.addEventListener('click', () => {
      state.af3dShowOverlay = !state.af3dShowOverlay;
      rerenderKeepScroll();
    });
  });
  root.querySelectorAll('[data-af3d-spin]').forEach((btn) => {
    btn.addEventListener('click', () => {
      state.af3dSpin = !state.af3dSpin;
      if (af3dViewerInstance) {
        af3dViewerInstance.spin(state.af3dSpin);
        af3dViewerInstance.render();
      }
      btn.classList.toggle('active', state.af3dSpin);
    });
  });
  root.querySelectorAll('[data-af3d-zoom]').forEach((btn) => {
    btn.addEventListener('click', () => {
      const pos = state.parsedVariant?.pos;
      if (af3dViewerInstance && pos) {
        af3dViewerInstance.zoomTo({ resi: pos }, 400);
        af3dViewerInstance.zoom(0.55, 400);
        af3dViewerInstance.render();
      }
    });
  });

  root.querySelector('#bookmark-gene-btn')?.addEventListener('click', toggleBookmark);
  root.querySelector('#share-inline-btn')?.addEventListener('click', copyShareLink);
  root.querySelector('#citations-inline-btn')?.addEventListener('click', openMethodsCitationsModal);
  root.querySelector('#casenote-inline-btn')?.addEventListener('click', openCaseNoteModal);
  root.querySelector('#copy-md-inline')?.addEventListener('click', copyMarkdown);
  root.querySelector('#patient-hpo-clear')?.addEventListener('click', () => {
    state.patientPhenoRaw = '';
    syncURL();
    renderReport();
  });
  root.querySelectorAll('[data-add-hpo]').forEach((btn) => {
    btn.addEventListener('click', () => {
      const lbl = btn.dataset.addHpo || '';
      if (!lbl) return;
      const cur = parsePatientTerms(state.patientPhenoRaw);
      if (!cur.some((t) => t.toLowerCase() === lbl.toLowerCase())) {
        state.patientPhenoRaw = cur.length ? `${state.patientPhenoRaw.trim().replace(/,\s*$/, '')}, ${lbl}` : lbl;
        syncURL();
        renderReport();
      }
    });
  });
  root.querySelectorAll('[data-jump-tab]').forEach((btn) => {
    btn.addEventListener('click', () => {
      const target = btn.dataset.jumpTab;
      if (target === 'mouse') { state.activeSpecies = 'mouse'; state.activeTab = 'models'; }
      else if (target) state.activeTab = target;
      renderReport();
    });
  });
  root.querySelector('#btn-export-phenopacket')?.addEventListener('click', () => {
    if (!state.data) return;
    const pkt = buildPhenopacketJson(state.data, state.patientPhenoRaw, state.parsedVariant, state.parsedVariant2);
    const blob = new Blob([JSON.stringify(pkt, null, 2)], { type: 'application/json;charset=utf-8' });
    const a = document.createElement('a');
    a.href = URL.createObjectURL(blob);
    a.download = `${pkt.id}.phenopacket.json`;
    a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 1500);
  });
  root.querySelector('#input-import-phenopacket')?.addEventListener('change', async (e) => {
    const file = e.target.files?.[0];
    if (!file) return;
    try {
      const txt = await file.text();
      const parsed = parsePhenopacketJson(txt);
      state.patientPhenoRaw = parsed.hpoRaw || state.patientPhenoRaw;
      if (parsed.variant1) { state.variantRaw = parsed.variant1; if ($('variant-input')) $('variant-input').value = parsed.variant1; }
      if (parsed.variant2) { state.variant2Raw = parsed.variant2; }
      if (parsed.gene && parsed.gene.toUpperCase() !== (state.data?.human?.symbol || '').toUpperCase()) {
        if ($('gene-input')) $('gene-input').value = parsed.gene;
        loadGene(parsed.gene, parsed.variant1 || '');
      } else {
        resolveVariantInputIfNeeded(state.variantRaw, 1);
        syncURL();
        renderReport();
      }
    } catch (err) {
      alert(`Could not import Phenopacket JSON: ${err.message || err}`);
    }
  });
  root.querySelector('#btn-freeze-snapshot')?.addEventListener('click', async (e) => {
    if (!state.data) return;
    const btn = e.currentTarget;
    btn.disabled = true;
    btn.textContent = 'Freezing…';
    try {
      const res = await fetch('/api/snapshot', {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({
          query: state.query,
          variantRaw: state.variantRaw,
          variant2Raw: state.variant2Raw,
          patientPhenoRaw: state.patientPhenoRaw,
          suitabilityWeights: state.suitabilityWeights,
          data: state.data,
        }),
      });
      if (!res.ok) throw new Error(`HTTP ${res.status}`);
      const snap = await res.json();
      state.frozenSnapshot = snap;
      const shareUrl = `${window.location.origin}/?snap=${snap.id}`;
      try { await navigator.clipboard.writeText(shareUrl); } catch { /* ignore */ }
      try { history.replaceState(null, '', `/?snap=${snap.id}`); } catch { /* ignore */ }
      renderReport();
    } catch (err) {
      btn.disabled = false;
      btn.textContent = 'Freeze Snapshot';
      alert(`Snapshot failed: ${err.message || err}`);
    }
  });
  root.querySelector('#btn-download-snapshot-json')?.addEventListener('click', () => {
    if (!state.data) return;
    const out = { ...(state.frozenSnapshot || { frozenAt: new Date().toISOString() }), payload: { query: state.query, variantRaw: state.variantRaw, variant2Raw: state.variant2Raw, patientPhenoRaw: state.patientPhenoRaw, suitabilityWeights: state.suitabilityWeights, data: state.data } };
    const blob = new Blob([JSON.stringify(out, null, 2)], { type: 'application/json;charset=utf-8' });
    const a = document.createElement('a');
    a.href = URL.createObjectURL(blob);
    a.download = `tailfinbase_snapshot_${state.frozenSnapshot?.id || state.data.human?.symbol || 'report'}.json`;
    a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 1500);
  });
  root.querySelectorAll('[data-suit-weight]').forEach((sl) => {
    sl.addEventListener('change', (e) => {
      const k = e.target.dataset.suitWeight;
      const v = Number(e.target.value);
      state.suitabilityWeights = { ...state.suitabilityWeights, [k]: v };
      try { localStorage.setItem('tfb_suit_weights', JSON.stringify(state.suitabilityWeights)); } catch { /* ignore */ }
      renderReport();
    });
  });
  root.querySelector('#btn-reset-suit-weights')?.addEventListener('click', () => {
    state.suitabilityWeights = { ...DEFAULT_SUITABILITY_WEIGHTS };
    try { localStorage.removeItem('tfb_suit_weights'); } catch { /* ignore */ }
    renderReport();
  });
  const applyPatientFeatures = () => {
    const inp = root.querySelector('#patient-hpo-input');
    if (inp) state.patientPhenoRaw = inp.value;
    syncURL();
    renderReport();
  };
  root.querySelector('#patient-hpo-apply')?.addEventListener('click', applyPatientFeatures);
  root.querySelector('#patient-hpo-input')?.addEventListener('keydown', (e) => {
    if (e.key === 'Enter') { e.preventDefault(); applyPatientFeatures(); }
  });
  root.querySelectorAll('[data-pt-jump]').forEach((btn) => {
    btn.addEventListener('click', () => {
      const tab = btn.dataset.ptJump;
      const sp = btn.dataset.ptSp;
      if (sp === 'zebrafish' || sp === 'mouse') state.activeSpecies = sp;
      if (tab) state.activeTab = tab;
      renderReport();
    });
  });
  root.querySelector('#patient-hpo-reverse')?.addEventListener('click', () => {
    state.hpoSearchQuery = state.patientPhenoRaw.trim();
    openBatchView();
    const hpoBtn = document.getElementById('hpo-search-btn');
    if (state.hpoSearchQuery && hpoBtn) hpoBtn.click();
  });
  let ptTimer = null;
  root.querySelector('#patient-hpo-input')?.addEventListener('input', (e) => {
    state.patientPhenoRaw = e.target.value;
    syncURL();
    const pos = e.target.selectionStart;
    clearTimeout(ptTimer);
    ptTimer = setTimeout(() => {
      renderReport();
      const inp = root.querySelector('#patient-hpo-input');
      inp?.focus();
      try { inp?.setSelectionRange(pos, pos); } catch {}
    }, 320);
  });

  // Developmental timing equivalent slider (live update without full re-render)
  root.querySelector('#dev-stage-slider')?.addEventListener('input', (e) => {
    state.devStagePct = Number(e.target.value);
    const cur = computeDevStageMapping(state.devStagePct);
    const rd = root.querySelector('#dev-stage-readout');
    if (rd) {
      rd.innerHTML = `
        <div class="edit-card"><div class="insilico-lbl">Human Clinical Window</div><div style="font-size:13px;font-weight:700;margin-top:3px;">${esc(cur.human)}</div></div>
        <div class="edit-card"><div class="insilico-lbl" style="color:var(--accent);">Zebrafish Equivalent</div><div style="font-size:13px;font-weight:700;margin-top:3px;">${esc(cur.zf)}</div></div>
        <div class="edit-card"><div class="insilico-lbl" style="color:var(--amber);">Mouse Equivalent</div><div style="font-size:13px;font-weight:700;margin-top:3px;">${esc(cur.mouse)}</div></div>
      `;
    }
    const nt = root.querySelector('#dev-stage-note');
    if (nt) nt.textContent = cur.note;
  });

  root.querySelectorAll('[data-tab]').forEach((btn) => {
    btn.addEventListener('click', () => { state.activeTab = btn.dataset.tab; renderReport(); });
  });

  root.querySelectorAll('[data-goto-tab]').forEach((btn) => {
    btn.addEventListener('click', () => {
      state.activeTab = btn.dataset.gotoTab;
      renderReport();
      window.scrollTo({ top: 180, behavior: 'smooth' });
    });
  });

  root.querySelectorAll('[data-open-af3d]').forEach((btn) => {
    btn.addEventListener('click', () => {
      state.activeTab = 'variant';
      state.af3dOpen = true;
      renderReport();
      requestAnimationFrame(() => {
        root.querySelector('.af3d-shell')?.scrollIntoView({ behavior: 'smooth', block: 'center' });
      });
    });
  });

  root.querySelectorAll('[data-set-species]').forEach((btn) => {
    btn.addEventListener('click', () => {
      state.activeSpecies = btn.dataset.setSpecies;
      state.alleleFilter = 'all';
      state.alleleSearch = '';
      state.phenoSearch = '';
      state.exprFilter = '';
      syncURL();
      renderReport();
      ensurePartnerModels();
    });
  });

  root.querySelectorAll('[data-switch-zf]').forEach((btn) => {
    btn.addEventListener('click', () => {
      state.activeSpecies = 'zebrafish';
      loadGene(state.data?.human?.symbol || state.query, state.variantRaw, btn.dataset.switchZf, true, state.data?.selectedMouse?.symbol || '');
    });
  });

  root.querySelectorAll('[data-jump-gene]').forEach((el) => {
    el.addEventListener('click', () => {
      loadGene(el.dataset.jumpGene, '', '', false);
      window.scrollTo({ top: 0, behavior: 'smooth' });
    });
  });

  root.querySelector('#moi-override-select')?.addEventListener('change', (e) => {
    state.moiOverride = e.target.value;
    renderReport();
  });

  root.querySelector('#inline-variant-form')?.addEventListener('submit', (e) => {
    e.preventDefault();
    const val = root.querySelector('#inline-variant-input').value.trim();
    const val2 = root.querySelector('#inline-variant2-input')?.value.trim() || '';
    state.variantRaw = val;
    state.parsedVariant = parseProteinVariant(val);
    state.variant2Raw = val2;
    state.parsedVariant2 = parseProteinVariant(val2);
    state.pdbProx = null;
    $('topbar-variant-input').value = val;
    syncURL();
    renderReport();
    ensureVariantScores();
    ensureBaseEditing();
    ensureGenotyping();
    ensurePrimers();
    ensureExonContext();
    ensureVariantLit();
  });

  root.querySelectorAll('[data-set-variant]').forEach((el) => {
    el.addEventListener('click', (e) => {
      e.stopPropagation();
      const v = el.dataset.setVariant;
      state.variantRaw = v;
      state.parsedVariant = parseProteinVariant(v);
      state.pdbProx = null;
      $('topbar-variant-input').value = v;
      state.activeTab = 'variant';
      syncURL();
      renderReport();
      ensureVariantScores();
      ensureBaseEditing();
      window.scrollTo({ top: 180, behavior: 'smooth' });
    });
  });

  root.querySelectorAll('.lollipop').forEach((el) => {
    el.addEventListener('click', () => {
      const v = el.dataset.var || el.dataset.pos;
      state.variantRaw = v;
      state.parsedVariant = parseProteinVariant(v);
      state.pdbProx = null;
      $('topbar-variant-input').value = v;
      syncURL();
      renderReport();
      ensureVariantScores();
      ensureBaseEditing();
    });
  });

  root.querySelectorAll('[data-align-pos]').forEach((el) => {
    el.addEventListener('click', () => {
      const pos = el.dataset.alignPos;
      state.variantRaw = pos;
      state.parsedVariant = parseProteinVariant(pos);
      state.pdbProx = null;
      $('topbar-variant-input').value = pos;
      syncURL();
      renderReport();
      ensureBaseEditing();
    });
  });

  root.querySelectorAll('[data-allele-filter]').forEach((btn) => {
    btn.addEventListener('click', () => { state.alleleFilter = btn.dataset.alleleFilter; renderReport(); });
  });
  root.querySelector('#allele-search-input')?.addEventListener('input', (e) => {
    state.alleleSearch = e.target.value;
    const pos = e.target.selectionStart;
    renderReport();
    const inp = root.querySelector('#allele-search-input');
    inp?.focus();
    inp?.setSelectionRange(pos, pos);
  });
  root.querySelector('#pheno-search-input')?.addEventListener('input', (e) => {
    state.phenoSearch = e.target.value;
    const pos = e.target.selectionStart;
    renderReport();
    const inp = root.querySelector('#pheno-search-input');
    inp?.focus();
    inp?.setSelectionRange(pos, pos);
  });
  root.querySelectorAll('[data-clinvar-filter]').forEach((btn) => {
    btn.addEventListener('click', () => { state.clinvarFilter = btn.dataset.clinvarFilter; renderReport(); });
  });
  root.querySelector('#expr-search-input')?.addEventListener('input', (e) => {
    state.exprFilter = e.target.value;
    const pos = e.target.selectionStart;
    renderReport();
    const inp = root.querySelector('#expr-search-input');
    inp?.focus();
    inp?.setSelectionRange(pos, pos);
  });
}

// ─── Export Actions ───
async function copyMarkdown() {
  if (!state.data) return;
  const md = formatMarkdownReport(
    state.data,
    state.parsedVariant,
    getAlignmentFor(state.data.selectedZebrafish),
    getAlignmentFor(state.data.selectedMouse)
  );
  try {
    await navigator.clipboard.writeText(md);
    showToast('Copied comparative Markdown summary');
  } catch {
    showToast('Could not access clipboard');
  }
}

function downloadJSON() {
  if (!state.data) return;
  const blob = new Blob([JSON.stringify(state.data, null, 2)], { type: 'application/json' });
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob);
  a.download = `tailfinbase_${state.data.human?.symbol || state.query}.json`;
  a.click();
  URL.revokeObjectURL(a.href);
  showToast('Downloaded full JSON report');
}

// ─── Batch Gene-List Candidate Triage Mode ───
function openBatchView() {
  $('hero-view').classList.add('hidden');
  $('workspace-view').classList.add('hidden');
  $('topbar-search-form').classList.remove('hidden');
  $('export-toggle').classList.add('hidden');
  $('batch-view').classList.remove('hidden');
  document.title = 'Batch Gene Triage — TailFinBase';
  renderBatchView();
}

function renderBatchView() {
  const el = $('batch-view');
  if (!el) return;
  const rows = state.batchRows.map((r) => {
    if (r.error) return r;
    const t = computeTractabilityScore(r);
    return { ...r, tractabilityScore: t.score, tractabilityTier: t.timelineTier, tractabilityFactors: t.factors };
  });
  const { key, dir } = state.batchSort;
  rows.sort((a, b) => {
    const av = a[key] ?? (dir > 0 ? Infinity : -Infinity);
    const bv = b[key] ?? (dir > 0 ? Infinity : -Infinity);
    if (typeof av === 'string' || typeof bv === 'string') return String(av).localeCompare(String(bv)) * dir;
    return (Number(av) - Number(bv)) * dir;
  });

  const sortArrow = (k) => (state.batchSort.key === k ? (state.batchSort.dir > 0 ? ' ▲' : ' ▼') : '');
  const clsTone = (c) => (!c ? 'pill-neutral' : c === 'Definitive' ? 'pill-good' : c === 'Strong' ? 'pill-accent' : c === 'Moderate' ? 'pill-info' : 'pill-warn');

  el.innerHTML = `
    <section class="panel" style="margin-top:0;">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h1 class="panel-title" style="font-size:18px;">Batch Gene-List Candidate Triage</h1>
          <span class="panel-sub">Compare up to 35 candidate genes side-by-side by <strong>Tractability (cost/time to prove)</strong>, Zebrafish &amp; Mouse suitability. <strong>No patient identifiers (PHI) stored.</strong></span>
        </div>
        <button type="button" id="batch-back-btn" class="btn btn-sm">← Back</button>
      </div>
      <div class="panel-body">
        <label for="batch-genes-input" class="field-label">Paste gene symbols (comma, space, or newline separated — human HGNC, ZFIN, or MGI)</label>
        <textarea id="batch-genes-input" class="batch-textarea" placeholder="KARS1&#10;SCN1A&#10;TP53&#10;SHH&#10;NF1">${esc(state.batchText)}</textarea>
        <div style="display:flex;flex-wrap:wrap;gap:8px;align-items:center;margin-top:10px;">
          <button type="button" id="batch-run-btn" class="btn btn-primary" ${state.batchLoading ? 'disabled' : ''}>${state.batchLoading ? 'Evaluating genes…' : 'Compare Gene List'}</button>
          <label class="btn btn-sm" style="cursor:pointer;margin:0;" title="Parsed 100% locally in your browser — no patient VCF rows leave your device">
            Upload VCF / Exome TSV (Zero-PHI)
            <input type="file" id="batch-vcf-input" accept=".vcf,.tsv,.csv,.txt" style="display:none;" />
          </label>
          <button type="button" id="batch-example-btn" class="btn btn-sm">Load 9-gene example</button>
          ${rows.length ? `<button type="button" id="batch-csv-btn" class="btn btn-sm">Download CSV (${rows.length})</button>` : ''}
        </div>
        <div id="batch-vcf-status" style="margin-top:6px;font-size:12.5px;color:var(--emerald);">${state.batchVcfNote ? esc(state.batchVcfNote) : ''}</div>
      </div>
    </section>

    <section class="panel">
      <div class="panel-head">
        <div class="panel-title-wrap">
          <h2 class="panel-title">HPO-First Reverse Search (Exomiser-lite)</h2>
          <span class="panel-sub">Start with patient phenotypes → rank human genes by phenotype overlap, zebrafish support &amp; ClinVar P/LP conservation</span>
        </div>
      </div>
      <div class="panel-body">
        <div style="display:flex;gap:8px;flex-wrap:wrap;align-items:center;">
          <input type="text" id="hpo-search-input" class="input" style="flex:1;min-width:240px;" placeholder="e.g. seizures, microcephaly, hypotonia" value="${esc(state.hpoSearchQuery || '')}" />
          <button type="button" id="hpo-search-btn" class="btn btn-primary btn-sm" ${state.hpoSearchLoading ? 'disabled' : ''}>${state.hpoSearchLoading ? 'Searching Monarch…' : 'Find Candidate Genes'}</button>
        </div>
        ${state.hpoSearchTerms?.length ? `<div style="margin-top:6px;font-size:12px;color:var(--muted);">Resolved HPO: ${state.hpoSearchTerms.map((t) => `<code>${esc(t.id)}</code> (${esc(t.label)})`).join(' · ')}</div>` : ''}
        ${state.hpoSearchResults?.length ? `
          <div style="margin-top:8px;display:flex;justify-content:flex-end;">
            <button type="button" id="hpo-send-batch-btn" class="btn btn-sm">Load Top ${state.hpoSearchResults.length} into Batch Triage ↑</button>
          </div>
          <div class="table-wrap" style="margin-top:6px;">
            <table class="data-table" style="font-size:12.5px;">
              <thead><tr><th>Gene</th><th>HPO Matches</th><th>Zebrafish</th><th>Mouse</th><th>P/LP Missense in ZF</th><th></th></tr></thead>
              <tbody>
                ${state.hpoSearchResults.map((r) => `
                  <tr>
                    <td><strong class="mono">${esc(r.symbol)}</strong></td>
                    <td><strong>${r.matchCount}</strong> <span style="font-size:11.5px;color:var(--muted);">${esc(r.matchedTerms.join(', '))}</span></td>
                    <td>${r.zfSupported ? `<span class="pill pill-good" style="font-size:11px;">${esc(r.zfSymbols.join(', ') || 'Yes')}</span>` : r.zfStructOnly ? `<span class="pill pill-warn" style="font-size:11px;">Struct only</span>` : `<span style="color:var(--muted);">—</span>`}</td>
                    <td>${r.mmSupported ? `<span class="pill pill-info" style="font-size:11px;">${esc(r.mmSymbols.join(', ') || 'Yes')}</span>` : `<span style="color:var(--muted);">—</span>`}</td>
                    <td class="mono">${r.plpZfPct != null ? `<strong>${r.plpZfPct}%</strong> (${r.plpZfExact}/${r.plpTotal})` : '—'}</td>
                    <td><button type="button" class="btn btn-sm" style="font-size:11.5px;padding:2px 6px;" data-hpo-open="${esc(r.symbol)}">Open</button></td>
                  </tr>
                `).join('')}
              </tbody>
            </table>
          </div>
        ` : (state.hpoSearchDone ? `<div style="margin-top:8px;font-size:12.5px;color:var(--muted);">No matching genes returned. Try broader terms like <code>seizure</code> or <code>ataxia</code>.</div>` : '')}
      </div>
    </section>

    ${rows.length ? `
      <section class="panel">
        <div class="panel-head">
          <div class="panel-title-wrap">
            <h2 class="panel-title">Prioritized Model Comparison (${rows.length} genes)</h2>
            <span class="panel-sub">Click any column header to sort · Click any gene row to open its full TailFinBase report</span>
          </div>
        </div>
        <div class="table-wrap">
          <table class="data-table">
            <thead>
              <tr>
                <th class="sort-th" data-sort="symbol">Gene${sortArrow('symbol')}</th>
                <th class="sort-th" data-sort="tractabilityScore" title="Rank by cost &amp; time to functionally prove (orthogonal to pathogenicity)">Tractability${sortArrow('tractabilityScore')}</th>
                <th class="sort-th" data-sort="pLI">pLI / LOEUF${sortArrow('pLI')}</th>
                <th class="sort-th" data-sort="zfId">Fish %ID${sortArrow('zfId')}</th>
                <th class="sort-th" data-sort="zfAlleles">ZFIN (A/P)${sortArrow('zfAlleles')}</th>
                <th class="sort-th" data-sort="zfScore">Fish Score${sortArrow('zfScore')}</th>
                <th class="sort-th" data-sort="mmId">Mouse %ID${sortArrow('mmId')}</th>
                <th class="sort-th" data-sort="mmAlleles">MGI (A/P)${sortArrow('mmAlleles')}</th>
                <th class="sort-th" data-sort="mmScore">Mouse Score${sortArrow('mmScore')}</th>
                <th>Validity / Lethality</th>
                <th class="sort-th" data-sort="recommended">Recommended${sortArrow('recommended')}</th>
              </tr>
            </thead>
            <tbody>
              ${rows.map((r) => r.error ? `
                <tr><td class="mono" style="font-weight:700;">${esc(r.symbol)}</td><td colspan="10" style="color:var(--crimson);font-size:13px;">${esc(r.error)}</td></tr>
              ` : `
                <tr class="clickable" data-batch-open="${esc(r.symbol)}">
                  <td>
                    <div class="mono" style="font-weight:700;color:var(--accent);">${esc(r.symbol)}</div>
                    ${r.omimGeneId ? `<div class="mono" style="font-size:11.5px;color:var(--muted);">OMIM:${esc(r.omimGeneId)}</div>` : ''}
                  </td>
                  <td title="${esc((r.tractabilityFactors || []).join(' · '))}" style="white-space:nowrap;">
                    <strong class="mono" style="color:${r.tractabilityScore >= 75 ? 'var(--emerald)' : r.tractabilityScore >= 55 ? 'var(--accent)' : 'var(--amber)'};">${r.tractabilityScore}</strong>
                    <div style="font-size:11px;color:var(--muted);">${esc(r.tractabilityTier || '')}</div>
                  </td>
                  <td class="mono" style="font-size:12.5px;white-space:nowrap;">${r.pLI != null ? r.pLI.toFixed(2) : '—'} <span style="color:var(--muted);">/ ${r.loeuf != null ? r.loeuf.toFixed(2) : '—'}</span></td>
                  <td class="mono" style="font-size:13px;white-space:nowrap;">${r.zfId != null ? `${r.zfId}%` : '—'}${r.zfMult > 1 ? ` <span class="pill pill-warn" style="font-size:11px;">1:${r.zfMult}</span>` : ''}</td>
                  <td class="mono" style="font-size:12.5px;white-space:nowrap;">${fmtNum(r.zfAlleles)} / ${fmtNum(r.zfPhenos)}${r.hasDaniocell ? ' <span title="In Daniocell scRNA-seq" style="color:var(--emerald);">●</span>' : ''}</td>
                  <td class="mono" style="font-weight:700;color:${r.zfScore >= 70 ? 'var(--emerald)' : 'var(--accent)'};">${r.zfScore}</td>
                  <td class="mono" style="font-size:13px;white-space:nowrap;">${r.mmId != null ? `${r.mmId}%` : '—'}${r.mmMult > 1 ? ` <span class="pill pill-warn" style="font-size:11px;">1:${r.mmMult}</span>` : ''}</td>
                  <td class="mono" style="font-size:12.5px;white-space:nowrap;">${fmtNum(r.mmAlleles)} / ${fmtNum(r.mmPhenos)}</td>
                  <td class="mono" style="font-weight:700;color:${r.mmScore >= 70 ? 'var(--emerald)' : 'var(--amber)'};">${r.mmScore}</td>
                  <td>
                    <div style="display:flex;flex-wrap:wrap;gap:4px;">
                      ${r.genccTop ? `<span class="pill ${clsTone(r.genccTop)}">${esc(r.genccTop)}</span>` : ''}
                      ${r.panelAppGreen ? `<span class="pill pill-good">${r.panelAppGreen}G Panel</span>` : ''}
                      ${r.impcLethal ? `<span class="pill pill-bad" title="${esc(r.impcLethal)}">IMPC Lethal</span>` : ''}
                    </div>
                  </td>
                  <td><span class="pill ${r.recommended.includes('Mouse') ? 'pill-warn' : r.recommended === 'Zebrafish' ? 'pill-accent' : 'pill-info'}">${esc(r.recommended)}</span></td>
                </tr>
              `).join('')}
            </tbody>
          </table>
        </div>
      </section>
    ` : ''}
  `;

  el.querySelector('#batch-back-btn')?.addEventListener('click', () => (state.data ? applyLoadedGene(state.data, state.query, state.variantRaw) : showHero()));
  el.querySelector('#batch-genes-input')?.addEventListener('input', (e) => { state.batchText = e.target.value; });
  el.querySelector('#batch-example-btn')?.addEventListener('click', () => {
    state.batchText = EXAMPLE_GENES.map((g) => g.symbol).join('\n');
    renderBatchView();
  });
  el.querySelector('#batch-run-btn')?.addEventListener('click', runBatchTriage);
  const runHpoSearch = async () => {
    const inp = el.querySelector('#hpo-search-input');
    const q = (inp?.value || '').trim();
    if (!q) return;
    state.hpoSearchQuery = q;
    state.hpoSearchLoading = true;
    state.hpoSearchDone = false;
    renderBatchView();
    try {
      const res = await fetch(`/api/hpo-search?q=${encodeURIComponent(q)}`);
      if (!res.ok) throw new Error(`HTTP ${res.status}`);
      const j = await res.json();
      state.hpoSearchTerms = j.terms || [];
      state.hpoSearchResults = j.results || [];
    } catch {
      state.hpoSearchTerms = [];
      state.hpoSearchResults = [];
    } finally {
      state.hpoSearchLoading = false;
      state.hpoSearchDone = true;
      renderBatchView();
    }
  };
  el.querySelector('#hpo-search-btn')?.addEventListener('click', runHpoSearch);
  el.querySelector('#hpo-search-input')?.addEventListener('keydown', (ev) => {
    if (ev.key === 'Enter') { ev.preventDefault(); runHpoSearch(); }
  });
  el.querySelector('#hpo-send-batch-btn')?.addEventListener('click', () => {
    if (!state.hpoSearchResults?.length) return;
    state.batchText = state.hpoSearchResults.map((r) => r.symbol).join('\n');
    state.batchVcfNote = `Loaded ${state.hpoSearchResults.length} HPO-ranked candidate genes into batch triage.`;
    renderBatchView();
  });
  el.querySelectorAll('[data-hpo-open]').forEach((btn) => {
    btn.addEventListener('click', () => {
      const sym = btn.getAttribute('data-hpo-open');
      if (sym) runSearch(sym, '');
    });
  });
  el.querySelector('#batch-vcf-input')?.addEventListener('change', async (ev) => {
    const file = ev.target?.files?.[0];
    if (!file) return;
    try {
      const text = await file.text();
      const parsed = extractGenesFromVcfText(text, 35);
      if (!parsed.genes.length) {
        state.batchVcfNote = `Scanned ${parsed.variantRows} rows in ${file.name} — no gene symbols found (expected SnpEff ANN=, VEP CSQ=, GENE=, or TSV Gene column).`;
        renderBatchView();
        return;
      }
      state.batchText = parsed.genes.join('\n');
      state.batchVcfNote = `✓ Parsed ${parsed.variantRows.toLocaleString()} rows locally (zero upload) → ${parsed.totalUniqueGenes} unique genes found, loaded top ${parsed.genes.length}.`;
      renderBatchView();
    } catch {
      state.batchVcfNote = 'Could not read file locally.';
      renderBatchView();
    }
  });
  el.querySelector('#batch-csv-btn')?.addEventListener('click', () => {
    const csv = formatBatchCSV(rows);
    const blob = new Blob([csv], { type: 'text/csv;charset=utf-8' });
    const a = document.createElement('a');
    a.href = URL.createObjectURL(blob);
    a.download = `tailfinbase_batch_triage_${rows.length}_genes.csv`;
    a.click();
    URL.revokeObjectURL(a.href);
    showToast(`Exported ${rows.length} genes to CSV`);
  });
  el.querySelectorAll('[data-sort]').forEach((th) => {
    th.addEventListener('click', () => {
      const k = th.dataset.sort;
      if (state.batchSort.key === k) state.batchSort.dir *= -1;
      else state.batchSort = { key: k, dir: k === 'symbol' || k === 'recommended' ? 1 : -1 };
      renderBatchView();
    });
  });
  el.querySelectorAll('[data-batch-open]').forEach((tr) => {
    tr.addEventListener('click', () => {
      loadGene(tr.dataset.batchOpen, '');
      window.scrollTo({ top: 0, behavior: 'smooth' });
    });
  });
}

async function runBatchTriage() {
  const genes = [...new Set((state.batchText || '').split(/[\s,;]+/).map((s) => s.trim()).filter((s) => s.length >= 2))].slice(0, 35);
  if (!genes.length) {
    showToast('Enter at least one gene symbol');
    return;
  }
  state.batchLoading = true;
  renderBatchView();
  try {
    const res = await fetch('/api/batch', {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({ genes }),
    });
    if (!res.ok) throw new Error(`HTTP ${res.status}`);
    const data = await res.json();
    state.batchRows = data.rows || [];
    showToast(`Compared ${state.batchRows.length} genes in ${(data.totalMs / 1000).toFixed(1)}s`);
  } catch (err) {
    showToast(`Batch lookup failed: ${err.message}`);
  } finally {
    state.batchLoading = false;
    renderBatchView();
  }
}

// ─── 1-Page Variant Board Case-Note Sheet ───
function closeCaseNoteModal() {
  document.body.classList.remove('casenote-printing');
  $('casenote-modal').classList.add('hidden');
  $('casenote-modal').innerHTML = '';
}

function openCaseNoteModal() {
  const d = state.data;
  if (!d) return;
  const h = d.human || {};
  const z = d.selectedZebrafish || {};
  const m = d.selectedMouse || {};
  const g = h.gnomad || {};
  const zAln = getAlignmentFor(z);
  const mAln = getAlignmentFor(m);
  const conc = computePhenotypeConcordance(h.hpo?.items || [], z.phenotypes?.items || [], m.phenotypes?.items || [], m.impc?.phenotypes || []);
  const suit = computeSuitabilityScore(d, zAln, mAln, conc, state.suitabilityWeights);
  const vs = state.variantScores;
  const modal = $('casenote-modal');
  modal.innerHTML = `
    <div class="casenote-sheet">
      <div class="casenote-actions">
        <button type="button" id="cn-print-btn" class="btn btn-primary btn-sm">Print / Save PDF</button>
        <button type="button" id="cn-close-btn" class="btn btn-sm">Close</button>
      </div>
      <div style="display:flex;justify-content:space-between;align-items:flex-start;border-bottom:2px solid #0b6b78;padding-bottom:10px;">
        <div>
          <div style="font-size:12px;font-weight:700;letter-spacing:0.06em;text-transform:uppercase;color:#0b6b78;">TailFinBase · Variant Board 1-Page Summary</div>
          <h1 style="font-size:22px;margin-top:2px;">${esc(h.symbol || d.query)}${state.parsedVariant ? ` · ${esc(state.parsedVariant.label)}` : ''}</h1>
          <div style="font-size:13px;color:#475569;margin-top:2px;">${esc(h.name || '')} ${h.maneSelect?.refseqId ? `· MANE ${esc(h.maneSelect.refseqId)}` : ''} ${h.omimGeneId ? `· OMIM:${esc(h.omimGeneId)}` : ''}</div>
        </div>
        <div style="text-align:right;font-size:12px;color:#64748b;">
          <div>${new Date().toLocaleDateString()}</div>
          <div>Research Use Only</div>
        </div>
      </div>

      ${state.patientPhenoRaw ? `<div style="margin-top:10px;padding:7px 10px;background:#f0fdf4;border:1px solid #86efac;border-radius:6px;font-size:13px;"><strong>Patient Features:</strong> ${esc(state.patientPhenoRaw)}</div>` : ''}

      <div class="casenote-grid">
        <div class="casenote-box">
          <h3 style="font-size:13px;color:#0b6b78;margin-bottom:6px;"><span style="text-transform:uppercase;">Zebrafish</span> — <em>${esc(z.symbol || '—')}</em> (${suit.zebrafish.total}/100)</h3>
          <div><strong>Orthology:</strong> 1:${d.zebrafishOrthologs?.length || 0} (${z.orthology?.percId ? `${z.orthology.percId.toFixed(1)}% id` : '—'})</div>
          <div><strong>Variant:</strong> ${zAln && !zAln.outOfRange ? `${zAln.hit.hAA}${zAln.hit.hPos} → ${zAln.hit.fAA}${zAln.hit.fPos ?? 'gap'} (${zAln.verdict}, ${zAln.flankPct}% ±10aa)` : 'Not entered'}</div>
          <div><strong>ZFIN Resources:</strong> ${fmtNum(z.alleles?.total ?? 0)} alleles · ${fmtNum(z.phenotypes?.total ?? 0)} phenotypes</div>
          <div><strong>Concordance:</strong> ${conc.totalHumanSystems ? `${conc.zfOverlap}/${conc.totalHumanSystems} human systems` : '—'}${d.phenotypeSimilarity?.zebrafish?.averageScore ? ` · uPheno IC ${d.phenotypeSimilarity.zebrafish.averageScore.toFixed(1)}` : ''}</div>
        </div>
        <div class="casenote-box">
          <h3 style="font-size:13px;color:#b45309;margin-bottom:6px;"><span style="text-transform:uppercase;">Mouse</span> — <em>${esc(m.symbol || '—')}</em> (${suit.mouse.total}/100)</h3>
          <div><strong>Orthology:</strong> 1:${d.mouseOrthologs?.length || 0} (${m.orthology?.percId ? `${m.orthology.percId.toFixed(1)}% id` : '—'})</div>
          <div><strong>Variant:</strong> ${mAln && !mAln.outOfRange ? `${mAln.hit.hAA}${mAln.hit.hPos} → ${mAln.hit.fAA}${mAln.hit.fPos ?? 'gap'} (${mAln.verdict}, ${mAln.flankPct}% ±10aa)` : 'Not entered'}</div>
          <div><strong>MGI / IMPC:</strong> ${fmtNum(m.alleles?.total ?? 0)} alleles · ${fmtNum(m.phenotypes?.total ?? 0)} phenotypes${m.impc?.lethalityFlag ? ` · ⚠ ${esc(m.impc.lethalityFlag)}` : ''}</div>
          <div><strong>Concordance:</strong> ${conc.totalHumanSystems ? `${conc.mmOverlap}/${conc.totalHumanSystems} human systems` : '—'}${d.phenotypeSimilarity?.mouse?.averageScore ? ` · uPheno IC ${d.phenotypeSimilarity.mouse.averageScore.toFixed(1)}` : ''}</div>
        </div>
      </div>

      <div class="casenote-grid">
        <div class="casenote-box">
          <h3 style="font-size:13px;text-transform:uppercase;color:#334155;margin-bottom:6px;">Human Constraint &amp; Validity</h3>
          <div><strong>gnomAD v4:</strong> pLI ${fmtDec(g.pLI, 3)} · LOEUF ${fmtDec(g.oe_lof_upper, 2)} · o/e Mis ${fmtDec(g.oe_mis, 2)} · Mis Z ${fmtDec(g.mis_z, 2)}</div>
          <div><strong>GenCC:</strong> ${h.gencc?.items?.[0] ? `${esc(h.gencc.items[0].classification)} (${esc(h.gencc.items[0].submitter)}, ${esc(h.gencc.items[0].moi || '')})` : '—'}</div>
          <div><strong>PanelApp:</strong> ${h.panelApp ? `${h.panelApp.greenCount} Green / ${h.panelApp.totalPanels} panels (${esc(h.panelApp.modesOfInheritance.join(', '))})` : '—'}</div>
        </div>
        <div class="casenote-box">
          <h3 style="font-size:13px;text-transform:uppercase;color:#334155;margin-bottom:6px;">Variant In-Silico &amp; Pop Frequency</h3>
          ${vs ? `
            <div><strong>${esc(vs.change)}</strong> (${esc(vs.hgvsGenomic || 'GRCh38')})</div>
            <div>AlphaMissense: <strong>${vs.alphaMissense?.score?.toFixed(3) ?? '—'}</strong> (${esc(vs.alphaMissense?.pred || '')}) · REVEL: <strong>${vs.revel?.score?.toFixed(3) ?? '—'}</strong> · CADD: <strong>${vs.cadd?.phred?.toFixed(1) ?? '—'}</strong></div>
            <div>SIFT: ${vs.sift?.score?.toFixed(3) ?? '—'} (${esc(vs.sift?.pred || '')}) · PolyPhen-2: ${vs.polyphen2?.score?.toFixed(3) ?? '—'} · gnomAD AF: <strong>${esc(fmtAF(vs.gnomadAf))}</strong></div>
          ` : `<div style="color:#64748b;">Enter a coding missense variant to populate dbNSFP / AlphaMissense / gnomAD AF scores.</div>`}
        </div>
      </div>

      ${(h.omimDiseases || []).length ? `
        <div class="casenote-box" style="margin-top:12px;">
          <h3 style="font-size:13px;text-transform:uppercase;color:#334155;margin-bottom:6px;">Associated Human Mendelian Diseases (OMIM / UniProt)</h3>
          ${h.omimDiseases.slice(0, 4).map((dis) => `<div style="margin-bottom:5px;"><strong>${esc(dis.name)}</strong>${dis.acronym ? ` [${esc(dis.acronym)}]` : ''}${dis.mim ? ` (OMIM:${esc(dis.mim)})` : ''}: ${esc((dis.description || '').slice(0, 260))}${(dis.description || '').length > 260 ? '…' : ''}</div>`).join('')}
        </div>
      ` : ''}

      <div style="margin-top:12px;padding-top:8px;border-top:1px solid #cbd5e1;font-size:11.5px;color:#64748b;display:flex;justify-content:space-between;flex-wrap:wrap;gap:6px;">
        <span>Generated by TailFinBase (${esc(window.location.href)})</span>
        <span>Sources: Alliance (ZFIN/MGI), IMPC, Daniocell, GenCC, PanelApp, Orphanet, UniProt/OMIM, gnomAD v4, AlphaFold, MyVariant.info</span>
      </div>
    </div>
  `;
  modal.classList.remove('hidden');
  document.body.classList.add('casenote-printing');
  modal.querySelector('#cn-close-btn').addEventListener('click', closeCaseNoteModal);
  modal.querySelector('#cn-print-btn').addEventListener('click', () => window.print());
  modal.addEventListener('click', (e) => { if (e.target === modal) closeCaseNoteModal(); }, { once: true });
}

// ─── Boot ───
function init() {
  initTheme();
  renderBookmarksBadge();

  $('example-chips').innerHTML = EXAMPLE_GENES.map((ex) => `
    <button type="button" class="example-chip" data-ex-sym="${esc(ex.symbol)}" data-ex-var="${esc(ex.variant)}">
      <div class="example-top">
        <span class="example-sym">${esc(ex.symbol)}</span>
        <span class="example-var">${esc(ex.variant)}</span>
      </div>
      <div class="example-meta">${esc(ex.note)}</div>
      ${ex.wgd ? '<div class="example-wgd">⚠ 1:2 Zebrafish vs 1:1 Mouse</div>' : ''}
    </button>
  `).join('');

  $('example-chips').addEventListener('click', (e) => {
    const btn = e.target.closest('.example-chip');
    if (!btn) return;
    loadGene(btn.dataset.exSym, btn.dataset.exVar);
  });

  $('hero-search-form').addEventListener('submit', (e) => {
    e.preventDefault();
    loadGene($('hero-gene-input').value, $('hero-variant-input').value);
  });
  $('topbar-search-form').addEventListener('submit', (e) => {
    e.preventDefault();
    loadGene($('topbar-gene-input').value, $('topbar-variant-input').value);
  });

  // Clear the variant search bar whenever a user types a different gene name
  const clearVarOnNewGene = (geneEl, varEl) => {
    geneEl.addEventListener('input', () => {
      const typed = geneEl.value.trim().toLowerCase();
      if (!state.query || typed !== state.query.trim().toLowerCase()) {
        varEl.value = '';
      }
    });
  };
  clearVarOnNewGene($('hero-gene-input'), $('hero-variant-input'));
  clearVarOnNewGene($('topbar-gene-input'), $('topbar-variant-input'));

  bindAutocomplete($('hero-gene-input'), $('hero-suggest'), (sym) => {
    $('hero-variant-input').value = '';
    loadGene(sym, '');
  });
  bindAutocomplete($('topbar-gene-input'), $('topbar-suggest'), (sym) => {
    $('topbar-variant-input').value = '';
    loadGene(sym, '');
  });

  $('brand-home').addEventListener('click', showHero);
  $('theme-toggle').addEventListener('click', () => {
    applyTheme(document.documentElement.getAttribute('data-theme') === 'dark' ? 'light' : 'dark');
  });

  const drawerEl = $('bookmarks-drawer');
  drawerEl.setAttribute('aria-hidden', 'true');
  drawerEl.inert = true;
  drawerEl.hidden = true;
  const toggleDrawer = (open) => {
    if (open) {
      drawerEl.hidden = false;
      requestAnimationFrame(() => drawerEl.classList.add('open'));
    } else {
      drawerEl.classList.remove('open');
      setTimeout(() => { if (!drawerEl.classList.contains('open')) drawerEl.hidden = true; }, 220);
    }
    drawerEl.setAttribute('aria-hidden', String(!open));
    drawerEl.inert = !open;
    $('drawer-backdrop').classList.toggle('open', open);
  };
  window.addEventListener('storage', (e) => {
    if (e.key === BM_KEY) { state.bookmarks = loadBookmarks(); renderBookmarksBadge(); }
  });
  $('bookmarks-toggle').addEventListener('click', () => toggleDrawer(true));
  $('drawer-close').addEventListener('click', () => toggleDrawer(false));
  $('drawer-backdrop').addEventListener('click', () => toggleDrawer(false));
  $('bookmarks-list').addEventListener('click', (e) => {
    const openBtn = e.target.closest('[data-bm-open]');
    const delBtn = e.target.closest('[data-bm-del]');
    if (openBtn) {
      const b = state.bookmarks[Number(openBtn.dataset.bmOpen)];
      toggleDrawer(false);
      loadGene(b.symbol, b.variant, b.zfSymbol, false, b.mmSymbol);
    } else if (delBtn) {
      state.bookmarks.splice(Number(delBtn.dataset.bmDel), 1);
      saveBookmarks();
    }
  });

  $('export-toggle').addEventListener('click', (e) => {
    e.stopPropagation();
    const open = $('export-menu').classList.toggle('open');
    $('export-toggle').setAttribute('aria-expanded', String(open));
  });
  document.addEventListener('click', () => $('export-menu').classList.remove('open'));
  $('batch-toggle')?.addEventListener('click', openBatchView);
  $('share-link-btn')?.addEventListener('click', copyShareLink);
  $('api-docs-toggle')?.addEventListener('click', openApiDocsModal);
  $('provenance-toggle')?.addEventListener('click', () => toggleProvenanceDrawer(true));
  $('provenance-close')?.addEventListener('click', () => toggleProvenanceDrawer(false));
  $('drawer-backdrop').addEventListener('click', () => toggleProvenanceDrawer(false));
  $('export-md').addEventListener('click', copyMarkdown);
  $('export-citations')?.addEventListener('click', openMethodsCitationsModal);
  $('export-json').addEventListener('click', downloadJSON);
  $('export-casenote')?.addEventListener('click', openCaseNoteModal);
  $('export-slidedeck')?.addEventListener('click', openSlideDeckModal);
  $('export-print').addEventListener('click', () => { document.body.classList.remove('casenote-printing'); window.print(); });

  const params = new URLSearchParams(window.location.search);
  const q = params.get('q');
  const v = params.get('v') || '';
  const zf = params.get('zf') || '';
  const mm = params.get('mm') || '';
  const hpoParam = params.get('hpo') || '';
  const snapId = params.get('snap') || '';
  if (hpoParam) state.patientPhenoRaw = hpoParam;
  if (params.get('sp') === 'mouse') state.activeSpecies = 'mouse';
  if (snapId && /^[a-f0-9]{12}$/.test(snapId)) {
    fetch(`/api/snapshot/${snapId}`)
      .then((r) => (r.ok ? r.json() : Promise.reject(new Error(`Snapshot HTTP ${r.status}`))))
      .then((snap) => {
        if (snap?.payload?.data) {
          state.frozenSnapshot = { id: snap.id, frozenAt: snap.frozenAt, pinnedSources: snap.pinnedSources };
          state.data = snap.payload.data;
          state.query = snap.payload.query || snap.payload.data.human?.symbol || '';
          state.variantRaw = snap.payload.variantRaw || '';
          state.variant2Raw = snap.payload.variant2Raw || '';
          state.patientPhenoRaw = snap.payload.patientPhenoRaw || '';
          if (snap.payload.suitabilityWeights) state.suitabilityWeights = snap.payload.suitabilityWeights;
          state.parsedVariant = parseProteinVariant(state.variantRaw);
          state.parsedVariant2 = parseProteinVariant(state.variant2Raw);
          if ($('gene-input')) $('gene-input').value = state.query;
          if ($('variant-input')) $('variant-input').value = state.variantRaw;
          $('hero-shell')?.classList.add('hidden');
          renderReport();
        }
      })
      .catch((err) => {
        alert(`Could not load frozen snapshot "${snapId}": ${err.message || err}`);
      });
  }
  // Bind delegated report-root click handler exactly once (avoids stacking across re-renders)
  $('report-root')?.addEventListener('click', (e) => {
    if (e.target.closest('[data-retry-f0]')) {
      state.f0GuidesError = null;
      state.f0GuidesKey = '';
      ensureF0Guides();
      return;
    }
    if (e.target.closest('[data-retry-pcs2]')) {
      state.pcs2Error = null;
      state.pcs2Key = '';
      ensurePcs2Primers();
      return;
    }
    const figBtn = e.target.closest('[data-download-fig]');
    if (figBtn && state.data) {
      const which = figBtn.dataset.downloadFig;
      const sym = state.data.human?.symbol || state.data.selectedZebrafish?.symbol || 'gene';
      let svg = '';
      let fname = '';
      if (which === 'A') {
        svg = buildFigAConservationSVG({ data: state.data, parsedVariant: state.parsedVariant });
        fname = `tailfinbase_${sym}_figA_conservation.svg`;
      } else if (which === 'B' && state.pcs2) {
        const cdsStr = (state.pcs2.cdsFasta || '').split(/\r?\n/).filter((l) => !l.startsWith('>')).join('');
        const topSp = state.f0Guides?.topGuides?.[0]?.spacer || '';
        const wob = topSp ? designWobbleRescueCds(cdsStr, topSp) : null;
        svg = buildFigBPcs2ConstructSVG({ pcs2: state.pcs2, f0Guides: state.f0Guides, wobble: wob });
        fname = `tailfinbase_${state.pcs2.symbol || sym}_figB_pcs2.svg`;
      } else if (which === 'C') {
        const cdsLen = state.pcs2?.cdsLengthBp || (state.data.human?.uniprot?.length ? state.data.human.uniprot.length * 3 : 1500);
        const inj = computeInjectionMatrix(cdsLen, Boolean(state.data.hasOhnologDuplication));
        const timeline = buildDevAssayTimeline(state.data.selectedZebrafish?.daniocell, state.data.selectedZebrafish?.expression?.calls || []);
        const mech = computeMechanismEstimate(state.data, state.parsedVariant);
        svg = buildFigCExperimentalPlanSVG({ symbol: state.data.selectedZebrafish?.symbol || sym, inj, timeline, mech });
        fname = `tailfinbase_${sym}_figC_experimental_plan.svg`;
      }
      if (svg) {
        const blob = new Blob([svg], { type: 'image/svg+xml;charset=utf-8' });
        const a = document.createElement('a');
        a.href = URL.createObjectURL(blob);
        a.download = fname;
        a.click();
        setTimeout(() => URL.revokeObjectURL(a.href), 1500);
      }
      return;
    }
    const gbBtn = e.target.closest('[data-download-gb]');
    if (gbBtn && state.pcs2) {
      const gbText = buildPcs2GenBank(state.pcs2);
      if (gbText) {
        const blob = new Blob([gbText], { type: 'text/plain;charset=utf-8' });
        const a = document.createElement('a');
        a.href = URL.createObjectURL(blob);
        a.download = `pCS2+_${state.pcs2.symbol || 'gene'}.gb`;
        a.click();
        setTimeout(() => URL.revokeObjectURL(a.href), 1500);
      }
      return;
    }
    const orderBtn = e.target.closest('[data-download-order-csv]');
    if (orderBtn) {
      const sym = state.data?.selectedZebrafish?.symbol || state.data?.human?.symbol || 'gene';
      const csvText = buildOrderSheetCsv({
        symbol: sym,
        f0Guides: state.f0Guides,
        pcs2: state.pcs2,
        umax: state.umaxData,
      });
      const blob = new Blob([csvText], { type: 'text/csv;charset=utf-8' });
      const a = document.createElement('a');
      a.href = URL.createObjectURL(blob);
      a.download = `tailfinbase_${sym}_IDT_order_sheet.csv`;
      a.click();
      setTimeout(() => URL.revokeObjectURL(a.href), 1500);
      return;
    }
    const copyBtn = e.target.closest('[data-copy-text]');
    if (copyBtn) {
      const txt = copyBtn.dataset.copyText || '';
      navigator.clipboard?.writeText(txt)
        .then(() => showToast('Copied to clipboard!'))
        .catch(() => showToast(txt));
      return;
    }
    const loadBtn = e.target.closest('[data-load-gene]');
    if (loadBtn) {
      loadGene(loadBtn.dataset.loadGene, '', '', false, '');
    }
  });

  if (window.__INITIAL_GENE__ && !window.__INITIAL_GENE__.error && q) {
    if (window.__INITIAL_VARIANT__) {
      const pv = parseProteinVariant(v);
      const hSym = window.__INITIAL_GENE__.human?.symbol || '';
      if (pv && hSym && pv.ref && pv.pos && pv.alt) {
        state.variantScores = window.__INITIAL_VARIANT__;
        state.variantScoresKey = `${hSym}:${pv.ref}${pv.pos}${pv.alt}`;
        state.variantScoresLoading = false;
      }
      window.__INITIAL_VARIANT__ = null;
    }
    try {
      applyLoadedGene(window.__INITIAL_GENE__, q, v, zf, mm);
    } catch (err) {
      $('hero-view')?.classList.add('hidden');
      $('workspace-view')?.classList.remove('hidden');
      $('loading-state')?.classList.add('hidden');
      const errEl = $('error-state');
      if (errEl) {
        errEl.classList.remove('hidden');
        errEl.innerHTML = `<div style="font-weight:700;margin-bottom:6px;">Unable to load gene: ${esc(err.message || 'Render error')}</div><button type="button" id="ssr-err-home" class="btn btn-sm">Back to search</button>`;
        errEl.querySelector('#ssr-err-home')?.addEventListener('click', showHero);
      }
    }
    window.__INITIAL_GENE__ = null;
  } else if (q) {
    loadGene(q, v, zf, false, mm);
  }
}

function toggleProvenanceDrawer(open) {
  const dr = $('provenance-drawer');
  const body = $('provenance-drawer-body');
  if (!dr || !body) return;
  if (open) {
    const d = state.data;
    const sources = d?.sources || {};
    const rows = Object.entries(sources).map(([, s]) => `
      <a class="prov-item" href="${esc(s.url)}" target="_blank" rel="noopener" style="display:flex;justify-content:space-between;align-items:center;padding:8px 10px;border:1px solid var(--border);border-radius:var(--r-sm);text-decoration:none;">
        <span style="font-size:13px;font-weight:600;color:var(--ink);">${esc(s.label)}</span>
        <span class="mono" style="font-size:12px;color:${s.status === 'ok' ? 'var(--emerald)' : s.status === 'empty' ? 'var(--muted)' : 'var(--crimson)'};">
          ${s.status === 'ok' ? `● ${s.ms} ms` : s.status === 'empty' ? '○ empty' : '✕ err'}
        </span>
      </a>
    `).join('');
    body.innerHTML = `
      <div style="display:flex;flex-direction:column;gap:10px;">
        <div class="edit-card">
          <div class="insilico-lbl">Snapshot Timestamp</div>
          <div style="font-size:13px;margin-top:2px;">${new Date().toISOString().replace('T', ' ').slice(0, 19)} UTC</div>
          <div style="font-size:12px;color:var(--muted);margin-top:3px;">${d ? `Aggregation: ${fmtNum(d.totalMs)} ms (${d.fromCache ? 'cached' : 'live'})` : 'Load a gene to inspect live source timings.'}</div>
        </div>
        <div class="edit-card" id="prov-local-manifest">
          <div class="insilico-lbl">Local Sharded Indexes (Refresh every 14 days)</div>
          <div style="font-size:12.5px;color:var(--ink-2);margin-top:4px;">• <strong>Daniocell 2023:</strong> 26,729 genes · 489,686 cells (3–120 hpf)</div>
          <div style="font-size:12.5px;color:var(--ink-2);margin-top:2px;">• <strong>GenCC Validity:</strong> 6,165 genes · 34,455 assertions</div>
          <div id="prov-manifest-extra" style="font-size:12px;color:var(--muted);margin-top:4px;">Loading local bulk shard manifest…</div>
        </div>
        <div style="display:flex;gap:6px;">
          <button type="button" id="prov-cite-btn" class="btn btn-sm" style="flex:1;">Methods &amp; Citations</button>
          <button type="button" id="prov-api-btn" class="btn btn-sm" style="flex:1;">API Docs</button>
        </div>
        <div style="display:flex;flex-direction:column;gap:6px;margin-top:4px;">${rows}</div>
      </div>
    `;
    fetch('/api/local-manifest').then((r) => r.ok ? r.json() : null).then((mf) => {
      const slot = body.querySelector('#prov-manifest-extra');
      if (!slot || !mf?.sources) return;
      const dateStr = mf.updatedAt ? mf.updatedAt.slice(0, 10) : '—';
      const lines = Object.entries(mf.sources).map(([k, v]) => `• <strong>${esc(v.source || k)}:</strong> ${fmtNum(v.geneCount || 0)} genes (${esc((v.updatedAt || '').slice(0, 10))})`);
      slot.innerHTML = `<div style="color:var(--ink-2);margin-top:2px;">${lines.join('<br/>')}</div><div style="margin-top:4px;">Last refresh: <strong>${esc(dateStr)}</strong> · run <code>npm run refresh-data</code> every ${mf.recommendedRefreshDays || 14}d</div>`;
    }).catch(() => {});
    body.querySelector('#prov-cite-btn')?.addEventListener('click', () => { toggleProvenanceDrawer(false); openMethodsCitationsModal(); });
    body.querySelector('#prov-api-btn')?.addEventListener('click', () => { toggleProvenanceDrawer(false); openApiDocsModal(); });
  }
  dr.classList.toggle('open', open);
  dr.setAttribute('aria-hidden', String(!open));
  $('drawer-backdrop').classList.toggle('open', open);
}

function openMethodsCitationsModal() {
  const modal = $('utility-modal');
  if (!modal) return;
  let fmt = 'bibtex';
  const render = () => {
    const methods = buildMethodsParagraph(state.data, state.parsedVariant);
    const cites = buildCitationsBundle(fmt);
    modal.innerHTML = `
      <div class="casenote-sheet" style="max-width:780px;">
        <div style="display:flex;justify-content:space-between;align-items:center;border-bottom:1px solid var(--border);padding-bottom:10px;margin-bottom:14px;">
          <div>
            <h2 style="margin:0;font-size:17px;">Methods Paragraph &amp; Citation Bundle</h2>
            <div style="font-size:13px;color:var(--muted);">Ready-to-paste text for manuscripts, grants, and variant boards</div>
          </div>
          <button type="button" id="util-close" class="btn btn-sm">Close</button>
        </div>
        ${methods ? `
          <div style="margin-bottom:16px;">
            <div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:6px;">
              <strong style="font-size:12.5px;">Auto-Generated Methods Paragraph (${esc(state.data?.human?.symbol || '')})</strong>
              <button type="button" id="copy-methods-btn" class="btn btn-sm btn-primary">Copy Methods</button>
            </div>
            <textarea readonly class="input" style="width:100%;min-height:110px;font-size:13px;line-height:1.5;">${esc(methods)}</textarea>
          </div>
        ` : `<div class="empty-state" style="margin-bottom:14px;">Load a gene first to generate a tailored Methods paragraph.</div>`}
        <div>
          <div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:6px;flex-wrap:wrap;gap:6px;">
            <div style="display:flex;gap:4px;">
              ${[['bibtex', 'BibTeX'], ['ris', 'RIS'], ['text', 'Plain Text']].map(([k, lbl]) => `
                <button type="button" class="btn btn-sm ${fmt === k ? 'btn-primary' : ''}" data-cite-fmt="${k}">${lbl}</button>
              `).join('')}
            </div>
            <div style="display:flex;gap:6px;">
              <button type="button" id="copy-cites-btn" class="btn btn-sm">Copy ${fmt.toUpperCase()}</button>
              <button type="button" id="dl-cites-btn" class="btn btn-sm">Download .${fmt === 'bibtex' ? 'bib' : fmt === 'ris' ? 'ris' : 'txt'}</button>
            </div>
          </div>
          <textarea readonly class="input mono" style="width:100%;min-height:210px;font-size:12px;line-height:1.45;">${esc(cites)}</textarea>
        </div>
      </div>
    `;
    modal.querySelector('#util-close')?.addEventListener('click', () => modal.classList.add('hidden'));
    modal.querySelector('#copy-methods-btn')?.addEventListener('click', () => {
      navigator.clipboard?.writeText(methods).then(() => showToast('Copied Methods paragraph!'));
    });
    modal.querySelector('#copy-cites-btn')?.addEventListener('click', () => {
      navigator.clipboard?.writeText(cites).then(() => showToast(`Copied ${fmt.toUpperCase()} citations!`));
    });
    modal.querySelector('#dl-cites-btn')?.addEventListener('click', () => {
      const ext = fmt === 'bibtex' ? 'bib' : fmt === 'ris' ? 'ris' : 'txt';
      const blob = new Blob([cites], { type: 'text/plain;charset=utf-8' });
      const a = document.createElement('a');
      a.href = URL.createObjectURL(blob);
      a.download = `tailfinbase-citations.${ext}`;
      a.click();
      URL.revokeObjectURL(a.href);
    });
    modal.querySelectorAll('[data-cite-fmt]').forEach((b) => {
      b.addEventListener('click', () => { fmt = b.dataset.citeFmt; render(); });
    });
  };
  modal.classList.remove('hidden');
  modal.onclick = (e) => { if (e.target === modal) modal.classList.add('hidden'); };
  render();
}

async function openApiDocsModal() {
  const modal = $('utility-modal');
  if (!modal) return;
  modal.classList.remove('hidden');
  modal.onclick = (e) => { if (e.target === modal) modal.classList.add('hidden'); };
  modal.innerHTML = `<div class="casenote-sheet" style="max-width:820px;"><div style="font-size:13px;color:var(--muted);">Loading REST API schema…</div></div>`;
  try {
    const res = await fetch('/api/schema');
    const schema = await res.json();
    const sym = state.data?.human?.symbol || 'KARS1';
    const curlEx = `curl "${schema.baseUrl}/api/gene/${sym}"`;
    modal.innerHTML = `
      <div class="casenote-sheet" style="max-width:820px;">
        <div style="display:flex;justify-content:space-between;align-items:center;border-bottom:1px solid var(--border);padding-bottom:10px;margin-bottom:12px;">
          <div>
            <h2 style="margin:0;font-size:17px;">${esc(schema.name)} <span class="pill pill-info" style="font-size:11.5px;">v${esc(schema.version)}</span></h2>
            <div style="font-size:13px;color:var(--muted);">${esc(schema.description)}</div>
          </div>
          <div style="display:flex;gap:6px;">
            <a href="/api/schema" target="_blank" rel="noopener" class="btn btn-sm">Raw Schema ↗</a>
            <button type="button" id="util-close" class="btn btn-sm">Close</button>
          </div>
        </div>
        <div class="edit-card" style="margin-bottom:12px;">
          <div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:4px;">
            <span class="insilico-lbl">Quick Example</span>
            <button type="button" id="copy-curl-btn" class="btn btn-sm">Copy curl</button>
          </div>
          <code class="mono" style="font-size:12.5px;display:block;overflow-x:auto;">${esc(curlEx)}</code>
        </div>
        <div class="table-wrap" style="max-height:55vh;overflow-y:auto;">
          <table class="data-table">
            <thead><tr><th>Method</th><th>Endpoint</th><th>Params</th><th>Description</th></tr></thead>
            <tbody>
              ${(schema.endpoints || []).map((ep) => `
                <tr>
                  <td><span class="pill ${ep.method === 'POST' ? 'pill-warn' : 'pill-good'}" style="font-size:11.5px;">${esc(ep.method)}</span></td>
                  <td class="mono" style="font-size:12.5px;white-space:nowrap;">${esc(ep.path)}</td>
                  <td class="mono" style="font-size:11.5px;color:var(--muted);">${esc((ep.params || []).join(', ') || '—')}</td>
                  <td style="font-size:12.5px;color:var(--ink-2);">${esc(ep.description)}</td>
                </tr>
              `).join('')}
            </tbody>
          </table>
        </div>
      </div>
    `;
    modal.querySelector('#util-close')?.addEventListener('click', () => modal.classList.add('hidden'));
    modal.querySelector('#copy-curl-btn')?.addEventListener('click', () => {
      navigator.clipboard?.writeText(curlEx).then(() => showToast('Copied curl command!'));
    });
  } catch (err) {
    modal.innerHTML = `<div class="casenote-sheet" style="max-width:600px;"><div class="empty-state">Failed to load schema: ${esc(err.message)}</div><button type="button" id="util-close" class="btn btn-sm" style="margin-top:8px;">Close</button></div>`;
    modal.querySelector('#util-close')?.addEventListener('click', () => modal.classList.add('hidden'));
  }
}

function openSlideDeckModal() {
  const d = state.data;
  const modal = $('utility-modal');
  if (!d || !modal) { showToast('Load a gene first to generate the 3-slide deck.'); return; }
  const h = d.human || {};
  const z = d.selectedZebrafish || {};
  const m = d.selectedMouse || {};
  const g = h.gnomad || {};
  const pv = state.parsedVariant;
  const moi = computeInheritanceModelMap(d, state.moiOverride);
  const comp = computeGeneticCompensationRisk(d);
  const ess = computeEssentialityRisk(d);
  const conc = computePhenotypeConcordance(h.hpo?.items || [], z.phenotypes?.items || [], m.phenotypes?.items || [], m.impc?.phenotypes || []);
  const lines = recommendTransgenicLines(d, conc);
  const fg = state.f0Guides;
  let slideIdx = 0;

  const slides = [
    {
      kicker: 'Slide 1 of 3 · Clinical Case & Validity',
      title: `${h.symbol || state.query}${pv?.label ? ` · ${pv.label}` : ''}`,
      body: `
        <div style="display:grid;grid-template-columns:1fr 1fr;gap:14px;">
          <div class="edit-card">
            <div class="insilico-lbl">Human Disease &amp; Identifiers</div>
            <div style="font-size:13px;font-weight:600;margin:4px 0;">${esc(h.name || '')}</div>
            <div style="font-size:13px;color:var(--ink-2);">HGNC: ${esc(h.hgncId || '—')} · OMIM: ${esc(h.omimGeneId || '—')}</div>
            <div style="font-size:13px;color:var(--ink-2);">MANE: ${esc(h.maneSelect?.refseqId || '—')}</div>
            <div style="font-size:13px;margin-top:6px;"><strong>PanelApp Green:</strong> ${h.panelApp?.greenCount ?? 0} · <strong>GenCC:</strong> ${esc(h.gencc?.items?.[0]?.classification || '—')} · <strong>Orphanet:</strong> ${h.orphadata?.total ?? 0}</div>
          </div>
          <div class="edit-card">
            <div class="insilico-lbl">gnomAD v4.1 Constraint &amp; MOI</div>
            <div style="font-size:13px;margin:6px 0;"><strong>pLI:</strong> ${g.pLI != null ? Number(g.pLI).toFixed(2) : '—'} · <strong>LOEUF:</strong> ${g.oe_lof_upper != null ? Number(g.oe_lof_upper).toFixed(2) : '—'} · <strong>mis_z:</strong> ${g.mis_z != null ? Number(g.mis_z).toFixed(2) : '—'}</div>
            <div style="font-size:13px;color:var(--ink-2);"><strong>MOI Strategy (${esc(moi.label)}):</strong> ${esc(moi.rationale)}</div>
            <div style="font-size:13px;margin-top:6px;"><strong>ClinVar variants:</strong> ${fmtNum(h.clinvar?.total ?? 0)} · <strong>Drugs (OT):</strong> ${fmtNum(h.drugs?.total ?? 0)}</div>
          </div>
        </div>
      `,
    },
    {
      kicker: 'Slide 2 of 3 · Orthology, Duplication & Risk',
      title: `${h.symbol} ↔ ${z.symbol || '—'} (ZF) · ${m.symbol || '—'} (MM)`,
      body: `
        <div style="display:grid;grid-template-columns:1fr 1fr;gap:14px;">
          <div class="edit-card">
            <div class="insilico-lbl">Zebrafish (<em>Danio rerio</em>)</div>
            <div style="font-size:14px;font-weight:700;margin:4px 0;">${esc(z.symbol || 'Not mapped')} ${z.orthology?.pctId ? `(${Math.round(z.orthology.pctId)}% id)` : ''}</div>
            <div style="font-size:13px;">Alleles: ${fmtNum(z.alleles?.total ?? 0)} · Phenotypes: ${fmtNum(z.phenotypes?.total ?? 0)}</div>
            <div style="font-size:13px;">Ohnologs: <strong>${d.zebrafishOrthologs?.length || 0}</strong>${d.hasOhnologDuplication ? ' (WGD duplicated!)' : ' (1:1)'}</div>
            <div style="font-size:13px;margin-top:6px;"><strong>NMD Adaptation:</strong> ${esc(comp.label)}</div>
            <div style="font-size:13px;"><strong>Maternal Trap:</strong> ${esc(z.maternalFlag?.label || z.maternalFlag?.level || 'low')}</div>
          </div>
          <div class="edit-card">
            <div class="insilico-lbl">Mouse (<em>Mus musculus</em>)</div>
            <div style="font-size:14px;font-weight:700;margin:4px 0;">${esc(m.symbol || 'Not mapped')} ${m.orthology?.pctId ? `(${Math.round(m.orthology.pctId)}% id)` : ''}</div>
            <div style="font-size:13px;">Alleles: ${fmtNum(m.alleles?.total ?? 0)} · Phenotypes: ${fmtNum(m.phenotypes?.total ?? 0)}</div>
            <div style="font-size:13px;">IMPC viability: <strong>${esc(m.impc?.lethalityFlag || 'Viable / unflagged')}</strong></div>
            <div style="font-size:13px;margin-top:6px;"><strong>Essentiality Risk:</strong> ${esc(ess.label)}</div>
            <div style="font-size:13px;"><strong>Rescue Length:</strong> ${esc(h.rescueFeasibility?.label || '—')}</div>
          </div>
        </div>
      `,
    },
    {
      kicker: 'Slide 3 of 3 · Recommended Model & CRISPR Plan',
      title: `Action Plan — ${h.symbol}${pv?.label ? ` ${pv.label}` : ''}`,
      body: `
        <div style="display:grid;grid-template-columns:1fr 1fr;gap:14px;">
          <div class="edit-card">
            <div class="insilico-lbl">Zebrafish Plan (2–4 Weeks)</div>
            <div style="font-size:13px;margin-top:5px;">${esc(moi.fish)}</div>
            ${fg?.topGuides?.[0] ? `<div style="font-size:12.5px;margin-top:8px;"><strong>Top Lin 2025 gRNA:</strong> <code class="mono">${esc(fg.topGuides[0].spacer)}</code> (${esc(fg.topGuides[0].pam)}, aa ${fg.topGuides[0].cutAa})</div>` : ''}
            ${fg?.recommendedPair ? `<div style="font-size:12px;color:var(--muted);">2-guide pair spacing: ${fg.recommendedPair.distanceBp} bp</div>` : ''}
            <div style="font-size:12.5px;margin-top:8px;"><strong>Reporters:</strong> ${lines.slice(0, 2).map((l) => esc(l.line)).join(', ')}</div>
          </div>
          <div class="edit-card">
            <div class="insilico-lbl">Mouse Plan (6–12 Months)</div>
            <div style="font-size:13px;margin-top:5px;">${esc(moi.mouse)}</div>
            <div style="font-size:12.5px;margin-top:8px;"><strong>Essentiality Guidance:</strong> ${esc(ess.recommendation)}</div>
            <div style="font-size:12px;color:var(--muted);margin-top:8px;">Generated via TailFinBase (${new Date().toISOString().slice(0, 10)})</div>
          </div>
        </div>
      `,
    },
  ];

  const render = () => {
    const sl = slides[slideIdx];
    modal.innerHTML = `
      <div class="casenote-sheet" style="max-width:860px;min-height:420px;display:flex;flex-direction:column;justify-content:space-between;">
        <div>
          <div style="display:flex;justify-content:space-between;align-items:center;border-bottom:1px solid var(--border);padding-bottom:10px;margin-bottom:18px;">
            <span class="pill pill-info" style="font-size:11.5px;">${esc(sl.kicker)}</span>
            <div style="display:flex;gap:6px;">
              <button type="button" id="sd-print" class="btn btn-sm">Print / Save PDF</button>
              <button type="button" id="util-close" class="btn btn-sm">Close</button>
            </div>
          </div>
          <h2 style="margin:0 0 16px;font-size:22px;letter-spacing:-0.02em;">${esc(sl.title)}</h2>
          ${sl.body}
        </div>
        <div style="display:flex;justify-content:space-between;align-items:center;border-top:1px solid var(--border);padding-top:12px;margin-top:20px;">
          <button type="button" id="sd-prev" class="btn btn-sm" ${slideIdx === 0 ? 'disabled' : ''}>← Previous</button>
          <span style="font-size:12.5px;color:var(--muted);">TailFinBase Variant Board Presenter</span>
          <button type="button" id="sd-next" class="btn btn-sm btn-primary" ${slideIdx === slides.length - 1 ? 'disabled' : ''}>Next Slide →</button>
        </div>
      </div>
    `;
    modal.querySelector('#util-close')?.addEventListener('click', () => modal.classList.add('hidden'));
    modal.querySelector('#sd-print')?.addEventListener('click', () => window.print());
    modal.querySelector('#sd-prev')?.addEventListener('click', () => { if (slideIdx > 0) { slideIdx--; render(); } });
    modal.querySelector('#sd-next')?.addEventListener('click', () => { if (slideIdx < slides.length - 1) { slideIdx++; render(); } });
  };
  modal.classList.remove('hidden');
  modal.onclick = (e) => { if (e.target === modal) modal.classList.add('hidden'); };
  render();
}

init();
