import { esc, clinSigTone, stageSortRank } from './utils.js';

// ─── 1. Multi-Track Protein Domain & ClinVar Variant Lollipop SVG ───
const DOMAIN_COLORS = {
  Pfam: '#0b6b78',
  Domain: '#0e7490',
  'DNA binding': '#175cd3',
  'Zinc finger': '#0369a1',
  Repeat: '#3f6212',
  Transmembrane: '#475569',
  'Active site': '#b42318',
  'Binding site': '#b54708',
  Motif: '#067647',
  Region: '#64748b',
};

export function mergePrimaryDomains(pfamDomains = [], uniprotFeatures = []) {
  // Prefer Pfam domains (canonical across nearly all proteins including KARS1 & SHH),
  // plus UniProt Domain / DNA binding / Zinc finger / Repeat / Motif that don't duplicate a Pfam interval.
  const primary = pfamDomains.map((d) => ({ ...d, type: 'Pfam', source: 'Pfam' }));
  const uniPrimaryTypes = new Set(['Domain', 'DNA binding', 'Zinc finger', 'Repeat', 'Motif']);
  for (const f of uniprotFeatures) {
    if (!uniPrimaryTypes.has(f.type)) continue;
    const isDup = primary.some((p) => {
      const overlap = Math.max(0, Math.min(p.end, f.end) - Math.max(p.start, f.start));
      const minLen = Math.max(1, Math.min(p.end - p.start, f.end - f.start));
      return overlap / minLen >= 0.7;
    });
    if (!isDup) primary.push({ ...f, source: 'UniProt' });
  }
  primary.sort((a, b) => a.start - b.start || (b.end - b.start) - (a.end - a.start));
  return primary;
}

export function renderDomainTrackSVG({ length, pfamDomains = [], features = [], clinvarItems = [], selectedPos = null, humanSymbol = '', fishLength = 0, mouseLength = 0 }) {
  const primaryDomains = mergePrimaryDomains(pfamDomains, features);
  const tmFeatures = features.filter((f) => f.type === 'Transmembrane');
  const siteFeatures = features.filter((f) => f.type === 'Active site' || f.type === 'Binding site');
  const hasSecondaryTrack = tmFeatures.length > 0 || siteFeatures.length > 0;

  const maxLen = Math.max(
    length || 0,
    ...primaryDomains.map((f) => f.end || 0),
    ...tmFeatures.map((f) => f.end || 0),
    selectedPos || 0,
    100
  );
  const W = 880;
  const padL = 28;
  const padR = 24;
  const trackW = W - padL - padR;
  const xOf = (pos) => padL + (Math.min(Math.max(1, pos), maxLen) / maxLen) * trackW;

  // Greedy row packing for primary domains so zero rectangles ever overlap
  const lanes = [];
  const placedDomains = primaryDomains.slice(0, 24).map((d) => {
    let lane = 0;
    while (lanes[lane] && lanes[lane] > d.start - Math.max(4, Math.round(maxLen * 0.008))) lane++;
    lanes[lane] = d.end;
    return { ...d, lane };
  });
  const numLanes = Math.max(1, lanes.length);
  const laneH = 22;
  const laneGap = 4;
  const domainTrackY = 82;
  const secondaryY = domainTrackY + numLanes * (laneH + laneGap) + 8;
  const axisY = hasSecondaryTrack ? secondaryY + 18 : domainTrackY + numLanes * (laneH + laneGap) + 6;
  const H = axisY + 26;

  // Domain rectangles (clickable to jump alignment to midpoint of domain)
  const domainShapes = placedDomains.map((f) => {
    const x1 = xOf(f.start);
    const x2 = xOf(f.end);
    const w = Math.max(6, x2 - x1);
    const y = domainTrackY + f.lane * (laneH + laneGap);
    const col = DOMAIN_COLORS[f.type] || '#0b6b78';
    const isHit = selectedPos && selectedPos >= f.start && selectedPos <= f.end;
    const rawText = f.description || f.type;
    const maxChars = Math.floor((w - 10) / 5.7);
    const label = maxChars >= 5
      ? `<text x="${(x1 + w / 2).toFixed(1)}" y="${y + 13.5}" text-anchor="middle" fill="#ffffff" font-size="9.5" font-weight="600" font-family="var(--font-sans)">${esc(rawText.length > maxChars ? rawText.slice(0, maxChars - 1) + '…' : rawText)}</text>`
      : '';
    const mid = Math.round((f.start + f.end) / 2);
    return `<g class="domain-block" data-align-pos="${mid}" style="cursor:pointer;">
      <title>${esc(f.source)}${f.id ? ` ${esc(f.id)}` : ''}: ${esc(rawText)} (${f.start}–${f.end} aa) · Click to jump alignment</title>
      <rect x="${x1.toFixed(1)}" y="${y}" width="${w.toFixed(1)}" height="${laneH - 2}" rx="4" fill="${col}" opacity="${isHit ? '1' : '0.88'}" stroke="${isHit ? 'var(--ink)' : 'none'}" stroke-width="${isHit ? '2' : '0'}" />
      ${label}
    </g>`;
  }).join('');

  // Fallback backbone bar behind domains
  const backboneY = domainTrackY + (laneH - 2) / 2 - 4;

  // Secondary track: Transmembrane helices + Active/Binding sites
  let secondarySvg = '';
  if (hasSecondaryTrack) {
    const tmRects = tmFeatures.map((f) => {
      const x1 = xOf(f.start);
      const x2 = xOf(f.end);
      const w = Math.max(3.5, x2 - x1);
      return `<rect x="${x1.toFixed(1)}" y="${secondaryY}" width="${w.toFixed(1)}" height="11" rx="2" fill="${DOMAIN_COLORS.Transmembrane}" opacity="0.82"><title>${esc(f.type)}: ${esc(f.description)} (${f.start}–${f.end} aa)</title></rect>`;
    }).join('');
    const siteTicks = siteFeatures.slice(0, 40).map((f) => {
      const x = xOf(Math.round((f.start + f.end) / 2));
      const col = f.type === 'Active site' ? DOMAIN_COLORS['Active site'] : DOMAIN_COLORS['Binding site'];
      return `<polygon points="${x.toFixed(1)},${secondaryY - 1} ${(x + 4).toFixed(1)},${secondaryY + 5.5} ${x.toFixed(1)},${secondaryY + 12} ${(x - 4).toFixed(1)},${secondaryY + 5.5}" fill="${col}" opacity="0.92" style="cursor:pointer;" data-align-pos="${f.start}"><title>${esc(f.type)}: ${esc(f.description)} (${f.start}${f.end !== f.start ? `–${f.end}` : ''} aa) · Click to jump</title></polygon>`;
    }).join('');
    secondarySvg = `
      <rect x="${padL}" y="${secondaryY + 4}" width="${trackW}" height="3" rx="1.5" fill="var(--border)" />
      ${tmRects}
      ${siteTicks}
    `;
  }

  // ClinVar lollipops — prioritize Pathogenic / Likely Pathogenic over VUS
  const sortedClin = [...clinvarItems].filter((v) => v.position && v.position <= maxLen).sort((a, b) => {
    const score = (v) => (clinSigTone(v.significance) === 'bad' ? 0 : clinSigTone(v.significance) === 'warn' ? 1 : 2);
    return score(a) - score(b);
  });
  const mappedVars = [];
  const seenPos = new Set();
  for (const v of sortedClin) {
    if (seenPos.has(v.position)) continue;
    seenPos.add(v.position);
    mappedVars.push(v);
    if (mappedVars.length >= 30) break;
  }

  const lollipops = mappedVars.map((v, i) => {
    const x = xOf(v.position);
    const tone = clinSigTone(v.significance);
    const col = tone === 'bad' ? 'var(--crimson)' : tone === 'warn' ? 'var(--amber)' : tone === 'good' ? 'var(--emerald)' : 'var(--muted)';
    const stemH = 22 + ((i % 3) * 12);
    const cy = domainTrackY - stemH;
    const isSel = selectedPos && Math.abs(v.position - selectedPos) === 0;
    return `<g class="lollipop" data-pos="${v.position}" data-var="${esc(v.proteinChange || '')}" style="cursor:pointer;">
      <title>${esc(v.proteinChange || v.title)} — ${esc(v.significance)}${v.traits?.[0] ? ` (${esc(v.traits[0])})` : ''} · Click to align</title>
      <line x1="${x.toFixed(1)}" y1="${domainTrackY - 1}" x2="${x.toFixed(1)}" y2="${cy}" stroke="${col}" stroke-width="${isSel ? 2.4 : 1.3}" opacity="0.88" />
      <circle cx="${x.toFixed(1)}" cy="${cy}" r="${isSel ? 6 : 4.2}" fill="${col}" stroke="var(--surface)" stroke-width="1.5" />
    </g>`;
  }).join('');

  // Queried variant vertical pin spanning ALL tracks
  let selectedPin = '';
  if (selectedPos && selectedPos >= 1 && selectedPos <= maxLen) {
    const x = xOf(selectedPos);
    const pillW = 72;
    const pillX = Math.max(padL, Math.min(W - padR - pillW, x - pillW / 2));
    selectedPin = `<g>
      <line x1="${x.toFixed(1)}" y1="20" x2="${x.toFixed(1)}" y2="${axisY}" stroke="var(--accent)" stroke-width="2" stroke-dasharray="3 2" />
      <polygon points="${x.toFixed(1)},26 ${(x - 5.5).toFixed(1)},17 ${(x + 5.5).toFixed(1)},17" fill="var(--accent)" />
      <rect x="${pillX.toFixed(1)}" y="2" width="${pillW}" height="17" rx="4" fill="var(--accent)" />
      <text x="${(pillX + pillW / 2).toFixed(1)}" y="14" text-anchor="middle" fill="#ffffff" font-size="10" font-weight="700" font-family="var(--font-mono)">pos ${selectedPos}</text>
    </g>`;
  }

  // Ruler ticks
  const tickCount = 6;
  const ticks = [];
  for (let i = 0; i <= tickCount; i++) {
    const pos = Math.round((maxLen * i) / tickCount) || 1;
    const x = xOf(pos);
    ticks.push(`<g><line x1="${x.toFixed(1)}" y1="${axisY}" x2="${x.toFixed(1)}" y2="${axisY + 5}" stroke="var(--border-strong)" /><text x="${x.toFixed(1)}" y="${axisY + 18}" text-anchor="${i === 0 ? 'start' : i === tickCount ? 'end' : 'middle'}" fill="var(--muted)" font-size="10.5" font-family="var(--font-mono)">${pos}</text></g>`);
  }

  const usedTypes = [...new Set(placedDomains.map((f) => f.type))];
  const legendItems = usedTypes.map((t) => `<span><span class="legend-dot" style="background:${DOMAIN_COLORS[t] || '#64748b'};"></span>${esc(t)}</span>`);
  if (tmFeatures.length) legendItems.push(`<span><span class="legend-dot" style="background:${DOMAIN_COLORS.Transmembrane};border-radius:2px;"></span>Transmembrane (${tmFeatures.length})</span>`);
  if (siteFeatures.some((f) => f.type === 'Active site')) legendItems.push(`<span><span class="legend-dot" style="background:${DOMAIN_COLORS['Active site']};"></span>Active site</span>`);
  if (siteFeatures.some((f) => f.type === 'Binding site')) legendItems.push(`<span><span class="legend-dot" style="background:${DOMAIN_COLORS['Binding site']};"></span>Ligand binding site</span>`);
  legendItems.push(`<span><span class="legend-dot" style="background:var(--crimson);"></span>ClinVar Pathogenic</span>`);
  legendItems.push(`<span><span class="legend-dot" style="background:var(--amber);"></span>ClinVar VUS</span>`);
  const lenParts = [`Human ${maxLen} aa`];
  if (fishLength) lenParts.push(`Zebrafish ${fishLength} aa`);
  if (mouseLength) lenParts.push(`Mouse ${mouseLength} aa`);
  legendItems.push(`<span class="mono" style="margin-left:auto;">${lenParts.join(' · ')}</span>`);

  return `
    <div style="font-size:11.5px;font-weight:600;color:var(--muted);margin-bottom:4px;">
      ${esc(humanSymbol)} Multi-Track Domain Map (${primaryDomains.length} Pfam/UniProt domains${tmFeatures.length ? `, ${tmFeatures.length} TM helices` : ''}${siteFeatures.length ? `, ${siteFeatures.length} active/binding sites` : ''}) — Click any lollipop, domain, or site
    </div>
    <div class="domain-track-wrap">
      <svg viewBox="0 0 ${W} ${H}" width="100%" style="min-width:600px;display:block;" role="img" aria-label="${esc(humanSymbol)} Pfam and UniProt domains, active sites, and ClinVar variants">
        <line x1="${padL}" y1="${axisY}" x2="${W - padR}" y2="${axisY}" stroke="var(--border)" />
        <rect x="${padL}" y="${backboneY}" width="${trackW}" height="8" rx="4" fill="var(--surface-3)" stroke="var(--border)" />
        ${domainShapes}
        ${secondarySvg}
        ${lollipops}
        ${selectedPin}
        ${ticks.join('')}
      </svg>
    </div>
    <div class="domain-legend">${legendItems.join('')}</div>
  `;
}

// ─── 2. Pairwise Amino-Acid Alignment Strip ───
export function renderAlignmentStrip(analysis, humanSymbol = 'Human', fishSymbol = 'Zebrafish') {
  if (!analysis || analysis.outOfRange || !analysis.window?.length) return '';
  const colsHtml = analysis.window.map((c) => {
    const isTarget = c.idx === analysis.targetIdx;
    const matchChar = c.status === 'id' ? '|' : c.status === 'sim' ? ':' : c.status === 'gap' ? ' ' : '·';
    const showHPos = c.hPos && (isTarget || c.hPos % 10 === 0);
    const showFPos = c.fPos && (isTarget || c.fPos % 10 === 0);
    return `<button type="button" class="align-col ${isTarget ? 'target' : ''}" ${c.hPos ? `data-align-pos="${c.hPos}"` : 'disabled'} title="Human ${c.hAA}${c.hPos ?? '–'} ↔ ${esc(fishSymbol)} ${c.fAA}${c.fPos ?? '–'} (${c.status})">
      <span class="align-pos">${showHPos ? c.hPos : ''}</span>
      <span class="align-aa ${c.status}">${esc(c.hAA)}</span>
      <span class="align-match">${matchChar}</span>
      <span class="align-aa ${c.status}">${esc(c.fAA)}</span>
      <span class="align-pos">${showFPos ? c.fPos : ''}</span>
    </button>`;
  }).join('');

  return `
    <div class="align-box">
      <div class="align-row-labels">
        <span><strong class="mono">${esc(humanSymbol)}</strong> (top) vs. <strong class="mono" style="font-style:italic;color:var(--accent);">${esc(fishSymbol)}</strong> (bottom) — click any column to jump</span>
        <span><strong>|</strong> identical &nbsp; <strong>:</strong> similar &nbsp; <strong>·</strong> mismatch</span>
      </div>
      <div class="align-grid">${colsHtml}</div>
    </div>
  `;
}

// ─── 3. Bgee Developmental Expression Heatmap Matrix ───
function heatColor(score) {
  if (score >= 85) return { bg: '#0b6b78', fg: '#ffffff' };
  if (score >= 70) return { bg: '#1e8592', fg: '#ffffff' };
  if (score >= 55) return { bg: '#56aeb8', fg: '#062c32' };
  if (score >= 40) return { bg: '#a3d5db', fg: '#0b3a42' };
  return { bg: '#d8ecef', fg: '#1e464d' };
}

export function renderExpressionHeatmap(calls = []) {
  if (!calls.length) return '<div class="empty-state">No Bgee RNA-Seq expression matrix calls available for this gene.</div>';

  const tissueMax = new Map();
  for (const c of calls) {
    tissueMax.set(c.anatomy, Math.max(tissueMax.get(c.anatomy) || 0, c.score));
  }
  const tissues = [...tissueMax.entries()].sort((a, b) => b[1] - a[1]).slice(0, 12).map(([t]) => t);
  const tissueSet = new Set(tissues);

  // Choose top 9 stages with highest coverage across those top tissues, then sort chronologically
  const stageCounts = new Map();
  for (const c of calls) {
    if (!tissueSet.has(c.anatomy)) continue;
    stageCounts.set(c.stage, (stageCounts.get(c.stage) || 0) + 1);
  }
  const stages = [...stageCounts.entries()]
    .sort((a, b) => b[1] - a[1])
    .slice(0, 9)
    .map(([s]) => s)
    .sort((a, b) => stageSortRank(a) - stageSortRank(b) || a.localeCompare(b));

  const cellMap = new Map();
  for (const c of calls) {
    const key = `${c.anatomy}||${c.stage}`;
    const prev = cellMap.get(key);
    if (!prev || c.score > prev.score) cellMap.set(key, c);
  }

  const headCells = stages.map((s) => `<th class="stage-hdr" title="${esc(s)}">${esc(s.length > 18 ? s.slice(0, 16) + '…' : s)}</th>`).join('');
  const rows = tissues.map((t) => {
    const tds = stages.map((s) => {
      const c = cellMap.get(`${t}||${s}`);
      if (!c) return `<td class="heat-cell" style="background:var(--surface-2);color:var(--subtle);">—</td>`;
      const col = heatColor(c.score);
      return `<td class="heat-cell" style="background:${col.bg};color:${col.fg};" title="${esc(t)} @ ${esc(s)}&#10;Score: ${c.score.toFixed(1)}/100 (${esc(c.quality)})&#10;p-value: ${esc(c.pValue)}">${Math.round(c.score)}</td>`;
    }).join('');
    return `<tr><th>${esc(t)}</th>${tds}</tr>`;
  }).join('');

  return `
    <div class="heatmap-wrap">
      <table class="heatmap-table">
        <thead><tr><th>Anatomy (UBERON)</th>${headCells}</tr></thead>
        <tbody>${rows}</tbody>
      </table>
    </div>
    <div class="domain-legend" style="margin-top:10px;">
      <span>Bgee expression score (0–100):</span>
      <span style="display:inline-flex;align-items:center;gap:4px;"><span class="legend-dot" style="background:#d8ecef;border-radius:2px;"></span>Low</span>
      <span style="display:inline-flex;align-items:center;gap:4px;"><span class="legend-dot" style="background:#a3d5db;border-radius:2px;"></span>Moderate</span>
      <span style="display:inline-flex;align-items:center;gap:4px;"><span class="legend-dot" style="background:#56aeb8;border-radius:2px;"></span>High</span>
      <span style="display:inline-flex;align-items:center;gap:4px;"><span class="legend-dot" style="background:#0b6b78;border-radius:2px;"></span>Very high</span>
    </div>
  `;
}

// ─── 4. Interactive STRING Zebrafish PPI Network SVG ───
export function renderStringNetworkSVG(centerSymbol, partners = []) {
  if (!partners.length) return '<div class="empty-state">No STRING zebrafish protein interaction partners found.</div>';
  const W = 440;
  const H = 340;
  const cx = W / 2;
  const cy = H / 2;
  const R = 118;
  const list = partners.slice(0, 12);

  const edges = list.map((p, i) => {
    const angle = (i / list.length) * Math.PI * 2 - Math.PI / 2;
    const nx = cx + Math.cos(angle) * R;
    const ny = cy + Math.sin(angle) * R;
    const strokeW = 1.2 + p.score * 3.2;
    const col = p.score >= 0.9 ? 'var(--accent)' : p.score >= 0.7 ? 'var(--blue)' : 'var(--border-strong)';
    return `<line x1="${cx}" y1="${cy}" x2="${nx.toFixed(1)}" y2="${ny.toFixed(1)}" stroke="${col}" stroke-width="${strokeW.toFixed(1)}" opacity="0.65"><title>${esc(centerSymbol)} ↔ ${esc(p.partner)}: combined score ${p.score.toFixed(3)}</title></line>`;
  }).join('');

  const nodes = list.map((p, i) => {
    const angle = (i / list.length) * Math.PI * 2 - Math.PI / 2;
    const nx = cx + Math.cos(angle) * R;
    const ny = cy + Math.sin(angle) * R;
    const r = 17 + Math.round(p.score * 6);
    const fill = p.experimental >= 0.5 ? 'var(--emerald-soft)' : 'var(--surface)';
    const stroke = p.experimental >= 0.5 ? 'var(--emerald)' : 'var(--accent)';
    return `<g class="net-node" data-jump-gene="${esc(p.partner)}">
      <title>Explore ${esc(p.partner)} in TailFinBase&#10;Combined score: ${p.score.toFixed(3)} · Exp: ${p.experimental.toFixed(2)} · DB: ${p.database.toFixed(2)}</title>
      <circle cx="${nx.toFixed(1)}" cy="${ny.toFixed(1)}" r="${r}" fill="${fill}" stroke="${stroke}" stroke-width="2" />
      <text x="${nx.toFixed(1)}" y="${(ny + 3.5).toFixed(1)}" text-anchor="middle" fill="var(--ink)" font-size="9.5" font-weight="600" font-style="italic" font-family="var(--font-mono)">${esc(p.partner.length > 8 ? p.partner.slice(0, 7) + '…' : p.partner)}</text>
    </g>`;
  }).join('');

  return `
    <div class="network-svg-box">
      <svg viewBox="0 0 ${W} ${H}" width="100%" style="max-width:440px;display:block;" role="img" aria-label="STRING zebrafish interaction network for ${esc(centerSymbol)}">
        ${edges}
        ${nodes}
        <g>
          <circle cx="${cx}" cy="${cy}" r="30" fill="var(--accent)" stroke="var(--surface)" stroke-width="3" />
          <text x="${cx}" y="${cy + 4}" text-anchor="middle" fill="#ffffff" font-size="11.5" font-weight="700" font-style="italic" font-family="var(--font-mono)">${esc(centerSymbol)}</text>
        </g>
      </svg>
      <div style="font-size:11px;color:var(--muted);margin-top:4px;">Green nodes = experimental evidence ≥ 0.5 · Click any partner to explore</div>
    </div>
  `;
}

// ─── 5. Daniocell Single-Cell Expression (3–120 hpf Timecourse + Cell-Type Dot Plot) ───
function dcColor(val, maxVal) {
  const r = maxVal > 0 ? Math.min(1, val / maxVal) : 0;
  if (r >= 0.8) return '#085560';
  if (r >= 0.6) return '#0b6b78';
  if (r >= 0.4) return '#278f9c';
  if (r >= 0.2) return '#66b5bf';
  return '#a8d7dd';
}

export function renderDaniocellTimecourseSVG(stages = [], stageMean = [], stagePct = []) {
  if (!stages.length || !stageMean.length) return '';
  const W = 540;
  const H = 190;
  const padL = 38;
  const padR = 14;
  const padT = 18;
  const padB = 42;
  const plotW = W - padL - padR;
  const plotH = H - padT - padB;
  const maxMean = Math.max(0.1, ...stageMean);
  const bw = plotW / stages.length;

  const bars = stages.map((st, i) => {
    const val = stageMean[i] || 0;
    const pct = stagePct[i] || 0;
    const bh = Math.max(2, (val / maxMean) * plotH);
    const x = padL + i * bw + bw * 0.16;
    const y = padT + plotH - bh;
    const col = dcColor(val, maxMean);
    return `<g>
      <title>${esc(st)} hpf · Mean log-expr: ${val.toFixed(2)} · ${pct.toFixed(1)}% cells expressing</title>
      <rect x="${x.toFixed(1)}" y="${y.toFixed(1)}" width="${(bw * 0.68).toFixed(1)}" height="${bh.toFixed(1)}" rx="3" fill="${col}" />
      <text x="${(padL + i * bw + bw / 2).toFixed(1)}" y="${H - 22}" text-anchor="middle" fill="var(--muted)" font-size="9" font-family="var(--font-mono)" transform="rotate(-35 ${(padL + i * bw + bw / 2).toFixed(1)} ${H - 22})">${esc(st)}</text>
    </g>`;
  }).join('');

  return `
    <svg viewBox="0 0 ${W} ${H}" width="100%" style="display:block;" role="img" aria-label="Daniocell expression across developmental stages 3 to 120 hpf">
      <line x1="${padL}" y1="${padT}" x2="${padL}" y2="${padT + plotH}" stroke="var(--border-strong)" />
      <line x1="${padL}" y1="${padT + plotH}" x2="${W - padR}" y2="${padT + plotH}" stroke="var(--border-strong)" />
      <text x="${padL - 6}" y="${padT + 8}" text-anchor="end" fill="var(--muted)" font-size="9.5" font-family="var(--font-mono)">${maxMean.toFixed(2)}</text>
      <text x="${padL - 6}" y="${padT + plotH}" text-anchor="end" fill="var(--muted)" font-size="9.5" font-family="var(--font-mono)">0</text>
      <text x="${padL + plotW / 2}" y="${H - 2}" text-anchor="middle" fill="var(--muted)" font-size="10" font-weight="600">Developmental window (hpf)</text>
      ${bars}
    </svg>
  `;
}

export function renderDaniocellDotPlot(topCellTypes = [], compact = false) {
  if (!topCellTypes.length) return '<div class="empty-state">No Daniocell cell-type expression above threshold.</div>';
  const list = topCellTypes.slice(0, compact ? 10 : 18);
  const maxMean = Math.max(0.05, ...list.map((c) => c.mean));
  const maxPct = Math.max(5, ...list.map((c) => c.pct));

  return `
    <div>
      ${list.map((c) => {
        const r = Math.max(3.5, Math.min(12.5, Math.sqrt(Math.max(0, c.pct) / maxPct) * 12.5));
        const col = dcColor(c.mean, maxMean);
        return `<div class="dc-dot-row">
          <div style="min-width:0;">
            <div class="dc-ct-name">${esc(c.name)}</div>
            <div class="dc-ct-meta">${esc(c.tissue || c.subset || '')}${c.stage ? ` · ${esc(c.stage)}` : ''}${c.cells ? ` · ${c.cells.toLocaleString()} cells` : ''}${c.zfa ? ` · <span class="mono">${esc(c.zfa)}</span>` : ''}</div>
          </div>
          <div class="dc-dot-cell" title="${esc(c.name)}: ${c.pct.toFixed(1)}% cells expressing, mean log-expr ${c.mean.toFixed(2)}">
            <svg width="28" height="28" viewBox="0 0 28 28"><circle cx="14" cy="14" r="${r.toFixed(1)}" fill="${col}" /></svg>
          </div>
          <div class="dc-dot-stats">${c.pct.toFixed(1)}% · ${c.mean.toFixed(2)}</div>
        </div>`;
      }).join('')}
      <div class="domain-legend" style="margin-top:8px;">
        <span>Dot size = % cells expressing (&gt;0 UMI)</span>
        <span>Color = mean log-normalized expr</span>
      </div>
    </div>
  `;
}

// ─── 6. Ohnolog Dual-Line Developmental Timecourse SVG (gene-a vs gene-b) ───
export function renderOhnologDualTimecourseSVG(diff) {
  if (!diff?.stages?.length) return '';
  const { stages, geneA, geneB } = diff;
  const W = 540;
  const H = 175;
  const padL = 38;
  const padR = 16;
  const padT = 18;
  const padB = 40;
  const plotW = W - padL - padR;
  const plotH = H - padT - padB;
  const allVals = [...(geneA.stageMean || []), ...(geneB.stageMean || []), 0.1];
  const maxVal = Math.max(...allVals);
  const xOf = (i) => padL + (i / Math.max(1, stages.length - 1)) * plotW;
  const yOf = (v) => padT + plotH - (Math.max(0, v) / maxVal) * plotH;

  const mkPath = (arr) => arr?.length
    ? arr.map((v, i) => `${i === 0 ? 'M' : 'L'}${xOf(i).toFixed(1)},${yOf(v).toFixed(1)}`).join(' ')
    : '';
  const mkDots = (arr, col, sym) => (arr || []).map((v, i) =>
    `<circle cx="${xOf(i).toFixed(1)}" cy="${yOf(v).toFixed(1)}" r="3.1" fill="${col}"><title>${esc(sym)} at ${esc(stages[i])} hpf: mean ${v.toFixed(2)}</title></circle>`
  ).join('');

  const ticks = stages.map((st, i) =>
    i % 2 === 0 || i === stages.length - 1
      ? `<text x="${xOf(i).toFixed(1)}" y="${H - 20}" text-anchor="middle" fill="var(--muted)" font-size="8.5" font-family="var(--font-mono)" transform="rotate(-25 ${xOf(i).toFixed(1)} ${H - 20})">${esc(st)}</text>`
      : ''
  ).join('');

  return `
    <svg viewBox="0 0 ${W} ${H}" width="100%" style="display:block;" role="img" aria-label="Ohnolog expression comparison across 3 to 120 hpf">
      <line x1="${padL}" y1="${padT}" x2="${padL}" y2="${padT + plotH}" stroke="var(--border-strong)" />
      <line x1="${padL}" y1="${padT + plotH}" x2="${W - padR}" y2="${padT + plotH}" stroke="var(--border-strong)" />
      <text x="${padL - 6}" y="${padT + 8}" text-anchor="end" fill="var(--muted)" font-size="9" font-family="var(--font-mono)">${maxVal.toFixed(2)}</text>
      <text x="${padL - 6}" y="${padT + plotH}" text-anchor="end" fill="var(--muted)" font-size="9" font-family="var(--font-mono)">0</text>
      <text x="${padL + plotW / 2}" y="${H - 2}" text-anchor="middle" fill="var(--muted)" font-size="9.5" font-weight="600">Developmental window (hpf)</text>
      ${geneA.found ? `<path d="${mkPath(geneA.stageMean)}" fill="none" stroke="#0b6b78" stroke-width="2.4" />${mkDots(geneA.stageMean, '#0b6b78', geneA.symbol)}` : ''}
      ${geneB.found ? `<path d="${mkPath(geneB.stageMean)}" fill="none" stroke="#d97706" stroke-width="2.2" stroke-dasharray="5 3" />${mkDots(geneB.stageMean, '#d97706', geneB.symbol)}` : ''}
      ${ticks}
    </svg>
    <div class="domain-legend" style="margin-top:4px;">
      <span><span class="legend-dot" style="background:#0b6b78;"></span><em>${esc(geneA.symbol)}</em> (solid)</span>
      <span><span class="legend-dot" style="background:#d97706;"></span><em>${esc(geneB.symbol)}</em> (dashed)</span>
    </div>
  `;
}

// ─── 7. 6-Species Evolutionary Conservation Micro-MSA Block ───
export function renderMicroMSABlock(msa, targetPos, radius = 12) {
  if (!msa?.species?.length || !targetPos) return '';
  const hLen = msa.hLen || msa.species[0].seq.length;
  const pos = Math.min(Math.max(1, Number(targetPos)), hLen);
  const start = Math.max(0, pos - 1 - radius);
  const end = Math.min(hLen, pos + radius);
  const refSeq = msa.species[0].seq;
  const totalSp = msa.species.length;

  const indices = [];
  for (let i = start; i < end; i++) indices.push(i);

  const headerCells = indices.map((i) => {
    const p = i + 1;
    const isT = p === pos;
    return `<div class="msa-cell msa-pos ${isT ? 'target' : ''}">${isT || p % 5 === 0 ? p : ''}</div>`;
  }).join('');

  const consBars = indices.map((i) => {
    const refAA = refSeq[i];
    let matches = 0;
    for (const sp of msa.species) if (sp.seq[i] === refAA && refAA !== '-') matches++;
    const pct = Math.round((matches / totalSp) * 100);
    const col = pct === 100 ? 'var(--emerald)' : pct >= 67 ? 'var(--accent)' : pct >= 50 ? 'var(--amber)' : 'var(--border-strong)';
    return `<div class="msa-cell" title="pos ${i + 1}: ${matches}/${totalSp} identical"><div class="msa-bar-v" style="height:${Math.max(3, Math.round((matches / totalSp) * 16))}px;background:${col};"></div></div>`;
  }).join('');

  const speciesRows = msa.species.map((sp, rIdx) => {
    const cells = indices.map((i) => {
      const aa = sp.seq[i] || '-';
      const refAA = refSeq[i];
      const isT = i + 1 === pos;
      const cls = rIdx === 0 ? 'ref' : aa === '-' ? 'gap' : aa === refAA ? 'id' : 'mis';
      return `<button type="button" class="msa-cell msa-aa ${cls} ${isT ? 'target' : ''}" data-align-pos="${i + 1}" title="${esc(sp.name)} pos ${i + 1}: ${aa}">${esc(aa)}</button>`;
    }).join('');
    return `<div class="msa-row">
      <div class="msa-label" title="${esc(sp.name)} (${sp.percId}% overall identity)"><strong>${esc(sp.code)}</strong> <span>${sp.percId}%</span></div>
      <div class="msa-strip" style="grid-template-columns:repeat(${indices.length}, minmax(20px, 1fr));">${cells}</div>
    </div>`;
  }).join('');

  return `
    <div class="msa-box">
      <div class="align-row-labels" style="margin-bottom:6px;">
        <span><strong>6-Species Evolutionary Conservation Block</strong> (click any column to jump)</span>
        <span>Green bar = ${totalSp}/${totalSp} identical</span>
      </div>
      <div class="msa-scroll">
        <div class="msa-row">
          <div class="msa-label" style="color:var(--subtle);">Pos</div>
          <div class="msa-strip" style="grid-template-columns:repeat(${indices.length}, minmax(20px, 1fr));">${headerCells}</div>
        </div>
        ${speciesRows}
        <div class="msa-row" style="margin-top:2px;">
          <div class="msa-label" style="color:var(--subtle);">Cons</div>
          <div class="msa-strip" style="grid-template-columns:repeat(${indices.length}, minmax(20px, 1fr));align-items:end;height:18px;">${consBars}</div>
        </div>
      </div>
    </div>
  `;
}

// ─── #10: Manuscript / Methods Publication-Ready Vector SVG Figure Pack ───
const FIG_FONT = 'system-ui, -apple-system, Helvetica, Arial, sans-serif';
const FIG_MONO = 'ui-monospace, SFMono-Regular, Menlo, Consolas, monospace';

export function buildFigAConservationSVG({ data, parsedVariant = null } = {}) {
  const h = data?.human || {};
  const z = data?.selectedZebrafish || {};
  const m = data?.selectedMouse || {};
  const sym = h.symbol || data?.query || 'GENE';
  const len = Math.max(100, Number(h.uniprot?.length || h.maneSelect?.proteinLength || 600));
  const doms = (h.pfamDomains?.length ? h.pfamDomains : (h.uniprot?.features || []).filter((f) => /domain|repeat|zinc finger|homeobox/i.test(f.type || '') && f.end > f.start)).slice(0, 6);
  const cc = h.clinvarConservation || {};
  const plp = cc.plpMissense || {};
  const vus = cc.vusMissense || {};
  const blb = cc.blbMissense || {};
  const og = h.orthologyGroup;
  const cg = h.clingenDosage;

  const trackX = 60;
  const trackW = 800;
  const trackY = 128;
  const scaleX = (pos) => trackX + Math.max(0, Math.min(1, pos / len)) * trackW;
  const domColors = ['#0ea5e9', '#10b981', '#6366f1', '#f59e0b', '#14b8a6', '#8b5cf6'];

  const domRects = doms.map((d, idx) => {
    const x1 = scaleX(Number(d.start) || 1);
    const x2 = scaleX(Number(d.end) || len * 0.2);
    const w = Math.max(14, x2 - x1);
    const col = domColors[idx % domColors.length];
    const lbl = String(d.name || d.description || 'Domain').slice(0, 22);
    return `
      <rect x="${x1.toFixed(1)}" y="${trackY - 14}" width="${w.toFixed(1)}" height="28" rx="6" fill="${col}" fill-opacity="0.88" stroke="#0f172a" stroke-opacity="0.18" stroke-width="1"/>
      ${w >= 58 ? `<text x="${(x1 + w / 2).toFixed(1)}" y="${trackY + 4}" text-anchor="middle" fill="#ffffff" font-size="10.5" font-weight="600" font-family="${FIG_FONT}">${esc(lbl)}</text>` : ''}
    `;
  }).join('');

  const varPin = parsedVariant?.pos ? (() => {
    const vx = scaleX(parsedVariant.pos);
    const lbl = `p.${parsedVariant.raw || parsedVariant.pos}`;
    return `
      <line x1="${vx.toFixed(1)}" y1="${trackY - 40}" x2="${vx.toFixed(1)}" y2="${trackY - 14}" stroke="#dc2626" stroke-width="2"/>
      <circle cx="${vx.toFixed(1)}" cy="${trackY - 40}" r="5" fill="#dc2626"/>
      <text x="${vx.toFixed(1)}" y="${trackY - 50}" text-anchor="middle" fill="#991b1b" font-size="11" font-weight="700" font-family="${FIG_MONO}">${esc(lbl)}</text>
    `;
  })() : '';

  const barRow = (label, pct, benchPct, y, color, sub) => {
    const bx = 250;
    const bw = 490;
    const val = pct == null ? 0 : Math.max(0, Math.min(100, pct));
    const benchX = benchPct != null ? bx + (benchPct / 100) * bw : null;
    return `
      <text x="60" y="${y + 13}" fill="#0f172a" font-size="12" font-weight="600" font-family="${FIG_FONT}">${esc(label)}</text>
      <rect x="${bx}" y="${y}" width="${bw}" height="18" rx="9" fill="#e2e8f0"/>
      ${pct != null ? `<rect x="${bx}" y="${y}" width="${((val / 100) * bw).toFixed(1)}" height="18" rx="9" fill="${color}"/>` : ''}
      ${benchX != null ? `<line x1="${benchX.toFixed(1)}" y1="${y - 3}" x2="${benchX.toFixed(1)}" y2="${y + 21}" stroke="#0f172a" stroke-width="2" stroke-dasharray="3,2"/>` : ''}
      <text x="${bx + bw + 14}" y="${y + 13}" fill="#0f172a" font-size="11.5" font-weight="700" font-family="${FIG_MONO}">${pct != null ? `${pct.toFixed(1)}%` : '—'} <tspan fill="#64748b" font-weight="400">${esc(sub)}</tspan></text>
    `;
  };

  const badges = [
    og?.cnt ? `H:M:Z ${og.cnt[0]}:${og.cnt[1]}:${og.cnt[2]}` : null,
    cg ? `ClinGen HI:${cg.hi} / TS:${cg.ts}` : null,
    z.symbol ? `ZF: ${z.symbol}` : null,
    m.symbol ? `MM: ${m.symbol}` : null,
  ].filter(Boolean).join('   ·   ');

  return `<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 920 365" width="920" height="365">
  <rect width="920" height="365" rx="12" fill="#ffffff" stroke="#e2e8f0" stroke-width="1.5"/>
  <text x="60" y="38" fill="#0f172a" font-size="19" font-weight="700" font-family="${FIG_FONT}">${esc(sym)} — Cross-Species Domains &amp; ClinVar AA Conservation</text>
  <text x="60" y="58" fill="#64748b" font-size="11.5" font-family="${FIG_FONT}">${esc(badges || 'Human · Mouse (GRCm39) · Zebrafish (GRCz12tu)')}</text>

  <text x="60" y="${trackY + 42}" fill="#64748b" font-size="10.5" font-family="${FIG_MONO}">1</text>
  <text x="${trackX + trackW / 2}" y="${trackY + 42}" text-anchor="middle" fill="#64748b" font-size="10.5" font-family="${FIG_MONO}">Human Protein (${len} aa)</text>
  <text x="${trackX + trackW}" y="${trackY + 42}" text-anchor="end" fill="#64748b" font-size="10.5" font-family="${FIG_MONO}">${len}</text>
  <rect x="${trackX}" y="${trackY - 6}" width="${trackW}" height="12" rx="6" fill="#cbd5e1"/>
  ${domRects}
  ${varPin}

  <line x1="60" y1="196" x2="860" y2="196" stroke="#e2e8f0" stroke-width="1"/>
  <text x="60" y="218" fill="#334155" font-size="12" font-weight="700" font-family="${FIG_FONT}">ClinVar Exact Residue Conservation (dashed line = 2.57M-missense global benchmark)</text>
  ${barRow('P/LP Missense — Mouse', plp.mmPct, 97.4, 232, '#0284c7', `(${plp.mmExact || 0}/${plp.total || 0})`)}
  ${barRow('P/LP Missense — Zebrafish', plp.zfPct, 86.8, 260, '#10b981', `(${plp.zfExact || 0}/${plp.total || 0})`)}
  ${barRow('P/LP Missense — Both', plp.bothPct, 85.7, 288, '#0f766e', `(${plp.bothExact || 0}/${plp.total || 0})`)}
  ${barRow('VUS Missense — Zebrafish', vus.zfPct, 49.3, 316, '#f59e0b', `(${vus.zfExact || 0}/${vus.total || 0})`)}
  ${barRow('B/LB Missense — Zebrafish', blb.zfPct, 31.0, 344, '#94a3b8', `(${blb.zfExact || 0}/${blb.total || 0})`)}
</svg>\n`;
}

export function buildFigBPcs2ConstructSVG({ pcs2, f0Guides = null, wobble = null } = {}) {
  const sym = pcs2?.symbol || 'gene';
  const s5 = pcs2?.selected5Prime?.name || 'BamHI';
  const s3 = pcs2?.selected3Prime?.name || 'XbaI';
  const lin = pcs2?.recommendedLinearizer?.name || 'NotI';
  const cdsBp = pcs2?.cdsLengthBp || 0;
  const aaLen = pcs2?.proteinLengthAa || Math.floor(cdsBp / 3);
  const f = pcs2?.primers?.fwd;
  const r = pcs2?.primers?.rev;
  const wobTxt = wobble ? `${wobble.totalSilentEdits} silent wobble edits${wobble.pamDisrupted ? ' (PAM disrupted)' : ''}` : (f0Guides?.topGuides?.[0] ? `Top F0: ${f0Guides.topGuides[0].spacer}` : 'Standard WT CDS');

  return `<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 920 270" width="920" height="270">
  <rect width="920" height="270" rx="12" fill="#ffffff" stroke="#e2e8f0" stroke-width="1.5"/>
  <text x="50" y="38" fill="#0f172a" font-size="19" font-weight="700" font-family="${FIG_FONT}">pCS2+_${esc(sym)} — SP6 Rescue Construct Schematic</text>
  <text x="50" y="58" fill="#64748b" font-size="11.5" font-family="${FIG_FONT}">Vector: pCS2+ (4,104 bp) · Insert: ${esc(pcs2?.txId || 'GRCz12tu')} (${cdsBp.toLocaleString()} bp / ${aaLen} aa) · Linearize for SP6 IVT: ${esc(lin)}</text>

  <!-- Backbone line -->
  <line x1="50" y1="138" x2="870" y2="138" stroke="#334155" stroke-width="4" stroke-linecap="round"/>

  <!-- SP6 Promoter arrow -->
  <polygon points="75,116 155,116 178,138 155,160 75,160" fill="#6366f1"/>
  <text x="120" y="142" text-anchor="middle" fill="#ffffff" font-size="11.5" font-weight="700" font-family="${FIG_FONT}">SP6</text>

  <!-- 5' RE site -->
  <line x1="215" y1="100" x2="215" y2="172" stroke="#0f766e" stroke-width="2.5"/>
  <text x="215" y="92" text-anchor="middle" fill="#0f766e" font-size="11.5" font-weight="700" font-family="${FIG_MONO}">${esc(s5)}</text>

  <!-- Kozak -->
  <rect x="225" y="122" width="60" height="32" rx="4" fill="#f59e0b"/>
  <text x="255" y="142" text-anchor="middle" fill="#ffffff" font-size="10" font-weight="700" font-family="${FIG_MONO}">Kozak</text>

  <!-- Zebrafish CDS -->
  <rect x="291" y="114" width="320" height="48" rx="8" fill="#0284c7"/>
  <text x="451" y="136" text-anchor="middle" fill="#ffffff" font-size="14" font-weight="700" font-family="${FIG_FONT}">zebrafish ${esc(sym)} CDS</text>
  <text x="451" y="152" text-anchor="middle" fill="#e0f2fe" font-size="10.5" font-family="${FIG_MONO}">${cdsBp.toLocaleString()} bp · ${aaLen} aa</text>

  <!-- Wobble / F0 pin -->
  ${wobble ? `
    <line x1="380" y1="92" x2="380" y2="114" stroke="#dc2626" stroke-width="2"/>
    <circle cx="380" cy="88" r="4.5" fill="#dc2626"/>
    <text x="380" y="79" text-anchor="middle" fill="#991b1b" font-size="10" font-weight="700" font-family="${FIG_FONT}">${esc(wobTxt)}</text>
  ` : ''}

  <!-- 3' RE site -->
  <line x1="620" y1="100" x2="620" y2="172" stroke="#0f766e" stroke-width="2.5"/>
  <text x="620" y="92" text-anchor="middle" fill="#0f766e" font-size="11.5" font-weight="700" font-family="${FIG_MONO}">${esc(s3)}</text>

  <!-- SV40 polyA -->
  <rect x="650" y="118" width="122" height="40" rx="6" fill="#10b981"/>
  <text x="711" y="142" text-anchor="middle" fill="#ffffff" font-size="11.5" font-weight="700" font-family="${FIG_FONT}">SV40 poly(A)</text>

  <!-- Linearizer -->
  <line x1="812" y1="100" x2="812" y2="172" stroke="#dc2626" stroke-width="2.5" stroke-dasharray="4,2"/>
  <text x="812" y="92" text-anchor="middle" fill="#dc2626" font-size="11.5" font-weight="700" font-family="${FIG_MONO}">${esc(lin)}</text>
  <text x="812" y="186" text-anchor="middle" fill="#991b1b" font-size="9.5" font-family="${FIG_FONT}">IVT Linearize</text>

  <!-- Primer summary box -->
  <rect x="50" y="198" width="820" height="52" rx="8" fill="#f8fafc" stroke="#e2e8f0" stroke-width="1"/>
  <text x="66" y="219" fill="#0f172a" font-size="11" font-family="${FIG_MONO}"><tspan font-weight="700">5′ Fwd (${esc(s5)}):</tspan> ${esc(f?.sequence || '—')}  <tspan fill="#64748b">(Tm ${f?.annealTm ?? '—'}°C)</tspan></text>
  <text x="66" y="239" fill="#0f172a" font-size="11" font-family="${FIG_MONO}"><tspan font-weight="700">3′ Rev (${esc(s3)}):</tspan> ${esc(r?.sequence || '—')}  <tspan fill="#64748b">(Tm ${r?.annealTm ?? '—'}°C)</tspan></text>
</svg>\n`;
}

export function buildFigCExperimentalPlanSVG({ symbol = 'gene', inj, timeline = [], mech = null } = {}) {
  const arms = inj?.arms || [];
  const rowH = 30;
  const tblTop = 104;
  const tblRows = arms.map((a, idx) => {
    const y = tblTop + idx * rowH;
    const bg = idx % 2 === 0 ? '#f8fafc' : '#ffffff';
    return `
      <rect x="50" y="${y}" width="820" height="${rowH}" fill="${bg}"/>
      <text x="64" y="${y + 20}" fill="#0f172a" font-size="11.5" font-weight="700" font-family="${FIG_FONT}">${esc(a.arm)}</text>
      <text x="270" y="${y + 20}" fill="#334155" font-size="11" font-family="${FIG_FONT}">${esc(a.reagent)}</text>
      <text x="505" y="${y + 20}" fill="#0f766e" font-size="11" font-weight="600" font-family="${FIG_MONO}">${esc(a.dose)}</text>
      <text x="660" y="${y + 20}" fill="#0f172a" font-size="11" font-weight="700" font-family="${FIG_MONO}">n=${a.n}</text>
      <text x="720" y="${y + 20}" fill="#64748b" font-size="10.5" font-family="${FIG_FONT}">${esc(a.purpose)}</text>
    `;
  }).join('');

  const tlY = tblTop + arms.length * rowH + 34;
  const stepW = 164;
  const tlBoxes = timeline.slice(0, 5).map((t, idx) => {
    const x = 50 + idx * stepW;
    const isPrio = String(t.action || '').startsWith('PRIORITY');
    return `
      <rect x="${x}" y="${tlY}" width="${stepW - 8}" height="52" rx="7" fill="${isPrio ? '#ecfdf5' : '#f1f5f9'}" stroke="${isPrio ? '#10b981' : '#cbd5e1'}" stroke-width="1.2"/>
      <text x="${x + 10}" y="${tlY + 18}" fill="${isPrio ? '#065f46' : '#0f172a'}" font-size="10.5" font-weight="700" font-family="${FIG_FONT}">${esc(t.window)}</text>
      <text x="${x + 10}" y="${tlY + 35}" fill="#475569" font-size="9" font-family="${FIG_FONT}">${esc(String(t.action || '').replace(/^PRIORITY:\s*/, '').slice(0, 30))}…</text>
    `;
  }).join('');
  const totalH = tlY + 72;

  return `<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 920 ${totalH}" width="920" height="${totalH}">
  <rect width="920" height="${totalH}" rx="12" fill="#ffffff" stroke="#e2e8f0" stroke-width="1.5"/>
  <text x="50" y="38" fill="#0f172a" font-size="19" font-weight="700" font-family="${FIG_FONT}">${esc(symbol)} — F0 Injection Matrix, Power &amp; Assay Timeline</text>
  <text x="50" y="58" fill="#64748b" font-size="11.5" font-family="${FIG_FONT}">Mechanism: ${esc(mech?.call || '—')} · Normalized rescue mRNA: ${inj?.mrnaPg ?? 100} pg/embryo · 80% power, α=0.05 (n=${inj?.nPerArm ?? '—'} + 25% buffer)</text>

  <rect x="50" y="${tblTop - 26}" width="820" height="26" rx="6" fill="#0f172a"/>
  <text x="64" y="${tblTop - 9}" fill="#ffffff" font-size="10.5" font-weight="700" font-family="${FIG_FONT}">EXPERIMENTAL ARM</text>
  <text x="270" y="${tblTop - 9}" fill="#ffffff" font-size="10.5" font-weight="700" font-family="${FIG_FONT}">REAGENT</text>
  <text x="505" y="${tblTop - 9}" fill="#ffffff" font-size="10.5" font-weight="700" font-family="${FIG_FONT}">DOSE / EMBRYO</text>
  <text x="660" y="${tblTop - 9}" fill="#ffffff" font-size="10.5" font-weight="700" font-family="${FIG_FONT}">N</text>
  <text x="720" y="${tblTop - 9}" fill="#ffffff" font-size="10.5" font-weight="700" font-family="${FIG_FONT}">PURPOSE</text>
  ${tblRows}

  <text x="50" y="${tlY - 10}" fill="#334155" font-size="11.5" font-weight="700" font-family="${FIG_FONT}">Developmental Phenotyping Schedule (green = Daniocell peak window)</text>
  ${tlBoxes}
</svg>\n`;
}
