'use strict';
/* js/livia-afk.js — AlphaFold Kinome live Ser/Thr kinase-substrate predictions & interface phosphosites (CC BY-NC 4.0)
 * Shared module for LIVIA pages (dimer.html, universal.html, ortholog_predictome.html, flypredictome.html).
 * Queries EMBL-EBI's CORS-open AlphaFold Kinome API (Basu et al. 2026) and overlays phosphosites onto LIVIA's 3D LIR/cLIR contacts. */
(function (root) {
  const AFK_API = 'https://alphafold.ebi.ac.uk/api';

  // Exact Table 2 ETD@10 thresholds [low, med, high, very_high] + Fig. 2e Ser/Thr kinome size
  const AFK_TAXON = {
    '9606': { id: 'human', label: 'Human', cuts: [1.25, 1.75, 2.25, 2.75], totalKinases: 372 },
    '10090': { id: 'mus-musculus', label: 'Mouse', cuts: [1.25, 1.75, 2.25, 2.75], totalKinases: 369 },
    '7227': { id: 'fly', label: 'Fly', cuts: [0.75, 1.00, 1.50, 2.00], totalKinases: 166 },
    '6239': { id: 'worm', label: 'Worm', cuts: [0.75, 1.25, 1.75, 2.25], totalKinases: 210 },
    '559292': { id: 'yeast', label: 'Yeast', cuts: [0.75, 1.25, 1.75, 2.25], totalKinases: 104 },
    '284812': { id: 'schizosaccharomyces-pombe', label: 'Fission yeast', cuts: [0.75, 1.25, 1.75, 2.25], totalKinases: 91 },
  };
  const DEFAULT_SP = AFK_TAXON['9606'];

  const TIER_CLS = { 'very low': 't-vlo', 'low': 't-lo', 'medium': 't-med', 'high': 't-hi', 'very high': 't-vh' };
  const TIER_LBL = { 'very low': 'Very Low', 'low': 'Low', 'medium': 'Medium', 'high': 'High', 'very high': 'Very High' };
  const TIER_COL = { 'very low': '#64748B', low: '#526277', medium: '#9A6700', high: '#0B7A61', 'very high': '#6B21A8' };
  const OVL_COL = { direct: '#0B7A61', lir: '#2471A3', distal: '#7C8B9E', none: '#94A3B8', outside: '#CBD5E1' };
  const OVL_RANK = { direct: 0, lir: 1, distal: 2, none: 3, outside: 4 };

  const sitesCache = new Map();
  const annCache = new Map();
  const siteAnnCache = new Map();
  const sumCache = new Map();

  function injectCss() {
    if (document.getElementById('livia-afk-css')) return;
    const st = document.createElement('style');
    st.id = 'livia-afk-css';
    st.textContent = `
.lafk-head{display:flex;flex-direction:column;align-items:stretch;gap:8px;margin-bottom:10px}
.lafk-sub{font-size:13px;color:#526277;line-height:1.45;margin-top:2px}
.lafk-ctl{display:flex;flex-wrap:wrap;align-items:center;gap:6px;width:100%}
#lafk-hide,#lafk-af3{margin-left:auto}
.lafk-subbar{display:flex;flex-wrap:wrap;align-items:center;gap:5px;margin:0 0 8px}
.lafk-sublbl{font-size:12px;font-weight:600;color:#475569;margin-right:2px}
.lafk-subbar button{border:1px solid #cbd5e1;background:#fff;border-radius:6px;padding:3px 9px;font:500 12px/1.3 system-ui,-apple-system,sans-serif;color:#334155;cursor:pointer;white-space:nowrap}
.lafk-subbar button:hover{background:#f8fafc;border-color:#94a3b8}
.lafk-subbar button.on{background:#1A5276;color:#fff;border-color:#1A5276;font-weight:600}
.lafk-seg{display:inline-flex;border:1px solid #d5dde5;border-radius:7px;overflow:hidden;background:#fff}
.lafk-seg button{border:0;background:transparent;padding:5px 10px;font:500 12px/1.25 system-ui,-apple-system,sans-serif;color:#475569;cursor:pointer;white-space:nowrap}
.lafk-seg button+button{border-left:1px solid #e2e8f0}
.lafk-seg button.on{background:#1A5276;color:#fff;font-weight:600}
.lafk-btn{border:1px solid #cbd5e1;background:#fff;border-radius:7px;padding:5px 10px;font:600 12px/1.25 system-ui,-apple-system,sans-serif;color:#1e293b;cursor:pointer;white-space:nowrap}
.lafk-btn:hover{background:#f8fafc;border-color:#94a3b8}
.lafk-tag{display:inline-block;font-size:11px;font-weight:600;background:#EAF2F8;color:#1A5276;padding:1px 6px;border-radius:5px;margin-left:3px}
.lafk-note{margin:6px 0 8px;padding:7px 11px;border-radius:7px;background:#fef9e7;border:1px solid #f5e2a8;color:#735100;font-size:12.5px}
.lafk-svg-wrap{margin:8px 0 12px;border:1px solid #e2e8f0;border-radius:10px;background:#FCFDFE;padding:6px 8px 4px;overflow-x:auto}
.lafk-svg-cap{display:flex;flex-wrap:wrap;align-items:center;gap:6px 12px;font-size:11px;color:#526277;padding:2px 6px 4px}
.lafk-dot{display:inline-block;width:7px;height:7px;border-radius:50%;margin-right:4px;vertical-align:middle}
.lafk-svg{width:100%;height:auto;display:block;min-width:520px}
.lafk-pin{cursor:pointer;outline:none}
.lafk-pin:hover circle,.lafk-pin:focus-visible circle{stroke:#1A5276;stroke-width:2.2}
.lafk-tw{overflow-x:auto}
.lafk-tbl{width:100%;border-collapse:collapse;font-size:12.5px}
.lafk-tbl th{text-align:left;padding:6px 8px;border-bottom:2px solid #e2e8f0;font-weight:600;color:#475569;white-space:nowrap}
.lafk-tbl td{padding:6px 8px;border-bottom:1px solid #f1f5f9;vertical-align:middle}
.lafk-tbl th.n,.lafk-tbl td.n{text-align:right;font-variant-numeric:tabular-nums}
.lafk-tbl th.c,.lafk-tbl td.c{text-align:center}
.lafk-row{cursor:pointer}
.lafk-row:hover td{background:#f8fafc}
.lafk-row.on td{background:#EBF4FA}
.lafk-band{display:inline-block;padding:1px 7px;border-radius:5px;font-weight:600;font-variant-numeric:tabular-nums;white-space:nowrap}
.lafk-tier,.lafk-ovl{display:inline-block;font-size:11px;font-weight:600;padding:1px 7px;border-radius:5px;white-space:nowrap}
.lafk-tier.t-vh{background:#F3EAFB;color:#581C87}.lafk-tier.t-hi{background:#E1F1EB;color:#0A5C49}
.lafk-tier.t-med{background:#F6EEDC;color:#7C5300}.lafk-tier.t-lo{background:#EEF2F6;color:#475569}
.lafk-tier.t-vlo{background:#F4F5F7;color:#64748B}
.lafk-ovl.o-direct{background:#E1F1EB;color:#0A5C49}.lafk-ovl.o-lir{background:#E2F1FC;color:#1A5276}
.lafk-ovl.o-distal{background:#F4F5F7;color:#475569}.lafk-ovl.o-none{background:#F8FAFC;color:#94A3B8}
.lafk-ovl.o-outside{background:#FEF2F2;color:#991B1B}
.lafk-topks{font-size:12px;color:#475569;max-width:340px;white-space:normal}
.lafk-pager{display:flex;justify-content:flex-end;margin-top:8px}
.lafk-panel{margin-top:10px;padding:10px 12px;border:1px solid #e2e8f0;border-radius:10px;background:#FAFBFC}
.lafk-panel-hd{display:flex;flex-wrap:wrap;align-items:center;gap:8px;font-size:13px;margin-bottom:8px}
.lafk-lic{margin-top:10px;font-size:11.5px;color:#64748B;line-height:1.5}
.lafk-lic a{color:#2471A3}
.lafk-b1{background:#F3EAFB;color:#6B21A8}.lafk-b5{background:#E1F1EB;color:#0C735C}
.lafk-b10{background:#F6EEDC;color:#875F00}.lafk-b0{background:#F1F3F6;color:#5F6771}
.lafk-link{color:#2471A3;text-decoration:none;font-weight:500;white-space:nowrap}
.lafk-link:hover{text-decoration:underline}
.lafk-flag{display:inline-block;font-size:11px;background:#fef2f2;color:#991b1b;padding:0 5px;border-radius:4px;font-weight:600}
.seq-res.seq-ps{position:relative;box-shadow:inset 0 -2px 0 0 var(--ps-col,#6B21A8)}
.seq-res.seq-ps::after{content:'';position:absolute;left:50%;bottom:-5px;width:4px;height:4px;border-radius:50%;transform:translateX(-50%);background:var(--ps-col,#6B21A8);pointer-events:none}
.seq-res.seq-ps:hover{box-shadow:0 0 0 1.5px #1a5276,inset 0 -2px 0 0 var(--ps-col,#6B21A8);z-index:2}
.seq-ps-ctl{display:inline-flex;align-items:center;gap:4px;margin-left:10px;font-size:0.8rem;color:#475569;cursor:pointer;white-space:nowrap;user-select:none}
.seq-ps-dot{display:inline-block;width:6px;height:6px;border-radius:50%;background:#6B21A8}
`;
    document.head.appendChild(st);
  }

  // ── Shared Sequence Viewer p-sites overlay ──
  let _seqPsByChain = new Map();
  let _seqPsEnabled = true;
  let _seqPsObserver = null;

  function ensureSeqPsToggle(hasSites) {
    const card = document.getElementById('seq-viewer-card');
    if (!card) return;
    let tog = document.getElementById('seq-ps-toggle');
    if (!tog) {
      const host = card.querySelector('.card-sub') || card.querySelector('div');
      if (!host) return;
      tog = document.createElement('label');
      tog.id = 'seq-ps-toggle';
      tog.className = 'seq-ps-ctl';
      tog.title = 'Underline + dot on AlphaFold Kinome Ser/Thr phosphosites (colored by ETD@10 trust tier)';
      tog.innerHTML = '<input type="checkbox" id="seq-ps-cb"> <span class="seq-ps-dot"></span> p-sites';
      const qBtn = host.querySelector('.qi');
      if (qBtn && qBtn.parentElement === host) host.insertBefore(tog, qBtn);
      else host.appendChild(tog);
      const cb = tog.querySelector('#seq-ps-cb');
      if (cb) {
        cb.checked = _seqPsEnabled;
        cb.addEventListener('change', () => {
          _seqPsEnabled = !!cb.checked;
          applySeqPsOverlay();
        });
      }
    }
    tog.style.display = hasSites ? 'inline-flex' : 'none';
    const cb = tog.querySelector('#seq-ps-cb');
    if (cb) cb.checked = _seqPsEnabled;
    const qBtn = (card.querySelector('.card-sub') || card).querySelector('.qi');
    if (qBtn) {
      if (qBtn.dataset.tipBase === undefined) qBtn.dataset.tipBase = qBtn.dataset.tip || '';
      qBtn.dataset.tip = hasSites
        ? (qBtn.dataset.tipBase ? qBtn.dataset.tipBase + ' ' : '') + 'p-sites: underline + dot marks AlphaFold Kinome predicted Ser/Thr phosphosites, colored by ETD@10 trust tier (purple Very High, teal High, amber Medium, slate Low/Very Low; CC BY-NC 4.0). Hover a marked residue for score and top kinases.'
        : qBtn.dataset.tipBase;
    }
  }

  function applySeqPsOverlay() {
    const sv = document.getElementById('seq-viewer');
    if (!sv) return;
    if (!_seqPsObserver && typeof MutationObserver !== 'undefined') {
      _seqPsObserver = new MutationObserver(() => applySeqPsOverlay());
      _seqPsObserver.observe(sv, { childList: true });
    }
    sv.querySelectorAll('.seq-flow').forEach((flow) => {
      const ch = flow.dataset.chain || 'A';
      const map = (_seqPsEnabled && _seqPsByChain.get(ch)) || null;
      flow.querySelectorAll('.seq-res[data-r]').forEach((el) => {
        const r = +el.dataset.r;
        const s = map && map.get(r);
        if (s) {
          if (el.dataset.tBase === undefined) el.dataset.tBase = el.dataset.t || '';
          el.classList.add('seq-ps');
          el.style.setProperty('--ps-col', s.col || '#6B21A8');
          const etdTxt = Number.isFinite(s.etd) ? `, ETD@10 ${s.etd.toFixed(2)}` : '';
          const psTxt = `AFK p-site ${s.res || ''}${s.pos} (${s.label}${etdTxt}${s.extra ? ' · ' + s.extra : ''})`;
          el.dataset.t = el.dataset.tBase ? `${el.dataset.tBase} · ${psTxt}` : psTxt;
        } else if (el.classList.contains('seq-ps')) {
          el.classList.remove('seq-ps');
          el.style.removeProperty('--ps-col');
          el.dataset.t = el.dataset.tBase || '';
        }
      });
    });
  }

  function setSeqPsData(map) {
    _seqPsByChain = map || new Map();
    ensureSeqPsToggle(_seqPsByChain.size > 0);
    applySeqPsOverlay();
    try { root.dispatchEvent(new CustomEvent('livia-afk-sites', { detail: { hasSites: _seqPsByChain.size > 0 } })); } catch (_e) {}
  }

  function hasAnySites() {
    return _seqPsByChain.size > 0;
  }

  function getSitesForChain(chainId) {
    const m = _seqPsByChain.get(chainId || 'A');
    return m ? Array.from(m.values()).sort((a, b) => a.localPos - b.localPos) : [];
  }

  function drawLinearPsTrack(ctx, sites, xFn, baseY, dir) {
    if (!ctx || !sites || !sites.length) return;
    ctx.save();
    for (const s of sites) {
      const x = xFn(s.localPos);
      if (!Number.isFinite(x)) continue;
      const col = s.col || '#6B21A8';
      const y1 = baseY + dir * 1;
      const y2 = baseY + dir * 9;
      ctx.beginPath();
      ctx.moveTo(x, y1);
      ctx.lineTo(x, y2);
      ctx.strokeStyle = col;
      ctx.lineWidth = 1.1;
      ctx.stroke();
      ctx.beginPath();
      ctx.arc(x, baseY + dir * 10, 2.4, 0, 2 * Math.PI);
      ctx.fillStyle = col;
      ctx.fill();
      ctx.strokeStyle = '#fff';
      ctx.lineWidth = 0.7;
      ctx.stroke();
    }
    ctx.restore();
  }

  function drawChordPsRing(ctx, cx, cy, rIn, rOut, startA, endA, len, sites, hidden) {
    const hits = [];
    if (!ctx || !sites || !sites.length || !(len > 0)) return hits;
    ctx.save();
    const r0 = rIn + 0.5;
    const rPin = rOut - 2.2;
    for (const s of sites) {
      if (!(s.localPos >= 1 && s.localPos <= len)) continue;
      const ang = startA + ((s.localPos - 1) / Math.max(1, len - 1)) * (endA - startA);
      const ca = Math.cos(ang), sa = Math.sin(ang);
      const col = hidden ? '#cbd5e1' : (s.col || '#6B21A8');
      ctx.beginPath();
      ctx.moveTo(cx + ca * r0, cy + sa * r0);
      ctx.lineTo(cx + ca * rPin, cy + sa * rPin);
      ctx.strokeStyle = col;
      ctx.lineWidth = 1.1;
      ctx.stroke();
      ctx.beginPath();
      ctx.arc(cx + ca * rPin, cy + sa * rPin, 2.2, 0, 2 * Math.PI);
      ctx.fillStyle = col;
      ctx.fill();
      if (!hidden) {
        ctx.strokeStyle = '#fff';
        ctx.lineWidth = 0.6;
        ctx.stroke();
      }
      if (!hidden) {
        const etdTxt = Number.isFinite(s.etd) ? ` (ETD@10 ${s.etd.toFixed(2)})` : '';
        hits.push({
          rIn,
          rOut,
          a0: ang - 0.024,
          a1: ang + 0.024,
          name: `${s.res || ''}${s.pos}`,
          start: s.pos,
          end: s.pos,
          src: `AFK p-site · ${s.label}${etdTxt}`,
        });
      }
    }
    ctx.restore();
    return hits;
  }

  async function hydrateAllSiteKinases(acc, siteKinCache, inflightSet, doneSet, isStale, onDone) {
    if (!acc || inflightSet.has(acc) || doneSet.has(acc)) return;
    inflightSet.add(acc);
    const ann = await fetchSubstrateAnnotations(acc);
    if (isStale && isStale()) return;
    doneSet.add(acc);
    if (ann && Array.isArray(ann.results)) {
      for (const r of ann.results) {
        const pos = +r.unp_residue_number;
        if (!Number.isFinite(pos)) continue;
        const sorted = (r.kinases || []).slice().sort((a, b) => (b.score || 0) - (a.score || 0));
        siteKinCache.set(`${acc}:${pos}`, { ...r, kinases: sorted });
      }
    }
    if (onDone) onDone();
  }

  function addSeqPsEntry(seqMap, chainId, offset, s, sp, extra) {
    const ch = chainId || 'A';
    const localPos = s.pos - (offset || 0);
    if (localPos < 1) return;
    let m = seqMap.get(ch);
    if (!m) { m = new Map(); seqMap.set(ch, m); }
    const t = s.tier && TIER_LBL[s.tier] ? s.tier : tierOf(sp, s.etd);
    const prev = m.get(localPos);
    const mergedExtra = extra || (prev && prev.extra) || '';
    m.set(localPos, {
      pos: s.pos,
      localPos,
      res: s.res || '',
      etd: s.etd,
      tier: t,
      label: TIER_LBL[t] || t,
      col: TIER_COL[t] || '#526277',
      extra: mergedExtra,
    });
  }

  const esc = (s) => String(s == null ? '' : s).replace(/[&<>"']/g, (c) => (
    { '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]
  ));
  const fmtInt = (n) => Number(n || 0).toLocaleString();
  const plS = (n) => (n === 1 ? '' : 's');

  function spForTaxon(taxId) {
    if (taxId == null || taxId === '') return DEFAULT_SP;
    return AFK_TAXON[String(taxId)] || null;
  }

  function tierOf(sp, etd) {
    const v = Number(etd);
    if (!Number.isFinite(v)) return 'very low';
    const [low, med, hi, vh] = (sp && sp.cuts) || DEFAULT_SP.cuts;
    if (v >= vh) return 'very high';
    if (v >= hi) return 'high';
    if (v >= med) return 'medium';
    if (v >= low) return 'low';
    return 'very low';
  }

  function isActionable(sp, etd, prob) {
    const [low] = (sp && sp.cuts) || DEFAULT_SP.cuts;
    return (Number(etd) >= low) || (Number(prob) >= 0.25);
  }

  function probStyle(p) {
    const v = Number(p);
    if (!Number.isFinite(v)) return 'background:#F4F5F7;color:#64748B';
    if (v >= 0.50) return 'background:#F3EAFB;color:#581C87';
    if (v >= 0.25) return 'background:#E1F1EB;color:#0A5C49';
    if (v >= 0.10) return 'background:#F6EEDC;color:#7C5300';
    return 'background:#F4F5F7;color:#64717A';
  }

  function tierPill(sp, etd, rawTier) {
    const t = rawTier && TIER_CLS[rawTier] ? rawTier : tierOf(sp, etd);
    return `<span class="lafk-tier ${TIER_CLS[t] || 't-vlo'}">${esc(TIER_LBL[t] || t)}</span>`;
  }

  function candidateAccs(c) {
    const seen = new Set();
    const out = [];
    const add = (a) => {
      const s = String(a || '').trim().toUpperCase();
      if (!s || seen.has(s)) return;
      seen.add(s);
      out.push(s);
      const base = s.replace(/-\d+$/, '');
      if (base !== s && !seen.has(base)) { seen.add(base); out.push(base); }
    };
    if (c.acc) add(c.acc);
    for (const a of c.accs || []) add(a);
    return out;
  }

  async function apiJson(path, opts) {
    const res = await fetch(`${AFK_API}${path}`, opts);
    if (!res.ok) throw new Error(`AFDB Kinome HTTP ${res.status}`);
    return res.json();
  }

  async function fetchPhosphoSites(accs) {
    const list = (accs || []).filter(Boolean);
    if (!list.length) return null;
    const key = list.join(',');
    if (sitesCache.has(key)) return sitesCache.get(key);
    const p = (async () => {
      const data = await apiJson('/phosphorylation-sites', {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify(list),
      }).catch(() => null);
      const rows = (data && data.results) || [];
      for (const acc of list) {
        const hit = rows.find((r) => r.accession === acc && Array.isArray(r.sites) && r.sites.length > 0);
        if (hit) {
          const sites = hit.sites
            .slice()
            .sort((a, b) => (a.residue_number || 0) - (b.residue_number || 0))
            .map((s) => ({ pos: +s.residue_number, res: s.residue || '', etd: Number(s.score) }));
          return { acc: hit.accession, count: hit.count || sites.length, sites };
        }
      }
      return null;
    })();
    sitesCache.set(key, p);
    const out = await p;
    if (!out) sitesCache.delete(key);
    return out;
  }

  async function fetchSubstrateAnnotations(acc) {
    if (!acc) return null;
    if (annCache.has(acc)) return annCache.get(acc);
    const p = apiJson(`/kinase-annotations/${encodeURIComponent(acc)}`).catch(() => null);
    annCache.set(acc, p);
    const out = await p;
    if (!out) annCache.delete(acc);
    return out;
  }

  async function fetchSiteKinases(acc, residue) {
    if (!acc || !residue) return null;
    const key = `${acc}:${residue}`;
    if (siteAnnCache.has(key)) return siteAnnCache.get(key);
    const p = apiJson(`/kinase-annotations/${encodeURIComponent(acc)}?residue=${encodeURIComponent(residue)}`)
      .then((d) => (d && Array.isArray(d.results) && d.results[0]) || null)
      .catch(() => null);
    siteAnnCache.set(key, p);
    const out = await p;
    if (!out) siteAnnCache.delete(key);
    return out;
  }

  async function fetchKinaseSummary(accs) {
    const list = (accs || []).filter(Boolean);
    if (!list.length) return null;
    const key = list.join(',');
    if (sumCache.has(key)) return sumCache.get(key);
    const p = (async () => {
      for (const acc of list) {
        try {
          const d = await apiJson(`/kinase-summary/${encodeURIComponent(acc)}`);
          if (d && d.kinase_accession) return { ...d, acc };
        } catch (_e) {}
      }
      return null;
    })();
    sumCache.set(key, p);
    const out = await p;
    if (!out) sumCache.delete(key);
    return out;
  }

  function toRanges(nums) {
    if (!nums) return [];
    const arr = Array.from(nums).filter((n) => Number.isFinite(n)).sort((a, b) => a - b);
    if (!arr.length) return [];
    const out = [];
    for (const r of arr) {
      if (!out.length || r > out[out.length - 1][1] + 1) out.push([r, r]);
      else out[out.length - 1][1] = r;
    }
    return out;
  }

  function minDist(pos, set) {
    if (!set || !set.size) return Infinity;
    if (set.has(pos)) return 0;
    let best = Infinity;
    set.forEach((r) => {
      const d = Math.abs(r - pos);
      if (d < best) best = d;
    });
    return best;
  }

  // ── LIVIA Atlas live iLIS & pair-link lookup (lazy per inspected site) ──
  const atlasSpCache = new Map();
  const atlasPairCache = new Map();
  const atlasPairPending = new Set();
  let _atlasStoreP = null;

  function atlasBaseUrl() {
    const isLocal = location.hostname === '127.0.0.1' || location.hostname === 'localhost';
    return isLocal ? `${location.origin}/livia-atlas/` : 'https://flyark.github.io/livia-atlas/';
  }

  function loadAtlasStore() {
    if (_atlasStoreP) return _atlasStoreP;
    const base = atlasBaseUrl();
    const isLocal = location.hostname === '127.0.0.1' || location.hostname === 'localhost';
    if (isLocal) {
      _atlasStoreP = Promise.resolve(base);
      return _atlasStoreP;
    }
    _atlasStoreP = fetch(`${base}datasets.json`)
      .then((r) => (r.ok ? r.json() : null))
      .then((reg) => (reg && reg.store ? new URL(reg.store, base).href : base))
      .catch(() => base);
    return _atlasStoreP;
  }

  function loadAtlasSpecies(spId) {
    if (!spId) return Promise.resolve(null);
    if (atlasSpCache.has(spId)) return atlasSpCache.get(spId);
    const base = atlasBaseUrl();
    const spUrl = `${base}data/species/${encodeURIComponent(spId)}/`;
    const p = Promise.all([
      fetch(`${spUrl}manifest.json`).then((r) => (r.ok ? r.json() : null)),
      fetch(`${spUrl}index.json`).then((r) => (r.ok ? r.json() : null)),
    ]).then(([manifest, idx]) => {
      if (!manifest || !idx || !Array.isArray(idx.columns) || !Array.isArray(idx.rows)) return null;
      const cmp = idx.format === 'livia-atlas-index/1';
      const c = Object.fromEntries(idx.columns.map((k, i) => [k, i]));
      const byAcc = new Map();
      const put = (tok, row) => {
        const k = String(tok || '').trim();
        if (!k) return;
        const cur = byAcc.get(k);
        if (!cur || (row.partners > cur.partners) || (row.best > cur.best)) byAcc.set(k, row);
      };
      for (let i = 0; i < idx.rows.length; i++) {
        const r = idx.rows[i];
        const key = r[c.key];
        const acc = (cmp && r[c.acc] === 0) ? key : (r[c.acc] || key);
        const row = {
          i,
          key,
          acc,
          gene: (r[c.gene] && r[c.gene] !== '?') ? r[c.gene] : (acc || key),
          partners: Number(r[c.partners] || 0),
          best: Number(r[c.bestIlis] || 0),
        };
        if (acc) put(acc, row);
        put(key, row);
        for (const tok of String(r[c.occ] || '').split(' ')) {
          if (!tok) continue;
          const sep = tok.indexOf(':');
          if (sep >= 0) put(tok.slice(sep + 1), row);
        }
      }
      return {
        spId,
        spUrl,
        manifest,
        N: idx.rows.length,
        byAcc,
        edgeShardCache: new Map(),
        testedHdr: null,
        testedRowCache: new Map(),
        edgesAllP: null,
      };
    }).catch(() => null);
    atlasSpCache.set(spId, p);
    return p;
  }

  async function lookupAtlasEdgeShards(sp, ij) {
    const out = new Map();
    const S = sp.manifest && sp.manifest.files && sp.manifest.files.edgesShards;
    if (!S || !ij.length) return out;
    const store = await loadAtlasStore();
    const ks = [...new Set(ij.map(([a, b]) => Math.min(a, b) % S))];
    const loadShard = (k) => {
      if (!sp.edgeShardCache.has(k)) {
        const rel = `data/species/${encodeURIComponent(sp.spId)}/edges/${k}.grp`;
        const p = fetch(`${store}${rel}`)
          .then((r) => (r.ok || store === atlasBaseUrl() ? r : fetch(`${atlasBaseUrl()}${rel}`)))
          .then((r) => (r.ok ? r.text() : ''))
          .then((text) => {
            const m = new Map();
            const L = text.split('\n');
            if (!L[0] || !L[0].startsWith('livia-edges/1')) return m;
            let gi = -1, gj = 0;
            for (let n = 1; n < L.length; n++) {
              const l = L[n];
              if (!l) continue;
              if (l.charCodeAt(0) === 35) { gi += +l.slice(1); gj = gi; continue; }
              const t = l.split('\t');
              gj += +t[0];
              m.set(`${Math.min(gi, gj)},${Math.max(gi, gj)}`, +t[1] / 1000);
            }
            return m;
          })
          .catch(() => new Map());
        sp.edgeShardCache.set(k, p);
        if (sp.edgeShardCache.size > 96) sp.edgeShardCache.delete(sp.edgeShardCache.keys().next().value);
      }
      return sp.edgeShardCache.get(k);
    };
    const shards = new Map(await Promise.all(ks.map(async (k) => [k, await loadShard(k)])));
    for (const [a, b] of ij) {
      const kk = `${Math.min(a, b)},${Math.max(a, b)}`;
      const m = shards.get(Math.min(a, b) % S);
      const v = m && m.get(kk);
      if (v != null) out.set(kk, v);
    }
    return out;
  }

  async function lookupAtlasEdgesTsv(sp, ij) {
    const out = new Map();
    const f = sp.manifest && sp.manifest.files && sp.manifest.files.edges;
    if (!f || !ij.length) return out;
    if (!sp.edgesAllP) {
      sp.edgesAllP = fetch(`${sp.spUrl}${f}`)
        .then((r) => (r.ok ? r.text() : ''))
        .then((text) => {
          const m = new Map();
          const lines = text.split('\n');
          if (lines.length < 2) return m;
          const head = lines[0].split('\t');
          const cb = head.indexOf('iLIS_best');
          if (cb < 0) return m;
          for (let n = 1; n < lines.length; n++) {
            const l = lines[n];
            if (!l) continue;
            const t = l.split('\t');
            const a = +t[0], b = +t[1], v = +t[cb];
            if (Number.isFinite(a) && Number.isFinite(b) && Number.isFinite(v)) {
              m.set(`${Math.min(a, b)},${Math.max(a, b)}`, v);
            }
          }
          return m;
        })
        .catch(() => new Map());
    }
    const all = await sp.edgesAllP;
    for (const [a, b] of ij) {
      const kk = `${Math.min(a, b)},${Math.max(a, b)}`;
      if (all.has(kk)) out.set(kk, all.get(kk));
    }
    return out;
  }

  async function lookupAtlasTested(sp, ij) {
    const f = sp.manifest && sp.manifest.files && sp.manifest.files.tested;
    if (!f || !ij.length) return null;
    const url = `${sp.spUrl}${f}`;
    const rng = async (s, n) => {
      const r = await fetch(url, { cache: 'no-store', headers: { Range: `bytes=${s}-${s + n - 1}` } });
      if (r.status !== 206) throw new Error('no range');
      return new DataView(await r.arrayBuffer());
    };
    try {
      if (!sp.testedHdr) {
        sp.testedHdr = (async () => {
          const h = await rng(0, 32);
          const ver = new TextDecoder().decode(new Uint8Array(h.buffer, 0, 5));
          if (ver !== 'LVTP1' && ver !== 'LVTP2') return null;
          const N = h.getUint32(6, true), P = h.getUint32(10, true);
          if (N !== sp.N) return null;
          const NB = 32 + 4 * (N + 1), SC = NB + 2 * P;
          return { ver, N, P, NB, SC };
        })().catch((e) => { sp.testedHdr = null; throw e; });
      }
      const hdr = await sp.testedHdr;
      if (!hdr) return null;
      const firsts = [...new Set(ij.map(([a, b]) => Math.min(a, b)))];
      const byFirst = new Map();
      for (const pair of ij) {
        const i = Math.min(pair[0], pair[1]);
        (byFirst.get(i) || byFirst.set(i, []).get(i)).push(pair);
      }
      await Promise.all(firsts.map(async (i) => {
        if (!(i >= 0 && i < sp.N)) return;
        if (!sp.testedRowCache.has(i)) {
          const rp = (async () => {
            const o = await rng(32 + 4 * i, 8);
            const lo = o.getUint32(0, true), hi = o.getUint32(4, true);
            if (hi <= lo) return { n: 0, nb: null, sc: null };
            const [nb, sc] = await Promise.all([
              rng(hdr.NB + 2 * lo, 2 * (hi - lo)),
              hdr.ver === 'LVTP2' ? rng(hdr.SC + lo, hi - lo) : Promise.resolve(null),
            ]);
            return { n: hi - lo, nb, sc };
          })().catch((e) => { sp.testedRowCache.delete(i); throw e; });
          sp.testedRowCache.set(i, rp);
        }
        return sp.testedRowCache.get(i);
      }));
      const out = new Map();
      for (const [i, list] of byFirst) {
        const rowData = sp.testedRowCache.get(i) ? await sp.testedRowCache.get(i) : null;
        if (!rowData) continue;
        const { n, nb, sc } = rowData;
        for (const [a, b] of list) {
          const j = Math.max(a, b);
          let x = -1;
          if (nb) {
            let l = 0, r = n;
            while (l < r) {
              const m = (l + r) >> 1;
              if (nb.getUint16(2 * m, true) < j) l = m + 1; else r = m;
            }
            if (l < n && nb.getUint16(2 * l, true) === j) x = l;
          }
          out.set(`${Math.min(a, b)},${j}`, x < 0 ? -1 : sc ? sc.getUint8(x) / 255 : NaN);
        }
      }
      return out;
    } catch (_e) {
      return null;
    }
  }

  function resolveAtlasRow(sp, acc) {
    if (!sp || !acc) return null;
    return sp.byAcc.get(acc) || sp.byAcc.get(String(acc).replace(/-\d+$/, '')) || null;
  }

  function ensureLiviaAtlasPairs(spId, subAcc, kinAccs, isStale, onDone) {
    if (!spId || !subAcc || !kinAccs || !kinAccs.length) return;
    const uncached = kinAccs.filter((ka) => !atlasPairCache.has(`${spId}:${subAcc}:${ka}`) && !atlasPairPending.has(`${spId}:${subAcc}:${ka}`));
    if (!uncached.length) return;
    const pendKeys = uncached.map((ka) => `${spId}:${subAcc}:${ka}`);
    for (const pk of pendKeys) atlasPairPending.add(pk);
    loadAtlasSpecies(spId).then(async (sp) => {
      if (!sp) {
        for (const ka of uncached) {
          atlasPairPending.delete(`${spId}:${subAcc}:${ka}`);
          atlasPairCache.set(`${spId}:${subAcc}:${ka}`, { subKey: '', row: null, tested: false, best: NaN, unavailable: true });
        }
        return;
      }
      const subRow = resolveAtlasRow(sp, subAcc);
      const hasShards = !!(sp.manifest && sp.manifest.files && sp.manifest.files.edgesShards);
      const hasTested = !!(sp.manifest && sp.manifest.files && sp.manifest.files.tested);
      const pairsToCheck = [];
      const ij = [];
      for (const ka of uncached) {
        const kinRow = resolveAtlasRow(sp, ka);
        if (!subRow || !kinRow) {
          atlasPairPending.delete(`${spId}:${subAcc}:${ka}`);
          atlasPairCache.set(`${spId}:${subAcc}:${ka}`, { subKey: subRow ? subRow.key : '', row: kinRow || null, tested: false, best: NaN, hasTested });
        } else {
          pairsToCheck.push({ ka, kinRow });
          ij.push([subRow.i, kinRow.i]);
        }
      }
      if (ij.length) {
        const [edgeMap, testedMap] = await Promise.all([
          hasShards ? lookupAtlasEdgeShards(sp, ij) : lookupAtlasEdgesTsv(sp, ij),
          hasTested ? lookupAtlasTested(sp, ij) : Promise.resolve(null),
        ]);
        for (const { ka, kinRow } of pairsToCheck) {
          atlasPairPending.delete(`${spId}:${subAcc}:${ka}`);
          const kk = `${Math.min(subRow.i, kinRow.i)},${Math.max(subRow.i, kinRow.i)}`;
          const e = edgeMap && edgeMap.get(kk);
          const t = testedMap && testedMap.get(kk);
          const inTested = t !== undefined && t !== -1;
          const best = e !== undefined ? e : (inTested ? t : NaN);
          atlasPairCache.set(`${spId}:${subAcc}:${ka}`, {
            subKey: subRow.key,
            row: kinRow,
            tested: e !== undefined || inTested,
            best,
            hasTested,
          });
        }
      }
      if (!(isStale && isStale()) && onDone) onDone();
    }).catch(() => {
      for (const pk of pendKeys) atlasPairPending.delete(pk);
    });
  }

  function atlasIlisBand(v) {
    if (v >= 0.551) return { cls: 'lafk-b1', col: '#6B21A8', fw: 700, lbl: 'High' };
    if (v >= 0.339) return { cls: 'lafk-b5', col: '#0C735C', fw: 600, lbl: 'Medium' };
    if (v >= 0.223) return { cls: 'lafk-b10', col: '#875F00', fw: 500, lbl: 'Acceptable' };
    return { cls: 'lafk-b0', col: '#5F6771', fw: 400, lbl: 'Below cutoff' };
  }

  function renderKinaseDetailPanel({ sp, subLabel, subAcc, selData, limit = 5, stale, onAtlasUpdate }) {
    const top = selData.kinases.slice(0, limit);
    ensureLiviaAtlasPairs(sp.id, subAcc, top.map((k) => k.kinase_accession), stale, onAtlasUpdate);
    const base = atlasBaseUrl();
    return `<div class="lafk-panel">
      <div class="lafk-panel-hd">
        <b>${esc(subLabel)} ${esc(selData.unp_residue_name + selData.unp_residue_number)}</b>
        <span>ETD@10 = <b>${Number(selData.site_prediction_confidence).toFixed(2)}</b></span>
        ${tierPill(sp, selData.site_prediction_confidence, selData.confidence_classification)}
        <span style="color:#64748B">· Top candidate ${esc(sp.label)} Ser/Thr kinases (out of ${selData.kinases.length})</span>
      </div>
      <div class="lafk-tw"><table class="lafk-tbl">
        <thead><tr><th class="c">Rank</th><th>Kinase</th><th>Group / Family</th><th class="n">AFK P(k,s)</th><th class="n">iLIS</th><th>LIVIA Atlas</th></tr></thead>
        <tbody>${top.map((k, i) => {
          const hit = atlasPairCache.get(`${sp.id}:${subAcc}:${k.kinase_accession}`);
          let ilisCell = '<span style="color:#94A3B8">Checking…</span>';
          let linkCell = '<span style="color:#94A3B8">—</span>';
          if (hit) {
            if (hit.tested && Number.isFinite(hit.best)) {
              const b = atlasIlisBand(hit.best);
              ilisCell = `<b style="color:${b.col};font-weight:${b.fw}">${hit.best.toFixed(3)}</b> <span class="lafk-tier ${b.cls}">${b.lbl}</span>`;
              linkCell = `<a class="lafk-link" href="${base}#/${sp.id}/${encodeURIComponent(hit.subKey)}/${encodeURIComponent(hit.row.key)}" target="_blank" rel="noopener" title="Open ${esc(subLabel)} × ${esc(k.kinase_name || k.kinase_accession)} in LIVIA Atlas (2D contacts &amp; 3D structure)">Open pair ↗</a>`;
            } else if (hit.row) {
              ilisCell = `<span style="color:#64748B">${hit.hasTested ? 'Not folded' : 'Below cutoff / not folded'}</span>`;
              linkCell = `<a class="lafk-link" href="${base}#/${sp.id}/${encodeURIComponent(hit.row.key)}" target="_blank" rel="noopener" title="Open ${esc(k.kinase_name || k.kinase_accession)} in LIVIA Atlas">Kinase ↗</a>`;
            } else {
              ilisCell = '<span style="color:#64748B">Not in Atlas</span>';
              linkCell = '<span style="color:#94A3B8">—</span>';
            }
          }
          return `<tr>
            <td class="c">#${i + 1}</td>
            <td><b>${esc(k.kinase_name || k.kinase_accession)}</b> <span style="color:#64748B">${esc(k.kinase_accession)}</span></td>
            <td style="color:#64748B">${esc([k.kinase_group, k.kinase_family].filter(Boolean).join(' / '))}</td>
            <td class="n"><span class="lafk-band" style="${probStyle(k.score)}">${Number(k.score).toFixed(2)}</span></td>
            <td class="n">${ilisCell}</td>
            <td>${linkCell}</td>
          </tr>`;
        }).join('')}</tbody>
      </table></div>
    </div>`;
  }

  function overlapOfSite(unpPos, chain) {
    const off = (chain && chain.offset) || 0;
    const localPos = unpPos - off;
    const L = (chain && chain.len) || 0;
    if (L > 0 && (localPos < 1 || localPos > L)) {
      return {
        localPos,
        cls: 'outside',
        label: 'Outside construct',
        tip: `UniProt residue ${unpPos} is outside this folded fragment (${off + 1}–${off + L})`,
      };
    }
    const clir = chain && chain.clirSet;
    const lir = chain && chain.lirSet;
    const hasIface = (clir && clir.size > 0) || (lir && lir.size > 0);
    if (!hasIface) return { localPos, cls: 'none', label: 'No 3D interface', tip: 'No LIR/cLIR contacts on this chain in the selected model' };
    const dc = minDist(localPos, clir);
    if (dc === 0) return { localPos, cls: 'direct', label: 'At cLIR', tip: `Residue ${localPos} is at a predicted contact residue (cLIR: PAE ≤ 12 Å, Cβ ≤ 8 Å)` };
    if (dc <= 5) return { localPos, cls: 'direct', label: `Near cLIR (±${dc} aa)`, tip: `Residue ${localPos} is within ${dc} aa in sequence of a predicted contact residue (cLIR; 1D sequence offset, not 3D distance)` };
    const dl = minDist(localPos, lir);
    if (dl === 0) return { localPos, cls: 'lir', label: 'In LIR', tip: `Residue ${localPos} is at a local interaction interface residue (LIR: PAE ≤ 12 Å)` };
    if (dl <= 5) return { localPos, cls: 'lir', label: `Near LIR (±${dl} aa)`, tip: `Residue ${localPos} is within ${dl} aa in sequence of a LIR residue (1D sequence offset)` };
    const dist = Math.min(dc, dl);
    return { localPos, cls: 'distal', label: `Distal (${dist} aa)`, tip: `${dist} aa in sequence from nearest LIR/cLIR contact` };
  }

  function buildAf3Json(kinName, kinSeq, subName, subSeq) {
    const job = `AFK_${kinName}_${subName}_ATP_Mg`.replace(/[^\w.-]+/g, '_').slice(0, 64);
    return JSON.stringify([{
      name: job,
      modelSeeds: [1],
      sequences: [
        { proteinChain: { sequence: kinSeq, count: 1 } },
        { proteinChain: { sequence: subSeq, count: 1 } },
        { ligand: { ligand: 'CCD_ADP', count: 1 } },
        { ion: { ion: 'MG', count: 2 } },
      ],
      dialect: 'alphafoldserver',
      version: 1,
    }], null, 2);
  }

  function renderLollipopSvg(svgHost, opts) {
    if (!svgHost) return;
    const {
      len, items, selectedPos, mode, lirRanges, clirRanges,
      queryCol = '#00897B', queryLight = '#80CBC4', sp,
      onHover, onClick,
    } = opts;
    const L = Math.max(1, len || 1);
    const inWin = items.filter((d) => {
      const lp = d.ovl ? d.ovl.localPos : d.pos;
      return lp >= 1 && lp <= L;
    });
    if (!inWin.length) {
      svgHost.innerHTML = '<div style="padding:10px;font-size:12.5px;color:#64748B">All Ser/Thr phosphosites lie outside this folded construct fragment (see table below).</div>';
      return;
    }
    const W = 920, padL = 36, padR = 24, iw = W - padL - padR;
    const H = 88, baseY = H - 22, maxStem = baseY - 26;
    const xOf = (pos) => padL + ((Math.max(1, Math.min(L, pos)) - 0.5) / L) * iw;
    const maxVal = mode === 'pair' ? 1 : Math.max(2.8, ...inWin.map((d) => d.etd || 0));

    let trackBars = `<rect x="${padL}" y="${baseY}" width="${iw}" height="7" rx="3.5" fill="#E5E9F0"/>`;
    for (const [s, e] of lirRanges || []) {
      const x1 = padL + ((Math.max(1, s) - 1) / L) * iw;
      const x2 = padL + (Math.min(L, e) / L) * iw;
      trackBars += `<rect x="${x1.toFixed(1)}" y="${baseY}" width="${Math.max(2, x2 - x1).toFixed(1)}" height="7" fill="${queryLight}" opacity="0.85"><title>LIR ${s}–${e}</title></rect>`;
    }
    for (const [s, e] of clirRanges || []) {
      const x1 = padL + ((Math.max(1, s) - 1) / L) * iw;
      const x2 = padL + (Math.min(L, e) / L) * iw;
      trackBars += `<rect x="${x1.toFixed(1)}" y="${baseY}" width="${Math.max(2, x2 - x1).toFixed(1)}" height="7" fill="${queryCol}"><title>cLIR ${s}–${e}</title></rect>`;
    }

    const step = L > 2000 ? 500 : L > 900 ? 200 : L > 350 ? 100 : 50;
    let axis = '';
    const ticks = [1];
    for (let t = step; t < L - step * 0.25; t += step) ticks.push(t);
    if (L > 1) ticks.push(L);
    for (const t of ticks) {
      const tx = xOf(t).toFixed(1);
      axis += `<line x1="${tx}" y1="${baseY + 7}" x2="${tx}" y2="${baseY + 10}" stroke="#CBD5E1" stroke-width="1"/>`;
      axis += `<text x="${tx}" y="${baseY + 19}" text-anchor="${t === 1 ? 'start' : t === L ? 'end' : 'middle'}" font-size="9.5" fill="#64748B" font-family="ui-monospace, monospace">${t}</text>`;
    }

    const rankedForLabel = inWin
      .slice()
      .sort((a, b) => (mode === 'pair' ? (b.prob - a.prob) : (b.etd - a.etd)))
      .slice(0, 7);
    const labelPos = new Set();
    const placedX = [];
    const selItem = selectedPos ? inWin.find((d) => d.pos === selectedPos) : null;
    if (selItem) {
      placedX.push(xOf(selItem.ovl ? selItem.ovl.localPos : selItem.pos));
      labelPos.add(selItem.pos);
    }
    for (const d of rankedForLabel) {
      if (d.pos === selectedPos) continue;
      const lp = d.ovl ? d.ovl.localPos : d.pos;
      const xx = xOf(lp);
      if (placedX.some((px) => Math.abs(px - xx) < 42)) continue;
      placedX.push(xx);
      labelPos.add(d.pos);
    }

    let lollies = '';
    let labels = '';
    for (const d of inWin) {
      const lp = d.ovl ? d.ovl.localPos : d.pos;
      const x = xOf(lp);
      const val = mode === 'pair' ? (d.prob || 0) : (d.etd || 0);
      const h = 8 + Math.min(1, Math.max(0, val / maxVal)) * maxStem;
      const y = baseY - h;
      const cls = d.tier && TIER_CLS[d.tier] ? d.tier : tierOf(sp, d.etd);
      const col = mode === 'mono' ? (TIER_COL[cls] || '#526277') : (OVL_COL[(d.ovl && d.ovl.cls) || 'none'] || '#94A3B8');
      const isSel = selectedPos === d.pos;
      const r = isSel ? 5.0 : (mode === 'pair' ? (d.prob >= 0.25 ? 4.2 : 3.2) : (d.etd >= ((sp && sp.cuts[1]) || 1.75) ? 4.2 : 3.2));
      const tip = mode === 'pair'
        ? `${d.res}${d.pos} · P=${d.prob.toFixed(2)} (rank #${d.rank}/${d.totalKinases}) · ETD=${d.etd.toFixed(2)} (${TIER_LBL[cls] || cls})${d.ovl && d.ovl.label ? ` · ${d.ovl.label}` : ''}`
        : `${d.res}${d.pos} · ETD=${d.etd.toFixed(2)} (${TIER_LBL[cls] || cls})${d.ovl && d.ovl.label ? ` · ${d.ovl.label}` : ''} · click to inspect candidate kinases`;
      lollies += `<g class="lafk-pin${isSel ? ' sel' : ''}" data-pos="${d.pos}" data-lpos="${lp}" tabindex="0" role="button" aria-label="${esc(tip)}">
        <line x1="${x.toFixed(1)}" y1="${baseY}" x2="${x.toFixed(1)}" y2="${y.toFixed(1)}" stroke="${isSel ? '#1A5276' : col}" stroke-width="${isSel ? 2.0 : 1.2}" opacity="${isSel ? 1 : 0.8}"/>
        <circle cx="${x.toFixed(1)}" cy="${y.toFixed(1)}" r="${r}" fill="${col}" stroke="${isSel ? '#1A5276' : '#fff'}" stroke-width="${isSel ? 2.0 : 1.0}"/>
        <title>${esc(tip)}</title>
      </g>`;
      if (labelPos.has(d.pos)) {
        const ly = Math.max(11, y - r - 4);
        labels += `<text x="${x.toFixed(1)}" y="${ly.toFixed(1)}" text-anchor="middle" font-size="10" font-weight="${isSel ? 700 : 600}" fill="${isSel ? '#1A5276' : '#1E293B'}" font-family="ui-monospace, monospace" pointer-events="none">${esc(d.res + d.pos)}</text>`;
      }
    }

    const yLabel = mode === 'pair' ? 'AFK P(k,s)' : 'ETD@10';
    const capBody = mode === 'mono'
      ? `<span><b>ETD@10</b> (height)</span>
        <span><i class="lafk-dot" style="background:#6B21A8"></i>Very high</span>
        <span><i class="lafk-dot" style="background:#0B7A61"></i>High</span>
        <span><i class="lafk-dot" style="background:#9A6700"></i>Medium</span>
        <span><i class="lafk-dot" style="background:#526277"></i>Low</span>
        <span style="color:#64748B">· click any site to inspect kinases</span>`
      : `<span><b>${yLabel}</b> (height)</span>
        <span><i class="lafk-dot" style="background:#0B7A61"></i>At/near cLIR</span>
        <span><i class="lafk-dot" style="background:#2471A3"></i>In LIR</span>
        <span><i class="lafk-dot" style="background:#7C8B9E"></i>Distal</span>
        <span><i class="lafk-dot" style="background:#94A3B8"></i>No interface</span>
        <span style="color:#64748B">· bar: LIR / cLIR</span>`;
    svgHost.innerHTML = `<div class="lafk-svg-cap">${capBody}</div>
      <svg class="lafk-svg" viewBox="0 0 ${W} ${H}" role="img" aria-label="Phosphorylation sites across chain sequence">
        ${trackBars}${axis}${lollies}${labels}
      </svg>`;

    svgHost.querySelectorAll('.lafk-pin').forEach((el) => {
      const pos = +el.dataset.pos;
      const lpos = +el.dataset.lpos;
      el.onmouseenter = () => onHover && onHover(lpos);
      el.onmouseleave = () => onHover && onHover(0);
      el.onclick = () => onClick && onClick(pos, lpos);
      el.onkeydown = (e) => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); onClick && onClick(pos, lpos); } };
    });
  }

  function sync3dHover(frameId, chainId, localPos, maxLen) {
    if (!frameId || !chainId) return;
    if (localPos >= 1 && (!maxLen || localPos <= maxLen)) {
      if (typeof root.highlightMolstarResidue === 'function') root.highlightMolstarResidue(frameId, chainId, localPos, localPos);
    } else if (typeof root.clearMolstarHighlight === 'function') {
      root.clearMolstarHighlight(frameId);
    }
  }

  function sync3dFocus(frameId, chainId, localPos, maxLen) {
    if (!frameId || !chainId || localPos < 1 || (maxLen && localPos > maxLen)) return;
    if (typeof root.focusMolstarResidue === 'function') root.focusMolstarResidue(frameId, chainId, localPos, localPos);
    else if (typeof root.highlightMolstarResidue === 'function') root.highlightMolstarResidue(frameId, chainId, localPos, localPos);
  }

  async function mount(opts) {
    injectCss();
    const { cardEl, contentEl, chains = [], frameId = 'viewer3d-frame', isStale } = opts || {};
    if (!cardEl || !contentEl || !chains.length) return;
    const stale = () => (typeof isStale === 'function' ? !!isStale() : false);
    setSeqPsData(null);

    // Filter chains belonging to unsupported taxa (allow unknown/unset taxonId to attempt resolution by UniProt accession)
    const eligible = chains
      .map((c, idx) => ({ ...c, idx, sp: spForTaxon(c.taxId), accList: candidateAccs(c) }))
      .filter((c) => c.sp && c.accList.length > 0);

    if (!eligible.length) {
      cardEl.style.display = 'none';
      if (root.LiviaSubnav && root.LiviaSubnav.refresh) root.LiviaSubnav.refresh();
      return;
    }

    const sums = await Promise.all(eligible.map((c) => fetchKinaseSummary(c.accList)));
    if (stale()) return;

    const kinEntries = [];
    eligible.forEach((c, i) => {
      if (sums[i]) kinEntries.push({ chain: c, sum: sums[i] });
    });

    // Branch A: Kinase complex -> show every kinase->subunit view + remaining subunits' own phosphosites
    if (kinEntries.length > 0) {
      const nameCounts = new Map();
      eligible.forEach((c) => { const nm = c.sym || c.chainId; nameCounts.set(nm, (nameCounts.get(nm) || 0) + 1); });
      const chLbl = (c) => {
        const nm = c.sym || c.chainId;
        return (nameCounts.get(nm) || 0) > 1 && c.chainId && nm !== c.chainId ? `${nm} (${c.chainId})` : nm;
      };
      const ksJobs = [];
      const seenJob = new Set();
      if (eligible.length === 1) {
        ksJobs.push({ kin: kinEntries[0].chain, sum: kinEntries[0].sum, sub: eligible[0] });
      } else {
        for (const ke of kinEntries) {
          for (const sub of eligible) {
            if (sub.idx === ke.chain.idx) continue;
            const jk = `${ke.sum.kinase_accession}|${sub.accList[0]}|${sub.chainId}`;
            if (seenJob.has(jk)) continue;
            seenJob.add(jk);
            ksJobs.push({ kin: ke.chain, sum: ke.sum, sub });
          }
        }
      }

      const resolvedKs = (await Promise.all(ksJobs.map(async (job) => {
        const ph = await fetchPhosphoSites(job.sub.accList);
        if (!ph) return null;
        const ann = await fetchSubstrateAnnotations(ph.acc);
        if (!ann || !Array.isArray(ann.results) || !ann.results.length) return null;
        const kinAcc = job.sum.kinase_accession;
        const sp = job.sub.sp || job.kin.sp || DEFAULT_SP;
        const sites = ann.results.map((s) => {
          const sorted = (s.kinases || []).slice().sort((a, b) => (b.score || 0) - (a.score || 0));
          const rIdx = sorted.findIndex((k) => k.kinase_accession === kinAcc);
          const kHit = rIdx >= 0 ? sorted[rIdx] : null;
          const pos = +s.unp_residue_number;
          return {
            pos,
            res: s.unp_residue_name || '',
            etd: Number(s.site_prediction_confidence),
            tier: s.confidence_classification || tierOf(sp, s.site_prediction_confidence),
            prob: kHit ? Number(kHit.score) : 0,
            rank: rIdx >= 0 ? rIdx + 1 : sorted.length + 1,
            totalKinases: sorted.length || sp.totalKinases,
            top3: sorted.slice(0, 3),
            kinases: sorted,
          };
        });
        return { kind: 'ks', kin: job.kin, kinSum: job.sum, sub: job.sub, subAcc: ph.acc, sp, sites };
      }))).filter(Boolean);

      if (stale()) return;

      const coveredSubIdx = new Set(resolvedKs.map((d) => d.sub.idx));
      const extraSubPh = (await Promise.all(
        eligible
          .map((c, idx) => ({ chain: c, sum: sums[idx] || null }))
          .filter((x) => !coveredSubIdx.has(x.chain.idx))
          .map(async (x) => {
            const ph = await fetchPhosphoSites(x.chain.accList);
            if (!ph || !ph.sites.length) return null;
            return { kind: 'ptm', sub: x.chain, kinSum: x.sum, subAcc: ph.acc, sp: x.chain.sp || DEFAULT_SP, ph };
          })
      )).filter(Boolean);

      if (stale()) return;
      const views = [...resolvedKs, ...extraSubPh];
      if (!views.length) {
        cardEl.style.display = 'none';
        if (root.LiviaSubnav && root.LiviaSubnav.refresh) root.LiviaSubnav.refresh();
        return;
      }

      let activeViewIdx = 0;
      let filterMode = 'auto';
      let ptmFilter = 'auto';
      let selectedPos = 0;
      let showAllRows = false;
      let loadingSiteKey = '';
      const siteKinCache = new Map();
      const hydInflight = new Set();
      const hydDone = new Set();

      const updateBranchASeqOverlay = () => {
        const seqMap = new Map();
        for (const v of views) {
          const chId = v.sub.chainId || 'A';
          const off = v.sub.offset || 0;
          if (v.kind === 'ks') {
            const kSym = v.kin.sym || v.kin.chainId;
            for (const s of v.sites) {
              const topTxt = (s.top3 && s.top3.length)
                ? `; top: ${s.top3.slice(0, 2).map((k) => `${k.kinase_name} (${Number(k.score).toFixed(2)})`).join(', ')}`
                : '';
              const extra = `P(${kSym}) ${s.prob.toFixed(2)}, #${s.rank}${topTxt}`;
              addSeqPsEntry(seqMap, chId, off, s, v.sp, extra);
            }
          } else {
            for (const s of v.ph.sites) {
              const cached = siteKinCache.get(`${v.subAcc}:${s.pos}`);
              const topTxt = (cached && Array.isArray(cached.kinases) && cached.kinases.length)
                ? `top: ${cached.kinases.slice(0, 3).map((k) => `${k.kinase_name} (${Number(k.score).toFixed(2)})`).join(', ')}`
                : '';
              addSeqPsEntry(seqMap, chId, off, s, v.sp, topTxt);
            }
          }
        }
        setSeqPsData(seqMap);
      };

      const loadSite = async (acc, pos) => {
        const key = `${acc}:${pos}`;
        if (siteKinCache.has(key)) { render(); return; }
        loadingSiteKey = key;
        render();
        const data = await fetchSiteKinases(acc, pos);
        if (stale()) return;
        loadingSiteKey = '';
        siteKinCache.set(key, data);
        render();
        updateBranchASeqOverlay();
      };

      const render = () => {
        if (stale()) return;
        const cur = views[activeViewIdx] || views[0];
        const meta = views.map((v) => {
          if (v.kind === 'ks') {
            const enr = v.sites.map((s) => ({ ...s, ovl: overlapOfSite(s.pos, v.sub) }));
            const act = enr.filter((s) => isActionable(v.sp, s.etd, s.prob) && s.rank <= 25);
            const nDir = act.filter((s) => s.ovl.cls === 'direct').length;
            return { enr, act, nDir, lbl: `${chLbl(v.kin)} → ${chLbl(v.sub)} (${enr.length})` };
          }
          const enr = v.ph.sites.map((x) => ({ ...x, tier: tierOf(v.sp, x.etd), ovl: overlapOfSite(x.pos, v.sub) }));
          const nDir = enr.filter((x) => x.ovl.cls === 'direct').length;
          return { enr, nDir, lbl: `${chLbl(v.sub)} sites (${nDir ? `${nDir} cLIR · ` : ''}${enr.length})` };
        });

        const dirBtns = views.length === 2
          ? `<div class="lafk-seg" role="group">${meta.map((m, i) => `<button type="button" data-dir="${i}" class="${i === activeViewIdx ? 'on' : ''}">${esc(m.lbl)}</button>`).join('')}</div>`
          : '';
        const multiDirBar = views.length > 2
          ? `<div class="lafk-subbar" role="group" aria-label="Subunit phosphosite views"><span class="lafk-sublbl">Subunits (${views.length}):</span>${meta.map((m, i) => `<button type="button" data-dir="${i}" class="${i === activeViewIdx ? 'on' : ''}">${esc(m.lbl)}</button>`).join('')}</div>`
          : '';

        if (cur.kind === 'ptm') {
          hydrateAllSiteKinases(cur.subAcc, siteKinCache, hydInflight, hydDone, stale, () => {
            render();
            updateBranchASeqOverlay();
          });
          const enr = meta[activeViewIdx].enr;
          const subLen = cur.sub.len || Math.max(1, ...enr.map((s) => s.pos));
          const nearList = enr.filter((s) => s.ovl.cls === 'direct' || s.ovl.cls === 'lir');
          const directList = enr.filter((s) => s.ovl.cls === 'direct');
          const eff = ptmFilter === 'auto' ? (nearList.length ? 'near' : 'all') : ptmFilter;
          const shown = (eff === 'direct' ? directList : eff === 'near' ? nearList : enr)
            .slice()
            .sort((a, b) => ((OVL_RANK[a.ovl.cls] ?? 9) - (OVL_RANK[b.ovl.cls] ?? 9)) || (b.etd - a.etd));
          if (selectedPos && !shown.some((s) => s.pos === selectedPos)) selectedPos = 0;
          if (selectedPos && !showAllRows && shown.findIndex((s) => s.pos === selectedPos) >= 12) showAllRows = true;
          const vis = showAllRows ? shown : shown.slice(0, 12);
          const nOutside = enr.filter((s) => s.ovl.cls === 'outside').length;
          const selKey = selectedPos ? `${cur.subAcc}:${selectedPos}` : '';
          const selData = selKey ? siteKinCache.get(selKey) : null;
          const isLoad = selKey && loadingSiteKey === selKey;

          let detailHtml = '';
          if (isLoad) {
            detailHtml = `<div class="lafk-panel" style="color:#64748B">Loading candidate upstream kinases for ${esc(cur.sub.sym || cur.sub.chainId)} residue ${selectedPos}…</div>`;
          } else if (selData && Array.isArray(selData.kinases)) {
            detailHtml = renderKinaseDetailPanel({ sp: cur.sp, subLabel: cur.sub.sym || cur.sub.chainId, subAcc: cur.subAcc, selData, limit: 5, stale, onAtlasUpdate: render });
          }

          contentEl.innerHTML = `<div class="lafk-head">
              <div class="lafk-sub"><b>${esc(chLbl(cur.sub))}</b> ${cur.kinSum ? `<span class="lafk-tag">${esc(cur.kinSum.kinase_group || 'Ser/Thr')} kinase</span> ` : ''}(UniProt ${esc(cur.subAcc)}) · ${fmtInt(enr.length)} Ser/Thr sites · ${directList.length ? `<b>${directList.length}</b> at/near cLIR (±5 aa)` : nearList.length ? `<b>${nearList.length}</b> in 3D LIR` : 'no sites in 3D LIR/cLIR'}</div>
              <div class="lafk-ctl">
                ${dirBtns}
                <div class="lafk-seg" role="group">
                  <button type="button" data-pf="near" class="${eff === 'near' ? 'on' : ''}">Near interface (${nearList.length})</button>
                  <button type="button" data-pf="direct" class="${eff === 'direct' ? 'on' : ''}">At/near cLIR (${directList.length})</button>
                  <button type="button" data-pf="all" class="${eff === 'all' ? 'on' : ''}">All (${enr.length})</button>
                </div>
              </div>
            </div>
            ${multiDirBar}
            ${nOutside ? `<div class="lafk-note">${nOutside} phosphosite${plS(nOutside)} fall outside the folded construct fragment (${(cur.sub.offset || 0) + 1}–${(cur.sub.offset || 0) + cur.sub.len}).</div>` : ''}
            <div class="lafk-svg-wrap" id="lafk-svg"></div>
            ${shown.length ? `<div class="lafk-tw"><table class="lafk-tbl">
              <thead><tr><th>Site</th><th class="n">ETD@10</th><th>Trust tier</th><th>LIVIA 3D overlap</th><th>Candidate upstream kinases</th></tr></thead>
              <tbody>${vis.map((s) => {
                const cached = siteKinCache.get(`${cur.subAcc}:${s.pos}`);
                const kCell = cached && Array.isArray(cached.kinases)
                  ? (cached.kinases.length ? cached.kinases.slice(0, 3).map((k) => `${esc(k.kinase_name)} (${Number(k.score).toFixed(2)})`).join(' · ') : '<span style="color:#64748B">—</span>')
                  : hydDone.has(cur.subAcc)
                    ? '<span style="color:#64748B">—</span>'
                    : '<span style="color:#64748B">Loading…</span>';
                return `<tr class="lafk-row${selectedPos === s.pos ? ' on' : ''}" data-pos="${s.pos}" data-lpos="${s.ovl.localPos}">
                  <td><b>${esc(s.res + s.pos)}</b>${cur.sub.offset ? ` <span style="color:#64748B;font-size:11px">(pos ${s.ovl.localPos})</span>` : ''}</td>
                  <td class="n">${Number.isFinite(s.etd) ? s.etd.toFixed(2) : '—'}</td>
                  <td>${tierPill(cur.sp, s.etd, s.tier)}</td>
                  <td><span class="lafk-ovl o-${s.ovl.cls}" title="${esc(s.ovl.tip)}">${esc(s.ovl.label)}</span></td>
                  <td class="lafk-topks">${kCell}</td>
                </tr>`;
              }).join('')}</tbody>
            </table></div>${shown.length > 12 ? `<div class="lafk-pager"><button type="button" class="lafk-btn" id="lafk-more">${showAllRows ? `Show top 12 of ${shown.length}` : `Show all ${shown.length} sites`}</button></div>` : ''}` : '<div style="padding:8px 0;color:#64748B">No sites match this filter.</div>'}
            ${detailHtml}
            <div class="lafk-lic">Predictions from <a href="https://alphafold.ebi.ac.uk/entry/${esc(cur.subAcc)}" target="_blank" rel="noopener">AlphaFold Kinome (EMBL-EBI / Google DeepMind) ↗</a> · Basu et al. (2026) · <b>CC BY-NC 4.0 (non-commercial use only)</b>.</div>`;

          renderLollipopSvg(contentEl.querySelector('#lafk-svg'), {
            len: subLen, items: shown, selectedPos, mode: 'ptm',
            lirRanges: toRanges(cur.sub.lirSet), clirRanges: toRanges(cur.sub.clirSet),
            queryCol: cur.sub.color || '#00897B', queryLight: cur.sub.lightColor || '#80CBC4',
            sp: cur.sp,
            onHover: (lpos) => sync3dHover(frameId, cur.sub.chainId, lpos, cur.sub.len),
            onClick: (pos, lpos) => { selectedPos = pos; sync3dFocus(frameId, cur.sub.chainId, lpos, cur.sub.len); loadSite(cur.subAcc, pos); },
          });
          contentEl.querySelectorAll('[data-dir]').forEach((b) => { b.onclick = () => { activeViewIdx = +b.dataset.dir; filterMode = 'auto'; ptmFilter = 'auto'; selectedPos = 0; showAllRows = false; render(); }; });
          contentEl.querySelectorAll('[data-pf]').forEach((b) => { b.onclick = () => { ptmFilter = b.dataset.pf; showAllRows = false; render(); }; });
          const more = contentEl.querySelector('#lafk-more');
          if (more) more.onclick = () => { showAllRows = !showAllRows; render(); };
          contentEl.querySelectorAll('.lafk-row').forEach((tr) => {
            const pos = +tr.dataset.pos, lpos = +tr.dataset.lpos;
            tr.onmouseenter = () => sync3dHover(frameId, cur.sub.chainId, lpos, cur.sub.len);
            tr.onmouseleave = () => sync3dHover(frameId, cur.sub.chainId, 0, cur.sub.len);
            tr.onclick = () => { selectedPos = pos; sync3dFocus(frameId, cur.sub.chainId, lpos, cur.sub.len); loadSite(cur.subAcc, pos); };
          });
          cardEl.style.display = '';
          if (root.LiviaSubnav && root.LiviaSubnav.refresh) root.LiviaSubnav.refresh();
          return;
        }

        const enr = meta[activeViewIdx].enr;
        const actionable = meta[activeViewIdx].act;
        const top10 = enr.filter((s) => s.rank <= 10);
        const effMode = filterMode === 'auto' ? (actionable.length ? 'actionable' : top10.length ? 'top10' : 'all') : filterMode;
        const shown = (effMode === 'actionable' ? actionable : effMode === 'top10' ? top10 : enr)
          .slice()
          .sort((a, b) => (b.prob - a.prob) || (a.rank - b.rank) || (b.etd - a.etd));
        if (selectedPos && !shown.some((s) => s.pos === selectedPos)) selectedPos = 0;
        if (selectedPos && !showAllRows && shown.findIndex((s) => s.pos === selectedPos) >= 12) showAllRows = true;
        const vis = showAllRows ? shown : shown.slice(0, 12);
        const nDirect = shown.filter((s) => s.ovl.cls === 'direct').length;
        const nOutside = enr.filter((s) => s.ovl.cls === 'outside').length;
        const bestSite = enr.reduce((b, s) => (!b || s.prob > b.prob ? s : b), null);
        const emptyNote = (actionable.length === 0 && effMode === 'all')
          ? `<div class="lafk-note">No actionable or top-10 ranked sites for ${esc(cur.kin.sym || cur.kin.chainId)} → ${esc(cur.sub.sym || cur.sub.chainId)} (max AFK P = ${bestSite ? bestSite.prob.toFixed(2) : '0.00'}, best rank #${bestSite ? bestSite.rank : '—'} / ${bestSite ? bestSite.totalKinases : ''}); showing all ${enr.length} sites.</div>`
          : '';
        const kinSeq = cur.kin.seq || '';
        const subSeq = cur.sub.seq || '';
        const subLen = cur.sub.len || Math.max(1, ...enr.map((s) => s.pos));

        const selKsSite = selectedPos ? shown.find((s) => s.pos === selectedPos) : null;
        const ksDetailHtml = (selKsSite && Array.isArray(selKsSite.kinases))
          ? renderKinaseDetailPanel({
              sp: cur.sp,
              subLabel: cur.sub.sym || cur.sub.chainId,
              subAcc: cur.subAcc,
              selData: {
                unp_residue_name: selKsSite.res,
                unp_residue_number: selKsSite.pos,
                site_prediction_confidence: selKsSite.etd,
                confidence_classification: selKsSite.tier,
                kinases: selKsSite.kinases,
              },
              limit: 5,
              stale,
              onAtlasUpdate: render,
            })
          : '';

        contentEl.innerHTML = `<div class="lafk-head">
            <div class="lafk-sub">${esc(chLbl(cur.kin))} <span class="lafk-tag">${esc(cur.kinSum.kinase_group || 'Ser/Thr')} kinase</span> → <b>${esc(chLbl(cur.sub))}</b> (UniProt ${esc(cur.subAcc)}) · ${fmtInt(enr.length)} Ser/Thr sites · ${nDirect ? `<b>${nDirect}</b> at/near cLIR (±5 aa)` : 'no displayed site within 5 aa in sequence of cLIR'}</div>
            <div class="lafk-ctl">
              ${dirBtns}
              <div class="lafk-seg" role="group">
                <button type="button" data-f="actionable" class="${effMode === 'actionable' ? 'on' : ''}">Actionable (${actionable.length})</button>
                <button type="button" data-f="top10" class="${effMode === 'top10' ? 'on' : ''}">Top-10 rank (${top10.length})</button>
                <button type="button" data-f="all" class="${effMode === 'all' ? 'on' : ''}">All (${enr.length})</button>
              </div>
              ${kinSeq && subSeq ? '<button type="button" class="lafk-btn" id="lafk-af3" title="Download AlphaFold 3 JSON with ADP and 2 Mg²⁺ cofactors">↓ AF3 JSON (ADP+Mg²⁺)</button>' : ''}
            </div>
          </div>
          ${multiDirBar}
          ${emptyNote}
          ${nOutside ? `<div class="lafk-note">${nOutside} phosphosite${plS(nOutside)} fall outside the folded construct fragment (${(cur.sub.offset || 0) + 1}–${(cur.sub.offset || 0) + cur.sub.len}).</div>` : ''}
          <div class="lafk-svg-wrap" id="lafk-svg"></div>
          ${shown.length ? `<div class="lafk-tw"><table class="lafk-tbl">
            <thead><tr><th>Site</th><th class="n">AFK P(${esc(cur.kin.sym || cur.kin.chainId)})</th><th class="c">Kinase rank</th><th class="n">ETD@10</th><th>Trust tier</th><th>LIVIA 3D overlap</th><th>Top predicted kinases at site</th></tr></thead>
            <tbody>${vis.map((s) => `<tr class="lafk-row${selectedPos === s.pos ? ' on' : ''}" data-pos="${s.pos}" data-lpos="${s.ovl.localPos}">
              <td><b>${esc(s.res + s.pos)}</b>${cur.sub.offset ? ` <span style="color:#64748B;font-size:11px">(pos ${s.ovl.localPos})</span>` : ''}</td>
              <td class="n"><span class="lafk-band" style="${probStyle(s.prob)}">${s.prob.toFixed(2)}</span></td>
              <td class="c">#${s.rank} / ${s.totalKinases}</td>
              <td class="n">${Number.isFinite(s.etd) ? s.etd.toFixed(2) : '—'}</td>
              <td>${tierPill(cur.sp, s.etd, s.tier)}</td>
              <td><span class="lafk-ovl o-${s.ovl.cls}" title="${esc(s.ovl.tip)}">${esc(s.ovl.label)}</span></td>
              <td class="lafk-topks">${s.top3.map((k) => k.kinase_accession === cur.kinSum.kinase_accession ? `<b>${esc(k.kinase_name)} (${Number(k.score).toFixed(2)})</b>` : `${esc(k.kinase_name)} (${Number(k.score).toFixed(2)})`).join(' · ')}</td>
            </tr>`).join('')}</tbody>
          </table></div>${shown.length > 12 ? `<div class="lafk-pager"><button type="button" class="lafk-btn" id="lafk-more">${showAllRows ? `Show top 12 of ${shown.length}` : `Show all ${shown.length} sites`}</button></div>` : ''}` : '<div style="padding:8px 0;color:#64748B">No sites match this filter.</div>'}
          ${ksDetailHtml}
          <div class="lafk-lic">Predictions from <a href="https://alphafold.ebi.ac.uk/entry/${esc(cur.subAcc)}" target="_blank" rel="noopener">AlphaFold Kinome (EMBL-EBI / Google DeepMind) ↗</a> · Basu et al. (2026) · <b>CC BY-NC 4.0 (non-commercial use only)</b>.</div>`;

        renderLollipopSvg(contentEl.querySelector('#lafk-svg'), {
          len: subLen, items: shown, selectedPos, mode: 'pair',
          lirRanges: toRanges(cur.sub.lirSet), clirRanges: toRanges(cur.sub.clirSet),
          queryCol: cur.sub.color || '#E64A19', queryLight: cur.sub.lightColor || '#FFAB91',
          sp: cur.sp,
          onHover: (lpos) => sync3dHover(frameId, cur.sub.chainId, lpos, cur.sub.len),
          onClick: (pos, lpos) => { selectedPos = selectedPos === pos ? 0 : pos; render(); if (selectedPos) sync3dFocus(frameId, cur.sub.chainId, lpos, cur.sub.len); },
        });
        contentEl.querySelectorAll('[data-dir]').forEach((b) => { b.onclick = () => { activeViewIdx = +b.dataset.dir; filterMode = 'auto'; ptmFilter = 'auto'; selectedPos = 0; showAllRows = false; render(); }; });
        contentEl.querySelectorAll('[data-f]').forEach((b) => { b.onclick = () => { filterMode = b.dataset.f; showAllRows = false; render(); }; });
        const more = contentEl.querySelector('#lafk-more');
        if (more) more.onclick = () => { showAllRows = !showAllRows; render(); };
        contentEl.querySelectorAll('.lafk-row').forEach((tr) => {
          const pos = +tr.dataset.pos, lpos = +tr.dataset.lpos;
          tr.onmouseenter = () => sync3dHover(frameId, cur.sub.chainId, lpos, cur.sub.len);
          tr.onmouseleave = () => sync3dHover(frameId, cur.sub.chainId, 0, cur.sub.len);
          tr.onclick = () => { selectedPos = pos; render(); sync3dFocus(frameId, cur.sub.chainId, lpos, cur.sub.len); };
        });
        const dlBtn = contentEl.querySelector('#lafk-af3');
        if (dlBtn) {
          dlBtn.onclick = () => {
            const json = buildAf3Json(cur.kin.sym || cur.kin.chainId, kinSeq, cur.sub.sym || cur.sub.chainId, subSeq);
            const u = URL.createObjectURL(new Blob([json], { type: 'application/json' }));
            const a = document.createElement('a');
            a.href = u;
            a.download = `afk_${cur.kin.sym || 'K'}_${cur.sub.sym || 'S'}_af3.json`.replace(/[^\w.-]+/g, '_');
            a.click();
            setTimeout(() => URL.revokeObjectURL(u), 3000);
          };
        }
        cardEl.style.display = '';
        if (root.LiviaSubnav && root.LiviaSubnav.refresh) root.LiviaSubnav.refresh();
      };

      render();
      updateBranchASeqOverlay();
      return;
    }

    // Branch B: Non-kinase pair -> collapsed-by-default Interface Phosphosites toggle across both chains
    const phList = await Promise.all(eligible.map((c) => fetchPhosphoSites(c.accList)));
    if (stale()) return;
    const sides = [];
    eligible.forEach((c, i) => {
      if (phList[i] && phList[i].sites.length) {
        if (!sides.some((s) => s.ph.acc === phList[i].acc && s.chain.chainId === c.chainId)) {
          sides.push({ chain: c, ph: phList[i], sp: c.sp || DEFAULT_SP });
        }
      }
    });
    if (!sides.length) {
      cardEl.style.display = 'none';
      if (root.LiviaSubnav && root.LiviaSubnav.refresh) root.LiviaSubnav.refresh();
      return;
    }

    let expanded = true;
    let activeSideIdx = -1;
    let ptmFilter = 'auto';
    let selectedPos = 0;
    let showAllRows = false;
    let loadingSiteKey = '';
    const siteKinCache = new Map();
    const hydInflight = new Set();
    const hydDone = new Set();
    const sideNameCounts = new Map();
    sides.forEach((sd) => { const nm = sd.chain.sym || sd.chain.chainId; sideNameCounts.set(nm, (sideNameCounts.get(nm) || 0) + 1); });
    const sideLbl = (sd) => {
      const nm = sd.chain.sym || sd.chain.chainId;
      return (sideNameCounts.get(nm) || 0) > 1 && sd.chain.chainId && nm !== sd.chain.chainId ? `${nm} (${sd.chain.chainId})` : nm;
    };

    const loadPtmSite = async (acc, pos) => {
      const key = `${acc}:${pos}`;
      if (siteKinCache.has(key)) { renderPtm(); return; }
      loadingSiteKey = key;
      renderPtm();
      const data = await fetchSiteKinases(acc, pos);
      if (stale()) return;
      loadingSiteKey = '';
      siteKinCache.set(key, data);
      renderPtm();
      updateBranchBSeqOverlay();
    };

    const updateBranchBSeqOverlay = () => {
      const seqMap = new Map();
      for (const sd of sides) {
        const chId = sd.chain.chainId || 'A';
        const off = sd.chain.offset || 0;
        for (const s of sd.ph.sites) {
          const cached = siteKinCache.get(`${sd.ph.acc}:${s.pos}`);
          const topTxt = (cached && Array.isArray(cached.kinases) && cached.kinases.length)
            ? `top: ${cached.kinases.slice(0, 3).map((k) => `${k.kinase_name} (${Number(k.score).toFixed(2)})`).join(', ')}`
            : '';
          addSeqPsEntry(seqMap, chId, off, s, sd.sp, topTxt);
        }
      }
      setSeqPsData(seqMap);
    };

    const renderPtm = () => {
      if (stale()) return;
      const perSide = sides.map((sd) => {
        const enr = sd.ph.sites.map((x) => ({ ...x, tier: tierOf(sd.sp, x.etd), ovl: overlapOfSite(x.pos, sd.chain) }));
        const nDirect = enr.filter((x) => x.ovl.cls === 'direct').length;
        const nLir = enr.filter((x) => x.ovl.cls === 'lir').length;
        return { ...sd, enr, nDirect, nLir };
      });
      const totalDirect = perSide.reduce((a, x) => a + x.nDirect, 0);
      const totalLir = perSide.reduce((a, x) => a + x.nLir, 0);
      if (activeSideIdx < 0 || activeSideIdx >= perSide.length) {
        let bestIdx = 0;
        perSide.forEach((x, i) => {
          const b = perSide[bestIdx];
          if (x.nDirect > b.nDirect || (x.nDirect === b.nDirect && (x.nLir > b.nLir || (x.nLir === b.nLir && x.enr.length > b.enr.length)))) bestIdx = i;
        });
        activeSideIdx = bestIdx;
      }

      if (!expanded) {
        const desc = perSide.map((x) => `${esc(x.chain.sym || x.chain.chainId)} (${fmtInt(x.enr.length)} site${plS(x.enr.length)}${x.nDirect ? `, ${x.nDirect} near cLIR` : x.nLir ? `, ${x.nLir} in LIR` : ''})`).join(' · ');
        contentEl.innerHTML = `<div class="lafk-head" style="margin:0;align-items:center">
            <div class="lafk-sub">${desc}${totalDirect ? ` · <b>${totalDirect}</b> near 3D cLIR contact` : totalLir ? ` · <b>${totalLir}</b> inside 3D LIR` : ''} <span style="color:#64748B">(CC BY-NC 4.0)</span></div>
            <button type="button" class="lafk-btn" id="lafk-open">Show interface phosphosites ▾</button>
          </div>`;
        const b = contentEl.querySelector('#lafk-open');
        if (b) b.onclick = () => { expanded = true; renderPtm(); };
        cardEl.style.display = '';
        if (root.LiviaSubnav && root.LiviaSubnav.refresh) root.LiviaSubnav.refresh();
        return;
      }

      const cur = perSide[activeSideIdx];
      hydrateAllSiteKinases(cur.ph.acc, siteKinCache, hydInflight, hydDone, stale, () => {
        renderPtm();
        updateBranchBSeqOverlay();
      });
      const nearList = cur.enr.filter((s) => s.ovl.cls === 'direct' || s.ovl.cls === 'lir');
      const directList = cur.enr.filter((s) => s.ovl.cls === 'direct');
      const eff = ptmFilter === 'auto' ? (nearList.length ? 'near' : 'all') : ptmFilter;
      const shown = (eff === 'direct' ? directList : eff === 'near' ? nearList : cur.enr)
        .slice()
        .sort((a, b) => ((OVL_RANK[a.ovl.cls] ?? 9) - (OVL_RANK[b.ovl.cls] ?? 9)) || (b.etd - a.etd));
      if (selectedPos && !shown.some((s) => s.pos === selectedPos)) selectedPos = 0;
      if (selectedPos && !showAllRows && shown.findIndex((s) => s.pos === selectedPos) >= 12) showAllRows = true;
      const vis = showAllRows ? shown : shown.slice(0, 12);
      const nOutside = cur.enr.filter((s) => s.ovl.cls === 'outside').length;
      const sideBtns = perSide.length === 2
        ? `<div class="lafk-seg" role="group">${perSide.map((x, i) => `<button type="button" data-ps="${i}" class="${i === activeSideIdx ? 'on' : ''}">${esc(sideLbl(x))} (${x.nDirect ? `${x.nDirect} cLIR · ` : ''}${x.enr.length})</button>`).join('')}</div>`
        : '';
      const multiSideBar = perSide.length > 2
        ? `<div class="lafk-subbar" role="group" aria-label="Complex subunits"><span class="lafk-sublbl">Subunits (${perSide.length}):</span>${perSide.map((x, i) => `<button type="button" data-ps="${i}" class="${i === activeSideIdx ? 'on' : ''}">${esc(sideLbl(x))} (${x.nDirect ? `${x.nDirect} cLIR · ` : ''}${x.enr.length})</button>`).join('')}</div>`
        : '';

      const selKey = selectedPos ? `${cur.ph.acc}:${selectedPos}` : '';
      const selData = selKey ? siteKinCache.get(selKey) : null;
      const isLoad = selKey && loadingSiteKey === selKey;
      let detailHtml = '';
      if (isLoad) {
        detailHtml = `<div class="lafk-panel" style="color:#64748B">Loading candidate Ser/Thr kinases for ${esc(cur.chain.sym || cur.chain.chainId)} residue ${selectedPos}…</div>`;
      } else if (selData && Array.isArray(selData.kinases)) {
        detailHtml = renderKinaseDetailPanel({ sp: cur.sp, subLabel: cur.chain.sym || cur.chain.chainId, subAcc: cur.ph.acc, selData, limit: 5, stale, onAtlasUpdate: renderPtm });
      }

      contentEl.innerHTML = `<div class="lafk-head">
          <div class="lafk-sub"><b>${esc(sideLbl(cur))}</b> (UniProt ${esc(cur.ph.acc)}) · ${fmtInt(cur.enr.length)} Ser/Thr sites · ${cur.nDirect ? `<b>${cur.nDirect}</b> at/near cLIR (±5 aa)` : cur.nLir ? `<b>${cur.nLir}</b> inside 3D LIR` : 'no sites in 3D LIR/cLIR'}</div>
          <div class="lafk-ctl">
            ${sideBtns}
            <div class="lafk-seg" role="group">
              <button type="button" data-pf="near" class="${eff === 'near' ? 'on' : ''}">Near interface (${nearList.length})</button>
              <button type="button" data-pf="direct" class="${eff === 'direct' ? 'on' : ''}">At/near cLIR (${directList.length})</button>
              <button type="button" data-pf="all" class="${eff === 'all' ? 'on' : ''}">All (${cur.enr.length})</button>
            </div>
            <button type="button" class="lafk-btn" id="lafk-hide">Hide ▴</button>
          </div>
        </div>
        ${multiSideBar}
        ${nOutside ? `<div class="lafk-note">${nOutside} phosphosite${plS(nOutside)} fall outside the folded construct fragment (${(cur.chain.offset || 0) + 1}–${(cur.chain.offset || 0) + cur.chain.len}).</div>` : ''}
        <div class="lafk-svg-wrap" id="lafk-svg"></div>
        ${shown.length ? `<div class="lafk-tw"><table class="lafk-tbl">
          <thead><tr><th>Site</th><th class="n">ETD@10</th><th>Trust tier</th><th>LIVIA 3D overlap</th><th>Candidate kinases</th></tr></thead>
          <tbody>${vis.map((s) => {
            const cached = siteKinCache.get(`${cur.ph.acc}:${s.pos}`);
            const kCell = cached && Array.isArray(cached.kinases)
              ? (cached.kinases.length ? cached.kinases.slice(0, 3).map((k) => `${esc(k.kinase_name)} (${Number(k.score).toFixed(2)})`).join(' · ') : '<span style="color:#64748B">—</span>')
              : hydDone.has(cur.ph.acc)
                ? '<span style="color:#64748B">—</span>'
                : '<span style="color:#64748B">Loading…</span>';
            return `<tr class="lafk-row${selectedPos === s.pos ? ' on' : ''}" data-pos="${s.pos}" data-lpos="${s.ovl.localPos}">
              <td><b>${esc(s.res + s.pos)}</b>${cur.chain.offset ? ` <span style="color:#64748B;font-size:11px">(pos ${s.ovl.localPos})</span>` : ''}</td>
              <td class="n">${Number.isFinite(s.etd) ? s.etd.toFixed(2) : '—'}</td>
              <td>${tierPill(cur.sp, s.etd, s.tier)}</td>
              <td><span class="lafk-ovl o-${s.ovl.cls}" title="${esc(s.ovl.tip)}">${esc(s.ovl.label)}</span></td>
              <td class="lafk-topks">${kCell}</td>
            </tr>`;
          }).join('')}</tbody>
        </table></div>${shown.length > 12 ? `<div class="lafk-pager"><button type="button" class="lafk-btn" id="lafk-more">${showAllRows ? `Show top 12 of ${shown.length}` : `Show all ${shown.length} sites`}</button></div>` : ''}` : '<div style="padding:8px 0;color:#64748B">No sites match this filter.</div>'}
        ${detailHtml}
        <div class="lafk-lic">Predictions from <a href="https://alphafold.ebi.ac.uk/entry/${esc(cur.ph.acc)}" target="_blank" rel="noopener">AlphaFold Kinome (EMBL-EBI / Google DeepMind) ↗</a> · Basu et al. (2026) · <b>CC BY-NC 4.0 (non-commercial use only)</b>.</div>`;

      renderLollipopSvg(contentEl.querySelector('#lafk-svg'), {
        len: cur.chain.len || Math.max(1, ...cur.enr.map((s) => s.pos)),
        items: shown, selectedPos, mode: 'ptm',
        lirRanges: toRanges(cur.chain.lirSet), clirRanges: toRanges(cur.chain.clirSet),
        queryCol: cur.chain.color || '#00897B', queryLight: cur.chain.lightColor || '#80CBC4',
        sp: cur.sp,
        onHover: (lpos) => sync3dHover(frameId, cur.chain.chainId, lpos, cur.chain.len),
        onClick: (pos, lpos) => { selectedPos = pos; sync3dFocus(frameId, cur.chain.chainId, lpos, cur.chain.len); loadPtmSite(cur.ph.acc, pos); },
      });
      contentEl.querySelectorAll('[data-ps]').forEach((b) => { b.onclick = () => { activeSideIdx = +b.dataset.ps; ptmFilter = 'auto'; selectedPos = 0; showAllRows = false; renderPtm(); }; });
      contentEl.querySelectorAll('[data-pf]').forEach((b) => { b.onclick = () => { ptmFilter = b.dataset.pf; showAllRows = false; renderPtm(); }; });
      const hBtn = contentEl.querySelector('#lafk-hide');
      if (hBtn) hBtn.onclick = () => { expanded = false; renderPtm(); };
      const more = contentEl.querySelector('#lafk-more');
      if (more) more.onclick = () => { showAllRows = !showAllRows; renderPtm(); };
      contentEl.querySelectorAll('.lafk-row').forEach((tr) => {
        const pos = +tr.dataset.pos, lpos = +tr.dataset.lpos;
        tr.onmouseenter = () => sync3dHover(frameId, cur.chain.chainId, lpos, cur.chain.len);
        tr.onmouseleave = () => sync3dHover(frameId, cur.chain.chainId, 0, cur.chain.len);
        tr.onclick = () => { selectedPos = pos; sync3dFocus(frameId, cur.chain.chainId, lpos, cur.chain.len); loadPtmSite(cur.ph.acc, pos); };
      });
      cardEl.style.display = '';
      if (root.LiviaSubnav && root.LiviaSubnav.refresh) root.LiviaSubnav.refresh();
    };

    renderPtm();
    updateBranchBSeqOverlay();
  }

  // Single-protein card for monomer.html and clip.html (with onSites callback for cLIP freq/fp tracks)
  async function mountMonomer(opts) {
    injectCss();
    const ctrl = { selectSite() {} };
    const {
      cardEl, contentEl, acc, accs = [], sym, taxId, len = 0, offset = 0,
      frameId = 'viewer3d-frame', chainId = 'A', onSites, isStale,
    } = opts || {};
    if (!cardEl || !contentEl) return ctrl;
    const stale = () => (typeof isStale === 'function' ? !!isStale() : false);
    setSeqPsData(null);
    const sp = spForTaxon(taxId);
    const accList = candidateAccs({ acc, accs });
    if (!sp || !accList.length) {
      cardEl.style.display = 'none';
      if (root.LiviaSubnav && root.LiviaSubnav.refresh) root.LiviaSubnav.refresh();
      return ctrl;
    }

    const [subData, kinSum] = await Promise.all([
      fetchPhosphoSites(accList),
      fetchKinaseSummary(accList),
    ]);
    if (stale()) return ctrl;
    if (!subData && !kinSum) {
      cardEl.style.display = 'none';
      if (root.LiviaSubnav && root.LiviaSubnav.refresh) root.LiviaSubnav.refresh();
      return ctrl;
    }

    if (subData && subData.sites.length) {
      const seqMap = new Map();
      for (const s of subData.sites) addSeqPsEntry(seqMap, chainId || 'A', offset, s, sp, '');
      setSeqPsData(seqMap);
      if (typeof onSites === 'function') {
        onSites(subData.sites.map((s) => {
          const t = tierOf(sp, s.etd);
          return {
            pos: s.pos,
            localPos: s.pos - (offset || 0),
            res: s.res,
            etd: s.etd,
            tier: t,
            label: TIER_LBL[t] || t,
            col: TIER_COL[t] || '#526277',
          };
        }));
      }
    }

    if (!subData || !subData.sites.length) {
      // Kinase with no substrate sites listed -> compact summary card
      contentEl.innerHTML = `<div class="lafk-head" style="margin:0">
          <div class="lafk-sub"><b>${esc(sym || accList[0])}</b> <span class="lafk-tag">${esc(kinSum.kinase_group || 'Ser/Thr')} / ${esc(kinSum.kinase_family || 'Kinase')}</span> · Predicted Ser/Thr kinase (${esc(sp.label)}) in AlphaFold Kinome.</div>
          <a class="lafk-btn" style="text-decoration:none" href="https://alphafold.ebi.ac.uk/entry/${esc(kinSum.acc || accList[0])}" target="_blank" rel="noopener">AlphaFold DB ↗</a>
        </div>`;
      cardEl.classList.remove('hidden');
      cardEl.style.display = '';
      if (root.LiviaSubnav && root.LiviaSubnav.refresh) root.LiviaSubnav.refresh();
      return ctrl;
    }

    let filterMode = 'all'; // 'all' | 'high' | 'med'
    let selectedPos = subData.sites.slice().sort((a, b) => (b.etd - a.etd))[0].pos;
    let inspectedSite = null;
    let loadingSite = false;

    const loadSiteDetail = async (pos) => {
      if (!pos) return;
      loadingSite = true;
      render();
      const d = await fetchSiteKinases(subData.acc, pos);
      if (stale()) return;
      loadingSite = false;
      inspectedSite = d;
      render();
    };

    const render = () => {
      if (stale()) return;
      const cuts = sp.cuts;
      const enriched = subData.sites.map((s) => ({
        ...s,
        ovl: { localPos: s.pos - (offset || 0) },
        tier: tierOf(sp, s.etd),
      }));
      const hiList = enriched.filter((s) => s.etd >= cuts[2]);
      const medList = enriched.filter((s) => s.etd >= cuts[1]);
      const shown = filterMode === 'high' ? hiList : filterMode === 'med' ? medList : enriched;
      const L = len || Math.max(1, ...enriched.map((s) => s.ovl.localPos));
      const nOutside = enriched.filter((s) => s.ovl.localPos < 1 || s.ovl.localPos > L).length;
      const kinBadge = kinSum ? `<span class="lafk-tag">${esc([kinSum.kinase_group, kinSum.kinase_family].filter(Boolean).join(' / ') || 'Ser/Thr')} kinase</span>` : '';

      let panelHtml = '';
      if (loadingSite) {
        panelHtml = `<div class="lafk-panel" style="color:#64748B">Loading candidate Ser/Thr kinases for ${esc(sym || subData.acc)} residue ${selectedPos}…</div>`;
      } else if (inspectedSite && Array.isArray(inspectedSite.kinases)) {
        panelHtml = renderKinaseDetailPanel({ sp, subLabel: sym || subData.acc, subAcc: subData.acc, selData: inspectedSite, limit: 10, stale, onAtlasUpdate: render });
      }

      contentEl.innerHTML = `<div class="lafk-head">
          <div class="lafk-sub"><b>${esc(sym || subData.acc)}</b> ${kinBadge} · UniProt ${esc(subData.acc)} · ${fmtInt(subData.count)} Ser/Thr phosphosite${plS(subData.count)}</div>
          <div class="lafk-ctl">
            <div class="lafk-seg" role="group">
              <button type="button" data-mf="all" class="${filterMode === 'all' ? 'on' : ''}">All (${enriched.length})</button>
              <button type="button" data-mf="high" class="${filterMode === 'high' ? 'on' : ''}">High+ (${hiList.length})</button>
              <button type="button" data-mf="med" class="${filterMode === 'med' ? 'on' : ''}">Medium+ (${medList.length})</button>
            </div>
          </div>
        </div>
        ${nOutside ? `<div class="lafk-note">${nOutside} phosphosite${plS(nOutside)} fall outside the folded construct fragment (${(offset || 0) + 1}–${(offset || 0) + L}).</div>` : ''}
        <div class="lafk-svg-wrap" id="lafk-svg"></div>
        ${panelHtml}
        <div class="lafk-lic">Predictions from <a href="https://alphafold.ebi.ac.uk/entry/${esc(subData.acc)}" target="_blank" rel="noopener">AlphaFold Kinome (EMBL-EBI / Google DeepMind) ↗</a> · Basu et al. (2026) · <b>CC BY-NC 4.0 (non-commercial use only)</b>.</div>`;

      renderLollipopSvg(contentEl.querySelector('#lafk-svg'), {
        len: L,
        items: shown,
        selectedPos,
        mode: 'mono',
        sp,
        onHover: (lpos) => sync3dHover(frameId, chainId, lpos, L),
        onClick: (pos, lpos) => {
          selectedPos = pos;
          sync3dFocus(frameId, chainId, lpos, L);
          loadSiteDetail(pos);
        },
      });
      contentEl.querySelectorAll('[data-mf]').forEach((b) => { b.onclick = () => { filterMode = b.dataset.mf; render(); }; });
      cardEl.classList.remove('hidden');
      cardEl.style.display = '';
      if (root.LiviaSubnav && root.LiviaSubnav.refresh) root.LiviaSubnav.refresh();
    };

    ctrl.selectSite = (pos) => {
      if (!pos) return;
      selectedPos = pos;
      sync3dFocus(frameId, chainId, pos - (offset || 0), len);
      loadSiteDetail(pos);
    };

    if (selectedPos) loadSiteDetail(selectedPos);
    else render();
    return ctrl;
  }

  root.LiviaAFK = { mount, mountMonomer, AFK_TAXON, getSitesForChain, hasAnySites, drawLinearPsTrack, drawChordPsRing };
})(window);
