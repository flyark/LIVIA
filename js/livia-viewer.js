/**
 * livia-viewer.js — 3D structure viewer utilities for LIVIA tool pages
 *
 * Provides:
 *   parseBfactorsPerResidue()  — extract per-residue B-factors from PDB text (CA atoms)
 *   plddtColor()               — map pLDDT B-factor value to AlphaFold confidence color
 *   buildMolstarPage()         — build Mol* iframe HTML page with MVS coloring
 *
 * Dependencies: none (self-contained)
 */

// ── Fast sampled content hash so multi-MB CIF/PDB strings are not pinned as Map keys (P-L5) ──
function _v3dTextKey(text, fmt) {
    const len = text ? text.length : 0;
    let h1 = 2166136261 >>> 0, h2 = (2166136261 ^ 0x5bd1e995) >>> 0;
    const step = len > 2048 ? Math.floor(len / 512) : 1;
    for (let i = 0; i < len; i += step) {
        const c = text.charCodeAt(i);
        h1 = Math.imul(h1 ^ c, 16777619) >>> 0;
        h2 = Math.imul(h2 ^ (c + (i & 255)), 16777619) >>> 0;
    }
    const tailStart = Math.max(0, len - 64);
    for (let i = tailStart; i < len; i++) {
        const c = text.charCodeAt(i);
        h1 = Math.imul(h1 ^ c, 16777619) >>> 0;
    }
    return (fmt || '') + ':' + len + ':' + h1.toString(36) + ':' + h2.toString(36);
}

// ── Parse B-factors per residue (PDB or CIF, including HETATM for ions) ──
// Memoized by short content hash + format: avoids pinning multi-MB CIF strings in memory.
const _BF_CACHE = new Map(), _BF_CACHE_MAX = 16;
function parseBfactorsPerResidue(text, format) {
    if (!format) format = text.includes('_atom_site.') ? 'cif' : 'pdb';
    const key = _v3dTextKey(text, format);
    if (_BF_CACHE.has(key)) return _BF_CACHE.get(key);
    const m = _parseBfactorsPerResidue(text, format);
    if (_BF_CACHE.size >= _BF_CACHE_MAX) _BF_CACHE.delete(_BF_CACHE.keys().next().value);
    _BF_CACHE.set(key, m);
    return m;
}
const _V3D_NUCLEIC_COMP = new Set(['DA', 'DT', 'DG', 'DC', 'DU', 'A', 'U', 'G', 'C', 'ADE', 'THY', 'GUA', 'CYT', 'URA']);
const _V3D_MOD_AA = new Set(['SEP','TPO','PTR','MSE','SEC','HYP','CSO','CSD','CME','CSS','OCS','MLY','M3L','MLZ','ALY','KCX','PCA','CGU','NEP','HIC','SAC','MHO','CAS','DDZ','SNN','CXM','FME','CSX','CSP','TYS','SXE']);
function _parseBfactorsPerResidue(text, format) {
    const m = new Map();
    const hetSeq = new Map(); // per-chain 1-based token counter for non-polymer HETATM atoms (glycans/ligands/ions)
    if (format === 'pdb') {
        for (const line of text.split('\n')) {
            if (line.length < 66) continue;
            if (line.startsWith('ATOM')) {
                const atom = line.substring(12, 16).trim();
                const comp = line.substring(17, 20).trim().toUpperCase();
                const ch = line.substring(21, 22).trim() || 'A';
                const rn = parseInt(line.substring(22, 26).trim());
                const bf = parseFloat(line.substring(60, 66).trim());
                if (isNaN(rn) || isNaN(bf)) continue;
                const k = `${ch}:${rn}`;
                if (atom === 'CA' || atom === 'P') m.set(k, bf);
                else if (atom === "C4'" && _V3D_NUCLEIC_COMP.has(comp) && !m.has(k)) m.set(k, bf);
            } else if (line.startsWith('HETATM')) {
                const comp = line.substring(17, 20).trim().toUpperCase();
                const ch = line.substring(21, 22).trim() || 'A';
                const rn = parseInt(line.substring(22, 26).trim());
                const bf = parseFloat(line.substring(60, 66).trim());
                if (isNaN(bf)) continue;
                if (_V3D_MOD_AA.has(comp) && !isNaN(rn)) {
                    m.set(`${ch}:${rn}`, bf);
                } else {
                    const idx = (hetSeq.get(ch) || 0) + 1;
                    hetSeq.set(ch, idx);
                    m.set(`${ch}:${idx}`, bf);
                }
            }
        }
    } else {
        const lines = text.split('\n');
        let inA = false; const cols = []; let ix = null;
        for (const line of lines) {
            if (line.startsWith('_atom_site.')) { inA = true; cols.push(line.trim().split('.')[1]); ix = null; continue; }
            if (!inA || line.startsWith('#') || !line.trim()) continue;
            if (line.startsWith('loop_') || line.startsWith('_')) { inA = false; continue; }
            if (!ix) ix = {
                group: cols.indexOf('group_PDB'),
                atom: cols.indexOf('label_atom_id'),
                comp: cols.indexOf('label_comp_id'),
                ch: cols.indexOf('label_asym_id'),
                bf: cols.indexOf('B_iso_or_equiv'),
                rn: cols.indexOf('label_seq_id')
            };
            const trimmed = line.trimStart();
            if (!trimmed.startsWith('ATOM') && !trimmed.startsWith('HETATM')) continue;
            const het = trimmed.startsWith('HETATM');
            if (!het && !/(^|\s)['"]?(CA|P|C4')['"]?(\s|$)/.test(trimmed)) continue;
            const p = trimmed.split(/\s+/);
            // Do not enforce p.length === cols.length: Boltz CIFs wrap trailing pdbx_PDB_model_num
            const g = (i) => (i >= 0 && i < p.length) ? p[i] : '';
            const group = g(ix.group);
            if (group !== 'ATOM' && group !== 'HETATM') continue;
            const atom = g(ix.atom).replace(/^"(.*)"$|^'(.*)'$/, '$1$2');
            const comp = g(ix.comp).toUpperCase();
            const ch = g(ix.ch);
            const bf = parseFloat(g(ix.bf));
            if (isNaN(bf)) continue;
            if (group === 'ATOM') {
                const rn = parseInt(g(ix.rn));
                if (isNaN(rn)) continue;
                const k = `${ch}:${rn}`;
                if (atom === 'CA' || atom === 'P') m.set(k, bf);
                else if (atom === "C4'" && _V3D_NUCLEIC_COMP.has(comp) && !m.has(k)) m.set(k, bf);
            } else if (group === 'HETATM') {
                const rn = parseInt(g(ix.rn));
                if (!isNaN(rn)) {
                    m.set(`${ch}:${rn}`, bf);
                } else {
                    const idx = (hetSeq.get(ch) || 0) + 1;
                    hetSeq.set(ch, idx);
                    m.set(`${ch}:${idx}`, bf);
                }
            }
        }
    }
    // Auto-scale 0–1 pLDDT to 0–100 (e.g. ESMFold2 native PDB stores pLDDT on 0–1).
    // AlphaFold/ColabFold use 0–100; ESMFold uses 0–1. Threshold mx ≤ 1.0 catches the
    // 0–1 case without false-positives on legit low-confidence 0–100 structures.
    let mx = 0;
    for (const v of m.values()) if (v > mx) mx = v;
    if (mx > 0 && mx <= 1.0) {
        for (const [k, v] of m) m.set(k, v * 100);
    }
    return m;
}

// ── Map pLDDT B-factor to AlphaFold confidence color ──
function plddtColor(b) {
    if (b > 90) return '#0053D6';
    if (b > 70) return '#65CBF3';
    if (b > 50) return '#FFDB13';
    return '#FF7D45';
}

// Jmol/CPK element colors for atomic (ball-and-stick) representations of PTM/modified residues.
const ELEMENT_CPK = [['C', '#909090'], ['N', '#3050F8'], ['O', '#FF0D0D'], ['P', '#FF8000'], ['S', '#FFFF30'], ['H', '#FFFFFF']];
const V3D_HL_COLOR = '#E91E63';

// ── Extract 1-letter sequences and residue numbers per chain from PDB or mmCIF (memoized) ──
const _V3D_AA3_TO_1 = {
    ALA:'A', ARG:'R', ASN:'N', ASP:'D', CYS:'C', GLN:'Q', GLU:'E', GLY:'G', HIS:'H', ILE:'I',
    LEU:'L', LYS:'K', MET:'M', PHE:'F', PRO:'P', SER:'S', THR:'T', TRP:'W', TYR:'Y', VAL:'V',
    MSE:'M', SEP:'S', TPO:'T', PTR:'Y', CSO:'C', CSD:'C', CME:'C', PCA:'E', HYP:'P', MLY:'K',
    M3L:'K', ALY:'K', SEC:'U', PYL:'O', ASX:'B', GLX:'Z',
    DA:'A', DT:'T', DG:'G', DC:'C', A:'A', U:'U', G:'G', C:'C'
};
const _V3D_SEQ_CACHE = new Map(), _V3D_SEQ_CACHE_MAX = 16;
function clearViewerCaches() {
    _BF_CACHE.clear();
    _V3D_SEQ_CACHE.clear();
    for (const [fid, st] of _v3dState.entries()) {
        if (st && st.surfaceChains) {
            st.surfaceChains.clear();
            st.surfaceOpacity = 1;
            st.surfaceKeepCartoon = false;
            st.surfaceType = 'gaussian';
            st.surfaceBarOpen = true;
            st.surfaceColorMode = 'match';
            st.surfaceCustomColor = '#E8ECF2';
            st.renderStyle = 'illustrative';
            st.cameraOrtho = false;
            if (typeof _syncViewer3dSurfaceUi === 'function') _syncViewer3dSurfaceUi(fid);
            if (typeof _syncViewer3dStyleUi === 'function') _syncViewer3dStyleUi(fid);
        }
    }
}
function parseChainSequences(text, fmt) {
    if (!text || text === _MOLSTAR_WARMUP_CIF) return { chains: [], byChain: new Map() };
    const f = fmt === 'mmcif' || fmt === 'cif' || (!fmt && text.includes('_atom_site.')) ? 'cif' : 'pdb';
    const key = _v3dTextKey(text, f);
    if (_V3D_SEQ_CACHE.has(key)) return _V3D_SEQ_CACHE.get(key);
    const res = _parseChainSequences(text, f);
    if (_V3D_SEQ_CACHE.size >= _V3D_SEQ_CACHE_MAX) _V3D_SEQ_CACHE.delete(_V3D_SEQ_CACHE.keys().next().value);
    _V3D_SEQ_CACHE.set(key, res);
    return res;
}
function _parseChainSequences(text, format) {
    const raw = new Map();
    const add = (ch, rn, comp) => {
        const aa = _V3D_AA3_TO_1[comp];
        if (!aa || !Number.isFinite(rn)) return;
        let m = raw.get(ch);
        if (!m) { m = new Map(); raw.set(ch, m); }
        if (!m.has(rn)) m.set(rn, aa);
    };
    if (format === 'pdb') {
        for (const line of text.split('\n')) {
            if (line.length < 26) continue;
            if (!line.startsWith('ATOM') && !line.startsWith('HETATM')) continue;
            const atom = line.substring(12, 16).trim();
            if (atom !== 'CA' && atom !== "C4'" && atom !== 'P') continue;
            const comp = line.substring(17, 20).trim().toUpperCase();
            if (!_V3D_AA3_TO_1[comp]) continue;
            const ch = line.substring(21, 22).trim() || 'A';
            const rn = parseInt(line.substring(22, 26).trim(), 10);
            add(ch, rn, comp);
        }
    } else {
        const lines = text.split('\n');
        let inA = false; const cols = []; let ix = null;
        for (const line of lines) {
            if (line.startsWith('_atom_site.')) { inA = true; cols.push(line.trim().split('.')[1]); ix = null; continue; }
            if (!inA || line.startsWith('#') || !line.trim()) continue;
            if (line.startsWith('loop_') || line.startsWith('_')) { inA = false; continue; }
            if (!ix) ix = {
                atom: cols.indexOf('label_atom_id'),
                comp: cols.indexOf('label_comp_id'),
                ch: cols.indexOf('label_asym_id'),
                rn: cols.indexOf('label_seq_id')
            };
            if (!/(^|\s)['"]?(CA|C4'|P)['"]?(\s|$)/.test(line)) continue;
            const p = line.trim().split(/\s+/);
            if (!p.length || (p[0] !== 'ATOM' && p[0] !== 'HETATM')) continue;
            const atom = (ix.atom >= 0 && ix.atom < p.length) ? p[ix.atom].replace(/^"(.*)"$|^'(.*)'$/, '$1$2') : '';
            if (atom !== 'CA' && atom !== "C4'" && atom !== 'P') continue;
            const comp = ((ix.comp >= 0 && ix.comp < p.length) ? p[ix.comp] : '').toUpperCase();
            if (!_V3D_AA3_TO_1[comp]) continue;
            const ch = (ix.ch >= 0 && ix.ch < p.length) ? p[ix.ch] : 'A';
            const rn = parseInt((ix.rn >= 0 && ix.rn < p.length) ? p[ix.rn] : '', 10);
            add(ch, rn, comp);
        }
    }
    const chains = [...raw.keys()];
    const byChain = new Map();
    for (const ch of chains) {
        const entries = [...raw.get(ch).entries()].sort((a, b) => a[0] - b[0]);
        const resNums = entries.map(e => e[0]);
        const seq = entries.map(e => e[1]).join('');
        byChain.set(ch, { seq, resNums, resSet: new Set(resNums) });
    }
    return { chains, byChain };
}

// ── Search loaded structure by amino acid motif (X/. wildcard) or residue/range spec ──
function searchStructure3d(seqData, rawQuery) {
    const q = String(rawQuery || '').trim();
    if (!q || !seqData || !seqData.chains.length) return { kind: 'empty', query: q, hits: [] };
    // 1. Try residue / range syntax: e.g. "345", "120-135", "A:345", "A:120-135, B:45"
    const parts = q.split(/[,;]+/).map(s => s.trim()).filter(Boolean);
    const resRe = /^(?:([A-Za-z0-9]{1,4})\s*[:\-]\s*)?(\d+)(?:\s*[-–—..]+\s*(\d+))?$/;
    if (parts.length && parts.every(p => resRe.test(p))) {
        const hits = [];
        for (const p of parts) {
            const m = resRe.exec(p);
            const chReq = m[1] ? m[1].toUpperCase() : '';
            let a = parseInt(m[2], 10), b = m[3] ? parseInt(m[3], 10) : a;
            if (a > b) { const t = a; a = b; b = t; }
            const targetChains = chReq
                ? seqData.chains.filter(c => c.toUpperCase() === chReq)
                : seqData.chains;
            for (const ch of targetChains) {
                const info = seqData.byChain.get(ch);
                if (!info) continue;
                const present = info.resNums.filter(r => r >= a && r <= b);
                if (!present.length) continue;
                const s = present[0], e = present[present.length - 1];
                const i0 = info.resNums.indexOf(s), i1 = info.resNums.indexOf(e);
                const sub = i0 >= 0 && i1 >= i0 ? info.seq.slice(i0, i1 + 1) : '';
                hits.push({ chain: ch, start: s, end: e, seq: sub, label: s === e ? `${ch}:${s}` : `${ch}:${s}\u2013${e}` });
            }
        }
        return { kind: 'residue', query: q, hits };
    }
    // 2. Sequence / motif search (strip FASTA headers, spaces, digits, dashes; X or . = wildcard)
    let clean = q.replace(/^>[^\n]*\n?/gm, '').replace(/[\s0-9-]+/g, '').toUpperCase();
    if (!clean) return { kind: 'sequence', query: q, clean: '', hits: [] };
    if (!/^[A-Z.*]+$/.test(clean)) return { kind: 'invalid', query: q, hits: [] };
    const pat = clean.replace(/[.*+?^${}()|[\]\\]/g, (c) => (c === '.' ? '.' : '\\' + c)).replace(/X/g, '.');
    const re = new RegExp(pat, 'g');
    const hits = [];
    for (const ch of seqData.chains) {
        const info = seqData.byChain.get(ch);
        if (!info || !info.seq) continue;
        let idx = 0;
        while (idx <= info.seq.length - clean.length && hits.length < 50) {
            re.lastIndex = idx;
            const m = re.exec(info.seq);
            if (!m) break;
            const i0 = m.index, i1 = m.index + m[0].length - 1;
            const s = info.resNums[i0], e = info.resNums[i1];
            hits.push({
                chain: ch, start: s, end: e, seq: m[0],
                label: s === e ? `${ch}:${s}` : `${ch}:${s}\u2013${e}`
            });
            idx = m.index + 1;
        }
    }
    return { kind: 'sequence', query: q, clean, hits };
}

// ── Merge vivid highlight spans into base colorComponents without cartoon z-fighting ──
function _subtractRanges(ranges, cuts) {
    let cur = (ranges || []).map(r => ({ start: +r.start, end: +r.end }));
    for (const c of cuts) {
        const next = [];
        for (const r of cur) {
            if (r.end < c.start || r.start > c.end) { next.push(r); continue; }
            if (r.start < c.start) next.push({ start: r.start, end: c.start - 1 });
            if (r.end > c.end) next.push({ start: c.end + 1, end: r.end });
        }
        cur = next;
    }
    return cur;
}
function _mergeSpansByChain(spans) {
    const by = new Map();
    for (const sp of (spans || [])) {
        if (!sp || !sp.chain || !(sp.start > 0)) continue;
        const ch = String(sp.chain), s = +sp.start, e = +(sp.end || sp.start);
        if (!by.has(ch)) by.set(ch, []);
        by.get(ch).push({ start: Math.min(s, e), end: Math.max(s, e) });
    }
    const out = new Map();
    for (const [ch, list] of by) {
        list.sort((a, b) => a.start - b.start || a.end - b.end);
        const merged = [];
        for (const r of list) {
            const last = merged[merged.length - 1];
            if (last && r.start <= last.end + 1) last.end = Math.max(last.end, r.end);
            else merged.push({ start: r.start, end: r.end });
        }
        out.set(ch, merged);
    }
    return out;
}
const V3D_HL_PALETTE = ['#E91E63', '#2962FF', '#FFB300', '#00C853', '#8E24AA', '#00ACC1', '#FF5722', '#3949AB'];
function _hexRgbSimple(h) {
    const x = String(h || '').replace('#', '');
    if (x.length !== 6) return null;
    return [parseInt(x.slice(0, 2), 16), parseInt(x.slice(2, 4), 16), parseInt(x.slice(4, 6), 16)];
}
function _rgbDistSimple(a, b) {
    if (!a || !b) return 999;
    const dr = a[0] - b[0], dg = a[1] - b[1], db = a[2] - b[2];
    return Math.sqrt(2 * dr * dr + 4 * dg * dg + 3 * db * db);
}
function _intersectRanges(ranges, keeps) {
    const out = [];
    for (const r of (ranges || [])) {
        const rs = +r.start, re = +r.end;
        for (const k of (keeps || [])) {
            const s = Math.max(rs, +k.start), e = Math.min(re, +k.end);
            if (s <= e) out.push({ start: s, end: e });
        }
    }
    return out;
}
function _assignChainHighlightColors(baseComponents, byCh) {
    const map = {};
    if (!byCh || !byCh.size) return map;
    const baseColByCh = new Map();
    for (const comp of (baseComponents || [])) {
        if (comp.isIon || comp.stick || comp.isHighlightStick || !comp.chain || !comp.color) continue;
        const ch = String(comp.chain);
        const c = String(comp.color).toLowerCase();
        if (c === '#ffffff' || c === '#d5d5d5' || c === '#e0e0e0' || c === '#cccccc') continue;
        if (!baseColByCh.has(ch)) baseColByCh.set(ch, c);
    }
    const used = new Set();
    const chains = [...byCh.keys()];
    for (let i = 0; i < chains.length; i++) {
        const ch = chains[i];
        const bRgb = _hexRgbSimple(baseColByCh.get(ch));
        let chosen = null;
        for (const cand of V3D_HL_PALETTE) {
            if (used.has(cand)) continue;
            const cRgb = _hexRgbSimple(cand);
            if (!bRgb || _rgbDistSimple(cRgb, bRgb) >= 165) { chosen = cand; break; }
        }
        if (!chosen) chosen = V3D_HL_PALETTE.find(c => !used.has(c)) || V3D_HL_PALETTE[i % V3D_HL_PALETTE.length];
        used.add(chosen);
        map[ch] = chosen;
    }
    return map;
}
function _mergeHighlightComponents(baseComponents, spans, opts) {
    if (!spans || !spans.length) return baseComponents || [];
    const byCh = _mergeSpansByChain(spans);
    if (!byCh.size) return baseComponents || [];
    const showAtoms = !!(opts && opts.showAtoms);
    const isolate = !!(opts && opts.isolate);
    const colMap = _assignChainHighlightColors(baseComponents, byCh);
    let totalRes = 0;
    for (const ranges of byCh.values()) for (const r of ranges) totalRes += (r.end - r.start + 1);
    if (isolate) {
        const out = [];
        const coveredByCh = new Map();
        for (const comp of (baseComponents || [])) {
            if (comp.isHighlightStick) continue;
            if (comp.isIon) {
                if (byCh.has(String(comp.chain))) out.push(comp);
                continue;
            }
            if (comp.stick) {
                const keptAtoms = (comp.atoms || []).filter(a => {
                    const ks = byCh.get(String(a.chain));
                    return ks && ks.some(k => a.seq >= k.start && a.seq <= k.end);
                });
                if (keptAtoms.length) out.push(Object.assign({}, comp, { atoms: keptAtoms }));
                continue;
            }
            const ch = String(comp.chain);
            const keeps = byCh.get(ch);
            if (!keeps || !comp.ranges) continue;
            const inter = _intersectRanges(comp.ranges, keeps);
            if (inter.length) {
                out.push(Object.assign({}, comp, { ranges: inter }));
                if (!coveredByCh.has(ch)) coveredByCh.set(ch, []);
                coveredByCh.get(ch).push(...inter);
            }
        }
        // Fallback for any isolated residue absent from baseComponents (e.g. non-LIR when Complete structure was OFF)
        for (const [ch, ranges] of byCh) {
            const cov = coveredByCh.get(ch) || [];
            const missing = cov.length ? _subtractRanges(ranges, cov) : ranges;
            const col = colMap[ch] || V3D_HL_COLOR;
            if (missing.length) out.push({ chain: ch, ranges: missing, color: col });
            if (showAtoms && totalRes <= 120) {
                // In isolate mode, color sticks by chain's primary base color if available else highlight color
                const baseMatch = out.find(c => !c.isIon && !c.stick && !c.isHighlightStick && String(c.chain) === ch && c.color);
                out.push({ chain: ch, ranges, color: (baseMatch && baseMatch.color) || col, isHighlightStick: true });
            }
        }
        return out;
    }
    const out = [];
    for (const comp of (baseComponents || [])) {
        if (comp.isIon || comp.stick || comp.isHighlightStick) { out.push(comp); continue; }
        const cuts = byCh.get(String(comp.chain));
        if (!cuts || !comp.ranges) { out.push(comp); continue; }
        const rem = _subtractRanges(comp.ranges, cuts);
        if (rem.length) out.push(Object.assign({}, comp, { ranges: rem }));
    }
    for (const [ch, ranges] of byCh) {
        const col = colMap[ch] || V3D_HL_COLOR;
        out.push({ chain: ch, ranges, color: col });
        if (showAtoms && totalRes <= 120) out.push({ chain: ch, ranges, color: col, isHighlightStick: true });
    }
    return out;
}
function _spansOutsideBase(baseComponents, spans) {
    if (!baseComponents || !baseComponents.length || !spans || !spans.length) return false;
    const drawn = new Map();
    for (const c of baseComponents) {
        if (c.isIon || c.stick || c.isHighlightStick) continue;
        const ch = String(c.chain);
        if (!drawn.has(ch)) drawn.set(ch, []);
        if (c.ranges) drawn.get(ch).push(...c.ranges);
    }
    if (!drawn.size) return false;
    for (const sp of spans) {
        const rs = drawn.get(String(sp.chain));
        if (!rs || !rs.length) return true;
        const rem = _subtractRanges([{ start: +sp.start, end: +(sp.end || sp.start) }], rs);
        if (rem.length) return true;
    }
    return false;
}

const _v3dState = new Map();
function _getV3dState(frameId) {
    const id = frameId || 'viewer3d-frame';
    let st = _v3dState.get(id);
    if (!st) {
        st = {
            structData: '', fmt: 'mmcif', baseComponents: [], highlightSpans: [], pendingFocus: null,
            query: '', hits: [], activeHitIdx: -1, autoCompleteNote: '',
            showHighlightAtoms: false, isolateHighlight: false,
            surfaceChains: new Set(), surfaceOpacity: 1, surfaceKeepCartoon: false,
            surfaceType: 'gaussian', surfaceBarOpen: true,
            surfaceColorMode: 'match', surfaceCustomColor: '#E8ECF2',
            renderStyle: 'illustrative', cameraOrtho: false,
        };
        _v3dState.set(id, st);
    }
    return st;
}
function _getSurfacePayload(st) {
    const chains = st && st.surfaceChains ? [...st.surfaceChains].sort() : [];
    const opacity = (st && typeof st.surfaceOpacity === 'number' && Number.isFinite(st.surfaceOpacity))
        ? Math.max(0.2, Math.min(1, st.surfaceOpacity))
        : 1;
    const type = (st && st.surfaceType === 'molecular') ? 'molecular' : 'gaussian';
    const colorMode = (st && ['match', 'chain', 'white', 'gray', 'custom'].includes(st.surfaceColorMode)) ? st.surfaceColorMode : 'match';
    const customColor = (st && /^#[0-9a-fA-F]{6}$/.test(st.surfaceCustomColor || '')) ? st.surfaceCustomColor : '#E8ECF2';
    const chainColors = {};
    for (const info of _surfacePolymerChains(st)) chainColors[info.chain] = info.color;
    return { chains, opacity, keepCartoon: !!(st && st.surfaceKeepCartoon), type, colorMode, customColor, chainColors };
}
function _getRenderPayload(st) {
    const style = (st && ['illustrative', 'soft3d', 'crisp3d'].includes(st.renderStyle)) ? st.renderStyle : 'illustrative';
    return { style, ortho: !!(st && st.cameraOrtho) };
}
function getMolstarSurfaceState(frameId) {
    const st = _getV3dState(frameId || 'viewer3d-frame');
    return Object.assign(_getSurfacePayload(st), { barOpen: !!st.surfaceBarOpen });
}
function getMolstarRenderState(frameId) {
    return _getRenderPayload(_getV3dState(frameId || 'viewer3d-frame'));
}

function _mergeIntRanges(ranges) {
    const clean = [];
    for (const r of (ranges || [])) {
        if (!r) continue;
        const a = +r.start, b = +(r.end == null ? r.start : r.end);
        if (!Number.isFinite(a) || !Number.isFinite(b)) continue;
        clean.push({ start: Math.min(a, b), end: Math.max(a, b) });
    }
    if (clean.length <= 1) return clean;
    clean.sort((x, y) => x.start - y.start || x.end - y.end);
    const out = [clean[0]];
    for (let i = 1; i < clean.length; i++) {
        const last = out[out.length - 1], cur = clean[i];
        if (cur.start <= last.end + 1) {
            if (cur.end > last.end) last.end = cur.end;
        } else {
            out.push(cur);
        }
    }
    return out;
}
function _v3dHexToInt(hex, fallback) {
    if (typeof hex === 'string') {
        const s = hex.trim();
        if (/^#[0-9a-fA-F]{6}$/.test(s)) return parseInt(s.slice(1), 16);
        if (/^#[0-9a-fA-F]{3}$/.test(s)) return parseInt(s[1] + s[1] + s[2] + s[2] + s[3] + s[3], 16);
    }
    return fallback;
}
function _buildFastColorPayload(colorComponents) {
    const chains = {};
    const mergedChains = {};
    const specials = [];
    for (const comp of (colorComponents || [])) {
        if (!comp) continue;
        if (comp.isIon || comp.stick || comp.isHighlightStick) {
            specials.push(comp);
            continue;
        }
        if (!comp.chain || !comp.ranges || !comp.ranges.length) continue;
        if (!mergedChains[comp.chain]) mergedChains[comp.chain] = [];
        mergedChains[comp.chain].push(comp);
    }
    for (const ch of Object.keys(mergedChains)) {
        const list = mergedChains[ch];
        const allRanges = [];
        const byCol = new Map();
        for (const item of list) {
            const colInt = _v3dHexToInt(item.color, 0xCCCCCC);
            for (const r of item.ranges) {
                const a = +r.start, b = +(r.end == null ? r.start : r.end);
                if (!Number.isFinite(a) || !Number.isFinite(b)) continue;
                const lo = Math.min(a, b), hi = Math.max(a, b);
                allRanges.push({ start: lo, end: hi });
                if (!byCol.has(colInt)) byCol.set(colInt, []);
                byCol.get(colInt).push({ start: lo, end: hi });
            }
        }
        const merged = _mergeIntRanges(allRanges);
        const rangesSig = merged.map(r => r.start + '-' + r.end).join(',');
        if (byCol.size === 1) {
            const onlyCol = byCol.keys().next().value;
            chains[ch] = { rangesSig, uniform: onlyCol, sig: 'u:' + onlyCol };
            continue;
        }
        let baseCol = 0xCCCCCC, baseSpan = -1;
        const colEntries = [];
        for (const [colInt, rList] of byCol.entries()) {
            const mr = _mergeIntRanges(rList);
            const sp = mr.reduce((s, r) => s + (r.end - r.start + 1), 0);
            if (sp > baseSpan) { baseSpan = sp; baseCol = colInt; }
            colEntries.push([colInt, mr]);
        }
        const rules = [];
        for (const [colInt, mr] of colEntries) {
            if (colInt === baseCol) continue;
            for (const r of mr) rules.push([r.start, r.end, colInt]);
        }
        rules.sort((x, y) => x[0] - y[0] || x[1] - y[1] || x[2] - y[2]);
        let h = 2166136261 >>> 0;
        h = Math.imul(h ^ baseCol, 16777619) >>> 0;
        for (let i = 0; i < rules.length; i++) {
            h = Math.imul(h ^ rules[i][0], 16777619) >>> 0;
            h = Math.imul(h ^ rules[i][1], 16777619) >>> 0;
            h = Math.imul(h ^ rules[i][2], 16777619) >>> 0;
        }
        chains[ch] = { rangesSig, base: baseCol, rules, sig: 'm:' + baseCol + ':' + rules.length + ':' + h.toString(36) };
    }
    let specialSig = '';
    if (specials.length) {
        try { specialSig = JSON.stringify(specials); } catch (_e) { specialSig = String(specials.length); }
    }
    return { chains, specialSig };
}

// ── Build the MVS structureChildren (per-component representations + colors) ──
function _buildMvsStructureChildren(colorComponents, opts) {
    const structureChildren = [];
    // Always unify every standard polymer chain into ONE MVS component + ONE cartoon representation
    // (with selector-scoped color children). That keeps cartoon splines seamless, cuts recolor time,
    // and lets the iframe toggle/cache per-chain surfaces in-place without rebuilding the MVS tree.
    const mergedChains = {};
    for (const comp of colorComponents) {
        if (comp.isIon) {
            // Non-polymer chain (ion / ligand / glycan) → one ball-and-stick component scoped to
            // THIS chain's label_asym_id, colored by its own chord/legend color.
            // When covalently attached to polymer residue(s) via mmCIF _struct_conn (e.g. N-/O-glycan
            // on ASN/SER/THR or covalent ligand on CYS), include those residue sidechain+CA atoms inside
            // the SAME Mol* ball_and_stick component so Mol* draws the inter-chain covalent bond stick
            // seamlessly between the polymer sidechain (polymer color) and the glycan/ligand (its color).
            const atts = Array.isArray(comp.covalentAttachments) ? comp.covalentAttachments : [];
            if (atts.length > 0) {
                const sels = [{ label_asym_id: comp.chain }];
                const colorChildren = [{ kind: 'color', params: { color: comp.color } }];
                for (const att of atts) {
                    const attSels = (att.atoms && att.atoms.length)
                        ? att.atoms.map(atom => ({ label_asym_id: att.chain, label_seq_id: att.seq, label_atom_id: atom }))
                        : [{ label_asym_id: att.chain, label_seq_id: att.seq }];
                    sels.push(...attSels);
                    if (att.color) {
                        colorChildren.push({
                            kind: 'color',
                            params: { selector: attSels.length === 1 ? attSels[0] : attSels, color: att.color }
                        });
                    }
                }
                structureChildren.push({
                    kind: 'component',
                    params: { selector: sels },
                    children: [
                        { kind: 'representation', params: { type: 'ball_and_stick' }, children: colorChildren }
                    ]
                });
            } else {
                structureChildren.push({
                    kind: 'component',
                    params: { selector: { label_asym_id: comp.chain } },
                    children: [
                        { kind: 'representation', params: { type: 'ball_and_stick' },
                          children: [{ kind: 'color', params: { color: comp.color } }] }
                    ]
                });
            }
            continue;
        }
        if (comp.isHighlightStick) {
            const selector = comp.ranges.map(r => ({
                label_asym_id: comp.chain,
                beg_label_seq_id: r.start,
                end_label_seq_id: r.end,
            }));
            structureChildren.push({
                kind: 'component',
                params: { selector: selector.length === 1 ? selector[0] : selector },
                children: [{
                    kind: 'representation',
                    params: { type: 'ball_and_stick' },
                    children: [{ kind: 'color', params: { color: comp.color } }]
                }]
            });
            continue;
        }
        if (comp.stick) {
            // PTM / modified residues: show the modified sidechain as ball-and-stick over the cartoon
            // (backbone stays cartoon) so the functional group stays bonded to the chain. baseColor =
            // the subunit color for the amino acid part; highlights = per-atom overrides for the
            // functional group (phosphate: P orange, O red). Falls back to CPK if neither is given.
            const oneSel = (a) => ({ label_asym_id: a.chain, label_seq_id: a.seq, label_atom_id: a.atom });
            const sel = comp.atoms.map(oneSel);
            let children;
            if (comp.baseColor || comp.highlights) {
                children = [];
                if (comp.baseColor) children.push({ kind: 'color', params: { color: comp.baseColor } });
                for (const h of (comp.highlights || [])) {
                    const hs = h.atoms.map(oneSel);
                    children.push({ kind: 'color', params: { selector: hs.length === 1 ? hs[0] : hs, color: h.color } });
                }
            } else {
                children = ELEMENT_CPK.map(([el, col]) => ({ kind: 'color', params: { selector: { type_symbol: el }, color: col } }));
            }
            const rep = { kind: 'representation', params: { type: 'ball_and_stick' }, children };
            structureChildren.push({ kind: 'component', params: { selector: sel.length === 1 ? sel[0] : sel }, children: [rep] });
            continue;
        }
        if (!mergedChains[comp.chain]) mergedChains[comp.chain] = [];
        mergedChains[comp.chain].push(comp);
        continue;
    }
    const deferMulti = !!(opts && opts.deferMultiColor);
    for (const ch of Object.keys(mergedChains)) {
        const list = mergedChains[ch];
        // Largest coverage color first as the representation base color, remaining colors as selector overrides
        let baseIdx = 0, baseSpan = -1;
        const rawAll = [];
        let extraRangeCount = 0;
        for (let i = 0; i < list.length; i++) {
            const sp = list[i].ranges.reduce((s, r) => s + (r.end - r.start + 1), 0);
            if (sp > baseSpan) { baseSpan = sp; baseIdx = i; }
            for (const r of list[i].ranges) rawAll.push(r);
        }
        for (let i = 0; i < list.length; i++) {
            if (i !== baseIdx) extraRangeCount += list[i].ranges.length;
        }
        const mergedAll = _mergeIntRanges(rawAll);
        const allSels = mergedAll.map(r => ({
            label_asym_id: ch,
            beg_label_seq_id: r.start,
            end_label_seq_id: r.end,
        }));
        const colorChildren = [{ kind: 'color', params: { color: list[baseIdx].color } }];
        if (!(deferMulti && extraRangeCount > 16)) {
            for (let i = 0; i < list.length; i++) {
                if (i === baseIdx) continue;
                const sels = _mergeIntRanges(list[i].ranges).map(r => ({
                    label_asym_id: ch,
                    beg_label_seq_id: r.start,
                    end_label_seq_id: r.end,
                }));
                if (sels.length) {
                    colorChildren.push({
                        kind: 'color',
                        params: { selector: sels.length === 1 ? sels[0] : sels, color: list[i].color }
                    });
                }
            }
        }
        structureChildren.push({
            kind: 'component',
            params: { selector: allSels.length === 1 ? allSels[0] : allSels },
            children: [{
                kind: 'representation',
                params: { type: 'cartoon' },
                children: colorChildren,
            }]
        });
    }
    return structureChildren;
}

// ── Build full MVS JSON (with placeholder __STRUCT_BLOB_URL__ for the structure URL) ──
function buildMvsJson(colorComponents, fmt, opts) {
    return {
        kind: 'single',
        root: {
            kind: 'root',
            children: [
                { kind: 'canvas', params: { background_color: 'white' } },
                {
                    kind: 'download',
                    params: { url: '__STRUCT_BLOB_URL__' },
                    children: [{
                        kind: 'parse',
                        params: { format: fmt },
                        children: [{
                            kind: 'structure',
                            params: { type: 'model' },
                            children: _buildMvsStructureChildren(colorComponents, opts)
                        }]
                    }]
                }
            ]
        },
        metadata: { version: '1.6' }
    };
}

function _v3dEsc(s) {
    return String(s == null ? '' : s).replace(/[&<>"']/g, (c) => (
        { '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]
    ));
}
function _safeJsonForScript(v) {
    return JSON.stringify(v)
        .replace(/</g, '\\u003c')
        .replace(/>/g, '\\u003e')
        .replace(/&/g, '\\u0026')
        .replace(/\u2028/g, '\\u2028')
        .replace(/\u2029/g, '\\u2029');
}
function _frameTargetOrigin(frame) {
    try {
        const sb = frame && frame.getAttribute && frame.getAttribute('sandbox');
        // Opaque-origin sandboxed iframes (without allow-same-origin) require '*' as targetOrigin;
        // authentication is enforced inside the iframe via `ev.source === window.parent`.
        if (sb != null && !/\ballow-same-origin\b/.test(sb)) return '*';
        if (typeof location !== 'undefined' && /^https?:$/i.test(location.protocol)) return location.origin;
    } catch (_e) {}
    return '*';
}
function _postToFrame(frame, payload) {
    if (!frame || !frame.contentWindow) return false;
    try {
        frame.contentWindow.postMessage(payload, _frameTargetOrigin(frame));
        return true;
    } catch (_e) {
        return false;
    }
}

// ── Send new colors to a Mol* iframe: loadMvsData with the same cell names, so Mol* keeps the downloaded, parsed structure and
// updates only the representations whose colors or selections changed (measured: 14 of 15 cells reused on a recolor) ──
// Iframe must have been built with buildMolstarPage (which embeds the listener).
// fmt: 'pdb' or 'mmcif' (must match initial load).
// Returns true if message was sent; false if iframe isn't ready yet.
function applyColorsToMolstarFrame(frameId, colorComponents, fmt, focusSpans) {
    const id = frameId || 'viewer3d-frame';
    const frame = document.getElementById(id);
    const st = _getV3dState(id);
    st.baseComponents = Array.isArray(colorComponents) ? colorComponents : [];
    if (fmt) st.fmt = fmt;
    const focusTarget = focusSpans || st.pendingFocus || null;
    st.pendingFocus = null;
    if (!frame || !frame.contentWindow) return false;
    const merged = _mergeHighlightComponents(st.baseComponents, st.highlightSpans, { showAtoms: !!st.showHighlightAtoms, isolate: !!st.isolateHighlight });
    if (typeof _syncViewer3dSurfaceUi === 'function') _syncViewer3dSurfaceUi(id);
    const fastColor = _buildFastColorPayload(merged);
    const mvsJson = buildMvsJson(merged, st.fmt, { deferMultiColor: true });
    return _postToFrame(frame, {
        type: 'updateColors',
        mvsStr: JSON.stringify(mvsJson),
        fastColor,
        focusSpans: focusTarget || null,
        surfaceState: _getSurfacePayload(st),
        renderStyle: _getRenderPayload(st),
    });
}

// ── Swap the structure inside an already-booted Mol* iframe (warm-up pattern) ──
// The iframe must have been built with buildMolstarPage. Use this to replace the
// placeholder structure loaded at page-entry warmup with the real prediction structure
// once analysis finishes, without rebuilding the iframe (avoids re-downloading Mol* JS).
function swapMolstarStructure(frameId, structData, colorComponents, fmt, label) {   // label: a readable name for Mol*'s structure panel, in place of the blob URL
    const id = frameId || 'viewer3d-frame';
    const frame = document.getElementById(id);
    const st = _getV3dState(id);
    st.structData = structData || '';
    st.fmt = fmt || 'mmcif';
    st.baseComponents = Array.isArray(colorComponents) ? colorComponents : [];
    st.autoCompleteNote = '';
    const keepHl = !!st._keepHighlightsOnSwap;
    st._keepHighlightsOnSwap = false;
    if (st.query) {
        const res = searchStructure3d(parseChainSequences(st.structData, st.fmt), st.query);
        st.hits = res.hits;
        st.highlightSpans = res.hits.map(h => ({ chain: h.chain, start: h.start, end: h.end }));
        st.activeHitIdx = res.hits.length === 1 ? 0 : -1;
    } else if (!keepHl) {
        st.hits = [];
        st.highlightSpans = [];
        st.activeHitIdx = -1;
    }
    if (typeof _syncViewer3dFindUi === 'function') _syncViewer3dFindUi(id);
    if (typeof _syncViewer3dSurfaceUi === 'function') _syncViewer3dSurfaceUi(id);
    _emitV3dHighlightChange(id);
    if (!frame || !frame.contentWindow) return false;
    const merged = _mergeHighlightComponents(st.baseComponents, st.highlightSpans, { showAtoms: !!st.showHighlightAtoms, isolate: !!st.isolateHighlight });
    const fastColor = _buildFastColorPayload(merged);
    const mvsJson = buildMvsJson(merged, st.fmt, { deferMultiColor: true });
    const swapFocus = st.pendingFocus || (st.highlightSpans.length ? st.highlightSpans : null);
    st.pendingFocus = null;
    return _postToFrame(frame, {
        type: 'loadStructure',
        structData: structData,
        mvsStr: JSON.stringify(mvsJson),
        fastColor,
        fmt: st.fmt,
        label: label || '',
        focusSpans: swapFocus,
        surfaceState: _getSurfacePayload(st),
        renderStyle: _getRenderPayload(st),
    });
}

// ── Warm-up Mol* in an iframe at page entry with a 1-atom placeholder structure.
// The 4.87 MB Mol* JS finishes downloading while the user is still uploading/
// analyzing; when real results arrive, swapMolstarStructure() updates the structure
// in-place via postMessage — no second iframe build, no second JS fetch. ──
const _MOLSTAR_WARMUP_CIF = `data_warmup
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.auth_seq_id
_atom_site.auth_asym_id
ATOM 1 C CA . ALA A 1 1 ? 0.0 0.0 0.0 1.0 50.0 1 A
`;
const _molstarWarmState = new Map();
const _molstarIdleTimers = new Map();
function _cancelMolstarIdle(frameId) {
    const t = _molstarIdleTimers.get(frameId);
    if (!t) return;
    _molstarIdleTimers.delete(frameId);
    if (t.idle && typeof cancelIdleCallback === 'function') cancelIdleCallback(t.id);
    else clearTimeout(t.id);
}
function _runWarmupMolstarNow(frameId, parentBaseUrl) {
    _molstarIdleTimers.delete(frameId);
    const frame = document.getElementById(frameId);
    if (!frame) return false;
    const prev = _molstarWarmState.get(frameId);
    if (prev && prev.warmedUp) return true;
    const curSrc = frame.getAttribute('src') || '';
    if (curSrc && curSrc !== 'about:blank') return false;
    try {
        const base = parentBaseUrl || (window.location.origin + window.location.pathname.replace(/[^/]*$/, ''));
        const page = buildMolstarPage(_MOLSTAR_WARMUP_CIF, 'mmcif', [], base);
        const blob = new Blob([page], { type: 'text/html' });
        if (prev && prev.blobUrl) { try { URL.revokeObjectURL(prev.blobUrl); } catch(_e) {} }
        const url = URL.createObjectURL(blob);
        frame.src = url;
        _molstarWarmState.set(frameId, { warmedUp: true, blobUrl: url });
        const onMsg = (ev) => {
            if (ev.source !== frame.contentWindow) return;
            if (ev.data && ev.data.type === 'molstarFailed') {
                _molstarWarmState.delete(frameId);
                window.removeEventListener('message', onMsg);
            } else if (ev.data && ev.data.type === 'molstarReady') {
                window.removeEventListener('message', onMsg);
            }
        };
        window.addEventListener('message', onMsg);
        return true;
    } catch (e) { console.warn('Mol* warm-up failed for', frameId, e); return false; }
}
let _molstarAssetPromise = null;
let _molstarAssetListenerBound = false;
async function _fetchTextWithTimeout(url, ms) {
    const ac = new AbortController();
    const t = setTimeout(() => ac.abort(), ms);
    try {
        const res = await fetch(url, { mode: 'cors', cache: 'force-cache', signal: ac.signal });
        if (!res.ok) throw new Error('HTTP ' + res.status);
        return res;
    } finally {
        clearTimeout(t);
    }
}
function prefetchMolstarAssets(parentBaseUrl) {
    if (typeof window === 'undefined' || window.location.protocol === 'file:') return Promise.resolve(null);
    if (_molstarAssetPromise) return _molstarAssetPromise;
    const base = parentBaseUrl || (window.location.origin + window.location.pathname.replace(/[^/]*$/, ''));
    const cacheName = 'livia-molstar-' + MOLSTAR_VERSION;
    const jsKey = 'https://livia-cache.local/molstar/' + MOLSTAR_VERSION + '/molstar.js';
    const cssKey = 'https://livia-cache.local/molstar/' + MOLSTAR_VERSION + '/molstar.css';
    const sources = [
        { label: 'jsdelivr', js: 'https://cdn.jsdelivr.net/npm/molstar@' + MOLSTAR_VERSION + '/build/viewer/molstar.js', css: 'https://cdn.jsdelivr.net/npm/molstar@' + MOLSTAR_VERSION + '/build/viewer/molstar.css', ms: 8000 },
        { label: 'unpkg', js: 'https://unpkg.com/molstar@' + MOLSTAR_VERSION + '/build/viewer/molstar.js', css: 'https://unpkg.com/molstar@' + MOLSTAR_VERSION + '/build/viewer/molstar.css', ms: 8000 },
        { label: 'self-host', js: base + 'lib/molstar/molstar.js', css: base + 'lib/molstar/molstar.css', ms: 20000 },
    ];
    _molstarAssetPromise = (async () => {
        let cache = null;
        try { if (typeof caches !== 'undefined' && caches && typeof caches.open === 'function') cache = await caches.open(cacheName); } catch (_ec) { cache = null; }
        if (cache) {
            try {
                const [cj, cc] = await Promise.all([cache.match(jsKey), cache.match(cssKey)]);
                if (cj && cc) {
                    const [jsText, cssText] = await Promise.all([cj.text(), cc.text()]);
                    if (jsText.length > 500000 && cssText.length > 1000) {
                        return { ok: true, label: 'cached', jsText, cssText };
                    }
                }
            } catch (_em) {}
        }
        for (const src of sources) {
            try {
                const [rj, rc] = await Promise.all([_fetchTextWithTimeout(src.js, src.ms), _fetchTextWithTimeout(src.css, src.ms)]);
                const rjClone = cache ? rj.clone() : null;
                const rcClone = cache ? rc.clone() : null;
                const [jsText, cssText] = await Promise.all([rj.text(), rc.text()]);
                if (jsText.length < 500000 || cssText.length < 1000) throw new Error('Incomplete Mol* asset');
                if (cache && rjClone && rcClone) {
                    try {
                        await Promise.all([
                            cache.put(jsKey, new Response(jsText, { headers: { 'Content-Type': 'application/javascript' } })),
                            cache.put(cssKey, new Response(cssText, { headers: { 'Content-Type': 'text/css' } })),
                        ]);
                    } catch (_ep) {}
                }
                return { ok: true, label: src.label, jsText, cssText };
            } catch (_ef) {}
        }
        _molstarAssetPromise = null;
        return { ok: false, label: '', jsText: '', cssText: '' };
    })();
    return _molstarAssetPromise;
}
function _ensureMolstarAssetListener() {
    if (_molstarAssetListenerBound || typeof window === 'undefined') return;
    _molstarAssetListenerBound = true;
    window.addEventListener('message', async (ev) => {
        if (!ev.data || ev.data.type !== 'molstarWantLib' || !ev.source) return;
        const frames = Array.from(document.querySelectorAll('iframe'));
        if (!frames.some(f => f.contentWindow === ev.source)) return;
        const b = await prefetchMolstarAssets(ev.data.base || undefined);
        try {
            ev.source.postMessage({
                type: 'molstarLibBundle',
                ok: !!(b && b.ok),
                label: b ? b.label : '',
                jsText: b ? b.jsText : '',
                cssText: b ? b.cssText : '',
            }, '*');
        } catch (_e) {}
    });
}
if (typeof window !== 'undefined') _ensureMolstarAssetListener();
function warmupMolstarFrame(frameId, parentBaseUrl, opts) {
    _ensureMolstarAssetListener();
    prefetchMolstarAssets(parentBaseUrl);
    const prev = _molstarWarmState.get(frameId);
    if (prev && prev.warmedUp) return true;
    if (opts && opts.immediate) {
        _cancelMolstarIdle(frameId);
        return _runWarmupMolstarNow(frameId, parentBaseUrl);
    }
    if (_molstarIdleTimers.has(frameId)) return true;
    const schedule = () => {
        if (typeof requestIdleCallback === 'function') {
            const id = requestIdleCallback(() => _runWarmupMolstarNow(frameId, parentBaseUrl), { timeout: 1200 });
            _molstarIdleTimers.set(frameId, { idle: true, id });
        } else {
            const id = setTimeout(() => _runWarmupMolstarNow(frameId, parentBaseUrl), 550);
            _molstarIdleTimers.set(frameId, { idle: false, id });
        }
    };
    if (typeof document !== 'undefined' && document.readyState !== 'complete') {
        window.addEventListener('load', schedule, { once: true });
    } else {
        schedule();
    }
    return true;
}
function isMolstarFrameWarmedUp(frameId) {
    const s = _molstarWarmState.get(frameId);
    return !!(s && s.warmedUp);
}
let _hlRaf = 0, _hlNext = null, _hlLast = '';
function _scheduleHoverHighlight(frameId, payload, key) {
    if (key === _hlLast) return;
    _hlNext = { frameId, payload, key };
    if (_hlRaf) return;
    _hlRaf = requestAnimationFrame(() => {
        _hlRaf = 0;
        const h = _hlNext; _hlNext = null;
        if (!h || h.key === _hlLast) return;
        const frame = document.getElementById(h.frameId);
        if (!frame || !frame.contentWindow) return;
        const rect = frame.getBoundingClientRect();
        if (rect.width === 0 || rect.height === 0) return;
        _hlLast = h.key;
        _postToFrame(frame, h.payload);
    });
}
function highlightMolstarResidue(frameId, chain, seqId, endSeqId) {
    const id = frameId || 'viewer3d-frame';
    const key = chain && seqId ? `${id}|${chain}|${seqId}|${endSeqId || seqId}` : `${id}|clear`;
    _scheduleHoverHighlight(id, {
        type: 'highlightResidue',
        chain: chain || '',
        seqId: seqId ? +seqId : 0,
        endSeqId: endSeqId ? +endSeqId : (seqId ? +seqId : 0)
    }, key);
}
function highlightMolstarSpans(frameId, spans) {
    const id = frameId || 'viewer3d-frame';
    const clean = (spans || [])
        .filter(s => s && s.chain && s.start > 0)
        .map(s => ({ chain: String(s.chain), start: Math.min(+s.start, +(s.end || s.start)), end: Math.max(+s.start, +(s.end || s.start)) }));
    const key = clean.length ? `${id}|spans|${clean.map(s => `${s.chain}:${s.start}-${s.end}`).join(',')}` : `${id}|clear`;
    _scheduleHoverHighlight(id, { type: 'highlightResidue', spans: clean }, key);
}
function getMolstarChainHighlightColors(frameId) {
    const st = _getV3dState(frameId || 'viewer3d-frame');
    const byCh = _mergeSpansByChain(st.highlightSpans || []);
    return _assignChainHighlightColors(st.baseComponents, byCh);
}
function _emitV3dHighlightChange(frameId) {
    if (typeof window === 'undefined' || typeof CustomEvent !== 'function') return;
    const id = frameId || 'viewer3d-frame';
    const st = _getV3dState(id);
    try {
        window.dispatchEvent(new CustomEvent('livia-3d-highlight-change', {
            detail: {
                frameId: id,
                spans: (st.highlightSpans || []).map(s => ({ chain: s.chain, start: s.start, end: s.end })),
                hits: (st.hits || []).map(h => Object.assign({}, h)),
                chainColors: getMolstarChainHighlightColors(id),
                isolateHighlight: !!st.isolateHighlight,
                showHighlightAtoms: !!st.showHighlightAtoms,
                activeHitIdx: st.activeHitIdx,
                query: st.query || ''
            }
        }));
    } catch (_e) {}
}
function _formatHitSummary(items) {
    const fmtOne = (h) => {
        if (!h) return '';
        if (h.label) return String(h.label);
        const s = +h.start, e = +(h.end || h.start);
        return `${h.chain}:${e !== s ? `${s}\u2013${e}` : s}`;
    };
    const labels = (items || []).map(fmtOne).filter(Boolean);
    if (!labels.length) return '';
    if (labels.length === 1) return labels[0];
    if (labels.length === 2) return `${labels[0]} + ${labels[1]}`;
    return `${labels.length} regions (${labels[0]}, ${labels[1]}, \u2026)`;
}
function showMolstarFocusToast(frame, chainOrSpans, seqId, endSeqId) {
    if (!frame || typeof document === 'undefined') return;
    const rect = frame.getBoundingClientRect();
    if (!rect.width || !rect.height) return;
    const visH = Math.max(0, Math.min(rect.bottom, window.innerHeight) - Math.max(rect.top, 0));
    if (visH >= Math.min(rect.height * 0.55, window.innerHeight * 0.45)) return;
    let summary = '';
    if (Array.isArray(chainOrSpans)) {
        summary = _formatHitSummary(chainOrSpans);
    } else if (typeof chainOrSpans === 'string' && seqId == null) {
        summary = chainOrSpans;
    } else if (chainOrSpans && seqId != null) {
        const spanTxt = endSeqId && +endSeqId !== +seqId ? `${seqId}\u2013${endSeqId}` : `${seqId}`;
        summary = `${chainOrSpans}:${spanTxt}`;
    }
    if (!summary) return;
    let toast = document.getElementById('livia-3d-focus-toast');
    if (!toast) {
        toast = document.createElement('div');
        toast.id = 'livia-3d-focus-toast';
        toast.setAttribute('role', 'status');
        toast.style.cssText = 'position:fixed; right:18px; bottom:18px; z-index:2500; display:none; align-items:center; gap:10px; background:rgba(23,38,58,0.95); color:#fff; padding:8px 12px; border-radius:8px; font-size:12.5px; box-shadow:0 6px 20px rgba(0,0,0,0.22); font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,sans-serif; max-width:min(460px, calc(100vw - 36px));';
        document.body.appendChild(toast);
    }
    const dir = rect.top > window.innerHeight / 2 ? '\u2193' : '\u2191';
    toast.innerHTML = '';
    const msg = document.createElement('span');
    msg.textContent = `Highlighted ${summary} in 3D`;
    const btn = document.createElement('button');
    btn.type = 'button';
    btn.textContent = `Jump to 3D ${dir}`;
    btn.style.cssText = 'flex-shrink:0; border:1px solid rgba(255,255,255,0.4); background:#2471A3; color:#fff; border-radius:5px; padding:3px 9px; font-size:12px; font-weight:600; cursor:pointer;';
    btn.onclick = () => {
        const card = frame.closest('.card') || frame;
        card.scrollIntoView({ block: 'center' });
        toast.style.display = 'none';
    };
    toast.append(msg, btn);
    toast.style.display = 'flex';
    clearTimeout(toast._tid);
    toast._tid = setTimeout(() => { toast.style.display = 'none'; }, 3800);
}
function highlightSpansInMolstar(frameId, spans, focusTarget, opts) {
    const id = frameId || 'viewer3d-frame';
    const frame = document.getElementById(id);
    if (!frame || !frame.contentWindow) return false;
    const st = _getV3dState(id);
    const clean = (spans || []).filter(s => s && s.chain && s.start > 0).map(s => ({ chain: String(s.chain), start: Math.min(+s.start, +(s.end || s.start)), end: Math.max(+s.start, +(s.end || s.start)) }));
    const foc = (focusTarget && focusTarget.length ? focusTarget : clean).map(s => ({ chain: String(s.chain), start: Math.min(+s.start, +(s.end || s.start)), end: Math.max(+s.start, +(s.end || s.start)) }));
    st.highlightSpans = clean;
    st.autoCompleteNote = '';
    if (clean.length && _spansOutsideBase(st.baseComponents, clean)) {
        const sc = document.querySelector('.show-complete-cb');
        if (sc && !sc.checked && typeof toggleShowComplete === 'function') {
            st.pendingFocus = foc;
            st.autoCompleteNote = 'Complete structure turned on to show highlighted residues';
            sc.checked = true;
            toggleShowComplete(sc);
            { const cbar = document.getElementById('viewer3d-colorbar'); if (cbar && typeof cbar._refresh === 'function') cbar._refresh(); }
            if (typeof _syncViewer3dFindUi === 'function') _syncViewer3dFindUi(id);
            _emitV3dHighlightChange(id);
            return true;
        }
    }
    if (st.baseComponents && st.baseComponents.length) {
        applyColorsToMolstarFrame(id, st.baseComponents, st.fmt, foc.length ? foc : null);
    } else if (foc.length) {
        _postToFrame(frame, { type: 'focusSpans', spans: foc });
    }
    if (!opts || !opts.keepFindUi) {
        if (typeof _syncViewer3dFindUi === 'function') _syncViewer3dFindUi(id);
    }
    _emitV3dHighlightChange(id);
    return true;
}
function clearMolstarHighlight(frameId) {
    const id = frameId || 'viewer3d-frame';
    const st = _getV3dState(id);
    st.highlightSpans = [];
    st.pendingFocus = null;
    st._keepHighlightsOnSwap = false;
    st.isolateHighlight = false;
    st.query = '';
    st.hits = [];
    st.activeHitIdx = -1;
    st.autoCompleteNote = '';
    const inp = document.getElementById('v3d-find-in');
    if (inp && id === 'viewer3d-frame') inp.value = '';
    if (st.baseComponents && st.baseComponents.length) {
        applyColorsToMolstarFrame(id, st.baseComponents, st.fmt, null);
    }
    if (typeof _syncViewer3dFindUi === 'function') _syncViewer3dFindUi(id);
    _emitV3dHighlightChange(id);
}
function resetMolstarCamera(frameId) {
    const frame = document.getElementById(frameId || 'viewer3d-frame');
    if (!frame || !frame.contentWindow) return;
    _postToFrame(frame, { type: 'resetCamera' });
}
function setMolstarHighlightAtoms(frameId, on) {
    const id = frameId || 'viewer3d-frame';
    const st = _getV3dState(id);
    st.showHighlightAtoms = !!on;
    const cb = id === 'viewer3d-frame' ? document.getElementById('v3d-find-atoms') : null;
    if (cb) cb.checked = st.showHighlightAtoms;
    if (st.highlightSpans && st.highlightSpans.length && st.baseComponents && st.baseComponents.length) {
        applyColorsToMolstarFrame(id, st.baseComponents, st.fmt, null);
    }
    if (typeof _syncViewer3dFindUi === 'function') _syncViewer3dFindUi(id);
    _emitV3dHighlightChange(id);
}
function setMolstarIsolateHighlight(frameId, on) {
    const id = frameId || 'viewer3d-frame';
    const st = _getV3dState(id);
    st.isolateHighlight = !!on;
    const cb = id === 'viewer3d-frame' ? document.getElementById('v3d-find-iso') : null;
    if (cb) cb.checked = st.isolateHighlight;
    if (st.highlightSpans && st.highlightSpans.length && st.baseComponents && st.baseComponents.length) {
        applyColorsToMolstarFrame(id, st.baseComponents, st.fmt, st.isolateHighlight ? st.highlightSpans : null);
    }
    if (typeof _syncViewer3dFindUi === 'function') _syncViewer3dFindUi(id);
    _emitV3dHighlightChange(id);
}
function _normalizeSpanHit(s) {
    if (!s || !s.chain || !(s.start > 0)) return null;
    const ch = String(s.chain);
    const a = +s.start, b = +(s.end || s.start);
    const start = Math.min(a, b), end = Math.max(a, b);
    const spanTxt = end !== start ? `${start}\u2013${end}` : `${start}`;
    return {
        chain: ch,
        start,
        end,
        seq: s.seq || '',
        label: s.label || `${ch}:${spanTxt}`,
        meta: s.meta || null
    };
}
function getMolstarHighlightHits(frameId) {
    const st = _getV3dState(frameId || 'viewer3d-frame');
    return (st.hits || []).map(h => Object.assign({}, h));
}
function focusMolstarSpans(frameId, spans, opts) {
    const id = frameId || 'viewer3d-frame';
    const frame = document.getElementById(id);
    const o = opts || {};
    const incoming = [];
    const seenIn = new Set();
    for (const raw of (spans || [])) {
        const h = _normalizeSpanHit(raw);
        if (!h) continue;
        const k = `${h.chain}|${h.start}|${h.end}`;
        if (seenIn.has(k)) continue;
        seenIn.add(k);
        incoming.push(h);
    }
    if (!incoming.length) return [];
    const st = _getV3dState(id);
    let nextHits;
    if (o.append && st.hits && st.hits.length) {
        nextHits = st.hits.map(h => Object.assign({}, h));
        if (o.toggle && incoming.length === 1) {
            const t = incoming[0];
            const idx = nextHits.findIndex(h => h.chain === t.chain && h.start === t.start && h.end === t.end);
            if (idx >= 0) {
                nextHits.splice(idx, 1);
                if (!nextHits.length) {
                    clearMolstarHighlight(id);
                    return [];
                }
            } else {
                nextHits.push(t);
            }
        } else {
            for (const h of incoming) {
                const exists = nextHits.some(x => x.chain === h.chain && x.start === h.start && x.end === h.end);
                if (!exists) nextHits.push(h);
            }
        }
    } else {
        nextHits = incoming;
    }
    st.query = '';
    st.hits = nextHits;
    st.activeHitIdx = nextHits.length === 1 ? 0 : -1;
    const inp = document.getElementById('v3d-find-in');
    if (inp && id === 'viewer3d-frame') inp.value = '';
    const hlSpans = nextHits.map(h => ({ chain: h.chain, start: h.start, end: h.end }));
    if (o.deferRender) {
        st.highlightSpans = hlSpans;
        st.pendingFocus = hlSpans;
        st._keepHighlightsOnSwap = true;
        return nextHits;
    }
    highlightSpansInMolstar(id, hlSpans, hlSpans);
    if (!o.silent && frame) showMolstarFocusToast(frame, o.toastLabel || nextHits);
    return nextHits;
}
function finishDeferredMolstarFocus(frameId, opts) {
    const id = frameId || 'viewer3d-frame';
    const frame = document.getElementById(id);
    const st = _getV3dState(id);
    const o = opts || {};
    st._keepHighlightsOnSwap = false;
    const hlSpans = (st.highlightSpans || []).map(s => ({ chain: s.chain, start: s.start, end: s.end }));
    if (!hlSpans.length) {
        if (typeof _syncViewer3dFindUi === 'function') _syncViewer3dFindUi(id);
        _emitV3dHighlightChange(id);
        return;
    }
    const needsComplete = _spansOutsideBase(st.baseComponents, hlSpans);
    if (needsComplete || st.pendingFocus) {
        highlightSpansInMolstar(id, hlSpans, hlSpans);
    } else {
        if (typeof _syncViewer3dFindUi === 'function') _syncViewer3dFindUi(id);
        _emitV3dHighlightChange(id);
    }
    if (!o.silent && frame) showMolstarFocusToast(frame, o.toastLabel || st.hits);
}
function removeMolstarHighlightHit(frameId, idx) {
    const id = frameId || 'viewer3d-frame';
    const st = _getV3dState(id);
    if (!st.hits || idx < 0 || idx >= st.hits.length) return;
    st.hits.splice(idx, 1);
    if (!st.hits.length) {
        clearMolstarHighlight(id);
        return;
    }
    st.query = '';
    st.activeHitIdx = st.hits.length === 1 ? 0 : -1;
    const hlSpans = st.hits.map(h => ({ chain: h.chain, start: h.start, end: h.end }));
    highlightSpansInMolstar(id, hlSpans, hlSpans);
}
function focusMolstarResidue(frameId, chain, seqId, endSeqId) {
    if (!chain || !seqId) return;
    const ch = String(chain), s = +seqId, e = +(endSeqId || seqId);
    focusMolstarSpans(frameId || 'viewer3d-frame', [{ chain: ch, start: s, end: e }]);
}
let _pngReqSeq = 0;
const _pngReqs = new Map();
let _pngListenerBound = false;
function _sanitizePngFilename(name) {
    let fn = String(name || 'livia_3d_structure.png').replace(/[^\w.-]+/g, '_');
    if (!/\.png$/i.test(fn)) fn += '.png';
    return fn;
}
function _triggerDataUriPngDownload(dataUri, filename) {
    const safeFn = _sanitizePngFilename(filename);
    const m = /^data:image\/png;base64,([A-Za-z0-9+/=]+)$/.exec(String(dataUri || ''));
    if (!m) return { ok: false, filename: safeFn, error: 'Invalid PNG image data.' };
    let u8;
    try {
        const bin = atob(m[1]);
        u8 = new Uint8Array(bin.length);
        for (let i = 0; i < bin.length; i++) u8[i] = bin.charCodeAt(i);
    } catch (_e) {
        return { ok: false, filename: safeFn, error: 'Could not decode PNG image data.' };
    }
    if (u8.length <= 64 || u8[0] !== 0x89 || u8[1] !== 0x50 || u8[2] !== 0x4E || u8[3] !== 0x47) {
        return { ok: false, filename: safeFn, error: 'Captured image was empty or not a valid PNG.' };
    }
    const blob = new Blob([u8], { type: 'image/png' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = safeFn;
    a.style.display = 'none';
    document.body.appendChild(a);
    a.click();
    a.remove();
    setTimeout(() => { try { URL.revokeObjectURL(url); } catch (_e) {} }, 10000);
    return { ok: true, filename: safeFn, bytes: u8.length };
}
function _ensurePngListener() {
    if (_pngListenerBound || typeof window === 'undefined') return;
    _pngListenerBound = true;
    window.addEventListener('message', (ev) => {
        const d = ev && ev.data;
        if (!d || d.type !== 'molstarPngResult') return;
        const reqId = d.reqId || 0;
        const entry = _pngReqs.get(reqId);
        if (!entry) return;
        if (entry.frame && entry.frame.contentWindow && ev.source !== entry.frame.contentWindow) return;
        _pngReqs.delete(reqId);
        clearTimeout(entry.timer);
        if (d.ok && d.dataUri) {
            entry.resolve(_triggerDataUriPngDownload(d.dataUri, d.filename || entry.filename));
        } else {
            entry.resolve({ ok: false, filename: entry.filename, error: d.error || '3D PNG capture failed.' });
        }
    });
}
function downloadMolstarPng(frameId, filename) {
    const id = frameId || 'viewer3d-frame';
    const fn = _sanitizePngFilename(filename);
    const frame = document.getElementById(id);
    const st = typeof _getV3dState === 'function' ? _getV3dState(id) : null;
    if (!frame || !frame.contentWindow || (st && !st.structData)) {
        return Promise.resolve({ ok: false, filename: fn, error: '3D structure is not loaded yet.' });
    }
    _ensurePngListener();
    return new Promise((resolve) => {
        const reqId = ++_pngReqSeq;
        const timer = setTimeout(() => {
            if (_pngReqs.has(reqId)) {
                _pngReqs.delete(reqId);
                resolve({ ok: false, filename: fn, error: '3D viewer is not ready (WebGL unavailable or still loading).' });
            }
        }, 6000);
        _pngReqs.set(reqId, { frame, filename: fn, resolve, timer });
        _postToFrame(frame, { type: 'downloadPng', reqId, filename: fn });
    });
}

// ── Build complete Mol* viewer HTML page with MVS coloring ──
// structData: raw structure text (PDB or mmCIF)
// fmt: 'pdb' or 'mmcif'
// colorComponents: array of { chain, ranges: [{start, end}], color: '#hex' }
// parentBaseUrl: absolute URL of the parent LIVIA page (used for self-hosted Mol* fallback)
const MOLSTAR_VERSION = '5.9.0';
function buildMolstarPage(structData, fmt, colorComponents, parentBaseUrl) {
    let comps = colorComponents || [];
    let initSurfState = null;
    let initRenderStyle = { style: 'illustrative', ortho: false };
    if (structData !== _MOLSTAR_WARMUP_CIF) {
        _cancelMolstarIdle('viewer3d-frame');
        const st = _getV3dState('viewer3d-frame');
        st.structData = structData || '';
        st.fmt = fmt || 'mmcif';
        st.baseComponents = Array.isArray(colorComponents) ? colorComponents : [];
        if (st.query) {
            const res = searchStructure3d(parseChainSequences(st.structData, st.fmt), st.query);
            st.hits = res.hits;
            st.highlightSpans = res.hits.map(h => ({ chain: h.chain, start: h.start, end: h.end }));
            st.activeHitIdx = res.hits.length === 1 ? 0 : -1;
        }
        comps = _mergeHighlightComponents(st.baseComponents, st.highlightSpans, { showAtoms: !!st.showHighlightAtoms, isolate: !!st.isolateHighlight });
        initSurfState = _getSurfacePayload(st);
        initRenderStyle = _getRenderPayload(st);
        if (typeof _syncViewer3dFindUi === 'function') _syncViewer3dFindUi('viewer3d-frame');
        if (typeof _syncViewer3dSurfaceUi === 'function') _syncViewer3dSurfaceUi('viewer3d-frame');
        if (typeof _syncViewer3dStyleUi === 'function') _syncViewer3dStyleUi('viewer3d-frame');
    }
    const safeFmt = (fmt === 'pdb' || fmt === 'bcif') ? fmt : 'mmcif';
    const initFastColor = _buildFastColorPayload(comps);
    const mvsJson = buildMvsJson(comps, safeFmt, { deferMultiColor: true });
    const selfHostBase = parentBaseUrl || '';
    let parentOrigin = '*';
    try {
        const u = new URL(selfHostBase || (typeof location !== 'undefined' ? location.href : ''));
        if (u.protocol === 'http:' || u.protocol === 'https:') parentOrigin = u.origin;
    } catch (_eo) {}
    const initParentW = (typeof window !== 'undefined' && window.innerWidth) ? window.innerWidth : 1024;

    return `<!DOCTYPE html>
<html><head>
<style>
#viewer1 { position:absolute; top:0; left:0; right:0; bottom:0; }
/* Mol*'s state-snapshot picker ("[1/1] <load time>" + play): every structure loads as one MVS snapshot, so the picker
   only ever offers that one entry, stamped with the load time. Trajectory controls in the same corner stay. */
.msp-state-snapshot-viewport-controls { display: none !important; }
.msp-viewport-controls { display: block !important; }
.msp-plugin .msp-viewport-controls-panel { max-width: calc(100vw - 50px); }
body:not(.livia-ctl) .msp-plugin .msp-layout-standard .msp-layout-right { display: none !important; }
body:not(.livia-ctl) .msp-plugin .msp-layout-standard .msp-layout-main { inset: 0 !important; }
@media (min-width: 821px) {
  body.livia-ctl .msp-plugin .msp-layout-standard .msp-layout-main { inset: 0 300px 0 0 !important; }
  body.livia-ctl .msp-plugin .msp-layout-standard .msp-layout-right { display: block !important; position: absolute !important; inset: 0 0 0 auto !important; width: 300px !important; height: auto !important; border-top: none !important; border-left: 1px solid #cec8ba !important; }
}
@media (min-width: 520px) and (max-width: 820px) {
  body.livia-ctl .msp-plugin .msp-layout-standard .msp-layout-main { inset: 0 280px 0 0 !important; }
  body.livia-ctl .msp-plugin .msp-layout-standard .msp-layout-right { display: block !important; position: absolute !important; inset: 0 0 0 auto !important; width: 280px !important; height: auto !important; border-top: none !important; border-left: 1px solid #cec8ba !important; }
}
@media (max-width: 519px) {
  body.livia-ctl .msp-plugin .msp-layout-standard .msp-layout-main { inset: 0 0 50% 0 !important; }
  body.livia-ctl .msp-plugin .msp-layout-standard .msp-layout-right { display: block !important; position: absolute !important; inset: 50% 0 0 0 !important; width: 100% !important; height: auto !important; border-left: none !important; border-top: 1px solid #cec8ba !important; }
}
#loading-overlay, #error-overlay {
  position: absolute; top: 0; left: 0; right: 0; bottom: 0;
  background: white; display: flex; flex-direction: column;
  align-items: center; justify-content: center; z-index: 1000;
  font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif;
}
#error-overlay { display: none; }
#loading-overlay .loading-text { font-size: 13px; color: #555; margin-bottom: 14px; }
#loading-overlay .loading-source { font-size: 11px; color: #707070; margin-top: 8px; }
#loading-overlay .spinner-bar { width: 220px; height: 3px; background: #eee; border-radius: 2px; overflow: hidden; position: relative; }
#loading-overlay .spinner-fill { position: absolute; width: 30%; height: 100%; background: #2471A3; animation: livia-slide 1.2s ease-in-out infinite; }
@keyframes livia-slide { 0% { left: -30%; } 100% { left: 100%; } }
#error-overlay .error-text { font-size: 13px; color: #c62828; margin-bottom: 12px; }
#error-overlay button { padding: 6px 16px; background: #2471A3; color: white; border: none; border-radius: 4px; cursor: pointer; font-size: 13px; }
#error-overlay button:hover { background: #1a5276; }
</style>
</head><body>
<div id="viewer1"></div>
<div id="loading-overlay">
  <div class="loading-text">Loading 3D viewer&hellip;</div>
  <div class="spinner-bar"><div class="spinner-fill"></div></div>
  <div class="loading-source" id="loading-source"></div>
</div>
<div id="error-overlay">
  <div class="error-text">Could not load 3D viewer.</div>
  <button type="button" id="molstar-retry-btn">Retry</button>
</div>
<script>
var structData = ${_safeJsonForScript(structData)};
var fmt = ${_safeJsonForScript(safeFmt)};
var mvsTemplate = ${_safeJsonForScript(JSON.stringify(mvsJson))};
var SELF_HOST_BASE = ${_safeJsonForScript(selfHostBase)};
var PARENT_ORIGIN = ${_safeJsonForScript(parentOrigin)};
var INITIAL_PARENT_W = ${Number(initParentW) || 1024};
var MOLSTAR_VERSION = ${_safeJsonForScript(MOLSTAR_VERSION)};
function _postToParent(msg) {
    try { parent.postMessage(msg, PARENT_ORIGIN); } catch (_) {
        try { parent.postMessage(msg, '*'); } catch (_2) {}
    }
}
(function() {
    var rb = document.getElementById('molstar-retry-btn');
    if (rb) rb.addEventListener('click', function() { _postToParent({ type: 'molstarRetry' }); });
})();
var MOLSTAR_SOURCES = [
    {label:'jsdelivr', js:'https://cdn.jsdelivr.net/npm/molstar@'+MOLSTAR_VERSION+'/build/viewer/molstar.js', css:'https://cdn.jsdelivr.net/npm/molstar@'+MOLSTAR_VERSION+'/build/viewer/molstar.css'},
    {label:'unpkg',    js:'https://unpkg.com/molstar@'+MOLSTAR_VERSION+'/build/viewer/molstar.js',           css:'https://unpkg.com/molstar@'+MOLSTAR_VERSION+'/build/viewer/molstar.css'},
    {label:'self-host',js:SELF_HOST_BASE+'lib/molstar/molstar.js',                                            css:SELF_HOST_BASE+'lib/molstar/molstar.css'},
];
var _viewer = null;
var _structUrl = null;
var _ready = false;
var INITIAL_SURFACE_STATE = ${_safeJsonForScript(initSurfState)};
var INITIAL_RENDER_STYLE = ${_safeJsonForScript(initRenderStyle)};
var INITIAL_FAST_COLOR = ${_safeJsonForScript(initFastColor)};
var _renderCfg = INITIAL_RENDER_STYLE || { style: 'illustrative', ortho: false };
var _pendingColorMvs = null;
var _pendingStructure = null;
var _chainCells = Object.create(null);
var _surfReps = new Map();
var _surfChain = Promise.resolve();
var _lastSurfCfg = INITIAL_SURFACE_STATE;
var _liviaColorVer = 0;
var _liviaColorTables = new Map();
var _liviaThemeRegistered = false;
var _chainTopo = Object.create(null);
var _lastSpecialSig = '';
var _hiddenByToggle = new Set();
var _totalPolymerRes = 0;
var _lastStyleSig = '';
var _lastIgnoreLight = null;
var _perfCounters = window.__liviaPerf = { loadMvsCount: 0, fastColorCount: 0, surfaceBuildCount: 0 };
function _liviaResidueColorFactory(ctx, props) {
    var ver = (props && props.ver) || 0;
    var entry = _liviaColorTables.get(ver) || null;
    var defCol = (entry && entry.base != null) ? entry.base : 0xCCCCCC;
    var map = entry ? entry.map : null;
    return {
        factory: _liviaResidueColorFactory,
        granularity: 'group',
        color: function(loc) {
            if (!map || !loc) return defCol;
            var u = loc.unit, el = loc.element;
            if (!u && loc.aUnit) { u = loc.aUnit; el = loc.aUnit.elements[loc.aIndex]; }
            if (!u || el == null || !u.model || !u.model.atomicHierarchy) return defCol;
            var ah = u.model.atomicHierarchy;
            var rIdx = ah.residueAtomSegments.index[el];
            var seqId = ah.residues.label_seq_id.value(rIdx);
            var c = map.get(seqId);
            return c !== undefined ? c : defCol;
        },
        props: { ver: ver },
        description: 'Per-residue color map'
    };
}
function _registerLiviaColorTheme(plugin) {
    if (_liviaThemeRegistered) return true;
    try {
        var reg = plugin && plugin.representation && plugin.representation.structure && plugin.representation.structure.themes && plugin.representation.structure.themes.colorThemeRegistry;
        if (!reg) return false;
        if (!reg.has || !reg.has('livia-residue')) {
            reg.add({
                name: 'livia-residue',
                label: 'LIVIA Residue',
                category: 'Miscellaneous',
                factory: _liviaResidueColorFactory,
                getParams: function() { return { ver: { type: 'number', defaultValue: 0, isHidden: true } }; },
                defaultValues: { ver: 0 },
                isApplicable: function(ctx) { return !!ctx.structure; }
            });
        }
        _liviaThemeRegistered = true;
        return true;
    } catch (e) {
        console.warn('Could not register custom color theme:', e);
        return false;
    }
}
function _makeChainColorTheme(spec) {
    if (!spec) return null;
    if (spec.uniform != null) return { name: 'uniform', params: { value: spec.uniform } };
    var map = new Map();
    var rules = spec.rules || [];
    for (var i = 0; i < rules.length; i++) {
        var r = rules[i];
        var s = r[0], e = r[1], col = r[2];
        for (var q = s; q <= e; q++) map.set(q, col);
    }
    var ver = ++_liviaColorVer;
    _liviaColorTables.set(ver, { base: spec.base != null ? spec.base : 0xCCCCCC, map: map });
    if (_liviaColorTables.size > 160) {
        var firstKey = _liviaColorTables.keys().next().value;
        _liviaColorTables.delete(firstKey);
    }
    return { name: 'livia-residue', params: { ver: ver } };
}
function _hasMultiColorRules(fastColor) {
    if (!fastColor || !fastColor.chains) return false;
    var ks = Object.keys(fastColor.chains);
    for (var i = 0; i < ks.length; i++) {
        var sp = fastColor.chains[ks[i]];
        if (sp && sp.rules && sp.rules.length > 0) return true;
    }
    return false;
}
function _recordTopology(fastColor) {
    _chainTopo = Object.create(null);
    _lastSpecialSig = (fastColor && fastColor.specialSig) || '';
    _hiddenByToggle.clear();
    if (!fastColor || !fastColor.chains) return;
    var ks = Object.keys(fastColor.chains);
    for (var i = 0; i < ks.length; i++) {
        var ch = ks[i];
        _chainTopo[ch] = fastColor.chains[ch].rangesSig || '';
    }
}
function _canFastRecolor(fastColor) {
    if (!_ready || !_viewer || !_liviaThemeRegistered || !fastColor || !fastColor.chains) return false;
    if ((fastColor.specialSig || '') !== _lastSpecialSig) return false;
    var pl = _viewer.plugin;
    var state = pl && pl.state && pl.state.data;
    if (!state || !state.cells) return false;
    if (!Object.keys(_chainCells).length) _chainCells = _indexChainCells(state);
    if (!Object.keys(_chainCells).length) return false;
    var ks = Object.keys(fastColor.chains);
    for (var i = 0; i < ks.length; i++) {
        var ch = ks[i];
        var entry = _chainCells[ch];
        if (!entry || !state.cells.has(entry.cartRef)) return false;
        if (_chainTopo[ch] !== (fastColor.chains[ch].rangesSig || '')) return false;
    }
    return true;
}
function _surfaceLogicalColor(ch, cfg, cartEntry) {
    var mode = (cfg && cfg.colorMode) || 'match';
    if (mode === 'white') return { theme: { name: 'uniform', params: { value: 0xF1F5F9 } }, sig: 'u:' + 0xF1F5F9 };
    if (mode === 'gray') return { theme: { name: 'uniform', params: { value: 0xCBD5E1 } }, sig: 'u:' + 0xCBD5E1 };
    if (mode === 'custom') {
        var hv = _hexToInt(cfg && cfg.customColor, 0xE8ECF2);
        return { theme: { name: 'uniform', params: { value: hv } }, sig: 'u:' + hv };
    }
    if (mode === 'chain') {
        var cv = _hexToInt(cfg && cfg.chainColors && cfg.chainColors[ch], 0x64748B);
        return { theme: { name: 'uniform', params: { value: cv } }, sig: 'u:' + cv };
    }
    var baseTheme = (cartEntry && cartEntry.logicalColorTheme) || (cartEntry && cartEntry.cartCell && cartEntry.cartCell.transform.params.colorTheme);
    var baseSig = (cartEntry && cartEntry.logicalColorSig) || _colorSig(baseTheme);
    return { theme: _cloneColorTheme(baseTheme), sig: baseSig };
}
function _hexToInt(hex, fallback) {
    if (typeof hex === 'string' && /^#[0-9a-fA-F]{6}$/.test(hex)) return parseInt(hex.slice(1), 16);
    return fallback;
}
function _resolveSurfaceColorTheme(ch, cfg, cartColorTheme) {
    var mode = (cfg && cfg.colorMode) || 'match';
    if (mode === 'white') return { name: 'uniform', params: { value: 0xF1F5F9 } };
    if (mode === 'gray') return { name: 'uniform', params: { value: 0xCBD5E1 } };
    if (mode === 'custom') return { name: 'uniform', params: { value: _hexToInt(cfg && cfg.customColor, 0xE8ECF2) } };
    if (mode === 'chain') return { name: 'uniform', params: { value: _hexToInt(cfg && cfg.chainColors && cfg.chainColors[ch], 0x64748B) } };
    return _cloneColorTheme(cartColorTheme);
}
function _chainOfStructure(s) {
    if (!s || !s.units || !s.units.length) return '';
    var found = '';
    for (var ui = 0; ui < s.units.length; ui++) {
        var u = s.units[ui];
        if (!u || !u.elements || !u.elements.length || !u.model || !u.model.atomicHierarchy) continue;
        var ah = u.model.atomicHierarchy;
        var seg = ah.chainAtomSegments;
        var cols = ah.chains && ah.chains.label_asym_id;
        if (!seg || !cols) continue;
        var cIdx = seg.index[u.elements[0]];
        var ch = cols.value(cIdx);
        if (!ch) continue;
        if (!found) found = String(ch);
        else if (found !== String(ch)) return '';
    }
    return found;
}
function _colorSig(ct) {
    try { return JSON.stringify(ct || {}); } catch (_e) { return ''; }
}
function _cloneColorTheme(ct) {
    return ct ? { name: ct.name, params: ct.params } : ct;
}
function _isManagedSurfRef(ref) {
    for (var rec of _surfReps.values()) { if (rec && rec.ref === ref) return true; }
    return false;
}
function _countStructureResidues(s) {
    if (!s || !s.units || !s.units.length) return 0;
    var seen = new Set();
    var total = 0;
    for (var ui = 0; ui < s.units.length; ui++) {
        var u = s.units[ui];
        if (!u || !u.elements || !u.elements.length || !u.model || !u.model.atomicHierarchy) continue;
        var rIdxArr = u.model.atomicHierarchy.residueAtomSegments.index;
        seen.clear();
        for (var ei = 0; ei < u.elements.length; ei++) seen.add(rIdxArr[u.elements[ei]]);
        total += seen.size;
    }
    return total;
}
function _indexChainCells(state) {
    var next = Object.create(null);
    var totRes = 0;
    if (!state || !state.cells) { _totalPolymerRes = 0; return next; }
    state.cells.forEach(function(cell, ref) {
        if (!cell || !cell.transform || !cell.transform.params || !cell.transform.params.type) return;
        if (cell.transform.params.type.name !== 'cartoon') return;
        if (_isManagedSurfRef(ref)) return;
        var parentRef = cell.transform.parent;
        var pCell = parentRef ? state.cells.get(parentRef) : null;
        if (!pCell || !pCell.obj || !pCell.obj.data) return;
        var ch = _chainOfStructure(pCell.obj.data);
        if (!ch) return;
        if (!next[ch]) {
            totRes += _countStructureResidues(pCell.obj.data);
            var ct = cell.transform.params.colorTheme;
            next[ch] = {
                compRef: parentRef,
                cartRef: ref,
                cartCell: cell,
                logicalColorTheme: _cloneColorTheme(ct),
                logicalColorSig: _colorSig(ct),
            };
        }
    });
    _totalPolymerRes = totRes;
    return next;
}
var _glCaps = { ok: false, webgl2: false, software: false, renderer: '' };
function _detectWebGL() {
    var caps = { ok: false, webgl2: false, software: false, renderer: '' };
    var c = null;
    try {
        c = document.createElement('canvas');
        var gl = c.getContext('webgl2', { antialias: false, failIfMajorPerformanceCaveat: false });
        if (gl) {
            caps.ok = true;
            caps.webgl2 = true;
        } else {
            gl = c.getContext('webgl', { antialias: false, failIfMajorPerformanceCaveat: false })
              || c.getContext('experimental-webgl', { antialias: false, failIfMajorPerformanceCaveat: false });
            if (gl) caps.ok = true;
        }
        if (gl) {
            try {
                var dbg = gl.getExtension('WEBGL_debug_renderer_info');
                if (dbg) caps.renderer = String(gl.getParameter(dbg.UNMASKED_RENDERER_WEBGL) || '');
                if (!caps.renderer) caps.renderer = String(gl.getParameter(gl.RENDERER) || '');
            } catch (_er) {}
            caps.software = /swiftshader|llvmpipe|softpipe|software|basic render driver|mesa offscreen|angle.*warp/i.test(caps.renderer);
            try {
                var lose = gl.getExtension('WEBGL_lose_context');
                if (lose && typeof lose.loseContext === 'function') lose.loseContext();
            } catch (_el) {}
        }
    } catch (_e) {}
    return caps;
}
function _surfaceParams(stype, op, colorTheme) {
    var isGauss = stype !== 'molecular';
    var lowGpu = !!(_glCaps && (_glCaps.software || !_glCaps.webgl2));
    var gaussRes = lowGpu ? 1.5 : (_totalPolymerRes > 4500 ? 1.5 : (_totalPolymerRes > 2000 ? 1.25 : 1.0));
    var wantIgnoreLight = ((_renderCfg && _renderCfg.style) || 'illustrative') === 'illustrative';
    var mat = { metalness: 0, roughness: 1, bumpiness: 0 };
    return {
        type: {
            name: isGauss ? 'gaussian-surface' : 'molecular-surface',
            params: isGauss
                ? (lowGpu
                    ? { alpha: op, ignoreHydrogens: true, ignoreLight: wantIgnoreLight, material: mat, resolution: 1.5, smoothness: 1.5, floodfill: 'off', tryUseGpu: false }
                    : { alpha: op, ignoreHydrogens: true, ignoreLight: wantIgnoreLight, material: mat, resolution: gaussRes, smoothness: 1.5, floodfill: 'off', tryUseGpu: true })
                : { alpha: op, ignoreHydrogens: true, ignoreLight: wantIgnoreLight, material: mat }
        },
        colorTheme: _cloneColorTheme(colorTheme),
        sizeTheme: { name: 'physical', params: { scale: 1 } }
    };
}
function _applyFastColorUpdate(fastColor, updSurf, updFocus, myGen, skipSurface) {
    if (updSurf) _lastSurfCfg = updSurf;
    var activeCfg = updSurf || _lastSurfCfg || { chains: [], opacity: 1, keepCartoon: false, type: 'gaussian', colorMode: 'match' };
    _surfChain = _surfChain.then(async function() {
        var pl = _viewer && _viewer.plugin;
        var state = pl && pl.state && pl.state.data;
        if (!state || !state.cells || !fastColor || !fastColor.chains) return;
        if (!Object.keys(_chainCells).length) _chainCells = _indexChainCells(state);
        var visibleSet = new Set(Object.keys(fastColor.chains));
        _hiddenByToggle.clear();
        var allCh = Object.keys(_chainCells);
        for (var hi = 0; hi < allCh.length; hi++) {
            if (!visibleSet.has(allCh[hi])) _hiddenByToggle.add(allCh[hi]);
        }
        var wantSet = new Set(Array.isArray(activeCfg.chains) ? activeCfg.chains : []);
        var stype = activeCfg.type === 'molecular' ? 'molecular' : 'gaussian';
        var op = Math.max(0.2, Math.min(1, Number(activeCfg.opacity) || 1));
        var keepCartoon = !!activeCfg.keepCartoon;
        var wantIgnoreLight = ((_renderCfg && _renderCfg.style) || 'illustrative') === 'illustrative';
        var ub = state.build();
        var nUpdates = 0;
        var updatedCarts = [];
        var updatedSurfs = [];
        for (var ch of visibleSet) {
            var entry = _chainCells[ch];
            if (!entry || !state.cells.has(entry.cartRef)) continue;
            var spec = fastColor.chains[ch];
            var nextSig = spec.sig || '';
            var cartTheme = entry.logicalColorTheme;
            if (nextSig !== entry.logicalColorSig) {
                cartTheme = _makeChainColorTheme(spec);
                if (cartTheme) {
                    nUpdates++;
                    ub.to(entry.cartRef).update(function(ct) {
                        return function(old) { return Object.assign({}, old, { colorTheme: ct }); };
                    }(cartTheme));
                    updatedCarts.push({ entry: entry, theme: cartTheme, sig: nextSig });
                }
            }
            if (!skipSurface && wantSet.has(ch)) {
                var sKey = ch + '|' + stype;
                var rec = _surfReps.get(sKey);
                if (rec && state.cells.has(rec.ref)) {
                    var fakeEntry = { logicalColorTheme: cartTheme, logicalColorSig: nextSig, cartCell: entry.cartCell };
                    var surfCol = _surfaceLogicalColor(ch, activeCfg, fakeEntry);
                    var needAlpha = Math.abs((rec.alpha == null ? 1 : rec.alpha) - op) > 0.004;
                    var needColor = !!(surfCol.theme && surfCol.sig && surfCol.sig !== rec.colorSig);
                    var needLight = rec.ignoreLight !== wantIgnoreLight;
                    if (needAlpha || needColor || needLight) {
                        nUpdates++;
                        ub.to(rec.ref).update(function(sTheme, nA, nC, nL) {
                            return function(old) {
                                var nextType = old.type;
                                if ((nA || nL) && old.type) {
                                    var patch = {};
                                    if (nA) patch.alpha = op;
                                    if (nL) patch.ignoreLight = wantIgnoreLight;
                                    nextType = Object.assign({}, old.type, {
                                        params: Object.assign({}, old.type.params || {}, patch)
                                    });
                                }
                                return Object.assign({}, old, {
                                    type: nextType,
                                    colorTheme: nC && sTheme ? sTheme : old.colorTheme
                                });
                            };
                        }(surfCol.theme, needAlpha, needColor, needLight));
                        updatedSurfs.push({ rec: rec, alpha: op, sig: surfCol.sig, needAlpha: needAlpha, needColor: needColor, needLight: needLight });
                    }
                }
            }
        }
        if (nUpdates > 0) {
            await ub.commit({ revertOnError: false });
            for (var ci = 0; ci < updatedCarts.length; ci++) {
                updatedCarts[ci].entry.logicalColorTheme = updatedCarts[ci].theme;
                updatedCarts[ci].entry.logicalColorSig = updatedCarts[ci].sig;
            }
            for (var si = 0; si < updatedSurfs.length; si++) {
                var ds = updatedSurfs[si];
                if (ds.needAlpha) ds.rec.alpha = ds.alpha;
                if (ds.needColor) ds.rec.colorSig = ds.sig;
                if (ds.needLight) ds.rec.ignoreLight = wantIgnoreLight;
            }
        }
        if (!skipSurface) {
            for (var ch2 of Object.keys(_chainCells)) {
                var e2 = _chainCells[ch2];
                if (!e2 || !state.cells.has(e2.cartRef)) continue;
                var isHid = _hiddenByToggle.has(ch2);
                state.updateCellState(e2.cartRef, { isHidden: isHid || (wantSet.has(ch2) && !keepCartoon) });
            }
            for (var sEntry of _surfReps.entries()) {
                var sk = sEntry[0], sr = sEntry[1];
                if (!state.cells.has(sr.ref)) { _surfReps.delete(sk); continue; }
                var bar = sk.indexOf('|');
                var sc = sk.slice(0, bar), st = sk.slice(bar + 1);
                var showSurf = !_hiddenByToggle.has(sc) && st === stype && wantSet.has(sc);
                state.updateCellState(sr.ref, { isHidden: !showSurf });
            }
            await _applyIllustrativeStyle(_viewer, false);
        }
        if (!skipSurface) _perfCounters.fastColorCount++;
        if (updFocus && updFocus.length && myGen === _camGen) _focusOnSpans(updFocus, 180);
    }).catch(function(err) {
        console.warn('Fast color update failed:', err);
    });
    return _surfChain;
}
function _applyIncrementalSurface(cfg, forceReindex) {
    if (cfg) _lastSurfCfg = cfg;
    var activeCfg = cfg || _lastSurfCfg || { chains: [], opacity: 1, keepCartoon: false, type: 'gaussian', colorMode: 'match' };
    var wantIgnoreLight = ((_renderCfg && _renderCfg.style) || 'illustrative') === 'illustrative';
    _surfChain = _surfChain.then(async function() {
        var pl = _viewer && _viewer.plugin;
        var state = pl && pl.state && pl.state.data;
        if (!state || !state.cells) return;
        if (forceReindex || !Object.keys(_chainCells).length) {
            _chainCells = _indexChainCells(state);
            for (var kv of [..._surfReps.entries()]) {
                var r0 = kv[1];
                var ch0 = kv[0].split('|')[0];
                var curEntry = _chainCells[ch0];
                if (!r0 || !state.cells.has(r0.ref) || !curEntry || curEntry.compRef !== r0.compRef) {
                    _surfReps.delete(kv[0]);
                }
            }
        }
        var wantSet = new Set(Array.isArray(activeCfg.chains) ? activeCfg.chains : []);
        var stype = activeCfg.type === 'molecular' ? 'molecular' : 'gaussian';
        var op = Math.max(0.2, Math.min(1, Number(activeCfg.opacity) || 1));
        var keepCartoon = !!activeCfg.keepCartoon;
        // 1) Toggle cartoon visibility directly (instant, zero geometry rebuild)
        for (var ch of Object.keys(_chainCells)) {
            var entry = _chainCells[ch];
            if (!entry || !state.cells.has(entry.cartRef)) continue;
            var hideCart = _hiddenByToggle.has(ch) || (wantSet.has(ch) && !keepCartoon);
            state.updateCellState(entry.cartRef, { isHidden: hideCart });
        }
        // 2) Hide deselected/other-type/toggled-off cached surfaces, and collect opacity/color/lighting updates
        var toUpdate = [];
        for (var entry2 of _surfReps.entries()) {
            var key = entry2[0];
            var rec = entry2[1];
            var bar = key.indexOf('|');
            var sCh = key.slice(0, bar);
            var sType = key.slice(bar + 1);
            if (!state.cells.has(rec.ref)) { _surfReps.delete(key); continue; }
            if (_hiddenByToggle.has(sCh) || sType !== stype || !wantSet.has(sCh)) {
                state.updateCellState(rec.ref, { isHidden: true });
                continue;
            }
            var ce = _chainCells[sCh];
            var surfCol = ce ? _surfaceLogicalColor(sCh, activeCfg, ce) : { theme: null, sig: rec.colorSig };
            var targetTheme = surfCol.theme;
            var newSig = surfCol.sig || rec.colorSig;
            var needAlpha = Math.abs((rec.alpha == null ? 1 : rec.alpha) - op) > 0.004;
            var needColor = !!(targetTheme && newSig && newSig !== rec.colorSig);
            var needLight = rec.ignoreLight !== wantIgnoreLight;
            if (needAlpha || needColor || needLight) {
                toUpdate.push({ key: key, rec: rec, targetTheme: targetTheme, needAlpha: needAlpha, needColor: needColor, needLight: needLight, newSig: newSig });
            }
            state.updateCellState(rec.ref, { isHidden: false });
        }
        if (toUpdate.length) {
            var ub = state.build();
            for (var ui = 0; ui < toUpdate.length; ui++) {
                var uItem = toUpdate[ui];
                ub.to(uItem.rec.ref).update(function(item) {
                    return function(old) {
                        var nextType = old.type;
                        if ((item.needAlpha || item.needLight) && old.type) {
                            var patch = {};
                            if (item.needAlpha) patch.alpha = op;
                            if (item.needLight) patch.ignoreLight = wantIgnoreLight;
                            nextType = Object.assign({}, old.type, {
                                params: Object.assign({}, old.type.params || {}, patch)
                            });
                        }
                        var nextColor = item.needColor && item.targetTheme ? item.targetTheme : old.colorTheme;
                        return Object.assign({}, old, { type: nextType, colorTheme: nextColor });
                    };
                }(uItem));
            }
            await ub.commit({ revertOnError: false });
            for (var ui2 = 0; ui2 < toUpdate.length; ui2++) {
                var done = toUpdate[ui2];
                if (done.needAlpha) done.rec.alpha = op;
                if (done.needColor) done.rec.colorSig = done.newSig;
                if (done.needLight) done.rec.ignoreLight = wantIgnoreLight;
                state.updateCellState(done.rec.ref, { isHidden: false });
            }
        }
        // 3) Build ONLY newly requested visible chain surfaces in a single transaction
        var toBuild = [];
        for (var wCh of wantSet) {
            if (_hiddenByToggle.has(wCh)) continue;
            var bKey = wCh + '|' + stype;
            if (_surfReps.has(bKey)) continue;
            var be = _chainCells[wCh];
            if (!be || !state.cells.has(be.compRef) || !state.cells.has(be.cartRef)) continue;
            toBuild.push({ ch: wCh, key: bKey, entry: be });
        }
        if (toBuild.length) {
            var bb = state.build();
            var created = [];
            for (var bi = 0; bi < toBuild.length; bi++) {
                var itemB = toBuild[bi];
                var bCol = _surfaceLogicalColor(itemB.ch, activeCfg, itemB.entry);
                var selB = bb.to(itemB.entry.compRef).apply(
                    itemB.entry.cartCell.transform.transformer,
                    _surfaceParams(stype, op, bCol.theme)
                );
                created.push({ key: itemB.key, ref: selB.ref, compRef: itemB.entry.compRef, alpha: op, colorSig: bCol.sig, ignoreLight: wantIgnoreLight });
            }
            await bb.commit({ revertOnError: false });
            var builtNow = 0;
            for (var ci = 0; ci < created.length; ci++) {
                var cr = created[ci];
                if (state.cells.has(cr.ref)) {
                    _surfReps.set(cr.key, { ref: cr.ref, compRef: cr.compRef, alpha: cr.alpha, colorSig: cr.colorSig, ignoreLight: cr.ignoreLight });
                    builtNow++;
                }
            }
            _perfCounters.surfaceBuildCount += builtNow;
        }
        await _applyIllustrativeStyle(_viewer, false);
    }).catch(function(err) {
        console.warn('Incremental surface update failed:', err);
    });
    return _surfChain;
}
// The structure arrives as a blob URL, which Mol*'s structure panel would show as its name: once a load has built the
// download cell, its displayed label is replaced with the name the page sent (e.g. "HGTX × Akt, rank 1"). Only the shown label
// changes (cell.obj.label): updating the transform's params instead would make Mol* rebuild the structure and every
// representation under it, a second full load on each structure or color change.
var _structLabel = '', _relabelT = 0, _lastWH = '', _ctlTouched = false;
function _syncLayoutCtl() {
    try {
        var pl = _viewer && _viewer.plugin;
        var on = !!(pl && pl.layout && pl.layout.state && pl.layout.state.showControls);
        var prev = document.body.classList.contains('livia-ctl');
        document.body.classList.toggle('livia-ctl', on);
        if (on !== prev) {
            requestAnimationFrame(function() {
                try { if (pl && pl.canvas3d) pl.canvas3d.handleResize(); } catch(_er) {}
            });
        }
    } catch(_el) {}
}
function _restoreCtl(keep) {
    try {
        var pl = _viewer && _viewer.plugin;
        if (pl && pl.layout && pl.layout.state && !!pl.layout.state.showControls !== !!keep) {
            pl.layout.setProps({ showControls: !!keep });
        }
    } catch(_ec) {}
    _syncLayoutCtl();
}
function _relabelSoon() {   // debounced: the selection cells have no label yet when they are created
    clearTimeout(_relabelT);
    _relabelT = setTimeout(function() {
        try {
            if (!_viewer || !_viewer.plugin) return;
            var pl = _viewer.plugin, st = pl.state.data, nth = {}, changed = [];
            st.cells.forEach(function(cell) {
                var t = cell.transform, pr = t && t.params, o = cell.obj, u = pr && pr.url && (typeof pr.url === 'string' ? pr.url : pr.url.url);
                if (!o) return;
                if (_structLabel && typeof u === 'string' && u.indexOf('blob:') === 0 && o.label !== _structLabel) { o.label = _structLabel; changed.push(cell); }
                // a highlighted residue set reads "Custom Selection: [{label_asym_id: …}]": named by its chain instead
                var m = typeof o.label === 'string' && o.label.indexOf('Custom Selection') === 0 && /label_asym_id: "([^"]+)"/.exec(o.label);
                if (m) { nth[m[1]] = (nth[m[1]] || 0) + 1; o.label = 'Chain ' + m[1] + ', set ' + nth[m[1]]; changed.push(cell); }
            });
            changed.forEach(function(cell) { try { st.events.cell.stateUpdated.next({ state: st, ref: cell.transform.ref, cell: cell }); } catch (_e) {} });   // the panel redraws the names
        } catch (_e) {}
    }, 300);
}

function _setLoadingSource(label) {
    var el = document.getElementById('loading-source');
    if (el) el.textContent = 'Source: ' + label;
}
function _hideLoading() {
    var l = document.getElementById('loading-overlay');
    if (l) l.style.display = 'none';
}
function _showError(msg) {
    _hideLoading();
    var e = document.getElementById('error-overlay');
    if (e) {
        var t = e.querySelector('.error-text');
        if (t) t.textContent = msg || 'Could not load 3D viewer.';
        e.style.display = 'flex';
    }
    _postToParent({ type: 'molstarFailed' });
}

function _loadMolstarLib(idx) {
    if (idx >= MOLSTAR_SOURCES.length) { _showError(); return; }
    var src = MOLSTAR_SOURCES[idx];
    _setLoadingSource(src.label);
    var done = false;
    var link = document.createElement('link');
    link.rel = 'stylesheet'; link.type = 'text/css'; link.href = src.css;
    document.head.appendChild(link);
    var s = document.createElement('script');
    s.src = src.js;
    var timer = setTimeout(function() {
        if (done) return;
        done = true;
        console.warn('Mol* source timed out:', src.label, src.js);
        try { link.remove(); s.remove(); } catch(_) {}
        _loadMolstarLib(idx + 1);
    }, src.label === 'self-host' ? 20000 : 8000);
    s.onload = function() {
        if (done) return;
        done = true;
        clearTimeout(timer);
        init().catch(function(e) { console.error('Mol* init error:', e); _showError(); });
    };
    s.onerror = function() {
        if (done) return;
        done = true;
        clearTimeout(timer);
        console.warn('Mol* source failed:', src.label, src.js);
        try { link.remove(); s.remove(); } catch(_) {}
        _loadMolstarLib(idx + 1);
    };
    document.head.appendChild(s);
}
function _bootMolstar() {
    if (window.parent && window.parent !== window && SELF_HOST_BASE.indexOf('file:') !== 0) {
        _setLoadingSource('cache / CDN');
        var settled = false;
        var fallback = function() {
            if (settled) return;
            settled = true;
            clearTimeout(bt);
            window.removeEventListener('message', onLib);
            _loadMolstarLib(0);
        };
        var onLib = function(ev) {
            if (settled || !ev.data || ev.data.type !== 'molstarLibBundle' || ev.source !== window.parent) return;
            settled = true;
            clearTimeout(bt);
            window.removeEventListener('message', onLib);
            if (!ev.data.ok || !ev.data.jsText || !ev.data.cssText) { _loadMolstarLib(0); return; }
            _setLoadingSource(ev.data.label || 'cached');
            try {
                var stEl = document.createElement('style');
                stEl.textContent = ev.data.cssText;
                document.head.appendChild(stEl);
                var scEl = document.createElement('script');
                scEl.textContent = ev.data.jsText;
                document.head.appendChild(scEl);
                if (typeof molstar !== 'undefined' && molstar.Viewer) {
                    init().catch(function(e) { console.error('Mol* init error:', e); _loadMolstarLib(0); });
                    return;
                }
            } catch (eb) {
                console.warn('Cached Mol* inline boot failed:', eb);
            }
            _loadMolstarLib(0);
        };
        window.addEventListener('message', onLib);
        var bt = setTimeout(fallback, 9000);
        _postToParent({ type: 'molstarWantLib', base: SELF_HOST_BASE });
        return;
    }
    _loadMolstarLib(0);
}

// Apply Mol*'s "Illustrative" style preset (matches the UI's Apply Style → Illustrative button)
// Equivalent to: ignoreLight on components + outline + occlusion + shadow off
async function _applyIllustrativeStyle(viewer, force) {
    try {
        var plugin = viewer.plugin;
        var style = (_renderCfg && _renderCfg.style) || 'illustrative';
        var ortho = !!(_renderCfg && _renderCfg.ortho);
        var wantOutline = style !== 'soft3d';
        var wantIgnoreLight = style === 'illustrative';
        var lowGpu = !!(_glCaps && (_glCaps.software || !_glCaps.webgl2));
        var activeSurfCount = 0;
        if (_lastSurfCfg && Array.isArray(_lastSurfCfg.chains)) {
            for (var si = 0; si < _lastSurfCfg.chains.length; si++) {
                if (!_hiddenByToggle.has(_lastSurfCfg.chains[si])) activeSurfCount++;
            }
        }
        var heavyScene = !lowGpu && (_totalPolymerRes > 3000 || activeSurfCount >= 6);
        var styleSig = style + '|' + (ortho ? 1 : 0) + '|' + (lowGpu ? 1 : 0) + '|' + (heavyScene ? 1 : 0);
        if (!force && styleSig === _lastStyleSig && _lastIgnoreLight === wantIgnoreLight) return;
        var c3d = plugin.canvas3d;
        if (c3d && (force || styleSig !== _lastStyleSig)) {
            var pp = c3d.props.postprocessing || {};
            var clip = (c3d.props && c3d.props.cameraClipping) || {};
            var camProps = (c3d.props && c3d.props.camera) || {};
            var occSamples = heavyScene ? 16 : 32;
            var occRes = heavyScene ? 0.5 : 1;
            var baseOcc = (pp.occlusion && pp.occlusion.name === 'on')
                ? Object.assign({}, pp.occlusion.params, { samples: occSamples, resolutionScale: occRes })
                : { multiScale: { name: 'off', params: {} }, radius: 5, bias: 0.8, blurKernelSize: 15, blurDepthBias: 0.5, samples: occSamples, resolutionScale: occRes, color: 0x000000, transparentThreshold: 0.4 };
            c3d.setProps({
                cameraClipping: Object.assign({}, clip, { radius: 0 }),
                camera: Object.assign({}, camProps, { mode: ortho ? 'orthographic' : 'perspective' }),
                postprocessing: {
                    outline: wantOutline
                        ? {
                            name: 'on',
                            params: (pp.outline && pp.outline.name === 'on') ? pp.outline.params
                                  : { scale: 1, color: 0x000000, threshold: 0.33, includeTransparent: true }
                        }
                        : { name: 'off', params: {} },
                    occlusion: lowGpu
                        ? { name: 'off', params: {} }
                        : { name: 'on', params: baseOcc },
                    shadow: { name: 'off', params: {} }
                }
            });
        }
        if ((force || _lastIgnoreLight !== wantIgnoreLight) && plugin.managers && plugin.managers.structure && plugin.managers.structure.component) {
            var compMgr = plugin.managers.structure.component;
            await compMgr.setOptions(Object.assign({}, compMgr.state.options, { ignoreLight: wantIgnoreLight }));
        }
        _lastStyleSig = styleSig;
        _lastIgnoreLight = wantIgnoreLight;
    } catch(e) { console.warn('Render style error:', e); }
}

// Inject a camera node into an MVS document with the current viewer camera, so
// loadMvsData renders with the user's existing view rather than auto-fitting.
function _injectCurrentCameraIntoMvs(mvsStr) {
    try {
        var c3d = _viewer && _viewer.plugin && _viewer.plugin.canvas3d;
        var cs = c3d && c3d.camera && c3d.camera.state;
        if (!cs || !cs.position || !cs.target || !cs.up) return mvsStr;
        var camNode = {
            kind: 'camera',
            params: {
                target:   [Number(cs.target[0]),   Number(cs.target[1]),   Number(cs.target[2])],
                position: [Number(cs.position[0]), Number(cs.position[1]), Number(cs.position[2])],
                up:       [Number(cs.up[0]),       Number(cs.up[1]),       Number(cs.up[2])],
            }
        };
        var obj = JSON.parse(mvsStr);
        if (!obj.root || !Array.isArray(obj.root.children)) return mvsStr;
        // Strip any existing camera nodes, then insert ours immediately after canvas (or at front)
        obj.root.children = obj.root.children.filter(function(c) { return c.kind !== 'camera'; });
        var insertAt = 0;
        for (var i = 0; i < obj.root.children.length; i++) {
            if (obj.root.children[i].kind === 'canvas') { insertAt = i + 1; break; }
        }
        obj.root.children.splice(insertAt, 0, camNode);
        return JSON.stringify(obj);
    } catch (_e) { return mvsStr; }
}

var _camGen = 0;
var _cameraSettled = false;
var _drawPauseCount = 0;
function _pauseDraw() {
    var c3d = _viewer && _viewer.plugin && _viewer.plugin.canvas3d;
    if (!c3d || typeof c3d.pause !== 'function' || typeof c3d.resume !== 'function') return false;
    try { if (++_drawPauseCount === 1) c3d.pause(true); return true; } catch(_e) { _drawPauseCount = Math.max(0, _drawPauseCount - 1); return false; }
}
function _resumeDraw() {
    if (_drawPauseCount <= 0) return;
    _drawPauseCount--;
    if (_drawPauseCount === 0) {
        try { var c3d = _viewer && _viewer.plugin && _viewer.plugin.canvas3d; if (c3d && typeof c3d.resume === 'function') c3d.resume(); } catch(_e) {}
    }
}
function _isCameraValid(cs) {
    if (!cs || !cs.position || !cs.target || !cs.up) return false;
    var dx = Number(cs.position[0]) - Number(cs.target[0]);
    var dy = Number(cs.position[1]) - Number(cs.target[1]);
    var dz = Number(cs.position[2]) - Number(cs.target[2]);
    var dist = Math.sqrt(dx * dx + dy * dy + dz * dz);
    if (!isFinite(dist) || dist < 1e-2) return false;
    if (cs.radius != null && (!isFinite(Number(cs.radius)) || Number(cs.radius) <= 0)) return false;
    return true;
}
function _fitCameraInstant(gen) {
    if (gen != null && gen !== _camGen) return;
    if (!_viewer || !_viewer.plugin) return;
    try {
        var pl = _viewer.plugin;
        var c3d = pl.canvas3d;
        var wh = window.innerWidth + 'x' + window.innerHeight;
        if (c3d && typeof c3d.handleResize === 'function' && (wh !== _lastWH || !_cameraSettled)) {
            c3d.handleResize();
            _lastWH = wh;
        }
        _pinNoClipping();
        if (c3d && typeof c3d.requestCameraReset === 'function') c3d.requestCameraReset({ durationMs: 0 });
        else if (pl.managers && pl.managers.camera && typeof pl.managers.camera.reset === 'function') pl.managers.camera.reset(undefined, 0);
        if (window.innerWidth > 0 && window.innerHeight > 0) _cameraSettled = true;
    } catch (_efi) {}
}
function _pinNoClipping() {
    try {
        var c3d = _viewer && _viewer.plugin && _viewer.plugin.canvas3d;
        if (c3d && c3d.props) {
            var clip = c3d.props.cameraClipping || {};
            if (clip.radius !== 0) c3d.setProps({ cameraClipping: Object.assign({}, clip, { radius: 0 }) });
        }
    } catch (_ec) {}
}
var _focusCoordCache = { text: null, fmt: null, map: null };
function _getFocusAtomIndex(text, format) {
    if (_focusCoordCache.text === text && _focusCoordCache.fmt === format && _focusCoordCache.map) {
        return _focusCoordCache.map;
    }
    var byCh = Object.create(null);
    var addPt = function(ch, rn, x, y, z) {
        if (!ch || !isFinite(rn)) return;
        var m = byCh[ch];
        if (!m) { m = Object.create(null); byCh[ch] = m; }
        var arr = m[rn];
        if (!arr) { arr = []; m[rn] = arr; }
        arr.push(x, y, z);
    };
    var isCif = format === 'mmcif' || format === 'cif' || text.indexOf('_atom_site.') >= 0;
    var lines = text.split('\\n');
    if (!isCif) {
        for (var k = 0; k < lines.length; k++) {
            var ln = lines[k];
            if (ln.length < 54) continue;
            if (ln.indexOf('ATOM') !== 0 && ln.indexOf('HETATM') !== 0) continue;
            var ch = ln.substring(21, 22).trim() || 'A';
            var rn = parseInt(ln.substring(22, 26).trim(), 10);
            var x = parseFloat(ln.substring(30, 38)), y = parseFloat(ln.substring(38, 46)), z = parseFloat(ln.substring(46, 54));
            if (isFinite(x) && isFinite(y) && isFinite(z)) addPt(ch, rn, x, y, z);
        }
    } else {
        var inA = false, cols = [], ix = null;
        for (var k2 = 0; k2 < lines.length; k2++) {
            var ln2 = lines[k2];
            if (ln2.indexOf('_atom_site.') === 0) { inA = true; cols.push(ln2.trim().split('.')[1]); ix = null; continue; }
            if (!inA || ln2.charAt(0) === '#' || !ln2.trim()) continue;
            if (ln2.indexOf('loop_') === 0 || ln2.charAt(0) === '_') { inA = false; continue; }
            if (!ix) ix = {
                ch: cols.indexOf('label_asym_id'), ach: cols.indexOf('auth_asym_id'),
                rn: cols.indexOf('label_seq_id'), arn: cols.indexOf('auth_seq_id'),
                x: cols.indexOf('Cartn_x'), y: cols.indexOf('Cartn_y'), z: cols.indexOf('Cartn_z')
            };
            var p = ln2.trim().split(/\\s+/);
            if (p.length < cols.length) continue;
            var x2 = parseFloat(p[ix.x]), y2 = parseFloat(p[ix.y]), z2 = parseFloat(p[ix.z]);
            if (!isFinite(x2) || !isFinite(y2) || !isFinite(z2)) continue;
            var ch2 = ix.ch >= 0 ? p[ix.ch] : (ix.ach >= 0 ? p[ix.ach] : 'A');
            var rn2 = parseInt(ix.rn >= 0 ? p[ix.rn] : (ix.arn >= 0 ? p[ix.arn] : ''), 10);
            addPt(ch2, rn2, x2, y2, z2);
            var ach2 = ix.ach >= 0 ? p[ix.ach] : '', arn2 = parseInt(ix.arn >= 0 ? p[ix.arn] : '', 10);
            if (ach2 && (ach2 !== ch2 || arn2 !== rn2)) addPt(ach2, arn2, x2, y2, z2);
        }
    }
    _focusCoordCache = { text: text, fmt: format, map: byCh };
    return byCh;
}
function _computeFocusSphere(text, format, spans) {
    if (!text || !spans || !spans.length) return null;
    var atomIdx = _getFocusAtomIndex(text, format);
    var pts = [];
    for (var i = 0; i < spans.length; i++) {
        var sp = spans[i];
        if (!sp || !sp.chain || !(sp.start > 0)) continue;
        var chMap = atomIdx[String(sp.chain)];
        if (!chMap) continue;
        var a = +sp.start, b = +(sp.end || sp.start);
        if (a > b) { var t = a; a = b; b = t; }
        for (var rn = a; rn <= b; rn++) {
            var arr = chMap[rn];
            if (!arr) continue;
            for (var j = 0; j < arr.length; j += 3) pts.push([arr[j], arr[j + 1], arr[j + 2]]);
        }
    }
    if (!pts.length) return null;
    var cx = 0, cy = 0, cz = 0;
    for (var m = 0; m < pts.length; m++) { cx += pts[m][0]; cy += pts[m][1]; cz += pts[m][2]; }
    cx /= pts.length; cy /= pts.length; cz /= pts.length;
    var r2 = 0;
    for (var n = 0; n < pts.length; n++) {
        var dx = pts[n][0] - cx, dy = pts[n][1] - cy, dz = pts[n][2] - cz;
        var d2 = dx * dx + dy * dy + dz * dz;
        if (d2 > r2) r2 = d2;
    }
    return { center: [cx, cy, cz], radius: Math.max(Math.sqrt(r2) + 10, 18) };
}
function _focusOnSpans(spans, dur) {
    if (!_ready || !_viewer || !spans || !spans.length) return;
    try {
        var pl = _viewer.plugin;
        if (pl && pl.managers && pl.managers.structure && pl.managers.structure.focus) {
            pl.managers.structure.focus.clear();
        }
        _pinNoClipping();
        var sph = _computeFocusSphere(structData, fmt, spans);
        if (sph && pl && pl.managers && pl.managers.camera && typeof pl.managers.camera.focusSphere === 'function') {
            pl.managers.camera.focusSphere(sph, { durationMs: dur == null ? 250 : dur });
            setTimeout(_pinNoClipping, 60);
            setTimeout(_pinNoClipping, 300);
        }
    } catch (_ef) {}
}
function _resetCameraNow() {
    if (!_ready || !_viewer) return;
    try {
        var pl = _viewer.plugin;
        if (pl && pl.managers && pl.managers.structure && pl.managers.structure.focus) pl.managers.structure.focus.clear();
        _pinNoClipping();
        var c3d = pl && pl.canvas3d;
        if (c3d && typeof c3d.requestCameraReset === 'function') c3d.requestCameraReset({ durationMs: 250 });
        else if (pl && pl.managers && pl.managers.camera && typeof pl.managers.camera.reset === 'function') pl.managers.camera.reset(undefined, 250);
    } catch (_er) {}
}

// Listen for parent postMessage: structure swap (warm-up pattern) + color update
window.addEventListener('message', function(ev) {
    if (ev.source !== window.parent) return;
    if (PARENT_ORIGIN !== '*' && ev.origin && ev.origin !== 'null' && ev.origin !== PARENT_ORIGIN) return;
    if (!ev.data || typeof ev.data !== 'object') return;
    if (ev.data.type === 'setMonoControls') {
        if (!_ready || !_viewer || !_viewer.plugin) return;
        try {
            var plM = _viewer.plugin;
            var syncMono = function() {
                try { document.body.classList.toggle('mono-ctl', !!(plM.layout && plM.layout.state && plM.layout.state.showControls)); } catch (_em) {}
            };
            plM.layout.setProps({ showControls: !!ev.data.show });
            if (!window.__liviaMonoCtlSub) {
                window.__liviaMonoCtlSub = true;
                plM.layout.events.updated.subscribe(syncMono);
            }
            syncMono();
        } catch (_em2) {}
        return;
    }
    if (ev.data.type === 'resizeAndResetCamera' || ev.data.type === 'fitCamera') {
        if (!_ready || !_viewer || !_viewer.plugin) return;
        try {
            var plF = _viewer.plugin;
            if (plF.canvas3d && typeof plF.canvas3d.handleResize === 'function') {
                plF.canvas3d.handleResize();
                _lastWH = window.innerWidth + 'x' + window.innerHeight;
            }
            _pinNoClipping();
            if (ev.data.resetCamera !== false) {
                var fitGen = ++_camGen;
                _fitCameraInstant(fitGen);
                requestAnimationFrame(function() { _fitCameraInstant(fitGen); });
                setTimeout(function() { _fitCameraInstant(fitGen); }, 120);
            }
        } catch (_ef2) {}
        return;
    }
    if (ev.data.type === 'highlightResidue') {
        if (!_ready || !_viewer || typeof _viewer.structureInteractivity !== 'function') return;
        try {
            _viewer.structureInteractivity({ action: 'highlight' });
            if (Array.isArray(ev.data.spans) && ev.data.spans.length) {
                var els = [];
                for (var si = 0; si < ev.data.spans.length; si++) {
                    var sp = ev.data.spans[si];
                    if (sp && sp.chain && sp.start > 0) {
                        els.push({ label_asym_id: String(sp.chain), beg_label_seq_id: +sp.start, end_label_seq_id: +(sp.end || sp.start) });
                    }
                }
                if (els.length) {
                    _viewer.structureInteractivity({
                        action: 'highlight',
                        elements: els.length === 1 ? els[0] : els
                    });
                }
            } else if (ev.data.chain && ev.data.seqId > 0) {
                _viewer.structureInteractivity({
                    action: 'highlight',
                    elements: { label_asym_id: String(ev.data.chain), beg_label_seq_id: +ev.data.seqId, end_label_seq_id: +(ev.data.endSeqId || ev.data.seqId) }
                });
            }
        } catch (_eh) {}
        return;
    }
    if (ev.data.type === 'focusResidue') {
        if (!ev.data.chain || !(ev.data.seqId > 0)) return;
        _camGen++;
        _focusOnSpans([{ chain: String(ev.data.chain), start: +ev.data.seqId, end: +(ev.data.endSeqId || ev.data.seqId) }], 250);
        return;
    }
    if (ev.data.type === 'focusSpans') {
        _camGen++;
        _focusOnSpans(ev.data.spans, 250);
        return;
    }
    if (ev.data.type === 'resetCamera') {
        _camGen++;
        _resetCameraNow();
        return;
    }
    if (ev.data.type === 'downloadPng') {
        var reqId = ev.data.reqId || 0;
        var fn = String(ev.data.filename || 'livia_3d_structure.png').replace(/[^\\w.-]+/g, '_');
        if (!/\\.png$/i.test(fn)) fn += '.png';
        if (!_ready || !_viewer) {
            try { parent.postMessage({ type: 'molstarPngResult', reqId: reqId, ok: false, filename: fn, error: !_viewer ? '3D viewer unavailable (WebGL required).' : '3D structure is still loading.' }, '*'); } catch (_e0) {}
            return;
        }
        (async function() {
            try {
                var uri = '';
                var sh = _viewer.plugin && _viewer.plugin.helpers && _viewer.plugin.helpers.viewportScreenshot;
                if (sh) {
                    var cur = sh.behaviors.values.value;
                    sh.behaviors.values.next(Object.assign({}, cur, { transparent: true }));
                    if (typeof sh.getImageDataUri === 'function') uri = await sh.getImageDataUri();
                }
                if (!uri) {
                    var cv = document.querySelector('canvas');
                    if (cv && cv.width > 0 && cv.height > 0) uri = cv.toDataURL('image/png');
                }
                if (uri && uri.indexOf('data:image/png') === 0 && uri.length > 64) {
                    parent.postMessage({ type: 'molstarPngResult', reqId: reqId, ok: true, filename: fn, dataUri: uri }, '*');
                } else {
                    parent.postMessage({ type: 'molstarPngResult', reqId: reqId, ok: false, filename: fn, error: 'Could not capture 3D canvas (WebGL context unavailable).' }, '*');
                }
            } catch (_ep) {
                try { parent.postMessage({ type: 'molstarPngResult', reqId: reqId, ok: false, filename: fn, error: (_ep && _ep.message) || '3D PNG capture failed.' }, '*'); } catch (_e1) {}
            }
        })();
        return;
    }
    if (ev.data.type === 'updateRenderStyle') {
        if (ev.data.renderStyle) _renderCfg = ev.data.renderStyle;
        if (!_ready || !_viewer) return;
        _applyIllustrativeStyle(_viewer).then(function() {
            if (_lastSurfCfg) _applyIncrementalSurface(_lastSurfCfg, false);
        });
        return;
    }
    if (ev.data.type === 'updateSurfaceState') {
        if (!_ready || !_viewer) { _lastSurfCfg = ev.data.surfaceState || _lastSurfCfg; return; }
        _applyIncrementalSurface(ev.data.surfaceState, false);
        return;
    }
    if (ev.data.type === 'loadStructure' && typeof ev.data.structData === 'string' && typeof ev.data.mvsStr === 'string' && ev.data.mvsStr.indexOf('__STRUCT_BLOB_URL__') >= 0) {
        if (!_ready || !_viewer) { _pendingStructure = ev.data; return; }
        if (ev.data.renderStyle) _renderCfg = ev.data.renderStyle;
        _structLabel = ev.data.label || '';
        structData = ev.data.structData;
        if (ev.data.fmt === 'pdb' || ev.data.fmt === 'bcif' || ev.data.fmt === 'mmcif') fmt = ev.data.fmt;
        var loadFocus = ev.data.focusSpans || null;
        var loadSurf = ev.data.surfaceState || _lastSurfCfg || null;
        var loadFast = ev.data.fastColor || null;
        _surfReps.clear();
        _chainCells = Object.create(null);
        _lastStyleSig = '';
        _lastIgnoreLight = null;
        var myGen = ++_camGen;
        _cameraSettled = false;
        try {
            if (_structUrl) { var _prevUrl = _structUrl; setTimeout(function() { try { URL.revokeObjectURL(_prevUrl); } catch(_) {} }, 5000); }
            var newBlob = new Blob([ev.data.structData], { type: 'text/plain' });
            _structUrl = URL.createObjectURL(newBlob);
            var newMvs = ev.data.mvsStr.replace('__STRUCT_BLOB_URL__', _structUrl);
            var keepCtl = !!(_viewer.plugin && _viewer.plugin.layout && _viewer.plugin.layout.state && _viewer.plugin.layout.state.showControls);
            _perfCounters.loadMvsCount++;
            var p = _viewer.loadMvsData(newMvs, 'mvsj');
            var refit = async function() {
                _restoreCtl(keepCtl);
                var stData = _viewer && _viewer.plugin && _viewer.plugin.state && _viewer.plugin.state.data;
                if (stData) _chainCells = _indexChainCells(stData);
                _recordTopology(loadFast);
                if (loadFast && _liviaThemeRegistered && _hasMultiColorRules(loadFast)) {
                    await _applyFastColorUpdate(loadFast, null, null, myGen, true);
                }
                await _applyIllustrativeStyle(_viewer, true);
                if (loadSurf) await _applyIncrementalSurface(loadSurf, true);
                if (myGen !== _camGen) return;
                var resetCamera = function() {
                    if (myGen !== _camGen) return;
                    try {
                        var c3d = _viewer && _viewer.plugin && _viewer.plugin.canvas3d;
                        var wh = window.innerWidth + 'x' + window.innerHeight;
                        if (c3d && typeof c3d.handleResize === 'function' && wh !== _lastWH) { c3d.handleResize(); _lastWH = wh; }
                        _pinNoClipping();
                        if (loadFocus && loadFocus.length) _focusOnSpans(loadFocus, 0);
                        else if (c3d && typeof c3d.requestCameraReset === 'function') c3d.requestCameraReset({ durationMs: 0 });
                        else if (_viewer && _viewer.plugin && _viewer.plugin.managers && _viewer.plugin.managers.camera && typeof _viewer.plugin.managers.camera.reset === 'function') _viewer.plugin.managers.camera.reset(undefined, 0);
                        if (window.innerWidth > 0 && window.innerHeight > 0) _cameraSettled = true;
                    } catch(_e) {}
                };
                resetCamera();
                requestAnimationFrame(function() { resetCamera(); requestAnimationFrame(resetCamera); });
                setTimeout(resetCamera, 100);
                setTimeout(resetCamera, 300);
            };
            if (p && typeof p.then === 'function') p.then(refit, refit);
            else setTimeout(refit, 50);
        } catch (e) { console.warn('Structure swap failed:', e); }
        return;
    }
    if (ev.data.type !== 'updateColors' || typeof ev.data.mvsStr !== 'string' || ev.data.mvsStr.indexOf('__STRUCT_BLOB_URL__') < 0) return;
    if (!_ready || !_viewer || !_structUrl) {
        _pendingColorMvs = ev.data;
        return;
    }
    try {
        var updFocus = ev.data.focusSpans || null;
        var updSurf = ev.data.surfaceState || _lastSurfCfg || null;
        var updFast = ev.data.fastColor || null;
        if (ev.data.renderStyle) _renderCfg = ev.data.renderStyle;
        var myGen2 = ++_camGen;
        if (updFast && ev.data.resetCamera !== true && _cameraSettled && _canFastRecolor(updFast)) {
            _applyFastColorUpdate(updFast, updSurf, updFocus, myGen2, false);
            return;
        }
        var newMvs = ev.data.mvsStr.replace('__STRUCT_BLOB_URL__', _structUrl);
        var savedCamera = null;
        var wantReset = ev.data.resetCamera === true || !_cameraSettled;
        if (!wantReset && (!updFocus || !updFocus.length)) {
            try {
                var c3d = _viewer.plugin && _viewer.plugin.canvas3d;
                if (c3d && c3d.camera && _isCameraValid(c3d.camera.state)) {
                    savedCamera = JSON.parse(JSON.stringify(c3d.camera.state));
                    newMvs = _injectCurrentCameraIntoMvs(newMvs);
                } else {
                    wantReset = true;
                }
            } catch(_e) { wantReset = true; }
        }
        var restore = function() {
            if (myGen2 !== _camGen) return;
            try {
                _pinNoClipping();
                if (updFocus && updFocus.length) { _focusOnSpans(updFocus, 180); return; }
                if (wantReset) { _fitCameraInstant(myGen2); return; }
                var c3dr = _viewer && _viewer.plugin && _viewer.plugin.canvas3d;
                if (savedCamera && c3dr && c3dr.camera) c3dr.camera.setState(savedCamera, 0);
            } catch(_e2) {}
        };
        var keepCtl = !!(_viewer.plugin && _viewer.plugin.layout && _viewer.plugin.layout.state && _viewer.plugin.layout.state.showControls);
        var paused = _pauseDraw();
        var resumeDraw = function() {
            if (!paused) return;
            paused = false;
            _resumeDraw();
        };
        _perfCounters.loadMvsCount++;
        var p = _viewer.loadMvsData(newMvs, 'mvsj');
        var reapply = async function() {
            try {
                _restoreCtl(keepCtl);
                var stData2 = _viewer && _viewer.plugin && _viewer.plugin.state && _viewer.plugin.state.data;
                if (stData2) _chainCells = _indexChainCells(stData2);
                _recordTopology(updFast);
                if (updFast && _liviaThemeRegistered && _hasMultiColorRules(updFast)) {
                    await _applyFastColorUpdate(updFast, null, null, myGen2, true);
                }
                await _applyIllustrativeStyle(_viewer, true);
                if (updSurf) await _applyIncrementalSurface(updSurf, true);
                if (myGen2 !== _camGen) return;
                if (updFocus && updFocus.length) {
                    _focusOnSpans(updFocus, 250);
                    setTimeout(function() { if (myGen2 === _camGen) _focusOnSpans(updFocus, 0); }, 180);
                    setTimeout(function() { if (myGen2 === _camGen) _pinNoClipping(); }, 350);
                } else if (wantReset) {
                    _fitCameraInstant(myGen2);
                    requestAnimationFrame(function() { _fitCameraInstant(myGen2); requestAnimationFrame(function() { _fitCameraInstant(myGen2); }); });
                    setTimeout(function() { _fitCameraInstant(myGen2); }, 120);
                    setTimeout(function() { _fitCameraInstant(myGen2); }, 320);
                } else {
                    restore();
                    requestAnimationFrame(function() { restore(); requestAnimationFrame(restore); });
                    setTimeout(restore, 100);
                    setTimeout(restore, 300);
                }
            } finally {
                resumeDraw();
            }
        };
        if (p && typeof p.then === 'function') p.then(reapply, reapply);
        else setTimeout(reapply, 50);
    } catch (e) {
        if (typeof resumeDraw === 'function') resumeDraw();
        console.warn('Color update failed:', e);
    }
});

function _notifyReady() {
    _ready = true;
    _postToParent({ type: 'molstarReady' });
    if (_pendingStructure && _viewer) {
        _structLabel = _pendingStructure.label || '';
        structData = _pendingStructure.structData;
        if (_pendingStructure.fmt) fmt = _pendingStructure.fmt;
        var psFocus = _pendingStructure.focusSpans || null;
        var psGen = ++_camGen;
        try {
            if (_structUrl) { var _prevUrl = _structUrl; setTimeout(function() { try { URL.revokeObjectURL(_prevUrl); } catch(_) {} }, 5000); }
            var psBlob = new Blob([_pendingStructure.structData], { type: 'text/plain' });
            _structUrl = URL.createObjectURL(psBlob);
            var psMvs = _pendingStructure.mvsStr.replace('__STRUCT_BLOB_URL__', _structUrl);
            var psKeepCtl = !!(_viewer.plugin && _viewer.plugin.layout && _viewer.plugin.layout.state && _viewer.plugin.layout.state.showControls);
            var psSurf = _pendingStructure.surfaceState || _lastSurfCfg || null;
            var psFast = _pendingStructure.fastColor || null;
            _perfCounters.loadMvsCount++;
            var psP = _viewer.loadMvsData(psMvs, 'mvsj');
            var psRefit = async function() {
                _restoreCtl(psKeepCtl);
                var stP = _viewer && _viewer.plugin && _viewer.plugin.state && _viewer.plugin.state.data;
                if (stP) _chainCells = _indexChainCells(stP);
                _recordTopology(psFast);
                if (psFast && _liviaThemeRegistered && _hasMultiColorRules(psFast)) {
                    await _applyFastColorUpdate(psFast, null, null, psGen, true);
                }
                await _applyIllustrativeStyle(_viewer, true);
                if (psSurf) await _applyIncrementalSurface(psSurf, true);
                if (psGen !== _camGen) return;
                var resetCamera = function() {
                    if (psGen !== _camGen) return;
                    try {
                        var c3d = _viewer && _viewer.plugin && _viewer.plugin.canvas3d;
                        var wh = window.innerWidth + 'x' + window.innerHeight;
                        if (c3d && typeof c3d.handleResize === 'function' && wh !== _lastWH) { c3d.handleResize(); _lastWH = wh; }
                        _pinNoClipping();
                        if (psFocus && psFocus.length) _focusOnSpans(psFocus, 0);
                        else if (c3d && typeof c3d.requestCameraReset === 'function') c3d.requestCameraReset();
                        else if (_viewer && _viewer.plugin && _viewer.plugin.managers && _viewer.plugin.managers.camera && typeof _viewer.plugin.managers.camera.reset === 'function') _viewer.plugin.managers.camera.reset();
                    } catch(_e) {}
                };
                resetCamera();
                requestAnimationFrame(function() { resetCamera(); requestAnimationFrame(resetCamera); });
                setTimeout(resetCamera, 100);
                setTimeout(resetCamera, 300);
            };
            if (psP && typeof psP.then === 'function') psP.then(psRefit, psRefit);
            else setTimeout(psRefit, 50);
        } catch (e) { console.warn('Pending structure load failed:', e); }
        _pendingStructure = null;
        _pendingColorMvs = null;
        return;
    }
    if (_pendingColorMvs && _viewer && _structUrl) {
        try {
            var pmStr = typeof _pendingColorMvs === 'string' ? _pendingColorMvs : _pendingColorMvs.mvsStr;
            var pmFocus = typeof _pendingColorMvs === 'object' ? _pendingColorMvs.focusSpans : null;
            var newMvs = pmStr.replace('__STRUCT_BLOB_URL__', _structUrl);
            var pcKeepCtl = !!(_viewer.plugin && _viewer.plugin.layout && _viewer.plugin.layout.state && _viewer.plugin.layout.state.showControls);
            var pcSurf = (typeof _pendingColorMvs === 'object' && _pendingColorMvs && _pendingColorMvs.surfaceState) || _lastSurfCfg || null;
            var pcFast = (typeof _pendingColorMvs === 'object' && _pendingColorMvs && _pendingColorMvs.fastColor) || null;
            _perfCounters.loadMvsCount++;
            var p = _viewer.loadMvsData(newMvs, 'mvsj');
            var pcGen = ++_camGen;
            var reapply = async function() {
                _restoreCtl(pcKeepCtl);
                var stC = _viewer && _viewer.plugin && _viewer.plugin.state && _viewer.plugin.state.data;
                if (stC) _chainCells = _indexChainCells(stC);
                _recordTopology(pcFast);
                if (pcFast && _liviaThemeRegistered && _hasMultiColorRules(pcFast)) {
                    await _applyFastColorUpdate(pcFast, null, null, pcGen, true);
                }
                await _applyIllustrativeStyle(_viewer, true);
                if (pcSurf) await _applyIncrementalSurface(pcSurf, true);
                if (pcGen !== _camGen) return;
                if (pmFocus && pmFocus.length) _focusOnSpans(pmFocus, 200);
                else {
                    _fitCameraInstant(pcGen);
                    requestAnimationFrame(function() { _fitCameraInstant(pcGen); });
                    setTimeout(function() { _fitCameraInstant(pcGen); }, 120);
                }
            };
            if (p && typeof p.then === 'function') p.then(reapply, reapply);
            else setTimeout(reapply, 50);
        } catch (e) { console.warn('Pending color update failed:', e); }
        _pendingColorMvs = null;
    }
}

async function init() {
    _glCaps = _detectWebGL();
    if (!_glCaps.ok) {
        _showError('3D WebGL is unavailable in this browser (hardware acceleration may be disabled). 2D maps and ChimeraX/PyMOL scripts remain fully usable.');
        return;
    }
    // Narrow-frame detection: during warm-up the iframe boots inside display:none so
    // window.innerWidth is 0; estimate the iframe's visible width from parent.innerWidth
    // minus page/card padding (~96 px). Below 820 px the right-hand controls panel starts
    // closed so the 3D structure fills the frame, while .msp-viewport-controls stays visible
    // in the top-right corner so the user can open Controls or Viewport Settings at any time.
    // Keep Mol*'s right-hand Structure Tools panel closed by default across all viewports
    // so the 3D structure fills the frame; .msp-viewport-controls (wrench icon) stays 1 click away.
    var iw = window.innerWidth;
    var startOpen = false;
    document.body.classList.toggle('livia-ctl', startOpen);
    var viewer = await molstar.Viewer.create('viewer1', {
        layoutIsExpanded: false,
        layoutShowControls: startOpen,
        layoutShowRemoteState: false,
        layoutShowSequence: false,
        layoutShowLog: false,
        layoutShowLeftPanel: false,
        viewportShowExpand: false,
        viewportShowSelectionMode: false,
        viewportShowAnimation: false,
    });
    _viewer = viewer;
    _registerLiviaColorTheme(viewer.plugin);
    try {
        var glCanvas = document.querySelector('#viewer1 canvas');
        if (glCanvas) {
            glCanvas.addEventListener('webglcontextlost', function() {
                var e = document.getElementById('error-overlay');
                if (e) {
                    var t = e.querySelector('.error-text');
                    if (t) t.textContent = '3D graphics context was reset by the browser or GPU. Click Retry to reload.';
                    e.style.display = 'flex';
                }
            }, false);
            glCanvas.addEventListener('webglcontextrestored', function() {
                var e = document.getElementById('error-overlay');
                if (e) e.style.display = 'none';
            }, false);
        }
    } catch (_egl) {}
    try {
        document.addEventListener('click', function(ev) {
            if (ev.target && ev.target.closest && ev.target.closest('.msp-viewport-controls')) _ctlTouched = true;
        }, true);
        viewer.plugin.layout.events.updated.subscribe(_syncLayoutCtl);
        _syncLayoutCtl();
    } catch (_e0) {}
    var _revealedOnce = iw > 0;
    window.addEventListener('resize', function() {
        var w = window.innerWidth;
        if (!_revealedOnce && w > 0) {
            _revealedOnce = true;
            if (!_ctlTouched && w <= 820 && viewer.plugin && viewer.plugin.layout && viewer.plugin.layout.state && viewer.plugin.layout.state.showControls) {
                try { viewer.plugin.layout.setProps({ showControls: false }); } catch (_er2) {}
            }
        }
        try {
            var c3d = viewer.plugin && viewer.plugin.canvas3d;
            if (c3d) c3d.handleResize();
        } catch (_er3) {}
    });
    try { viewer.plugin.state.data.events.cell.created.subscribe(_relabelSoon); } catch (_e) {}

    var structBlob = new Blob([structData], { type: 'text/plain' });
    var structUrl = URL.createObjectURL(structBlob);
    _structUrl = structUrl;
    var mvsStr = mvsTemplate.replace('__STRUCT_BLOB_URL__', structUrl);

    // Load structure, awaiting promise so reject (not just sync throw) triggers fallback.
    try {
        _perfCounters.loadMvsCount++;
        var p = viewer.loadMvsData(mvsStr, 'mvsj');
        if (p && typeof p.then === 'function') await p;
    } catch(e) {
        console.warn('MVS load failed, falling back to loadStructureFromData:', e);
        try {
            var p2 = viewer.loadStructureFromData(structData, fmt);
            if (p2 && typeof p2.then === 'function') await p2;
        } catch(e2) {
            console.error('Fallback structure load also failed:', e2);
            _showError();
            return;
        }
    }

    // Index chains, apply deferred per-residue colors, illustrative style, and initial surfaces
    try {
        var initStData = viewer.plugin && viewer.plugin.state && viewer.plugin.state.data;
        if (initStData) _chainCells = _indexChainCells(initStData);
        _recordTopology(INITIAL_FAST_COLOR);
        if (INITIAL_FAST_COLOR && _liviaThemeRegistered && _hasMultiColorRules(INITIAL_FAST_COLOR)) {
            await _applyFastColorUpdate(INITIAL_FAST_COLOR, null, null, 0, true);
        }
    } catch(_) {}
    try { await _applyIllustrativeStyle(viewer, true); } catch(_) {}
    try { if (INITIAL_SURFACE_STATE && INITIAL_SURFACE_STATE.chains && INITIAL_SURFACE_STATE.chains.length) await _applyIncrementalSurface(INITIAL_SURFACE_STATE, true); } catch(_) {}
    try {
        var sh = viewer.plugin.helpers.viewportScreenshot;
        if (sh) {
            var cur = sh.behaviors.values.value;
            sh.behaviors.values.next(Object.assign({}, cur, { transparent: true }));
        }
    } catch(e3) {}
    // Ensure WebGL canvas matches its visible box and the camera has completed its initial fit
    // before posting molstarReady, so an immediate post-ready updateColors never snapshots a
    // pre-resize / un-centered default camera.
    if (window.innerWidth > 0 && window.innerHeight > 0) {
        var initGen = ++_camGen;
        _fitCameraInstant(initGen);
        await new Promise(function(r) {
            var done = false;
            var fin = function() { if (done) return; done = true; r(); };
            setTimeout(fin, 150);
            requestAnimationFrame(function() { _fitCameraInstant(initGen); requestAnimationFrame(fin); });
        });
    }
    _hideLoading();
    _notifyReady();
}
_bootMolstar();
<\/script>
</body></html>`;
}

// ── Parent-side: handle retry requests from inside the iframe ──
// User clicks "Retry" in the iframe's error overlay → iframe posts 'molstarRetry'.
// We rebuild the iframe with the same blob URL so the fallback chain runs again.
if (typeof window !== 'undefined' && !window.__livia_molstar_retry_listener) {
    window.__livia_molstar_retry_listener = true;
    window.addEventListener('message', function(e) {
        if (!e.data || e.data.type !== 'molstarRetry') return;
        const frame = document.getElementById('viewer3d-frame');
        if (!frame || !frame.src || e.source !== frame.contentWindow) return;
        const parent = frame.parentNode;
        const newFrame = frame.cloneNode(false);
        newFrame.src = frame.src;
        parent.replaceChild(newFrame, frame);
    });
}

// ── 3D color bar: color and display controls beside the structure, plus a domain coloring for the 3D view ──
// Row 1 picks what to color by (Interface, pLDDT, Chain, Polymer, Domains); row 2 shows only that choice's options (the
// palettes, the domain source, the pLDDT scale); row 3 repeats the LIR display (fill gaps, min segment, complete structure,
// gray non-LIR). Every control drives its twin in the Visualization Scripts card (a click there and here run the same handler),
// so both places agree and the scripts follow. Domains color the 3D view only: each domain its own color (the community colors:
// Tableau 10, then Tableau 20's pale pairs), every other residue white, with a key under the viewer.
// Pages pass their components through applyViewer3dDomains(); the bar mounts itself on pages with the presets.
let viewer3dDomainMode = '';   // '' | 'uniprot' | 'ted'
const DOM3D_COLORS = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd', '#8c564b', '#e377c2', '#bcbd22', '#17becf',
    '#aec7e8', '#ffbb78', '#98df8a', '#ff9896', '#c5b0d5', '#c49c94', '#f7b6d2', '#dbdb8d', '#9edae5'];
const DOM3D_NAMES = { uniprot: 'UniProt/Pfam domains', ted: 'TED domains' };

function mountViewer3dColorBar() {
    const frame = document.getElementById('viewer3d-frame');
    if (!frame || document.getElementById('viewer3d-colorbar')) return;
    const rows = [...document.querySelectorAll('.presets-row')];
    const palRow = rows.find(r => r.querySelector('[onclick^="applyPreset"]'));
    const modeRow = rows.find(r => r.querySelector('[onclick^="applyCxcPreset"]'));
    if (!palRow && !modeRow) return;
    if (!document.getElementById('v3d-colorbar-css')) {
        const st = document.createElement('style'); st.id = 'v3d-colorbar-css';
        st.textContent = `.v3d-bar { display:flex; flex-wrap:wrap; align-items:center; gap:0.35rem 0.45rem; margin:0 0 0.45rem; font-size:0.8rem; color:#445368; }
.v3d-seg { display:inline-flex; flex-wrap:nowrap; border:1px solid #DCE3EB; border-radius:6px; overflow:hidden; background:#fff; }
.v3d-seg button { border:0; border-right:1px solid #DCE3EB; background:#fff; color:#4A596F; font-family:inherit; font-size:0.77rem; font-weight:600; padding:0.26rem 0.56rem; cursor:pointer; white-space:nowrap; }
.v3d-seg button:last-child { border-right:0; }
.v3d-seg button.on { background:#1A5276; color:#fff; }
.v3d-chip { display:inline-flex; align-items:center; gap:0.35rem; padding:0.24rem 0.5rem; border:1px solid #DCE3EB; border-radius:6px; background:#fff; cursor:pointer; font:inherit; font-size:0.78rem; color:#17263A; }
.v3d-chip:hover, .v3d-seg button:not(.on):hover { border-color:#2471A3; color:#2471A3; }
.v3d-chip.active { border-color:#1A5276; box-shadow:0 0 0 1px #1A5276; background:#EEF4FA; }
.v3d-bar button:focus-visible, .v3d-bar input:focus-visible { outline:2px solid #2471A3; outline-offset:1px; }
.v3d-bar .preset-strip { display:inline-flex; width:28px; height:9px; border-radius:2px; overflow:hidden; flex-shrink:0; }
.v3d-bar .preset-strip span { flex:1; }
.v3d-pop-grid { display:flex; flex-wrap:wrap; gap:0.35rem; margin-top:0.45rem; }
.v3d-pop-sec { font-size:0.7rem; font-weight:700; letter-spacing:0.05em; text-transform:uppercase; color:#627085; margin:0.45rem 0 0.25rem; }
.v3d-pop-sec:first-child { margin-top:0; }
.v3d-more { background:none; border:0; padding:0.2rem 0.3rem; color:#2471A3; cursor:pointer; font:inherit; font-size:0.77rem; text-decoration:underline; }
.v3d-note { color:#627085; font-size:0.76rem; }
.v3d-num, .v3d-apply { box-sizing:border-box; height:28px; margin:0; vertical-align:middle; border-radius:5px; font-family:inherit; font-size:0.8rem; line-height:1; }
.v3d-num { width:3.6rem; padding:0 0.3rem; border:1px solid #DCE3EB; text-align:center; }
.v3d-apply { display:inline-flex; align-items:center; border:1px solid #2C6E9F; background:#2C6E9F; color:#fff; padding:0 0.65rem; font-weight:600; cursor:pointer; }
.v3d-bar label.v3d-cb { display:inline-flex; align-items:center; gap:0.32rem; margin:0; font-size:0.8rem; cursor:pointer; user-select:none; color:#334155; }
.v3d-lir-row { display:flex; flex-wrap:wrap; align-items:center; gap:0.45rem 0.6rem; margin-bottom:0.45rem; }
.v3d-key { display:flex; flex-wrap:wrap; gap:0.25rem 0.9rem; align-items:center; margin-top:0.45rem; font-size:0.8rem; color:#444; }
.v3d-key[hidden] { display:none; }
.v3d-key i { display:inline-block; width:11px; height:11px; border-radius:2px; margin-right:0.3rem; vertical-align:-1px; border:1px solid rgba(0,0,0,0.25); }
.v3d-key .muted { color:#888; }
@media (max-width:640px) {
  .v3d-seg { max-width:100%; overflow-x:auto; }
  .v3d-seg button { min-height:32px; padding:0.28rem 0.5rem; font-size:0.75rem; }
  .v3d-num { height:34px; width:4.2rem; font-size:16px !important; }
  .v3d-apply { height:34px; padding:0 0.8rem; }
  .v3d-bar label.v3d-cb { min-height:32px; }
}`;
        document.head.appendChild(st);
    }
    const bar = document.createElement('div'); bar.id = 'viewer3d-colorbar'; bar.className = 'v3d-bar';
    const slots = document.createElement('span'); slots.id = 'v3d-color-slots'; slots.style.cssText = 'display:contents;';
    bar.appendChild(slots);
    frame.parentElement.insertBefore(bar, frame);
    const key = document.createElement('div'); key.id = 'viewer3d-domkey'; key.className = 'v3d-key'; key.hidden = true;
    frame.insertAdjacentElement('afterend', key);
    const redraw = () => { if (typeof onColorChange === 'function') onColorChange(); };
    const esc = _v3dEsc;
    // the palette row the page shows now (universal swaps in its multi-chain row for 3+ chains) and the mode chips by name
    const visPal = () => { const mc = document.getElementById('multichain-presets'); return mc && mc.style.display !== 'none' && mc.querySelector('.preset-chip') ? mc : palRow; };
    const modeChip = (m) => modeRow && modeRow.querySelector(`[onclick*="'${m}'"]`);
    const current = () => { if (viewer3dDomainMode) return 'domains';
        for (const m of ['plddt', 'bychain', 'bypolymer']) { const c = modeChip(m); if (c && c.classList.contains('active')) return m; }
        return 'interface'; };
    const MODES = [['interface', 'Interface'], ['plddt', 'pLDDT'], ['bychain', 'Chain'], ['bypolymer', 'Polymer'], ['domains', 'Domains']].filter(([m]) => m === 'interface' || m === 'domains' || modeChip(m));
    const gap = document.getElementById('gap-fill-input'), seg = document.getElementById('min-segment-input');
    // Shade: Gradient (LIR light, cLIR dark) or Solid (one color per chain) for any palette, so the bar needs no separate solid chips.
    // Two chains: Solid = each palette's cLIR color for both LIR and cLIR, read off the chip's strip (LIR A, cLIR A, cLIR B, LIR B);
    // the Scripts card's solid chip with those colors lights up when there is one. 3+ chains: the card's own Gradient/Solid chips.
    const mcRow = () => { const mc = document.getElementById('multichain-presets'); return mc && mc.style.display !== 'none' && mc.querySelector('.preset-chip') ? mc : null; };
    const hexOf = (c) => { const m = String(c).match(/\d+/g); return m && /rgb/.test(c) ? '#' + m.slice(0, 3).map((x) => (+x).toString(16).padStart(2, '0')).join('') : String(c).toLowerCase(); };
    const cols = (o) => [...o.querySelectorAll('.preset-strip span')].map((x) => hexOf(x.style.background));
    const val = (id) => { const e = document.getElementById(id); return e ? String(e.value).toLowerCase() : ''; };
    const pals = () => { const mc = mcRow(); return mc ? [...mc.querySelectorAll('.palette-chip')] : palRow ? [...palRow.querySelectorAll('.preset-chip')].slice(0, 9) : []; };
    // Four shades of a palette (2026-10-16, as the Atlas pair page): Gradient, Solid, Pale LIR (LIR = the cLIR color faded to 20%) and
    // Contacts only (LIR white), so the contact residues stand out where LIR covers most of a chain. Two chains: read off the four color
    // inputs; 3+ chains: the card's own shade chips (universal's multi-chain row, data-shade).
    const fade = (h) => '#' + [1, 3, 5].map((i) => Math.round(255 - (255 - parseInt(h.slice(i, i + 2), 16)) * 0.2).toString(16).padStart(2, '0')).join('');
    const SHADES = [['gradient', 'Gradient', 'LIR light, cLIR dark'], ['solid', 'Solid', 'one color per chain'], ['pale', 'Pale LIR', 'LIR faded close to white, cLIR in color'], ['clir', 'Contacts only', 'LIR white, only cLIR in color']];
    const chipShade = (x) => x.dataset.shade || 'gradient';   // universal's shade chips carry their shade
    const shadeNow = () => { const mc = mcRow(); if (mc) { const a = mc.querySelector('.mode-chip.active'); return a ? chipShade(a) : 'gradient'; }
        const la = val('color-lir-a'), ca = val('color-clir-a'), lb = val('color-lir-b'), cb = val('color-clir-b'); if (!ca || !cb) return 'gradient';
        if (la === ca && lb === cb) return 'solid'; if (la === '#ffffff' && lb === '#ffffff') return 'clir'; if (la === fade(ca) && lb === fade(cb)) return 'pale'; return 'gradient'; };
    const shadeCols = (sh, ca, cb) => (sh === 'solid' ? [ca, ca, cb, cb] : sh === 'pale' ? [fade(ca), ca, fade(cb), cb] : sh === 'clir' ? ['#ffffff', ca, '#ffffff', cb] : null);   // LIR A, cLIR A, LIR B, cLIR B
    const sameDark = (o) => { const c = cols(o); return c.length === 4 && c[1] === val('color-clir-a') && c[2] === val('color-clir-b'); };
    const setTwo = (la, ca, lb, cb) => {
        const twin = [...document.querySelectorAll('.presets-row .preset-chip')].find((x) => { const c = cols(x); return c.length === 4 && c[0] === la && c[1] === ca && c[2] === cb && c[3] === lb; });
        if (twin) { twin.click(); return; }
        document.querySelectorAll('.preset-chip.active').forEach((x) => x.classList.remove('active'));
        if (typeof applyPreset === 'function') applyPreset(la, ca, lb, cb, null);
    };
    const lighten = (h) => '#' + [1, 3, 5].map((i) => Math.round(parseInt(h.slice(i, i + 2), 16) * 0.45 + 255 * 0.55).toString(16).padStart(2, '0')).join('');
    const pickPal = (o) => { const keepByChain = current() === 'bychain'; viewer3dDomainMode = ''; const sh = shadeNow();
        if (mcRow() || sh === 'gradient' || keepByChain) { o.click(); return; }
        const c = cols(o); if (c.length === 4) setTwo(...shadeCols(sh, c[1], c[2])); else o.click(); };
    const setShade = (sh) => { const mc = mcRow();
        if (mc) { const o = [...mc.querySelectorAll('.mode-chip')].find((x) => chipShade(x) === sh); if (o) o.click(); return; }
        const ca = val('color-clir-a'), cb = val('color-clir-b'); if (!ca || !cb) return;
        if (sh !== 'gradient') { setTwo(...shadeCols(sh, ca, cb)); return; }
        const grad = [...document.querySelectorAll('.presets-row .preset-chip')].find((x) => { const c = cols(x); return c.length === 4 && c[0] !== c[1] && c[1] === ca && c[2] === cb; });
        if (grad) grad.click(); else setTwo(lighten(ca), ca, lighten(cb), cb); };
    if (palRow && !document.getElementById('presets-pale')) {   // the card carries the same shades: two preset rows under its solid presets, from its gradient palettes
        const solidLab = [...document.querySelectorAll('label')].find((l) => /Presets\s*\u2014\s*Solid/i.test(l.textContent)), solidRow = solidLab && solidLab.nextElementSibling;
        if (solidRow && solidRow.classList.contains('presets-row')) {
            const grads = [...palRow.querySelectorAll('.preset-chip')].slice(0, 9).map((o) => ({ c: cols(o), t: (o.textContent || '').trim() })).filter((x) => x.c.length === 4);
            const span = (c) => `<span style="background:${c}${c === '#ffffff' ? ';box-shadow:inset 0 0 0 1px #C9D2DC' : ''}"></span>`;   // a white LIR outlined
            let after = solidRow;
            for (const [id, text, sh] of [['presets-pale', 'Presets \u2014 pale LIR (contacts stand out)', 'pale'], ['presets-contacts', 'Presets \u2014 contacts only (LIR white)', 'clir']]) {
                const lab = solidLab.cloneNode(false), row = document.createElement('div'); lab.textContent = text; row.className = solidRow.className; row.id = id;
                row.innerHTML = grads.map(({ c, t }) => { const [la, ca, lb, cb] = shadeCols(sh, c[1], c[2]);
                    return `<button type="button" class="preset-chip" onclick="applyPreset('${la}','${ca}','${lb}','${cb}',this)"><span class="preset-strip">${span(la)}${span(ca)}${span(cb)}${span(lb)}</span>${esc(t)}</button>`; }).join('');
                after.insertAdjacentElement('afterend', lab); lab.insertAdjacentElement('afterend', row); after = row;
            }
        }
    }
    function render() {
        const wasPalOpen = !!(bar.querySelector('#v3d-pop-pal') && bar.querySelector('#v3d-pop-pal').open);
        const wasLirOpen = !!(bar.querySelector('#v3d-pop-lir') && bar.querySelector('#v3d-pop-lir').open);
        const cur = current(), P = visPal();
        let h = `<span class="v3d-seg" role="group" aria-label="Color by">${MODES.map(([m, l]) => `<button type="button" data-mode="${m}" class="${cur === m ? 'on' : ''}" aria-pressed="${cur === m}">${l}</button>`).join('')}</span>`;
        if ((cur === 'interface' || cur === 'bychain') && P) {
            const sh = shadeNow(), multi = !!mcRow(), pList = pals(), showShade = cur === 'interface';
            let actLabel = 'Palette', actStrip = '';
            const chipHtml = pList.map((o, i) => {
                const s = o.querySelector('.preset-strip'), t = (o.textContent || '').trim(), c = cols(o);
                const on = multi || sh === 'gradient' || !showShade ? o.classList.contains('active') : sameDark(o);
                const sc = showShade && !multi && sh !== 'gradient' && c.length === 4 ? shadeCols(sh, c[1], c[2]) : null;
                const sp = (x) => `<span style="background:${x}${x === '#ffffff' ? ';box-shadow:inset 0 0 0 1px #C9D2DC' : ''}"></span>`;
                const strip = sc ? `<span class="preset-strip">${(sh === 'solid' ? [sc[1], sc[3]] : [sc[0], sc[1], sc[3], sc[2]]).map(sp).join('')}</span>` : s ? s.outerHTML : '';
                if (on) { actLabel = t; actStrip = strip; }
                return `<button type="button" class="v3d-chip${on ? ' active' : ''}" data-pal="${i}" title="${esc(t)}">${strip}<span>${esc(t)}</span></button>`;
            }).join('');
            const shNames = { gradient: 'Gradient', solid: 'Solid', pale: 'Pale LIR', clir: 'Contacts only' };
            const palSummaryTxt = showShade && !multi && shNames[sh] ? `${actLabel} \u00b7 ${shNames[sh]}` : actLabel;
            h += `<details class="livia-pop" id="v3d-pop-pal"${wasPalOpen ? ' open' : ''}>`
              + `<summary>${actStrip}<span>${esc(palSummaryTxt)} \u25be</span></summary>`
              + `<div class="livia-pop-panel">`
              + (showShade
                  ? `<div class="v3d-pop-sec">Shade</div>`
                    + `<span class="v3d-seg" role="group" aria-label="Shade">${SHADES.map(([v, l, t]) => `<button type="button" data-shade="${v}" class="${sh === v ? 'on' : ''}" aria-pressed="${sh === v}" title="${t}">${l}</button>`).join('')}</span>`
                  : '')
              + `<div class="v3d-pop-sec">Palette</div>`
              + `<div class="v3d-pop-grid">${chipHtml}</div>`
              + `<div style="margin-top:0.45rem; padding-top:0.35rem; border-top:1px solid #eef1f5;"><button type="button" class="v3d-more" data-more="1" title="Open all 32 palettes and custom hex pickers in Visualization Script">All palettes &amp; custom hex \u2193</button></div>`
              + `</div></details>`;
        } else if (cur === 'bypolymer') {
            const polyLeg = [['Protein', '#4C90C8'], ['DNA', '#E07A5F'], ['RNA', '#81B29A'], ['Glycan', '#D4A34A'], ['Ion', '#7F8C8D']];
            h += `<span class="v3d-note" style="display:inline-flex;align-items:center;gap:0.5rem;flex-wrap:wrap;">`
              + polyLeg.map(([l, col]) => `<span><i style="display:inline-block;width:9px;height:9px;border-radius:2px;background:${col};margin-right:3px;vertical-align:-1px;border:1px solid rgba(0,0,0,0.2);"></i>${l}</span>`).join('')
              + `</span>`;
        } else if (cur === 'domains') {
            h += `<span class="v3d-seg" role="group" aria-label="Domains from">${['uniprot', 'ted'].map((m) => `<button type="button" data-dom="${m}" class="${viewer3dDomainMode === m ? 'on' : ''}" aria-pressed="${viewer3dDomainMode === m}">${m === 'ted' ? 'TED' : 'UniProt/Pfam'}</button>`).join('')}</span>`;
        } else if (cur === 'plddt') {
            h += `<span class="v3d-note"><b style="color:#0053D6">&gt;90</b> \u00b7 <b style="color:#3BA6D9">70\u201390</b> \u00b7 <b style="color:#C9A800">50\u201370</b> \u00b7 <b style="color:#E8642E">\u226450</b></span>`;
        }
        const hasCompCb = !!document.querySelector('.show-complete-cb');
        if (hasCompCb) {
            const isComp = typeof showComplete !== 'undefined' && showComplete;
            const isGray = typeof grayNonLir !== 'undefined' && grayNonLir;
            h += `<span class="v3d-seg" role="group" aria-label="Structure display scope">`
              + `<button type="button" data-scope="lir" class="${!isComp ? 'on' : ''}" aria-pressed="${!isComp}" title="Show only LIR interface segments">LIR only</button>`
              + `<button type="button" data-scope="complete" class="${isComp ? 'on' : ''}" aria-pressed="${isComp}" title="Display all residues (complete structure)">Complete</button>`
              + `</span>`;
            if (isComp) {
                h += `<button type="button" class="v3d-chip${isGray ? ' active' : ''}" data-gray="1" aria-pressed="${isGray}" title="Color non-interacting residues gray">Gray non-LIR</button>`;
            }
        }
        if (gap || seg) {
            const segTag = gap ? `Segments (gap \u2264${esc(gap.value)})` : 'Segments';
            h += `<details class="livia-pop" id="v3d-pop-lir"${wasLirOpen ? ' open' : ''}>`
              + `<summary>${segTag} \u25be</summary>`
              + `<div class="livia-pop-panel">`
              + `<div class="v3d-pop-sec">LIR cartoon segments</div>`
              + `<div class="v3d-lir-row" style="margin-bottom:0;">`
              + (gap ? `<label class="v3d-cb" title="Bridge breaks of up to this many residues for a continuous cartoon">Fill gaps \u2264 <input type="number" class="v3d-num" data-proxy="gap" min="0" max="200" value="${esc(gap.value)}" aria-label="Fill gaps up to this many residues"></label>` : '')
              + (seg ? `<label class="v3d-cb" title="Drop isolated LIR fragments shorter than this">Min seg \u2265 <input type="number" class="v3d-num" data-proxy="seg" min="1" max="50" value="${esc(seg.value)}" aria-label="Minimum LIR segment length"></label>` : '')
              + `<button type="button" class="v3d-apply" data-apply="1">Apply</button>`
              + `</div></div></details>`;
        }
        slots.innerHTML = h;
        if (wasPalOpen && window.LiviaUI) { const pEl = bar.querySelector('#v3d-pop-pal'); if (pEl) requestAnimationFrame(() => window.LiviaUI.positionPop(pEl)); }
        if (wasLirOpen && window.LiviaUI) { const lEl = bar.querySelector('#v3d-pop-lir'); if (lEl) requestAnimationFrame(() => window.LiviaUI.positionPop(lEl)); }
        slots.querySelectorAll('[data-mode]').forEach((b) => b.onclick = () => { const m = b.dataset.mode, was = viewer3dDomainMode;
            if (typeof window.liviaTrack === 'function') window.liviaTrack(`3d/color/${m}`);
            if (m === 'domains') { if (!viewer3dDomainMode) { viewer3dDomainMode = 'uniprot'; render(); redraw(); } return; }
            viewer3dDomainMode = '';
            if (m === 'interface') { const ps = P ? [...P.querySelectorAll('.preset-chip')] : []; const o = ps.find((x) => x.classList.contains('active')) || ps[0]; if (o) o.click(); else redraw(); }
            else { const o = modeChip(m); if (o) o.click(); }
            render(); if (was && m !== 'interface' && !modeChip(m)) redraw(); });
        slots.querySelectorAll('[data-dom]').forEach((b) => b.onclick = () => { if (typeof window.liviaTrack === 'function') window.liviaTrack(`3d/domains/${b.dataset.dom}`); viewer3dDomainMode = b.dataset.dom; render(); redraw(); });
        slots.querySelectorAll('[data-pal]').forEach((b) => b.onclick = () => { if (typeof window.liviaTrack === 'function') window.liviaTrack('3d/palette'); const o = pals()[+b.dataset.pal]; if (o) pickPal(o); render(); });
        slots.querySelectorAll('[data-shade]').forEach((b) => b.onclick = () => { if (typeof window.liviaTrack === 'function') window.liviaTrack(`3d/shade/${b.dataset.shade}`); setShade(b.dataset.shade); render(); });
        slots.querySelectorAll('[data-scope]').forEach((b) => b.onclick = () => {
            const wantComp = b.dataset.scope === 'complete';
            if (typeof window.liviaTrack === 'function') window.liviaTrack(`3d/scope/${wantComp ? 'complete' : 'lir'}`);
            const cbs = document.querySelectorAll('.show-complete-cb');
            cbs.forEach((c) => { c.checked = wantComp; });
            if (typeof toggleShowComplete === 'function' && cbs[0]) toggleShowComplete(cbs[0]);
            // an explicit scope choice supersedes the "Complete structure turned on" auto note
            try { const vst = _getV3dState('viewer3d-frame'); if (vst && vst.autoCompleteNote) { vst.autoCompleteNote = ''; _syncViewer3dFindUi('viewer3d-frame'); } } catch (_e) {}
            render();
        });
        const grayBtn = slots.querySelector('[data-gray]');
        if (grayBtn) grayBtn.onclick = () => {
            const wantGray = !(typeof grayNonLir !== 'undefined' && grayNonLir);
            if (typeof window.liviaTrack === 'function') window.liviaTrack('3d/gray-nonlir');
            const cbs = document.querySelectorAll('.gray-nonlir-cb');
            cbs.forEach((c) => { c.checked = wantGray; });
            if (typeof toggleGrayNonLir === 'function' && cbs[0]) toggleGrayNonLir(cbs[0]);
            render();
        };
        const more = slots.querySelector('[data-more]');
        if (more) more.onclick = () => {
            const pop = bar.querySelector('#v3d-pop-pal'); if (pop) pop.open = false;
            const dr = document.getElementById('script-customize-drawer'); if (dr) dr.open = true;
            const target = dr || P || modeRow;
            if (target) target.scrollIntoView({ block: 'center' });
        };
        const ap = slots.querySelector('[data-apply]');
        if (ap) { const go = () => { const g = slots.querySelector('[data-proxy="gap"]'), s2 = slots.querySelector('[data-proxy="seg"]'); if (g && gap) gap.value = g.value; if (s2 && seg) seg.value = s2.value; if (typeof updateGapFill === 'function') updateGapFill(); if (window.LiviaUI) window.LiviaUI.syncScriptSummary(); };
            ap.onclick = go; slots.querySelectorAll('[data-proxy]').forEach((x) => x.onkeydown = (e) => { if (e.key === 'Enter') go(); }); }
        if (window.LiviaUI) window.LiviaUI.syncScriptSummary();
    }
    render();
    // the Scripts card's chips and boxes changed (a click there, a page reset): show the same state here
    const watch = [...(palRow ? palRow.querySelectorAll('.preset-chip') : []), ...(modeRow ? modeRow.querySelectorAll('.preset-chip') : []), ...document.querySelectorAll('#presets-pale .preset-chip, #presets-contacts .preset-chip')];
    let pend = 0; const later = () => { if (!pend) pend = requestAnimationFrame(() => { pend = 0; if (!bar.contains(document.activeElement) || document.activeElement.type !== 'number') render(); }); };
    for (const o of watch) new MutationObserver(later).observe(o, { attributes: true, attributeFilter: ['class'] });
    const mc = document.getElementById('multichain-presets'); if (mc) new MutationObserver(later).observe(mc, { attributes: true, childList: true, subtree: true, attributeFilter: ['class', 'style'] });
    for (const x of [gap, seg, ...document.querySelectorAll('.show-complete-cb, .gray-nonlir-cb')]) if (x) x.addEventListener('change', later);
    bar._refresh = later;   // programmatic scope changes (e.g. auto-Complete for an off-LIR highlight) fire no 'change' event
}

// base: the page's color components; chains: [{ chain, label, uniprot: [...], ted: [...] }], domains as the contact maps use
// them ({ name, start, end, segments? } in the chain's residue numbers). Chains hidden by the chain toggles stay hidden.
function applyViewer3dDomains(base, structText, fmt, chains) {
    const key = document.getElementById('viewer3d-domkey');
    if (!viewer3dDomainMode || !structText) { if (key) key.hidden = true; return base; }
    const drawn = base.filter(c => !c.isIon && !c.stick);
    let shown = [...new Set(drawn.map(c => c.chain))];
    if (!shown.length) shown = (chains || []).map(c => c.chain);   // a page that drew nothing yet (a monomer without regions): every chain it names
    // the residues the page draws on each chain (LIR only unless Complete structure is on): the domains recolor those, never more
    const inView = new Map();
    for (const c of drawn) { if (!inView.has(c.chain)) inView.set(c.chain, new Set());
        const s = inView.get(c.chain); if (s.all) continue;
        if (!c.ranges) { s.all = true; continue; }
        for (const g of c.ranges) for (let r = +g.start; r <= +g.end; r++) s.add(r); }
    let per = null;
    const ensurePer = () => {
        if (per) return per;
        const res = parseBfactorsPerResidue(structText, fmt === 'mmcif' || fmt === 'cif' ? 'cif' : 'pdb');
        per = new Map();
        for (const k of res.keys()) { const i = k.lastIndexOf(':'), ch = k.slice(0, i), rn = +k.slice(i + 1); if (!per.has(ch)) per.set(ch, new Set()); per.get(ch).add(rn); }
        return per;
    };
    const out = base.filter(c => c.isIon || c.stick), items = [];
    const runs = (list) => { const r = []; for (const n of list) { const last = r[r.length - 1]; if (last && n === last.end + 1) last.end = n; else r.push({ start: n, end: n }); } return r; };
    let n = 0;
    for (const ch of shown) {
        const spec = (chains || []).find(c => c.chain === ch) || { chain: ch, label: ch };
        const doms = [...((viewer3dDomainMode === 'ted' ? spec.ted : spec.uniprot) || [])].filter(d => d && Number.isFinite(+d.start)).sort((a, b) => a.start - b.start);
        const owner = new Map();
        doms.forEach((d, di) => { const col = DOM3D_COLORS[(n + di) % DOM3D_COLORS.length];
            items.push({ col, chain: spec.label || ch, name: d.cath && !String(d.name || '').includes(d.cath) ? `${d.name || 'TED'} (${d.cath})` : d.name, start: d.start, end: d.end });
            for (const sg of (d.segments && d.segments.length ? d.segments : [{ start: d.start, end: d.end }])) for (let r = +sg.start; r <= +sg.end; r++) if (!owner.has(r)) owner.set(r, col); });
        n += doms.length;
        const vis = inView.get(ch);
        const resid = (vis && !vis.all)
            ? [...vis].sort((a, b) => a - b)
            : [...(ensurePer().get(ch) || [])].sort((a, b) => a - b);
        const byCol = new Map();
        for (const r of resid) { const c = owner.get(r) || '#FFFFFF'; if (!byCol.has(c)) byCol.set(c, []); byCol.get(c).push(r); }
        for (const [c, list] of byCol) out.push({ chain: ch, ranges: runs(list), color: c });
    }
    if (key) {
        key.hidden = false;
        key.innerHTML = `<b>${_v3dEsc(DOM3D_NAMES[viewer3dDomainMode] || '')}</b>` + (items.length ? items.map(d => `<span><i style="background:${_v3dEsc(d.col)}"></i>${_v3dEsc(d.chain)} · ${_v3dEsc(d.name)} (${+d.start}–${+d.end})</span>`).join('')
            : `<span class="muted">none for the chains shown</span>`) + `<span><i style="background:#fff"></i>not in a domain</span><span class="muted">3D view only; the scripts keep their colors</span>`;
    }
    return out;
}
function _ensureViewer3dFindCss() {
    if (document.getElementById('v3d-find-css')) return;
    const st = document.createElement('style'); st.id = 'v3d-find-css';
    st.textContent = `.v3d-find { display:inline-flex; flex-wrap:wrap; align-items:center; gap:0.35rem; font-size:0.8rem; color:#555; }
.v3d-find-standalone { margin:0 0 0.45rem; }
.v3d-find-ctl { display:flex; flex-wrap:wrap; align-items:center; gap:0.35rem 0.4rem; }
.v3d-find-in { flex:1 1 200px; min-width:170px; height:30px; box-sizing:border-box; padding:0 0.55rem; border:1px solid #DCE3EB; border-radius:6px; font-family:inherit; font-size:0.8rem; color:#17263A; background:#fff; }
.v3d-find-in:focus { outline:2px solid #2471A3; outline-offset:1px; border-color:#2471A3; }
.v3d-find-btn { height:28px; box-sizing:border-box; padding:0 0.58rem; border-radius:6px; font-family:inherit; font-size:0.76rem; font-weight:600; cursor:pointer; border:1px solid #DCE3EB; background:#fff; color:#17263A; white-space:nowrap; }
.v3d-find-btn:hover { border-color:#2471A3; color:#2471A3; }
.v3d-find-btn.pri { background:#1A5276; border-color:#1A5276; color:#fff; }
.v3d-find-btn.pri:hover { background:#2471A3; border-color:#2471A3; color:#fff; }
.v3d-find-ctl label.v3d-find-cb, .v3d-find-res label.v3d-find-cb { display:inline-flex !important; align-items:center; gap:0.32rem; height:26px; box-sizing:border-box; margin:0 !important; padding:0 0.5rem; border:1px solid #DCE3EB; border-radius:6px; background:#F8FAFC; font-size:0.75rem; font-weight:500; color:#334155; cursor:pointer; user-select:none; white-space:nowrap; line-height:1; }
.v3d-find-ctl label.v3d-find-cb:hover, .v3d-find-res label.v3d-find-cb:hover { border-color:#2471A3; color:#1A5276; }
.v3d-find-ctl label.v3d-find-cb:has(input:checked), .v3d-find-res label.v3d-find-cb:has(input:checked) { background:#EAF2F8; border-color:#2471A3; color:#1A5276; font-weight:600; }
.v3d-find-ctl label.v3d-find-cb input, .v3d-find-res label.v3d-find-cb input { margin:0; width:13px; height:13px; cursor:pointer; accent-color:#1A5276; flex-shrink:0; }
.v3d-find-res { display:flex; flex-wrap:wrap; align-items:center; gap:0.3rem 0.4rem; margin:0 0 0.45rem; font-size:0.78rem; }
.v3d-find-res[hidden], .v3d-find-res:empty { display:none !important; margin:0; }
.v3d-find-actions { display:inline-flex; flex-wrap:wrap; align-items:center; gap:0.3rem 0.35rem; margin-left:0.15rem; }
.v3d-find-actions[hidden] { display:none !important; }
.v3d-find-res label.v3d-find-cb[hidden], .v3d-find-res button[hidden] { display:none !important; }
.v3d-hit { display:inline-flex; align-items:center; gap:0.3rem; padding:0.18rem 0.5rem; border-radius:999px; border:1px solid var(--v3d-hit-bd, #F3B3CB); background:#FDF2F6; color:#1E293B; font-family:inherit; font-size:0.76rem; font-weight:600; cursor:pointer; }
.v3d-hit-dot { display:inline-block; width:8px; height:8px; border-radius:50%; background:var(--v3d-hit-col, #E91E63); flex-shrink:0; }
.v3d-hit:hover, .v3d-hit.on { background:var(--v3d-hit-col, #E91E63); border-color:var(--v3d-hit-col, #E91E63); color:#fff; }
.v3d-hit:hover .v3d-hit-dot, .v3d-hit.on .v3d-hit-dot { background:#fff; }
.v3d-hit-x { display:inline-flex; align-items:center; justify-content:center; width:14px; height:14px; border-radius:50%; font-size:0.8rem; line-height:1; opacity:0.72; margin-left:1px; }
.v3d-hit-x:hover { background:rgba(0,0,0,0.2); opacity:1; }
.v3d-hit code { font-family:'IBM Plex Mono',ui-monospace,SFMono-Regular,Menlo,monospace; font-size:0.74rem; font-weight:500; opacity:0.88; }
.v3d-find-msg { color:#6B7785; font-size:0.78rem; }
.v3d-find-msg.miss { color:#B03A2E; }
@media (max-width:640px) {
  .v3d-find-in { flex:1 1 100%; max-width:100%; width:100%; height:36px; font-size:16px !important; }
  .v3d-find-btn, .v3d-find-ctl label.v3d-find-cb { height:34px; padding:0 0.65rem; font-size:0.78rem; }
  .v3d-hit { min-height:32px; padding:0.25rem 0.6rem; }
}`;
    document.head.appendChild(st);
}
function mountViewer3dFindBar(frameId) {
    const id = frameId || 'viewer3d-frame';
    if (id !== 'viewer3d-frame') return;
    const frame = document.getElementById(id);
    if (!frame || document.getElementById('viewer3d-findbar')) return;
    _ensureViewer3dFindCss();
    const wrap = document.createElement('span');
    wrap.id = 'viewer3d-findbar';
    wrap.className = 'v3d-find';
    wrap.innerHTML = `<details class="livia-pop" id="v3d-pop-find"><summary>\uD83D\uDD0D Find in 3D \u25be</summary>`
        + `<div class="livia-pop-panel" style="min-width:min(320px, calc(100vw - 24px));">`
        + `<div class="v3d-find-ctl">`
        + `<input type="search" id="v3d-find-in" class="v3d-find-in" spellcheck="false" autocomplete="off" placeholder="Motif (PPXY) or range (A:120-135)" aria-label="Search sequence motif or residue range in 3D structure">`
        + `<button type="button" id="v3d-find-go" class="v3d-find-btn pri">Highlight</button>`
        + `</div></div></details>`
        + `<button type="button" id="v3d-find-rst" class="v3d-find-btn" title="Reset 3D camera to the full structure">Reset view</button>`;
    const resDiv = document.createElement('div');
    resDiv.id = 'v3d-find-res';
    resDiv.className = 'v3d-find-res';
    resDiv.hidden = true;
    resDiv.setAttribute('aria-live', 'polite');
    resDiv.innerHTML = `<span id="v3d-find-pills" style="display:inline-flex; flex-wrap:wrap; align-items:center; gap:0.3rem 0.4rem;"></span>`
        + `<span id="v3d-find-actions" class="v3d-find-actions" hidden>`
        + `<label class="v3d-find-cb" id="v3d-find-atoms-wrap" title="Show ball-and-stick sidechain atoms on highlighted residues (up to 120 residues)"><input type="checkbox" id="v3d-find-atoms"> Show atoms</label>`
        + `<label class="v3d-find-cb" id="v3d-find-iso-wrap" hidden title="Hide unselected regions in 3D so only the selected domains/interface remain (in natural LIR/cLIR colors)"><input type="checkbox" id="v3d-find-iso"> Isolate in 3D</label>`
        + `<button type="button" id="v3d-find-clr" class="v3d-find-btn" hidden>Clear</button>`
        + `</span>`;
    const colorBar = document.getElementById('viewer3d-colorbar');
    const host = frame.parentElement && frame.parentElement.classList.contains('viewer3d') ? frame.parentElement : frame;
    if (colorBar && colorBar.parentElement === host.parentElement) {
        colorBar.appendChild(wrap);
        colorBar.insertAdjacentElement('afterend', resDiv);
    } else if (host.parentElement) {
        wrap.classList.add('v3d-find-standalone');
        host.parentElement.insertBefore(wrap, host);
        host.parentElement.insertBefore(resDiv, host);
    }
    const inp = wrap.querySelector('#v3d-find-in');
    const popFind = wrap.querySelector('#v3d-pop-find');
    if (popFind && inp) popFind.addEventListener('toggle', () => { if (popFind.open) setTimeout(() => inp.focus(), 20); });
    const runSearch = () => {
        const q = (inp.value || '').trim();
        if (!q) { clearMolstarHighlight(id); return; }
        if (typeof window.liviaTrack === 'function') window.liviaTrack('3d/find');
        const st = _getV3dState(id);
        st.query = q;
        const seqs = parseChainSequences(st.structData, st.fmt);
        const res = searchStructure3d(seqs, q);
        st.hits = res.hits;
        st.activeHitIdx = res.hits.length === 1 ? 0 : -1;
        if (!res.hits.length) {
            st.highlightSpans = [];
            st.autoCompleteNote = '';
            if (st.baseComponents && st.baseComponents.length) applyColorsToMolstarFrame(id, st.baseComponents, st.fmt, null);
            _syncViewer3dFindUi(id, res);
            _emitV3dHighlightChange(id);
            return;
        }
        const spans = res.hits.map(h => ({ chain: h.chain, start: h.start, end: h.end }));
        highlightSpansInMolstar(id, spans, spans);
        _syncViewer3dFindUi(id, res);
    };
    wrap.querySelector('#v3d-find-go').onclick = runSearch;
    resDiv.querySelector('#v3d-find-clr').onclick = () => clearMolstarHighlight(id);
    wrap.querySelector('#v3d-find-rst').onclick = () => resetMolstarCamera(id);
    const atomsCb = resDiv.querySelector('#v3d-find-atoms');
    if (atomsCb) {
        atomsCb.checked = !!_getV3dState(id).showHighlightAtoms;
        atomsCb.onchange = () => { if (typeof window.liviaTrack === 'function') window.liviaTrack('3d/find-atoms'); setMolstarHighlightAtoms(id, atomsCb.checked); };
    }
    const isoCb = resDiv.querySelector('#v3d-find-iso');
    if (isoCb) {
        isoCb.checked = !!_getV3dState(id).isolateHighlight;
        isoCb.onchange = () => { if (typeof window.liviaTrack === 'function') window.liviaTrack('3d/find-isolate'); setMolstarIsolateHighlight(id, isoCb.checked); };
    }
    inp.addEventListener('keydown', (e) => {
        if (e.key === 'Enter') { e.preventDefault(); runSearch(); }
        else if (e.key === 'Escape') { e.preventDefault(); clearMolstarHighlight(id); }
    });
    inp.addEventListener('search', () => { if (!inp.value.trim()) clearMolstarHighlight(id); });
    _syncViewer3dFindUi(id);
}
function _syncViewer3dFindUi(frameId, lastRes) {
    const id = frameId || 'viewer3d-frame';
    if (id !== 'viewer3d-frame') return;
    if (!document.getElementById('viewer3d-findbar')) mountViewer3dFindBar(id);
    const resEl = document.getElementById('v3d-find-res');
    const pillsEl = document.getElementById('v3d-find-pills');
    const actionsEl = document.getElementById('v3d-find-actions');
    const clrBtn = document.getElementById('v3d-find-clr');
    if (!resEl || !pillsEl) return;
    const st = _getV3dState(id);
    const atomsCb = document.getElementById('v3d-find-atoms');
    const atomsWrap = document.getElementById('v3d-find-atoms-wrap');
    if (atomsCb) atomsCb.checked = !!st.showHighlightAtoms;
    const isoCb = document.getElementById('v3d-find-iso');
    const isoWrap = document.getElementById('v3d-find-iso-wrap');
    const hasHl = !!(st.highlightSpans && st.highlightSpans.length);
    const active = hasHl || !!st.query;
    resEl.hidden = !active;
    if (actionsEl) actionsEl.hidden = !active;
    if (atomsWrap) atomsWrap.hidden = !hasHl;
    if (isoCb) isoCb.checked = !!st.isolateHighlight;
    if (isoWrap) isoWrap.hidden = !hasHl;
    if (clrBtn) clrBtn.hidden = !active;
    const esc = _v3dEsc;
    if (!st.hits.length) {
        if (st.query) {
            const seqs = parseChainSequences(st.structData, st.fmt);
            const chTxt = seqs.chains.length ? ` in chain${seqs.chains.length === 1 ? '' : 's'} ${seqs.chains.join(', ')}` : ' (no structure loaded yet)';
            const msg = lastRes && lastRes.kind === 'invalid'
                ? 'Enter amino acid letters (X or . for any residue) or residue numbers (e.g. A:120-135).'
                : `No match for "${st.query}"${chTxt}.`;
            pillsEl.innerHTML = `<span class="v3d-find-msg miss">${esc(msg)}</span>`;
        } else {
            pillsEl.innerHTML = '';
        }
        return;
    }
    const maxPills = 16;
    const chCols = getMolstarChainHighlightColors(id);
    const pills = st.hits.slice(0, maxPills).map((h, i) => {
        const sub = h.seq ? (h.seq.length > 10 ? h.seq.slice(0, 8) + '\u2026' : h.seq) : '';
        const col = chCols[h.chain] || V3D_HL_COLOR;
        const rm = !st.query ? `<span class="v3d-hit-x" data-rm="${i}" title="Remove ${esc(h.label)}" aria-label="Remove ${esc(h.label)}">\u00d7</span>` : '';
        return `<button type="button" class="v3d-hit${st.activeHitIdx === i ? ' on' : ''}" data-hi="${i}" style="--v3d-hit-col:${col}; --v3d-hit-bd:${col}55;" title="Focus ${esc(h.label)}${h.seq ? ' (' + esc(h.seq) + ')' : ''} in 3D"><span class="v3d-hit-dot"></span>${esc(h.label)}${sub ? ` <code>${esc(sub)}</code>` : ''}${rm}</button>`;
    }).join('');
    const allPill = st.hits.length > 1 ? `<button type="button" class="v3d-hit${st.activeHitIdx === -1 ? ' on' : ''}" data-hi="-1" style="--v3d-hit-col:#1A5276; --v3d-hit-bd:#2471A355;">All (${st.hits.length})</button>` : '';
    const extra = st.hits.length > maxPills ? `<span class="v3d-find-msg">+${st.hits.length - maxPills} more</span>` : '';
    const note = st.autoCompleteNote ? `<span class="v3d-find-msg">\u00b7 ${esc(st.autoCompleteNote)}</span>` : '';
    const prefix = st.query ? `<span class="v3d-find-msg">${st.hits.length} match${st.hits.length === 1 ? '' : 'es'}:</span>` : `<span class="v3d-find-msg">Highlighted:</span>`;
    pillsEl.innerHTML = `${prefix}${allPill}${pills}${extra}${note}`;
    pillsEl.querySelectorAll('[data-hi]').forEach((b) => {
        b.onclick = (ev) => {
            const rmEl = ev.target && ev.target.closest ? ev.target.closest('[data-rm]') : null;
            if (rmEl) {
                ev.stopPropagation();
                removeMolstarHighlightHit(id, +rmEl.dataset.rm);
                return;
            }
            const idx = +b.dataset.hi;
            st.activeHitIdx = idx;
            const spans = st.hits.map(h => ({ chain: h.chain, start: h.start, end: h.end }));
            const focus = idx >= 0 && st.hits[idx] ? [{ chain: st.hits[idx].chain, start: st.hits[idx].start, end: st.hits[idx].end }] : spans;
            highlightSpansInMolstar(id, spans, focus, { keepFindUi: true });
            pillsEl.querySelectorAll('[data-hi]').forEach(x => x.classList.toggle('on', +x.dataset.hi === idx));
        };
    });
}
function mountViewer3dPngButton() {
    const frame = document.getElementById('viewer3d-frame');
    if (!frame || document.getElementById('viewer3d-png-btn')) return;
    const fsBtn = frame.parentElement && frame.parentElement.querySelector('button[onclick*="requestFullscreen"]');
    let bar = fsBtn ? fsBtn.parentElement : null;
    if (!bar || bar === frame.parentElement) {
        bar = document.createElement('div');
        bar.style.cssText = 'text-align:right; margin-top:0.3rem;';
        const after = document.getElementById('viewer3d-domkey') || frame;
        after.insertAdjacentElement('afterend', bar);
    }
    const btn = document.createElement('button');
    btn.type = 'button';
    btn.id = 'viewer3d-png-btn';
    btn.textContent = '\u2193 3D PNG';
    const defaultTitle = 'Download a transparent-background PNG snapshot of the current 3D view';
    btn.title = defaultTitle;
    btn.style.cssText = 'padding:0.25rem 0.6rem; border:1px solid #2471A3; border-radius:4px; background:#fff; cursor:pointer; font-size:0.78rem; color:#2471A3; font-weight:600; margin-right:0.35rem;';
    let resetTimer = null;
    btn.onclick = async () => {
        if (btn.disabled) return;
        if (typeof window.liviaTrack === 'function') window.liviaTrack('3d/png');
        clearTimeout(resetTimer);
        const stem = (document.getElementById('result-title')?.textContent || document.getElementById('title')?.textContent || 'livia_3d')
            .replace(/Interaction Analysis Summary\s*[—:-]?\s*/i, '').trim() || 'livia_3d';
        btn.disabled = true;
        btn.textContent = 'Capturing\u2026';
        btn.style.color = '#2471A3';
        btn.style.borderColor = '#2471A3';
        const res = await downloadMolstarPng('viewer3d-frame', `${stem}_3d.png`);
        btn.disabled = false;
        if (res && res.ok) {
            btn.textContent = '\u2193 3D PNG';
            btn.title = defaultTitle;
            btn.style.color = '#2471A3';
            btn.style.borderColor = '#2471A3';
        } else {
            btn.textContent = '\u26a0 3D not ready';
            btn.title = (res && res.error) || defaultTitle;
            btn.style.color = '#B35A12';
            btn.style.borderColor = '#B35A12';
            resetTimer = setTimeout(() => {
                btn.textContent = '\u2193 3D PNG';
                btn.title = defaultTitle;
                btn.style.color = '#2471A3';
                btn.style.borderColor = '#2471A3';
            }, 3200);
        }
    };
    bar.insertBefore(btn, bar.firstChild);
}
function _refreshPageScripts() {
    try {
        if (typeof updateScriptPreview === 'function') updateScriptPreview();
        else if (typeof generateAndDisplayScript === 'function') generateAndDisplayScript();
    } catch (_e) {}
}
function getMolstarScriptSyncLines(scriptType, visibleChains, chainColorFn, hexToRgbFn, frameId) {
    const id = frameId || 'viewer3d-frame';
    const ss = getMolstarSurfaceState(id);
    const rs = getMolstarRenderState(id);
    const out = [];
    const allowed = new Set(visibleChains || []);
    const active = (ss && Array.isArray(ss.chains)) ? ss.chains.filter(ch => allowed.has(ch)) : [];
    const toRgb = typeof hexToRgbFn === 'function' ? hexToRgbFn : (typeof hexToRgbFloat === 'function' ? hexToRgbFloat : null);
    if (active.length) {
        const op = Math.max(0.2, Math.min(1, Number(ss.opacity) || 1));
        const transPct = Math.round((1 - op) * 100);
        const transFrac = (1 - op).toFixed(2);
        const keepCart = !!ss.keepCartoon;
        const cMode = ss.colorMode || 'match';
        const surfHexFor = (ch) => {
            if (cMode === 'white') return '#F1F5F9';
            if (cMode === 'gray') return '#CBD5E1';
            if (cMode === 'custom') return /^#[0-9a-fA-F]{6}$/.test(ss.customColor || '') ? ss.customColor : '#E8ECF2';
            if (cMode === 'chain') {
                if (typeof chainColorFn === 'function') return chainColorFn(ch) || '';
                return (ss.chainColors && ss.chainColors[ch]) || '';
            }
            return '';
        };
        out.push('', '# \u2500\u2500 Surface display \u2500\u2500');
        if (scriptType === 'pymol') {
            for (const ch of active) {
                out.push(`show surface, chain ${ch}`);
                if (!keepCart) out.push(`hide cartoon, chain ${ch}`);
                const hx = surfHexFor(ch);
                if (hx && toRgb) {
                    out.push(`set_color surf_${ch}, ${toRgb(hx)}`);
                    out.push(`set surface_color, surf_${ch}, chain ${ch}`);
                }
                if (op < 0.995) out.push(`set transparency, ${transFrac}, chain ${ch}`);
            }
        } else {
            for (const ch of active) {
                out.push(`surface #1/${ch}`);
                if (!keepCart) out.push(`hide #1/${ch} cartoons`);
                const hx = surfHexFor(ch);
                if (hx) out.push(`color #1/${ch} ${hx} surfaces`);
                if (op < 0.995) out.push(`transparency #1/${ch} ${transPct} surfaces`);
            }
        }
    }
    const sLines = [];
    if (scriptType === 'pymol') {
        if (rs && rs.style === 'soft3d') {
            sLines.push('set ray_trace_mode, 0', 'set specular, 0', 'set spec_count, 0', 'set ambient, 0.5');
        }
        if (rs && rs.ortho) sLines.push('set orthographic, on');
    } else {
        if (rs && rs.style === 'soft3d') {
            sLines.push('graphics silhouettes false', 'material dull');
        }
        if (rs && rs.ortho) sLines.push('camera ortho');
    }
    if (sLines.length) out.push('', '# \u2500\u2500 Rendering style \u2500\u2500', ...sLines);
    return out;
}
function _pushSurfaceState(frameId) {
    const id = frameId || 'viewer3d-frame';
    const st = _getV3dState(id);
    const frame = document.getElementById(id);
    if (frame && frame.contentWindow) {
        _postToFrame(frame, { type: 'updateSurfaceState', surfaceState: _getSurfacePayload(st) });
    }
    _refreshPageScripts();
}
function setMolstarChainSurface(frameId, chain, on) {
    const id = frameId || 'viewer3d-frame';
    const st = _getV3dState(id);
    const ch = String(chain || '');
    if (!ch) return;
    if (on) st.surfaceChains.add(ch);
    else st.surfaceChains.delete(ch);
    _syncViewer3dSurfaceUi(id);
    _pushSurfaceState(id);
}
function _surfacePolymerChains(st) {
    const map = new Map();
    for (const c of (st && st.baseComponents) || []) {
        if (!c || !c.chain || c.isIon || c.isHighlightStick || c.stick) continue;
        const span = (c.ranges || []).reduce((acc, r) => acc + Math.max(0, (r.end - r.start + 1)), 0);
        const prev = map.get(c.chain);
        if (!prev || span > prev.span) map.set(c.chain, { chain: c.chain, color: c.color || '#64748b', span });
    }
    return [...map.values()].sort((a, b) => a.chain.localeCompare(b.chain));
}
function setMolstarAllSurface(frameId, on) {
    const id = frameId || 'viewer3d-frame';
    const st = _getV3dState(id);
    st.surfaceChains.clear();
    if (on) {
        for (const info of _surfacePolymerChains(st)) st.surfaceChains.add(info.chain);
    }
    _syncViewer3dSurfaceUi(id);
    _pushSurfaceState(id);
}
function invertMolstarSurface(frameId) {
    const id = frameId || 'viewer3d-frame';
    const st = _getV3dState(id);
    const next = new Set();
    for (const info of _surfacePolymerChains(st)) {
        if (!st.surfaceChains.has(info.chain)) next.add(info.chain);
    }
    st.surfaceChains = next;
    _syncViewer3dSurfaceUi(id);
    _pushSurfaceState(id);
}
function setMolstarSurfaceOptions(frameId, opts) {
    const id = frameId || 'viewer3d-frame';
    const st = _getV3dState(id);
    if (opts && typeof opts.opacity === 'number' && Number.isFinite(opts.opacity)) {
        st.surfaceOpacity = Math.max(0.2, Math.min(1, opts.opacity));
    }
    if (opts && typeof opts.keepCartoon === 'boolean') {
        st.surfaceKeepCartoon = opts.keepCartoon;
        if (opts.keepCartoon && st.surfaceOpacity > 0.9) st.surfaceOpacity = 0.45;
    }
    if (opts && (opts.type === 'gaussian' || opts.type === 'molecular')) {
        st.surfaceType = opts.type;
    }
    _syncViewer3dSurfaceUi(id);
    _pushSurfaceState(id);
}
function setMolstarSurfaceColor(frameId, mode, customHex) {
    const id = frameId || 'viewer3d-frame';
    const st = _getV3dState(id);
    if (['match', 'chain', 'white', 'gray', 'custom'].includes(mode)) st.surfaceColorMode = mode;
    if (typeof customHex === 'string' && /^#[0-9a-fA-F]{6}$/.test(customHex)) st.surfaceCustomColor = customHex;
    _syncViewer3dSurfaceUi(id);
    _pushSurfaceState(id);
}
function setMolstarRenderStyle(frameId, opts) {
    const id = frameId || 'viewer3d-frame';
    const st = _getV3dState(id);
    if (opts && ['illustrative', 'soft3d', 'crisp3d'].includes(opts.style)) st.renderStyle = opts.style;
    if (opts && typeof opts.ortho === 'boolean') st.cameraOrtho = opts.ortho;
    _syncViewer3dStyleUi(id);
    const frame = document.getElementById(id);
    if (frame && frame.contentWindow) {
        _postToFrame(frame, { type: 'updateRenderStyle', renderStyle: _getRenderPayload(st) });
    }
    _refreshPageScripts();
}
function mountViewer3dStylePop(frameId) {
    const id = frameId || 'viewer3d-frame';
    if (id !== 'viewer3d-frame') return;
    if (document.getElementById('v3d-style-bar')) return;
    const findBar = document.getElementById('viewer3d-findbar');
    const rstBtn = document.getElementById('v3d-find-rst');
    if (!findBar) return;
    if (!document.getElementById('v3d-style-css')) {
        const s = document.createElement('style'); s.id = 'v3d-style-css';
        s.textContent = `.v3d-style-inline { display:inline-flex; flex-wrap:wrap; align-items:center; gap:0.35rem; vertical-align:middle; }
.v3d-style-inline .v3d-seg { display:inline-flex; align-items:center; vertical-align:middle; }
.v3d-style-inline .v3d-seg button { height:28px; box-sizing:border-box; display:inline-flex; align-items:center; line-height:1; }
.v3d-style-inline label.v3d-ortho-cb { display:inline-flex !important; align-items:center; gap:0.3rem; height:28px; box-sizing:border-box; margin:0 !important; padding:0 0.52rem; border:1px solid #DCE3EB; border-radius:6px; background:#fff; color:#17263A; font-family:inherit; font-size:0.76rem; font-weight:600; line-height:1; cursor:pointer; user-select:none; white-space:nowrap; }
.v3d-style-inline label.v3d-ortho-cb:hover { border-color:#2471A3; color:#2471A3; }
.v3d-style-inline label.v3d-ortho-cb:has(input:checked) { background:#1A5276; border-color:#1A5276; color:#fff; }
.v3d-style-inline label.v3d-ortho-cb input { margin:0; width:13px; height:13px; cursor:pointer; accent-color:#1A5276; flex-shrink:0; }`;
        document.head.appendChild(s);
    }
    const wrap = document.createElement('span');
    wrap.className = 'v3d-style-inline';
    wrap.id = 'v3d-style-bar';
    wrap.innerHTML = `<span class="v3d-seg" role="group" aria-label="Rendering style">`
        + `<button type="button" data-rstyle="illustrative" title="Flat cartoon with crisp black outlines">Illustrative</button>`
        + `<button type="button" data-rstyle="soft3d" title="Soft matte 3D shading without black outlines">Soft 3D</button>`
        + `<button type="button" data-rstyle="crisp3d" title="High-contrast 3D lighting with soft shadows">Crisp 3D</button>`
        + `</span>`
        + `<label class="v3d-find-cb v3d-ortho-cb" title="Orthographic camera projection (flat, zero perspective)"><input type="checkbox" id="v3d-style-ortho"> Ortho</label>`;
    if (rstBtn && rstBtn.parentElement === findBar) findBar.insertBefore(wrap, rstBtn);
    else findBar.appendChild(wrap);
    wrap.querySelectorAll('[data-rstyle]').forEach((b) => {
        b.onclick = () => {
            if (typeof window.liviaTrack === 'function') window.liviaTrack(`3d/style/${b.dataset.rstyle}`);
            setMolstarRenderStyle(id, { style: b.dataset.rstyle });
        };
    });
    const orthoCb = wrap.querySelector('#v3d-style-ortho');
    if (orthoCb) orthoCb.onchange = () => {
        if (typeof window.liviaTrack === 'function') window.liviaTrack(`3d/ortho/${orthoCb.checked ? 'on' : 'off'}`);
        setMolstarRenderStyle(id, { ortho: orthoCb.checked });
    };
    _syncViewer3dStyleUi(id);
}
function _syncViewer3dStyleUi(frameId) {
    const id = frameId || 'viewer3d-frame';
    if (id !== 'viewer3d-frame') return;
    if (!document.getElementById('v3d-style-bar')) mountViewer3dStylePop(id);
    const bar = document.getElementById('v3d-style-bar');
    const orthoCb = document.getElementById('v3d-style-ortho');
    if (!bar) return;
    const st = _getV3dState(id);
    const cur = st.renderStyle || 'illustrative';
    bar.querySelectorAll('[data-rstyle]').forEach((b) => {
        const on = b.dataset.rstyle === cur;
        b.classList.toggle('on', on);
        b.setAttribute('aria-pressed', on ? 'true' : 'false');
    });
    if (orthoCb) orthoCb.checked = !!st.cameraOrtho;
}
function toggleViewer3dSurfaceBar(frameId, forceOpen) {
    const id = frameId || 'viewer3d-frame';
    const st = _getV3dState(id);
    st.surfaceBarOpen = typeof forceOpen === 'boolean' ? forceOpen : !st.surfaceBarOpen;
    _syncViewer3dSurfaceUi(id);
}
function mountViewer3dSurfaceBar(frameId) {
    const id = frameId || 'viewer3d-frame';
    if (id !== 'viewer3d-frame') return;
    if (document.getElementById('v3d-surf-btn') && document.getElementById('viewer3d-surfbar')) return;
    const findBar = document.getElementById('viewer3d-findbar');
    const rstBtn = document.getElementById('v3d-find-rst');
    const frame = document.getElementById(id);
    if (!findBar || !frame || !frame.parentElement) return;
    if (!document.getElementById('v3d-surf-css')) {
        const s = document.createElement('style'); s.id = 'v3d-surf-css';
        s.textContent = `#v3d-surf-btn.v3d-surf-on { background:#1A5276; color:#fff; border-color:#1A5276; }
#v3d-surf-btn[hidden] { display:none; }
#viewer3d-surfbar { display:flex; flex-direction:column; align-items:flex-start; gap:0.36rem; margin:0 0 0.4rem; padding:0.38rem 0.55rem; background:#f8fafc; border:1px solid #DCE3EB; border-radius:6px; font-size:0.78rem; color:#17263A; }
#viewer3d-surfbar[hidden] { display:none; }
.v3d-surf-row { display:flex; align-items:center; flex-wrap:wrap; gap:0.32rem 0.48rem; width:100%; }
.v3d-surf-row[hidden] { display:none; }
.v3d-surf-tag { display:inline-flex; align-items:center; height:26px; font-size:0.74rem; font-weight:700; color:#475569; line-height:1; white-space:nowrap; }
.v3d-surf-sep { width:1px; height:18px; background:#DCE3EB; flex-shrink:0; }
.v3d-surf-chains { display:inline-flex; flex-wrap:wrap; gap:0.28rem; align-items:center; }
.v3d-surf-chip { display:inline-flex; align-items:center; gap:0.26rem; height:26px; box-sizing:border-box; padding:0 0.46rem; border:1px solid #cbd5e1; border-radius:5px; background:#fff; color:#17263A; font:inherit; font-size:0.75rem; font-weight:600; line-height:1; cursor:pointer; white-space:nowrap; }
.v3d-surf-chip:hover { border-color:#2471A3; color:#2471A3; }
.v3d-surf-chip.on { background:#1A5276; border-color:#1A5276; color:#fff; }
.v3d-surf-chip i { display:inline-block; width:8px; height:8px; border-radius:50%; border:1px solid rgba(0,0,0,0.22); flex-shrink:0; }
#v3d-surf-hide { margin-left:auto; height:26px; box-sizing:border-box; display:inline-flex; align-items:center; padding:0 0.48rem; line-height:1; }
#v3d-surf-hex { width:26px; height:26px; box-sizing:border-box; padding:2px; border:1px solid #cbd5e1; border-radius:5px; background:#fff; cursor:pointer; vertical-align:middle; }
#v3d-surf-hex.on { border-color:#1A5276; box-shadow:0 0 0 1px #1A5276; }
#viewer3d-surfbar .v3d-seg { align-items:center; }
#viewer3d-surfbar .v3d-seg button { height:26px; box-sizing:border-box; display:inline-flex; align-items:center; line-height:1; }
#viewer3d-surfbar label.v3d-surf-lbl { display:inline-flex; align-items:center; gap:0.3rem; margin:0; padding:0; height:26px; box-sizing:border-box; line-height:1; font-size:0.76rem; font-weight:500; color:#17263A; cursor:pointer; white-space:nowrap; }
#viewer3d-surfbar label.v3d-surf-lbl input { margin:0; padding:0; vertical-align:middle; flex-shrink:0; }
#viewer3d-surfbar label.v3d-surf-lbl input[type="range"] { width:74px; height:16px; accent-color:#1A5276; cursor:pointer; }
#viewer3d-surfbar label.v3d-surf-lbl span { display:inline-flex; align-items:center; min-width:2.3rem; line-height:1; font-variant-numeric:tabular-nums; }`;
        document.head.appendChild(s);
    }
    if (!document.getElementById('v3d-surf-btn')) {
        const btn = document.createElement('button');
        btn.type = 'button';
        btn.id = 'v3d-surf-btn';
        btn.className = 'v3d-find-btn';
        btn.title = 'Show inline per-chain Surface/Cartoon bar';
        btn.innerHTML = 'Surface &#9662;';
        btn.onclick = () => toggleViewer3dSurfaceBar(id, true);
        if (rstBtn && rstBtn.parentElement === findBar) findBar.insertBefore(btn, rstBtn);
        else findBar.appendChild(btn);
    }
    if (!document.getElementById('viewer3d-surfbar')) {
        const bar = document.createElement('div');
        bar.id = 'viewer3d-surfbar';
        bar.className = 'v3d-bar';
        bar.setAttribute('role', 'region');
        bar.setAttribute('aria-label', 'Per-chain surface controls');
        bar.innerHTML = `<div class="v3d-surf-row" id="v3d-surf-main-row">`
            + `<span class="v3d-surf-tag">Surface</span>`
            + `<span class="v3d-seg" role="group" aria-label="Surface selection">`
            + `<button type="button" id="v3d-surf-all" title="Switch all polymer chains to Surface">All</button>`
            + `<button type="button" id="v3d-surf-none" title="Switch all polymer chains to Cartoon">None</button>`
            + `<button type="button" id="v3d-surf-inv" title="Invert Surface/Cartoon selection">Invert</button>`
            + `</span>`
            + `<span id="v3d-surf-chains" class="v3d-surf-chains"></span>`
            + `<button type="button" id="v3d-surf-hide" class="v3d-find-btn" title="Collapse surface bar">Hide &#9652;</button>`
            + `</div>`
            + `<div class="v3d-surf-row" id="v3d-surf-opts-row" hidden>`
            + `<span class="v3d-seg" role="group" aria-label="Surface type">`
            + `<button type="button" id="v3d-surf-type-gauss" data-stype="gaussian" title="Fast GPU Gaussian surface">Smooth</button>`
            + `<button type="button" id="v3d-surf-type-mol" data-stype="molecular" title="Solvent-excluded molecular surface">Molecular</button>`
            + `</span>`
            + `<span class="v3d-surf-tag">Color</span>`
            + `<span class="v3d-seg" role="group" aria-label="Surface color">`
            + `<button type="button" data-scol="match" title="Match top coloring mode (same as Chain when top mode is Chain)">Match</button>`
            + `<button type="button" data-scol="chain" title="Solid color per chain (independent of top coloring mode)">Chain</button>`
            + `<button type="button" data-scol="white" title="Neutral off-white surface">White</button>`
            + `<button type="button" data-scol="gray" title="Neutral gray surface">Gray</button>`
            + `</span>`
            + `<input type="color" id="v3d-surf-hex" value="#E8ECF2" title="Custom surface color" aria-label="Custom surface color">`
            + `<label class="v3d-surf-lbl" title="Keep cartoon ribbons visible underneath translucent surface"><input type="checkbox" id="v3d-surf-cartoon"> Keep cartoon</label>`
            + `<label class="v3d-surf-lbl" title="Surface opacity (20% to 100%)">Opacity <input type="range" id="v3d-surf-op" min="20" max="100" step="5" value="100"> <span id="v3d-surf-op-v">100%</span></label>`
            + `</div>`;
        frame.parentElement.insertBefore(bar, frame);
        bar.querySelector('#v3d-surf-all').onclick = () => { if (typeof window.liviaTrack === 'function') window.liviaTrack('3d/surface/all'); setMolstarAllSurface(id, true); };
        bar.querySelector('#v3d-surf-none').onclick = () => { if (typeof window.liviaTrack === 'function') window.liviaTrack('3d/surface/none'); setMolstarAllSurface(id, false); };
        bar.querySelector('#v3d-surf-inv').onclick = () => { if (typeof window.liviaTrack === 'function') window.liviaTrack('3d/surface/invert'); invertMolstarSurface(id); };
        bar.querySelector('#v3d-surf-hide').onclick = () => toggleViewer3dSurfaceBar(id, false);
        bar.querySelector('#v3d-surf-type-gauss').onclick = () => { if (typeof window.liviaTrack === 'function') window.liviaTrack('3d/surface/type-gaussian'); setMolstarSurfaceOptions(id, { type: 'gaussian' }); };
        bar.querySelector('#v3d-surf-type-mol').onclick = () => { if (typeof window.liviaTrack === 'function') window.liviaTrack('3d/surface/type-molecular'); setMolstarSurfaceOptions(id, { type: 'molecular' }); };
        bar.querySelectorAll('[data-scol]').forEach((b) => {
            b.onclick = () => { if (typeof window.liviaTrack === 'function') window.liviaTrack(`3d/surface/color-${b.dataset.scol}`); setMolstarSurfaceColor(id, b.dataset.scol); };
        });
        const hexIn = bar.querySelector('#v3d-surf-hex');
        let hexTimer = 0;
        hexIn.oninput = () => {
            clearTimeout(hexTimer);
            hexTimer = setTimeout(() => setMolstarSurfaceColor(id, 'custom', hexIn.value), 60);
        };
        hexIn.onchange = () => {
            clearTimeout(hexTimer);
            if (typeof window.liviaTrack === 'function') window.liviaTrack('3d/surface/color-custom');
            setMolstarSurfaceColor(id, 'custom', hexIn.value);
        };
        const keepCb = bar.querySelector('#v3d-surf-cartoon');
        keepCb.onchange = () => { if (typeof window.liviaTrack === 'function') window.liviaTrack('3d/surface/keep-cartoon'); setMolstarSurfaceOptions(id, { keepCartoon: keepCb.checked }); };
        const opIn = bar.querySelector('#v3d-surf-op');
        let opTimer = 0;
        opIn.oninput = () => {
            const v = Math.round(parseFloat(opIn.value) || 100);
            const lbl = document.getElementById('v3d-surf-op-v');
            if (lbl) lbl.textContent = v + '%';
            clearTimeout(opTimer);
            opTimer = setTimeout(() => setMolstarSurfaceOptions(id, { opacity: v / 100 }), 60);
        };
        opIn.onchange = () => {
            clearTimeout(opTimer);
            if (typeof window.liviaTrack === 'function') window.liviaTrack('3d/surface/opacity');
            setMolstarSurfaceOptions(id, { opacity: (parseFloat(opIn.value) || 100) / 100 });
        };
    }
    _syncViewer3dSurfaceUi(id);
}
function _syncViewer3dSurfaceUi(frameId) {
    const id = frameId || 'viewer3d-frame';
    if (id !== 'viewer3d-frame') return;
    if (!document.getElementById('v3d-surf-btn') || !document.getElementById('viewer3d-surfbar')) mountViewer3dSurfaceBar(id);
    const btn = document.getElementById('v3d-surf-btn');
    const bar = document.getElementById('viewer3d-surfbar');
    const optsRow = document.getElementById('v3d-surf-opts-row');
    const host = document.getElementById('v3d-surf-chains');
    const keepCb = document.getElementById('v3d-surf-cartoon');
    const opIn = document.getElementById('v3d-surf-op');
    const opV = document.getElementById('v3d-surf-op-v');
    const gBtn = document.getElementById('v3d-surf-type-gauss');
    const mBtn = document.getElementById('v3d-surf-type-mol');
    const hexIn = document.getElementById('v3d-surf-hex');
    if (!host || !bar) return;
    const st = _getV3dState(id);
    const chains = _surfacePolymerChains(st);
    const validSet = new Set(chains.map(c => c.chain));
    for (const c of [...st.surfaceChains]) if (!validSet.has(c)) st.surfaceChains.delete(c);
    const nOn = st.surfaceChains.size;
    const isOpen = !!st.surfaceBarOpen;
    bar.hidden = !isOpen;
    if (optsRow) optsRow.hidden = (nOn === 0);
    if (btn) {
        btn.hidden = isOpen;
        btn.innerHTML = nOn ? `Surface (${nOn}) &#9662;` : 'Surface &#9662;';
        btn.setAttribute('aria-expanded', isOpen ? 'true' : 'false');
        btn.classList.toggle('v3d-surf-on', nOn > 0);
    }
    if (gBtn && mBtn) {
        const isMol = st.surfaceType === 'molecular';
        gBtn.classList.toggle('on', !isMol);
        gBtn.setAttribute('aria-pressed', !isMol ? 'true' : 'false');
        mBtn.classList.toggle('on', isMol);
        mBtn.setAttribute('aria-pressed', isMol ? 'true' : 'false');
    }
    const colMode = st.surfaceColorMode || 'match';
    bar.querySelectorAll('[data-scol]').forEach((b) => {
        const on = b.dataset.scol === colMode;
        b.classList.toggle('on', on);
        b.setAttribute('aria-pressed', on ? 'true' : 'false');
    });
    if (hexIn) {
        hexIn.value = st.surfaceCustomColor || '#E8ECF2';
        hexIn.classList.toggle('on', colMode === 'custom');
    }
    if (keepCb) keepCb.checked = !!st.surfaceKeepCartoon;
    const pct = Math.round((st.surfaceOpacity == null ? 1 : st.surfaceOpacity) * 100);
    if (opIn) opIn.value = String(pct);
    if (opV) opV.textContent = pct + '%';
    if (!chains.length) {
        host.innerHTML = '<span class="v3d-note">Load a structure to toggle chain surfaces.</span>';
        return;
    }
    // Update chain chips in-place so clicking never detaches the button or drops focus
    const existing = [...host.querySelectorAll('.v3d-surf-chip')];
    const sameOrder = existing.length === chains.length && existing.every((el, idx) => el.dataset.chain === chains[idx].chain);
    if (!sameOrder) {
        host.innerHTML = '';
        for (const info of chains) {
            const b = document.createElement('button');
            b.type = 'button';
            b.className = 'v3d-surf-chip';
            b.dataset.chain = info.chain;
            const dot = document.createElement('i');
            b.appendChild(dot);
            const txt = document.createElement('span');
            b.appendChild(txt);
            b.onclick = () => { if (typeof window.liviaTrack === 'function') window.liviaTrack('3d/surface/chain'); setMolstarChainSurface(id, info.chain, !st.surfaceChains.has(info.chain)); };
            host.appendChild(b);
        }
    }
    const chips = host.querySelectorAll('.v3d-surf-chip');
    for (let i = 0; i < chains.length; i++) {
        const info = chains[i];
        const b = chips[i];
        const on = st.surfaceChains.has(info.chain);
        b.classList.toggle('on', on);
        b.setAttribute('aria-pressed', on ? 'true' : 'false');
        let lbl = info.chain;
        try {
            if (typeof chainGeneName === 'function') {
                const g = chainGeneName(info.chain);
                if (g && g !== info.chain && g.length <= 16) lbl = info.chain + ' ' + g;
            }
        } catch (_e) {}
        const dot = b.querySelector('i');
        if (dot) dot.style.background = info.color;
        const txt = b.querySelector('span');
        if (txt && txt.textContent !== lbl) txt.textContent = lbl;
        b.title = `Chain ${info.chain}: ${on ? 'Surface (click for Cartoon)' : 'Cartoon (click for Surface)'}`;
    }
}
if (typeof document !== 'undefined') {
    const _initV3dUi = () => { mountViewer3dColorBar(); mountViewer3dFindBar(); mountViewer3dSurfaceBar(); mountViewer3dStylePop(); mountViewer3dPngButton(); };
    if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', _initV3dUi); else _initV3dUi();
}
