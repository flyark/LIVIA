/**
 * livia-core.js — Shared core utilities for LIVIA tool pages
 *
 * Provides:
 *   esc()                  — HTML escaping
 *   ilisColor()            — iLIS FPR coloring with thresholds
 *   parseResidueRanges()   — parse residue range strings to Set of ints
 *   resSpec()              — ChimeraX residue spec builder
 *   fillGaps()             — fill gaps in residue position sets
 *   filterSmallSegments()  — remove LIR segments below minimum size
 *   getGapFillValue()      — read gap-fill-input element value
 *   getMinSegmentValue()   — read min-segment-input element value
 *   rangesStr()            — compact range string for display
 *   hexToRgba()            — hex color to rgba string
 *   lightenColor()         — lighten a hex color by amount
 *   CORS_PROXIES           — array of CORS proxy URL builders
 *   skipDirectFetch()      — true for hosts that never send CORS headers (go straight to the proxy)
 *   fetchTextViaProxy()    — generic proxy-based fetch with direct-first fallback
 *   fetchStructureTextViaProxy() — PDB/structure fetch that falls back to a gzipped sibling
 *   AA3TO1                 — amino acid 3-letter to 1-letter mapping
 *   LIVIA_PROXY            — address of the LIVIA proxy (the only place it is set)
 */

// ── LIVIA proxy (with automatic primary → backup failover) ──
// The one setting for the proxy address(es). An independent installation deploys tools/cloudflare-worker/worker.js
// to its own Cloudflare account (tools/cloudflare-worker/README.md) and puts its address(es) here, or defines
// window.LIVIA_CONFIG = { proxy: '...' } (or { proxies: ['...', '...'] }) before this script loads.
const LIVIA_PROXIES = (window.LIVIA_CONFIG && Array.isArray(window.LIVIA_CONFIG.proxies) && window.LIVIA_CONFIG.proxies.length)
    ? window.LIVIA_CONFIG.proxies.map(u => String(u).replace(/\/+$/, ''))
    : (window.LIVIA_CONFIG && window.LIVIA_CONFIG.proxy)
        ? [String(window.LIVIA_CONFIG.proxy).replace(/\/+$/, '')]
        : ['https://livia-proxy.pages.dev', 'https://livia-proxy.flyark.workers.dev'];
const LIVIA_PROXY = LIVIA_PROXIES[0];

// ── HTML escaping (full 5-char: safe for both text nodes and single/double-quoted attributes) ──
function esc(s) {
    return String(s == null ? '' : s).replace(/[&<>"']/g, c => (
        { '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]
    ));
}

// ── iLIS FPR coloring (purple/green/amber/gray thresholds) ──
function ilisColor(val, isAvg) {
    // text shades of the band colors, at least 4.5:1 on white and on the table's row highlights
    const color = isAvg
        ? (val >= 0.268 ? '#6B21A8' : val >= 0.120 ? '#0C735C' : val >= 0.072 ? '#875F00' : '#5F6771')
        : (val >= 0.551 ? '#6B21A8' : val >= 0.339 ? '#0C735C' : val >= 0.223 ? '#875F00' : '#5F6771');
    return '<span style="color:' + color + '; font-weight:700;">' + val.toFixed(3) + '</span>';
}

// ── Parse residue ranges: '["107-114","117","120-121"]' → Set of ints (bounded against DoS) ──
function parseResidueRanges(raw) {
    if (!raw || raw === '[]') return new Set();
    let items;
    try { items = JSON.parse(raw); } catch {
        items = String(raw).match(/[\d]+-[\d]+|\d+/g) || [];
    }
    if (!Array.isArray(items)) return new Set();
    const MAX_SPAN = 50000;
    const MAX_TOTAL = 100000;
    const MAX_POS = 200000;
    const positions = new Set();
    for (const item of items) {
        if (positions.size >= MAX_TOTAL) break;
        const s = String(item).trim();
        if (s.includes('-')) {
            const [a, b] = s.split('-').map(Number);
            if (!Number.isFinite(a) || !Number.isFinite(b) || a < 1 || b < a || b > MAX_POS || (b - a) > MAX_SPAN) continue;
            for (let i = a; i <= b && positions.size < MAX_TOTAL; i++) positions.add(i);
        } else {
            const n = parseInt(s, 10);
            if (Number.isFinite(n) && n >= 1 && n <= MAX_POS) positions.add(n);
        }
    }
    return positions;
}

// ── Build ChimeraX residue spec ──
function resSpec(positions, chain) {
    if (positions.size === 0) return '';
    const sorted = [...positions].sort((a, b) => a - b);
    const ranges = [];
    let start = sorted[0], end = sorted[0];
    for (let i = 1; i < sorted.length; i++) {
        if (sorted[i] === end + 1) { end = sorted[i]; }
        else { ranges.push(start === end ? `${start}` : `${start}-${end}`); start = end = sorted[i]; }
    }
    ranges.push(start === end ? `${start}` : `${start}-${end}`);
    return `/${chain}:${ranges.join(',')}`;
}

// ── Read gap-fill input value (default 10) ──
function getGapFillValue() {
    const el = document.getElementById('gap-fill-input');
    return el ? parseInt(el.value) || 10 : 10;
}

// ── Read min-segment input value (default 3) ──
function getMinSegmentValue() {
    const el = document.getElementById('min-segment-input');
    return el ? parseInt(el.value) || 3 : 3;
}

// ── Remove LIR segments shorter than minSize residues ──
function filterSmallSegments(positions, minSize) {
    if (minSize === undefined) minSize = getMinSegmentValue();
    if (minSize <= 1 || positions.size === 0) return positions;
    const sorted = [...positions].sort((a, b) => a - b);
    const segments = [];
    let seg = [sorted[0]];
    for (let i = 1; i < sorted.length; i++) {
        if (sorted[i] === seg[seg.length - 1] + 1) {
            seg.push(sorted[i]);
        } else {
            segments.push(seg);
            seg = [sorted[i]];
        }
    }
    segments.push(seg);
    const result = new Set();
    for (const s of segments) {
        if (s.length >= minSize) {
            for (const r of s) result.add(r);
        }
    }
    return result;
}

// ── Fill gaps for continuous cartoon ──
function fillGaps(positions, maxGap) {
    if (maxGap === undefined) maxGap = getGapFillValue();
    if (positions.size === 0) return new Set();
    const sorted = [...positions].sort((a, b) => a - b);
    const filled = new Set(sorted);
    for (let i = 0; i < sorted.length - 1; i++) {
        const gap = sorted[i + 1] - sorted[i] - 1;
        if (gap > 0 && gap <= maxGap) {
            for (let j = sorted[i] + 1; j < sorted[i + 1]; j++) filled.add(j);
        }
    }
    return filled;
}

// ── Compact range string for display (merges within 15 residues) ──
function rangesStr(positions) {
    if (positions.size === 0) return 'none';
    const sorted = [...positions].sort((a, b) => a - b);
    const ranges = [];
    let start = sorted[0], end = sorted[0];
    for (let i = 1; i < sorted.length; i++) {
        if (sorted[i] <= end + 15) { end = sorted[i]; }
        else { ranges.push(`${start}-${end}`); start = end = sorted[i]; }
    }
    ranges.push(`${start}-${end}`);
    return ranges.join(', ');
}

// ── Hex color to rgba string ──
function hexToRgba(hex, alpha) {
    hex = hex.replace('#', '');
    if (hex.length === 3) hex = hex[0]+hex[0]+hex[1]+hex[1]+hex[2]+hex[2];
    const r = parseInt(hex.substring(0, 2), 16);
    const g = parseInt(hex.substring(2, 4), 16);
    const b = parseInt(hex.substring(4, 6), 16);
    return `rgba(${r},${g},${b},${alpha})`;
}

// ── Lighten a hex color by amount (0–1) ──
function lightenColor(hex, amount) {
    hex = hex.replace('#', '');
    if (hex.length === 3) hex = hex[0]+hex[0]+hex[1]+hex[1]+hex[2]+hex[2];
    const r = parseInt(hex.substring(0, 2), 16);
    const g = parseInt(hex.substring(2, 4), 16);
    const b = parseInt(hex.substring(4, 6), 16);
    return `rgb(${Math.round(r+(255-r)*amount)},${Math.round(g+(255-g)*amount)},${Math.round(b+(255-b)*amount)})`;
}

// ── CORS proxy URL builders & sequential failover helper ──
// The LIVIA proxy, a Cloudflare Pages/Worker deployment (source: tools/cloudflare-worker/worker.js; addresses: LIVIA_PROXIES above).
// Removed: api.codetabs.com / api.allorigins.win — both went offline in 2026.
const CORS_PROXIES = LIVIA_PROXIES.map(base => url => `${base}/?url=${encodeURIComponent(url)}`);

// ── Hosts that never send CORS headers ──
// A direct browser fetch to these always fails, and only after their server has done the full
// work (0.2-1 s per call), so trying direct first just adds that time to every call before the
// proxy retry. Requests to them go straight to the proxy.
const NO_CORS_HOSTS = ['www.flyrnai.org', 'flyrnai.org'];
function skipDirectFetch(url) {
    try { return NO_CORS_HOSTS.includes(new URL(url, location.href).hostname); } catch { return false; }
}

// ── Dual-proxy failover fetch (tries active healthy proxy first, falls over automatically on block/5xx/429/timeout) ──
let _liviaProxyNetworkError = false;
let _liviaProxyIdx = 0;
const _liviaProxyDownUntil = new Map();
function liviaProxyHost() {
    return LIVIA_PROXIES.map(u => {
        try { return new URL(u, location.href).host || u; } catch { return u; }
    }).join(' / ');
}
function liviaProxyBlockedHint() {
    const host = liviaProxyHost();
    return `Could not reach ${host} — your institutional network or firewall may block these proxy hosts. You can still paste the FlyPredictome page source below (View Page Source → Copy → Paste).`;
}
function liviaActiveProxies() {
    const now = Date.now();
    const out = [];
    for (let i = 0; i < LIVIA_PROXIES.length; i++) {
        const base = LIVIA_PROXIES[(_liviaProxyIdx + i) % LIVIA_PROXIES.length];
        if ((_liviaProxyDownUntil.get(base) || 0) <= now) out.push(base);
    }
    return out;
}
async function liviaFetchProxy(pathAndQuery, init = {}, timeoutMs = 12000) {
    _liviaProxyNetworkError = false;
    const suffix = String(pathAndQuery || '').startsWith('/') ? pathAndQuery : ('/' + pathAndQuery);
    const active = liviaActiveProxies();
    const candidates = active.length ? active : LIVIA_PROXIES.map((_, i) => LIVIA_PROXIES[(_liviaProxyIdx + i) % LIVIA_PROXIES.length]);
    let netErrs = 0;
    let lastResp = null;
    for (const base of candidates) {
        const ac = new AbortController();
        const tid = timeoutMs > 0 ? setTimeout(() => ac.abort(), timeoutMs) : null;
        const extSig = init && init.signal;
        const onExt = () => ac.abort();
        if (extSig) {
            if (extSig.aborted) { if (tid) clearTimeout(tid); return null; }
            extSig.addEventListener('abort', onExt, { once: true });
        }
        try {
            const resp = await fetch(base + suffix, { ...init, signal: ac.signal });
            if (resp.ok) {
                _liviaProxyDownUntil.delete(base);
                const idx = LIVIA_PROXIES.indexOf(base);
                if (idx >= 0) _liviaProxyIdx = idx;
                return resp;
            }
            lastResp = resp;
            if (resp.status === 403 || resp.status === 429 || resp.status >= 500) {
                _liviaProxyDownUntil.set(base, Date.now() + 60000);
                if (LIVIA_PROXIES[_liviaProxyIdx] === base && LIVIA_PROXIES.length > 1) {
                    _liviaProxyIdx = (_liviaProxyIdx + 1) % LIVIA_PROXIES.length;
                }
                continue;
            }
            // 4xx (e.g. 400/404): proxy itself answered cleanly; do not mark host down
            return resp;
        } catch (e) {
            if (extSig && extSig.aborted) return null;
            _liviaProxyDownUntil.set(base, Date.now() + 60000);
            if (LIVIA_PROXIES[_liviaProxyIdx] === base && LIVIA_PROXIES.length > 1) {
                _liviaProxyIdx = (_liviaProxyIdx + 1) % LIVIA_PROXIES.length;
            }
            if (e instanceof TypeError || /Failed to fetch|NetworkError|Load failed/i.test(e && e.message || '')) netErrs++;
        } finally {
            if (tid) clearTimeout(tid);
            if (extSig) extSig.removeEventListener('abort', onExt);
        }
    }
    if (netErrs > 0 && netErrs >= candidates.length) _liviaProxyNetworkError = true;
    return lastResp;
}
async function fetchTextViaProxy(url) {
    _liviaProxyNetworkError = false;
    // Try direct first, unless the host is known to refuse cross-site requests
    if (!skipDirectFetch(url)) {
        try {
            const resp = await fetch(url);
            if (resp.ok) return await resp.text();
        } catch {}
    }
    const resp = await liviaFetchProxy('/?url=' + encodeURIComponent(url), {}, 10000);
    if (resp && resp.ok) {
        const text = await resp.text();
        if (text.length > 100) return text;
    }
    return null;
}

// ── Bounded ReadableStream reader (protects against gzip/deflate decompression bombs) ──
async function readBoundedStream(stream, maxBytes) {
    const cap = maxBytes || (128 * 1024 * 1024);
    const reader = stream.getReader();
    const chunks = [];
    let total = 0;
    try {
        while (true) {
            const { done, value } = await reader.read();
            if (done) break;
            if (!value) continue;
            total += value.byteLength;
            if (total > cap) {
                try { await reader.cancel(); } catch {}
                throw new Error(`Decompressed stream exceeded limit (${Math.round(cap / (1024 * 1024))} MB)`);
            }
            chunks.push(value);
        }
    } finally {
        try { reader.releaseLock(); } catch {}
    }
    const out = new Uint8Array(total);
    let off = 0;
    for (const c of chunks) { out.set(c, off); off += c.byteLength; }
    return out.buffer;
}

// ── Fetch + gunzip a resource through the same proxy chain as fetchTextViaProxy ──
// For sources that serve gzip-compressed bytes at a URL, decoded with the browser's built-in
// DecompressionStream — bounded to prevent decompression-bomb OOM.
async function fetchGzipTextViaProxy(url, maxBytes) {
    async function tryDecode(resp) {
        if (!resp || !resp.ok || !resp.body) return null;
        try {
            const ds = new DecompressionStream('gzip');
            const buf = await readBoundedStream(resp.body.pipeThrough(ds), maxBytes || (128 * 1024 * 1024));
            const text = new TextDecoder().decode(buf);
            return text.length > 100 ? text : null;
        } catch { return null; }
    }
    if (!skipDirectFetch(url)) {
        try {
            const text = await tryDecode(await fetch(url));
            if (text) return text;
        } catch {}
    }
    const resp = await liviaFetchProxy('/?url=' + encodeURIComponent(url), {}, 15000);
    if (resp && resp.ok) {
        const text = await tryDecode(resp);
        if (text) return text;
    }
    return null;
}

// ── Fetch a structure file (PDB/CIF) that may live at <url> or <url>.gz ──
// FlyPredictome (flyrnai.org) moved colabfold-output storage to gzip-on-disk in 2026-09, so for
// flyrnai.org try the .gz sibling FIRST to avoid wasting a guaranteed 500 round-trip on the plain path.
async function fetchStructureTextViaProxy(url) {
    if (skipDirectFetch(url) && !/\.gz$/i.test(url)) {
        const gz = await fetchGzipTextViaProxy(url + '.gz');
        if (gz && gz.includes('ATOM')) return gz;
        const direct = await fetchTextViaProxy(url);
        if (direct && direct.includes('ATOM')) return direct;
        return null;
    }
    const direct = await fetchTextViaProxy(url);
    if (direct && direct.includes('ATOM')) return direct;
    const gz = await fetchGzipTextViaProxy(url + '.gz');
    if (gz && gz.includes('ATOM')) return gz;
    return null;
}

// ── Amino acid 3-letter to 1-letter code mapping ──
const AA3TO1 = {ALA:'A',ARG:'R',ASN:'N',ASP:'D',CYS:'C',GLN:'Q',GLU:'E',GLY:'G',HIS:'H',ILE:'I',LEU:'L',LYS:'K',MET:'M',PHE:'F',PRO:'P',SER:'S',THR:'T',TRP:'W',TYR:'Y',VAL:'V'};

// ── Score-table columns with no value in any row ──
// Hides each column of `table` whose cells are empty in every row (hidden rows included: negative pairs count), and names
// them in one line after the table ("Not in this file: …"), so a file without those scores does not show blank columns.
// A column with any value stays, its missing cells shown as they are. Downloads read the data, not the table: unaffected.
function hideEmptyColumns(table) {
    if (!table || !table.tHead || !table.tHead.rows[0]) return [];
    const rows = [...table.tBodies].flatMap((b) => [...b.rows]), blank = (t) => /^[\s—–-]*$/.test(t);
    const gone = [];
    [...table.tHead.rows[0].cells].forEach((th, ci) => {
        const empty = rows.length > 0 && rows.every((r) => !r.cells[ci] || blank(r.cells[ci].textContent));
        th.style.display = empty ? 'none' : ''; rows.forEach((r) => { if (r.cells[ci]) r.cells[ci].style.display = empty ? 'none' : ''; });
        if (empty) gone.push(th.textContent.trim());
    });
    const host = table.parentElement && table.parentElement.tagName === 'DIV' && table.parentElement.children.length === 1 ? table.parentElement : table;
    let note = host.nextElementSibling && host.nextElementSibling.classList.contains('empty-cols-note') ? host.nextElementSibling : null;
    if (!note && gone.length) { note = document.createElement('p'); note.className = 'empty-cols-note'; note.style.cssText = 'font-size:0.78rem; color:#666; margin:0.35rem 0 0;'; host.after(note); }
    if (note) { note.textContent = gone.length ? `Not in this file: ${gone.join(', ')}.` : ''; note.hidden = !gone.length; }
    return gone;
}

// ── Shared Cross-Browser API Cache (memory + IndexedDB, silent fallback in Private Mode / file:// / offline) ──
const LiviaCache = (() => {
    const DB_NAME = 'livia-api-cache-v1', STORE = 'kv', MAX_ENTRIES = 500, OPEN_MS = 350, READ_MS = 200;
    const DEFAULT_TTL = 7 * 86400e3;
    const mem = new Map();
    let dbP = null, failed = false, writes = 0;
    const keyOf = (ns, k) => `${ns}\u0000${k}`;
    const open = () => {
        if (failed || typeof indexedDB === 'undefined') return Promise.resolve(null);
        if (dbP) return dbP;
        dbP = new Promise((resolve) => {
            let done = false;
            const fin = (v) => { if (!done) { done = true; resolve(v); } };
            const t = setTimeout(() => { failed = true; fin(null); }, OPEN_MS);
            try {
                const req = indexedDB.open(DB_NAME, 1);
                req.onupgradeneeded = () => { try { req.result.createObjectStore(STORE, { keyPath: 'k' }); } catch (_e) {} };
                req.onsuccess = () => { clearTimeout(t); fin(req.result); };
                req.onerror = () => { clearTimeout(t); failed = true; fin(null); };
                req.onblocked = () => { clearTimeout(t); failed = true; fin(null); };
            } catch (_e) { clearTimeout(t); failed = true; fin(null); }
        });
        return dbP;
    };
    const prune = (db) => {
        try {
            const st = db.transaction(STORE, 'readwrite').objectStore(STORE);
            const rq = st.getAll();
            rq.onsuccess = () => {
                try {
                    const all = rq.result || [];
                    if (all.length <= MAX_ENTRIES) return;
                    all.sort((a, b) => (a.ts || 0) - (b.ts || 0));
                    const drop = all.length - Math.floor(MAX_ENTRIES * 0.8);
                    for (let i = 0; i < drop; i++) st.delete(all[i].k);
                } catch (_e) {}
            };
        } catch (_e) {}
    };
    const get = async (ns, key, maxAgeMs = DEFAULT_TTL) => {
        const ck = keyOf(ns, key);
        const now = Date.now();
        const mh = mem.get(ck);
        if (mh) {
            if (now - mh.ts <= maxAgeMs) return mh.v;
            mem.delete(ck);
        }
        try {
            const db = await open(); if (!db) return null;
            const rec = await new Promise((resolve) => {
                let done = false;
                const fin = (v) => { if (!done) { done = true; resolve(v); } };
                const t = setTimeout(() => fin(null), READ_MS);
                try {
                    const req = db.transaction(STORE, 'readonly').objectStore(STORE).get(ck);
                    req.onsuccess = () => { clearTimeout(t); fin(req.result || null); };
                    req.onerror = () => { clearTimeout(t); fin(null); };
                } catch (_e) { clearTimeout(t); fin(null); }
            });
            if (rec && now - (rec.ts || 0) <= maxAgeMs) {
                if (mem.size >= MAX_ENTRIES) mem.delete(mem.keys().next().value);
                mem.set(ck, { ts: rec.ts, v: rec.v });
                return rec.v;
            }
        } catch (_e) {}
        return null;
    };
    const set = (ns, key, val) => {
        if (val == null) return;
        const ck = keyOf(ns, key), ts = Date.now();
        if (mem.size >= MAX_ENTRIES) mem.delete(mem.keys().next().value);
        mem.set(ck, { ts, v: val });
        if (failed || typeof indexedDB === 'undefined') return;
        open().then((db) => {
            if (!db) return;
            try {
                db.transaction(STORE, 'readwrite').objectStore(STORE).put({ k: ck, ts, v: val });
                if (++writes % 25 === 0) prune(db);
            } catch (_e) {}
        }).catch(() => {});
    };
    return { get, set };
})();
if (typeof window !== 'undefined') window.LiviaCache = LiviaCache;
