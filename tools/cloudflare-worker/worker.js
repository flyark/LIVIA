// LIVIA CORS proxy — Cloudflare Worker
//
// Usage from client:
//   fetch(`https://livia-proxy.<account>.workers.dev/?url=${encodeURIComponent(targetUrl)}`)
//
// Security model:
//   - Only allowed origins receive an Access-Control-Allow-Origin echo
//   - Only allow-listed target hosts can be proxied (no open relay)
//   - GET only

const ALLOWED_ORIGINS = [
  'https://flyark.github.io',
];

const DEV_ORIGINS = [
  'http://localhost:8765',
  'http://localhost:8000',
  'http://127.0.0.1:8765',
  'http://127.0.0.1:8000',
];

const ALLOWED_TARGET_HOSTS = new Set([
  'www.flyrnai.org',
  'flyrnai.org',
  // AFDB already sends CORS headers, so direct fetch works without the proxy.
  // Listed here as a resilience fallback only.
  'alphafold.ebi.ac.uk',
  // OSF-hosted prediction bundles (FlyPredictome cluster structures) and live OSF 302 storage hosts.
  'osf.io',
  'files.osf.io',
  'files.us.osf.io',
  'files.de.osf.io',
  'files.ca.osf.io',
  'files.au.osf.io',
  'cdn.osf.io',
]);

function isAllowedTargetHost(hostname) {
  return ALLOWED_TARGET_HOSTS.has(String(hostname || '').toLowerCase());
}

function pickAllowOrigin(reqOrigin, env) {
  if (!reqOrigin) return null;
  if (ALLOWED_ORIGINS.includes(reqOrigin)) return reqOrigin;
  if (env && env.ALLOW_LOCALHOST === '1' && DEV_ORIGINS.includes(reqOrigin)) return reqOrigin;
  return null;
}

// Row cap — a safety valve so a pathological page can't run the parser unbounded.
const FP_SUMMARY_MAX_ROWS = 8000;

// The #famdb_summary_results tbody has a fixed 56-column layout (decoded from the rendered rows). We map
// by this list rather than the page's grouped <thead> (which has a 2-row header that doesn't align 1:1)
// or its per-cell debug <script> markers (present on some genes, absent on others — unreliable). If
// FlyPredictome changes the summary columns, update this list; `theadCols` is returned for cross-checking.
const FP_SUMMARY_COLS = [
  'partner_display', 'CompositeScore',
  'iLIS_best', 'iLIS_avg', 'iLISA_best', 'iLISA_avg', 'ipSAE_best', 'ipSAE_avg', 'actifpTM_best', 'actifpTM_avg', 'ipTM_best', 'ipTM_avg',
  'Length_ij', 'fPPI', 'fGI', 'iPPI', 'iGI',
  'id', 'ranks_counts', 'taxon1', 'taxon2', 'fbgn1', 'fbgn2', 'ncbi_gene_id1', 'ncbi_gene_id2', 'gene_symbol1', 'gene_symbol2', 'Protein_Len_A', 'Protein_Len_B',
  'LIS_avg', 'LIS_best', 'LIA_avg', 'LIA_best', 'LIR_avg', 'LIR_best', 'LIpLDDT_avg', 'LIpLDDT_best',
  'cLIS_avg', 'cLIS_best', 'cLIA_avg', 'cLIA_best', 'cLIR_avg', 'cLIR_best', 'cLIpLDDT_avg', 'cLIpLDDT_best',
  'pLDDT_avg', 'pLDDT_best', 'pTM_avg', 'pTM_best', 'iLIA_best', 'iLIA_avg', 'Confidence_avg', 'Confidence_best',
  'directory_name', 'Protein_1_size', 'Protein_2_size',
];

// Fast partner-list endpoint (?fpSummary=<FBgn>).
//
// FlyPredictome's famdb_summary page can be ~80 MB (the partner table is server-rendered into the HTML,
// bloated by a debug <script> per cell; the real data is only ~350 KB). Pulling that into the browser
// per gene-search is a non-starter. Here we fetch it SERVER-SIDE and run it through HTMLRewriter, which
// parses the response as a stream — we never hold the 80 MB in memory, only the extracted cells. The
// result (compact JSON: {cols, rows}) is cached on Cloudflare, so the 80 MB is paid at most once per gene.
//
// Caveat: HTMLRewriter still has to CHUNK through 80 MB, which costs CPU. This needs Workers Paid with a
// raised CPU limit (wrangler.toml `limits.cpu_ms`); on the free 10 ms tier it will time out. On failure
// we return an error status and LIVIA falls back to the "search unavailable" note.
async function handleFpSummary(fbgn, allowOrigin, ctx) {
  const jsonHeaders = (extra) => ({ ...corsHeaders(allowOrigin), 'Content-Type': 'application/json; charset=utf-8', ...(extra || {}) });
  if (!/^FBgn\d+$/i.test(fbgn)) {
    return new Response(JSON.stringify({ error: 'fpSummary expects an FBgn id, e.g. FBgn0010379' }), { status: 400, headers: jsonHeaders() });
  }
  fbgn = fbgn.replace(/^fbgn/i, 'FBgn');   // canonical case — FlyBase ids are case-sensitive, flyrnai 500s on FBGN…

  // Cache lookup (Cloudflare edge cache, keyed by fbgn). Re-echo CORS for the requesting origin.
  const cache = caches.default;
  const cacheKey = new Request('https://livia-proxy.internal/fpSummary/' + fbgn);
  const hit = await cache.match(cacheKey);
  if (hit) {
    const h = new Headers(hit.headers);
    for (const [k, v] of Object.entries(corsHeaders(allowOrigin))) h.set(k, v);
    h.set('X-FP-Cache', 'HIT');
    return new Response(hit.body, { status: hit.status, headers: h });
  }

  const target = 'https://www.flyrnai.org/tools/fly_predictome/web/famdb_summary/' + fbgn + '/';
  let upstream;
  try {
    // Match the plain ?url= proxy exactly — flyrnai 500s on `Accept: text/html`, and cacheEverything lets
    // Cloudflare cache the big upstream fetch too.
    upstream = await fetch(target, {
      headers: { 'User-Agent': 'Mozilla/5.0 (compatible; LIVIA-proxy/1.0; +https://flyark.github.io/LIVIA)', 'Accept': '*/*' },
      cf: { cacheTtl: 3600, cacheEverything: true },
    });
  } catch (e) {
    return new Response(JSON.stringify({ error: 'upstream fetch failed', detail: String(e && e.message || e) }), { status: 502, headers: jsonHeaders() });
  }
  if (!upstream.ok) {
    return new Response(JSON.stringify({ error: 'upstream returned ' + upstream.status }), { status: 502, headers: jsonHeaders() });
  }

  // Streaming extraction of #famdb_summary_results: the thead names (for cross-checking) and the tbody
  // rows (cell text). State is shared across handlers; HTMLRewriter fires them in document order.
  const theadCols = [], rows = [];
  let curRow = null, cell = null, truncated = false;
  const rewriter = new HTMLRewriter()
    .on('#famdb_summary_results thead th', {
      element(el) { cell = ''; el.onEndTag(() => { theadCols.push((cell || '').replace(/\s+/g, ' ').trim()); cell = null; }); },
      text(t) { if (cell !== null) cell += t.text; },
    })
    .on('#famdb_summary_results tbody tr', {
      element(el) {
        if (rows.length >= FP_SUMMARY_MAX_ROWS) { truncated = true; curRow = null; return; }
        curRow = [];
        el.onEndTag(() => { if (curRow && curRow.length) rows.push(curRow); curRow = null; });
      },
    })
    .on('#famdb_summary_results tbody td', {
      element(el) { if (!curRow) return; cell = ''; el.onEndTag(() => { if (curRow) curRow.push((cell || '').replace(/\s+/g, ' ').trim()); cell = null; }); },
      text(t) { if (cell !== null) cell += t.text; },
    });

  try {
    const transformed = rewriter.transform(upstream);
    // Drive the stream to completion but DISCARD the (80 MB) transformed output — reading chunk-by-chunk
    // keeps peak memory to the extracted arrays, not the whole page.
    const reader = transformed.body.getReader();
    for (;;) { const { done } = await reader.read(); if (done) break; }
  } catch (e) {
    return new Response(JSON.stringify({ error: 'extraction failed (likely the Worker CPU/memory limit on a large page)', detail: String(e && e.message || e), rowsSoFar: rows.length }), { status: 507, headers: jsonHeaders() });
  }

  // Name the columns with the known fixed layout when a row has the expected width; otherwise fall back
  // to the raw thead so the caller can at least see what changed.
  const rowWidth = rows[0] ? rows[0].length : 0;
  const cols = (rowWidth === FP_SUMMARY_COLS.length) ? FP_SUMMARY_COLS : theadCols;
  const body = JSON.stringify({ fbgn, cols, colsMatched: rowWidth === FP_SUMMARY_COLS.length, rowWidth, theadCols, rows, count: rows.length, truncated });
  const resp = new Response(body, { status: 200, headers: jsonHeaders({ 'Cache-Control': 'public, max-age=86400', 'X-FP-Cache': 'MISS' }) });
  if (ctx && ctx.waitUntil) ctx.waitUntil(cache.put(cacheKey, resp.clone()));
  return resp;
}

// BioGRID pairwise-interaction check (?biogrid=1&ids=35686,41703,36454&taxId=7227).
//
// The BioGRID key never reaches the client: it lives only as a Cloudflare secret binding
// (env.BIOGRID_KEY, set via `wrangler secret put BIOGRID_KEY` — never in this file, never in
// wrangler.toml, never returned in any response). The client sends only NCBI Gene IDs + taxon ids.
// Gene IDs, not symbols or UniProt's BioGRID links: an ID names one gene in one organism, while only
// reviewed UniProt entries link to BioGRID, so most subunits of e.g. a fly complex would drop out.
// This handler attaches the key server-side and asks BioGRID only for interactions AMONG the listed
// genes (includeInteractors=false), then returns per-pair physical/genetic record counts and PubMed
// ids, plus each gene's BioGRID id for linking — never the key, never the raw BioGRID records.
// Cached per (sorted ids, taxId), since the data changes on BioGRID's release cadence, not per request.
const BG_MAX_GENES = 40;          // a complex catalog page, not a bulk-export endpoint
async function handleBiogrid(reqUrl, allowOrigin, env, ctx) {
  const jsonHeaders = (extra) => ({ ...corsHeaders(allowOrigin), 'Content-Type': 'application/json; charset=utf-8', ...(extra || {}) });
  if (!env.BIOGRID_KEY) {
    return new Response(JSON.stringify({ error: 'BioGRID lookup not configured on this proxy' }), { status: 501, headers: jsonHeaders() });
  }
  const ids = [...new Set((reqUrl.searchParams.get('ids') || '').split(/[,|]/).map(s => s.trim()).filter(s => /^\d+$/.test(s)))].slice(0, BG_MAX_GENES);
  const taxId = (reqUrl.searchParams.get('taxId') || '').trim();
  if (ids.length < 2 || !/^\d+(\|\d+)*$/.test(taxId)) {
    return new Response(JSON.stringify({ error: 'expects ids=GENEID1,GENEID2,... (>=2 NCBI Gene IDs) and taxId=N (or N|M)' }), { status: 400, headers: jsonHeaders() });
  }

  const cache = caches.default;
  // v2: responses carry per-type PubMed ids; bump when the response shape changes so a cached older shape is not served
  const cacheKey = new Request('https://livia-proxy.internal/biogrid-ids-v2/' + taxId + '/' + ids.slice().sort((a, b) => a - b).join(','));
  const hit = await cache.match(cacheKey);
  if (hit) {
    const h = new Headers(hit.headers);
    for (const [k, v] of Object.entries(corsHeaders(allowOrigin))) h.set(k, v);
    h.set('X-BG-Cache', 'HIT');
    return new Response(hit.body, { status: hit.status, headers: h });
  }

  const target = 'https://webservice.thebiogrid.org/interactions/?searchIds=true&includeInteractors=false&geneList='
    + encodeURIComponent(ids.join('|')) + '&taxId=' + encodeURIComponent(taxId)
    + '&format=json&accessKey=' + encodeURIComponent(env.BIOGRID_KEY);   // key attached here only, server-side
  let data;
  try {
    const upstream = await fetch(target, {
      headers: {
        'User-Agent': 'Mozilla/5.0 (compatible; LIVIA-proxy/1.0; +https://flyark.github.io/LIVIA)',
        'Accept': 'application/json',
      },
      cf: { cacheTtl: 86400, cacheEverything: true },
    });
    const ct = (upstream.headers.get('content-type') || '').toLowerCase();
    const raw = await upstream.text();
    if (!upstream.ok || !ct.includes('json')) {
      return new Response(JSON.stringify({
        error: 'BioGRID upstream returned HTTP ' + upstream.status + (ct ? ' (' + ct.split(';')[0] + ')' : ''),
      }), { status: 502, headers: jsonHeaders() });
    }
    data = JSON.parse(raw);
  } catch (e) {
    return new Response(JSON.stringify({ error: 'BioGRID request failed', detail: String(e && e.message || e) }), { status: 502, headers: jsonHeaders() });
  }
  if (data && data.STATUS === 'ERROR') {
    // BioGRID's own error payload may echo query params but never the key — safe to relay as-is.
    return new Response(JSON.stringify({ error: (data.MESSAGES || ['BioGRID request failed']).join(' ') }), { status: 502, headers: jsonHeaders() });
  }

  const idSet = new Set(ids);
  const pairs = {};        // "idA|idB" (numeric order) -> { physical, genetic, pmids }, only genes we were asked about
  const biogridIds = {};   // NCBI Gene ID -> BioGRID gene id (for the page's link-outs)
  for (const rec of Object.values(data || {})) {
    const a = String(rec.ENTREZ_GENE_A || ''), b = String(rec.ENTREZ_GENE_B || '');
    if (!idSet.has(a) || !idSet.has(b)) continue;
    if (rec.BIOGRID_ID_A) biogridIds[a] = String(rec.BIOGRID_ID_A);
    if (rec.BIOGRID_ID_B) biogridIds[b] = String(rec.BIOGRID_ID_B);
    if (a === b) continue;                                  // a self-interaction is not a subunit pair
    const k = [a, b].sort((x, y) => x - y).join('|');
    const p = pairs[k] || (pairs[k] = { physical: 0, genetic: 0, pmids: [], pmidsPhysical: [], pmidsGenetic: [] });
    const genetic = String(rec.EXPERIMENTAL_SYSTEM_TYPE || '').toLowerCase() === 'genetic';
    if (genetic) p.genetic++; else p.physical++;
    const pm = String(rec.PUBMED_ID || '');
    if (/^\d+$/.test(pm)) {
      if (!p.pmids.includes(pm)) p.pmids.push(pm);
      const byType = genetic ? p.pmidsGenetic : p.pmidsPhysical;   // per-type papers for the page's heatmaps
      if (!byType.includes(pm)) byType.push(pm);
    }
  }
  const resp = new Response(JSON.stringify({ ids, taxId, pairs, biogridIds }), { status: 200, headers: jsonHeaders({ 'Cache-Control': 'public, max-age=86400', 'X-BG-Cache': 'MISS' }) });
  if (ctx && ctx.waitUntil) ctx.waitUntil(cache.put(cacheKey, resp.clone()));
  return resp;
}

// AlphaFold Database collaboration archives, read by byte range (?afdbArchive=<folder>/<file>.tar&range=<start>-<end>).
// The LIVIA Atlas opens single AFDB models from EBI's release tars by range. When https://ftp.ebi.ac.uk does not answer (it
// stopped accepting HTTPS in October 2026 while plain HTTP kept serving the same files), the page cannot read http:// itself
// (mixed content), so this route fetches the range over HTTP server-side and returns it over HTTPS. Narrow on purpose: three
// archive folders, .tar files only, one range of at most 64 MB, nothing else on the host.
const AFDB_ARCHIVE_BASE = 'http://ftp.ebi.ac.uk/pub/databases/alphafold/collaborations/nvda/';
const AFDB_ARCHIVE_PATH = /^(heterodimers|homodimers|pandemic_prep)\/[A-Za-z0-9_.-]+\.tar$/;
const AFDB_ARCHIVE_MAX = 64 * 1024 * 1024;
async function handleAfdbArchive(reqUrl, allowOrigin) {
  const text = (status, msg) => new Response(msg, { status, headers: { ...corsHeaders(allowOrigin), 'Content-Type': 'text/plain' } });
  const path = reqUrl.searchParams.get('afdbArchive') || '', m = /^(\d+)-(\d+)$/.exec(reqUrl.searchParams.get('range') || '');
  if (!AFDB_ARCHIVE_PATH.test(path) || path.includes('..')) return text(400, 'afdbArchive expects <heterodimers|homodimers|pandemic_prep>/<file>.tar');
  if (!m) return text(400, 'range expects <start>-<end> (bytes, inclusive)');
  const a = Number(m[1]), b = Number(m[2]);
  if (!(b >= a) || b - a + 1 > AFDB_ARCHIVE_MAX) return text(400, 'range must be one span of at most 64 MB');
  // .tar is on Cloudflare's default cache list: a cacheable subrequest can be fetched whole for the cache and answered 200 without
  // the range. So no caching here, and a 200 (whole file) is cancelled and asked again.
  let upstream;
  for (let t = 0; t < 3; t++) {
    try {
      upstream = await fetch(AFDB_ARCHIVE_BASE + path, {
        headers: { Range: `bytes=${a}-${b}`, 'User-Agent': 'Mozilla/5.0 (compatible; LIVIA-proxy/1.0; +https://flyark.github.io/LIVIA)' },
        cache: 'no-store',
      });
    } catch (e) { return text(502, 'EBI archive fetch failed: ' + (e && e.message || e)); }
    if (upstream.status === 206) break;
    try { upstream.body && upstream.body.cancel(); } catch (e) { /* nothing to cancel */ }
  }
  if (upstream.status !== 206) return text(502, 'EBI archive answered ' + upstream.status + ' (expected 206 for a range)');
  const headers = new Headers(corsHeaders(allowOrigin));
  headers.set('Content-Type', 'application/octet-stream');
  headers.set('X-Content-Type-Options', 'nosniff');
  for (const k of ['Content-Range', 'Content-Length']) { const v = upstream.headers.get(k); if (v) headers.set(k, v); }
  headers.set('Access-Control-Expose-Headers', 'Content-Range');
  headers.set('Cache-Control', 'public, max-age=86400');
  return new Response(upstream.body, { status: 206, headers });
}

// The Human Predictome (Schmid et al. 2025, Walter lab), read by byte range (?predictome=data_split_NN.tar&range=<start>-<end>).
// The lab's public S3 bucket answers ranges but sends no CORS headers, so a page cannot read it; the LIVIA Atlas asks here, one
// pair's models and PAE files (about 0.5 MB) when someone opens the pair in LIVIA. The lab agreed (2026-10-19). Narrow on purpose:
// one bucket, its 100 data_split tars, one range of at most 32 MB, nothing else.
const PREDICTOME_BASE = 'https://predictomes-hsbps-dataset.s3.us-east-1.amazonaws.com/';
const PREDICTOME_PATH = /^data_split_\d{2}\.tar$/;
const PREDICTOME_MAX = 32 * 1024 * 1024;
async function handlePredictome(reqUrl, allowOrigin) {
  const text = (status, msg) => new Response(msg, { status, headers: { ...corsHeaders(allowOrigin), 'Content-Type': 'text/plain' } });
  const path = reqUrl.searchParams.get('predictome') || '', m = /^(\d+)-(\d+)$/.exec(reqUrl.searchParams.get('range') || '');
  if (!PREDICTOME_PATH.test(path)) return text(400, 'predictome expects data_split_NN.tar');
  if (!m) return text(400, 'range expects <start>-<end> (bytes, inclusive)');
  const a = Number(m[1]), b = Number(m[2]);
  if (!(b >= a) || b - a + 1 > PREDICTOME_MAX) return text(400, 'range must be one span of at most 32 MB');
  let upstream;
  for (let t = 0; t < 3; t++) {   // no caching (a cacheable .tar subrequest can come back whole, 200); a 200 is cancelled and asked again
    try {
      upstream = await fetch(PREDICTOME_BASE + path, {
        headers: { Range: `bytes=${a}-${b}`, 'User-Agent': 'Mozilla/5.0 (compatible; LIVIA-proxy/1.0; +https://flyark.github.io/LIVIA)' },
        cache: 'no-store',
      });
    } catch (e) { return text(502, 'Predictome archive fetch failed: ' + (e && e.message || e)); }
    if (upstream.status === 206) break;
    try { upstream.body && upstream.body.cancel(); } catch (e) { /* nothing to cancel */ }
  }
  if (upstream.status !== 206) return text(502, 'Predictome archive answered ' + upstream.status + ' (expected 206 for a range)');
  const headers = new Headers(corsHeaders(allowOrigin));
  headers.set('Content-Type', 'application/octet-stream');
  headers.set('X-Content-Type-Options', 'nosniff');
  for (const k of ['Content-Range', 'Content-Length']) { const v = upstream.headers.get(k); if (v) headers.set(k, v); }
  headers.set('Access-Control-Expose-Headers', 'Content-Range');
  headers.set('Cache-Control', 'public, max-age=86400');
  return new Response(upstream.body, { status: 206, headers });
}

function corsHeaders(allowOrigin) {
  const h = {
    'Access-Control-Allow-Methods': 'GET, OPTIONS',
    'Access-Control-Allow-Headers': 'Content-Type',
    'Access-Control-Max-Age': '86400',
    'Vary': 'Origin',
  };
  if (allowOrigin) h['Access-Control-Allow-Origin'] = allowOrigin;
  return h;
}

const ACTIVE_CONTENT_TYPE_RE = /^\s*(text\/html|image\/svg\+xml|application\/xhtml\+xml|text\/javascript|application\/javascript|application\/x-javascript|text\/xml|application\/xml)\b/i;

export default {
  async fetch(request, env, ctx) {
    const reqOrigin = request.headers.get('Origin') || '';
    const allowOrigin = pickAllowOrigin(reqOrigin, env);

    if (request.method === 'OPTIONS') {
      return new Response(null, { status: 204, headers: corsHeaders(allowOrigin) });
    }

    if (request.method !== 'GET') {
      return new Response('Method not allowed', { status: 405, headers: corsHeaders(allowOrigin) });
    }

    const reqUrl = new URL(request.url);

    // Fast FlyPredictome partner-list endpoint (server-side extract + cache; see handleFpSummary).
    const fpSummaryFbgn = reqUrl.searchParams.get('fpSummary');
    if (fpSummaryFbgn) {
      if (!allowOrigin) {
        return new Response(JSON.stringify({ error: 'Origin not allowed' }), {
          status: 403, headers: { 'Content-Type': 'application/json; charset=utf-8', 'Vary': 'Origin' },
        });
      }
      return handleFpSummary(fpSummaryFbgn, allowOrigin, ctx);
    }

    // AFDB collaboration archives by byte range, over HTTP server-side (see handleAfdbArchive).
    if (reqUrl.searchParams.get('afdbArchive')) return handleAfdbArchive(reqUrl, allowOrigin);
    if (reqUrl.searchParams.get('predictome')) return handlePredictome(reqUrl, allowOrigin);

    // BioGRID pairwise-interaction check by NCBI Gene ID — key attached server-side only; see handleBiogrid.
    if (reqUrl.searchParams.get('biogrid')) {
      if (!allowOrigin) {
        return new Response(JSON.stringify({ error: 'Origin not allowed' }), {
          status: 403, headers: { 'Content-Type': 'application/json; charset=utf-8', 'Vary': 'Origin' },
        });
      }
      return handleBiogrid(reqUrl, allowOrigin, env, ctx);
    }

    const target = reqUrl.searchParams.get('url');
    if (!target) {
      return new Response('LIVIA CORS proxy. Usage: ?url=<encoded target URL>', {
        status: 400, headers: { ...corsHeaders(allowOrigin), 'Content-Type': 'text/plain', 'X-Content-Type-Options': 'nosniff' },
      });
    }

    let curUrl;
    try { curUrl = new URL(target); }
    catch { return new Response('Invalid target URL', { status: 400, headers: corsHeaders(allowOrigin) }); }

    const validateTargetUrl = (u) => {
      if (u.protocol !== 'https:' && u.protocol !== 'http:') return 'Only http/https targets allowed';
      if (u.port !== '') return 'Custom ports not allowed';
      if (!isAllowedTargetHost(u.hostname)) return `Target host not allowed: ${u.hostname}`;
      if (u.protocol === 'http:' && u.hostname !== 'www.flyrnai.org' && u.hostname !== 'flyrnai.org') {
        return 'HTTPS required for this target host';
      }
      return null;
    };

    const initialErr = validateTargetUrl(curUrl);
    if (initialErr) {
      return new Response(initialErr, { status: 403, headers: corsHeaders(allowOrigin) });
    }

    try {
      let upstream = null;
      const MAX_REDIRECTS = 4;
      for (let hop = 0; hop <= MAX_REDIRECTS; hop++) {
        upstream = await fetch(curUrl.toString(), {
          method: 'GET',
          redirect: 'manual',
          headers: {
            'User-Agent': 'Mozilla/5.0 (compatible; LIVIA-proxy/1.0; +https://flyark.github.io/LIVIA)',
            'Accept': '*/*',
          },
          // Cloudflare cache for hot assets (PAE PNG, PDB CIF) — 1 hour
          cf: { cacheTtl: 3600, cacheEverything: true },
        });
        if (upstream.status >= 300 && upstream.status < 400) {
          const loc = upstream.headers.get('Location');
          try { upstream.body && upstream.body.cancel(); } catch (_) {}
          if (!loc || hop === MAX_REDIRECTS) {
            return new Response('Too many redirects or missing Location', { status: 502, headers: corsHeaders(allowOrigin) });
          }
          let nextUrl;
          try { nextUrl = new URL(loc, curUrl); }
          catch { return new Response('Invalid redirect target', { status: 502, headers: corsHeaders(allowOrigin) }); }
          const hopErr = validateTargetUrl(nextUrl);
          if (hopErr) {
            return new Response(`Redirect blocked: ${hopErr}`, { status: 403, headers: corsHeaders(allowOrigin) });
          }
          curUrl = nextUrl;
          continue;
        }
        break;
      }

      const headers = new Headers(corsHeaders(allowOrigin));
      const rawCt = upstream.headers.get('Content-Type') || 'application/octet-stream';
      const safeCt = ACTIVE_CONTENT_TYPE_RE.test(rawCt) ? 'application/octet-stream' : rawCt;
      headers.set('Content-Type', safeCt);
      headers.set('X-Content-Type-Options', 'nosniff');
      headers.set('Content-Security-Policy', "default-src 'none'; sandbox");
      headers.set('Content-Disposition', 'attachment');
      const cl = upstream.headers.get('Content-Length');
      if (cl) headers.set('Content-Length', cl);
      headers.set('Cache-Control', 'public, max-age=3600');

      return new Response(upstream.body, {
        status: upstream.status,
        statusText: upstream.statusText,
        headers,
      });
    } catch (e) {
      return new Response(`Upstream fetch failed: ${e && e.message ? e.message : 'unknown'}`, {
        status: 502, headers: corsHeaders(allowOrigin),
      });
    }
  },
};
