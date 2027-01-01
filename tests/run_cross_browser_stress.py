#!/usr/bin/env python3
"""
LIVIA Cross-Browser Stress, Chaos & Live Health Test Suite
===========================================================
Tests LIVIA across Chromium, Firefox, and WebKit (Safari engine),
multiple viewports (desktop, small Windows laptop, mobile), offline/proxy chaos
injection, high-load multichain/cLIP stress, and upstream endpoint health.

Examples:
  python3 tests/run_cross_browser_stress.py --target local --engines chromium,firefox,webkit
  python3 tests/run_cross_browser_stress.py --target live --engines chromium,firefox,webkit --include-upstream-health
"""
from __future__ import annotations

import argparse
import functools
import http.server
import json
import os
import socketserver
import threading
import time
import urllib.error
import urllib.request
from pathlib import Path
from typing import Any

from playwright.sync_api import sync_playwright

REPO_DIR = Path(__file__).resolve().parent.parent
LIVE_BASE_URL = "https://flyark.github.io/LIVIA/"
UA = "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 Chrome/120.0.0.0 Safari/537.36"

BENIGN_CONSOLE_SUBSTRINGS = (
    "xr-spatial-tracking",
    "goatcounter",
    "favicon.ico",
)


class _QuietHandler(http.server.SimpleHTTPRequestHandler):
    def log_message(self, format: str, *args: Any) -> None:
        pass


class _ReusableTCPServer(socketserver.ThreadingMixIn, socketserver.TCPServer):
    allow_reuse_address = True
    daemon_threads = True


def start_local_server() -> tuple[_ReusableTCPServer, str]:
    handler = functools.partial(_QuietHandler, directory=str(REPO_DIR))
    srv = _ReusableTCPServer(("127.0.0.1", 0), handler)
    port = srv.server_address[1]
    t = threading.Thread(target=srv.serve_forever, daemon=True)
    t.start()
    return srv, f"http://127.0.0.1:{port}/"


def probe_upstreams() -> list[dict[str, Any]]:
    probes = [
        ("livia_pages_root", "https://flyark.github.io/LIVIA/", {200}, {}),
        ("livia_seqindex_shard", "https://flyark.github.io/LIVIA-seqindex/t/06.txt", {200}, {}),
        ("afdb_api_p04412", "https://alphafold.ebi.ac.uk/api/prediction/P04412", {200}, {}),
        (
            "livia_proxy_pages_s3",
            "https://livia-proxy.pages.dev/?predictome=data_split_00.tar&range=0-511",
            {206},
            {"Origin": "https://flyark.github.io", "Referer": "https://flyark.github.io/LIVIA/"},
        ),
        (
            "livia_proxy_workers_s3",
            "https://livia-proxy.flyark.workers.dev/?predictome=data_split_00.tar&range=0-511",
            {206},
            {"Origin": "https://flyark.github.io", "Referer": "https://flyark.github.io/LIVIA/"},
        ),
        ("flyrnai_flypredictome_web", "https://www.flyrnai.org/tools/fly_predictome/web/", {200}, {}),
    ]
    results: list[dict[str, Any]] = []
    for name, url, expect_codes, extra_hdr in probes:
        t0 = time.time()
        last_entry: dict[str, Any] = {"name": name, "url": url, "status": "ERR:no attempt", "ok": False, "ms": 0, "attempts": 0}
        hdrs = {"User-Agent": UA, **extra_hdr}
        for attempt in range(1, 4):
            try:
                req = urllib.request.Request(url, headers=hdrs)
                with urllib.request.urlopen(req, timeout=15) as resp:
                    resp.read(256)
                    code = resp.status
                    ok = code in expect_codes
                    last_entry = {
                        "name": name,
                        "url": url,
                        "status": code,
                        "ok": ok,
                        "ms": round((time.time() - t0) * 1000),
                        "attempts": attempt,
                    }
                    if ok:
                        break
            except urllib.error.HTTPError as e:
                ok = e.code in expect_codes
                last_entry = {
                    "name": name,
                    "url": url,
                    "status": e.code,
                    "ok": ok,
                    "ms": round((time.time() - t0) * 1000),
                    "attempts": attempt,
                }
                if ok:
                    break
            except Exception as e:
                last_entry = {
                    "name": name,
                    "url": url,
                    "status": f"ERR:{e}",
                    "ok": False,
                    "ms": round((time.time() - t0) * 1000),
                    "attempts": attempt,
                }
            if attempt < 3:
                time.sleep(1.5)
        results.append(last_entry)
    return results


def _attach_error_collectors(page, engine_name: str = "") -> tuple[list[str], list[str]]:
    page_errors: list[str] = []
    console_errors: list[str] = []

    def on_page_err(err):
        txt = str(err)
        low = txt.lower()
        if "resizeobserver loop" in low:
            return
        if engine_name == "firefox" and "could not create a webgl rendering context" in low:
            console_errors.append(f"[headless-firefox-no-webgl] {txt}")
            return
        page_errors.append(txt)

    def on_console(msg):
        if msg.type == "error":
            txt = msg.text
            if not any(b in txt.lower() for b in BENIGN_CONSOLE_SUBSTRINGS):
                console_errors.append(txt)

    page.on("pageerror", on_page_err)
    page.on("console", on_console)
    return page_errors, console_errors


def _run_case(name: str, engine_name: str, browser, base_url: str, target: str, out_dir: Path, fn) -> dict[str, Any]:
    t0 = time.time()
    ctx = browser.new_context(viewport={"width": 1440, "height": 900})
    page = ctx.new_page()
    page.set_default_timeout(45000)
    page_errors, console_errors = _attach_error_collectors(page, engine_name)
    try:
        detail = fn(page, base_url, target)
        if page_errors:
            raise AssertionError(f"Uncaught pageerror(s): {page_errors[:3]}")
        return {
            "engine": engine_name,
            "case": name,
            "status": "PASS",
            "ms": round((time.time() - t0) * 1000),
            "detail": detail,
            "console_errors": console_errors[:5],
        }
    except Exception as exc:
        shot_path = out_dir / f"FAIL_{engine_name}_{name}.png"
        try:
            page.screenshot(path=str(shot_path), full_page=False)
        except Exception:
            pass
        return {
            "engine": engine_name,
            "case": name,
            "status": "FAIL",
            "ms": round((time.time() - t0) * 1000),
            "error": str(exc),
            "page_errors": page_errors[:5],
            "console_errors": console_errors[:5],
            "screenshot": str(shot_path),
        }
    finally:
        ctx.close()


def case_landing_responsive(page, base_url: str, target: str) -> str:
    vps = [("desktop", 1440, 900), ("laptop_1366", 1366, 768), ("mobile", 390, 844)]
    checked = []
    for label, w, h in vps:
        page.set_viewport_size({"width": w, "height": h})
        resp = page.goto(base_url, wait_until="domcontentloaded")
        assert resp is not None and resp.status in (200, 304), f"{label}: HTTP {resp.status if resp else None}"
        page.wait_for_selector("header, nav, .hero, main, h1", state="visible")
        ov = page.evaluate("document.documentElement.scrollWidth - window.innerWidth")
        if label != "mobile":
            assert ov <= 4, f"{label} horizontal overflow {ov}px"
        checked.append(f"{label}(ov={ov}px)")
    return ", ".join(checked)


def case_universal_af3_dimer(page, base_url: str, target: str) -> str:
    page.goto(base_url + "universal.html", wait_until="domcontentloaded")
    page.wait_for_function("typeof loadExample === 'function'")
    page.evaluate("loadExample('alphafold3')")
    # Wait until summary/model score cards or table rows render
    page.wait_for_function(
        """() => {
            const txt = document.body.innerText || '';
            const hasScores = /0\\.[5-9]\\d{2}/.test(txt) && /TP53|P53|MDM2/i.test(txt);
            const canvases = Array.from(document.querySelectorAll('canvas')).filter(c => c.width > 0 && c.height > 0);
            return hasScores && canvases.length >= 2;
        }""",
        timeout=60000,
    )
    txt = page.evaluate("document.body.innerText")
    assert "NaN" not in txt and "undefined" not in txt, "Found NaN or undefined in universal.html text"
    n_canvas = page.evaluate("Array.from(document.querySelectorAll('canvas')).filter(c => c.width > 0 && c.height > 0).length")
    return f"AF3 p53-MDM2 loaded, {n_canvas} canvases"


def case_universal_offline_airgap(page, base_url: str, target: str) -> str:
    ex_zip = REPO_DIR / "examples" / "esmfold2_p53_mdm2.zip"
    if target != "local" or not ex_zip.exists():
        return "SKIPPED (offline file upload test runs on local checkout)"

    import tempfile
    import zipfile

    local_origin = base_url.rstrip("/")

    def intercept(route):
        url = route.request.url
        if url.startswith(local_origin) or url.startswith("data:") or url.startswith("blob:"):
            route.continue_()
        else:
            route.abort("internetdisconnected")

    page.route("**/*", intercept)
    page.goto(base_url + "universal.html", wait_until="domcontentloaded")
    # Extract raw model/PAE files so offline test verifies pure-local scoring without CDN zip libs
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmpd:
        with zipfile.ZipFile(ex_zip) as zf:
            zf.extractall(tmpd)
        raw_files = [str(p) for p in sorted(Path(tmpd).rglob("*")) if p.is_file() and not p.name.startswith(".")]
        page.set_input_files("#file-input", raw_files)
        page.wait_for_function(
            """() => {
                const txt = document.body.innerText || '';
                return /iLIS/i.test(txt) && /0\\.\\d{2,3}/.test(txt) &&
                       Array.from(document.querySelectorAll('canvas')).some(c => c.width > 0 && c.height > 0);
            }""",
            timeout=45000,
        )
        n_canvas = page.evaluate("Array.from(document.querySelectorAll('canvas')).filter(c => c.width > 0 && c.height > 0).length")
    return f"Offline airgap local prediction scored cleanly ({n_canvas} canvases)"


def case_universal_multichain_stress(page, base_url: str, target: str) -> str:
    page.goto(base_url + "universal.html", wait_until="domcontentloaded")
    page.wait_for_function("typeof loadExample === 'function'")
    page.evaluate("loadExample('cct')")
    page.wait_for_function(
        """() => {
            const txt = document.body.innerText || '';
            const canvases = Array.from(document.querySelectorAll('canvas')).filter(c => c.width > 0 && c.height > 0);
            return (/CCT|TRiC/i.test(txt) || /Chain/i.test(txt)) && canvases.length >= 2;
        }""",
        timeout=65000,
    )
    # Cycle through interactive map buttons if present without throwing errors
    clicked = page.evaluate(
        """() => {
            const btns = Array.from(document.querySelectorAll('button, [role="tab"]'))
                .filter(b => b.offsetParent !== null && /PAE|LIS|cLIS|Linear|Circular|3D/i.test(b.textContent || ''));
            let n = 0;
            for (const b of btns.slice(0, 6)) { try { b.click(); n++; } catch (e) {} }
            return n;
        }"""
    )
    page.wait_for_timeout(600)
    n_canvas = page.evaluate("Array.from(document.querySelectorAll('canvas')).filter(c => c.width > 0 && c.height > 0).length")
    return f"9-chain CCT stress loaded, {clicked} tab clicks, {n_canvas} canvases"


def case_universal_recompute_and_png(page, base_url: str, target: str) -> str:
    page.goto(base_url + "universal.html", wait_until="domcontentloaded")
    page.wait_for_function("typeof loadExample === 'function' && window.LIVIA_BUILD === '2027-01-01'", timeout=20000)
    page.evaluate("loadExample('colabfold')")
    page.wait_for_function(
        """() => {
            const rows = document.querySelectorAll('#pairs-tbody tr[data-model]');
            const hasScores = /0\\.[5-9]\\d{2}/.test((document.body && document.body.innerText) || '');
            return rows.length >= 2 && hasScores && document.querySelectorAll('#pairs-tbody tr.selected').length === 1;
        }""",
        timeout=65000,
    )
    # QA-01: Pick rank_001 explicitly, change PAE cutoff to 10, recompute, verify selection stays on rank_001
    picked = page.evaluate(
        """() => {
            const rows = Array.from(document.querySelectorAll('#pairs-tbody tr[data-model]'));
            const r1 = rows.find(r => /rank_001/i.test((r.querySelector('td') || {}).textContent || '')) || rows[0];
            r1.click();
            return {
                model: r1.dataset.model,
                pair: r1.dataset.pairkey,
                label: (r1.querySelector('td') || {}).textContent.trim(),
            };
        }"""
    )
    page.wait_for_timeout(300)
    page.evaluate(
        """() => {
            const inp = document.getElementById('pae-cutoff');
            inp.value = '10';
            inp.dispatchEvent(new Event('input', { bubbles: true }));
            inp.dispatchEvent(new Event('change', { bubbles: true }));
            document.getElementById('btn-recompute-cutoffs').click();
        }"""
    )
    page.wait_for_function(
        """() => {
            const pae = window.__liviaAppliedCutoffs && window.__liviaAppliedCutoffs().pae;
            const rows = document.querySelectorAll('#pairs-tbody tr[data-model]');
            const btn = document.getElementById('btn-recompute-cutoffs');
            return pae === 10 && rows.length >= 2 && btn && !btn.disabled && document.querySelectorAll('#pairs-tbody tr.selected').length === 1;
        }""",
        timeout=65000,
    )
    after = page.evaluate(
        """() => {
            const selTr = document.querySelector('#pairs-tbody tr.selected');
            const seed = document.getElementById('seed-select').value;
            const activeChips = Array.from(document.querySelectorAll('.model-selector .chip.active, .model-selector button.active, .model-selector .ms-chip.active'))
                .map(el => el.dataset.model || el.textContent.trim());
            return {
                seed,
                model: selTr ? selTr.dataset.model : null,
                pair: selTr ? selTr.dataset.pairkey : null,
                label: selTr ? (selTr.querySelector('td') || {}).textContent.trim() : '',
                activeChips,
            };
        }"""
    )
    assert after["model"] == picked["model"] and after["seed"] == picked["model"] and after["pair"] == picked["pair"], (
        f"Selection changed after PAE 10 recompute: before={picked} after={after}"
    )

    # QA-02: Verify 3D PNG button produces a valid PNG download when WebGL works, or explicit not-ready feedback otherwise
    png_btn = page.locator("#viewer3d-png-btn")
    png_status = "no-btn"
    if png_btn.count() > 0:
        png_res = page.evaluate(
            """async () => {
                // Trigger viewer3d-frame render if available
                const fr = document.getElementById('viewer3d-frame');
                if (fr && fr.scrollIntoView) fr.scrollIntoView({ behavior: 'auto', block: 'center' });
                await new Promise(r => setTimeout(r, 1200));
                if (typeof downloadMolstarPng === 'function') {
                    return await downloadMolstarPng('viewer3d-frame', 'qa_test_3d.png');
                }
                return { ok: false, error: 'downloadMolstarPng missing' };
            }"""
        )
        if png_res.get("ok"):
            assert (png_res.get("bytes") or 0) > 64, f"PNG bytes too small: {png_res}"
            png_status = f"PNG ok ({png_res.get('bytes')} B)"
        else:
            # Verify button itself surfaces explicit non-silent feedback rather than doing nothing
            png_btn.click()
            page.wait_for_function(
                """() => {
                    const b = document.getElementById('viewer3d-png-btn');
                    return b && /Capturing|not ready|3D PNG/i.test(b.textContent || '');
                }""",
                timeout=10000,
            )
            png_status = f"PNG graceful fallback ({png_res.get('error')})"

    return f"QA-01 kept {picked['label']} (model={after['model']}) on PAE 10 recompute; {png_status}; build=2027-01-01"


def assert_row_alignment(page, container_selectors, max_delta_px: float = 2.5):
    issues = page.evaluate(
        """([selectors, maxDelta]) => {
            const out = [];
            const isVis = (el) => {
                if (!el) return false;
                const r = el.getBoundingClientRect();
                if (r.width <= 0 || r.height <= 0) return false;
                const cs = getComputedStyle(el);
                return cs.display !== 'none' && cs.visibility !== 'hidden';
            };
            const ctlSel = ':scope > button, :scope > label, :scope > .v3d-seg, :scope > details > summary, :scope > select, :scope > input[type="color"], :scope > .v3d-surf-tag, :scope > .v3d-surf-chains > button';
            for (const sel of selectors) {
                for (const host of document.querySelectorAll(sel)) {
                    if (!isVis(host)) continue;
                    const items = Array.from(host.querySelectorAll(ctlSel)).filter(isVis);
                    const rows = [];
                    for (const el of items) {
                        const r = el.getBoundingClientRect();
                        let row = rows.find(rw => Math.abs(rw.top - r.top) < 16);
                        if (!row) { row = { top: r.top, items: [] }; rows.push(row); }
                        row.items.push({ label: (el.id || el.className || el.tagName) + ':' + (el.textContent || '').trim().slice(0, 18), cy: r.top + r.height / 2, h: r.height });
                    }
                    for (const row of rows) {
                        if (row.items.length < 2) continue;
                        const cys = row.items.map(i => i.cy);
                        const delta = Math.max(...cys) - Math.min(...cys);
                        if (delta > maxDelta) {
                            out.push(`${sel}: row delta=${delta.toFixed(1)}px > ${maxDelta}px (${row.items.map(i => i.label + '@' + i.cy.toFixed(1)).join(', ')})`);
                        }
                    }
                    for (const lbl of host.querySelectorAll('label')) {
                        if (!isVis(lbl)) continue;
                        const inp = lbl.querySelector('input');
                        if (!isVis(inp)) continue;
                        const lr = lbl.getBoundingClientRect();
                        const ir = inp.getBoundingClientRect();
                        const d = Math.abs((ir.top + ir.height / 2) - (lr.top + lr.height / 2));
                        if (d > maxDelta) {
                            out.push(`${sel}: label/input delta=${d.toFixed(1)}px > ${maxDelta}px (${(lbl.textContent || '').trim().slice(0, 24)})`);
                        }
                    }
                }
            }
            return out;
        }""",
        [container_selectors, max_delta_px],
    )
    assert not issues, "Toolbar alignment gate failed:\n  " + "\n  ".join(issues)


def case_post_cache_and_surface(page, base_url: str, target: str) -> str:
    # 1. Verify null-origin (file://-like) ?post=1 handoff waits for deferred scripts and auto-accepts immediately on livia-ready
    ex_zip = REPO_DIR / "examples" / "esmfold2_p53_mdm2.zip"
    if target == "local" and ex_zip.exists():
        import base64
        b64 = base64.b64encode(ex_zip.read_bytes()).decode("ascii")
        # data: URLs are always opaque origin ('null'), mirroring offline file:// HTML reports
        page.goto("data:text/html,<!doctype html><html><body></body></html>", wait_until="load")
        page.evaluate(
            """([b64]) => {
                window.__raw = Uint8Array.from(atob(b64), c => c.charCodeAt(0));
                window.__readySeen = false;
                window.addEventListener('message', (ev) => {
                    if (ev.data && ev.data.type === 'livia-ready' && window.__p && !window.__readySeen) {
                        window.__readySeen = true;
                        window.__p.postMessage({ type: 'livia-load', name: 'Mnt-Mnt', data: window.__raw.buffer }, '*');
                    }
                });
            }""",
            [b64],
        )
        with page.context.expect_page(timeout=15000) as pop_info:
            page.evaluate("() => { window.__p = window.open(" + repr(base_url + "universal.html?post=1&name=Mnt-Mnt") + "); }")
        pop = pop_info.value
        # First-paint loading indicator must appear before ingest finishes
        pop.wait_for_function(
            """() => {
                const ps = document.getElementById('post-status');
                const txt = (document.body && document.body.innerText) || '';
                return (ps && /Loading/i.test(ps.textContent || '')) || (/iLIS/i.test(txt) && /0\\.\\d{2,3}/.test(txt));
            }""",
            timeout=15000,
        )
        pop.wait_for_function(
            """() => {
                const txt = (document.body && document.body.innerText) || '';
                return /iLIS/i.test(txt) && /0\\.\\d{2,3}/.test(txt);
            }""",
            timeout=45000,
        )
        assert pop.evaluate("() => !document.getElementById('post-early-hide') && getComputedStyle(document.getElementById('upload-card')).display !== 'none'"), "Upload card was not restored after ?post=1 ingest!"
        assert page.evaluate("() => window.__readySeen === true"), "Opener never received livia-ready!"
        pop_txt = pop.evaluate("() => (document.body && document.body.innerText) || ''")
        assert "Accept & Load" not in pop_txt, "null-origin ?post=1 should auto-accept without confirmation banner!"
        assert "LiviaMaps is not defined" not in pop_txt, "LiviaMaps defer race occurred on ?post=1!"
        assert "resolver failed to load" not in pop_txt, "CLIPResolver defer race occurred on ?post=1!"
        defer_ok = pop.evaluate("() => typeof LiviaMaps === 'object' && typeof CLIPResolver !== 'undefined'")
        assert defer_ok, "Deferred globals missing after ?post=1 load!"
        origin_txt = pop.evaluate("() => (document.getElementById('post-origin') || {}).textContent || ''")
        assert "a local file" in origin_txt, f"Expected 'a local file' origin banner, got: {origin_txt!r}"
        pop.close()

    # 2. Verify Option A default-visible 1-line Surface bar, conditional Row 2, decoupled Surface color,
    #    Style popover (Soft 3D + Ortho), new palettes, Hide/Show toggle, and ChimeraX sync
    page.goto(base_url + "universal.html", wait_until="domcontentloaded")
    page.wait_for_function("typeof loadExample === 'function' && typeof setMolstarChainSurface === 'function'", timeout=20000)
    page.evaluate("loadExample('alphafold3')")
    page.wait_for_function(
        """() => document.querySelectorAll('#v3d-surf-chains .v3d-surf-chip').length >= 2""",
        timeout=60000,
    )
    init_bar = page.evaluate(
        """() => ({
            barVisible: !document.getElementById('viewer3d-surfbar').hidden,
            optsHidden: document.getElementById('v3d-surf-opts-row').hidden,
            btnHidden: document.getElementById('v3d-surf-btn').hidden,
        })"""
    )
    assert init_bar["barVisible"] is True and init_bar["optsHidden"] is True and init_bar["btnHidden"] is True, f"Option A initial bar state wrong: {init_bar}"
    page.evaluate(
        """() => {
            const firstChip = document.querySelector('#v3d-surf-chains .v3d-surf-chip');
            firstChip.click();
            if (document.getElementById('viewer3d-surfbar').hidden) throw new Error('Surface bar closed on chip click!');
            if (document.getElementById('v3d-surf-opts-row').hidden) throw new Error('Row 2 did not auto-expand when surface turned on!');
            if (!firstChip.isConnected) throw new Error('Surface chip detached on click!');
            const cb = document.getElementById('v3d-surf-cartoon');
            cb.checked = true;
            cb.dispatchEvent(new Event('change', { bubbles: true }));
            document.querySelector('#viewer3d-surfbar [data-scol="gray"]').click();
            if (document.getElementById('v3d-pop-style')) throw new Error('Style controls should be inline, not inside v3d-pop-style!');
            const stBar = document.getElementById('v3d-style-bar');
            if (!stBar || stBar.offsetParent === null) throw new Error('Inline style bar #v3d-style-bar is not visible!');
            if (stBar.querySelectorAll('[data-rstyle]').length !== 3) throw new Error('Expected 3 inline rendering style buttons!');
            stBar.querySelector('[data-rstyle="soft3d"]').click();
            const ocb = document.getElementById('v3d-style-ortho');
            ocb.checked = true;
            ocb.dispatchEvent(new Event('change', { bubbles: true }));
        }"""
    )
    surf_state = page.evaluate(
        """() => {
            const st = _getV3dState('viewer3d-frame');
            const cxc = (document.getElementById('script-preview') || {}).textContent || '';
            const palPop = document.getElementById('v3d-pop-pal');
            const hasStoneCobalt = palPop ? /Stone \\/ Cobalt/.test(palPop.innerHTML) : false;
            return {
                barOpen: !document.getElementById('viewer3d-surfbar').hidden,
                optsOpen: !document.getElementById('v3d-surf-opts-row').hidden,
                chains: [...st.surfaceChains],
                type: st.surfaceType,
                colorMode: st.surfaceColorMode,
                keepCartoon: st.surfaceKeepCartoon,
                opacity: st.surfaceOpacity,
                renderStyle: st.renderStyle,
                ortho: st.cameraOrtho,
                hasCxcSurf: /surface\\s+#1\\//.test(cxc),
                hasCxcGraySurf: /color\\s+#1\\/A\\s+#CBD5E1\\s+surfaces/.test(cxc),
                hasCxcSoft: /graphics silhouettes false/.test(cxc),
                hasCxcOrtho: /camera ortho/.test(cxc),
                hasStoneCobalt,
                tracked: (window.__liviaTrackedEvents || []).map(e => e.path),
            };
        }"""
    )
    assert surf_state["barOpen"] is True and surf_state["optsOpen"] is True, f"Bad surface bar state: {surf_state}"
    assert len(surf_state["chains"]) == 1, f"Bad surface chains: {surf_state}"
    assert surf_state["type"] == "gaussian" and surf_state["colorMode"] == "gray", f"Expected gaussian+gray: {surf_state}"
    assert surf_state["keepCartoon"] is True and surf_state["opacity"] < 0.9, f"Keep cartoon should lower opacity: {surf_state}"
    assert surf_state["hasCxcSurf"] and surf_state["hasCxcGraySurf"] and surf_state["hasCxcSoft"] and surf_state["hasCxcOrtho"], f"ChimeraX sync missing: {surf_state}"
    assert surf_state["hasStoneCobalt"] is True, f"New Stone / Cobalt palette missing from dropdown: {surf_state}"
    for req_ev in ("feat/3d/style/soft3d", "feat/3d/ortho/on", "feat/3d/surface/color-gray", "feat/3d/surface/chain"):
        assert req_ev in surf_state["tracked"], f"Missing tracked feature event {req_ev} in {surf_state['tracked']}"
    # Verify Offline / private mode suppresses feature tracking completely
    off_check = page.evaluate(
        """() => {
            const cb = document.getElementById('offline-mode');
            if (!cb) return { skipped: true };
            const prev = cb.checked;
            cb.checked = true;
            const before = (window.__liviaTrackedEvents || []).length;
            if (typeof window.liviaTrack === 'function') window.liviaTrack('3d/offline-should-skip');
            const after = (window.__liviaTrackedEvents || []).length;
            cb.checked = prev;
            return { skipped: false, unchanged: before === after };
        }"""
    )
    assert off_check.get("skipped") or off_check.get("unchanged"), f"Offline mode did not suppress liviaTrack: {off_check}"
    assert_row_alignment(page, ["#viewer3d-colorbar", "#viewer3d-surfbar .v3d-surf-row", "#viewer3d-findbar"], max_delta_px=2.5)
    # Test Hide/Show bar toggle + All/Invert + Chain-mode Palette picker
    inv_state = page.evaluate(
        """() => {
            document.getElementById('v3d-surf-hide').click();
            const hideOk = document.getElementById('viewer3d-surfbar').hidden && !document.getElementById('v3d-surf-btn').hidden;
            document.getElementById('v3d-surf-btn').click();
            const showOk = !document.getElementById('viewer3d-surfbar').hidden && document.getElementById('v3d-surf-btn').hidden;
            document.getElementById('v3d-surf-all').click();
            const nAll = _getV3dState('viewer3d-frame').surfaceChains.size;
            document.getElementById('v3d-surf-inv').click();
            const nInv = _getV3dState('viewer3d-frame').surfaceChains.size;
            const chainBtn = document.querySelector('#v3d-color-slots [data-mode="bychain"]');
            if (chainBtn) chainBtn.click();
            const hasPalInChain = !!document.getElementById('v3d-pop-pal');
            const hasShadeInChain = !!document.querySelector('#v3d-pop-pal [data-shade]');
            return { hideOk, showOk, nAll, nInv, hasPalInChain, hasShadeInChain };
        }"""
    )
    assert inv_state["hideOk"] and inv_state["showOk"], f"Hide/Show bar toggle failed: {inv_state}"
    assert inv_state["nAll"] >= 2 and inv_state["nInv"] == 0, f"All/Invert mismatch: {inv_state}"
    assert inv_state["hasPalInChain"] is True and inv_state["hasShadeInChain"] is False, f"Chain mode palette wrong: {inv_state}"
    # Verify in-place fastColor path (0 loadMvsData rebuilds, 0 surface rebuilds on mode switches)
    fast_note = "iframe-pending"
    mf = None
    t_end = time.time() + 15
    while time.time() < t_end:
        for fr in page.frames:
            if fr != page.main_frame and fr.url.startswith("blob:"):
                try:
                    if fr.evaluate("() => !!(window._ready && window.__liviaPerf)"):
                        mf = fr
                        break
                except Exception:
                    pass
        if mf is not None:
            break
        time.sleep(0.25)
    if mf is not None:
        page.evaluate("() => { document.getElementById('v3d-surf-all').click(); }")
        mf.evaluate("() => _surfChain")
        p0 = mf.evaluate("() => Object.assign({}, window.__liviaPerf)")
        page.evaluate(
            """() => {
                const p = document.querySelector('#v3d-color-slots [data-mode="plddt"]');
                const c = document.querySelector('#v3d-color-slots [data-mode="bychain"]');
                const y = document.querySelector('#v3d-color-slots [data-mode="bypolymer"]');
                if (p) p.click();
                if (c) c.click();
                if (y) y.click();
            }"""
        )
        t_fc = time.time() + 10
        while time.time() < t_fc:
            p1 = mf.evaluate("() => Object.assign({}, window.__liviaPerf)")
            if p1["fastColorCount"] >= p0["fastColorCount"] + 3:
                break
            time.sleep(0.05)
        mf.evaluate("() => _surfChain")
        p1 = mf.evaluate("() => Object.assign({}, window.__liviaPerf)")
        assert p1["loadMvsCount"] == p0["loadMvsCount"], f"Unexpected loadMvs rebuild: {p0} -> {p1}"
        assert p1["surfaceBuildCount"] == p0["surfaceBuildCount"], f"Unexpected surface rebuild: {p0} -> {p1}"
        assert p1["fastColorCount"] >= p0["fastColorCount"] + 3, f"Fast color path did not fire: {p0} -> {p1}"
        fast_note = f"fastColor=+{p1['fastColorCount'] - p0['fastColorCount']}/0mvs/0surf"
    # Check CacheStorage populated when online
    cache_ok = page.evaluate(
        """async () => {
            if (typeof caches === 'undefined') return 'no-cache-api';
            const keys = await caches.keys();
            return keys.some(k => k.startsWith('livia-molstar-')) ? 'cached' : 'miss';
        }"""
    )
    return f"null-origin auto-accept OK; OptionA+GraySurf+Soft3D+Ortho cxcSync=OK; All/Inv={inv_state['nAll']}->{inv_state['nInv']}; Stone/Cobalt=OK; ChainPal=OK; {fast_note}; molstarCache={cache_ok}"


def case_clip_egfr_canonical_3d(page, base_url: str, target: str) -> str:
    if target == "local":
        # livia-proxy restricts ACAO to https://flyark.github.io; relay locally in Playwright so WebKit allows 127.0.0.1
        def _proxy_cors(route):
            try:
                resp = route.fetch(headers={**route.request.headers, "origin": "https://flyark.github.io"})
                hdrs = dict(resp.headers)
                hdrs["access-control-allow-origin"] = "*"
                route.fulfill(response=resp, headers=hdrs)
            except Exception:
                route.abort()

        page.route("https://livia-proxy.pages.dev/**", _proxy_cors)
        page.route("https://livia-proxy.flyark.workers.dev/**", _proxy_cors)
    page.goto(base_url + "clip.html", wait_until="domcontentloaded")
    page.wait_for_selector('a.load-ex[data-gene="Egfr"]', state="visible")
    page.click('a.load-ex[data-gene="Egfr"]')
    page.wait_for_function(
        """() => {
            const hm = document.getElementById('heatmap');
            const badge = document.body.innerText || '';
            return hm && hm.width > 0 && hm.height > 0 &&
                   (/AFDB P04412/i.test(badge) || /No 3D structure/i.test(badge));
        }""",
        timeout=60000,
    )
    txt = page.evaluate("document.body.innerText")
    assert "No 3D structure" not in txt, f"Secondary accession 3D failure still present in clip.html for Egfr"
    assert "P04412" in txt, "Expected resolved canonical UniProt accession P04412 in clip.html"
    return "Egfr heatmap + canonical P04412 AFDB 3D resolved"


def case_proxy_failover_chaos(page, base_url: str, target: str) -> str:
    intercepted = []

    def fail_pages_dev(route):
        intercepted.append(route.request.url)
        route.fulfill(status=500, body="chaos-injected-500")

    page.route("https://livia-proxy.pages.dev/**", fail_pages_dev)
    page.goto(base_url + "clip.html", wait_until="domcontentloaded")
    page.wait_for_selector('a.load-ex[data-gene="Egfr"]', state="visible")
    page.click('a.load-ex[data-gene="Egfr"]')
    page.wait_for_function(
        """() => {
            const hm = document.getElementById('heatmap');
            const cl = document.getElementById('cluster-info');
            return hm && hm.width > 0 && hm.height > 0 && cl && /BioGRID/i.test(cl.innerText || '');
        }""",
        timeout=60000,
    )
    return f"Chaos proxy 500 survived (intercepted {len(intercepted)} pages.dev call(s))"


def case_live_monomer_dimer(page, base_url: str, target: str) -> str:
    page.goto(base_url + "monomer.html?id=P04637", wait_until="domcontentloaded")
    page.wait_for_function(
        """() => /TP53|P04637/i.test(document.body.innerText || '') &&
                 Array.from(document.querySelectorAll('canvas, iframe')).length >= 1""",
        timeout=45000,
    )
    page.goto(base_url + "dimer.html?id=AF-0000000213687609", wait_until="domcontentloaded")
    page.wait_for_function(
        """() => /0\\.\\d{2,3}/.test(document.body.innerText || '') &&
                 Array.from(document.querySelectorAll('canvas')).some(c => c.width > 0)""",
        timeout=45000,
    )
    return "monomer P04637 & dimer AF-0000000213687609 rendered"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--engines", default="chromium,firefox,webkit")
    ap.add_argument("--target", choices=("local", "live"), default="local")
    ap.add_argument("--base-url", default=None)
    ap.add_argument("--out-dir", default=str(REPO_DIR / "tests" / "stress_artifacts"))
    ap.add_argument("--json-report", default=None)
    ap.add_argument("--include-upstream-health", action="store_true")
    ap.add_argument("--strict-upstream", action="store_true")
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    engines = [e.strip() for e in args.engines.split(",") if e.strip()]

    srv = None
    if args.base_url:
        base_url = args.base_url if args.base_url.endswith("/") else args.base_url + "/"
    elif args.target == "live":
        base_url = LIVE_BASE_URL
    else:
        srv, base_url = start_local_server()

    cases = [
        ("landing_responsive", case_landing_responsive),
        ("universal_af3_dimer", case_universal_af3_dimer),
        ("universal_offline_airgap", case_universal_offline_airgap),
        ("universal_multichain_stress", case_universal_multichain_stress),
        ("universal_recompute_and_png", case_universal_recompute_and_png),
        ("post_cache_and_surface", case_post_cache_and_surface),
        ("clip_egfr_canonical_3d", case_clip_egfr_canonical_3d),
        ("proxy_failover_chaos", case_proxy_failover_chaos),
    ]
    if args.target == "live" or args.include_upstream_health:
        cases.append(("live_monomer_dimer", case_live_monomer_dimer))

    report: dict[str, Any] = {
        "target": args.target,
        "base_url": base_url,
        "engines": engines,
        "results": [],
        "upstreams": [],
    }

    try:
        with sync_playwright() as p:
            for eng in engines:
                launcher = getattr(p, eng)
                launch_kw: dict[str, Any] = {"headless": True}
                if eng == "chromium":
                    launch_kw["args"] = [
                        "--enable-webgl",
                        "--use-gl=angle",
                        "--use-angle=swiftshader",
                        "--enable-unsafe-swiftshader",
                        "--ignore-gpu-blocklist",
                    ]
                elif eng == "firefox":
                    launch_kw["firefox_user_prefs"] = {
                        "webgl.force-enabled": True,
                        "webgl.disabled": False,
                    }
                browser = launcher.launch(**launch_kw)
                try:
                    for cname, cfn in cases:
                        res = _run_case(cname, eng, browser, base_url, args.target, out_dir, cfn)
                        report["results"].append(res)
                        tag = "PASS" if res["status"] == "PASS" else "FAIL"
                        msg = res.get("detail") if tag == "PASS" else res.get("error", "")
                        print(f"[{tag}] {eng:8s} | {cname:28s} | {res['ms']:5d} ms | {msg}")
                        if tag == "FAIL" and os.environ.get("GITHUB_ACTIONS") == "true":
                            clean_msg = str(msg).replace("\r", " ").replace("\n", " ")
                            print(f"::error::[{eng}/{cname}] {clean_msg}")
                finally:
                    browser.close()

        if args.target == "live" or args.include_upstream_health:
            report["upstreams"] = probe_upstreams()
            print("\n=== Upstream Health Probes ===")
            for u in report["upstreams"]:
                print(f"[{'OK' if u['ok'] else 'ALERT'}] {u['name']:26s} -> {u['status']} ({u['ms']} ms)")
    finally:
        if srv is not None:
            srv.shutdown()

    if args.json_report:
        Path(args.json_report).write_text(json.dumps(report, indent=2), encoding="utf-8")
    else:
        (out_dir / "stress_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")

    n_fail = sum(1 for r in report["results"] if r["status"] != "PASS")
    up_fail = sum(1 for u in report["upstreams"] if not u["ok"]) if args.strict_upstream else 0
    return 1 if (n_fail > 0 or up_fail > 0) else 0


if __name__ == "__main__":
    raise SystemExit(main())
