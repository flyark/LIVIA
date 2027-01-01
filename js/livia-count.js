// GoatCounter counts one visit per page per session (8 hours), so a reader opening fifty models from the Atlas or a
// collaborator's data site is one visit to universal.html. Each arrival from another site also counts as an event named by
// the page and the site it came from, every time: 'from/livia-atlas/universal'. Never the file, pair or query.
// liviaTrack() sends anonymous, cookie-less UI feature click counts (fixed slugs only, no_session: true, 500 ms debounce).
(function () {
    const _featSlugRe = /^[a-z0-9/_-]{2,64}$/;
    const _featLast = new Map();
    const _isOffline = () => {
        try {
            if (typeof isOfflineMode === 'function' && isOfflineMode()) return true;
            const cb = document.getElementById('offline-mode');
            return !!(cb && cb.checked);
        } catch (_e) { return false; }
    };
    const _isLocalHost = () => {
        try {
            if (location.protocol === 'file:') return true;
            return /^(localhost|127\.|\[::1\])/.test(location.hostname);
        } catch (_e) { return true; }
    };
    window.liviaTrack = function liviaTrack(key, title) {
        if (typeof key !== 'string' || !_featSlugRe.test(key)) return;
        if (_isOffline()) return;
        const now = Date.now();
        const prev = _featLast.get(key) || 0;
        if (now - prev < 500) return;
        _featLast.set(key, now);
        const path = `feat/${key}`;
        try {
            if (!Array.isArray(window.__liviaTrackedEvents)) window.__liviaTrackedEvents = [];
            window.__liviaTrackedEvents.push({ path, ts: now });
            if (window.__liviaTrackedEvents.length > 100) window.__liviaTrackedEvents.shift();
        } catch (_e) {}
        if (_isLocalHost()) return;
        if (window.goatcounter && typeof window.goatcounter.count === 'function') {
            try {
                window.goatcounter.count({ path, title: title || `Feature: ${key}`, event: true, no_session: true });
            } catch (_e) {}
        }
    };
    function siteOf(url) {
        const u = new URL(url);
        if (/^(localhost|127\.|\[::1\])/.test(u.hostname)) return 'offline';
        return u.hostname === 'flyark.github.io' ? (u.pathname.split('/')[1] || u.hostname) : u.hostname;
    }
    function dataSiteOf(raw) {
        try {
            const u = new URL(raw, location.href);
            if (/^(localhost|127\.|\[::1\])/.test(u.hostname)) return 'offline';
            // Only attribute known public LIVIA/Atlas/archive hosts — never send arbitrary private/internal ?data= hostnames to analytics (SEC-11).
            if (u.hostname === 'flyark.github.io') return u.pathname.split('/')[1] || u.hostname;
            if (/^(www\.)?(flyrnai\.org|zenodo\.org|osf\.io|files\.osf\.io)$/.test(u.hostname)) return u.hostname;
            return 'external';
        } catch (e) { return 'direct'; }
    }
    function arrivalSource() {
        const nav = performance.getEntriesByType('navigation')[0];
        if (nav && nav.type !== 'navigate') return '';   // a reload or the back button is not another arrival
        const here = siteOf(location.href), data = new URLSearchParams(location.search).get('data');
        try {
            if (document.referrer) {   // the Atlas and the data sites share this origin, so their referrer keeps the path that names them
                const s = siteOf(document.referrer), own = new URL(document.referrer).hostname === location.hostname;
                if (s === here) return '';
                return own || location.search ? s : '';   // a plain page reached from a search engine is an ordinary visit
            }
            if (!location.search) return '';
            return data ? dataSiteOf(data) : 'direct';   // a link with no referrer: only known public hosts or 'external'
        } catch (e) { return location.search ? 'direct' : ''; }
    }
    window.addEventListener('load', () => setTimeout(() => {
        if (_isOffline()) return;
        const source = arrivalSource();
        if (!source || !(window.goatcounter && window.goatcounter.count)) return;
        const page = (location.pathname.split('/').pop() || 'index.html').replace(/\.html$/, '');
        window.goatcounter.count({ path: `from/${source}/${page}`, title: `${page}.html opened from ${source}`, event: true, no_session: true });
    }, 0), { once: true });
})();
