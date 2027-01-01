// Arrival counter for external links (never records files, pairs, or queries).
(function () {
    const _isOffline = () => {
        try {
            if (typeof isOfflineMode === 'function' && isOfflineMode()) return true;
            const cb = document.getElementById('offline-mode');
            return !!(cb && cb.checked);
        } catch (_e) { return false; }
    };
    window.liviaTrack = function liviaTrack() {};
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
        if (navigator.webdriver) return;
        const source = arrivalSource();
        if (!source || !(window.goatcounter && window.goatcounter.count)) return;
        const page = (location.pathname.split('/').pop() || 'index.html').replace(/\.html$/, '');
        window.goatcounter.count({ path: `from/${source}/${page}`, title: `${page}.html opened from ${source}`, event: true, no_session: true });
    }, 0), { once: true });
})();
