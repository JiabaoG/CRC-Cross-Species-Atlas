/* Keep the live score query mounted while viewing the same-origin atlas. */
(() => {
  'use strict';
  const script = document.currentScript;
  if (!script || !script.src) return;
  const mapPage = new URL('index.html', script.src);
  const key = 'crcLocalAtlasNavigation';
  const byId = id => document.getElementById(id);
  const t = message => window.AtlasI18n ? window.AtlasI18n.t(message) : message;
  const mapTitle = 'Single-cell atlas UMAP';
  const returnLabels = {
    matrix:'← Back to Program Matrix',
    about:'← Back to About',
    methods:'← Back to Data & Methods',
    explorer:'← Back to Model Explorer'
  };
  const returnText = page => t(Object.hasOwn(returnLabels,page) ? returnLabels[page] : returnLabels.explorer);

  function make(tag, text, cls) {
    const node = document.createElement(tag);
    if (text) node.textContent = text;
    if (cls) node.className = cls;
    return node;
  }
  function plainClick(event) {
    return event.button === 0 && !event.ctrlKey && !event.metaKey &&
      !event.shiftKey && !event.altKey && !event.defaultPrevented;
  }
  function addStyle() {
    const style = make('link');
    style.rel = 'stylesheet';
    const url = new URL('nav.css', script.src);
    url.search = new URL(script.src).search;
    style.href = url.href;
    document.head.append(style);
  }

  function setupMap() {
    const large = byId('original-large');
    const imageLink = byId('original-link');
    if (large && imageLink) {
      for (const a of [large, imageLink]) a.removeAttribute('target');
      large.textContent = t('Enlarge reference panel');
      const zoom = make('dialog', '', 'crc-original-dialog');
      zoom.setAttribute('aria-label', t('Figure 2 reference panel'));
      const close = make('button', t('Close reference panel'), 'crc-map-button');
      close.type = 'button';
      close.addEventListener('click', () => zoom.close());
      const img = make('img');
      zoom.append(close, img);
      document.body.append(zoom);
      window.addEventListener('atlas:languagechange', () => {
        large.textContent = t('Enlarge reference panel');
        close.textContent = t('Close reference panel');
        zoom.setAttribute('aria-label',t('Figure 2 reference panel'));
        img.alt = byId('original-image')?.alt || '';
      });
      for (const a of [large, imageLink]) {
        a.addEventListener('click', event => {
          if (!plainClick(event) || typeof zoom.showModal !== 'function') return;
          const image = byId('original-image');
          if (!image || !image.getAttribute('src')) return;
          event.preventDefault();
          img.src = image.currentSrc || image.src;
          img.alt = image.alt;
          zoom.showModal();
        });
      }
    }
    if (location.protocol === 'file:') return;
    let inAtlasDialog = false;
    try {
      inAtlasDialog = window !== window.top && window.frameElement?.parentElement?.classList.contains('crc-atlas-dialog');
    } catch (_) { /* Embedded elsewhere. */ }
    const returnPage = inAtlasDialog ? new URLSearchParams(location.search).get('return_to') : 'explorer';
    const back = make(inAtlasDialog ? 'button' : 'a', returnText(returnPage), 'crc-map-button');
    back.id = 'crc-return-to-origin';
    const host = byId('atlas-return') || document.querySelector('.mast .wrap') || document.body;
    host.append(back);
    if (inAtlasDialog) {
      back.type='button';
      const close = () => window.parent.dispatchEvent(new Event('crc-close-atlas'));
      back.addEventListener('click',close);
      window.addEventListener('keydown',event => {
        if (event.key !== 'Escape' || event.defaultPrevented || document.querySelector('dialog[open]')) return;
        event.preventDefault();
        close();
      });
    } else back.href=new URL('../',mapPage).href;
    window.addEventListener('atlas:languagechange',()=>{back.textContent=returnText(returnPage);});
  }

  function saveQuery() {
    const rows = byId('result-rows');
    if (!rows || !rows.querySelector('button')) return null;
    const value = id => byId(id)?.value;
    const picked = rows.querySelector('button[aria-current="true"]');
    return {
      mode: byId('by-model')?.getAttribute('aria-pressed') === 'true' ? 'model' : 'program',
      model: value('model-select'), lineage: value('lineage-select'), program: value('program-select'),
      pick: picked && {model:picked.dataset.model,lineage:picked.dataset.lineage,program:picked.dataset.program},
      versionOpen: byId('score-version')?.open, programInfoOpen: byId('program-info')?.open,
      table: rows.closest('.table-scroll')?.scrollTop || 0, scroll: window.scrollY
    };
  }
  function restoreQuery(saved) {
    if (!saved) return;
    const rows = byId('result-rows');
    if (!rows) return;
    function restore() {
      if (!rows.querySelector('button')) return false;
      const mode = byId(saved.mode === 'model' ? 'by-model' : 'by-program');
      if (mode && mode.getAttribute('aria-pressed') !== 'true') mode.click();
      function select(id, value) {
        const node = byId(id);
        if (node && node.value !== value && Array.from(node.options).some(o => o.value === value)) {
          node.value = value;
          node.dispatchEvent(new Event('change', {bubbles:true}));
        }
      }
      if (saved.mode === 'model') select('model-select', saved.model);
      select('lineage-select', saved.lineage);
      if (saved.mode === 'program') select('program-select', saved.program);
      const pick = Array.from(rows.querySelectorAll('button')).find(b => typeof saved.pick === 'string'
        ? b.getAttribute('aria-label') === saved.pick
        : saved.pick && b.dataset.model === saved.pick.model &&
          b.dataset.lineage === saved.pick.lineage && b.dataset.program === saved.pick.program);
      if (pick && pick.getAttribute('aria-current') !== 'true') pick.click();
      const version = byId('score-version');
      if (version && typeof saved.versionOpen === 'boolean') version.open = saved.versionOpen;
      const info = byId('program-info');
      if (info && typeof saved.programInfoOpen === 'boolean') info.open = saved.programInfoOpen;
      const scroll = rows.closest('.table-scroll');
      if (scroll) scroll.scrollTop = saved.table || 0;
      window.scrollTo(0, saved.scroll || 0);
      return true;
    }
    if (!restore()) {
      const observer = new MutationObserver(() => {
        if (rows.querySelector('button')) {
          observer.disconnect();
          restore();
        }
      });
      observer.observe(rows, {childList:true, subtree:true});
    }
  }

  function setupHome(shell) {
    let dialog = null, returnLink = null, shown = null, toolbar, back;
    const homeTitle = document.querySelector('title')?.dataset.i18n || 'CRC Cross-Species Single-Cell Atlas';
    const routePrefix = '#umap';
    const withEntry = entry => ({...history.state, [key]:entry});
    function destination() {
      const page = history.state?.[key]?.returnPage;
      if (page==='matrix') return byId('crc-program-matrix')?.open ? page : 'explorer';
      return Object.hasOwn(returnLabels,page) ? page : 'explorer';
    }
    function route(params) {
      const url = new URL(location.href);
      url.hash = routePrefix + (params.size ? '?' + params.toString() : '');
      return url;
    }
    function mapArgs() {
      if (location.hash === routePrefix) return new URLSearchParams();
      return location.hash.startsWith(routePrefix + '?') ?
        new URLSearchParams(location.hash.slice(routePrefix.length + 1)) : null;
    }
    function mapLink(a) {
      if (!a || !a.hasAttribute('href')) return null;
      const url = new URL(a.href, location.href);
      const directory = new URL('./', mapPage).pathname;
      return url.origin === mapPage.origin && [mapPage.pathname, directory, directory.slice(0, -1)].includes(url.pathname) ? url : null;
    }
    function accessibleLinks() {
      for (const a of shell.querySelectorAll('a[target="_blank"]')) {
        if (mapLink(a)) a.removeAttribute('target');
      }
    }
    function exitMap() {
      if (!dialog) return;
      if (history.state?.[key]?.fromScore) {
        history.back();
      } else {
        const url = new URL(location.href);
        url.hash = '';
        history.replaceState(withEntry({score:history.state?.[key]?.score}), '', url);
        render();
      }
    }
    function render() {
      const params = mapArgs();
      if (!params) {
        if (dialog) {
          dialog.close();
          dialog.remove();
          dialog = null;
          shown = null;
          document.documentElement.classList.remove('crc-map-mode');
          if (window.CRCResourcePages) window.CRCResourcePages.syncTitle();
          else document.title = t(homeTitle);
          const trigger = returnLink?.isConnected ? returnLink : byId('crc-umap-open');
          trigger?.focus({preventScroll:true});
        }
        return;
      }
      const url = new URL(mapPage);
      url.search = params.toString();
      const returnPage=destination();
      if (returnPage!=='explorer') url.searchParams.set('return_to',returnPage);
      if (shown === url.href) return;
      if (!dialog) {
        dialog = make('dialog', '', 'crc-atlas-dialog');
        dialog.setAttribute('aria-label',t(mapTitle));
        toolbar = make('nav', '', 'crc-map-toolbar');
        toolbar.setAttribute('aria-label',t('Atlas navigation'));
        back = make('button',returnText(returnPage),'crc-map-button');
        back.type = 'button';
        back.addEventListener('click', exitMap);
        toolbar.append(back);
        dialog.append(toolbar);
        document.body.append(dialog);
        dialog.addEventListener('cancel', event => { event.preventDefault(); exitMap(); });
        dialog.showModal();
        document.documentElement.classList.add('crc-map-mode');
        document.title = t(mapTitle);
      }
      dialog.querySelector('iframe')?.remove();
      const frame = make('iframe');
      frame.title = t('Interactive single-cell UMAP');
      frame.src = url.href; // Set the initial source before insertion to avoid an extra history entry.
      toolbar.hidden=false;
      frame.addEventListener('load',()=>{
        const inner = frame.contentDocument?.getElementById('crc-return-to-origin');
        if (inner) {
          if (document.activeElement===back) inner.focus({preventScroll:true});
          toolbar.hidden=true;
        }
      },{once:true});
      dialog.append(frame);
      shown = url.href;
    }
    accessibleLinks();
    const observer = new MutationObserver(accessibleLinks);
    observer.observe(shell, {childList:true, subtree:true, attributes:true, attributeFilter:['href']});
    document.addEventListener('click', event => {
      if (!plainClick(event) || typeof HTMLDialogElement === 'undefined' ||
          typeof HTMLDialogElement.prototype.showModal !== 'function') return;
      const anchor = event.target.closest('a');
      const matrixAction=anchor?.matches('#crc-program-matrix .gep-selected-program');
      if (!anchor || (!matrixAction && !shell.contains(anchor))) return;
      const link = mapLink(anchor);
      if (!link) return;
      event.preventDefault();
      const menu = anchor.closest('.atlas-menu');
      returnLink = menu?.querySelector('summary') || anchor;
      if (menu) menu.open = false;
      const entry = {score:saveQuery(),returnPage:matrixAction?'matrix':window.CRCResourcePages?.active() || 'explorer'};
      history.replaceState(withEntry(entry), '', location.href);
      history.pushState(withEntry({...entry, fromScore:true}), '', route(link.searchParams));
      render();
    });
    window.addEventListener('atlas:languagechange', () => {
      if (!dialog) return;
      document.title=t(mapTitle);
      dialog.setAttribute('aria-label',t(mapTitle));
      toolbar.setAttribute('aria-label',t('Atlas navigation'));
      back.textContent=returnText(destination());
      const frame=dialog.querySelector('iframe');
      if (frame) frame.title=t('Interactive single-cell UMAP');
    });
    window.addEventListener('popstate', render);
    window.addEventListener('hashchange', render);
    window.addEventListener('crc-close-atlas', exitMap);
    window.addEventListener('pagehide', () => {
      if (!dialog && !mapArgs() && history.state?.[key]) {
        history.replaceState(withEntry({score:saveQuery()}), '', location.href);
      }
    });
    restoreQuery(history.state?.[key]?.score);
    render();
  }
  function start() {
    const shell = byId('atlas-shell');
    if (!shell && !byId('map')) return;
    addStyle();
    if (shell) setupHome(shell); else setupMap();
  }
  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', start, {once:true});
  else start();
})();
