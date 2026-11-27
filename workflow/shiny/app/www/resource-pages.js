/* Resource routes share the mounted explorer session. */
(() => {
  'use strict';
  const routes = {
    explorer: {hash:'#model-explorer', id:'model-scoring', link:'home-model-tab'},
    methods: {hash:'#data-and-methods', id:'home-methods', link:'home-methods-toggle'},
    about: {hash:'#about', id:'home-about', link:'home-about-toggle'}
  };
  const useAtlasRoute = hash => hash === '#umap' || hash.startsWith('#umap?');
  const byId = id => document.getElementById(id);
  const title = 'CRC Cross-Species Single-Cell Atlas';
  const translate = key => window.AtlasI18n?.t(key) ?? key;
  const pages = Object.entries(routes);
  const pagesByHash = new Map(pages.map(([key,page])=>[page.hash,key]));
  let active = null;
  const scroll = new Map();

  function hashTarget(hash) {
    if (!hash || pagesByHash.has(hash) || useAtlasRoute(hash)) return null;
    return byId(hash.slice(1));
  }
  function resolvePage() {
    const hash = location.hash;
    if (useAtlasRoute(hash)) return active ?? 'explorer';
    const match = hashTarget(hash)?.closest('main[data-resource-view]')?.dataset.resourceView;
    return pagesByHash.get(hash) ?? match ?? 'explorer';
  }
  function syncTitle() {
    if (useAtlasRoute(location.hash)) return;
    const page = routes[active];
    const heading = page && byId(page.id).querySelector('h1');
    const name = heading?.dataset.i18n || heading?.textContent;
    document.title = active === 'explorer' || !name ? translate(title) : translate(name) + ' | ' + translate(title);
  }
  function render(focus = false) {
    const next = resolvePage();
    const changed = next !== active;
    if (changed) {
      if (active) scroll.set(active, window.scrollY);
      active = next;
      for (const [key,page] of pages) {
        const selected = key === active;
        byId(page.id).hidden = !selected;
        const link = byId(page.link);
        if (selected) link.setAttribute('aria-current','page');
        else link.removeAttribute('aria-current');
      }
    }
    syncTitle();
    const anchor = hashTarget(location.hash);
    if (anchor?.closest('main') === byId(routes[active].id)) {
      const catalogue = anchor.querySelector('details.catalogue-details');
      if (catalogue) catalogue.open = true;
      anchor.scrollIntoView({block:'start'});
    } else if (changed && !useAtlasRoute(location.hash)) {
      window.scrollTo(0,scroll.get(active) ?? 0);
    }
    if (focus) byId(routes[active].id).querySelector('h1')?.focus({preventScroll:true});
  }
  function show(key, focus = true) {
    const page = routes[key];
    if (!page) return;
    if (location.hash!==page.hash) history.pushState(history.state, '', page.hash);
    render(focus);
  }
  function start() {
    const shell = byId('atlas-shell');
    if (!shell) return;
    window.CRCResourcePages = {active:()=>active,show,syncTitle};
    shell.addEventListener('click', event => {
      if (event.defaultPrevented || event.button!==0 || event.ctrlKey || event.metaKey ||
          event.shiftKey || event.altKey) return;
      const anchor = event.target.closest('a[href^="#"]');
      const page = pagesByHash.get(anchor?.getAttribute('href'));
      if (!page) return;
      event.preventDefault();
      const menu = shell.querySelector('.atlas-menu');
      if (menu) menu.open = false;
      show(page);
    });
    window.addEventListener('hashchange',()=>render());
    window.addEventListener('popstate',()=>render());
    window.addEventListener('atlas:languagechange',syncTitle);
    render();
  }
  if (document.readyState==='loading') document.addEventListener('DOMContentLoaded',start,{once:true});
  else start();
})();
