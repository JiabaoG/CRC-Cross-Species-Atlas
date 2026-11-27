/* Load the atlas layers in the development asset configuration. */
(() => {
  'use strict';
  const base = document.currentScript?.src;
  if (!base) return;
  const flags = globalThis.CRC_PUBLIC_UMAP_ASSETS || {};
  const revision = new URL(base).searchParams.get('v') || globalThis.CRC_ATLAS_RELEASE?.build;
  function loadScript(path) {
    return new Promise((resolve, reject) => {
      const script = document.createElement('script');
      const asset = new URL(path, base);
      if (revision) asset.searchParams.set('v', revision);
      script.src = asset.href;
      script.onload = resolve;
      script.onerror = () => { script.remove(); reject(new Error('Could not load atlas resource: ' + path)); };
      document.head.append(script);
    });
  }
  async function start() {
    const optional = [];
    for (const species of ['human', 'mouse']) {
      if (flags[species]?.grid) optional.push('generated/' + species + '.json.js');
      if (flags[species]?.grid && flags[species]?.points) optional.push('generated/' + species + '.points.js');
    }
    if (flags.human?.gep || flags.mouse?.gep) optional.push('generated/gep/catalog.js');
    if (flags.human?.grid && flags.human?.points && flags.human?.clinical) optional.push('generated/mmr/human.js');
    if (flags.humanDatasetCatalog) optional.push('human_fig2_catalog.js');
    if (flags.humanProgramReference) optional.push('../human-program-reference.js');
    const unavailable = (await Promise.allSettled(optional.map(loadScript))).some(result => result.status === 'rejected');
    const catalog = globalThis.CRC_GEP_CATALOG;
    if (Array.isArray(catalog)) {
      globalThis.CRC_GEP_CATALOG = catalog.filter(entry => flags[entry.species]?.gep);
    }
    // The program and language controls initialize after their registered assets.
    for (const path of ['mmr-gep-map.js', '../human-nav.js', 'view.js']) await loadScript(path);
    if (unavailable) {
      const notice = document.createElement('p');
      notice.className = 'status error';
      notice.setAttribute('role', 'status');
      notice.dataset.i18n = 'One or more atlas layers could not load.';
      notice.textContent = window.AtlasI18n.t(notice.dataset.i18n);
      document.getElementById('status').before(notice);
    }
  }
  start().catch(() => {
    const status=document.getElementById('status');
    status.dataset.i18n='The atlas viewer could not start.';
    status.textContent=window.AtlasI18n.t(status.dataset.i18n);
  });
})();
