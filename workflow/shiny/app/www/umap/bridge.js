/* The cell-distribution link carries the model label and source tissue only. */
(() => {
  'use strict';
  const entry = document.currentScript;
  if (!entry?.src) return;
  const mapPage = new URL('index.html', entry.src);
  const t = message => window.AtlasI18n ? window.AtlasI18n.t(message) : message;

  function connect() {
    const menu = document.querySelector('#atlas-shell .atlas-menu');
    const modelTitle = document.getElementById('detail-title');
    const models = document.getElementById('model-select');
    const selected = document.getElementById('crc-mouse-distribution');
    if (menu) menu.hidden = false;
    if (!modelTitle || !models || !selected) return;
    const section = selected.closest('.detail-atlas');
    function update() {
      const model = modelTitle.textContent.trim();
      const allowed = Array.from(models.options).some(opt => opt.value === model);
      selected.hidden = section.hidden = !allowed;
      if (!allowed) {
        selected.removeAttribute('href');
        return;
      }
      const url = new URL(mapPage);
      url.search = new URLSearchParams({species:'mouse', model, tissue:'Tumor'});
      selected.href = url.href;
      selected.title = model + ' · ' + t('Tumor');
    }
    const changes = new MutationObserver(update);
    changes.observe(modelTitle, {childList:true, subtree:true, characterData:true});
    changes.observe(models, {childList:true, subtree:true});
    window.addEventListener('atlas:languagechange',update);
    update();
  }

  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', connect, {once:true});
  else connect();
})();
