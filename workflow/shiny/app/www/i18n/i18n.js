(() => {
  'use strict';

  const storageKey = 'crc-atlas-language';
  const bilingual = window.AtlasLanguageMode === 'bilingual';
  if (bilingual) document.documentElement.classList.add('atlas-bilingual');
  const attributes = ['aria-label', 'title', 'alt', 'placeholder'];
  const pageTitle = document.title;
  const available = window.AtlasTranslations?.zh || {};
  const allowed = new Set(['en', 'zh']);

  function storedLanguage() {
    if (!bilingual) return 'en';
    try {
      const stored = localStorage.getItem(storageKey);
      return allowed.has(stored) ? stored : 'en';
    } catch {
      return 'en';
    }
  }

  let language = storedLanguage();

  function t(key, values = {}) {
    if (key == null) return '';
    const message = language === 'zh' && Object.hasOwn(available, key) ? available[key] : String(key);
    return message.replace(/\{([\w]+)\}/g, (match, name) =>
      Object.hasOwn(values, name) ? String(values[name]) : match);
  }

  function applyStatic(root = document) {
    const nodes = selector => root.matches?.(selector)
      ? [root, ...root.querySelectorAll(selector)]
      : root.querySelectorAll(selector);
    nodes('[data-i18n]').forEach(node => {
      const label = t(node.dataset.i18n);
      if (node.textContent !== label) node.textContent = label;
    });
    attributes.forEach(attribute => {
      const source = 'data-i18n-' + attribute;
      nodes('[' + source + ']').forEach(node =>
        node.setAttribute(attribute, t(node.getAttribute(source))));
    });
    if (!bilingual) nodes('.atlas-lang').forEach(control => control.remove());
    nodes('[data-language]').forEach(button =>
      button.setAttribute('aria-pressed', String(button.dataset.language === language)));
  }

  function localize() {
    const locale = language === 'zh' ? 'zh-CN' : 'en';
    document.documentElement.lang = locale;
    document.getElementById('atlas-shell')?.setAttribute('lang', locale);
    if (pageTitle) document.title = t(pageTitle);
    applyStatic();
  }

  function changeLanguage(next, persist = true) {
    if (!bilingual || !allowed.has(next) || language === next) return;
    language = next;
    if (persist) {
      try { localStorage.setItem(storageKey, next); } catch { /* Same-page switching remains available. */ }
    }
    localize();
    window.dispatchEvent(new CustomEvent('atlas:languagechange', {detail: {language}}));
  }

  window.AtlasI18n = Object.freeze({
    t,
    applyStatic,
    get language() { return language; },
    get locale() { return language === 'zh' ? 'zh-CN' : 'en'; }
  });
  document.addEventListener('click', event => {
    const button = event.target.closest?.('button[data-language]');
    if (button) changeLanguage(button.dataset.language);
  });
  window.addEventListener('storage', event => {
    if (event.key === storageKey || event.key === null) changeLanguage(storedLanguage(), false);
  });
  if (document.readyState === 'loading') {
    document.addEventListener('DOMContentLoaded', localize, {once: true});
  } else {
    localize();
  }
})();
