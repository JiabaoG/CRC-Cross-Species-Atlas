/* Display aliases only. Atlas filters and score bindings retain their frozen keys. */
(() => {
  'use strict';
  const cellTypes = Object.freeze({
    T_NK: 'T and NK cells',
    B_cell: 'B cells',
    Plasma_cell: 'Plasma cells',
    Mast_cell: 'Mast cells',
    Epithelial: 'Epithelial cells',
    Endothelial: 'Endothelial cells',
    Stromal: 'Stromal cells',
    Neural: 'Neural cells',
    Granulocyte: 'Granulocytes',
    'Naive/IgD B': 'Naïve/IgD B'
  });
  const lineages = Object.freeze({
    TAM: 'Tumour-associated macrophages (TAM)',
    Fibroblast: 'Fibroblasts',
    Epithelial: 'Epithelial cells',
    T: 'T cells',
    B: 'B cells',
    Endothelial: 'Endothelial cells'
  });
  function visible(names, key) {
    const label = Object.hasOwn(names, key) ? names[key] : key;
    return window.AtlasI18n?.t(label) ?? label;
  }
  window.CRCAtlasLabels = Object.freeze({
    cellType: key => visible(cellTypes, key),
    lineage: key => visible(lineages, key)
  });
})();
