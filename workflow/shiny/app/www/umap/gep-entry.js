/* Link the selected Figure 6 record to the matching per-cell programme. */
((root) => {
  'use strict';
  const doc = root.document;
  const script = doc?.currentScript;
  const t = message => root.AtlasI18n?.t(message) ?? message;
  const lineageNames = {
    TAM:'TAM', Fibroblast:'Fibroblasts', Epithelial:'Epithelial cells',
    T:'T cells', B:'B cells', Endothelial:'Endothelial cells'
  };
  const actions = {
    mouse:{id:'crc-gep-umap',label:'View Mouse GEP in UMAP'},
    human:{id:'crc-human-gep-detail',label:'View Human GEP in UMAP'}
  };
  let latestRecord, latestMatrixRecord;
  function linkFor(source, record, species='mouse') {
    const p = record?.p;
    const version = p?.cell_layer_version;
    if (!source || !Object.hasOwn(actions,species) || !record?.model ||
        !Object.hasOwn(lineageNames,p?.lineage) || !/^GEP[1-9]\d*$/.test(p.program) || !version) return null;
    const url = new URL('index.html', source);
    const params = species === 'mouse'
      ? {species,model:record.model,tissue:'Tumor',lineage:p.lineage,gep:p.program,version}
      : {species,panel:'gep',ref_lineage:p.lineage,ref_program:p.program,ref_version:version};
    url.search = new URLSearchParams(params).toString();
    return url;
  }
  function bind(link, record, species) {
    if (!link) return;
    const url = linkFor(script?.src,record,species);
    link.hidden=!url;
    if (!url) {
      link.removeAttribute('href');
      link.removeAttribute('title');
      return;
    }
    link.href=url.href;
    const lineage = root.CRCAtlasLabels?.lineage(record.p.lineage) ?? t(lineageNames[record.p.lineage]);
    const scope=species==='mouse' ? [record.model,t('Tumor')] : [];
    link.title=[...scope,lineage,record.p.program].join(' · ');
  }
  function update(record) {
    latestRecord = record;
    for (const [species,{id}] of Object.entries(actions)) bind(doc?.getElementById(id),record,species);
  }
  function attachMatrixAction(record) {
    latestMatrixRecord = record;
    const panel = doc?.querySelector('#crc-program-matrix .pm-inspect');
    if (!panel) return;
    let host=panel.querySelector('.pm-atlas-actions');
    if (!host) {
      host=doc.createElement('div');
      host.className='pm-atlas-actions';
      for (const species of Object.keys(actions)) {
        const link=doc.createElement('a');
        link.className='pm-action gep-selected-program';
        link.dataset.species=species;
        host.append(link);
      }
      panel.append(host);
    }
    for (const link of host.querySelectorAll('a')) {
      const species=link.dataset.species;
      link.textContent=t(actions[species].label);
      bind(link,record,species);
    }
  }
  root.addEventListener?.('atlas:languagechange', () => {
    update(latestRecord);
    if (doc?.querySelector('#crc-program-matrix[open]')) attachMatrixAction(latestMatrixRecord);
  });
  root.CRCGEPLink = {update,attachMatrixAction};
  if (typeof module === 'object' && module.exports) module.exports = {linkFor,update,attachMatrixAction};
})(typeof window !== 'undefined' ? window : globalThis);
