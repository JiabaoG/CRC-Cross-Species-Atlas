/* Present the same lineage and programme controls for both atlas species. */
(function (root) {
  'use strict';
  const groupNames = {
    TAM: 'Tumor-associated macrophages (TAM)', Fibroblast: 'Fibroblasts',
    Epithelial: 'Epithelial cells', T: 'T cells', B: 'B cells', Endothelial: 'Endothelial cells'
  };
  const t = (message, values) => root.AtlasI18n?.t(message, values) ?? message;
  const displayLineage = id => root.CRCAtlasLabels?.lineage(id) ?? t(groupNames[id]);
  const programId = p => JSON.stringify([p.lineage, p.program]);
  const layerKey = p => JSON.stringify([p.species, p.lineage, p.program, p.version]);
  const validProgram = p => p && Object.hasOwn(groupNames, p.lineage) && /^GEP[1-9]\d*$/.test(p.program);

  function forSpecies(species, reference, catalog) {
    const layers = (catalog || []).filter(e => validProgram(e) && e.species === species &&
      e.version && e.cell_score_version && e.scale && e.roster_scope === 'source_roster' &&
      /^layer-[0-9a-f]{64}\.js$/.test(e.file));
    const byId = new Map();
    for (const layer of layers) {
      const k = programId(layer);
      const candidates = byId.get(k) || [];
      candidates.push(layer);
      byId.set(k, candidates);
    }
    const primary = new Map((reference || []).filter(validProgram).map(p => [programId(p), p]));
    const rows = [...primary.values()].map(p => {
      const candidates = byId.get(programId(p)) || [];
      const exact = candidates.find(e => e.version === p.version);
      const layer = species === 'human' ? exact : candidates.length === 1 ? candidates[0] : null;
      return {lineage:p.lineage, program:p.program, key:layer ? layerKey(layer) : null};
    });
    return rows;
  }

  function requestFrom(params, species) {
    if (!params) return null;
    const humanBookmark = species === 'human' && params.get('panel') === 'gep' && params.has('ref_lineage');
    const p = {
      species,
      lineage:params.get(humanBookmark ? 'ref_lineage' : 'lineage'),
      program:params.get(humanBookmark ? 'ref_program' : 'gep'),
      version:params.get(humanBookmark ? 'ref_version' : 'version')
    };
    return validProgram(p) && p.version ? p : null;
  }

  if (typeof module === 'object' && module.exports) {
    module.exports = {forSpecies, requestFrom, layerKey};
    return;
  }

  const doc = root.document;
  const panel = doc.getElementById('human-program-panel');
  const engine = root.CRC_GEP_VIEW;
  if (!panel || !engine?.sync) return;
  const lineage = doc.getElementById('human-program-lineage');
  const program = doc.getElementById('human-program-choice');
  const status = doc.getElementById('human-program-coverage');
  const scope = doc.getElementById('human-program-scope');
  const notice = doc.getElementById('human-program-message');
  const reference = root.CRC_HUMAN_REFERENCE_PROGRAMS || [];
  const catalog = root.CRC_GEP_CATALOG || [];
  const rowsBySpecies = new Map(['human','mouse'].map(s=>[s,forSpecies(s, reference, catalog)]));
  let rows = [], group = '', currentSpecies = '', precedingFilters, rendered, warning = null;

  function updateStatus() {
    const available = rows.filter(p=>p.key).length;
    if (scope) scope.hidden = currentSpecies !== 'human' || available !== 30;
    status.hidden = currentSpecies === 'human' && available === 30 && Boolean(scope);
    status.textContent = rows.length
      ? t('Cell-level scores are available for {ready} of {total} primary GEPs.',{ready:available,total:rows.length})
      : t('Per-cell programme metadata are unavailable for this species.');
    notice.hidden = !warning;
    notice.textContent = warning
      ? t('{lineage} · {program} per-cell scores are unavailable for this version.',
          {lineage:displayLineage(warning.lineage),program:warning.program})
      : '';
  }

  function redrawChoices() {
    rendered = [currentSpecies,group,root.AtlasI18n?.language].join('|');
    lineage.replaceChildren(new Option(t('All lineages'),''), ...Object.keys(groupNames)
      .filter(id=>rows.some(p=>p.lineage===id))
      .map(id=>new Option(displayLineage(id),id)));
    lineage.value = group;
    program.replaceChildren(new Option(t('Back to cell-type colours'),''));
    for (const id of Object.keys(groupNames)) {
      if (group && group !== id) continue;
      const entries = rows.filter(p=>p.lineage===id).sort((a,b)=>Number(a.program.slice(3))-Number(b.program.slice(3)));
      if (!entries.length) continue;
      const optgroup = doc.createElement('optgroup');
      optgroup.label = displayLineage(id);
      for (const entry of entries) {
        const option = new Option(entry.program+(entry.key ? '' : ' '+t('(unavailable)')),entry.key || programId(entry));
        option.disabled = !entry.key;
        optgroup.append(option);
      }
      program.append(optgroup);
    }
    updateStatus();
  }

  function reflectSelection() {
    const selected = engine.getSelectedProgram();
    program.value = rows.some(p=>p.key===selected) ? selected : '';
  }

  lineage.addEventListener('change', () => {
    group = lineage.value;
    warning = null;
    const selected = rows.find(p=>p.key===engine.getSelectedProgram());
    redrawChoices();
    if (selected && group && selected.lineage !== group) engine.setSelectedProgram('');
    reflectSelection();
  });
  program.addEventListener('change', () => {
    warning = null;
    updateStatus();
    engine.setSelectedProgram(program.value);
    reflectSelection();
  });

  const originalSync = engine.sync;
  engine.sync = function(context) {
    originalSync.call(this, context);
    const speciesChanged = currentSpecies !== context.species;
    const entryChanged = speciesChanged || precedingFilters !== context.filters;
    precedingFilters = context.filters;
    currentSpecies = context.species;
    rows = rowsBySpecies.get(currentSpecies) || [];
    panel.hidden = !rowsBySpecies.has(currentSpecies);
    if (panel.hidden) return;
    const requested = entryChanged ? requestFrom(context.requested,currentSpecies) : null;
    const validRequested = requested && rows.some(p=>p.key===layerKey(requested));
    if (entryChanged) {
      warning = requested && !validRequested ? requested : null;
      group = requested?.lineage || rows.find(p=>p.key===engine.getSelectedProgram())?.lineage || '';
    }
    const selected = rows.find(p=>p.key===engine.getSelectedProgram());
    if (group && selected && selected.lineage !== group) group = selected.lineage;
    if (rendered !== [currentSpecies,group,root.AtlasI18n?.language].join('|')) redrawChoices();
    else if (entryChanged) updateStatus();
    const disabled = !context.view || Boolean(context.errorText) || !rows.some(p=>p.key);
    lineage.disabled = program.disabled = disabled;
    if (validRequested && !disabled && engine.getSelectedProgram()!==layerKey(requested)) {
      engine.setSelectedProgram(layerKey(requested));
    }
    reflectSelection();
  };
})(typeof window !== 'undefined' ? window : globalThis);
