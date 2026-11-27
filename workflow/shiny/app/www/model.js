/* The same lookups are used in the Shiny and standalone interfaces. */
(function (root) {
  'use strict';
  const key=(...parts)=>JSON.stringify(parts);
  function finite(raw) {
    return raw!==null && raw!==undefined && String(raw).trim()!=='' && Number.isFinite(Number(raw));
  }
  const reasonText = Object.freeze({
    BELOW_TECHNICAL_COUNT_GATE: 'Source records are available, but none meet the cell-count eligibility criteria for this lineage.',
    NO_SCORED_LINEAGE_RECORD_NOT_BIOLOGICAL_ABSENCE: 'No scored source record is available for this lineage. The lineage may still be present.'
  });
  function create(data) {
    const full=data.full===true;
    const models=[...new Set(data.coverage.map(r=>r.model))];
    const catalog=data.programs;
    const coverage=new Map(data.coverage.map(r=>[key(r.model,r.lineage),r]));
    const scores=new Map(data.scores.map(r=>[key(r.model,r.lineage,r.program),r]));
    const known=new Set(catalog.map(p=>key(p.lineage,p.program)));
    if (models.length!==17 || catalog.length!==30 || known.size!==30 || coverage.size!==102) throw Error('The model and program catalogs do not match Figure 6.');
    if (full && catalog.some(p=>p.scale!=='rZ')) throw Error('All Figure 6c programs must use fixed human-reference rZ.');
    const groups=new Set(catalog.map(p=>p.lineage));
    if (groups.size!==6 || models.some(m=>[...groups].some(g=>!coverage.has(key(m,g))))) throw Error('The record coverage table is incomplete.');
    if (scores.size!==data.scores.length || (full?scores.size!==510:scores.size!==2)) throw Error('Score records are duplicated or incomplete.');
    for(const row of scores.values()) {
      const c=coverage.get(key(row.model,row.lineage));
      const p=catalog.find(x=>x.lineage===row.lineage && x.program===row.program);
      if(!c || !p) throw Error('The score has no corresponding coverage record or program.');
      const emptyVersionAllowed=!finite(row.score) && Number(c.n_source)===0 && row.version==='';
      if(row.scale!==p.scale || (row.version!==p.version && !emptyVersionAllowed) ||
         Number(row.n_records)!==Number(c.n_calibrated)) throw Error('The score does not match its record count, version, or program.');
      if(finite(row.score)) {
        if(Number(c.n_calibrated)===0) throw Error('The score is incompatible with its record count or scale.');
      } else if(!full || Number(c.n_calibrated)!==0 || !row.missing_reason) throw Error('An unavailable score is inconsistent with its missingness annotation.');
    }
    const finiteCount=data.scores.filter(r=>finite(r.score)).length;
    if(full && finiteCount!==486)throw Error('The count of finite scores differs from the frozen source table.');
    function record(model,p) {
      const cov=coverage.get(key(model,p.lineage));
      const origin=scores.get(key(model,p.lineage,p.program));
      const hasScore=!!origin && finite(origin.score);
      let status='finite',reason='';
      if(!hasScore && full) {
        status='unavailable';reason=reasonText[origin.missing_reason] || 'A calibrated score is unavailable for this entry.';
      } else if(!hasScore && Number(cov.n_calibrated)===0) {
        status='unavailable';
        reason=Number(cov.n_source)===0?'No scoring input records are available for this model and lineage.':
          Number(cov.n_eligible)===0?'Source records are available, but none meet the scoring eligibility criteria for this lineage.':'Some source records meet the cell-count threshold, but no calibrated score is available.';
      } else if(!hasScore){
        status='pending';reason='Calibrated records exist for this entry. The model median has not been loaded.';
      }
      return {model,p,cov,origin,finite:hasScore,status,reason};
    }
    function byProgram(lineage,program) {
      const p=catalog.find(x=>x.lineage===lineage && x.program===program);
      if(!p)throw Error('Program not found.');
      return models.map(m=>record(m,p));
    }
    function byModel(model,lineage='*') {
      if(!models.includes(model))throw Error('Model not found.');
      return catalog.filter(p=>lineage==='*'||p.lineage===lineage).map(p=>record(model,p));
    }
    return {models,catalog,full,scoreSummary:{positions:scores.size,finite:finiteCount,missing:scores.size-finiteCount},byProgram,byModel};
  }
  const api={create};
  if(typeof module==='object'&&module.exports)module.exports=api;
  else root.CRCAtlasModel=api;
})(typeof window==='undefined'?{}:window);
