(() => {
  'use strict';
  const t = (message, values) => window.AtlasI18n.t(message, values);
  const groupNames = {TAM:'Tumor-associated macrophages (TAM)',Fibroblast:'Fibroblasts',Epithelial:'Epithelial cells',T:'T cells',B:'B cells',Endothelial:'Endothelial cells'};
  const groupLabel = lineage => t(groupNames[lineage] || lineage);
  const shortName = lineage => lineage==='TAM' ? 'TAM' : groupLabel(lineage);
  const el = id => document.getElementById(id);
  const key = (...parts) => JSON.stringify(parts);
  const make = (tag, text, cls) => {
    const node = document.createElement(tag);
    if (text !== undefined) node.textContent = text;
    if (cls) node.className = cls;
    return node;
  };
  function options(select, pairs, current) {
    select.replaceChildren(...pairs.map(([value,label]) => new Option(label,value)));
    select.value = current;
  }
  const displayNumber = raw => Number(raw) === 0 ? '0' : Number(raw).toFixed(4).replace('-', '−');
  const prettyScale = () => t('Human-reference robust z-score (rZ)');
  const state = {mode:'program',model:'AKPTV',lineage:'TAM',perModelGroup:'*',program:'GEP2',selected:null};
  const mobileTable = window.matchMedia('(max-width: 760px)');
  let atlas, models=[],groups=[],catalog=[],full,ready=false;
  let expandedModels=false, evidenceByProgram=new Map(), evidenceVersion='', sourceByModel=new Map();
  let loadState='checking', loadError='', unavailableReason='';
  function detail(r) {
    window.CRCGEPLink?.update(r);
    const {model,p,cov,origin,finite,status,reason}=r;
    el('detail-title').textContent=model;
    const modelSource=sourceByModel.get(model);
    el('model-source-line').hidden=!modelSource;
    el('model-source-value').textContent=modelSource ? t(modelSource) : '';
    el('detail-sub').textContent=shortName(p.lineage)+' · '+p.program;
    const sv=el('score-value');
    sv.textContent=finite?displayNumber(origin.score):t(status==='pending'?'Pending':'Unavailable');
    sv.classList.toggle('text-value',!finite);
    el('score-scale').textContent=prettyScale();
    const track=el('score-track'),ticks=el('scale-ticks');
    track.hidden=ticks.hidden=!finite;
    if (finite) {
      const number=Number(origin.score);
      const pos=(Math.min(4,Math.max(-4,number))+4)/8;
      el('score-dot').style.left=(pos*100)+'%';
      ticks.replaceChildren(...['−4','0','+4'].map(n=>make('span',n)));
    }
    el('scale-explainer').textContent=t('Zero is the human reference median for this program. Positive and negative values lie above and below that median, respectively. The displayed scale spans −4 to +4; the score retains its original value.');
    el('source-n').textContent=cov.n_source;
    el('eligible-n').textContent=cov.n_eligible;
    el('valid-n').textContent=Number(cov.n_source)===0?'—':cov.n_calibrated;
    el('reason-box').hidden=finite;
    el('reason-title').textContent=t(status==='pending'?'Data availability':'Reason unavailable');
    el('reason').textContent=t(reason);
    el('version-value').textContent=p.version;
    el('exact-value').textContent=finite?String(origin.score):status==='pending'?t('Pending'):'NA';
    renderProgramInfo(p);
  }
  function renderProgramInfo(program) {
    const panel=el('program-info');
    if(!panel)return;
    const info=evidenceByProgram.get(key(program.lineage,program.program));
    const signature=window.CRCPrimaryGepNotes?.[program.lineage]?.[program.program];
    el('program-frozen-label').textContent=signature?.label || t('Not available');
    el('program-signature').textContent=signature
      ? t('{effective} orthologues from the {source}-gene human signature, with equal weights.', {
          effective:signature.effective, source:signature.source
        })
      : t('Not available');
    el('program-genes').textContent=info?.genes || t('Not available');
    el('program-evidence-version').textContent=info && evidenceVersion ? evidenceVersion : t('Not available');
    const categories=Array.isArray(info?.supported)?info.supported:[];
    const rows=categories.map(({category,type})=>{
      const row=make('tr');
      row.append(make('td',t(category || 'Not available')),make('td',t(type || 'Not available')));
      return row;
    });
    if(!rows.length){
      const row=make('tr');
      const allClassified=info && Array.isArray(info.supported) &&
        Number(info.testedNoSupport)+Number(info.unassessed)===10;
      if(allClassified && Number(info.testedNoSupport)>0){
        const cell=make('td',t('The Figure 3c categories have no recorded positive enrichment or representative-gene support.'));
        cell.colSpan=2;
        row.append(cell);
      }else{
        row.append(make('td',t('Not available')),make('td',t('Not available')));
      }
      rows.push(row);
    }
    el('program-support-rows').replaceChildren(...rows);
    const coverage=[];
    if(Number(info?.testedNoSupport)>0) coverage.push(t('{count} tested categories without positive support',{count:info.testedNoSupport}));
    if(Number(info?.unassessed)>0) coverage.push(t('{count} categories without an assessment',{count:info.unassessed}));
    const note=el('program-evidence-coverage');
    note.textContent=coverage.join(' · ');
    note.hidden=coverage.length===0;
  }
  function draw({scrollToRow=false}={}) {
    if(!ready)return;
    const pm=state.mode==='program';
    el('by-program').setAttribute('aria-pressed',String(pm));
    el('by-model').setAttribute('aria-pressed',String(!pm));
    el('model-field').hidden=pm; el('program-field').hidden=!pm;
    options(el('model-select'),models.map(m=>[m,m]),state.model);
    const lineOpts=groups.map(g=>[g,groupLabel(g)]);
    options(el('lineage-select'),pm?lineOpts:[['*',t('All lineages')],...lineOpts],pm?state.lineage:state.perModelGroup);
    const list=catalog.filter(p=>p.lineage===state.lineage);
    options(el('program-select'),list.map(p=>[p.program,p.program]),state.program);
    const pp=list.find(p=>p.program===state.program)||list[0];
    const rows=pm?atlas.byProgram(pp.lineage,pp.program):atlas.byModel(state.model,state.perModelGroup);
    const selectedKey=r=>key(r.model,r.p.lineage,r.p.program);
    const selected=rows.find(r=>selectedKey(r)===state.selected)||rows.find(r=>r.model===state.model && (pm||r.p.program===state.program && r.p.lineage===state.lineage))||rows[0];
    state.selected=selectedKey(selected);
    el('query-title').textContent=pm?(shortName(pp.lineage)+' · '+pp.program):state.model;
    el('query-caption').textContent=pm?t('Compare {scale} and record coverage across models.',{scale:prettyScale()}):t('Read each rZ score relative to its own program and human reference.');
    el('result-count').textContent=t(pm?'{count} models':'{count} programs',{count:rows.length});
    el('table-scale').textContent=pm?t(' ({scale})',{scale:'rZ'}):'';
    el('row-heading').textContent=t(pm?'Model':'Lineage / program');
    let activeRow;
    const trs=rows.map(r=>{
      const tr=make('tr'),td1=make('td'),td2=make('td'),td3=make('td',undefined,'cell-count');
      tr.dataset.active=String(selectedKey(r)===state.selected);
      if(tr.dataset.active==='true')activeRow=tr;
      const pick=make('button',pm?r.model:r.p.program,'pick');
      pick.type='button';
      pick.dataset.model=r.model;
      pick.dataset.lineage=r.p.lineage;
      pick.dataset.program=r.p.program;
      pick.setAttribute('aria-label',t('Inspect {model} · {lineage} · {program}',{
        model:r.model,lineage:shortName(r.p.lineage),program:r.p.program
      }));
      if(tr.dataset.active==='true')pick.setAttribute('aria-current','true');
      td1.append(pick);
      if(!pm)td1.append(make('span',shortName(r.p.lineage),'group-label'));
      if(r.finite)td2.append(make('span',displayNumber(r.origin.score),'score-num'));
      else td2.append(make('span',t(r.status==='pending'?'Pending':'Unavailable'),r.status==='pending'?'pending':'absent'));
      td2.title=r.finite ? String(r.origin.score)+' rZ' : t(r.reason);
      if(!pm)td2.append(make('span','rZ','cell-scale'));
      td3.append(make('b',Number(r.cov.n_source)===0?'—':String(r.cov.n_calibrated)),make('span',' / '+r.cov.n_source));
      function choose(){
        state.selected=selectedKey(r); state.model=r.model;
        if(!pm){state.lineage=r.p.lineage;state.program=r.p.program;}
        const tbody=el('result-rows');
        for(const item of tbody.children){item.dataset.active='false';item.querySelector('button').removeAttribute('aria-current');}
        tr.dataset.active='true';pick.setAttribute('aria-current','true');detail(r);
      }
      tr.addEventListener('click',choose);tr.append(td1,td2,td3);return tr;
    });
    const scroll=el('result-rows').closest('.table-scroll');
    scroll.dataset.queryMode=state.mode;
    scroll.classList.toggle('is-expanded',pm && expandedModels);
    el('result-rows').replaceChildren(...trs);detail(selected);
    if(scrollToRow && activeRow) scroll.scrollTop=Math.max(0,activeRow.offsetTop-activeRow.parentElement.offsetTop-120);
    updateTableFooter();
  }
  function updateTableFooter() {
    const scroll=el('result-rows').closest('.table-scroll');
    const rows=Array.from(el('result-rows').rows);
    const foot=el('table-foot'),button=el('table-more');
    const showModelToggle=state.mode==='program' && mobileTable.matches;
    const overflow=scroll.scrollHeight>scroll.clientHeight+1;
    foot.hidden=!showModelToggle && !overflow;
    if(foot.hidden)return;
    if(showModelToggle){
      button.setAttribute('aria-expanded',String(expandedModels));
      button.textContent=expandedModels?t('Collapse model list'):t('Show all {count} models',{count:rows.length});
      if(expandedModels){
        el('table-range').textContent=t('Showing all {count} models',{count:rows.length});
        return;
      }
    }else{
      button.removeAttribute('aria-expanded');
    }
    const box=scroll.getBoundingClientRect();
    const top=box.top+scroll.querySelector('thead').getBoundingClientRect().height;
    const visible=rows.map((row,i)=> {
      const r=row.getBoundingClientRect();
      return r.bottom>top+1 && r.top<box.bottom-1 ? i+1 : 0;
    }).filter(Boolean);
    const end=scroll.scrollTop>=scroll.scrollHeight-scroll.clientHeight-1;
    el('table-range').textContent=visible.length?t('Showing {first}–{last} / {count}',{first:visible[0],last:visible.at(-1),count:rows.length}):t('{count} items',{count:rows.length});
    if(!showModelToggle) button.textContent=t(end?'Return to top':state.mode==='program'?'Show more models':'Show more programs');
  }
  function downloadScores() {
    if (!ready) return;
    const columns=['model','lineage','program','score','scale','score_state',
      'n_valid_records','n_eligible_records','n_source_records','calibration_version','missing_reason'];
    const rows=atlas.models.flatMap(model=>atlas.byModel(model).map(({p,cov,origin,finite})=>[
      model,p.lineage,p.program,finite?origin.score:'NA',p.scale,finite?'available':'missing',
      cov.n_calibrated,cov.n_eligible,cov.n_source,p.version,origin.missing_reason || ''
    ]));
    const tsv=[columns,...rows].map(row=>row.join('\t')).join('\n')+'\n';
    const url=URL.createObjectURL(new Blob([tsv],{type:'text/tab-separated-values;charset=utf-8'}));
    const link=make('a');
    link.href=url;
    link.download='CRC_Figure6c_model_program_scores.tsv';
    document.body.append(link);
    link.click();
    link.remove();
    window.setTimeout(()=>URL.revokeObjectURL(url),1000);
  }
  function bind() {
    el('download-figure6-scores').onclick=downloadScores;
    el('by-program').onclick=()=>{
      if(state.selected){
        const [m,g,p]=JSON.parse(state.selected);
        Object.assign(state,{model:m,lineage:g,program:p});
      }
      state.mode='program';draw({scrollToRow:true});
    };
    el('by-model').onclick=()=>{state.mode='model';state.perModelGroup='*';draw({scrollToRow:true});};
    el('lineage-select').onchange=e=>{
      if(state.mode==='program'){state.lineage=e.target.value;state.program=catalog.find(p=>p.lineage===state.lineage).program;}
      else state.perModelGroup=e.target.value;
      state.selected=null;draw();
    };
    el('model-select').onchange=e=>{state.model=e.target.value;state.selected=null;draw();};
    el('program-select').onchange=e=>{state.program=e.target.value;state.selected=null;draw();};
    const scroll=el('result-rows').closest('.table-scroll');
    scroll.addEventListener('scroll',updateTableFooter,{passive:true});
    window.addEventListener('resize',updateTableFooter);
    el('table-more').onclick=()=>{
      if(state.mode==='program' && mobileTable.matches){
        expandedModels=!expandedModels;
        scroll.classList.toggle('is-expanded',expandedModels);
        const active=el('result-rows').querySelector('tr[data-active="true"]');
        scroll.scrollTop=!expandedModels && active ? Math.max(0,active.offsetTop-active.parentElement.offsetTop-120) : 0;
        updateTableFooter();
        return;
      }
      const end=scroll.scrollTop>=scroll.scrollHeight-scroll.clientHeight-1;
      scroll.scrollTop=end?0:scroll.scrollTop+scroll.clientHeight-scroll.querySelector('thead').offsetHeight;
    };
  }
  function renderDataStatus() {
    const title=el('data-status'), summary=el('data-status-summary');
    summary.textContent='';
    if(loadState==='unavailable'){
      title.textContent=t('Score data unavailable');
      summary.textContent=t(unavailableReason==='approved_payload_required' ?
        'Configure an approved aggregate payload to view scores.' :
        'Open this development site through its local address or an SSH forward.');
    } else if(loadState==='error'){
      title.textContent=t('Could not load the score dataset. {reason}',{reason:t(loadError)});
    } else if(loadState==='ready'){
      const {positions,finite,missing}=atlas.scoreSummary;
      title.textContent=full?t('{finite} / {positions} positions scored',{finite,positions}):t('{count} archived scores',{count:finite});
      summary.textContent=full?t('Figure 6c · {count} unavailable',{count:missing}):t('Additional scores are unavailable');
    } else {
      title.textContent=t('Checking data availability…');
    }
  }
  function renderMethodsVersions() {
    const row=make('div');
    const versions=[...new Set(catalog.map(p=>p.version))];
    row.append(make('dt',t('Primary model calibration')),...versions.map(v=>make('dd',v)));
    el('methods-versions').replaceChildren(row);
  }
  function updateLanguage() {
    const sizes = window.CRC_ATLAS_RELEASE;
    for (const species of ['human','mouse']) {
      const count = sizes?.[species]?.total;
      el(species+'-atlas-count').textContent = Number.isInteger(count) ?
        count.toLocaleString(window.AtlasI18n.locale) : '—';
    }
    renderDataStatus();
    if(!ready)return;
    renderMethodsVersions();
    const scroll=el('result-table-scroll'), savedTop=scroll.scrollTop, savedLeft=scroll.scrollLeft;
    draw();
    scroll.scrollTop=savedTop;
    scroll.scrollLeft=savedLeft;
    updateTableFooter();
  }
  function init(data) {
    if (!data?.full) {
      unavailableReason=data?.state || '';
      loadState='unavailable';
      renderDataStatus();
      return;
    }
    try {
      atlas=window.CRCAtlasModel.create(data);
      const infoSources=Array.isArray(data.modelSources)?data.modelSources:[];
      sourceByModel=new Map(infoSources.map(row=>[row.model,row.dataset]));
      for(const row of document.querySelectorAll('[data-about-field]')) {
        const value=data.about?.[row.dataset.aboutField];
        const label=typeof value==='string' ? value.trim() : '';
        row.querySelector('dd').textContent=label;
        row.hidden=!label;
      }
      const programInfo=data.programInfo;
      const evidenceRows=Array.isArray(programInfo?.programs)?programInfo.programs:[];
      evidenceByProgram=new Map(evidenceRows.map(info=>[key(info.lineage,info.program),info]));
      evidenceVersion=programInfo?.version || '';
      ({full,models,catalog}=atlas);
      groups=Object.keys(groupNames).filter(g=>catalog.some(p=>p.lineage===g));
      el('m-count').textContent=models.length;el('g-count').textContent=groups.length;el('p-count').textContent=catalog.length;
      for (const id of ['score-controls','score-workspace','score-metrics','methods-version-panel']) {
        el(id).hidden=false;
      }
      ready=true;
      el('download-figure6-scores').disabled=false;
      loadState='ready';
      updateLanguage();
      try { window.CRCProgramMatrix?.mount(atlas); }
      catch (matrixError) { console.error(t('The program matrix could not be loaded.'), matrixError); }
    } catch(err){
      loadState='error';
      loadError=err.message;
      renderDataStatus();
    }
  }
  function start() {
    bind();
    updateLanguage();
    window.addEventListener('atlas:languagechange',updateLanguage);
    if(window.Shiny && window.jQuery){
      window.Shiny.addCustomMessageHandler('atlas_data',init);
      const ask=()=>window.Shiny.setInputValue('request_atlas',Date.now(),{priority:'event'});
      window.jQuery(document).on('shiny:connected',ask);
      if(window.Shiny.shinyapp && typeof window.Shiny.shinyapp.isConnected==='function' && window.Shiny.shinyapp.isConnected())ask();
    }
  }
  if(document.readyState==='loading')document.addEventListener('DOMContentLoaded',start);else start();
})();
