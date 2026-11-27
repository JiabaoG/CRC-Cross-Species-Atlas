/* Clinical tumor MMR is joined to frozen human points on the local computer. */
(function (root) {
  'use strict';
  const all='*';
  const fields=['major','detail','model','tissue','cohort'];
  const statusNames=['Clinical status unknown','pMMR','dMMR','Conflicting clinical records','Not covered by this layer'];
  const tissueNames=['Tissue unknown','Tumor','Normal or adjacent tissue','Other'];
  const colors=[[153,159,166],[38,107,169],[205,94,35],[134,68,133],[211,216,221]];
  const check=(ok,text)=>{if(!ok)throw Error(text);};
  const tr=(key,params)=>root.AtlasI18n?.t(key,params) ?? key;
  const fmt=n=>Number(n).toLocaleString(root.AtlasI18n?.locale || 'en');
  // UI aliases for source metadata, leaving dataset identifiers unchanged.
  const cohortLabels = Object.freeze({
    "\u53d1\u73b0\u96c6": "Discovery cohort",
    "\u5916\u90e8\u96c6": "External cohort"
  });
  const patientUnits = Object.freeze({
    "\u4f4d\u60a3\u8005": "patients",
    "\u4e2a\u534f\u8c03\u540e\u7684\u60a3\u8005\u6807\u8bc6": "harmonized patient identifiers"
  });

  function bytes(s) {
    if(typeof Uint8Array.fromBase64==='function')return Uint8Array.fromBase64(s);
    const text=root.atob(s), out=new Uint8Array(text.length);
    for(let i=0;i<text.length;i++)out[i]=text.charCodeAt(i);
    return out;
  }
  function codes(s,n,max) {
    check(typeof s==='string'&&s.length===Math.ceil(n/3)*4,'Clinical vector length differs from the atlas.');
    const a=bytes(s);
    check(a.length===n&&!a.some(v=>v>max),'Clinical category codes do not match the legend.');
    return a;
  }
  function datasetVector(layer,n) {
    if(layer.version===1)return null;
    const labels=layer.datasets;
    check(Array.isArray(labels)&&labels.length<65536&&new Set(labels).size===labels.length&&
      labels.every(s=>typeof s==='string'&&s.trim()===s&&s.length>0),'Invalid source dataset catalog.');
    const s=layer.dataset_b64;
    check(typeof s==='string'&&s.length===Math.ceil(n*2/3)*4,'Incomplete source vector.');
    const b=bytes(s);check(b.length===n*2,'Source vector length differs from the atlas.');
    const reader=new DataView(b.buffer,b.byteOffset,b.byteLength),a=new Uint16Array(n);
    for(let i=0;i<n;i++){a[i]=reader.getUint16(2*i,true);check(a[i]<=labels.length,'Source category codes do not match the catalog.');}
    return a;
  }
  function stratum(layer,filters,m,t,dataset=all) {
    const values=[filters.cohort,filters.major,filters.detail,m,t];
    if(layer.version===2)values.push(dataset);
    return layer.strata[values.join('|')]||[0,0,0];
  }
  function validate(layer,grid,raw,digest) {
    check((layer?.version===1||layer?.version===2)&&layer.species==='human'&&grid?.species==='human'&&raw?.species==='human',
          'The clinical layer uses a different species or version.');
    check(layer.included_n===grid.included_n&&layer.included_n===raw.included_n&&
      layer.bucket_hash===raw.bucket_hash&&layer.xy_sha256===digest,'Clinical annotations do not match the frozen point order.');
    check(fields.every(k=>Array.isArray(layer.dims?.[k])&&layer.dims[k].length===grid.dims[k].length&&
      grid.dims[k].every((name,i)=>layer.dims[k][i]===name)),'Clinical annotations do not match the frozen categories.');
    check(layer.strata&&typeof layer.strata==='object'&&['harmonized','source_scoped'].includes(layer.patient_scope)&&
      typeof layer.has_tissue==='boolean','Missing patient aggregation scope or tissue definition.');
    const n=grid.included_n,status=codes(layer.status_b64,n,4),tissue=codes(layer.tissue_b64,n,3);
    const dataset=datasetVector(layer,n);
    if(dataset){
      check(typeof layer.has_mmr==='boolean'&&(layer.has_mmr||status.every(v=>v===4)),'Clinical status differs from the documented source coverage.');
      if(layer.dataset_meta!=null){
        check(Array.isArray(layer.dataset_meta)&&layer.dataset_meta.length===layer.datasets.length,'Incomplete source catalog.');
        for(const m of layer.dataset_meta){
          check(m&&['study','accession','cohort'].every(k=>m[k]==null||typeof m[k]==='string')&&
            Array.isArray(m.cohort_ids)&&m.cohort_ids.every(i=>Number.isInteger(i)&&i>=0&&i<grid.dims.cohort.length),'The source catalog does not match the cohort catalog.');
        }
      }
      const totals=new Uint32Array(layer.datasets.length+1), f={cohort:all,major:all,detail:all};
      for(const v of dataset)totals[v]++;
      check(totals.every((v,i)=>stratum(layer,f,all,all,i)[0]===v),'Source group counts differ from the frozen cell counts.');
    }
    check(layer.has_tissue||!tissue.some(Boolean),'Clinical tissue codes differ from the source description.');
    for(const v of Object.values(layer.strata)){
      check(Array.isArray(v)&&v.length===3&&v.every(x=>Number.isSafeInteger(x)&&x>=0)&&
        v[0]<=n&&v[1]<=v[0]-v[2]&&((v[0]===v[2])===(v[1]===0)),'Invalid clinical summary counts.');
    }
    const totals=[0,0,0,0,0], f={major:all,detail:all,cohort:all};
    for(const i of status)totals[i]++;
    check(stratum(layer,f,all,all)[0]===n&&totals.every((v,i)=>stratum(layer,f,i,all)[0]===v),'MMR counts differ from the source summary.');
    return {layer,status,tissue,dataset};
  }
  function bucketMatches(view,b,f) {
    const detail=(b[2]+1)*view.mult+b[3]+1;
    return (f.major===all||+f.major===b[2])&&(f.detail===all||+f.detail===detail)&&
      (f.cohort===all||+f.cohort===b[6])&&(f.model===all||+f.model===b[4])&&
      (f.tissue===all||+f.tissue===b[5]);
  }
  function restrict(data,view,filter,m,t,source=all) {
    const n=view.d.included_n, cells=new Uint8Array(n), counts=new Uint32Array(view.d.buckets.length);
    const byStatus=[0,0,0,0,0],bySource=data.dataset?new Uint32Array(data.layer.datasets.length+1):null;
    const mmr=m===all?null:Number(m),tissue=t===all?null:Number(t),ds=source===all?null:Number(source);
    let offset=0,selected=0;
    for(let bi=0;bi<view.d.buckets.length;bi++) {
      const b=view.d.buckets[bi],end=offset+b[7];
      if(bucketMatches(view,b,filter)){
        let cnt=0;
        for(let i=offset;i<end;i++) {
          const code=data.status[i];
          if((mmr===null||code===mmr)&&(tissue===null||data.tissue[i]===tissue)&&(ds===null||data.dataset?.[i]===ds)){
            cells[i]=1;cnt++;byStatus[code]++;if(bySource)bySource[data.dataset[i]]++;
          }
        }
        counts[bi]=cnt; selected+=cnt;
      }
      offset=end;
    }
    check(offset===n,'The clinical layer count differs from the plotted cell count.');
    const row=stratum(data.layer,filter,m,t,source);
    check(row[0]===selected,'The selected clinical group count differs from the frozen roster.');
    return {n:selected,counts,cells,byStatus,bySource,patients:row[1],unlinked:row[2],view,filters:filter};
  }
  function withCounts(view,result,mask,shade) {
    const counts=new Map();
    for(let i=0;i<mask.counts.length;i++){
      const n=mask.counts[i];if(!n)continue;
      const b=view.d.buckets[i],k=shade==='detail'?(b[2]+1)*view.mult+b[3]+1:b[2];
      counts.set(k,(counts.get(k)||0)+n);
    }
    return {...result,n:mask.n,counts};
  }
  const api={validate,restrict,withCounts,stratum};
  if(typeof module==='object'&&module.exports){module.exports=api;return;}
  const $=s=>document.getElementById(s);
  function i18nText(node,key) {
    node.dataset.i18n=key;
    node.textContent=tr(key);
    return node;
  }
  function option(key,value,translate=true) {
    const node=new Option(key,value);
    return translate?i18nText(node,key):node;
  }
  function aria(node,key) {
    node.dataset.i18nAriaLabel=key;
    node.setAttribute('aria-label',tr(key));
  }
  function cohortLabel(key) {
    return tr(cohortLabels[key] || ({human:'Discovery cohort',external:'External cohort'}[key]) || key);
  }
  const el=(tag,txt,cls)=>{const n=document.createElement(tag);if(txt!=null)n.textContent=txt;if(cls)n.className=cls;return n;};
  let current, wrap, menu, statusWrap,tissueMenu,tissueWrap,sourceWrap,sourceMenu,mode,side,catalogBox,catalogNote, optionScope,modeSource, filterOwner,stamp=0, token=null, state=null,fail='',failPrefix='',mask=null,cacheKey='';
  function reset(){menu.value=all;tissueMenu.value=all;sourceMenu.value=all;mode.value='type';mask=null;cacheKey='';}
  function filtering(){return menu.value!==all||tissueMenu.value!==all||sourceMenu.value!==all;}
  function changed(){if(current)current.refresh();}
  function makeSelect(label,items){
    const wrap=el('label'), s=el('select');
    s.add(option('All',all));items.forEach((item,i)=>s.add(option(item,String(i))));
    aria(s,label);s.value=all;s.onchange=changed;
    wrap.append(i18nText(el('span'),label),s);
    return [wrap,s];
  }
  function setup(){
    if(wrap)return;
    wrap=el('span',null,'mmr-filter-wrap');wrap.hidden=true;
    [statusWrap,menu]=makeSelect('Patient tumor MMR',statusNames);menu.id='mmr-status';
    [sourceWrap,sourceMenu]=makeSelect('Source dataset',[]);sourceMenu.id='mmr-source';
    sourceWrap.hidden=true;sourceWrap.id='mmr-source-wrap';
    $('cohort-wrap').insertAdjacentElement('afterend',sourceWrap);
    [tissueWrap,tissueMenu]=makeSelect('Tissue sampled',tissueNames);tissueMenu.id='mmr-tissue';
    const modeWrap=el('label',null,'mmr-color-toggle');mode=el('select');mode.id='mmr-mode';
    aria(mode,'Color layer');mode.add(option('Cell type','type'));mode.value='type';
    mode.onchange=changed;modeWrap.append(i18nText(el('span'),'Color layer'),mode);
    wrap.append(statusWrap,tissueWrap,modeWrap);$('reset').insertAdjacentElement('beforebegin',wrap);
    side=el('section',null,'mmr-side');side.setAttribute('aria-live','polite');side.hidden=true;
    document.querySelector('.legendcard').append(side);
    catalogBox=makeCatalog(root.CRC_HUMAN_FIG2_CATALOG);
    if(catalogBox)$('status').insertAdjacentElement('beforebegin',catalogBox);
  }
  const catalogDescriptions=[];
  function catalogText(node,text) {
    catalogDescriptions.push(()=>{node.textContent=text();});
    node.textContent=text();
    return node;
  }
  function makeCatalog(catalog) {
    if(!Array.isArray(catalog?.cohorts)||!catalog.cohorts.length)return null;
    const panel=el('section',null,'mmr-catalog');
    panel.id='human-dataset-catalog';panel.hidden=true;
    panel.append(i18nText(el('h2'),'Datasets in the human atlas'));
    const groups=el('div',null,'mmr-catalog-groups');
    for(const cohort of catalog.cohorts){
      if(!cohort||typeof cohort.label!=='string'||!Array.isArray(cohort.datasets)||
        !Number.isSafeInteger(cohort.cells)||!Number.isSafeInteger(cohort.studies))return null;
      const details=el('details'),summary=el('summary'),info=el('span');
      catalogText(info,()=>tr(cohort.studies===1?'1 study · {groups} input groups · {cells} cells':
        '{studies} studies · {groups} input groups · {cells} cells',{
          studies:fmt(cohort.studies),groups:fmt(cohort.datasets.length),cells:fmt(cohort.cells)
        }));
      summary.append(catalogText(el('b'),()=>cohortLabel(cohort.label)),info);
      if(typeof cohort.accession==='string'&&cohort.accession)summary.append(el('small',cohort.accession));
      const names=el('ul');
      names.tabIndex=0;
      const labelList=()=>names.setAttribute('aria-label',tr('Source datasets in {cohort}',{cohort:cohortLabel(cohort.label)}));
      labelList();catalogDescriptions.push(labelList);
      for(const name of cohort.datasets){
        if(typeof name!=='string'||!name)return null;
        const row=el('li',name);
        const study=Object.prototype.hasOwnProperty.call(catalog.studies||{},name)?catalog.studies[name]:null;
        if(typeof study==='string'&&study.trim()&&study!==name){
          row.append(el('small',' ('+study+')','mmr-study'));
        }
        names.append(row);
      }
      details.append(summary);
      if(Number.isSafeInteger(cohort.patient_count)&&cohort.patient_count>0&&typeof cohort.patient_unit==='string'){
        details.append(catalogText(el('p'),()=>tr('Whole cohort: {count} {unit}.',{count:fmt(cohort.patient_count),unit:tr(patientUnits[cohort.patient_unit] || cohort.patient_unit)})));
      }
      details.append(names);groups.append(details);
    }
    catalogNote=el('p');
    panel.append(groups,catalogNote);return panel;
  }
  function sourceName(layer,id){return id===0?'Source not recorded':layer.datasets[id-1];}
  function configure(view,filters) {
    const {layer,dataset}=state;
    if(modeSource!==layer){
      modeSource=layer;optionScope=null;
      mode.replaceChildren(option('Cell type','type'));
      if(layer.has_mmr!==false)mode.add(option('Patient tumor MMR','mmr'));
      if(dataset)mode.add(option('Source dataset','source'));
      mode.value='type';
    }
    if(!dataset||optionScope===filters.cohort)return;
    optionScope=filters.cohort;
    const selected=sourceMenu.value;
    const f={cohort:filters.cohort,major:all,detail:all};
    const ids=layer.datasets.map((_,i)=>i+1).concat(0).filter(i=>stratum(layer,f,all,all,i)[0]>0);
    sourceMenu.replaceChildren(option('All',all),...ids.map(i=>option(sourceName(layer,i),String(i),i===0)));
    sourceMenu.value=ids.some(i=>String(i)===selected)?selected:all;
  }
  function load(view,raw,layer) {
    if(token?.view===view&&token.raw===raw&&token.layer===layer)return;
    const seq=++stamp;
    token={view,raw,layer};state=null;fail=failPrefix='';mask=null;cacheKey='';
    if(!layer){fail='Individual-cell source and patient tumor MMR annotations are unavailable in this release.';return;}
    Promise.resolve().then(async()=>{
      const geom=root.CRC_UMAP_POINT_VIEW;
      check(raw&&geom?.checkData&&geom.layout&&geom.background&&geom.drawAxes,'This feature requires the frozen per-cell coordinates.');
      check(root.crypto?.subtle,'Coordinate verification requires HTTPS or a loopback URL.');
      const points=geom.checkData(raw,view.d);
      const sum=await root.crypto.subtle.digest('SHA-256',bytes(raw.xy));
      const digest=Array.from(new Uint8Array(sum),v=>v.toString(16).padStart(2,'0')).join('');
      const d=validate(layer,view.d,raw,digest);
      if(seq===stamp){state={...d,points};current.refresh();}
    }).catch(error=>{
      if(seq!==stamp)return;
      failPrefix='Human dataset and clinical layers are unavailable.';fail=error.message;state=null;reset();current.refresh();
    });
  }
  function apply(ctx){
    current=ctx;setup();
    if(ctx.species!=='human'){mask=null;cacheKey='';return ctx.result;}
    if(filterOwner!==ctx.filters){filterOwner=ctx.filters;reset();}
    load(ctx.view,root.CRC_UMAP_POINTS?.human,root.CRC_HUMAN_MMR);
    if(!state)return ctx.result;
    const {view,result,filters,shade}=ctx;
    configure(view,filters);
    const key=JSON.stringify([fields.map(k=>filters[k]),menu.value,tissueMenu.value,sourceMenu.value]);
    try{
      if(key!==cacheKey||!mask||mask.view!==view){
        mask=restrict(state,view,filters,menu.value,tissueMenu.value,sourceMenu.value);cacheKey=key;
      }
      return filtering()?withCounts(view,result,mask,shade):result;
    }catch(e){failPrefix='Human dataset and clinical filters are unavailable.';fail=e.message;state=null;reset();return result;}
  }
  function maskFor(view,filters){
    if(view?.d.species!=='human'||!state||!mask||mask.view!==view||filters!==mask.filters||
       !filtering())return null;
    return mask;
  }
  function gepOn(){return document.body.classList.contains('gep-active');}
  function sync(ctx) {
    current=ctx;setup();
    const human=ctx.species==='human',enabled=Boolean(human&&ctx.view&&!ctx.errorText&&state&&mask);
    wrap.hidden=!enabled;sourceWrap.hidden=!enabled||!state?.dataset;side.hidden=!human;
    if(catalogBox){
      catalogBox.hidden=!human;
      if(human)catalogNote.textContent=tr(enabled&&state.dataset?
        'Figure 2D cohort counts refer to the full frozen atlas. The legend reports the sources of selected cells.':
        'Cohort counts refer to the full frozen atlas. Dataset filters require individual-cell source annotations.');
    }
    if(!human){filterOwner=null;document.body.classList.remove('mmr-colored');return;}
    document.body.classList.toggle('mmr-colored',Boolean(enabled&&mode.value!=='type'&&!ctx.showOriginal));
    if(!enabled){side.replaceChildren(el('p',fail?[tr(failPrefix),tr(fail)].filter(Boolean).join(' '):tr(!ctx.view?'Dataset or MMR filtering requires the frozen human per-cell coordinates.':'Verifying human source and clinical annotations against the frozen coordinates.')));return;}
    statusWrap.hidden=state.layer.has_mmr===false;
    tissueWrap.hidden=!state.layer.has_tissue;
    const clinical=filtering();
    if(clinical&&!ctx.showOriginal){
      const parts=[];
      if(sourceMenu.value!==all){const id=Number(sourceMenu.value);parts.push(id===0?tr(sourceName(state.layer,id)):sourceName(state.layer,id));}
      if(menu.value!==all)parts.push(tr(statusNames[Number(menu.value)]));
      if(tissueMenu.value!==all)parts.push(tr(tissueNames[Number(tissueMenu.value)]));
      const base=$('filter-note');
      base.textContent=(base.dataset.unfiltered==='true'?'':base.textContent+' · ')+parts.join(' · ');
      $('status').textContent=tr('Human cells matching the current filters: {count}.',{count:fmt(mask.n)});
    }
    const head=el('h3',tr('Patient tumor MMR'));
    const groups=el('dl',null,'mmr-stats');
    for(const code of [1,2,0,3,4]){
      const label=el('dt'),dot=el('i',null,'mmr-dot');dot.style.backgroundColor='rgb('+colors[code].join(',')+')';
      label.append(dot, document.createTextNode(tr(statusNames[code])));
      groups.append(label,el('dd',tr('{count} cells',{count:fmt(mask.byStatus[code])})));
    }
    const pText=state.layer.patient_scope==='harmonized'?'Linked patients in this clinical layer: {patients}.':'Linked patient records in this clinical layer, deduplicated within each source: {patients}.';
    const people=el('p',tr(pText,{patients:fmt(mask.patients)}));
    const scope=el('p',tr('MMR annotations currently displayed in this portal are derived from the discovery cohort. External cohort cells are not covered by this clinical annotation layer.'));
    const note=el('p',tr('MMR comes from the clinical record for the patient tumor. Linked normal samples use the same patient record.'));
    const nodes=state.dataset?[sourceSummary(ctx)]:[];
    if(state.layer.has_mmr!==false)nodes.push(head,scope,groups,people,note);
    else nodes.push(el('p',tr('Patient tumor MMR annotations are unavailable.')));
    side.replaceChildren(...nodes);
    if(ctx.showOriginal&&clinical)$('filter-note').textContent=tr('The Figure 2 reference panel shows all cells. The counts reflect the current filters.');
  }
  const sourcePalette=['#0072b2','#d55e00','#008c68','#855088','#a66b00','#55709c','#b04c76','#667a25',
    '#718691','#a5533d','#367265','#77614e','#6e55ad','#bb494c','#577f48','#3c6995','#915c89','#766e3b'];
  function sourceColor(id) {
    if(id===0)return [167,174,181];
    if(id<=sourcePalette.length)return parseColor(sourcePalette[id-1]);
    const h=(id*137.508)%360/60,c=.54,x=c*(1-Math.abs(h%2-1)),m=.17+(id%3)*.04;
    const tuples=[[c,x,0],[x,c,0],[0,c,x],[0,x,c],[x,0,c],[c,0,x]];
    return tuples[Math.floor(h)].map(v=>Math.round((v+m)*255));
  }
  function sourceSummary(ctx) {
    const {layer}=state;
    const section=el('section',null,'mmr-sources'),list=el('table');
    const header=el('tr');
    for(const text of ['Dataset','Cohort','Cell count']){
      const cell=el('th',tr(text));cell.scope='col';header.append(cell);
    }
    const thead=el('thead');thead.append(header);list.append(thead);
    const body=el('tbody'), cohorts=ctx.view.d.dims.cohort;
    const ids=layer.datasets.map((_,i)=>i+1).concat(0);
    for(const id of ids){
      if(!mask.bySource[id])continue;
      const meta=layer.dataset_meta?.[id-1];
      const indices=ctx.filters.cohort!==all?[Number(ctx.filters.cohort)]:
        cohorts.length?cohorts.map((_,i)=>i):[all];
      for(const k of indices){
        const n=stratum(layer,{...ctx.filters,cohort:k},menu.value,tissueMenu.value,id)[0];
        if(!n)continue;
        const row=el('tr'),name=el('th'),key=el('span',null,'mmr-source-key'),dot=el('i',null,'mmr-dot');
        dot.style.backgroundColor='rgb('+sourceColor(id).join(',')+')';dot.setAttribute('aria-hidden','true');
        name.scope='row';
        const primary=sourceName(layer,id);
        key.append(dot,document.createTextNode(id===0?tr(primary):primary));name.append(key);
        const context=[meta?.study,meta?.accession].filter((s,i,a)=>s&&s!==primary&&a.indexOf(s)===i);
        if(context.length)name.append(el('small',context.join(' · '),'mmr-source-citation'));
        row.append(name,el('td',k===all?tr('Cohort not recorded'):cohortLabel(cohorts[k]),'mmr-source-cohort'),el('td',fmt(n)));
        body.append(row);
      }
    }
    list.append(body);
    const identified=ids.filter(i=>i>0&&mask.bySource[i]>0).length;
    section.append(el('h3',tr('Dataset composition of the current selection')),
      el('p',tr('Identified source datasets: {datasets}; cells without a source label: {cells}.',{datasets:fmt(identified),cells:fmt(mask.bySource[0])})));
    if(mask.n){
      const tableWrap=el('div',null,'mmr-source-table-wrap');
      tableWrap.tabIndex=0;tableWrap.setAttribute('role','region');
      aria(tableWrap,'Dataset composition of the current selection');
      tableWrap.append(list);section.append(tableWrap);
    }else section.append(el('p',tr('No cells match the current filters.')));
    return section;
  }
  function parseColor(hex) {
    const v=parseInt(hex.slice(1),16);return [(v>>>16)&255,(v>>>8)&255,v&255];
  }
  function draw({canvas,view,result,filters,shade,palette}) {
    if(view?.d.species!=='human'||!state||!mask||current?.showOriginal||gepOn()||
      (mode.value==='type'&&!maskFor(view,filters)))return false;
    try {
      const g=root.CRC_UMAP_POINT_VIEW,d=view.d,s=g.layout(canvas,d,state.points);
      if(!s)return true;
      const ctx=canvas.getContext('2d');check(ctx,'This browser does not support Canvas 2D.');
      const sum=new Float32Array(s.pw*s.ph),r=new Float32Array(sum.length),
        green=new Float32Array(sum.length),blue=new Float32Array(sum.length);
      const typeColors=palette.map(parseColor);
      const sourceColors=mode.value==='source'?Array.from({length:state.layer.datasets.length+1},(_,id)=>sourceColor(id)):null;
      let pos=0;
      for(let bi=0;bi<d.buckets.length;bi++){
        const b=d.buckets[bi],end=pos+b[7];
        if(mask.counts[bi]){
          const idx=shade==='detail'?(b[2]+1)*view.mult+b[3]+1:b[2];
          const typeColor=typeColors[result.categories.get(idx).palette%typeColors.length];
          for(let i=pos;i<end;i++)if(mask.cells[i]){
            const rgb=sourceColors?sourceColors[state.dataset[i]]:mode.value==='mmr'?colors[state.status[i]]:typeColor;
            const start=s.position[i], glyph=s.stamps[s.phase[i]];
            for(let j=0;j<glyph.length;j+=2){
              const p=start+glyph[j],w=glyph[j+1];sum[p]+=w;r[p]+=w*rgb[0];green[p]+=w*rgb[1];blue[p]+=w*rgb[2];
            }
          }
        }
        pos=end;
      }
      const background=mask.n===d.included_n?null:g.background(s), img=ctx.createImageData(s.pw,s.ph);
      for(let p=0,i=0;p<sum.length;p++,i+=4){
        const bg=background?255-56*(1-Math.exp(-background[p])):255,v=sum[p],a=v?1-Math.exp(-1.65*v):0,f=v?a/v:0,base=bg*(1-a);
        img.data[i]=base+r[p]*f;img.data[i+1]=base+green[p]*f;img.data[i+2]=base+blue[p]*f;img.data[i+3]=255;
      }
      if(canvas.width!==s.pw)canvas.width=s.pw;
      if(canvas.height!==s.ph)canvas.height=s.ph;
      ctx.putImageData(img,0,0);g.drawAxes(ctx,s,d);
      const label=sourceColors?'Source dataset':mode.value==='mmr'?'Patient tumor MMR':'Cell type';
      canvas.setAttribute('aria-label',tr('Human UMAP colored by {layer}',{layer:tr(label)}));
      $('caption').textContent=tr('Selected human cells are colored by {layer}. Light gray shows the complete atlas.',{layer:tr(label)});
      return true;
    }catch(e){
      const ctx=canvas.getContext('2d');if(ctx){ctx.save();ctx.setTransform(1,0,0,1,0,0);ctx.clearRect(0,0,canvas.width,canvas.height);ctx.restore();}
      $('caption').textContent=tr('Could not render the clinical layer.')+' '+tr(e.message);return true;
    }
  }
  root.addEventListener('atlas:languagechange',()=>catalogDescriptions.forEach(update=>update()));
  root.CRC_MMR_VIEW={apply,sync,draw,maskFor};
})(typeof window==='undefined'?globalThis:window);
