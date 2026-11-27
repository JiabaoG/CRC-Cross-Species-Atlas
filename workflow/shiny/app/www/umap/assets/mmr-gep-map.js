/* MMR generated bc8bd83c0be1579f3b06f99b153914304524208017c7fb2156c93608f6880899 */
/* Continuous programme scores on the current, validated Fig. 2 UMAP. */
(function (root) {
  'use strict';
  const dims = ['major', 'detail', 'model', 'tissue', 'cohort'];
  const layerKey = e => JSON.stringify([e.species, e.lineage, e.program, e.version]);
  // UI labels only. The source scale remains unchanged for the layer integrity check.
  const scaleNames = {
    "\u539f\u751f\u4ea7\u6d41\u7a0b\u7684\u9010\u7ec6\u80de\u5206\u6570": "Per-cell score from the source workflow",
    "\u4eba\u7c7b\u9010\u7ec6\u80de\u539f\u59cb\u7a0b\u5e8f\u5206\u6570": "Raw human per-cell program score",
    "\u9010\u7ec6\u80de\u539f\u59cb\u6295\u5f71\u5206\u6570": "Raw per-cell projection score"
  };
  const tr=(key,params)=>root.AtlasI18n?.t(key,params) ?? key;
  const describeScale = key => tr(scaleNames[key] || (/\p{Script=Han}/u.test(key) ? 'Per-cell program score' : key));
  const pointDigests = new WeakMap();
  const scripts = new Map();
  const layers = new WeakMap();
  const src = typeof document === 'undefined' ? null : document.currentScript?.src;
  const all = '*';
  const little = new Uint8Array(new Uint16Array([1]).buffer)[0] === 1;
  const fmt = n => n.toLocaleString(root.AtlasI18n?.locale || 'en');
  const scoreText = n => Number(n.toPrecision(6)).toString().replace(/^-/, '−');
  const assert = (condition, msg) => { if (!condition) throw new Error(msg); };
  const keyFile = /^layer-[0-9a-f]{64}\.js$/;
  function fromBase64(code) {
    if (typeof Uint8Array.fromBase64 === 'function') return Uint8Array.fromBase64(code);
    const binary = root.atob(code), bytes = new Uint8Array(binary.length);
    for (let i=0; i<binary.length; i++) bytes[i]=binary.charCodeAt(i);
    return bytes;
  }
  function numbers(encoded, n, Type) {
    const size = n * Type.BYTES_PER_ELEMENT;
    assert(typeof encoded === 'string' && encoded.length === 4 * Math.ceil(size/3), 'The score file length differs from the input roster.');
    const bytes = fromBase64(encoded);
    assert(bytes.length === size, 'The decoded score length differs from the input roster.');
    if (little && bytes.byteOffset % Type.BYTES_PER_ELEMENT === 0) return new Type(bytes.buffer,bytes.byteOffset,n);
    const view = new DataView(bytes.buffer,bytes.byteOffset,bytes.byteLength);
    return Type.from({length:n}, (_,i) => Type===Uint32Array ? view.getUint32(i*4,true) : view.getFloat64(i*8,true));
  }
  function pointDigest(raw) {
    if (!pointDigests.has(raw)) {
      const job = (async () => {
        assert(root.crypto?.subtle, 'Coordinate verification requires HTTPS or a loopback URL.');
        const buffer = await root.crypto.subtle.digest('SHA-256', fromBase64(raw.xy));
        return Array.from(new Uint8Array(buffer), b=>b.toString(16).padStart(2,'0')).join('');
      })();
      pointDigests.set(raw,job);
    }
    return pointDigests.get(raw);
  }
  function validate(layer, entry, grid, raw, digest) {
    assert(layer && layerKey(layer)===layerKey(entry) && layer.scale===entry.scale && layer.cell_score_version===entry.cell_score_version &&
           layer.roster_scope==='source_roster' && entry.roster_scope===layer.roster_scope,
           'The program, species, score scale or version does not match the selected layer.');
    assert(layer.included_n===grid.included_n && raw.included_n===grid.included_n &&
           layer.bucket_hash===raw.bucket_hash && layer.xy_sha256===digest, 'Scores do not match the point coordinates or group order.');
    assert(dims.every(k=>Array.isArray(layer.dims?.[k]) && layer.dims[k].length===grid.dims[k].length &&
        grid.dims[k].every((v,i)=>v===layer.dims[k][i])),'Score group names or their order do not match the atlas.');
    const n=layer.eligible_n;
    if (entry.species==='human') {
      const keys=['source_atlas_version','geometry_version','source_eligible_n','excluded_source_n'];
      assert(entry.source_atlas_version==='Human V1' && entry.geometry_version==='Human V2' &&
             keys.every(k=>entry[k]===layer[k]) && raw.included_n===914305 &&
             Number.isSafeInteger(entry.source_eligible_n) && Number.isSafeInteger(entry.excluded_source_n) &&
             entry.excluded_source_n>=0 && entry.source_eligible_n-entry.excluded_source_n===n,
             'Human per-cell score provenance does not match the frozen Human V2 coordinates.');
    }
    assert(Number.isSafeInteger(n)&&n>=0&&n<=grid.included_n&&Number.isSafeInteger(layer.finite_n)&&
           layer.finite_n>=0&&layer.finite_n<=n,'Invalid cell count in the program roster.');
    const ids=numbers(layer.indices,n,Uint32Array),values=numbers(layer.values,n,Float64Array);
    let prev=-1, lo=Infinity, hi=-Infinity, valid=0;
    for(let i=0;i<n;i++){
      const id=ids[i], v=values[i];
      assert(id>prev && id<grid.included_n,'Score indices must be unique, sorted and in range.'); prev=id;
      if(Number.isNaN(v))continue;
      assert(Number.isFinite(v),'The per-cell score data contain an infinite value.');
      valid++;lo=Math.min(lo,v);hi=Math.max(hi,v);
    }
    assert(valid===layer.finite_n && (valid ?
      Array.isArray(layer.range)&&layer.range.length===2&&lo===layer.range[0]&&hi===layer.range[1] :
      layer.range===null),'The score scale does not match the full roster of finite scores.');
    return {ids,values,range:layer.range,eligible_n:n,finite_n:valid};
  }
  function readFile(entry) {
    let cached = scripts.get(entry.file);
    if (cached) return cached;
    cached = new Promise((resolve,reject)=>{
      assert(src && keyFile.test(entry.file), 'Invalid score resource name.');
      const tag=document.createElement('script');
      tag.src=new URL('generated/gep/'+entry.file,src).href;
      tag.onload=()=>{
        const layer=root.CRC_GEP_LAYERS?.[layerKey(entry)];
        tag.remove();
        if (layer) resolve(layer); else reject(Error('The selected layer lacks per-cell scores.'));
      };
      tag.onerror=()=>{tag.remove();reject(Error('Could not load the per-cell scores.'));};
      document.head.append(tag);
    });
    scripts.set(entry.file,cached);
    return cached;
  }
  function load(entry,view) {
    const d=view.d, raw=root.CRC_UMAP_POINTS?.[d.species];
    if(!raw) return Promise.reject(Error('Frozen per-cell coordinates are unavailable for this species.'));
    if(!layers.has(d)) layers.set(d,new Map());
    const cache=layers.get(d), k=entry.file;
    if(!cache.has(k)) cache.set(k,(async()=>{
      const tools=root.CRC_UMAP_POINT_VIEW;
      assert(tools?.checkData&&tools.layout&&tools.background&&tools.drawAxes,'The current per-cell coordinates cannot be rendered.');
      const points=tools.checkData(raw,d);
      const [layer,digest]=await Promise.all([readFile(entry),pointDigest(raw)]);
      return {points, xySha256:digest, ...validate(layer,entry,d,raw,digest)};
    })());
    return cache.get(k);
  }
  function inScope(b,filters,mult) {
    const det=(b[2]+1)*mult+b[3]+1;
    return dims.every((k,i)=>filters[k]===all || Number(filters[k])===(i===1?det:b[i+2]));
  }
  function visit(view,filters,data,selectedN,callback) {
    let idx=0, offset=0, total=0, valid=0, missing=0, zero=0;
    const mmr=root.CRC_MMR_VIEW?.maskFor(view,filters); let bucketIndex=0;
    for(const b of view.d.buckets) {
      const limit=offset+b[7], selected=inScope(b,filters,view.mult);
      if (selected) total+=mmr ? mmr.counts[bucketIndex] : b[7];
      bucketIndex++;
      while(idx<data.ids.length && data.ids[idx]<limit) {
        const v=data.values[idx];
        if (selected && (!mmr || mmr.cells[data.ids[idx]])) {
          if(Number.isNaN(v)) missing++;
          else {valid++;if(v===0)zero++;}
          callback(data.ids[idx],v);
        }
        idx++;
      }
      offset=limit;
    }
    assert(total===selectedN && idx===data.ids.length && offset===view.d.included_n,'Filter counts differ from the coordinate counts.');
    return {total,valid,missing,zero,outside:total-valid-missing};
  }
  const cool=[36,85,162], neutral=[250,215,126], warm=[158,34,66];
  const pale=[249,226,141], strong=[20,104,117];
  const cssRGB = rgb=>'rgb('+rgb.join(',')+')';
  function colors(range) {
    if(!range)return null;
    const [lo,hi]=range;
    const mix=(a,b,t)=>a.map((v,i)=>Math.round(v+(b[i]-v)*t));
    const signed=lo<0&&hi>0;
    const maxAbs=Math.max(Math.abs(lo),Math.abs(hi));
    const low=signed?-maxAbs:lo, high=signed?maxAbs:hi;
    const stops=lo===hi?[strong,strong]:signed?[cool,neutral,warm]:[pale,strong];
    const rgb=(t)=>{
      if(stops.length===2)return mix(stops[0],stops[1],t);
      return t<=0.5?mix(cool,neutral,t*2):mix(neutral,warm,2*t-1);
    };
    const lut=Array.from({length:256},(_,i)=>rgb(i/255));
    const colorFor=v=>lut[high===low?128:Math.max(0,Math.min(255,Math.round((v-low)/(high-low)*255)))];
    return {low,high,signed,gradient:'linear-gradient(90deg,'+stops.map(cssRGB).join(',')+')',colorFor};
  }
  function paint(canvas,view,result,filters,data,displayMode) {
    const tools=root.CRC_UMAP_POINT_VIEW, d=view.d, s=tools.layout(canvas,d,data.points);
    if(!s) return null;
    const ctx=canvas.getContext('2d'); assert(ctx,'This browser does not support Canvas 2D.');
    const showContext=displayMode==='full';
    const size=s.pw*s.ph, sum=new Float32Array(size);
    const missing=showContext?new Float32Array(size):null;
    const red=new Float32Array(size), green=new Float32Array(size), blue=new Float32Array(size);
    const scale=colors(data.range);
    const stats=visit(view,filters,data,result.n,(i,value)=>{
      const pos=s.position[i], stamp=s.stamps[s.phase[i]];
      if(Number.isNaN(value)) {
        if(missing)for(let j=0;j<stamp.length;j+=2)missing[pos+stamp[j]]+=stamp[j+1];
        return;
      }
      const [r,g,b]=scale.colorFor(value);
      for(let j=0;j<stamp.length;j+=2){
        const p=pos+stamp[j], w=stamp[j+1];
        sum[p]+=w;red[p]+=r*w;green[p]+=g*w;blue[p]+=b*w;
      }
    });
    const full=showContext?tools.background(s):null, frame=ctx.createImageData(s.pw,s.ph);
    for(let p=0,i=0;p<size;p++,i+=4) {
      let bg=255;
      if(showContext){
        const back=0.65*(1-Math.exp(-full[p])), absent=.80*(1-Math.exp(-1.4*missing[p]));
        bg=(255-back*55)*(1-absent)+101*absent;
      }
      const density=sum[p], alpha=density?1-Math.exp(-2*density):0, f=density?alpha/density:0;
      frame.data[i]=bg*(1-alpha)+red[p]*f;frame.data[i+1]=bg*(1-alpha)+green[p]*f;
      frame.data[i+2]=bg*(1-alpha)+blue[p]*f;frame.data[i+3]=255;
    }
    if(canvas.width!==s.pw)canvas.width=s.pw;
    if(canvas.height!==s.ph)canvas.height=s.ph;
    ctx.putImageData(frame,0,0); tools.drawAxes(ctx,s,d);
    canvas.setAttribute('aria-label',tr('UMAP scatter plot of per-cell program scores'));
    canvas.dataset.scoreView=displayMode;
    canvas.dataset.scoreScale=JSON.stringify(scale?[scale.low,scale.high]:null);
    canvas.dataset.scoreContextCells=showContext?d.included_n:0;
    canvas.dataset.scoreRenderedMissing=showContext?stats.missing:0;
    canvas.dataset.scoreRenderedFinite=stats.valid;
    canvas.dataset.scoreRenderedZeros=stats.zero;
    return {stats,scale};
  }
  const scientific={colors,visit,validate,layerKey};
  if(typeof module==='object'&&module.exports){module.exports=scientific;return;}
  const $=id=>document.getElementById(id);
  const el=(tag,txt,cls)=>{const n=document.createElement(tag);if(txt!=null)n.textContent=txt;if(cls)n.className=cls;return n;};
  const catalog = (Array.isArray(root.CRC_GEP_CATALOG)?root.CRC_GEP_CATALOG:[]).filter(e=>
    e&&['mouse','human'].includes(e.species)&&['lineage','program','version','scale','cell_score_version'].every(k=>typeof e[k]==='string'&&e[k])&&
    e.roster_scope==='source_roster'&&keyFile.test(e.file));
  let current,menu,side,notice,annotationCaption='',entry=null,requestedKey='',wanted='',lastSpecies='',lastFilters=null,token=0,pending=null,failed='',loaded=null,uiKey=null,lastLanguage;
  let displayMode='full', technicalOpen=false;
  const lineageLabel=key=>root.CRCAtlasLabels?.lineage(key)??tr(key);
  function clearPaintEvidence() {
    const canvas=$('map');
    for(const k of ['scoreView','scoreScale','scoreContextCells','scoreRenderedMissing','scoreRenderedFinite','scoreRenderedZeros'])delete canvas.dataset[k];
  }
  function displayControls() {
    const fieldset=el('fieldset',null,'gep-display-options');
    fieldset.append(el('legend',tr('UMAP display')));
    for(const [mode,label] of [['full','Full atlas context'],['scored','Scored cells only']]){
      const radio=el('input');
      radio.type='radio';radio.name='gep-display-mode';radio.value=mode;
      radio.id='gep-context-'+mode;radio.checked=mode===displayMode;
      radio.setAttribute('aria-controls','map');
      radio.onchange=()=>{if(radio.checked){displayMode=mode;current.refresh();}};
      const text=el('label',null,'gep-display-choice');
      text.append(radio,el('span',tr(label)));
      fieldset.append(text);
    }
    return fieldset;
  }
  function setup(){
    if(menu)return;
    annotationCaption=$('caption').dataset.atlasFallbackText || $('caption').textContent;
    const wrap=el('label',null,'gep-menu'), title=el('span',tr('Gene expression program'));
    title.dataset.i18n='Gene expression program';wrap.append(title);
    menu=el('select');menu.dataset.i18nAriaLabel='Per-cell gene expression program or cell type';
    menu.setAttribute('aria-label',tr(menu.dataset.i18nAriaLabel));wrap.append(menu);
    $('color-wrap').insertAdjacentElement('beforebegin',wrap);
    notice=el('div',null,'gep-notice');notice.hidden=true;notice.setAttribute('role','status');$('canvas-wrap').append(notice);
    side=el('section',null,'gep-side');side.setAttribute('aria-live','polite');
    document.querySelector('.legendcard').prepend(side);
    menu.onchange=()=>{select(menu.value); current.refresh();};
  }
  function select(k) {
    if(wanted===k && (!k || entry?.species===current?.species || k===requestedKey))return;
    if(wanted && !k && $('caption')) $('caption').textContent=tr(annotationCaption);
    wanted=k; entry=catalog.find(e=>layerKey(e)===k)||null;
    token++; pending=null; loaded=null; failed=''; uiKey=null;
  }
  function label(e,full=false) {
    const dup=catalog.some(x=>x!==e&&x.species===e.species&&x.lineage===e.lineage&&x.program===e.program);
    return lineageLabel(e.lineage)+' · '+e.program+(full||dup?' · '+e.version:'');
  }
  function sync(context) {
    current=context;setup();notice.hidden=true;
    const reset=lastSpecies!==context.species || lastFilters!==context.filters;
    const wasActive=Boolean(wanted),p=context.requested;
    if(reset){
      lastSpecies=context.species;lastFilters=context.filters;requestedKey='';
      if(p?.get('lineage')&&p.get('gep')) requestedKey=JSON.stringify([context.species,p.get('lineage'),p.get('gep'),p.get('version')||'']);
      select(requestedKey);
    }
    const language=root.AtlasI18n?.language;
    if(reset || lastLanguage!==language){
      lastLanguage=language;
      menu.replaceChildren(new Option(tr('Color by cell type'),''),...catalog.filter(e=>e.species===context.species).map(e=>new Option(label(e),layerKey(e))));
      if(requestedKey&&!catalog.some(e=>layerKey(e)===requestedKey)){
        menu.add(new Option(tr('{lineage} · {program} (unavailable)',{lineage:tr(p.get('lineage')),program:p.get('gep')}),requestedKey));
      }
      if(!requestedKey && menu.options.length===1){const opt=new Option(tr('No per-cell scores are available for this species'));opt.disabled=true;menu.add(opt);}
    }
    menu.value=wanted;
    if(wasActive&&!wanted && !context.showOriginal)$('caption').textContent=tr(annotationCaption);
    document.body.classList.toggle('gep-active',Boolean(wanted));
    if(!wanted){side.replaceChildren();side.hidden=true;clearPaintEvidence();return;}
    side.hidden=false;
    const k=JSON.parse(wanted);
    $('plot-title').textContent=tr('{species} {lineage} · {program}',{species:tr(({mouse:'Mouse',human:'Human'}[context.species]||'')),lineage:lineageLabel(k[1]),program:k[2]});
    if(context.showOriginal){clearPaintEvidence();$('plot-title').textContent=tr('Figure 2 cell-type reference panel');side.replaceChildren(el('p',tr('Showing the Figure 2 cell-type reference panel. Return to the filtered view to see program scores.')));return;}
    if(!context.view||context.errorText){if(!$('original').hidden)$('plot-title').textContent=tr('Figure 2 cell-type reference panel');side.replaceChildren(el('p',context.errorText||tr('Interactive coordinates are unavailable for this species.')));return;}
    if(!entry){side.replaceChildren(el('p',tr('Per-cell program scores are unavailable for this version. Use the program selector to return to cell-type colors.')));return;}
    if(!loaded && !pending&&!failed){
      const seq=token;
      pending=load(entry,context.view).then(value=>{
        if(seq!==token)return;loaded=value;pending=null;current.refresh();
      }).catch(e=>{
        if(seq!==token)return;failed=e.message||'Could not verify per-cell scores.';pending=null;current.refresh();
      });
    }
    if(!loaded) side.replaceChildren(el('p',tr(failed||'Loading and verifying per-cell scores.')));
  }
  function writeStats(stats,scale) {
    const k=JSON.stringify([wanted,stats,scale?.low,scale?.high,root.AtlasI18n?.language]);
    if(k===uiKey && side.querySelector('.gep-stats'))return;
    uiKey=k;
    const isHuman=entry.species==='human';
    const h=el('h2',label(entry));
    const sub=el('p',tr(isHuman?'Raw human per-cell programme score':'Raw mouse per-cell projection score'),'gep-score-unit');
    const items=[['Finite scores',stats.valid],['True zeros',stats.zero],['Missing in the roster',stats.missing],['Selected cells outside the roster',stats.outside]];
    const dl=el('dl',null,'gep-stats');
    for(const [txt,n] of items)dl.append(el('dt',tr(txt)),el('dd',fmt(n)));
    const children=[h,sub,dl];
    if(scale){
      const bar=el('div',null,'gep-ramp');bar.style.background=scale.gradient;
      const ticks=el('div',null,'gep-ticks');ticks.append(el('span',scoreText(scale.low)));
      if(scale.signed)ticks.append(el('span','0'));
      if(scale.low!==scale.high)ticks.append(el('span',scoreText(scale.high)));
      children.push(bar,ticks);
      if(scale.low===scale.high)children.push(el('p',tr('All finite scores in this layer have the same value.')));
    }
    children.push(displayControls());
    if(!stats.valid)children.push(el('p',tr('The current filters select no finite scores.')));
    children.push(
      el('p',tr('Finite scores include true zeros. Missing values are within the scoring roster. Cells outside the roster were outside the scoring scope.')),
      el('p',tr('The colour scale is fixed for the selected programme and species. Raw scores cannot be compared directly across species. Figure 6c model scores use fixed human-reference rZ.'))
    );
    if(isHuman&&entry.excluded_source_n>0){
      children.push(el('p',tr('Excluded from this overlay because the frozen cell annotation does not match the source scoring lineage: {count}.',{count:fmt(entry.excluded_source_n)})));
    }
    const details=el('details',null,'gep-technical');
    details.open=technicalOpen;details.ontoggle=()=>{technicalOpen=details.open;};
    details.append(el('summary',tr('Technical details')),el('ul'));
    const technical=[
      ['Score source scale: {scale}',{scale:describeScale(entry.scale)}],
      ['Per-cell score version: {version}',{version:entry.cell_score_version}],
      ['Programme version: {version}',{version:entry.version}],
      ['Full scoring roster: {eligible} cells, including {finite} finite scores.',
        {eligible:fmt(loaded.eligible_n),finite:fmt(loaded.finite_n)}],
      ['Frozen coordinate SHA-256: {digest}',{digest:loaded.xySha256}]
    ];
    for(const [message,params] of technical)details.lastElementChild.append(el('li',tr(message,params)));
    children.push(details);
    side.replaceChildren(...children);
  }
  function blank(canvas,txt){
    clearPaintEvidence();
    const ctx=canvas.getContext('2d');if(ctx){ctx.save();ctx.setTransform(1,0,0,1,0,0);ctx.clearRect(0,0,canvas.width,canvas.height);ctx.restore();}
    canvas.setAttribute('aria-label',txt);
    notice.textContent=txt;notice.hidden=false;
    $('caption').textContent=txt;
  }
  function draw({canvas,view,result,filters}) {
    if(!wanted || current?.showOriginal)return false;
    if(!entry || !loaded || failed){
      blank(canvas,tr(failed||(!entry?'Per-cell scores are unavailable for this program.':'Verifying per-cell scores against the frozen UMAP.')));return true;
    }
    try{
      const output=paint(canvas,view,result,filters,loaded,displayMode);
      if(output)writeStats(output.stats,output.scale);
      notice.hidden=true;
      $('caption').textContent=tr(displayMode==='full'
        ? 'Coloured points show finite scores, including zero. Dark grey marks missing scores in the selected roster. Light grey shows the full atlas. Overlapping points may blend.'
        : 'Only selected cells with finite scores are drawn, including true zeros. The frozen coordinates and score colour scale remain the same.');
    }catch(e){
      failed=e.message||'Could not render per-cell scores.'; side.replaceChildren(el('p',tr(failed)));blank(canvas,tr(failed));
    }
    return true;
  }
  function setSelectedProgram(key) {
    if(!current || typeof key!=='string' ||
       (key && !catalog.some(e=>e.species===current.species && layerKey(e)===key)))return false;
    if(key!==wanted){select(key);current.refresh();}
    return true;
  }
  root.CRC_GEP_VIEW={sync,draw,getSelectedProgram:()=>wanted,setSelectedProgram};
})(typeof window==='undefined'?globalThis:window);
