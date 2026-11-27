/* CRC UMAP padded viewport v1 */
(function (root) {
  "use strict";
  if (root.CRC_UMAP_VIEWPORT?.version === 1) return;

  function computeViewport(width, height, grid) {
    if (width < 100 || height < 90) return null;
    const left = 46, right = 16, top = 12, bottom = 41;
    const availableWidth = width - left - right, availableHeight = height - top - bottom;
    const [dataXMin, dataXMax] = grid.x_range, [dataYMin, dataYMax] = grid.y_range;
    const dx = dataXMax - dataXMin, dy = dataYMax - dataYMin;
    // A single scale preserves angles. The pixel minimum also protects very narrow axes.
    const fraction = 0.06, minPadPx = 5;
    const scale = Math.min(availableWidth / (dx * (1 + 2 * fraction)),
      availableHeight / (dy * (1 + 2 * fraction)),
      (availableWidth - 2 * minPadPx) / dx, (availableHeight - 2 * minPadPx) / dy);
    const dataWidth = dx * scale, dataHeight = dy * scale;
    const padX = Math.max(dataWidth * fraction, minPadPx);
    const padY = Math.max(dataHeight * fraction, minPadPx);
    const w = dataWidth + 2 * padX, h = dataHeight + 2 * padY;
    const x0 = left + (availableWidth - w) / 2, y0 = top + (availableHeight - h) / 2;
    return {
      x0, y0, w, h, scale,
      xMin: dataXMin - padX / scale, xMax: dataXMax + padX / scale,
      yMin: dataYMin - padY / scale, yMax: dataYMax + padY / scale,
      dataLeft: x0 + padX, dataTop: y0 + padY, dataWidth, dataHeight
    };
  }

  function makeTicks(min, max, desired) {
    const approximate = (max - min) / desired;
    const magnitude = 10 ** Math.floor(Math.log10(approximate));
    const step = [1, 2, 5, 10].find(v => v * magnitude >= approximate) * magnitude;
    const start = Math.ceil(min / step), end = Math.floor(max / step), values = [];
    for (let i = 0; i <= end - start && i <= desired + 1; i++) {
      values.push(Number(((start + i) * step).toPrecision(10)));
    }
    return values;
  }

  function paintAxes(ctx, viewport, rx, ry) {
    const {x0, y0, w, h, scale, xMin, xMax, yMin, yMax} = viewport;
    const bottom = y0 + h;
    ctx.save();
    ctx.setTransform(rx, 0, 0, ry, 0, 0);
    ctx.lineWidth = 0.8;
    ctx.strokeStyle = "#97a39d";
    ctx.fillStyle = "#475d53";
    ctx.font = "11px system-ui, sans-serif";
    ctx.beginPath();
    ctx.moveTo(x0, y0);
    ctx.lineTo(x0, bottom);
    ctx.lineTo(x0 + w, bottom);
    ctx.textAlign = "center";
    for (const value of makeTicks(xMin, xMax, Math.max(2, Math.min(6, Math.floor(w / 62))))) {
      const x = x0 + (value - xMin) * scale;
      ctx.moveTo(x, bottom);
      ctx.lineTo(x, bottom + 3);
      ctx.fillText(String(value), x, bottom + 16);
    }
    ctx.textAlign = "right";
    for (const value of makeTicks(yMin, yMax, Math.max(2, Math.min(6, Math.floor(h / 48))))) {
      const y = y0 + (yMax - value) * scale;
      ctx.moveTo(x0, y);
      ctx.lineTo(x0 - 3, y);
      ctx.fillText(String(value), x0 - 6, y + 4);
    }
    ctx.stroke();
    ctx.textAlign = "center";
    ctx.fillText(root.AtlasI18n?.t("UMAP 1") || "UMAP 1", x0 + w / 2, bottom + 32);
    ctx.translate(Math.max(10, x0 - 35), y0 + h / 2);
    ctx.rotate(-Math.PI / 2);
    ctx.fillText(root.AtlasI18n?.t("UMAP 2") || "UMAP 2", 0, 0);
    ctx.restore();
  }

  root.CRC_UMAP_VIEWPORT = {version: 1, layout: computeViewport, ticks: makeTicks, drawAxes: paintAxes};
})(typeof window === "undefined" ? globalThis : window);
/* End CRC UMAP padded viewport v1 */
(function(root){
'use strict';
const names=Object.assign(Object.create(null),{mouse:'Mouse',human:'Human'}),dimNames=['major','detail','model','tissue','cohort'];
const palette=['#0072B2','#D55E00','#009E73','#754D86','#A66B00','#4F6D83','#B4517D','#6B762B','#527FA5','#934730','#277469','#845F3E','#67549A','#AE5A49','#3C7951','#43638D','#94622B','#755A70','#5D7C94','#9D4B65'];
const mouseDetailPalette=[...palette,'#6A3D9A','#A13528','#2E7059','#C58B27','#167A8B','#A42D62','#95A03A','#CB6F67','#6D82B7','#43514A','#8D603F','#CB629B','#256C92','#2A9371','#A29B64','#907AA7','#4C7839','#B67035','#77949E','#71566A'];
const mouseDisplayPalette=[...mouseDetailPalette,'#D0D0D0'];
const currentPalette=()=>species==='mouse'&&shade==='detail'?mouseDisplayPalette:palette;
const at={major:2,detail:3,model:4,tissue:5,cohort:6};
const all='*';
const tr=(key,params)=>root.AtlasI18n?.t(key,params) ?? key;
const locale=()=>root.AtlasI18n?.locale || 'en';
const displayLabel=(field,value)=>{
 if(field==='major'||field==='detail')return root.CRCAtlasLabels?.cellType(value)??tr(value);
 if(field==='cohort')return tr(value==='human'?'Discovery cohort':value==='external'?'External cohort':value);
 return field==='model'?value:tr(value);
};
const fmt=x=>Number(x).toLocaleString(locale());
const validInt=n=>Number.isSafeInteger(n)&&n>=0;
function prepare(d,species){
 const expected=root.CRC_ATLAS_RELEASE?.[species];
 if(expected && (d?.atlas_n!==expected.total || d?.included_n!==expected.total || d?.input_n!==expected.total))throw Error('The atlas cells do not match the configured release.');
 if(!d||d.species!==species||!Array.isArray(d.grid)||d.grid.length!==2||!d.grid.every(n=>validInt(n)&&n>0&&n<=2048))throw Error('Invalid species or coordinate grid.');
 for(const r of [d.x_range,d.y_range])if(!Array.isArray(r)||r.length!==2||!r.every(Number.isFinite)||r[1]<=r[0])throw Error('Invalid coordinate range.');
 for(const k of dimNames){const a=d.dims?.[k];if(!Array.isArray(a)||a.some(v=>typeof v!=='string')||new Set(a).size!==a.length)throw Error('Invalid annotation labels.');}
 if(!Array.isArray(d.buckets)||!validInt(d.input_n)||!validInt(d.included_n)||d.included_n<1||d.included_n>d.input_n||(!d.dims.major.length&&!d.dims.detail.length))throw Error('Invalid cell count or annotations.');
 const priorMajor=expected?.majorPaletteOrder||[];
 const priorDetails=new Map((expected?.detailPaletteOrder||[]).map((pair,i)=>[JSON.stringify(pair),i]));
 const [w,h]=d.grid,base=new Float64Array(w*h),mult=d.dims.detail.length+1,entries=new Map(),majorEntries=new Map(); let n=0;
 for(let i=0;i<d.dims.major.length;i++){
  const label=d.dims.major[i],published=priorMajor.indexOf(label);
  majorEntries.set(i,{id:i,major:i,label,palette:published<0?i:published});
 }
 for(const b of d.buckets){
  if(!Array.isArray(b)||b.length!==8||!validInt(b[0])||b[0]>=w||!validInt(b[1])||b[1]>=h||!validInt(b[7])||b[7]<1)throw Error('Invalid grid record.');
  for(const k of dimNames){const v=b[at[k]],len=d.dims[k].length;if(len===0?v!==-1:!validInt(v)||v>=len)throw Error('Invalid category index.');}
  const id=(b[2]+1)*mult+b[3]+1;
  if(d.dims.detail.length&&!entries.has(id))entries.set(id,{id,major:b[2],label:(b[2]>=0?d.dims.major[b[2]]+' / ':'')+d.dims.detail[b[3]],detail:b[3]});
  base[b[1]*w+b[0]]+=b[7];n+=b[7];
 }
 if(!Number.isSafeInteger(n)||n!==d.included_n)throw Error('The grid cell count differs from the plotted total.');
 const unassigned=d.dims.detail.indexOf('Unassigned');
 const otherEndothelial=d.dims.detail.indexOf('Other endothelial');
 const displaySplit=species==='mouse'&&unassigned>=0&&otherEndothelial>=0;
 // Use the original paired-label order for unaffected detail colors after the split.
 const detailOrder=e=>displaySplit&&e.detail===otherEndothelial?unassigned:e.detail;
 const sorted=[...entries.values()].sort((a,b)=>(a.major-b.major)||(detailOrder(a)-detailOrder(b)));
 sorted.forEach((e,i)=>{
  const oldIndex=priorDetails.get(JSON.stringify([d.dims.major[e.major],d.dims.detail[e.detail]]));
  e.palette=displaySplit&&(e.detail===unassigned||e.detail===otherEndothelial)?mouseDetailPalette.length:(oldIndex??i);
 });
 return {d,base,mult,details:sorted,detailMap:entries,majorMap:majorEntries};
}
function collect(view,filters,color){
 const {d,base,mult}=view,totals=new Float64Array(base.length),max=new Float64Array(base.length),winners=new Int32Array(base.length);
 winners.fill(-1); const categoryBin=new Map(),counts=new Map();
 const categories=color==='detail'?view.detailMap:view.majorMap;
 const stride=Math.max(1,(d.dims.major.length+1)*mult+mult+1,d.dims.major.length+1);
 let n=0;
 for(const b of d.buckets){
  const det=(b[2]+1)*mult+b[3]+1;
  if((filters.major!==all&&b[2]!==+filters.major)||(filters.detail!==all&&det!==+filters.detail)||(filters.model!==all&&b[4]!==+filters.model)||(filters.tissue!==all&&b[5]!==+filters.tissue)||(filters.cohort!==all&&b[6]!==+filters.cohort))continue;
  const idx=b[1]*d.grid[0]+b[0],cat=color==='detail'?det:b[2],k=idx*stride+cat;
  totals[idx]+=b[7];categoryBin.set(k,(categoryBin.get(k)||0)+b[7]);counts.set(cat,(counts.get(cat)||0)+b[7]);n+=b[7];
 }
 for(const [k,v] of categoryBin){const idx=Math.floor(k/stride),cat=k%stride;if(v>max[idx]){max[idx]=v;winners[idx]=cat;}else if(v===max[idx])winners[idx]=-2;}
 return {n,totals,winners,counts,categories};
}
function linked(d,params){
 const filters={major:all,detail:all,model:all,tissue:all,cohort:all};
 for(const k of ['model','tissue','cohort']){
  if(!params.has(k))continue;
  const value=params.get(k),allowed=d.species==='mouse'?['model','tissue']:['cohort'];
  if(!allowed.includes(k)||!d.dims[k].length||!value||!d.dims[k].includes(value))throw Error('No exact atlas match for '+k+' = '+String(value)+'. Reset filters to see the complete species map.');
  filters[k]=String(d.dims[k].indexOf(value));
 }
 return filters;
}
const api={prepare,collect,linked};
if(typeof module==='object'&&module.exports){module.exports=api;return;}
const $=id=>document.getElementById(id),set=(id,v)=>{$(id).textContent=v;};
// View-owned labels use their current state rather than a static initial value.
$('caption').dataset.atlasFallbackText=$('caption').dataset.i18n || '';
for (const id of ['status','plot-title','caption','empty-title','empty-desc','toggle-original']) {
 $(id).removeAttribute('data-i18n');
}
$('map').removeAttribute('data-i18n-aria-label');

function categoryLabel(info) {
 if (!info) return '';
 const {major,detail}=info;
 return detail==null ? displayLabel('major',info.label) :
  [major>=0?displayLabel('major',view.d.dims.major[major]):'',displayLabel('detail',view.d.dims.detail[detail])].filter(Boolean).join(' / ');
}
const data=root.CRC_UMAP_DATA||{},cache={};let species='mouse',view=null,result=null,plotbox=null,lastURL=null,filterState={},shade='major',errorText='',frame=0,showOriginal=false,requested=null,linkError=null;
function opt(select,items,val){
 select.replaceChildren(new Option(tr('All'),all),...items.map(([v,l])=>new Option(l,String(v))));
 select.value=val;
 if(select.value==='')select.value=all;
}
function fromUrl(){
 const search=new URLSearchParams(location.search),hash=new URLSearchParams(location.hash.slice(1));
 for(const [k,v]of hash)if(!search.has(k))search.set(k,v);
 return search;
}
function hasReference(){ return Boolean(root.CRC_PUBLIC_UMAP_ASSETS?.[species]?.reference); }
function reference(visible){
 const enabled=visible&&hasReference(),path='assets/reference/'+species+'.png?v='+encodeURIComponent(root.CRC_ATLAS_RELEASE?.build || '');
 $('original').hidden=!enabled;
 if(enabled){
  $('original-image').src=path;$('original-image').alt=tr('Figure 2 reference panel: {species} detailed cell types, full atlas.',{species:tr(names[species])});
  $('original-link').href=path;$('original-large').href=path;
 }
}
function empty(title,msg){
 $('canvas-wrap').hidden=true;$('caption').hidden=true;$('empty').hidden=false;set('empty-title',title);set('empty-desc',msg);
}
const trField=name=>({model:'Model',tissue:'Tissue',cohort:'Cohort'}[name] || name);
function cleanFilters(){return Object.fromEntries(dimNames.map(k=>[k,all]));}
function useSpecies(next,link=null){
 species=next;view=result=null;showOriginal=false;requested=link;errorText='';linkError=null;filterState=cleanFilters();
 if(!names[species]){errorText='Unknown species in the link. Select Mouse or Human.';}
 else if(data[species]){
  try{view=cache[species]||(cache[species]=prepare(data[species],species));}
  catch(e){errorText=e.message;}
  if(view&&link){try{filterState=linked(view.d,link);}catch(e){
    errorText=e.message;
    const match=e.message.match(/^No exact atlas match for (\w+) = (.+)\. Reset filters/);
    if(match) linkError={field:trField(match[1]), value:match[2]};
  }}
 }
 shade=view&&!view.d.dims.major.length?'detail':'major';
 for(const s of Object.keys(names))$(s).setAttribute('aria-pressed',String(s===species));
 options();refresh();
}
function options(){
 for(const k of dimNames){
  const enabled=view&&view.d.dims[k].length&&(k==='model'||k==='tissue'?species==='mouse':k==='cohort'?species==='human':true);
  $(k+'-wrap').hidden=!enabled;if(!enabled)continue;
  const items=k==='detail'?view.details.filter(c=>filterState.major===all||c.major===+filterState.major).map(c=>[c.id,categoryLabel(c)]):view.d.dims[k].map((s,i)=>[i,displayLabel(k,s)]);
  opt($(k),items,filterState[k]);
 }
 $('color-wrap').hidden=!view;
 if(view){const modes=['major','detail'].filter(k=>view.d.dims[k].length);$('color').replaceChildren(...modes.map(k=>new Option(tr(k==='major'?'Major cell type':'Detailed cell type'),k)));$('color').value=shade;}
}
function fillLegend(){
 const box=$('legend');box.replaceChildren();
 if(!result){set('legend-count','');box.appendChild(Object.assign(document.createElement('span'),{className:'none',textContent:tr('Legend entries appear when data are available.')}));return;}
 const colors=currentPalette();
 const sorted=[...result.counts].sort((a,b)=>b[1]-a[1]||a[0]-b[0]);set('legend-count',tr('{count} types',{count:fmt(sorted.length)}));
 if(!sorted.length){box.appendChild(Object.assign(document.createElement('span'),{className:'none',textContent:tr('No cells match the current filters.')}));return;}
 for(const [id,n]of sorted){
  const info=result.categories.get(id),btn=document.createElement('button'),dot=document.createElement('i'),label=document.createElement('span'),count=document.createElement('b');
  btn.type='button';dot.className='dot';dot.style.background=colors[info.palette%colors.length];label.textContent=categoryLabel(info);count.textContent=fmt(n);
  btn.title=tr('Filter to {category}',{category:categoryLabel(info)});btn.append(dot,label,count);btn.onclick=()=>{
   if(shade==='major'){filterState.major=String(id);filterState.detail=all;}
   else{filterState.major=info.major>=0?String(info.major):all;filterState.detail=String(id);}
   options();refresh();
  };box.appendChild(btn);
 }
}
function refresh(){
 const release=root.CRC_ATLAS_RELEASE?.[species];
 const versionNote=$('atlas-data-version');
 if(versionNote)versionNote.textContent=release?tr('Atlas version: {version}',{version:tr(release.version)}):'';

 result=null;$('celltip').hidden=true;
 const uiError=linkError && errorText ? tr('No exact atlas match for {field} = {value}. Reset filters to see the complete species map.',{field:tr(linkError.field),value:linkError.value}) : tr(errorText);
 set('plot-title',tr('{species} cell distribution',{species:tr(names[species]||'Species')}));set('filter-note','');set('input-note','');
 $('status').classList.toggle('error',Boolean(errorText));
 if(!view||errorText){
  reference(true);$('toggle-wrap').hidden=true;$('empty').classList.toggle('compact',hasReference());
  const targets=requested?['model','tissue','cohort'].filter(k=>requested.has(k)).map(k=>requested.get(k)):[];
  const disabled=hasReference() ?
    (targets.length ? tr('The unfiltered reference panel is shown for {targets}.',{targets:targets.join(' · ')}) : tr('Showing the unfiltered Figure 2 reference panel.')) :
    tr('The frozen atlas layer could not be loaded for this species.');
  set('filter-note',disabled);
  set('selected-n','—');set('total-n',view?fmt(view.d.included_n):'—');set('status',uiError||disabled);
  empty(tr(errorText?'Could not apply the selected filters':'Interactive coordinates are unavailable'),uiError||tr('Model, cohort, tissue and cell-type filters require the frozen coordinates.'));fillLegend();
 root.CRC_GEP_VIEW?.sync({species, view, result, filters:filterState, requested, showOriginal, errorText:uiError, refresh});
 root.CRC_MMR_VIEW?.sync({species,view,result,filters:filterState,shade,refresh,requested,showOriginal,errorText:uiError});
 
 return;
 }
 const {d}=view;result=collect(view,filterState,shade);
 result=root.CRC_MMR_VIEW?.apply({species,view,result,filters:filterState,shade,refresh,requested,showOriginal})||result;
 set('selected-n',fmt(result.n));set('total-n',fmt(d.included_n));
 const notes=[];
 const outside=d.outside_input_n>0;
 const exclusions=Object.entries(d.exclusions||{}).filter(([,n])=>Number(n)>0);
 if (d.atlas_n!==d.included_n||d.input_n!==d.included_n||outside||exclusions.length) {
  if(validInt(d.atlas_n))notes.push(tr('Full atlas: {count} cells',{count:fmt(d.atlas_n)}));
  notes.push(tr('Coordinate input: {count} cells',{count:fmt(d.input_n)}));
  if(outside)notes.push(tr('Outside the frozen plotting subset: {count}',{count:fmt(d.outside_input_n)}));
  for(const [label,n] of exclusions)notes.push(tr('{label}: {count}',{label:tr(label==='display_mask_false'?'Excluded by the original display rules':label),count:fmt(n)}));
 }
 if(species==='mouse')notes.push(tr('Tumor-like is a provisional annotation.'));
 if(species==='mouse'&&!d.dims.detail.length)notes.push(tr('Detailed per-cell annotations are unavailable.'));
 set('input-note',notes.join(' · '));
 const parts=dimNames.filter(k=>filterState[k]!==all).map(k=>k==='detail'?categoryLabel(view.detailMap.get(+filterState[k])):displayLabel(k,d.dims[k][+filterState[k]]));
  set('filter-note',parts.length?parts.join(' · '):tr('All plotted cells'));
 $('filter-note').dataset.unfiltered=String(!parts.length);
 set('status',result.n?(parts.length?tr('The current selection contains {percent}% of the plotted cells.',{percent:(100*result.n/d.included_n).toLocaleString(locale(),{maximumFractionDigits:2})}):tr('Showing all plotted cells for this species.')):tr('No cells match all filters.'));
 $('empty').hidden=true;$('toggle-wrap').hidden=!hasReference();set('toggle-original',tr(showOriginal?'Return to the filtered view':'View the Figure 2 reference panel'));
 reference(showOriginal);$('canvas-wrap').hidden=showOriginal;$('caption').hidden=showOriginal;
 if(showOriginal)set('filter-note',tr('The Figure 2 reference panel shows all cells. The counts reflect the current filters.'));
 fillLegend();
 root.CRC_GEP_VIEW?.sync({species, view, result, filters:filterState, requested, showOriginal, errorText:uiError, refresh});
 root.CRC_MMR_VIEW?.sync({species,view,result,filters:filterState,shade,refresh,requested,showOriginal,errorText:uiError});
 
 if(!showOriginal)scheduleDraw();
}
function scheduleDraw(){if(frame)cancelAnimationFrame(frame);frame=requestAnimationFrame(()=>{frame=0;draw();});}
function draw(){
 if(!view||!result||$('canvas-wrap').hidden)return;
 const colors=currentPalette();
 if (root.CRC_GEP_VIEW?.draw({canvas:$('map'), view, result, filters:filterState})) {
   plotbox=null;
   return;
 }
 if (root.CRC_MMR_VIEW?.draw({canvas:$('map'),view,result,filters:filterState,shade,palette:colors})) {
   plotbox=null;
   return;
 }
 if (root.CRC_UMAP_POINT_VIEW?.draw({canvas:$('map'),view,result,filters:filterState,shade,palette:colors})) {
   plotbox=null;
   return;
 }

 const canvas=$('map'),ctx=canvas.getContext('2d');
 if(!ctx){empty(tr('Could not render the layer'),tr('This browser does not support Canvas 2D. Legend entries and filtered counts are still available.'));return;}
 const rect=canvas.getBoundingClientRect(),cw=Math.max(rect.width,1),ch=Math.max(rect.height,1),ratio=Math.min(root.devicePixelRatio||1,2);
 canvas.width=Math.round(cw*ratio);canvas.height=Math.round(ch*ratio);ctx.setTransform(canvas.width/cw,0,0,canvas.height/ch,0,0);ctx.clearRect(0,0,cw,ch);
 const {d,base}=view,[nx,ny]=d.grid;
 const viewport=root.CRC_UMAP_VIEWPORT.layout(cw,ch,d);
 if(!viewport){plotbox=null;return;}
 const {dataLeft:l,dataTop:t,dataWidth:w,dataHeight:h}=viewport;
 const sw=w/nx,sh=h/ny;
 plotbox={l,t,w,h,sw,sh,nx,ny};
 const peak=result.totals.reduce((a,b)=>Math.max(a,b),1);
 ctx.fillStyle='#f8faf7';ctx.fillRect(viewport.x0,viewport.y0,viewport.w,viewport.h);
 for(let i=0;i<base.length;i++){if(!base[i])continue; const x=l+(i%nx)*sw,y=t+(ny-1-Math.floor(i/nx))*sh;ctx.fillStyle='#d6dfd7';ctx.fillRect(x,y,sw+.08,sh+.08);}
 for(let i=0;i<result.totals.length;i++){
  if(!result.totals[i])continue;const c=result.winners[i],x=l+(i%nx)*sw,y=t+(ny-1-Math.floor(i/nx))*sh;
  ctx.fillStyle=c===-2?'#37413e':colors[result.categories.get(c).palette%colors.length];
  ctx.globalAlpha=.42+.58*Math.log1p(result.totals[i])/Math.log1p(peak);ctx.fillRect(x,y,sw+.08,sh+.08);
 }
 ctx.globalAlpha=1;root.CRC_UMAP_VIEWPORT.drawAxes(ctx,viewport,canvas.width/cw,canvas.height/ch);
}
$('toggle-original').onclick=()=>{showOriginal=!showOriginal;refresh();};
for(const s of Object.keys(names))$(s).onclick=()=>useSpecies(s);
$('reset').onclick=()=>useSpecies(names[species]?species:(data.mouse?'mouse':data.human?'human':'mouse'));
for(const k of dimNames)$(k).onchange=(e)=>{errorText='';filterState[k]=e.target.value;if(k==='major')filterState.detail=all;options();refresh();};
$('color').onchange=e=>{shade=e.target.value;refresh();};
$('map').onpointermove=e=>{
 const tip=$('celltip');if(!plotbox||!result)return;const rect=$('map').getBoundingClientRect(),x=e.clientX-rect.left,y=e.clientY-rect.top,{l,t,w,h,sw,sh,nx,ny}=plotbox;
 if(x<l||x>=l+w||y<t||y>=t+h){tip.hidden=true;return;}
 const idx=(ny-1-Math.floor((y-t)/sh))*nx+Math.floor((x-l)/sw);if(!view.base[idx]){tip.hidden=true;return;}
 const n=result.totals[idx],cat=result.winners[idx],label=n?(cat===-2?tr('Joint most frequent cell types'):categoryLabel(result.categories.get(cat))):'';
 tip.textContent=tr('Selected in this bin: {selected} of {total} cells',{selected:fmt(n),total:fmt(view.base[idx])})+(label?'\n'+label:'');tip.hidden=false;
 tip.style.left=Math.max(0,Math.min(x+9,rect.width-tip.offsetWidth-5))+'px';tip.style.top=Math.max(0,Math.min(y+9,rect.height-tip.offsetHeight-5))+'px';
};
$('map').onpointerleave=()=>{$('celltip').hidden=true;};
root.addEventListener('resize',scheduleDraw);
root.addEventListener('atlas:languagechange',()=>{
 $('celltip').hidden=true;
 options();
 refresh();
});
lastURL=fromUrl();
useSpecies(lastURL.get('species')||(lastURL.has('model')||lastURL.has('tissue')?'mouse':lastURL.has('cohort')?'human':data.mouse?'mouse':data.human?'human':'mouse'),lastURL);
})(typeof window==='undefined'?{}:window);
