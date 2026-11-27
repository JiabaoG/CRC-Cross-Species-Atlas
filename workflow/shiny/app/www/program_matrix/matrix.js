/* A local, same-page view of the records already accepted by the Shiny atlas. */
(function (root) {
  'use strict';

  const lineageNames = new Map([
    ['TAM', 'TAM'], ['Fibroblast', 'Fibroblasts'], ['Epithelial', 'Epithelial cells'],
    ['T', 'T cells'], ['B', 'B cells'], ['Endothelial', 'Endothelial cells']
  ]);
  const t = (message, values) => root.AtlasI18n ? root.AtlasI18n.t(message, values) : message;
  const key = p => JSON.stringify([p.lineage, p.program]);
  const programName = p => t(lineageNames.get(p.lineage)) + ' · ' + p.program;
  const numberText = raw => {
    const n = Number(raw);
    return n === 0 ? '0' : Number(n.toPrecision(5)).toString().replace(/^-/, '−');
  };

  function rankRecords(records, mode='score') {
    if (mode !== 'score' && mode !== 'distance') throw Error('Unknown program sort order.');
    const distance = mode === 'distance';
    if (distance && records.some(r=>r.p?.scale !== 'rZ')) throw Error('Sorting by distance from the human reference median applies only to rZ.');
    const metric = r => distance ? Math.abs(Number(r.origin.score)) : Number(r.origin.score);
    const sorted = [...records].sort((a, b) => {
      if (a.finite !== b.finite) return a.finite ? -1 : 1;
      return a.finite ? (distance ? metric(a)-metric(b) : metric(b)-metric(a)) : 0;
    });
    let lastValue, lastRank;
    return sorted.map((r, i) => {
      if (!r.finite) return distance ? {r, rank:null, distance:null} : {r, rank:null};
      const value = metric(r);
      if (lastRank === undefined || value !== lastValue) lastRank = i + 1;
      lastValue = value;
      return distance ? {r, rank:lastRank, distance:value} : {r, rank:lastRank};
    });
  }

  function validate(atlas) {
    if (!atlas?.full) return false;
    if (atlas.models.length !== 17 || atlas.catalog.length !== 30 ||
        new Set(atlas.models).size !== 17 || new Set(atlas.catalog.map(key)).size !== 30) {
      throw Error('The Figure 6 model or program catalog is incomplete.');
    }
    const known = new Set(atlas.models);
    const sizes = new Map();
    let finite = 0;
    for (const p of atlas.catalog) {
      if (!lineageNames.has(p.lineage) || p.scale !== 'rZ') {
        throw Error('A scoring scale differs from the Figure 6 catalog.');
      }
      sizes.set(p.lineage, (sizes.get(p.lineage) || 0) + 1);
      const records = atlas.byProgram(p.lineage, p.program);
      if (records.length !== 17 || new Set(records.map(r => r.model)).size !== 17) throw Error('A program column has an unexpected number of models.');
      for (const r of records) {
        if (!known.has(r.model) || !r.origin || key(r.p) !== key(p)) throw Error('A program score or model key is missing.');
        if (r.finite) {
          const score = r.origin.score, n = Number(r.origin.n_records);
          if (score === null || score === undefined || String(score).trim() === '' || !Number.isFinite(Number(score)) ||
              !Number.isSafeInteger(n) || n <= 0) {
            throw Error('A finite score or contributing record count is invalid.');
          }
          finite++;
        } else if (!r.origin.missing_reason) throw Error('An unavailable score has no recorded reason.');
      }
    }
    const expected = {TAM:9, Fibroblast:5, Epithelial:4, T:6, B:3, Endothelial:3};
    if (finite !== 486 || Object.entries(expected).some(([g, n]) => sizes.get(g) !== n)) {
      throw Error('Score counts or lineage totals differ from the frozen Figure 6 source.');
    }
    return true;
  }

  // The 256 colour bins from the final Figure 6c PDF, expressed as 8-bit sRGB.
  const figure6Palette = [
    '#366b90', '#386c91', '#3a6e92', '#3b6f93', '#3d7194', '#3f7296', '#417497', '#437598',
    '#447799', '#46789a', '#487a9b', '#4a7b9c', '#4b7d9d', '#4d7e9e', '#4f7fa0', '#5181a1',
    '#5382a2', '#5484a3', '#5685a4', '#5887a5', '#5a88a6', '#5c8aa7', '#5d8ba9', '#5f8daa',
    '#618eab', '#638fac', '#6491ad', '#6692ae', '#6894af', '#6a95b0', '#6c97b1', '#6d98b3',
    '#6f9ab4', '#719bb5', '#739db6', '#759eb7', '#76a0b8', '#78a1b9', '#7aa2ba', '#7ca4bb',
    '#7ea5bd', '#7fa7be', '#81a8bf', '#83aac0', '#85abc1', '#86adc2', '#88aec3', '#8ab0c4',
    '#8cb1c5', '#8eb2c7', '#8fb4c8', '#91b5c9', '#93b7ca', '#95b8cb', '#97bacc', '#98bbcd',
    '#9abdce', '#9cbecf', '#9ec0d1', '#a0c1d2', '#a1c3d3', '#a3c4d4', '#a5c5d5', '#a7c7d6',
    '#a8c8d7', '#aac9d8', '#abcad8', '#accbd9', '#aeccda', '#afcdda', '#b1cddb', '#b2cedc',
    '#b3cfdc', '#b5d0dd', '#b6d1dd', '#b7d2de', '#b9d3df', '#bad3df', '#bbd4e0', '#bdd5e1',
    '#bed6e1', '#c0d7e2', '#c1d8e2', '#c2d9e3', '#c4d9e4', '#c5dae4', '#c6dbe5', '#c8dce6',
    '#c9dde6', '#cadee7', '#ccdfe7', '#cde0e8', '#cfe0e9', '#d0e1e9', '#d1e2ea', '#d3e3eb',
    '#d4e4eb', '#d5e5ec', '#d7e6ec', '#d8e6ed', '#d9e7ee', '#dbe8ee', '#dce9ef', '#deeaf0',
    '#dfebf0', '#e0ecf1', '#e2ecf2', '#e3edf2', '#e4eef3', '#e6eff3', '#e7f0f4', '#e8f1f5',
    '#eaf2f5', '#ebf2f6', '#edf3f7', '#eef4f7', '#eff5f8', '#f1f6f8', '#f2f7f9', '#f3f8fa',
    '#f5f9fa', '#f6f9fb', '#f7fafc', '#f9fbfc', '#fafcfd', '#fcfdfd', '#fdfefe', '#feffff',
    '#fffefe', '#fefdfd', '#fefcfb', '#fdfbfa', '#fdfaf9', '#fcf8f7', '#fcf7f6', '#fbf6f4',
    '#fbf5f3', '#faf4f1', '#faf2f0', '#f9f1ef', '#f9f0ed', '#f8efec', '#f8edea', '#f7ece9',
    '#f7ebe7', '#f6eae6', '#f6e9e5', '#f5e7e3', '#f5e6e2', '#f4e5e0', '#f4e4df', '#f3e3dd',
    '#f3e1dc', '#f2e0db', '#f2dfd9', '#f1ded8', '#f1ddd6', '#f0dbd5', '#f0dad3', '#efd9d2',
    '#efd8d1', '#eed7cf', '#eed5ce', '#edd4cc', '#edd3cb', '#ecd2c9', '#ecd0c8', '#ebcfc7',
    '#ebcec5', '#eacdc4', '#eaccc2', '#e9cac1', '#e9c9bf', '#e8c8be', '#e8c7bd', '#e7c6bb',
    '#e7c4ba', '#e6c3b8', '#e6c2b7', '#e5c1b5', '#e5c0b4', '#e4beb3', '#e4bdb1', '#e3bcb0',
    '#e3bbae', '#e2baad', '#e2b8ab', '#e1b7aa', '#e1b6a9', '#e0b5a7', '#e0b4a6', '#dfb2a4',
    '#deb1a3', '#ddafa2', '#ddaea0', '#dcac9f', '#dbab9d', '#daa99c', '#d9a89a', '#d8a699',
    '#d7a598', '#d6a396', '#d5a295', '#d4a093', '#d49f92', '#d39d90', '#d29c8f', '#d19a8e',
    '#d0998c', '#cf978b', '#ce9689', '#cd9488', '#cc9386', '#cc9185', '#cb9084', '#ca8e82',
    '#c98d81', '#c88b7f', '#c78a7e', '#c6887c', '#c5877b', '#c4857a', '#c48478', '#c38277',
    '#c28175', '#c17f74', '#c07e72', '#bf7c71', '#be7b70', '#bd796e', '#bc786d', '#bb766b',
    '#bb756a', '#ba7368', '#b97267', '#b87066', '#b76f64', '#b66d63', '#b56c61', '#b46a60',
    '#b3695e', '#b3675d', '#b2665c', '#b1645a', '#b06359', '#af6157', '#ae6056', '#ad5e54',
    '#ac5d53', '#ab5b52', '#aa5a50', '#aa584f', '#a9574d', '#a8554c', '#a7544a', '#a65249',
  ];
  function cellColor(r) {
    const bin = Math.floor((Number(r.origin.score) + 4) / 8 * 256);
    return figure6Palette[Math.max(0, Math.min(255, bin))];
  }
  function node(tag, text, cls) {
    const el = document.createElement(tag);
    if (text !== undefined && text !== null) el.textContent = text;
    if (cls) el.className = cls;
    return el;
  }
  function button(text, cls) {
    const el = node('button',text,cls);
    el.type = 'button';
    return el;
  }
  function legend(name, labels) {
    const box = node('div',null,'pm-legend');
    const bar = node('i',null,'pm-gradient');
    const stops = figure6Palette.map((color, i) => color + ' ' + (i / 256 * 100) + '% ' + ((i + 1) / 256 * 100) + '%');
    bar.style.backgroundImage = 'linear-gradient(90deg,' + stops.join(',') + ')';
    bar.setAttribute('aria-hidden','true');
    const breaks = node('div',null,'pm-ticks');
    breaks.append(...labels.map(t=>node('span',t)));
    box.append(node('span',name),bar,breaks);
    return box;
  }
  const support = r => r.origin.n_records == null || r.origin.n_records === '' ? '—' : String(r.origin.n_records);

  function goToScore(r, shell) {
    const get = id => shell.querySelector('#'+id);
    const mode = get('by-program'), group = get('lineage-select'), prog = get('program-select');
    if (!mode || !group || !prog) return false;
    if (mode.getAttribute('aria-pressed') !== 'true') mode.click();
    for (const [select, value] of [[group,r.p.lineage], [prog,r.p.program]]) {
      if (!Array.from(select.options).some(o=>o.value===value)) return false;
      if (select.value !== value) {
        select.value = value;
        select.dispatchEvent(new Event('change',{bubbles:true}));
      }
    }
    const pick=Array.from(shell.querySelectorAll('#result-rows button')).find(b=>b.dataset.model===r.model);
    if (!pick) return false;
    pick.click();
    return pick;
  }

  let instance;
  function attach(shell, open) {
    open.hidden=false;
    const dialog = node('dialog',null,'pm-dialog');
    dialog.id='crc-program-matrix';
    dialog.setAttribute('aria-labelledby','pm-title');
    const head=node('header',null,'pm-head');
    const title=node('h2',t('Models and human-reference programs')); title.id='pm-title';
    const returnLabels = {methods:'Back to Data & Methods', about:'Back to About'};
    const returnLabel = () => returnLabels[window.CRCResourcePages?.active()] ?? 'Back to Model Explorer';
    const close=button(t(returnLabel()),'pm-action pm-close');
    const actions=node('div',null,'pm-head-actions');
    const languages=node('div',null,'atlas-lang');
    languages.setAttribute('role','group');
    languages.setAttribute('data-i18n-aria-label','Language');
    const en=button('EN'), zh=button('中文'), divider=node('span','|');
    en.dataset.language='en';
    zh.dataset.language='zh';
    divider.setAttribute('aria-hidden','true');
    languages.append(en,divider,zh);
    actions.append(languages,close);
    head.append(title,actions);
    const body=node('div',null,'pm-body');
    dialog.append(head,body);
    document.body.append(dialog);
    root.AtlasI18n?.applyStatic(dialog);
    let atlas=null, columns=[], currentProgram=null, selectedModel=null, lineage='*', error=null;
    let table, matrixBox, rankBox, ranksTitle, readout, programSelect, groupSelect, orderSelect;
    let mode='score';
    let sources=new Map();
    let selectionBtn=null, panel=null, scopeCaption=null;

    function shut() {
      if (typeof dialog.close==='function') dialog.close();
      else dialog.removeAttribute('open');
    }
    close.onclick=shut;
    function configure(next) {
      atlas=next;
      try {
        error=validate(next)?null:{message:'The frozen Figure 6 dataset is required for the program matrix.'};
      } catch (e) {
        error={message:'Could not load the Figure 6 dataset. {reason}', reason:e.message};
      }
      if (!error) {
        columns=[...lineageNames.keys()].flatMap(g=>next.catalog.filter(p=>p.lineage===g));
        currentProgram=columns.find(p=>key(p)===key(currentProgram||{}))||columns[0];
        sources=new Map();
        for (const p of columns) {
          const records=next.byProgram(p.lineage,p.program);
          sources.set(key(p),new Map(records.map(r=>[r.model,r])));
        }
      }
      if (dialog.open) render();
    }

    function visible() {return lineage==='*'?columns:columns.filter(p=>p.lineage===lineage);}
    function selectProgram(p,model) {
      currentProgram=p;
      if(model) selectedModel=model;
      programSelect.value=key(p);
      refreshSelection(); drawRanks();
    }
    function chooseGroup(g) {
      lineage=g; const subset=visible();
      if (!subset.some(p=>key(p)===key(currentProgram))) currentProgram=subset[0];
      programSelect.replaceChildren(...subset.map(p=>new Option(programName(p),key(p))));
      programSelect.value=key(currentProgram);
      drawHeatmap();drawRanks();
    }
    function refreshSelection() {
      if (!table) return;
      const current=key(currentProgram);
      for (const b of table.querySelectorAll('button[data-program]')) {
        const active = b.dataset.program===current && (b.dataset.model === undefined || b.dataset.model===selectedModel);
        b.setAttribute('aria-pressed',String(active));
        if (b.dataset.model!==undefined) b.tabIndex = active ? 0 : -1;
      }
    }

    function drawHeatmap() {
      const cols=visible();
      if (scopeCaption) scopeCaption.textContent=t('{models} models · {programs} programs',{models:atlas.models.length,programs:cols.length});
      table=node('table',null,'pm-table');
      table.setAttribute('aria-label',t('Model and program heatmap'));
      const thead=node('thead'), groups=node('tr'), names=node('tr');
      const top=node('th',t('Model'),'pm-frozen');top.rowSpan=2;top.scope='col';groups.append(top);
      
      for(const [id,label] of lineageNames){
        const sub=cols.filter(p=>p.lineage===id); if (!sub.length) continue;
        const cap=node('th',t(label),'pm-group');cap.scope='colgroup';cap.colSpan=sub.length;groups.append(cap);
        for (const p of sub) {
          const h=node('th');h.scope='col';
          const btn=button(p.program,'pm-program');btn.dataset.program=key(p);
          btn.title=t('View models for {program}',{program:programName(p)});
          btn.onclick=()=>selectProgram(p,selectedModel);
          h.append(btn);names.append(h);
        }
      }
      thead.append(groups,names);table.append(thead);
      const tbody=node('tbody');
      for (const m of atlas.models) {
        const tr=node('tr'), label=node('th',m,'pm-frozen');label.scope='row';tr.append(label);
        tr.dataset.model=m;
        cols.forEach((p,j)=>{
          const r=sources.get(key(p)).get(m);
          const value=r.finite ? String(r.origin.score) + ' rZ' : t('Unavailable');
          const b=button(!r.finite?'—':Number(r.origin.score)===0?'0':'','pm-cell');
          b.dataset.program=key(p);b.dataset.model=m;b.dataset.col=String(j);
          b.setAttribute('aria-label',t('{model} · {program} · {score} · Valid records {valid}',
            {model:m, program:programName(p), score:value, valid:support(r)}));
          b.title=b.getAttribute('aria-label') + (r.finite?'':' · '+t(r.reason));
          if (r.finite) b.style.backgroundColor=cellColor(r);
          else b.classList.add('pm-missing');
          b.onclick=()=>selectProgram(p,m);
          const td=node('td');td.append(b);tr.append(td);
        });
        tbody.append(tr);
      }
      table.append(tbody);
      table.onkeydown=e=>{
        const b=e.target.closest('.pm-cell');
        if(!b)return;
        const d={ArrowDown:[1,0],ArrowUp:[-1,0],ArrowLeft:[0,-1],ArrowRight:[0,1]}[e.key];
        if (!d) return;
        e.preventDefault();
        const i=Math.max(0,Math.min(tbody.rows.length-1,b.closest('tr').sectionRowIndex+d[0]));
        const j=Math.max(0,Math.min(cols.length-1,+b.dataset.col+d[1]));
        const dest=tbody.rows[i].cells[j+1].firstElementChild;
        selectProgram(cols[j],dest.dataset.model);dest.focus();
      };
      matrixBox.replaceChildren(table);refreshSelection();
    }

    function orderHeatmap(ranks) {
      const tbody=table.tBodies[0];
      const rows=new Map(Array.from(tbody.rows,tr=>[tr.dataset.model,tr]));
      const focused=document.activeElement;
      ranks.forEach(({r},i) => {
        const row=rows.get(r.model);
        if (row!==tbody.rows[i]) tbody.insertBefore(row,tbody.rows[i]);
      });
      if (tbody.contains(focused) && document.activeElement!==focused) focused.focus({preventScroll:true});
    }

    function drawRanks() {
      const isDistance=mode==='distance';
      orderSelect.value=mode;
      const ranks=rankRecords([...sources.get(key(currentProgram)).values()],mode);
      orderHeatmap(ranks);
      ranksTitle.textContent=t('{program} · Model order',{program:programName(currentProgram)});
      const panelTable=node('table',null,'pm-rank-table'), thead=node('thead'), header=node('tr');
      const finiteCount=ranks.filter(x=>x.rank!==null).length;
      const rule=isDistance ? 'Ordered by increasing |rZ| for this program only. Ties share a rank. The value describes how far each model median lies from the human reference median for this program.' :
        'Ordered by decreasing exact scores for this program. Equal scores share a rank.';
      const cap=node('caption',t('Models with scores {valid} / {total}. {rule}',
        {valid:finiteCount,total:atlas.models.length,rule:t(rule)}));
      const headings=[t('Rank'),t('Model'),'rZ'];
      if (isDistance) headings.push('|rZ|');
      headings.push(t('Valid records'));
      for(const s of headings) {
        const th=node('th',s);th.scope='col';header.append(th);
      }
      thead.append(header);
      const tbody=node('tbody');
      for (const {r,rank,distance} of ranks) {
        const tr=node('tr'); const active=r.model===selectedModel;
        tr.classList.toggle('pm-active',active);
        const model=button(r.model,'pm-model');model.dataset.model=r.model;model.setAttribute('aria-pressed',String(active));
        model.onclick=()=>{
          if (selectedModel===r.model) return;
          selectedModel=r.model;refreshSelection();drawRanks();
          Array.from(rankBox.querySelectorAll('.pm-model')).find(b=>b.textContent===r.model)?.focus({preventScroll:true});
        };
        const th=node('th');th.scope='row';th.append(model);
        const td=node('td',r.finite?numberText(r.origin.score):t('Unavailable'));
        td.title=r.finite?String(r.origin.score):t(r.reason);
        tr.append(node('td',rank===null?'—':String(rank)),th,td);
        if (isDistance) tr.append(node('td',distance===null?'—':numberText(distance)));
        tr.append(node('td',support(r)));tbody.append(tr);
      }
      panelTable.append(cap,thead,tbody);rankBox.replaceChildren(panelTable);
      const record=sources.get(key(currentProgram)).get(selectedModel);
      root.CRCGEPLink?.attachMatrixAction?.(record);
      const choice=ranks.find(entry=>entry.r.model===selectedModel);
      const chosenRank=choice?.rank;
      if (!record) return;
      panel.textContent=selectedModel+' · '+programName(currentProgram);
      let score=t('Score unavailable · {reason}',{reason:t(record.reason)});
      if (record.finite) {
        const scoreParts=[t('Exact score {score} {scale}',{score:String(record.origin.score),scale:'rZ'})];
        if (isDistance) scoreParts.push('|rZ| '+String(choice.distance));
        scoreParts.push(t('Rank {rank} / {total}',{rank:chosenRank,total:finiteCount}));
        score=scoreParts.join(' · ');
      }
      readout.textContent=t('{score} · Valid records {valid} / Source records {source}',
        {score,valid:support(record),source:record.cov.n_source});
      selectionBtn.onclick=()=>{
        const pick=goToScore(record,shell);
        if (pick) {
          shut();
          if (window.CRCResourcePages?.active() !== 'explorer') window.CRCResourcePages?.show('explorer',false);
          pick.focus({preventScroll:true});
          pick.scrollIntoView({block:'nearest'});
        }
        else readout.textContent=t('{score}. Return to the Model Explorer to select this model, lineage, and program.',{score});
      };
    }

    function render() {
      if (error) {
        body.replaceChildren(node('p',t(error.message,{reason:error.reason ? t(error.reason) : ''}),'pm-note'));
        return;
      }
      const query=node('div',null,'pm-controls');
      function field(title, el) {const label=node('label');label.append(node('span',t(title)),el);return label;}
      groupSelect=node('select');groupSelect.dataset.pmControl='lineage';
      groupSelect.replaceChildren(new Option(t('All six lineages'),'*'),...[...lineageNames].map(([id,name])=>new Option(t(name),id)));
      groupSelect.value=lineage;groupSelect.onchange=()=>chooseGroup(groupSelect.value);
      programSelect=node('select');programSelect.dataset.pmControl='program';programSelect.onchange=()=>selectProgram(columns.find(p=>key(p)===programSelect.value),selectedModel);
      orderSelect=node('select');orderSelect.dataset.pmControl='order';
      orderSelect.append(new Option(t('Descending program score'),'score'),
        new Option(t('Closest to human median'),'distance'));
      orderSelect.onchange=()=>{mode=orderSelect.value;drawRanks();};
      query.append(field('Lineage shown',groupSelect),field('Ranking program',programSelect),field('Model sort order',orderSelect));
      const left=node('section',null,'pm-card'), top=node('div',null,'pm-section-head');
      scopeCaption=node('span');top.append(node('h3',t('Human-reference program score heatmap')),scopeCaption);
      matrixBox=node('div',null,'pm-scroll');
      const legends=node('div',null,'pm-legends');
      legends.append(legend(t('Human-reference rZ'),['−4','0','+4']),node('span',t('— Score unavailable'),'pm-na-key'));
      const note=node('p',t('Each cell shows the model median for records with the source label Tumor. All six lineages use fixed human-reference rZ. Zero corresponds to the human reference median. Colors saturate at −4 and +4 without changing the scores. The heatmap and ranking table share the selected model order, with unavailable scores last.'),'pm-note');
      left.append(top,matrixBox,legends,note);
      const rankCard=node('section',null,'pm-card');ranksTitle=node('h3');rankBox=node('div',null,'pm-rank-scroll');
      rankCard.append(ranksTitle,rankBox);
      const inspector=node('div',null,'pm-inspect');
      panel=node('h4');readout=node('p');selectionBtn=button(t('Open model score details'),'pm-action pm-open-score');
      inspector.append(panel,readout,selectionBtn);
      body.replaceChildren(query,left,inspector,rankCard);
      if (!selectedModel || !atlas.models.includes(selectedModel)) selectedModel=atlas.models[0];
      chooseGroup(lineage);
    }

    root.addEventListener('atlas:languagechange', () => {
      title.textContent=t('Models and human-reference programs');
      close.textContent=t(returnLabel());
      if (!dialog.open) return;
      const focused=document.activeElement;
      const previousScroll=[dialog,matrixBox,rankBox].map(el=>[el?.scrollLeft || 0,el?.scrollTop || 0]);
      render();
      [dialog,matrixBox,rankBox].forEach((el,i)=>el?.scrollTo(...previousScroll[i]));
      if (!focused || focused.isConnected) return;
      const ref=focused.dataset;
      let target;
      if (ref.pmControl) target=body.querySelector('[data-pm-control="'+ref.pmControl+'"]');
      else if (ref.program) {
        target=[...body.querySelectorAll('[data-program]')].find(el=>
          el.dataset.program===ref.program && el.dataset.model===ref.model);
      } else if (ref.model) {
        target=[...rankBox.querySelectorAll('.pm-model')].find(el=>el.dataset.model===ref.model);
      } else if (focused.classList.contains('pm-open-score')) target=selectionBtn;
      else if (focused.classList.contains('gep-selected-program')) {
        target=[...body.querySelectorAll('.gep-selected-program')].find(link=>link.dataset.species===ref.species);
      }
      target?.focus({preventScroll:true});
    });

    function showMatrix() {
      close.textContent=t(returnLabel());
      if (atlas && !error) {
        const active=shell.querySelector('#result-rows tr[data-active="true"]');
        const selected=active?.querySelector('button')?.dataset;
        if (selected && atlas.models.includes(selected.model)) {
          selectedModel=selected.model;
          const nativeProgram=columns.find(p=>p.lineage===selected.lineage && p.program===selected.program);
          if(nativeProgram){currentProgram=nativeProgram;if(lineage!=='*')lineage=nativeProgram.lineage;}
        }
      }
      render();
      if(typeof dialog.showModal==='function') dialog.showModal();
      else dialog.setAttribute('open','');
    }
    open.onclick=showMatrix;
    const shortcut=shell.querySelector('#about-program-matrix');
    if (shortcut) {
      shortcut.onclick=showMatrix;
      shortcut.disabled=false;
    }
    return {configure,shell};
  }

  function mount(atlas) {
    const shell=document.getElementById('atlas-shell'),open=document.getElementById('crc-program-matrix-open');
    if(!shell||!open)return;
    if(!instance || instance.shell!==shell) instance=attach(shell,open);
    instance.configure(atlas);
  }
  const api={mount,rankRecords,validate};
  if(typeof module==='object' && module.exports) module.exports=api;
  else root.CRCProgramMatrix=api;
})(typeof window === 'undefined' ? globalThis : window);
