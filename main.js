
function sig(arr){ return arr.slice().sort((a,b)=>a-b).join(','); }

function toSup(k){
  const map={'0':'⁰','1':'¹','2':'²','3':'³','4':'⁴','5':'⁵','6':'⁶','7':'⁷','8':'⁸','9':'⁹'};
  return String(k).split('').map(c=>map[c]||c).join('');
}

function buildZn(n){
  const elements=[...Array(n).keys()].map(i=>({id:i,label:String(i)}));
  const mul=(a,b)=>(a+b)%n;
  const inv=(a)=>(n-a)%n;
  const gens=[{key:'a',label:'+1',color:'amber',el:1%n}];
  return {name:`Z/${n}Z`, elements, identity:0, mul, inv, gens, size:n, kind:'cyclic', n};
}

function buildZnZm(n,m){
  const elements=[];
  const idOf=(i,j)=>((i%n+n)%n)*m + ((j%m+m)%m);
  for(let i=0;i<n;i++) for(let j=0;j<m;j++) elements.push({id:idOf(i,j),label:`(${i},${j})`, i,j});
  elements.sort((a,b)=>a.id-b.id);
  const mul=(a,b)=>{const ea=elements[a], eb=elements[b]; return idOf(ea.i+eb.i, ea.j+eb.j);};
  const inv=(a)=>{const ea=elements[a]; return idOf(n-ea.i, m-ea.j);};
  const gens=[{key:'a',label:'(1,0)',color:'amber', el: idOf(1,0)},{key:'b',label:'(0,1)',color:'blue', el: idOf(0,1)}];
  return {name:`Z/${n}Z × Z/${m}Z`, elements, identity: idOf(0,0), mul, inv, gens, size:n*m, kind:'grid', n, m};
}

function buildDihedral(n, asS3){
  const idOf=(k,f)=> f*n + ((k%n+n)%n);
  const elements=[];
  for(let f=0; f<2; f++) for(let k=0;k<n;k++){
    let label = f===0 ? (k===0?'e': ('r'+(k===1?'':toSup(k)))) : (k===0?'s': ('r'+(k===1?'':toSup(k))+'s'));
    elements.push({id:idOf(k,f), k, f, label});
  }
  elements.sort((a,b)=>a.id-b.id);
  const mul=(a,b)=>{
    const ea=elements[a], eb=elements[b];
    return ea.f===0 ? idOf(ea.k+eb.k, eb.f) : idOf(ea.k-eb.k, (1+eb.f)%2);
  };
  const inv=(a)=>{ const ea=elements[a]; return ea.f===0 ? idOf(-ea.k,0) : a; };
  if(asS3){
    const Rmap=[1,2,0], Smap=[1,0,2];
    function powPerm(map,k){ let cur=[0,1,2]; for(let t=0;t<k;t++) cur=cur.map(x=>map[x]); return cur;}
    for(const e of elements){
      const rK = powPerm(Rmap, e.k);
      const sF = e.f===1 ? Smap : [0,1,2];
      e.label = [0,1,2].map(x=> rK[sF[x]]).join('');
    }
  }
  const gens=[{key:'r',label:'r',color:'amber', el: idOf(1,0)},{key:'s',label:'s',color:'blue', el: idOf(0,1)}];
  return {name: asS3?`S₃  (≅ D₃)`:`D${toSup(n)}`, elements, identity: idOf(0,0), mul, inv, gens, size:2*n, kind:'dihedral', n};
}

function order(g, G){ let cur=g, k=1; while(cur!==G.identity){ cur=G.mul(cur,g); k++; if(k>500) break; } return k; }

function closure(genIds, G){
  let set = new Set([G.identity, ...genIds]);
  let changed=true;
  while(changed){
    changed=false;
    const arr=[...set];
    for(const a of arr) for(const b of arr){
      const c=G.mul(a,b);
      if(!set.has(c)){ set.add(c); changed=true; }
    }
  }
  return [...set].sort((a,b)=>a-b);
}

function allSubgroups(G){
  const ids=G.elements.map(e=>e.id);
  const seen=new Map();
  function add(arr){ const s=sig(arr); if(!seen.has(s)) seen.set(s,arr); }
  for(const a of ids) add(closure([a],G));
  for(const a of ids) for(const b of ids) if(a!==b) add(closure([a,b],G));
  const subs=[...seen.values()];
  subs.sort((x,y)=> x.length-y.length || sig(x).localeCompare(sig(y)));
  return subs;
}

function leftCosets(H,G){
  const seen=new Map(); const cosets=[];
  for(const g of G.elements.map(e=>e.id)){
    const coset=H.map(h=>G.mul(g,h));
    const s=sig(coset);
    if(!seen.has(s)){ seen.set(s,true); cosets.push({rep:g, elements:coset}); }
  }
  return cosets;
}
function rightCosets(H,G){
  const seen=new Map(); const cosets=[];
  for(const g of G.elements.map(e=>e.id)){
    const coset=H.map(h=>G.mul(h,g));
    const s=sig(coset);
    if(!seen.has(s)){ seen.set(s,true); cosets.push({rep:g, elements:coset}); }
  }
  return cosets;
}
function isNormal(H,G){
  const L=new Set(leftCosets(H,G).map(c=>sig(c.elements)));
  const R=new Set(rightCosets(H,G).map(c=>sig(c.elements)));
  if(L.size!==R.size) return false;
  for(const s of L) if(!R.has(s)) return false;
  return true;
}

function canUseHomPanel(G){
  return G.kind==='cyclic' || G.kind==='grid';
}

function mod(a,m){ return ((a%m)+m)%m; }

function gcd(a,b){
  a=Math.abs(a); b=Math.abs(b);
  while(b!==0){ const t=a%b; a=b; b=t; }
  return a||1;
}

function lcm(a,b){ return Math.abs(a*b)/gcd(a,b); }

function divisors(n){
  const out=[];
  for(let d=1; d<=n; d++) if(n%d===0) out.push(d);
  return out;
}

function validGridCoeffValues(G,t,axis){
  const vals=[];
  for(let k=0; k<t; k++){
    const ok = axis==='u' ? ((k*G.n)%t===0) : ((k*G.m)%t===0);
    if(ok) vals.push(k);
  }
  return vals;
}

function homCodomainOrder(hom){
  if(!hom) return 1;
  return hom.type==='cyclicToCyclic' ? hom.m : hom.t;
}

function defaultHomState(G){
  if(!canUseHomPanel(G)) return null;
  if(G.kind==='cyclic'){
    const ds = divisors(G.n);
    const proper = ds.filter(d=>d!==G.n);
    const m = (proper.length ? proper[proper.length-1] : G.n);
    return {active:false, type:'cyclicToCyclic', m, k:1 % m, showCollapse:false};
  }
  const L = lcm(G.n, G.m);
  const ts = divisors(L);
  const proper = ts.filter(d=>d!==L);
  const t = (proper.length ? proper[proper.length-1] : L);
  const kuVals = validGridCoeffValues(G, t, 'u');
  const kvVals = validGridCoeffValues(G, t, 'v');
  const ku = kuVals.find(v=>v!==0) ?? 0;
  const kv = kvVals.find(v=>v!==0) ?? 0;
  return {active:false, type:'gridToCyclic', t, ku, kv, showCollapse:false};
}

function ensureHomState(G){
  if(!canUseHomPanel(G)) return;
  if(!state.hom){ state.hom = defaultHomState(G); }
  if(G.kind==='cyclic'){
    const ds = divisors(G.n);
    if(!ds.includes(state.hom.m)) state.hom.m = ds[ds.length-1];
    state.hom.k = mod(state.hom.k, state.hom.m);
    state.hom.type = 'cyclicToCyclic';
    return;
  }
  const L = lcm(G.n, G.m);
  const ts = divisors(L);
  if(!ts.includes(state.hom.t)) state.hom.t = ts[ts.length-1];
  const kuVals = validGridCoeffValues(G, state.hom.t, 'u');
  const kvVals = validGridCoeffValues(G, state.hom.t, 'v');
  if(!kuVals.includes(state.hom.ku)) state.hom.ku = kuVals[0] ?? 0;
  if(!kvVals.includes(state.hom.kv)) state.hom.kv = kvVals[0] ?? 0;
  state.hom.type = 'gridToCyclic';
}

function homApply(x, G, hom){
  if(!hom || !canUseHomPanel(G)) return null;
  if(G.kind==='cyclic') return mod(hom.k * x, hom.m);
  if(G.kind==='grid'){
    const e = G.elements[x];
    return mod(hom.ku * e.i + hom.kv * e.j, hom.t);
  }
  return null;
}

function homKernel(G, hom){
  if(!hom || !canUseHomPanel(G)) return [];
  return G.elements.map(e=>e.id).filter(id=>homApply(id, G, hom)===0);
}

function homImage(G, hom){
  if(!hom || !canUseHomPanel(G)) return [];
  const s = new Set();
  G.elements.forEach(e=>s.add(homApply(e.id, G, hom)));
  return [...s].sort((a,b)=>a-b);
}

function homIsValid(G, hom){
  if(!hom || !canUseHomPanel(G)) return false;
  const q = homCodomainOrder(hom);
  for(const a of G.elements.map(e=>e.id)){
    for(const b of G.elements.map(e=>e.id)){
      const lhs = homApply(G.mul(a,b), G, hom);
      const rhs = mod(homApply(a, G, hom) + homApply(b, G, hom), q);
      if(lhs!==rhs) return false;
    }
  }
  return true;
}

function formatIdSet(ids, G, maxShown=12){
  const labels = ids.map(id=>escapeXml(G.elements.find(e=>e.id===id).label));
  if(labels.length<=maxShown) return labels.join(', ');
  return labels.slice(0,maxShown).join(', ') + ', ...';
}

const PRESETS = [
  {key:'z2', name:'Z/2Z — orden 2', build:()=>buildZn(2)},
  {key:'z3', name:'Z/3Z — orden 3', build:()=>buildZn(3)},
  {key:'z4', name:'Z/4Z — orden 4', build:()=>buildZn(4)},
  {key:'z5', name:'Z/5Z — orden 5', build:()=>buildZn(5)},
  {key:'z6', name:'Z/6Z — orden 6', build:()=>buildZn(6)},
  {key:'z8', name:'Z/8Z — orden 8', build:()=>buildZn(8)},
  {key:'v4', name:'Z/2Z × Z/2Z (Klein V₄) — orden 4', build:()=>buildZnZm(2,2)},
  {key:'z2z3', name:'Z/2Z × Z/3Z — orden 6', build:()=>buildZnZm(2,3)},
  {key:'z2z4', name:'Z/2Z × Z/4Z — orden 8', build:()=>buildZnZm(2,4)},
  {key:'z3z3', name:'Z/3Z × Z/3Z — orden 9', build:()=>buildZnZm(3,3)},
  {key:'s3', name:'S₃ (≅ D₃) — orden 6', build:()=>buildDihedral(3,true)},
  {key:'d4', name:'D₄ — orden 8', build:()=>buildDihedral(4,false)},
  {key:'d5', name:'D₅ — orden 10', build:()=>buildDihedral(5,false)},
  {key:'d6', name:'D₆ — orden 12', build:()=>buildDihedral(6,false)},
];

const COLOR = {amber:'#e3a458', blue:'#5b9fe0', green:'#5fcf9a', rose:'#e2707d', violet:'#b090f0'};
const COSET_PALETTE = ['#b090f0','#5fcf9a','#e3a458','#5b9fe0','#e2707d','#7fd9c4','#f2e07f','#f2a1c2','#8aa6ff','#c4e17f'];


let state = {
  presetKey:'z6',
  G: null,
  current: 0,
  word: [], 
  subgroup: null, 
  viewMode: 'subgroup', 
  challenge: null, 
  multSide: 'right',
  hom: null,
  subgroupLock: false,
  lastMoveBlockedMsg: '',
};

function loadGroup(key){
  const preset = PRESETS.find(p=>p.key===key);
  state.presetKey = key;
  state.G = preset.build();
  state.current = state.G.identity;
  state.word = [];
  state.subgroup = null;
  state.viewMode = 'subgroup';
  state.challenge = null;
  state.hom = defaultHomState(state.G);
  state.subgroupLock = false;
  state.lastMoveBlockedMsg = '';
  buildGraphSVG();
  renderAll();
}

function computeLayout(G){
  const W=640, H=480, cx=W/2, cy=H/2;
  const pos={};
  if(G.kind==='cyclic'){
    const n=G.size, R=Math.min(W,H)*0.36;
    G.elements.forEach((e,i)=>{
      const ang=-Math.PI/2 + i*2*Math.PI/n;
      pos[e.id]={x:cx+R*Math.cos(ang), y:cy+R*Math.sin(ang)};
    });
  } else if(G.kind==='grid'){
    const n=G.n, m=G.m;
    const spX = Math.min(120, (W-140)/Math.max(1,m-1||1));
    const spY = Math.min(110, (H-140)/Math.max(1,n-1||1));
    const totW = spX*(m-1), totH = spY*(n-1);
    G.elements.forEach(e=>{
      pos[e.id]={x: cx - totW/2 + e.j*spX, y: cy - totH/2 + e.i*spY};
    });
  } else if(G.kind==='dihedral'){
    const n=G.n;
    const R1=Math.min(W,H)*0.20, R2=Math.min(W,H)*0.38;
    G.elements.forEach(e=>{
      const offset = e.f===1 ? (Math.PI/n) : 0;
      const ang=-Math.PI/2 + e.k*2*Math.PI/n + offset;
      const R = e.f===0? R1 : R2;
      pos[e.id]={x:cx+R*Math.cos(ang), y:cy+R*Math.sin(ang)};
    });
  }
  return pos;
}

let layoutCache = {};

function buildGraphSVG(){
  const G = state.G;
  const pos = computeLayout(G);
  layoutCache = pos;
  const svg = document.getElementById('graphSvg');
  const R = 20;

  let defs = `<defs>`;
  G.gens.forEach(g=>{
    defs += `<marker id="arrow-${g.key}" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse">
      <path d="M0,0 L10,5 L0,10 z" fill="${COLOR[g.color]}"></path>
    </marker>`;
  });
  defs += `</defs>`;

  let edges = '';
  G.gens.forEach((g,gi)=>{
    G.elements.forEach(e=>{
      const target = state.multSide==='right' ? G.mul(e.id, g.el) : G.mul(g.el, e.id);
      if(target===e.id) return;
      const p1=pos[e.id], p2=pos[target];
      const mx=(p1.x+p2.x)/2, my=(p1.y+p2.y)/2;
      const dx=p2.x-p1.x, dy=p2.y-p1.y;
      const dist=Math.sqrt(dx*dx+dy*dy)||1;
      const nx=-dy/dist, ny=dx/dist;
      const curve = (gi===0?1:-1) * Math.min(28, dist*0.22);
      const cxp=mx+nx*curve, cyp=my+ny*curve;
      const a1=Math.atan2(cyp-p1.y, cxp-p1.x);
      const a2=Math.atan2(cyp-p2.y, cxp-p2.x);
      const sx=p1.x+Math.cos(a1)*R, sy=p1.y+Math.sin(a1)*R;
      const ex=p2.x+Math.cos(a2)*R, ey=p2.y+Math.sin(a2)*R;
      edges += `<path class="edge-path" d="M${sx},${sy} Q${cxp},${cyp} ${ex},${ey}" stroke="${COLOR[g.color]}" marker-end="url(#arrow-${g.key})"></path>`;
    });
  });

  let nodes = '';
  G.elements.forEach(e=>{
    const p=pos[e.id];
    nodes += `<g class="node" id="node-${e.id}" transform="translate(${p.x},${p.y})">
      <circle class="node-circle" r="${R}"></circle>
      <text class="node-label">${escapeXml(e.label)}</text>
    </g>`;
  });

  const idPos = pos[G.identity];
  const marker = `<g id="posMarker" transform="translate(${idPos.x},${idPos.y})">
      <circle r="${R+3}"></circle>
      <text>${escapeXml(G.elements.find(e=>e.id===G.identity).label)}</text>
    </g>`;
  const targetMarker = `<g id="targetMarker" transform="translate(${idPos.x},${idPos.y})">
      <circle r="${R+7}"></circle>
    </g>`;

  svg.innerHTML = defs + edges + nodes + marker + targetMarker;
}

function escapeXml(s){ return String(s).replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;'); }

function renderAll(){
  renderGroupSelect();
  renderPosCard();
  renderMoveGrid();
  renderWord();
  renderChallenge();
  renderSubgroupList();
  renderCosetPanel();
  renderHomPanel();
  renderTheorems();
  renderLegend();
  updateGraphVisualState();
}

function renderHomPanel(){
  const panel=document.getElementById('homoPanel');
  const G=state.G;
  if(!canUseHomPanel(G)){
    panel.innerHTML = `<div class="placeholder">Disponible para Z/nZ y Z/nZ × Z/mZ en esta versión.</div>`;
    return;
  }

  ensureHomState(G);
  const hom = state.hom;
  const ker = hom.active ? homKernel(G, hom) : [];
  const img = hom.active ? homImage(G, hom) : [];
  const valid = hom.active ? homIsValid(G, hom) : true;

  panel.innerHTML='';
  const card=document.createElement('div');
  card.className='homo-card';
  if(G.kind==='cyclic'){
    const ds = divisors(G.n);
    card.innerHTML = `<div>Define φ: Z/${G.n}Z → Z/${hom.m}Z</div>`;

    const rowM=document.createElement('div');
    rowM.className='homo-row';
    rowM.innerHTML = `<label>Codominio</label>`;
    const selM=document.createElement('select');
    ds.forEach(d=>{
      const o=document.createElement('option');
      o.value=String(d);
      o.textContent = `Z/${d}Z`;
      selM.appendChild(o);
    });
    selM.value=String(hom.m);
    selM.onchange=()=>{
      hom.m = Number(selM.value);
      hom.k = mod(hom.k, hom.m);
      renderHomPanel();
      renderTheorems();
      renderLegend();
      updateGraphVisualState();
    };
    rowM.appendChild(selM);
    card.appendChild(rowM);

    const rowK=document.createElement('div');
    rowK.className='homo-row';
    rowK.innerHTML = `<label>Parámetro k</label>`;
    const selK=document.createElement('select');
    for(let k=0; k<hom.m; k++){
      const o=document.createElement('option');
      o.value=String(k);
      o.textContent = String(k);
      selK.appendChild(o);
    }
    selK.value=String(hom.k);
    selK.onchange=()=>{
      hom.k = Number(selK.value);
      renderHomPanel();
      renderTheorems();
      renderLegend();
      updateGraphVisualState();
    };
    rowK.appendChild(selK);
    card.appendChild(rowK);
  } else {
    const ts = divisors(lcm(G.n, G.m));
    card.innerHTML = `<div>Define φ: Z/${G.n}Z × Z/${G.m}Z → Z/${hom.t}Z</div>`;

    const rowT=document.createElement('div');
    rowT.className='homo-row';
    rowT.innerHTML = `<label>Codominio</label>`;
    const selT=document.createElement('select');
    ts.forEach(t=>{
      const o=document.createElement('option');
      o.value=String(t);
      o.textContent = `Z/${t}Z`;
      selT.appendChild(o);
    });
    selT.value=String(hom.t);
    selT.onchange=()=>{
      hom.t = Number(selT.value);
      ensureHomState(G);
      renderHomPanel();
      renderTheorems();
      renderLegend();
      updateGraphVisualState();
    };
    rowT.appendChild(selT);
    card.appendChild(rowT);

    const kuVals = validGridCoeffValues(G, hom.t, 'u');
    const kvVals = validGridCoeffValues(G, hom.t, 'v');

    const rowU=document.createElement('div');
    rowU.className='homo-row';
    rowU.innerHTML = `<label>Coef. i</label>`;
    const selU=document.createElement('select');
    kuVals.forEach(k=>{
      const o=document.createElement('option');
      o.value=String(k);
      o.textContent = String(k);
      selU.appendChild(o);
    });
    selU.value=String(hom.ku);
    selU.onchange=()=>{
      hom.ku = Number(selU.value);
      renderHomPanel();
      renderTheorems();
      renderLegend();
      updateGraphVisualState();
    };
    rowU.appendChild(selU);
    card.appendChild(rowU);

    const rowV=document.createElement('div');
    rowV.className='homo-row';
    rowV.innerHTML = `<label>Coef. j</label>`;
    const selV=document.createElement('select');
    kvVals.forEach(k=>{
      const o=document.createElement('option');
      o.value=String(k);
      o.textContent = String(k);
      selV.appendChild(o);
    });
    selV.value=String(hom.kv);
    selV.onchange=()=>{
      hom.kv = Number(selV.value);
      renderHomPanel();
      renderTheorems();
      renderLegend();
      updateGraphVisualState();
    };
    rowV.appendChild(selV);
    card.appendChild(rowV);
  }

  const activateBtn=document.createElement('button');
  activateBtn.className='homo-btn' + (hom.active ? ' active' : '');
  activateBtn.textContent = hom.active ? 'φ activa' : 'Activar φ';
  activateBtn.onclick=()=>{
    hom.active = !hom.active;
    if(!hom.active) hom.showCollapse=false;
    renderHomPanel();
    renderTheorems();
    renderLegend();
    updateGraphVisualState();
  };
  card.appendChild(activateBtn);

  if(hom.active){
    const eqn=document.createElement('div');
    eqn.className='homo-eqn';
    eqn.textContent = G.kind==='cyclic'
      ? `φ(x) = ${hom.k}·x mod ${hom.m}`
      : `φ(i,j) = ${hom.ku}·i + ${hom.kv}·j mod ${hom.t}`;
    card.appendChild(eqn);

    const kv=document.createElement('div');
    kv.className='homo-kv';
    kv.innerHTML = `<div><b>Homomorfismo</b>: ${valid ? 'válido' : 'inválido'}</div><div><b>ker(φ)</b> = {${formatIdSet(ker, G)}}</div><div><b>Im(φ)</b> = {${img.join(', ')}}</div>`;
    card.appendChild(kv);

    const collapseBtn=document.createElement('button');
    collapseBtn.className='homo-btn' + (hom.showCollapse ? ' active' : '');
    collapseBtn.textContent = hom.showCollapse ? 'Ocultar colapso por ker(φ)' : 'Mostrar colapso por ker(φ)';
    collapseBtn.onclick=()=>{
      hom.showCollapse = !hom.showCollapse;
      renderHomPanel();
      updateGraphVisualState();
      renderLegend();
    };
    card.appendChild(collapseBtn);
  }

  panel.appendChild(card);
}

function renderGroupSelect(){
  const sel = document.getElementById('groupSelect');
  if(sel.options.length===0){
    PRESETS.forEach(p=>{
      const opt=document.createElement('option');
      opt.value=p.key; opt.textContent=p.name;
      sel.appendChild(opt);
    });
    sel.addEventListener('change', ()=> loadGroup(sel.value));
  }
  sel.value = state.presetKey;
}

function renderPosCard(){
  const G=state.G;
  const el = G.elements.find(e=>e.id===state.current);
  document.getElementById('curLabel').textContent = el.label;
  document.getElementById('curSub').textContent = state.current===G.identity ? 'identidad (neutro)' : `orden = ${order(state.current,G)}`;
}

function renderMoveGrid(){
  const G=state.G;
  const grid=document.getElementById('moveGrid');
  grid.innerHTML='';
  G.gens.forEach(g=>{
    const invEl = G.inv(g.el);
    const btnF=document.createElement('button');
    btnF.className='move-btn';
    btnF.innerHTML=`<span class="dot" style="background:${COLOR[g.color]}"></span><span class="sym">+${g.label}</span><span class="cap">mover</span>`;
    btnF.onclick=()=>doMove(g.el, g.key, false);
    grid.appendChild(btnF);
    if(invEl!==g.el){
      const btnI=document.createElement('button');
      btnI.className='move-btn';
      btnI.innerHTML=`<span class="dot" style="background:${COLOR[g.color]}"></span><span class="sym">−${g.label}</span><span class="cap">mover</span>`;
      btnI.onclick=()=>doMove(invEl, g.key, true);
      grid.appendChild(btnI);
    }
  });

  const toggle=document.getElementById('mulToggle');
  toggle.innerHTML='';
  const modes=[['right','g · s'],['left','s · g']];
  modes.forEach(([mode,label])=>{
    const b=document.createElement('button');
    b.textContent=label;
    b.className = state.multSide===mode ? 'active':'';
    b.onclick=()=>{
      state.multSide=mode;
      buildGraphSVG();
      renderMoveGrid();
      updateGraphVisualState();
    };
    toggle.appendChild(b);
  });
}

function doMove(elId, key, isInverse){
  const G=state.G;
  const next = state.multSide==='right' ? G.mul(state.current, elId) : G.mul(elId, state.current);
  if(state.subgroupLock && state.subgroup && !state.subgroup.includes(next)){
    state.lastMoveBlockedMsg = 'Movimiento bloqueado: en modo cerrado no puedes salir de H.';
    renderWord();
    return;
  }
  state.lastMoveBlockedMsg = '';
  state.current = next;
  state.word.push({sym: key + (isInverse?'⁻¹':''), color: (G.gens.find(g=>g.key===key)||{}).color});
  renderPosCard();
  renderWord();
  renderTheorems();
  updateGraphVisualState();
  checkChallenge();
}

function renderWord(){
  const box=document.getElementById('wordBox');
  if(state.word.length===0){ box.textContent='ε'; }
  else{
    box.innerHTML = state.word.map(w=>`<span style="color:${COLOR[w.color]||'var(--text)'}">${w.sym}</span>`).join('<span style="color:var(--text-faint)"> · </span>');
  }
  document.getElementById('wordSteps').textContent = `${state.word.length} paso${state.word.length===1?'':'s'}`;
  document.getElementById('wordWarn').textContent = state.lastMoveBlockedMsg || '';
}

document.getElementById('resetBtn').onclick = ()=>{
  state.current = state.G.identity;
  state.word = [];
  state.lastMoveBlockedMsg = '';
  renderPosCard(); renderWord(); renderTheorems(); updateGraphVisualState();
};

function renderChallenge(){
  const btn=document.getElementById('challengeBtn');
  const info=document.getElementById('challengeInfo');
  btn.classList.toggle('active', !!state.challenge);
  btn.textContent = state.challenge ? ' Nuevo objetivo' : ' Nuevo desafío';
  if(state.challenge){
    const G=state.G;
    const tEl = G.elements.find(e=>e.id===state.challenge.target);
    info.innerHTML = `<div class="challenge-info">Llega al elemento <b>${escapeXml(tEl.label)}</b> usando los movimientos.${state.challenge.won ? `<span class="challenge-win">¡Lograste! Palabra: ${state.word.map(w=>w.sym).join('·')||'ε'}</span>`:''}</div>`;
  } else {
    info.innerHTML='';
  }
}

document.getElementById('challengeBtn').onclick = ()=>{
  const G=state.G;
  let target;
  do{ target = G.elements[Math.floor(Math.random()*G.elements.length)].id; }
  while(target===state.current && G.elements.length>1);
  state.challenge = {target, won:false};
  renderChallenge();
  updateGraphVisualState();
};

function checkChallenge(){
  if(state.challenge && !state.challenge.won && state.current===state.challenge.target){
    state.challenge.won = true;
    renderChallenge();
  }
}

function renderSubgroupList(){
  const G=state.G;
  const subs = allSubgroups(G);
  const list=document.getElementById('subgroupList');
  list.innerHTML='';
  subs.forEach(H=>{
    const btn=document.createElement('button');
    btn.className='subgroup-btn' + (state.subgroup && sig(state.subgroup)===sig(H) ? ' active' : '');
    const labels = H.map(id=>G.elements.find(e=>e.id===id).label);
    btn.innerHTML = `H = {${labels.join(',')}} <span class="sz">|H|=${H.length}</span>`;
    btn.onclick=()=>{
      if(state.subgroup && sig(state.subgroup)===sig(H)){
        state.subgroup=null;
        state.subgroupLock=false;
      } else {
        state.subgroup=H; state.viewMode='subgroup';
      }
      state.lastMoveBlockedMsg = '';
      renderSubgroupList(); renderCosetPanel(); renderTheorems(); updateGraphVisualState();
    };
    list.appendChild(btn);
  });

  if(state.subgroup){
    const lockWrap=document.createElement('label');
    lockWrap.className='subgroup-lock';
    const cb=document.createElement('input');
    cb.type='checkbox';
    cb.checked=!!state.subgroupLock;
    cb.onchange=()=>{
      state.subgroupLock = cb.checked;
      state.lastMoveBlockedMsg = '';
      renderWord();
    };
    const txt=document.createElement('span');
    txt.textContent='Explorar H (cerrado)';
    lockWrap.appendChild(cb);
    lockWrap.appendChild(txt);
    list.appendChild(lockWrap);
  }
}

function renderCosetPanel(){
  const panel=document.getElementById('cosetPanel');
  if(!state.subgroup){
    panel.innerHTML = `<div class="placeholder">Partición de G<br>Selecciona un subgrupo</div>`;
    return;
  }
  const G=state.G, H=state.subgroup;
  panel.innerHTML='';
  const toggle=document.createElement('div');
  toggle.className='view-toggle';
  const modes=[['subgroup','Subgrupo'],['cosetsL','Cosets izq.'],['cosetsR','Cosets der.']];
  modes.forEach(([m,label])=>{
    const b=document.createElement('button');
    b.textContent=label;
    b.className = state.viewMode===m ? 'active':'';
    b.onclick=()=>{ state.viewMode=m; renderCosetPanel(); updateGraphVisualState(); };
    toggle.appendChild(b);
  });
  panel.appendChild(toggle);

  if(state.viewMode!=='subgroup'){
    const cosets = state.viewMode==='cosetsL' ? leftCosets(H,G) : rightCosets(H,G);
    const list=document.createElement('div');
    cosets.forEach((c,i)=>{
      const labels = c.elements.map(id=>G.elements.find(e=>e.id===id).label);
      const row=document.createElement('div');
      row.className='coset-item';
      row.innerHTML=`<span class="sw" style="background:${COSET_PALETTE[i%COSET_PALETTE.length]}"></span>
        <span><b>${state.viewMode==='cosetsL'?'g':'H'}${state.viewMode==='cosetsL'?'H':'g'}</b> (rep. ${escapeXml(G.elements.find(e=>e.id===c.rep).label)}) = {${labels.join(',')}}</span>`;
      list.appendChild(row);
    });
    panel.appendChild(list);
  } else {
    const p=document.createElement('div');
    p.className='placeholder';
    p.style.paddingTop='2px';
    p.textContent = `H tiene ${H.length} elemento${H.length===1?'':'s'}, resaltado en el laberinto.`;
    panel.appendChild(p);
  }
}

function renderTheorems(){
  const G=state.G;
  const panel=document.getElementById('theoremPanel');
  panel.innerHTML='';

  const lagCard=document.createElement('div');
  lagCard.className='theorem-card';
  if(state.subgroup){
    const H=state.subgroup;
    const idx = G.size / H.length;
    lagCard.innerHTML = `<div class="theorem-title">Lagrange</div>
      <div class="theorem-body">|H| divide a |G|<span class="eqn">${G.size} = ${idx} × ${H.length}  →  [G:H] = ${idx}</span></div>`;
  } else {
    lagCard.innerHTML = `<div class="theorem-title">Lagrange</div><div class="theorem-body">Selecciona H para ver la partición</div>`;
  }
  panel.appendChild(lagCard);

  const ordCard=document.createElement('div');
  ordCard.className='theorem-card';
  const el = G.elements.find(e=>e.id===state.current);
  const ord = order(state.current, G);
  ordCard.innerHTML = `<div class="theorem-title">Orden del elemento</div>
    <div class="theorem-body">${state.current===G.identity? 'Estás en la identidad':'Elemento actual: '+escapeXml(el.label)}<span class="eqn">ord(${escapeXml(el.label)}) = ${ord}</span></div>`;
  panel.appendChild(ordCard);

  const normCard=document.createElement('div');
  normCard.className='theorem-card';
  if(state.subgroup){
    const isN = isNormal(state.subgroup, G);
    normCard.innerHTML = `<div class="theorem-title">Subgrupo normal</div>
      <div class="theorem-body">Cosets izquierdos vs. derechos
        <div><span class="normal-badge ${isN?'yes':'no'}">${isN?'H ◁ G — NORMAL':'NO NORMAL'}</span></div>
      </div>`;
  } else {
    normCard.innerHTML = `<div class="theorem-title">Subgrupo normal</div><div class="theorem-body">Selecciona H para comparar cosets</div>`;
  }
  panel.appendChild(normCard);

  const cayleyCard=document.createElement('div');
  cayleyCard.className='theorem-card';
  const g0 = G.gens[0];
  const ordg0 = g0 ? order(g0.el, G) : 1;
  cayleyCard.innerHTML = `<div class="theorem-title">Cayley</div>
    <div class="theorem-body">Cada generador induce una permutación de nodos: g ↦ g·s (o s·g).
      <span class="eqn">ord(${escapeXml(g0 ? g0.label : 'e')}) = ${ordg0} en el grupo actual</span></div>`;
  panel.appendChild(cayleyCard);

  if(G.kind==='grid'){
    const crtCard=document.createElement('div');
    crtCard.className='theorem-card';
    const coprime = gcd(G.n, G.m)===1;
    crtCard.innerHTML = `<div class="theorem-title">Teorema Chino del Resto</div>
      <div class="theorem-body">Para Z/${G.n}Z × Z/${G.m}Z, mcd(${G.n},${G.m}) = ${gcd(G.n,G.m)}.
        <span class="eqn">${coprime ? `Z/${G.n}Z × Z/${G.m}Z ≅ Z/${G.n*G.m}Z` : 'No aplica isomorfismo directo porque no son coprimos'}</span></div>`;
    panel.appendChild(crtCard);
  }

  if(canUseHomPanel(G) && state.hom && state.hom.active){
    const isoCard=document.createElement('div');
    isoCard.className='theorem-card';
    const ker = homKernel(G, state.hom);
    const img = homImage(G, state.hom);
    const q = ker.length ? (G.size / ker.length) : 0;
    isoCard.innerHTML = `<div class="theorem-title">1er Isomorfismo</div>
      <div class="theorem-body">Para φ: G → H, se cumple G/ker(φ) ≅ Im(φ)
      <span class="eqn">|G/ker(φ)| = ${q} y |Im(φ)| = ${img.length}</span>
      <span class="eqn">${q===img.length ? 'Coinciden: verificación exitosa' : 'No coinciden: revisa φ'}</span></div>`;
    panel.appendChild(isoCard);
  }
}

function renderLegend(){
  const G=state.G;
  const legend=document.getElementById('legend');
  let html='';
  G.gens.forEach(g=>{
    html += `<div class="item"><span class="swatch-line" style="background:${COLOR[g.color]}"></span> Gen. ${g.key}</div>`;
  });
  html += `<div class="item"><span class="swatch-dot" style="background:transparent;border:2px solid ${COLOR.green}"></span> Subgrupo</div>`;
  if(canUseHomPanel(G) && state.hom && state.hom.active && state.hom.showCollapse){
    html += `<div class="item"><span class="swatch-dot" style="background:${COLOR.violet}"></span> Cosets de ker(φ)</div>`;
  }
  html += `<div class="item"><span class="swatch-dot" style="background:${COLOR.amber}"></span> Posición actual</div>`;
  html += `<div class="status"><span class="dot"></span> listo</div>`;
  legend.innerHTML = html;
}

function updateGraphVisualState(){
  const G=state.G;
  const pos=layoutCache;

  const pm = document.getElementById('posMarker');
  const p = pos[state.current];
  pm.setAttribute('transform', `translate(${p.x},${p.y})`);
  pm.querySelector('text').textContent = G.elements.find(e=>e.id===state.current).label;

  const tm = document.getElementById('targetMarker');
  if(state.challenge){
    const tp = pos[state.challenge.target];
    tm.setAttribute('transform', `translate(${tp.x},${tp.y})`);
    tm.style.opacity = state.challenge.won ? '0' : '1';
  } else {
    tm.style.opacity='0';
  }

  let cosetColorOf = null;
  if(state.subgroup && state.viewMode!=='subgroup'){
    const cosets = state.viewMode==='cosetsL' ? leftCosets(state.subgroup,G) : rightCosets(state.subgroup,G);
    cosetColorOf = {};
    cosets.forEach((c,i)=>{ c.elements.forEach(id=> cosetColorOf[id]=COSET_PALETTE[i%COSET_PALETTE.length]); });
  }

  let homColorOf = null;
  if(canUseHomPanel(G) && state.hom && state.hom.active && state.hom.showCollapse){
    const ker = homKernel(G, state.hom);
    const parts = leftCosets(ker, G);
    homColorOf = {};
    parts.forEach((c,i)=>{ c.elements.forEach(id=> homColorOf[id]=COSET_PALETTE[i%COSET_PALETTE.length]); });
  }

  G.elements.forEach(e=>{
    const nodeEl = document.getElementById('node-'+e.id);
    if(!nodeEl) return;
    const circle = nodeEl.querySelector('.node-circle');
    const inH = state.subgroup && state.subgroup.includes(e.id);
    nodeEl.classList.toggle('in-h', !!(inH && state.viewMode==='subgroup'));
    if(cosetColorOf && cosetColorOf[e.id]){
      circle.style.fill = cosetColorOf[e.id] + '33';
      circle.style.stroke = cosetColorOf[e.id];
      circle.style.strokeWidth = '2.5';
    } else if(homColorOf && homColorOf[e.id]){
      circle.style.fill = homColorOf[e.id] + '22';
      circle.style.stroke = homColorOf[e.id];
      circle.style.strokeWidth='2';
    } else if(inH && state.viewMode==='subgroup'){
      circle.style.fill = 'rgba(95,207,154,0.14)';
      circle.style.stroke = COLOR.green;
      circle.style.strokeWidth='3';
    } else {
      circle.style.fill = '';
      circle.style.stroke = '';
      circle.style.strokeWidth='';
    }
  });
}

loadGroup('z6');
