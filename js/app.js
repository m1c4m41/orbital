/* app.js — tab wiring, Build tab (2D → 3D), viewer toolbar */
(function () {
  const V3 = THREE.Vector3, { EL } = Chem;
  const viewer = new Viewer(document.getElementById('viewer'));
  window.viewer = viewer;
  const $ = id => document.getElementById(id);

  /* ================= Build tab ================= */
  const TOOLS = [
    { id: 'b1', label: '─', title: 'Single bond', tool: 'bond', order: 1 },
    { id: 'b2', label: '═', title: 'Double bond', tool: 'bond', order: 2 },
    { id: 'b3', label: '≡', title: 'Triple bond', tool: 'bond', order: 3 },
    { id: 'wedge', html: '<svg width="22" height="16" viewBox="0 0 22 16"><path d="M2 8 L20 2 L20 14 Z" fill="currentColor"/></svg>', title: 'Wedge bond — substituent toward you (drag from the stereocentre)', tool: 'wedge' },
    { id: 'dash', html: '<svg width="22" height="16" viewBox="0 0 22 16" stroke="currentColor" stroke-width="1.8"><path d="M3 8 H3.5 M7 6.9 V9.1 M10 6 V10 M13 5 V11 M16 4 V12 M19 3 V13"/></svg>', title: 'Dashed wedge bond — substituent away from you (drag from the stereocentre)', tool: 'dash' },
    { id: 'plus', label: '＋', title: 'Add + charge (remove an electron pair)', tool: 'plus' },
    { id: 'minus', label: '－', title: 'Add − charge', tool: 'minus' },
    { id: 'break', label: '✂ Break bond', title: 'Heterolysis: both electrons go to the more electronegative atom', tool: 'break' },
    { id: 'r3', label: '△', title: 'Cyclopropane', tool: 'ring', ring: 3 },
    { id: 'r4', label: '□', title: 'Cyclobutane', tool: 'ring', ring: 4 },
    { id: 'r5', label: '⬠', title: 'Cyclopentane', tool: 'ring', ring: 5 },
    { id: 'r6', label: '⬡', title: 'Cyclohexane', tool: 'ring', ring: 6 },
    { id: 'r7', label: '⌬', title: 'Benzene', tool: 'ring', ring: 7 },
    { id: 'erase', label: '⌫', title: 'Erase', tool: 'erase' },
  ];
  const TIPS = {
    b1: 'Drag in empty space to draw a bond · drag an atom to move it · click to select.', b2: 'Double bonds — or select a bond and press 1 / 2 / 3.', b3: 'Triple bonds.',
    wedge: 'Drag from the stereocentre to place a wedge.', dash: 'Drag from the stereocentre to place a dashed bond.',
    plus: 'Click an atom to add a + charge.', minus: 'Click an atom to add a − charge.', break: 'Click a bond to break it (heterolysis).',
    r3: 'Click to stamp a ring.', r4: 'Click to stamp a ring.', r5: 'Click to stamp a ring.', r6: 'Click to stamp a ring.', r7: 'Click to stamp benzene.',
    erase: 'Click an atom or bond to delete it.',
  };
  const toolsEl = $('tools'), elsEl = $('els');
  let toastT = null;
  function showToast(msg) {
    const t = $('skToast'); t.textContent = '⚠ ' + msg; t.hidden = false; t.classList.remove('show'); void t.offsetWidth; t.classList.add('show');
    clearTimeout(toastT); toastT = setTimeout(() => { t.hidden = true; }, 3800);
  }
  const sk = new Sketch($('skCv'), { onChange: () => { renderLedger(); sched3D(); }, onLive: () => sched3D(), onReject: showToast });
  window.sk = sk;
  TOOLS.forEach(t => {
    const b = document.createElement('button'); if (t.html) b.innerHTML = t.html; else b.textContent = t.label; b.title = t.title; b.dataset.id = t.id;
    b.onclick = () => { sk.tool = t.tool; $('skCv').style.cursor = t.tool === 'select' ? 'default' : ''; if (t.order) sk.order = t.order; if (t.ring) sk.ring = t.ring; [...toolsEl.children].forEach(x => x.classList.toggle('on', x === b)); $('skTip').textContent = TIPS[t.id]; };
    toolsEl.appendChild(b);
  });
  SKETCH_ELS.forEach(e => {
    const b = document.createElement('button'); b.textContent = e; b.dataset.el = e; b.style.color = THEME.col(e);
    if (e === 'C') b.classList.add('on');
    b.draggable = true; b.title = 'Click to pick ' + e + ' for drawing — or drag it onto the canvas (drop on an atom to swap it)';
    b.ondragstart = ev => { ev.dataTransfer.setData('text/plain', 'el:' + e); ev.dataTransfer.effectAllowed = 'copy'; };
    b.onclick = () => {
      sk.el = e; [...elsEl.children].forEach(x => x.classList.toggle('on', x === b));
      if (!['bond', 'wedge', 'dash'].includes(sk.tool)) toolsEl.querySelector('[data-id=b1]').click();
      $('skTip').textContent = e + ' selected — double-click the canvas or an atom to place it.';
    };
    elsEl.appendChild(b);
  });
  const FRAGS = [['–CH₃', 'C', 'Methyl'], ['–Et', 'CC', 'Ethyl'], ['–Pr', 'CCC', 'Propyl'], ['–Bu', 'CCCC', 'Butyl'], ['–iPr', 'C(C)C', 'Isopropyl'], ['–tBu', 'C(C)(C)C', 'tert-Butyl'], ['–CH=CH₂', 'C=C', 'Vinyl']];
  const fragEl = $('frags');
  FRAGS.forEach(([lab, smi, name]) => {
    const b = document.createElement('button'); b.textContent = lab; b.draggable = true; b.title = name + ' — drag onto the canvas, or onto an atom to attach it';
    b.ondragstart = ev => { ev.dataTransfer.setData('text/plain', 'frag:' + smi); ev.dataTransfer.effectAllowed = 'copy'; };
    fragEl.appendChild(b);
  });
  /* ---- custom chain tray ---- */
  const trayEl = $('tray'), trayItems = $('trayItems'); const tray = { a: [], o: [] };
  const SYM = { 1: '—', 2: '═', 3: '≡' };
  function renderTray(popLast) {
    trayItems.innerHTML = '';
    tray.a.forEach((el, i) => {
      if (i) { const l = document.createElement('button'); l.className = 'tlink'; l.textContent = SYM[tray.o[i - 1]]; l.title = 'Click to change bond order';
        l.onclick = () => { tray.o[i - 1] = tray.o[i - 1] % 3 + 1; renderTray(); }; trayItems.appendChild(l); }
      const n = document.createElement('button'); n.className = 'tnode' + (popLast && i === tray.a.length - 1 ? ' pop' : '');
      n.textContent = el; n.style.color = THEME.col(el); n.style.borderColor = THEME.col(el); n.title = 'Click to remove ' + el;
      n.onclick = () => { tray.a.splice(i, 1); tray.o.splice(Math.max(0, i - 1), 1); tray.o.length = Math.max(0, tray.a.length - 1); renderTray(); };
      trayItems.appendChild(n);
    });
    trayEl.querySelectorAll('.trayHint,.thandle,.tclear').forEach(x => x.remove());
    if (!tray.a.length) { const h = document.createElement('div'); h.className = 'trayHint'; h.textContent = 'Drag atoms from above into this bubble…'; trayItems.appendChild(h); }
    else {
      const hd = document.createElement('button'); hd.className = 'thandle'; hd.draggable = true; hd.innerHTML = '⠿ Drag chain out'; hd.title = 'Drag onto the drawing area, or onto an atom to attach it';
      hd.ondragstart = ev => { ev.dataTransfer.setData('text/plain', 'chain:' + JSON.stringify({ a: tray.a, o: tray.o })); ev.dataTransfer.effectAllowed = 'copy'; };
      const cl = document.createElement('button'); cl.className = 'tclear'; cl.textContent = '✕'; cl.title = 'Empty the bubble'; cl.onclick = () => { tray.a = []; tray.o = []; renderTray(); };
      trayEl.appendChild(hd); trayEl.appendChild(cl);
    }
  }
  trayEl.addEventListener('dragover', e => { e.preventDefault(); trayEl.classList.add('over'); });
  trayEl.addEventListener('dragleave', () => trayEl.classList.remove('over'));
  trayEl.addEventListener('drop', e => {
    e.preventDefault(); trayEl.classList.remove('over');
    const t = e.dataTransfer.getData('text/plain');
    if (t.startsWith('el:')) { tray.a.push(t.slice(3)); if (tray.a.length > 1) tray.o.push(1); renderTray(true); }
  });
  THEME.listeners.push(() => renderTray());
  renderTray();
  toolsEl.children[0].click();
  $('zIn').onclick = () => sk.zoomAt(sk.W / 2, sk.H / 2, 1.25);
  $('zOut').onclick = () => sk.zoomAt(sk.W / 2, sk.H / 2, 0.8);
  $('zFit').onclick = () => sk.fitView();
  $('exSel').onchange = e => { if (e.target.value) { sk.loadExample(e.target.value); fitNext = true; e.target.value = ''; } };
  $('btnUndo').onclick = () => sk.undo();
  $('btnClear').onclick = () => sk.clear();
  window.addEventListener('keydown', e => { if ((e.metaKey || e.ctrlKey) && e.key === 'z' && tab === 'build') { e.preventDefault(); sk.undo(); } });

  function formula(G) {
    const c = {}; G.atoms.forEach(a => c[a.el] = (c[a.el] || 0) + 1);
    const order = ['C', 'H'].concat(Object.keys(c).filter(k => k !== 'C' && k !== 'H').sort());
    const sub = n => String(n).split('').map(d => '₀₁₂₃₄₅₆₇₈₉'[d]).join('');
    const M = { H: 1.008, C: 12.011, N: 14.007, O: 15.999, F: 18.998, Cl: 35.45, Br: 79.904, I: 126.904, S: 32.06 };
    let mw = 0; Object.keys(c).forEach(k => mw += M[k] * c[k]);
    return { f: order.filter(k => c[k]).map(k => k + (c[k] > 1 ? sub(c[k]) : '')).join(''), mw };
  }
  function renderLedger() {
    const L = sk.ledger(); const { G } = sk.toGraph();
    const f = G.atoms.length ? formula(G) : null;
    const hyper = sk.atoms.filter(a => sk.hyper(a));
    let h = f ? `<div class="formula">${f.f} <span class="dim" style="font-weight:500;font-size:12px">· ${f.mw.toFixed(2)} g/mol</span></div>` : '<div class="dim">Empty canvas</div>';
    if (L.items.length) h += `<div><b>Charges:</b> ${L.items.map(s => `<span class="chg ${s.indexOf('+') > 0 ? 'pos' : 'neg'}">${s}</span>`).join('')} <span class="dim">net ${L.net > 0 ? '+' : L.net < 0 ? '−' : ''}${Math.abs(L.net)}</span></div>`;
    else if (f) h += `<div class="dim">All atoms neutral</div>`;
    if (hyper.length) h += `<div class="warn">⚠ Too many bonds on ${hyper.map(a => a.el).join(', ')} (red ring) — add a − charge or remove a bond.</div>`;
    if (window.stereoInfo && window.stereoInfo.length) h += `<div><b>Stereocentres:</b> ${window.stereoInfo.map(x => `<span class="chg ${x.l === 'R' ? 'pos' : 'neg'}">${x.el}${x.n} (${x.l})</span>`).join('')}</div>`;
    h += `<div class="log">${sk.log.slice(0, 5).map(x => `<div>• ${x}</div>`).join('')}</div>`;
    $('ledger').innerHTML = h;
  }

  let t3d = null, fitNext = true, lastCount = -1;
  function sched3D() { clearTimeout(t3d); t3d = setTimeout(build3D, 70); }
  function build3D() {
    if (tab !== 'build') return;
    const sg = sk.toGraph(); const { G, pos2d, nHeavy } = sg;
    window.stereoInfo = [];
    if (!G.atoms.length) { viewer.setModel({ atoms: [], bonds: [] }); viewer.setFrame({ pos: [], bo: [] }); return; }
    let pos;
    const crowded = G.atoms.some((a, i) => G.adj[i].length > 4);   // more than 4 neighbours: the tetrahedral builder can't place them
    const simple = Chem.isTree(G) && G.bonds.every(b => b.o === 1) && !sg.hasStereo && !crowded;
    if (simple) {
      pos = new Array(G.atoms.length).fill(null);
      const seen = new Set(); let cursor = 0;
      for (let i = 0; i < nHeavy; i++) {
        if (seen.has(i)) continue;
        // component
        const comp = []; const st = [i]; seen.add(i);
        while (st.length) { const x = st.pop(); comp.push(x); G.adj[x].forEach(e => { if (!seen.has(e.j)) { seen.add(e.j); st.push(e.j); } }); }
        const heavy = comp.filter(x => x < nHeavy);
        let root = heavy[0]; heavy.forEach(x => { if (G.adj[x].length > G.adj[root].length) root = x; });
        const p = Chem.embedTree(G, root);
        const pts = comp.map(x => p[x]).filter(Boolean);
        const box = new THREE.Box3().setFromPoints(pts);
        const off = new V3(cursor - box.min.x, -(box.min.y + box.max.y) / 2, -(box.min.z + box.max.z) / 2);
        comp.forEach(x => { if (p[x]) pos[x] = p[x].clone().add(off); });
        cursor += box.max.x - box.min.x + 3.4;
      }
      Chem.center(pos);
      if (Chem.minClash(G, pos) < 0.9) pos = null;   // overlapping atoms: fall back to the relaxation below
    }
    if (!pos || !simple) {
      pos = Chem.embedStereo(G, pos2d, sg.hasStereo ? sg.stereo : {});
      Chem.center(pos);
    }
    viewer.setModel({ atoms: G.atoms.map(a => ({ el: a.el })), bonds: G.bonds.map(b => ({ a: b.a, b: b.b })) });
    const q = G.atoms.map((a, i) => i < nHeavy ? sk.atoms[i].charge : 0);
    const tags = [];
    if (sg.hasStereo) sg.stereo.centers.forEach(s => {
      const l = Chem.cipLabel(G, pos, s.c);
      if (l) { tags.push({ p: pos[s.c].clone().add(new V3(0, 0.55, 0)), text: '(' + l + ')', s: 0.85 }); window.stereoInfo.push({ el: G.atoms[s.c].el, n: s.c + 1, l }); }
    });
    viewer.setFrame({ pos, bo: G.bonds.map(b => b.o), q, tags }); renderLedger();
    if (fitNext || G.atoms.length !== lastCount) viewer.fit(pos, 1.0);   // keep the camera still while you drag atoms around
    lastCount = G.atoms.length; fitNext = false;
  }

  /* ================= Chair & Reaction tabs ================= */
  const chair = Chair.init($('p-chair'), viewer);
  const rxn = RxnUI.init($('p-rxn'), viewer, { sketchGraph: () => sk.atoms.length ? sk.toGraph() : null });

  /* ================= tabs ================= */
  let tab = 'build';
  function setTab(t) {
    tab = t;
    document.querySelectorAll('nav button').forEach(b => b.classList.toggle('on', b.dataset.tab === t));
    ['build', 'chair', 'rxn'].forEach(k => $('p-' + k).classList.toggle('on', k === t));
    $('hud').classList.toggle('on', t === 'rxn');
    chair.setActive(false); rxn.setActive(false);
    viewer.root.rotation.set(0, 0, 0); viewer.hideH = false;
    viewer.inset = t === 'rxn' ? Math.min(220, viewer.el.clientHeight * 0.34) : 0; viewer.resize();
    document.querySelector('[data-t=hideH]').classList.remove('on');
    viewer.orbExplorer = t !== 'rxn'; setTog('showOrbitals', t === 'rxn'); orbSync();
    if (t === 'build') { viewer.lookFrom(new V3(7, 4, 9)); build3D(); }
    if (t === 'chair') { viewer.lookFrom(new V3(0.35, 0.3, 1)); chair.setActive(true); }
    if (t === 'rxn') { rxn.setActive(true); }
  }
  document.querySelectorAll('nav button').forEach(b => b.onclick = () => setTab(b.dataset.tab));

  /* ================= viewer toolbar ================= */
  function setTog(k, v) { viewer[k] = v; const b = document.querySelector(`[data-t=${k}]`); if (b) b.classList.toggle('on', v); }
  $('gTog').onclick = e => { const b = e.target.closest('button'); if (!b) return; const k = b.dataset.t; const v = !viewer[k]; setTog(k, v); if (v && k === 'spinV') setTog('spinH', false); if (v && k === 'spinH') setTog('spinV', false); if (k === 'showOrbitals') orbSync(); };
  $('btnReset').onclick = () => {
    viewer.root.rotation.set(0, 0, 0);
    const d = tab === 'rxn' ? new V3(-1, 0.3, 0.38) : tab === 'chair' ? new V3(0.35, 0.3, 1) : new V3(7, 4, 9);
    viewer.camera.position.copy(viewer.controls.target).add(d.normalize().multiplyScalar(10));
    const pts = viewer.frame ? viewer.frame.pos : null; if (tab === 'rxn' && rxn.sc) viewer.fit(rxn.sc.points, .92); else if (pts) viewer.fit(pts, 1);
  };
  $('btnPng').onclick = () => { const a = document.createElement('a'); a.href = viewer.png(); a.download = 'molecule.png'; a.click(); };

  /* ================= orbital explorer: only the orbitals that exist in the model ================= */
  const ORB = {
    sp3: { chip: 'sp³', text: 'sp³ — four equal lobes at 109.5° (alkane carbons, ether / alcohol oxygens, amines). Teal lobes overlap a neighbour to make a σ bond; amber ones are lone pairs.' },
    sp2: { chip: 'sp²', text: 'sp² — three lobes at 120° in a plane (C=C, C=O, carbocations, benzene). The leftover p orbital stands above and below the plane.' },
    sp: { chip: 'sp', text: 'sp — two lobes at 180° (alkynes, nitriles). Two leftover p orbitals sit at right angles to the axis.' },
    p: { chip: 'p (π)', text: 'Unhybridised p orbitals — they overlap side-on to form the π bond of C=C, C=O, C≡C, or sit empty on a carbocation. Blue and red are opposite wave phase.' },
    lp: { chip: 'lone pairs', text: 'Lone pairs — filled non-bonding lobes on oxygen, nitrogen and the halogens. They are what a nucleophile or base uses to react.' },
    '1s': { chip: '1s', text: '1s — a sphere with no nodes. On carbon, nitrogen and oxygen it is the tightly held core; on hydrogen it is the bonding orbital that overlaps a σ lobe.' },
    '2s': { chip: '2s', text: '2s — a sphere with one radial node: the inner (blue) and outer (red) parts have opposite phase. It mixes with the 2p orbitals to make the hybrids.' },
    '2p': { chip: '2p', text: '2p — three dumbbells along x, y and z, with a node at the nucleus. Mixing them with 2s gives sp³, sp² or sp.' },
  };
  const ORB_ORDER = ['sp3', 'sp2', 'sp', 'p', 'lp', '1s', '2s', '2p'];
  const ORB_DEFAULT = ['sp2', 'sp', 'sp3', 'p', '1s'];
  let orbKey = '', orbUser = false;   // orbUser: you picked a type yourself, so keep it when the molecule changes
  function orbAvailable(s) {
    if (!s) return [];
    return ORB_ORDER.filter(k => k === '1s' ? (s.s.length + s.H.length) > 0 : (k === '2s' || k === '2p') ? s.s.length > 0 : s[k] && s[k].length > 0);
  }
  function setOrbMode(m) {
    viewer.orbMode = m;
    [...$('ocChips').children].forEach(b => b.classList.toggle('on', b.dataset.m === m));
    orbText();
  }
  function orbText() {
    const s = viewer.orbSummary, m = viewer.orbMode;
    if (!s || !orbAvailable(s).length) { $('ocDesc').textContent = 'Draw or load a molecule and its orbitals will appear here.'; $('ocInfo').textContent = ''; return; }
    const on = (m === '1s') ? s.s.concat(s.H) : (m === '2s' || m === '2p') ? s.s : s[m] || [];
    $('ocDesc').textContent = ORB[m] ? ORB[m].text : '';
    $('ocInfo').textContent = on.length ? 'In your molecule: ' + on.join(', ') : '';
  }
  function orbSync() {
    const on = viewer.showOrbitals && viewer.orbExplorer;
    $('orbCard').hidden = !on;
  }
  $('ocChips').onclick = e => { const b = e.target.closest('button'); if (b) { orbUser = true; setOrbMode(b.dataset.m); } };
  setInterval(() => {
    if ($('orbCard').hidden) return;
    const av = orbAvailable(viewer.orbSummary), key = av.join(',');
    if (key !== orbKey) {
      orbKey = key; $('ocChips').innerHTML = '';
      av.forEach(k => { const b = document.createElement('button'); b.dataset.m = k; b.textContent = ORB[k].chip; $('ocChips').appendChild(b); });
      if (av.length && (!orbUser || !av.includes(viewer.orbMode))) viewer.orbMode = ORB_DEFAULT.find(k => av.includes(k)) || av[0];
      setOrbMode(viewer.orbMode);
    } else orbText();
  }, 300);

  /* ================= how-to popover ================= */
  const helpLink = $('helpLink'), helpPop = $('helpPop');
  const setHelp = on => { helpPop.hidden = !on; helpLink.setAttribute('aria-expanded', on); };
  helpLink.onclick = e => { e.stopPropagation(); setHelp(helpPop.hidden); };
  document.addEventListener('click', e => { if (!helpPop.hidden && !helpPop.contains(e.target)) setHelp(false); });
  window.addEventListener('keydown', e => { if (e.key === 'Escape') setHelp(false); });

  /* ================= theme ================= */
  const applyThemeToCanvases = () => {
    [...elsEl.children].forEach(b => { if (!b.classList.contains('on')) b.style.color = THEME.col(b.dataset.el); });
    viewer.recolor(); sk.draw(); chair.redraw && chair.redraw();
  };
  THEME.listeners.push(applyThemeToCanvases);
  $('themeBtn').onclick = () => THEME.set(!THEME.dark);
  applyThemeToCanvases();

  /* ================= keep my work across refreshes (new visitors start with an empty slate) ================= */
  const STORE_KEY = 'orbital-state-v1';
  let saved = null;
  try { saved = JSON.parse(localStorage.getItem(STORE_KEY)); } catch (e) {}
  if (saved) {
    try {
      if (saved.sketch) sk.restore(saved.sketch);
      if (saved.view && isFinite(saved.view.k)) sk.view = saved.view;
      if (saved.el) { const eb = [...elsEl.children].find(b => b.dataset.el === saved.el); if (eb) { sk.el = saved.el; [...elsEl.children].forEach(x => x.classList.toggle('on', x === eb)); } }
      if (saved.tray && Array.isArray(saved.tray.a)) { tray.a = saved.tray.a.filter(x => EL[x]); tray.o = (saved.tray.o || []).slice(0, Math.max(0, tray.a.length - 1)); while (tray.o.length < tray.a.length - 1) tray.o.push(1); renderTray(); }
      chair.setState(saved.chair); rxn.setState(saved.rxn);
    } catch (e) { console.warn('Could not restore saved state', e); }
  }
  sk.draw(); renderLedger(); build3D();
  setTab(saved && saved.tab ? saved.tab : 'build');

  let lastSaved = '';
  const serialize = () => JSON.stringify({ tab, sketch: sk.snapshot(), view: sk.view, el: sk.el, tray: { a: tray.a, o: tray.o }, chair: chair.getState(), rxn: rxn.getState() });
  const save = () => { try { const s = serialize(); if (s !== lastSaved) { localStorage.setItem(STORE_KEY, s); lastSaved = s; } } catch (e) {} };
  setInterval(save, 500);
  window.addEventListener('beforeunload', save);
  document.addEventListener('visibilitychange', save);
})();
