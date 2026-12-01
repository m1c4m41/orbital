/* chair.js — cyclohexane studio: build substituents on a flat ring, flip the chair, see ax/eq, 1,3-diaxial strain, E2 anti-periplanar check */
(function (g) {
  const V3 = THREE.Vector3, { EL, bondLen, childDirs } = Chem;
  const H_ = { el: 'H' };
  const SUBS = {
    H: { label: 'H', A: 0, tree: H_ },
    CH3: { label: 'CH₃', A: 1.74, tree: { el: 'C', kids: [H_, H_, H_] } },
    OH: { label: 'OH', A: 0.87, tree: { el: 'O', kids: [H_] } },
    NH2: { label: 'NH₂', A: 1.2, tree: { el: 'N', kids: [H_, H_] } },
    F: { label: 'F', A: 0.25, tree: { el: 'F' } },
    Cl: { label: 'Cl', A: 0.53, tree: { el: 'Cl' } },
    Br: { label: 'Br', A: 0.48, tree: { el: 'Br' } },
    I: { label: 'I', A: 0.47, tree: { el: 'I' } },
    CN: { label: 'CN', A: 0.2, tree: { el: 'C', lin: true, kids: [{ el: 'N', o: 3 }] } },
    tBu: { label: 't-Bu', A: 4.9, tree: { el: 'C', kids: [{ el: 'C', kids: [H_, H_, H_] }, { el: 'C', kids: [H_, H_, H_] }, { el: 'C', kids: [H_, H_, H_] }] } },
  };
  const LGS = { Cl: 1, Br: 1, I: 1 };
  const HALF = 54.75 * Math.PI / 180;
  const RT = 0.593;

  /* ---------- topology for a given substituent assignment ---------- */
  function topology(subs) {
    const atoms = [], bonds = [], items = [], root = [];
    for (let i = 0; i < 6; i++) atoms.push({ el: 'C' });
    for (let i = 0; i < 6; i++) bonds.push({ a: i, b: (i + 1) % 6, o: 1 });
    for (let i = 0; i < 6; i++) {
      root[i] = {};
      ['up', 'down'].forEach(face => {
        const spec = SUBS[subs[i][face]] || SUBS.H;
        const add = (node, parent, kidNo, isRoot) => {
          const idx = atoms.length; atoms.push({ el: node.el, ring: i, face });
          bonds.push({ a: parent, b: idx, o: node.o || 1 });
          items.push({ idx, parent, node, kidNo, isRoot: !!isRoot, ring: i, face });
          if (isRoot) root[i][face] = idx;
          (node.kids || []).forEach((k, n) => add(k, idx, n, false));
        };
        add(spec.tree, i, 0, true);
      });
    }
    return { atoms, bonds, items, root };
  }

  function ringGeom(t) {
    const h = 0.25, bump = 0.55, w = [1, -.5, -.5, 1, -.5, -.5];
    const c = Math.cos(Math.PI * t), s = Math.sin(Math.PI * t);
    const z = [], bz = 1.54;
    for (let i = 0; i < 6; i++) z.push(h * (i % 2 ? -1 : 1) * c + bump * s * w[i]);
    let m = 0; for (let i = 0; i < 6; i++) { const d = z[(i + 1) % 6] - z[i]; m += d * d; } m /= 6;
    const rho = Math.sqrt(Math.max(1.0, bz * bz - m));
    const P = [];
    for (let i = 0; i < 6; i++) { const th = i * Math.PI / 3; P.push(new V3(rho * Math.cos(th), rho * Math.sin(th), z[i])); }
    return P;
  }

  // positions (Z-up) of all atoms of topology at flip parameter t. Also returns per-root exocyclic directions.
  function compute(top, t) {
    const P = ringGeom(t), pos = new Array(top.atoms.length), dirs = {};
    for (let i = 0; i < 6; i++) pos[i] = P[i];
    const faceDir = [];
    for (let i = 0; i < 6; i++) {
      const a = P[(i + 1) % 6].clone().sub(P[i]).normalize(), b = P[(i + 5) % 6].clone().sub(P[i]).normalize();
      const u = a.clone().add(b).negate().normalize(), n = new V3().crossVectors(a, b).normalize();
      faceDir[i] = {
        up: u.clone().multiplyScalar(Math.cos(HALF)).addScaledVector(n, Math.sin(HALF)),
        down: u.clone().multiplyScalar(Math.cos(HALF)).addScaledVector(n, -Math.sin(HALF)),
        a,
      };
    }
    const kidDirs = {}, dirTo = {};
    top.items.forEach(it => {
      let d;
      if (it.isRoot) d = faceDir[it.ring][it.face].clone();
      else d = kidDirs[it.parent][it.kidNo];
      dirTo[it.idx] = d;
      const parentEl = top.atoms[it.parent].el;
      pos[it.idx] = pos[it.parent].clone().addScaledVector(d, bondLen(parentEl, it.node.el, it.node.o || 1));
      const kids = it.node.kids || [];
      if (kids.length) {
        const ref = it.isRoot ? faceDir[it.ring].a : (kidDirs[it.parent] ? kidDirs[it.parent][(it.kidNo + 1) % kidDirs[it.parent].length] : null);
        kidDirs[it.idx] = childDirs(d.clone().negate(), kids.length, it.node.lin ? 'lin' : 'tet', ref);
      }
      if (it.isRoot) dirs[it.idx] = d.clone();
    });
    return { pos, rootDir: dirs };
  }

  function toView(p) { return p ? new V3(p.x, p.z, -p.y) : p; }

  function dihedral(p0, p1, p2, p3) {
    const b1 = p1.clone().sub(p0), b2 = p2.clone().sub(p1), b3 = p3.clone().sub(p2);
    const n1 = new V3().crossVectors(b1, b2), n2 = new V3().crossVectors(b2, b3);
    const m1 = new V3().crossVectors(n1, b2.clone().normalize());
    return Math.atan2(m1.dot(n2), n1.dot(n2)) * 180 / Math.PI;
  }

  /* axial for a *discrete* chair: s=0 chair A, 1 chair B */
  function isAxial(i, face, s) {
    const zUp = ((i % 2 === 0) ? 1 : -1) * (s === 0 ? 1 : -1) > 0;
    return (face === 'up') === zUp;
  }
  function confEnergy(subs, s) {
    let E = 0; const ax = [];
    for (let i = 0; i < 6; i++) ['up', 'down'].forEach(f => {
      const k = subs[i][f]; if (k === 'H') return;
      if (isAxial(i, f, s)) { E += SUBS[k].A; ax.push({ i, f, k }); }
    });
    let extra = 0;
    for (let x = 0; x < ax.length; x++) for (let y = x + 1; y < ax.length; y++) {
      const d = Math.min((ax[x].i - ax[y].i + 6) % 6, (ax[y].i - ax[x].i + 6) % 6);
      if (d === 2) extra += 0.55 * (SUBS[ax[x].k].A + SUBS[ax[y].k].A);
    }
    return { E: E + extra, base: E, extra, ax };
  }
  const smooth = x => 0.5 - 0.5 * Math.cos(Math.PI * Math.max(0, Math.min(1, x)));
  function ringE(t) {
    const pts = [[0, 0], [.25, 10.8], [.5, 5.5], [.75, 10.8], [1, 0]];
    for (let k = 0; k < 4; k++) if (t <= pts[k + 1][0] + 1e-9) {
      const u = smooth((t - pts[k][0]) / (pts[k + 1][0] - pts[k][0]));
      return pts[k][1] + (pts[k + 1][1] - pts[k][1]) * u;
    }
    return 0;
  }

  function init(panel, viewer) {
    const state = { subs: [], t: 0, target: null, anim: null, mode: 'single', style: 'bs', showAE: true, showDia: true, showLbl: false, loop: false };
    for (let i = 0; i < 6; i++) state.subs.push({ up: 'H', down: 'H' });
    state.subs[0].up = 'CH3';
    let top = topology(state.subs), modelKey = '';

    panel.innerHTML = `
      <div class="sec">
        <div class="sec-h"><span>1 · Build on the flat ring</span><span class="hint">click a ▲ / ▽ slot</span></div>
        <div class="ringEd" id="ringEd"><canvas id="ringCv" width="330" height="330"></canvas><div id="ringChips"></div><div id="ringPal" class="pal" hidden></div></div>
        <div class="legend">▲ = bold wedge (toward you / “up” face) &nbsp; ▽ = hashed (away / “down” face)</div>
      </div>
      <div class="sec">
        <div class="sec-h"><span>2 · Isomers</span><span class="hint">cis / trans presets</span></div>
        <div class="row"><label>Substituent X</label><select id="isoX"></select><button id="isoClear" class="ghost">Clear ring</button></div>
        <div class="grid3" id="isoBtns"></div>
        <div class="row tight demos"><span class="lab">E2 demos</span>
          <button class="chip" id="demoCis" title="cis-1-chloro-4-tert-butylcyclohexane (Cl axial in the stable chair → fast E2)">cis Cl / t-Bu</button><button class="chip" id="demoTrans" title="trans-1-chloro-4-tert-butylcyclohexane (Cl equatorial in the stable chair → slow E2)">trans Cl / t-Bu</button></div>
      </div>
      <div class="sec">
        <div class="sec-h"><span>3 · Ring flip</span></div>
        <div class="row"><button id="flipBtn" class="primary">⟳ Flip the chair</button>
          <label class="chk"><input type="checkbox" id="loopFlip"> loop</label>
          <select id="viewMode"><option value="single">one molecule</option><option value="dual">chair A | chair B</option></select></div>
        <input type="range" id="flipT" min="0" max="1000" value="0">
        <div class="conf" id="confName">Chair A</div>
        <svg id="eDiag" viewBox="0 0 330 120"></svg>
      </div>
      <div class="sec">
        <div class="sec-h"><span>4 · Show</span></div>
        <div class="checks">
          <label class="chk"><input type="checkbox" id="optAE" checked> <i class="dot ax"></i>axial / <i class="dot eq"></i>equatorial glow</label>
          <label class="chk"><input type="checkbox" id="optDia" checked> 1,3-diaxial contacts</label>
          <label class="chk"><input type="checkbox" id="optLbl"> ring labels C1–C6</label>
        </div>
      </div>
      <div class="sec">
        <div class="sec-h"><span>5 · Analysis</span></div>
        <div id="chairInfo" class="info"></div>
        <div class="row"><button id="e2Btn" class="accent">E2 anti-periplanar check</button></div>
        <div id="e2Out" class="info"></div>
      </div>`;
    const $ = id => panel.querySelector('#' + id);

    /* ---------- ring editor ---------- */
    const cv = $('ringCv'), cx = cv.getContext('2d'), CX = 165, CY = 165, R = 70;
    const vpos = i => { const a = (-90 - 60 * i) * Math.PI / 180; return { x: CX + R * Math.cos(a), y: CY + R * Math.sin(a), c: Math.cos(a), s: Math.sin(a) }; };
    function drawRing() {
      cx.clearRect(0, 0, 330, 330);
      cx.strokeStyle = THEME.c.ringLine; cx.lineWidth = 3; cx.lineJoin = 'round';
      cx.beginPath(); for (let i = 0; i < 6; i++) { const v = vpos(i); i ? cx.lineTo(v.x, v.y) : cx.moveTo(v.x, v.y); } cx.closePath(); cx.stroke();
      for (let i = 0; i < 6; i++) {
        const v = vpos(i);
        ['up', 'down'].forEach((f, fi) => {
          const k = state.subs[i][f]; const r1 = R + (fi ? 62 : 30);
          const x2 = CX + r1 * v.c * 1.0, y2 = CY + r1 * v.s;
          const nonH = k !== 'H';
          cx.strokeStyle = nonH ? THEME.c.ringOn : THEME.c.ringOff; cx.fillStyle = cx.strokeStyle;
          if (f === 'up') {
            const px = -v.s, py = v.c, w = nonH ? 5 : 2.5;
            cx.beginPath(); cx.moveTo(v.x, v.y); cx.lineTo(CX + (r1 - 12) * v.c + px * w, CY + (r1 - 12) * v.s + py * w); cx.lineTo(CX + (r1 - 12) * v.c - px * w, CY + (r1 - 12) * v.s - py * w); cx.closePath(); cx.fill();
          } else {
            cx.lineWidth = 2; cx.setLineDash([3, 3]); cx.beginPath(); cx.moveTo(v.x, v.y); cx.lineTo(CX + (r1 - 12) * v.c, CY + (r1 - 12) * v.s); cx.stroke(); cx.setLineDash([]);
          }
        });
        cx.fillStyle = THEME.c.ringLbl; cx.font = '700 11px system-ui'; cx.textAlign = 'center'; cx.textBaseline = 'middle';
        cx.fillText('C' + (i + 1), v.x - v.c * 0 - (v.c * 0), v.y + 0); // label placed on vertex
      }
    }
    const chipBox = $('ringChips'), pal = $('ringPal');
    let chips = [];
    function buildChips() {
      chipBox.innerHTML = ''; chips = [];
      for (let i = 0; i < 6; i++) {
        const v = vpos(i);
        ['up', 'down'].forEach((f, fi) => {
          const r1 = R + (fi ? 62 : 30);
          const b = document.createElement('button');
          b.className = 'rchip'; b.dataset.i = i; b.dataset.f = f;
          b.style.left = (CX + r1 * v.c) + 'px'; b.style.top = (CY + r1 * v.s) + 'px';
          b.onclick = (e) => { e.stopPropagation(); openPal(i, f, b); };
          chipBox.appendChild(b); chips.push(b);
        });
      }
    }
    function refreshChips() {
      chips.forEach(b => { const k = state.subs[+b.dataset.i][b.dataset.f]; b.textContent = (b.dataset.f === 'up' ? '▲ ' : '▽ ') + SUBS[k].label; b.classList.toggle('on', k !== 'H'); });
    }
    function openPal(i, f, btn) {
      pal.innerHTML = '';
      Object.keys(SUBS).forEach(k => {
        const b = document.createElement('button'); b.textContent = SUBS[k].label; b.className = state.subs[i][f] === k ? 'on' : '';
        b.onclick = () => { setSub(i, f, k); pal.hidden = true; }; pal.appendChild(b);
      });
      pal.hidden = false;
      const l = Math.min(330 - 150, Math.max(4, parseFloat(btn.style.left) - 70)), t = parseFloat(btn.style.top) + 16;
      pal.style.left = l + 'px'; pal.style.top = Math.min(330 - 70, t) + 'px';
    }
    document.addEventListener('click', e => { if (!pal.hidden && !pal.contains(e.target)) pal.hidden = true; });
    function setSub(i, f, k) {
      // a ring carbon can carry only one non-H group per face; keep as chosen
      state.subs[i][f] = k; rebuild();
    }

    /* ---------- presets ---------- */
    const isoX = $('isoX');
    ['CH3', 'OH', 'Cl', 'Br', 'F', 'tBu', 'NH2', 'CN'].forEach(k => { const o = document.createElement('option'); o.value = k; o.textContent = SUBS[k].label; isoX.appendChild(o); });
    const clearAll = () => state.subs.forEach(s => { s.up = 'H'; s.down = 'H'; });
    const PRE = [['cis-1,2', 1, 'up'], ['cis-1,3', 2, 'up'], ['cis-1,4', 3, 'up'], ['trans-1,2', 1, 'down'], ['trans-1,3', 2, 'down'], ['trans-1,4', 3, 'down']];
    PRE.forEach(([name, j, f]) => {
      const b = document.createElement('button'); b.className = 'chip'; b.textContent = name;
      b.onclick = () => { clearAll(); state.subs[0].up = isoX.value; state.subs[j][f] = isoX.value; rebuild(); };
      $('isoBtns').appendChild(b);
    });
    $('isoClear').onclick = () => { clearAll(); rebuild(); };
    $('demoCis').onclick = () => { clearAll(); state.subs[0].up = 'Cl'; state.subs[3].up = 'tBu'; rebuild(); };
    $('demoTrans').onclick = () => { clearAll(); state.subs[0].up = 'Cl'; state.subs[3].down = 'tBu'; rebuild(); };

    /* ---------- flipping ---------- */
    function flip() {
      const from = state.t, to = from < 0.5 ? 1 : 0;
      state.anim = { from, to, t0: performance.now(), dur: 2400 };
    }
    $('flipBtn').onclick = flip;
    $('loopFlip').onchange = e => { state.loop = e.target.checked; if (state.loop && !state.anim) flip(); };
    $('flipT').oninput = e => { state.anim = null; state.t = e.target.value / 1000; update(); };
    $('viewMode').onchange = e => { state.mode = e.target.value; modelKey = ''; update(true); };
    $('optAE').onchange = e => { state.showAE = e.target.checked; update(); };
    $('optDia').onchange = e => { state.showDia = e.target.checked; update(); };
    $('optLbl').onchange = e => { state.showLbl = e.target.checked; update(); };
    state.tick = () => {
      if (!state.active || !state.anim) return;
      const a = state.anim, u = Math.min(1, (performance.now() - a.t0) / a.dur);
      state.t = a.from + (a.to - a.from) * smooth(u);
      if (u >= 1) { state.t = a.to; state.anim = null; if (state.loop) setTimeout(() => { if (state.loop && state.active) flip(); }, 700); }
      $('flipT').value = Math.round(state.t * 1000);
      update();
    };
    viewer.tickers.push(state.tick);

    /* ---------- frame building ---------- */
    function rebuild() { top = topology(state.subs); modelKey = ''; refreshChips(); drawRing(); update(true); analysis(); }

    function update(fit) {
      if (!state.active) return;
      const dual = state.mode === 'dual';
      const key = state.mode + JSON.stringify(state.subs);
      const copies = dual ? 2 : 1, n = top.atoms.length;
      if (modelKey !== key) {
        const atoms = [], bonds = [];
        for (let c = 0; c < copies; c++) { top.atoms.forEach(a => atoms.push({ el: a.el })); top.bonds.forEach(b => bonds.push({ a: b.a + c * n, b: b.b + c * n })); }
        viewer.setModel({ atoms, bonds }); modelKey = key; fit = true;
      }
      const pos = [], bo = [], glow = {}, lines = [], tags = [];
      for (let c = 0; c < copies; c++) {
        const tt = dual ? c : state.t;
        const { pos: p, rootDir } = compute(top, tt);
        const off = dual ? (c ? 3.6 : -3.6) : 0;
        p.forEach(x => { const v = toView(x); v.x += off; pos.push(v); });
        top.bonds.forEach(b => bo.push(b.o));
        // ax / eq glow by actual geometry
        const near = tt < 0.18 || tt > 0.82;
        if (state.showAE && near) {
          Object.keys(rootDir).forEach(idx => { const d = rootDir[idx]; glow[+idx + c * n] = Math.abs(d.z) > 0.8 ? 0xff9a3c : 0x3fd68a; });
        }
        if (state.showDia && near) {
          const axRoots = [];
          for (let i = 0; i < 6; i++) ['up', 'down'].forEach(f => { const r = top.root[i][f]; if (Math.abs(rootDir[r].z) > 0.8) axRoots.push({ i, f, r, k: state.subs[i][f] }); });
          axRoots.forEach(A => { if (A.k === 'H') return;
            axRoots.forEach(B => { if (B === A) return; const d = Math.min((A.i - B.i + 6) % 6, (B.i - A.i + 6) % 6); if (d === 2 && A.f === B.f) {
              const pa = pos[A.r + c * n], pb = pos[B.r + c * n];
              if (A.i < B.i || B.k === 'H') lines.push({ a: pa, b: pb, color: 0xff4d4d, op: .95 }); } }); });
        }
        if (state.showLbl) for (let i = 0; i < 6; i++) { const q = pos[i + c * n]; tags.push({ p: q.clone().add(new V3(0, 0.42, 0)), text: 'C' + (i + 1), s: 0.5 }); }
        if (dual) tags.push({ p: new V3(off, -2.6, 0), text: c ? 'Chair B' : 'Chair A', s: 0.9 });
      }
      viewer.setFrame({ pos, bo, glow, lines, tags });
      if (fit) viewer.fit(pos, 1.0);
      // conformation text
      const t = state.t;
      $('confName').textContent = dual ? 'Chair A  ⇄  Chair B (drag the slider to scrub the flip in the single view)' :
        t < 0.04 ? 'Chair A' : t > 0.96 ? 'Chair B' : t < 0.35 || t > 0.65 ? 'Half-chair (≈10.8 kcal/mol — the barrier)' : 'Boat / twist-boat (≈5.5 kcal/mol — a shallow intermediate)';
      drawDiagram();
    }

    function energies() { return [confEnergy(state.subs, 0), confEnergy(state.subs, 1)]; }
    function totalE(t, eA, eB) { return ringE(t) + eA * (1 - smooth(t)) + eB * smooth(t); }
    function drawDiagram() {
      const [a, b] = energies(); const svg = $('eDiag');
      let mx = 12; for (let k = 0; k <= 100; k++) mx = Math.max(mx, totalE(k / 100, a.E, b.E));
      mx += 1.5;
      const X = t => 14 + t * 302, Y = e => 104 - (e / mx) * 90;
      let d = ''; for (let k = 0; k <= 100; k++) { const t = k / 100; d += (k ? 'L' : 'M') + X(t).toFixed(1) + ',' + Y(totalE(t, a.E, b.E)).toFixed(1); }
      const cur = totalE(state.t, a.E, b.E);
      svg.innerHTML = `<path d="${d}" fill="none" style="stroke:var(--accent);filter:drop-shadow(0 0 4px var(--glow))" stroke-width="2.4"/>
        <line x1="10" y1="${Y(0)}" x2="320" y2="${Y(0)}" style="stroke:var(--line)"/>
        <circle cx="${X(0)}" cy="${Y(a.E)}" r="4" style="fill:var(--accent-2)"/><circle cx="${X(1)}" cy="${Y(b.E)}" r="4" style="fill:var(--accent-2)"/>
        <text x="${X(0) + 6}" y="${Y(a.E) - 7}" class="dg">A ${a.E.toFixed(1)}</text><text x="${X(1) - 6}" y="${Y(b.E) - 7}" class="dg" text-anchor="end">B ${b.E.toFixed(1)}</text>
        <circle cx="${X(state.t)}" cy="${Y(cur)}" r="6" style="fill:var(--amber);stroke:var(--panel)" stroke-width="2.5"/>
        <text x="165" y="116" class="dg" text-anchor="middle">relative energy (kcal/mol, approx.) along the ring flip</text>`;
    }

    /* ---------- analysis ---------- */
    function describeAxEq(s) {
      const out = [];
      for (let i = 0; i < 6; i++) ['up', 'down'].forEach(f => {
        const k = state.subs[i][f]; if (k === 'H') return;
        out.push(`${SUBS[k].label} on C${i + 1}: <b class="${isAxial(i, f, s) ? 'axc' : 'eqc'}">${isAxial(i, f, s) ? 'axial' : 'equatorial'}</b>`);
      });
      return out;
    }
    function relations() {
      const L = [];
      const xs = []; for (let i = 0; i < 6; i++) ['up', 'down'].forEach(f => { if (state.subs[i][f] !== 'H') xs.push({ i, f, k: state.subs[i][f] }); });
      for (let x = 0; x < xs.length; x++) for (let y = x + 1; y < xs.length; y++) {
        const d = Math.min((xs[y].i - xs[x].i + 6) % 6, (xs[x].i - xs[y].i + 6) % 6) + 1;
        const same = xs[x].f === xs[y].f;
        L.push(`C${xs[x].i + 1} ${SUBS[xs[x].k].label} / C${xs[y].i + 1} ${SUBS[xs[y].k].label}: <b>${same ? 'cis' : 'trans'}-1,${d}</b>`);
      }
      return L;
    }
    function analysis() {
      const [a, b] = energies(); const dE = b.E - a.E;
      const K = Math.exp(-dE / RT), pB = K / (1 + K) * 100, pA = 100 - pB;
      const stable = Math.abs(dE) < 0.05 ? 'The two chairs are equal in energy.' : dE < 0 ? 'Chair B is more stable.' : 'Chair A is more stable.';
      const mk = (name, c, s, p) => `<div class="cc"><b>${name}</b> · ${c.E.toFixed(2)} kcal/mol · ${p.toFixed(1)}%<br>${describeAxEq(s).join(' · ') || 'no substituents (all H)'}${c.extra > 0 ? `<br><span class="warn">+${c.extra.toFixed(1)} extra syn-diaxial strain</span>` : ''}</div>`;
      const rel = relations();
      $('chairInfo').innerHTML = mk('Chair A', a, 0, pA) + mk('Chair B', b, 1, pB) +
        `<div class="res">ΔE = ${Math.abs(dE).toFixed(2)} kcal/mol → ${stable} <span class="dim">(K = ${K < 1 ? K.toFixed(3) : K.toFixed(1)} at 298 K)</span></div>` +
        (rel.length ? `<div class="rel">${rel.join('<br>')}</div>` : '') +
        `<div class="dim small">Energies = sum of A-values for axial groups (+ estimate for syn-diaxial pairs). Rough, but great for ranking chairs.</div>`;
      $('e2Out').innerHTML = '';
    }

    $('e2Btn').onclick = () => {
      const lgs = []; for (let i = 0; i < 6; i++) ['up', 'down'].forEach(f => { if (LGS[state.subs[i][f]]) lgs.push({ i, f, k: state.subs[i][f] }); });
      const out = $('e2Out');
      if (!lgs.length) { out.innerHTML = '<div class="warn">Add a leaving group first (Cl, Br or I) — e.g. use the two E2 demo buttons.</div>'; return; }
      const [ea, eb] = energies(); const K = Math.exp(-(eb.E - ea.E) / RT), pB = K / (1 + K), pA = 1 - pB;
      let html = '<div class="rel">';
      const hits = [];
      lgs.forEach(L => {
        [0, 1].forEach(s => {
          const { pos } = compute(top, s);
          const X = pos[top.root[L.i][L.f]];
          const antiHs = [];
          [(L.i + 1) % 6, (L.i + 5) % 6].forEach(j => ['up', 'down'].forEach(f => {
            if (state.subs[j][f] !== 'H') return;
            const Hh = pos[top.root[j][f]]; const dih = dihedral(X, pos[L.i], pos[j], Hh);
            if (Math.abs(dih) > 150) antiHs.push({ j, f, dih });
          }));
          hits.push({ L, s, antiHs });
          html += `<div class="cc"><b>${L.k} on C${L.i + 1}, Chair ${s ? 'B' : 'A'}</b> (${isAxial(L.i, L.f, s) ? '<span class="axc">axial</span>' : '<span class="eqc">equatorial</span>'}, ${((s ? pB : pA) * 100).toFixed(1)}% of molecules)<br>` +
            (antiHs.length ? `anti-periplanar H on ${antiHs.map(h => 'C' + (h.j + 1)).join(' and ')} (dihedral ≈ 180°) → <b class="ok">E2 can occur</b>` : `no H anti to the ${L.k} (only gauche) → <b class="bad">E2 blocked in this chair</b>`) + '</div>';
        });
      });
      const L0 = lgs[0], good = hits.filter(h => h.L === L0 && h.antiHs.length), pr = good.reduce((sum, h) => sum + (h.s ? pB : pA), 0);
      html += `<div class="res"><b>${pr > 0.5 ? 'Fast E2' : pr > 0.02 ? 'Slow E2' : 'Practically no E2'}</b>: ${pr > 0.5 ? '' : 'only '}<b>${(pr * 100).toFixed(pr < 0.01 ? 4 : 1)}%</b> of the molecules are in a chair that puts ${L0.k} axial with an axial H anti on the neighbour. A cyclohexane E2 needs a <b>trans-diaxial</b> arrangement — flip the ring to get it.</div></div>`;
      out.innerHTML = html;
      // highlight anti H's in the 3D view of the single mode at the better chair
      state.hl = hits.filter(h => h.antiHs.length);
    };

    state.setActive = (on) => { state.active = on; if (on) { modelKey = ''; update(true); } };
    state.rebuild = rebuild; state.redraw = drawRing;
    state.getState = () => ({ subs: state.subs, mode: state.mode });
    state.setState = o => {
      if (o && Array.isArray(o.subs) && o.subs.length === 6) o.subs.forEach((s, i) => { if (SUBS[s.up]) state.subs[i].up = s.up; if (SUBS[s.down]) state.subs[i].down = s.down; });
      if (o && (o.mode === 'single' || o.mode === 'dual')) { state.mode = o.mode; $('viewMode').value = o.mode; }
      top = topology(state.subs); modelKey = ''; refreshChips(); drawRing(); analysis();
    };
    buildChips(); refreshChips(); drawRing(); analysis();
    return state;
  }

  g.Chair = { init, SUBS };
})(window);
