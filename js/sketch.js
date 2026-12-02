/* sketch.js — 2D structure sketcher (left side of Build tab) */
(function (g) {
  const { EL } = Chem;
  const BL_PX = 46;
  const ORG = ['C', 'H', 'N', 'O', 'F', 'Cl', 'Br', 'I', 'S'];

  function effValence(a) {
    const c = a.charge || 0, v = EL[a.el].v;
    if (a.el === 'C') return v - Math.abs(c);
    if (a.el === 'H') return v - Math.abs(c);
    return v + c; // N,O,S,halogens: more bonds when +, fewer when −
  }

  /* ---------- what can exist in real life ---------- */
  const NAME = { H: 'Hydrogen', C: 'Carbon', N: 'Nitrogen', O: 'Oxygen', F: 'Fluorine', Cl: 'Chlorine', Br: 'Bromine', I: 'Iodine', S: 'Sulfur' };
  const HINT = {
    H: 'Hydrogen forms only 1 bond.',
    C: 'Carbon forms at most 4 bonds (3 as a carbocation or carbanion).',
    N: 'Nitrogen forms 3 bonds (4 only as N⁺, like ammonium).',
    O: 'Oxygen forms 2 bonds (3 only as O⁺, like oxonium).',
    F: 'Fluorine forms only 1 bond.',
    Cl: 'Chlorine forms 1 bond (2 only as the rare halonium Cl⁺).',
    Br: 'Bromine forms 1 bond (2 only as a bromonium ion Br⁺).',
    I: 'Iodine forms 1 bond (2 only as an iodonium ion I⁺).',
    S: 'Sulfur forms at most 6 bonds (sulfoxides and sulfones are fine).',
  };
  // most bonds an atom can have at a given formal charge
  function maxBonds(el, c) {
    if (el === 'H' || el === 'F') return c === 0 ? 1 : 0;
    if (el === 'C') return 4 - Math.abs(c);
    if (el === 'N') return 3 + c;
    if (el === 'O') return 2 + c;
    if (el === 'S') return c < 0 ? 1 : 6;
    return 1 + c;            // Cl, Br, I
  }
  function chargeOk(el, c) { return el === 'F' ? (c >= -1 && c <= 0) : (c >= -1 && c <= 1); }
  const AUTO_PLUS = { N: 1, O: 1, Cl: 1, Br: 1, I: 1 };   // gain a + automatically when one bond over their neutral valence

  class Sketch {
    constructor(canvas, hooks) {
      this.cv = canvas; this.ctx = canvas.getContext('2d');
      this.hooks = hooks || {};
      this.atoms = []; this.bonds = []; this.nextId = 1; this.view = { x: 0, y: 0, k: 1 }; this.space = false; this.sel = null;
      this.tool = 'bond'; this.order = 1; this.el = 'C'; this.ring = 6;
      this.undoStack = []; this.log = [];
      this.drag = null; this.hover = null; this.mouse = { x: 0, y: 0 };
      this._bind(); this.resize();
      new ResizeObserver(() => this.resize()).observe(canvas.parentElement);
    }
    resize() {
      const p = this.cv.parentElement, dpr = window.devicePixelRatio || 1;
      const w = p.clientWidth, h = p.clientHeight;
      this.W = w; this.H = h;
      this.cv.width = w * dpr; this.cv.height = h * dpr;
      this.cv.style.width = w + 'px'; this.cv.style.height = h + 'px';
      this.ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      this.draw();
    }
    /* ---------- model ops ---------- */
    snapshot() { return JSON.stringify({ a: this.atoms.map(a => ({ id: a.id, el: a.el, x: a.x, y: a.y, charge: a.charge, auto: a.auto ? 1 : 0 })), b: this.bonds.map(b => ({ a: b.a.id, b: b.b.id, o: b.o, st: b.st || 0 })), n: this.nextId }); }
    restore(s) {
      const o = JSON.parse(s); const map = {};
      this.atoms = o.a.map(a => (map[a.id] = { ...a }));
      this.bonds = o.b.map(b => ({ a: map[b.a], b: map[b.b], o: b.o, st: b.st || 0 }));
      this.nextId = o.n;
    }
    push() { this.undoStack.push(this.snapshot()); if (this.undoStack.length > 80) this.undoStack.shift(); }
    undo() { if (!this.undoStack.length) return; this.restore(this.undoStack.pop()); this.changed('Undo'); }
    clear() { this.push(); this.atoms = []; this.bonds = []; this.log = []; this.view = { x: 0, y: 0, k: 1 }; this.changed('Cleared'); }
    addAtom(el, x, y) { const a = { id: this.nextId++, el, x, y, charge: 0 }; this.atoms.push(a); return a; }
    bondBetween(a, b) { return this.bonds.find(k => (k.a === a && k.b === b) || (k.a === b && k.b === a)); }
    bondsOf(a) { return this.bonds.filter(k => k.a === a || k.b === a); }
    nbrs(a) { return this.bondsOf(a).map(k => k.a === a ? k.b : k.a); }
    bondSum(a) { return this.bondsOf(a).reduce((s, k) => s + k.o, 0); }
    hCount(a) { return Math.max(0, effValence(a) - this.bondSum(a)); }
    hyper(a) { return this.bondSum(a) > effValence(a) + 1e-6 && a.el !== 'S'; }
    label(a) { return a.el + (a.charge ? (a.charge > 0 ? '+' : '−') : ''); }
    // can atom `a` carry `sum` bonds? (neutral, or by turning into N⁺ / O⁺ / X⁺, which autoCharge then does)
    fitsSum(a, sum) {
      const c = a.charge;
      if (sum <= maxBonds(a.el, c)) return true;
      return !!AUTO_PLUS[a.el] && c === 0 && sum <= maxBonds(a.el, 1);
    }
    okAdd(a, b, add) {
      for (const x of [a, b]) if (!this.fitsSum(x, this.bondSum(x) + add)) { this.reject(HINT[x.el], [x]); return false; }
      return true;
    }
    canConnect(a, b) { return this.fitsSum(a, this.bondSum(a) + this.order) && this.fitsSum(b, this.bondSum(b) + this.order); }
    reject(msg, atoms) {
      this.flash = atoms || null; this.draw();
      clearTimeout(this._ft); this._ft = setTimeout(() => { this.flash = null; this.draw(); }, 800);
      this.hooks.onReject && this.hooks.onReject(msg);
    }
    rollback() { if (this.undoStack.length) this.restore(this.undoStack.pop()); this.sel = null; this.changed(); }
    cycleOrder(b) {
      const no = b.o % 3 + 1;
      if (no > b.o && !this.okAdd(b.a, b.b, no - b.o)) return false;
      this.push(); b.o = no; this.sel = { type: 'bond', ref: b }; this.changed('Bond order → ' + no); return true;
    }
    addBond(a, b, o) {
      if (a === b) return null;
      const ex = this.bondBetween(a, b);
      const stT = this.stereoTool();
      if (ex) {
        if (stT) { this.setStereo(ex, a, stT); return ex; }
        const no = ex.o % 3 + 1; if (no > ex.o && !this.okAdd(a, b, no - ex.o)) return null;
        ex.o = no; this.changed('Bond order → ' + ex.o); return ex;
      }
      const ord = o || this.order;
      if (!this.okAdd(a, b, ord)) return null;
      const nb = { a, b, o: ord, st: stT }; this.bonds.push(nb);
      // "+ follows": a lone-pair donor bonding to a cation neutralises both
      let note = 'Bond added ' + a.el + '–' + b.el;
      const donor = x => (EL[x.el].lp || x.charge < 0) && x.el !== 'H';
      const tryDon = (d, c) => {
        if (c.charge > 0 && d.charge <= 0 && donor(d) && c.el === 'C') {
          d.charge += 1; c.charge -= 1;
          return ' — ' + d.el + ' shares its lone pair with the cationic C: C+ → neutral' + (d.charge > 0 ? ', ' + d.el + ' becomes +' : ', its − is used up');
        }
        return '';
      };
      note += tryDon(a, b) || tryDon(b, a);
      if (stT) note += ' (' + (stT > 0 ? 'wedge: toward you' : 'dash: away from you') + ')';
      this.changed(note);
      return nb;
    }
    stereoTool() { return this.tool === 'wedge' ? 1 : this.tool === 'dash' ? -1 : 0; }
    setStereo(bond, from, st) {
      // narrow end of the wedge sits on `from` (the stereocentre)
      if (bond.st === st && bond.a === from) { bond.st = 0; this.changed('Stereo bond cleared'); return; }
      if (bond.b === from) { const t = bond.a; bond.a = bond.b; bond.b = t; }
      bond.st = st; this.changed((st > 0 ? 'Wedge' : 'Dash') + ' bond from ' + bond.a.el + ' — fixes the 3D handedness');
    }
    removeAtom(a) {
      this.bonds = this.bonds.filter(k => k.a !== a && k.b !== a);
      this.atoms = this.atoms.filter(x => x !== a);
    }
    heterolysis(bond) {
      const { a, b } = bond;
      const ea = EL[a.el].en, eb = EL[b.el].en;
      let neg, pos;
      if (Math.abs(ea - eb) > 0.05) { neg = ea > eb ? a : b; pos = neg === a ? b : a; }
      else { const na = this.nbrs(a).length, nb = this.nbrs(b).length; pos = na >= nb ? a : b; neg = pos === a ? b : a; }
      if (!chargeOk(neg.el, neg.charge - 1) || !chargeOk(pos.el, pos.charge + 1)) {
        this.reject('Breaking this bond would give ' + (!chargeOk(neg.el, neg.charge - 1) ? NAME[neg.el] + ' a second negative charge' : NAME[pos.el] + ' a second positive charge') + ', which real atoms here can’t hold.', [neg, pos]);
        return false;
      }
      bond.o -= 1;
      if (bond.o <= 0) this.bonds = this.bonds.filter(k => k !== bond);
      neg.charge -= 1; pos.charge += 1;
      this.changed('Heterolysis: ' + neg.el + ' keeps the electron pair → −, ' + pos.el + ' loses it → +');
      return true;
    }
    placeRing(n, cx, cy, aromatic) {
      const R = BL_PX / (2 * Math.sin(Math.PI / n));
      const as = [];
      for (let i = 0; i < n; i++) { const t = -Math.PI / 2 + i * 2 * Math.PI / n; as.push(this.addAtom('C', cx + R * Math.cos(t), cy + R * Math.sin(t))); }
      as.forEach((a, i) => this.bonds.push({ a, b: as[(i + 1) % n], o: aromatic && i % 2 === 0 ? 2 : 1 }));
      return as;
    }
    outward(a, L) { // direction pointing away from existing neighbours
      const ns = this.nbrs(a);
      if (!ns.length) return { x: a.x + L, y: a.y };
      if (ns.length === 1) {
        const n = ns[0], base = Math.atan2(a.y - n.y, a.x - n.x);
        const others = this.nbrs(n).filter(x => x !== a);
        let s = 1;
        if (others.length) { const m = others[0]; const cr = (a.x - n.x) * (m.y - n.y) - (a.y - n.y) * (m.x - n.x); s = cr > 0 ? 1 : -1; }
        const ang = base - s * Math.PI / 3;
        return { x: a.x + L * Math.cos(ang), y: a.y + L * Math.sin(ang) };
      }
      const angs = ns.map(n => Math.atan2(n.y - a.y, n.x - a.x)).sort((p, q) => p - q);
      let best = 0, mid = 0;
      for (let i = 0; i < angs.length; i++) {
        const nx = i + 1 < angs.length ? angs[i + 1] : angs[0] + Math.PI * 2;
        const gap = nx - angs[i];
        if (gap > best) { best = gap; mid = angs[i] + gap / 2; }
      }
      return { x: a.x + L * Math.cos(mid), y: a.y + L * Math.sin(mid) };
    }
    loadExample(name) {
      this.push(); this.atoms = []; this.bonds = []; this.log = [];
      this.view = { x: 0, y: 0, k: 1 };
      const cx = this.W / 2, cy = this.H / 2;
      const chain = (smi) => {
        const G = Chem.parseSmiles(smi, { noH: true });
        const pos = new Array(G.atoms.length);
        pos[0] = { x: 0, y: 0, dir: 0 };
        const kids = (i, p) => G.adj[i].map(e => e.j).filter(j => j !== p);
        const walk = (i, p, dir, depth) => {
          const ks = kids(i, p); const k = ks.length;
          let angs;
          if (p === -1) angs = ks.map((_, q) => 2 * Math.PI * q / Math.max(1, k) - Math.PI / 6);
          else if (k === 1) angs = [dir + (depth % 2 ? 1 : -1) * Math.PI / 3];
          else if (k === 2) angs = [dir + Math.PI / 3, dir - Math.PI / 3];
          else angs = [dir + Math.PI / 2, dir, dir - Math.PI / 2];
          ks.forEach((j, q) => { pos[j] = { x: pos[i].x + BL_PX * Math.cos(angs[q]), y: pos[i].y + BL_PX * Math.sin(angs[q]) }; walk(j, i, angs[q], depth + 1); });
        };
        walk(0, -1, 0, 0);
        const xs = pos.map(p => p.x), ys = pos.map(p => p.y);
        const ox = cx - (Math.min(...xs) + Math.max(...xs)) / 2, oy = cy - (Math.min(...ys) + Math.max(...ys)) / 2;
        const as = G.atoms.map((a, i) => this.addAtom(a.el, pos[i].x + ox, pos[i].y + oy));
        G.bonds.forEach(b => this.bonds.push({ a: as[b.a], b: as[b.b], o: b.o }));
      };
      const ringSub = (n, aromatic, subs) => {
        const as = this.placeRing(n, cx, cy, aromatic);
        (subs || []).forEach(([idx, el]) => { const a = as[idx]; const p = this.outward(a, BL_PX); const s = this.addAtom(el, p.x, p.y); this.bonds.push({ a, b: s, o: 1 }); });
      };
      switch (name) {
        case 'ethanol': chain('CCO'); break;
        case 'tbubr': chain('CC(C)(C)Br'); break;
        case 'ipbr': chain('CC(C)Br'); break;
        case 'butene': chain('CC=CC'); break;
        case 'acetic': chain('CC(=O)O'); break;
        case 'butyne': chain('CC#CC'); break;
        case 'cyclohexane': ringSub(6, false); break;
        case 'mecyc': ringSub(6, false, [[0, 'C']]); break;
        case 'benzene': ringSub(6, true); break;
        case 'toluene': ringSub(6, true, [[0, 'C']]); break;
        case 'cyclopentane': ringSub(5, false); break;
        case 'cation': chain('CC(C)(C)Br'); break;
        case 'sbrbu': case 'alanine': {
          chain(name === 'sbrbu' ? 'CCC(C)Br' : 'CC(N)C(=O)O');
          const bd = this.bonds.find(k => k.a.el === (name === 'sbrbu' ? 'Br' : 'N') || k.b.el === (name === 'sbrbu' ? 'Br' : 'N'));
          if (bd) { if (bd.a.el !== 'C') { const t = bd.a; bd.a = bd.b; bd.b = t; } bd.st = 1; }
          break; }
      }
      this.changed('Loaded example');
    }
    // end point of a dragged bond: exactly as long as you dragged it; the angle clicks onto 30° steps when you are close to one
    endPoint(from, p) {
      let ang = Math.atan2(p.y - from.y, p.x - from.x), len = Math.max(26, Math.hypot(p.x - from.x, p.y - from.y));
      const step = Math.PI / 6, snapped = Math.round(ang / step) * step;
      if (Math.abs(ang - snapped) < 0.12) ang = snapped;
      return { x: from.x + len * Math.cos(ang), y: from.y + len * Math.sin(ang) };
    }
    // while dragging atom `a`: which atom would it connect to if released now? (nearby atom, or the closer end of a nearby bond)
    findSnap(a) {
      const k = this.view.k; let best = null, bd = 26 / k;
      this.atoms.forEach(o => { if (o === a || this.bondBetween(a, o) || !this.canConnect(a, o)) return; const d = Math.hypot(o.x - a.x, o.y - a.y); if (d < bd) { bd = d; best = o; } });
      if (best) return best;
      let hit = null, hd = 16 / k;
      this.bonds.forEach(b => {
        if (b.a === a || b.b === a) return;
        const dx = b.b.x - b.a.x, dy = b.b.y - b.a.y, L2 = dx * dx + dy * dy || 1;
        const t = Math.max(0, Math.min(1, ((a.x - b.a.x) * dx + (a.y - b.a.y) * dy) / L2));
        const d = Math.hypot(a.x - (b.a.x + t * dx), a.y - (b.a.y + t * dy));
        if (d < hd) { hd = d; hit = t < 0.5 ? b.a : b.b; }
      });
      return hit && !this.bondBetween(a, hit) && this.canConnect(a, hit) ? hit : null;
    }
    /* ---------- selection / delete / quick-extend ---------- */
    selValid() {
      const sl = this.sel; if (!sl) return null;
      if (sl.type === 'atom' ? !this.atoms.includes(sl.ref) : !this.bonds.includes(sl.ref)) this.sel = null;
      return this.sel;
    }
    deleteSelected() {
      const sl = this.selValid(); if (!sl) return false;
      this.push();
      if (sl.type === 'atom') { this.removeAtom(sl.ref); this.sel = null; this.changed('Atom deleted'); }
      else { this.bonds = this.bonds.filter(k => k !== sl.ref); this.sel = null; this.changed('Bond deleted (hydrogens refill the open valence)'); }
      return true;
    }
    extendFrom(a, el, order) {
      this.push();
      const o = this.outward(a, BL_PX), nx = this.addAtom(el, o.x, o.y);
      const keep = this.tool; this.tool = 'bond'; const bnd = this.addBond(a, nx, order || this.order); this.tool = keep;
      if (!bnd) { this.rollback(); return; }
      this.sel = { type: 'atom', ref: nx }; this.draw();
    }
    // layout of a small acyclic SMILES fragment, root at (0,0)
    fragmentLayout(smi) {
      const G = Chem.parseSmiles(smi, { noH: true }), pos = new Array(G.atoms.length);
      pos[0] = { x: 0, y: 0 };
      const walk = (i, p, dir, depth) => {
        const ks = G.adj[i].map(e => e.j).filter(j => j !== p), k = ks.length;
        let angs;
        if (p === -1) angs = ks.map((_, q) => -Math.PI / 6 + 2 * Math.PI * q / Math.max(1, k) * (k > 1 ? 0.5 : 0));
        else if (k === 1) angs = [dir + (depth % 2 ? 1 : -1) * Math.PI / 3];
        else if (k === 2) angs = [dir + Math.PI / 3, dir - Math.PI / 3];
        else angs = [dir + Math.PI / 2, dir, dir - Math.PI / 2];
        ks.forEach((j, q) => { pos[j] = { x: pos[i].x + BL_PX * Math.cos(angs[q]), y: pos[i].y + BL_PX * Math.sin(angs[q]) }; walk(j, i, angs[q], depth + 1); });
      };
      walk(0, -1, 0, 0);
      return { G, pos };
    }
    // drop an element or a chain fragment on the canvas (or onto an existing atom)
    dropItem(item, p) {
      const target = this.atomAt(p, 16);
      this.push();
      if (item.startsWith('el:')) {
        const el = item.slice(3);
        if (target) {
          const probe = { el, charge: target.charge };
          if (!chargeOk(el, target.charge) || !this.fitsSum(probe, this.bondSum(target))) { this.undoStack.pop(); this.reject(HINT[el] + ' This atom already has ' + this.bondSum(target) + ' bond' + (this.bondSum(target) === 1 ? '' : 's') + '.', [target]); return; }
          target.el = el; this.changed('Atom → ' + el);
        } else { this.addAtom(el, p.x, p.y); this.changed('Atom added'); }
        return;
      }
      let G, pos;
      if (item.startsWith('chain:')) {
        const c = JSON.parse(item.slice(6));
        G = { atoms: c.a.map(el => ({ el })), bonds: c.a.slice(1).map((_, i) => ({ a: i, b: i + 1, o: c.o[i] || 1 })) };
        pos = c.a.map((_, i) => ({ x: i * BL_PX * 0.866, y: (i % 2 ? 1 : 0) * BL_PX * 0.5 }));
      } else ({ G, pos } = this.fragmentLayout(item.slice(5)));
      // every atom in the chain must be able to hold the bonds it is given (e.g. no H or F in the middle of a chain)
      for (let i = 0; i < G.atoms.length; i++) {
        const sum = G.bonds.reduce((t, b) => t + (b.a === i || b.b === i ? b.o : 0), 0) + (target && i === 0 ? 1 : 0);
        if (!this.fitsSum({ el: G.atoms[i].el, charge: 0 }, sum)) { this.undoStack.pop(); this.reject(HINT[G.atoms[i].el], target && i === 0 ? [target] : null); return; }
      }
      if (target && !this.fitsSum(target, this.bondSum(target) + 1)) { this.undoStack.pop(); this.reject(HINT[target.el], [target]); return; }
      let theta = 0, ox = p.x, oy = p.y;
      if (target) { const o = this.outward(target, BL_PX); theta = Math.atan2(o.y - target.y, o.x - target.x); ox = o.x; oy = o.y; }
      const ct = Math.cos(theta), st = Math.sin(theta);
      const as = G.atoms.map((a, i) => this.addAtom(a.el, ox + pos[i].x * ct - pos[i].y * st, oy + pos[i].x * st + pos[i].y * ct));
      G.bonds.forEach(b => this.bonds.push({ a: as[b.a], b: as[b.b], o: b.o, st: 0 }));
      if (target) this.bonds.push({ a: target, b: as[0], o: 1, st: 0 });
      this.changed(target ? 'Chain attached' : 'Chain added');
    }
    /* ---------- graph export (explicit hydrogens) ---------- */
    toGraph() {
      const atoms = [], bonds = [], pos2d = [], idx = new Map();
      this.atoms.forEach(a => { idx.set(a, atoms.length); atoms.push({ el: a.el, charge: a.charge, lp: EL[a.el].lp || a.charge < 0, src: a }); pos2d.push({ x: a.x * (1.54 / BL_PX), y: -a.y * (1.54 / BL_PX) }); });
      this.bonds.forEach(b => bonds.push({ a: idx.get(b.a), b: idx.get(b.b), o: b.o, st: b.st || 0 }));
      const n0 = atoms.length;
      for (let i = 0; i < n0; i++) {
        const h = this.hCount(this.atoms[i]);
        for (let k = 0; k < h; k++) { atoms.push({ el: 'H', charge: 0, lp: false }); pos2d.push(null); bonds.push({ a: i, b: atoms.length - 1, o: 1 }); }
      }
      const G = { atoms, bonds }; Chem.buildAdj(G);
      // stereo hints: z offsets for wedge/dash substituents, centres with desired handedness
      const hintZ = [], hDir = {}, centers = [], cset = new Set();
      bonds.forEach(b => { if (b.st && b.a < n0 && b.b < n0) { hintZ[b.b] = (hintZ[b.b] || 0) + b.st * 0.9; hintZ[b.a] = hintZ[b.a] || 0; cset.add(b.a); hDir[b.a] = (hDir[b.a] || 0) - b.st; } });
      cset.forEach(c => {
        const nb = G.adj[c].map(e => e.j).filter(j => j < n0);
        if (nb.length < 3) return;
        const o = new THREE.Vector3(pos2d[c].x, pos2d[c].y, 0);
        const q = j => new THREE.Vector3(pos2d[j].x, pos2d[j].y, hintZ[j] || 0).sub(o);
        const v = q(nb[0]).dot(new THREE.Vector3().crossVectors(q(nb[1]), q(nb[2])));
        if (Math.abs(v) > 1e-3) centers.push({ c, n: nb.slice(0, 3), want: Math.sign(v) });
      });
      Object.keys(hDir).forEach(k => { hDir[k] = Math.sign(hDir[k]) || undefined; });
      return { G, pos2d, nHeavy: n0, stereo: { hintZ, hDir, centers }, hasStereo: centers.length > 0 };
    }
    ledger() {
      const items = []; let net = 0;
      this.atoms.forEach((a, i) => { if (a.charge) { items.push(a.el + (this.atoms.indexOf(a) + 1) + ' ' + (a.charge > 0 ? '+' : '−') + (Math.abs(a.charge) > 1 ? Math.abs(a.charge) : '')); net += a.charge; } });
      return { items, net };
    }
    // automatic formal charges: an N/O/S/halogen with more bonds than its neutral valence becomes +;
    // when the extra bond goes away again the automatic charge is removed
    autoCharge() {
      const notes = [];
      this.atoms.forEach(a => {
        if (!EL[a.el].lp || a.el === 'H') return;
        const v = EL[a.el].v, bs = this.bondSum(a);
        if (a.el === 'S' && a.auto && a.charge > 0 && bs >= 4) { a.charge = 0; a.auto = false; notes.push('S with ' + bs + ' bonds is neutral (sulfoxide / sulfone type) (auto)'); return; }
        if (a.el === 'S' ? (bs === 3 && a.charge === 0) : bs > v + a.charge + 1e-6) {
          const nc = 1;
          if (nc > a.charge) { a.charge = nc; a.auto = true; notes.push(a.el + ' now has ' + bs + ' bonds → + (auto)'); }
        } else if (a.auto && a.charge > 0 && bs < v + a.charge - 1e-6) {
          a.charge = Math.max(0, Math.round(bs - v)); if (a.charge <= 0) a.auto = false;
          notes.push(a.el + ' back to normal valence → charge removed (auto)');
        }
      });
      return notes;
    }
    changed(note) {
      const an = this.autoCharge(); if (an.length) note = (note ? note + ' · ' : '') + an.join(' · ');
      if (note) { this.log.unshift(note); this.log = this.log.slice(0, 40); }
      this.draw();
      this.hooks.onChange && this.hooks.onChange(note);
    }
    /* ---------- interaction ---------- */
    scr(e) { const r = this.cv.getBoundingClientRect(); return { x: e.clientX - r.left, y: e.clientY - r.top }; }
    pt(e) { const q = this.scr(e), v = this.view; return { x: (q.x - v.x) / v.k, y: (q.y - v.y) / v.k }; }
    zoomAt(sx, sy, f) {
      const v = this.view, k = Math.max(0.25, Math.min(4, v.k * f)), r = k / v.k;
      v.x = sx - (sx - v.x) * r; v.y = sy - (sy - v.y) * r; v.k = k; this.draw();
    }
    fitView() {
      if (!this.atoms.length) { this.view = { x: 0, y: 0, k: 1 }; this.draw(); return; }
      const xs = this.atoms.map(a => a.x), ys = this.atoms.map(a => a.y);
      const x0 = Math.min(...xs), x1 = Math.max(...xs), y0 = Math.min(...ys), y1 = Math.max(...ys), pad = 70;
      const k = Math.max(0.25, Math.min(2, Math.min((this.W - pad * 2) / Math.max(60, x1 - x0), (this.H - pad * 2) / Math.max(60, y1 - y0))));
      this.view = { k, x: this.W / 2 - k * (x0 + x1) / 2, y: this.H / 2 - k * (y0 + y1) / 2 }; this.draw();
    }
    atomAt(p, r) { r = (r || 15) / this.view.k; let best = null, bd = r; this.atoms.forEach(a => { const d = Math.hypot(a.x - p.x, a.y - p.y); if (d < bd) { bd = d; best = a; } }); return best; }
    bondAt(p) {
      let best = null, bd = 7 / this.view.k;
      this.bonds.forEach(b => {
        const dx = b.b.x - b.a.x, dy = b.b.y - b.a.y, L2 = dx * dx + dy * dy;
        let t = ((p.x - b.a.x) * dx + (p.y - b.a.y) * dy) / L2; t = Math.max(0, Math.min(1, t));
        const d = Math.hypot(p.x - (b.a.x + t * dx), p.y - (b.a.y + t * dy));
        if (d < bd) { bd = d; best = b; }
      });
      return best;
    }
    _bind() {
      const cv = this.cv;
      cv.addEventListener('contextmenu', e => e.preventDefault());
      cv.addEventListener('dblclick', e => {
        const p = this.pt(e), a = this.atomAt(p), b = a ? null : this.bondAt(p);
        if (a) this.extendFrom(a, this.el);
        else if (b) this.cycleOrder(b);
        else { this.push(); const n = this.addAtom(this.el, p.x, p.y); this.sel = { type: 'atom', ref: n }; this.changed('Atom added'); }
      });
      const KEYEL = { c: 'C', n: 'N', o: 'O', h: 'H', f: 'F', s: 'S', i: 'I', b: 'Br', l: 'Cl' };
      window.addEventListener('keydown', e => {
        const tg = (document.activeElement || {}).tagName || '';
        if (/INPUT|SELECT|TEXTAREA/.test(tg) || e.metaKey || e.ctrlKey || e.altKey || !cv.offsetParent) return;
        const sl = this.selValid();
        if (e.key === 'Delete' || e.key === 'Backspace') { if (sl) { e.preventDefault(); this.deleteSelected(); } return; }
        if (e.key === 'Escape') { if (sl) { this.sel = null; this.draw(); } return; }
        if (!sl) return;
        if (sl.type === 'atom' && KEYEL[e.key.toLowerCase()]) { e.preventDefault(); this.extendFrom(sl.ref, KEYEL[e.key.toLowerCase()]); }
        else if (sl.type === 'bond' && /^[123]$/.test(e.key)) {
          const no = +e.key, bd = sl.ref;
          if (no > bd.o && !this.okAdd(bd.a, bd.b, no - bd.o)) return;
          this.push(); bd.o = no; this.changed('Bond order → ' + e.key);
        }
      });
      cv.addEventListener('wheel', e => {
        e.preventDefault(); const q = this.scr(e);
        if (e.shiftKey || Math.abs(e.deltaX) > Math.abs(e.deltaY)) { this.view.x -= (e.deltaX || e.deltaY); this.draw(); }
        else this.zoomAt(q.x, q.y, Math.exp(-e.deltaY * (e.ctrlKey ? 0.01 : 0.0015)));
      }, { passive: false });
      cv.addEventListener('pointerenter', () => { this.inside = true; });
      window.addEventListener('keydown', e => { if (e.code === 'Space' && this.inside && !/INPUT|SELECT|TEXTAREA/.test((document.activeElement || {}).tagName || '')) { e.preventDefault(); this.space = true; cv.style.cursor = 'grab'; } });
      window.addEventListener('keyup', e => { if (e.code === 'Space') { this.space = false; cv.style.cursor = ''; } });
      cv.addEventListener('pointerdown', e => {
        cv.setPointerCapture(e.pointerId);
        if (e.button === 1 || e.button === 2 || this.space || this.tool === 'pan') {
          const q = this.scr(e); this.panning = { x: q.x, y: q.y, vx: this.view.x, vy: this.view.y }; cv.style.cursor = 'grabbing'; return;
        }
        const p = this.pt(e); this.mouse = p;
        const a = this.atomAt(p), b = a ? null : this.bondAt(p);
        const t = this.tool;
        this.drag = { start: p, moved: false, atom: a, bond: b, created: null, draw: e.shiftKey };
        // wedge / dash tools draw stereo bonds by dragging, so there a click-and-HOLD picks the atom up instead
        if (a && (t === 'wedge' || t === 'dash')) {
          const d0 = this.drag; clearTimeout(this.holdTimer);
          this.holdTimer = setTimeout(() => {
            if (this.drag === d0 && !d0.moved && !this.panning) { d0.mode = 'move'; cv.style.cursor = 'grabbing'; this.hover = a; this.draw(); }
          }, 220);
        }
        // anything that will change the drawing needs an undo point first
        if ((t === 'wedge' || t === 'dash') && (a || b)) this.push();
        if ((t === 'wedge' || t === 'dash') && !a && !b) { this.push(); const n = this.addAtom(this.el, p.x, p.y); this.drag.atom = n; this.drag.created = n; this.changed(); }
      });
      cv.addEventListener('pointermove', e => {
        if (this.panning) { const q = this.scr(e); this.view.x = this.panning.vx + q.x - this.panning.x; this.view.y = this.panning.vy + q.y - this.panning.y; this.draw(); return; }
        const p = this.pt(e); this.mouse = p;
        const d = this.drag;
        if (d) {
          if (Math.hypot(p.x - d.start.x, p.y - d.start.y) > 5) d.moved = true;
          if (d.atom && !d.mode && d.moved && ['bond', 'select', 'plus', 'minus'].includes(this.tool)) { d.mode = 'move'; this.push(); cv.style.cursor = 'grabbing'; }
          if (d.moved && !d.pushed && !d.mode && this.tool === 'bond') { d.pushed = true; this.push(); }
          if (d.mode === 'move' && d.atom) { d.atom.x = p.x; d.atom.y = p.y; this.snap = this.findSnap(d.atom); this.draw(); this.hooks.onLive && this.hooks.onLive(); return; }
        }
        this.hover = this.atomAt(p) || null; this.hoverBond = this.hover ? null : this.bondAt(p);
        this.draw();
      });
      cv.addEventListener('pointerup', e => {
        if (this.panning) { this.panning = null; cv.style.cursor = this.tool === 'pan' ? 'grab' : ''; return; }
        const p = this.pt(e); const d = this.drag; this.drag = null; clearTimeout(this.holdTimer);
        if (d && d.mode === 'move') {
          cv.style.cursor = ''; this.sel = { type: 'atom', ref: d.atom };
          const t = this.snap; this.snap = null;
          if (t) {   // dropped next to another atom / bond: connect them at a normal bond length
            const ang = Math.atan2(d.atom.y - t.y, d.atom.x - t.x);
            d.atom.x = t.x + BL_PX * Math.cos(ang); d.atom.y = t.y + BL_PX * Math.sin(ang);
            const keep = this.tool; this.tool = 'bond'; const okc = this.addBond(d.atom, t, this.order); this.tool = keep; if (!okc) this.changed('Moved ' + d.atom.el); return;
          }
          this.changed('Moved ' + d.atom.el); return;
        }
        if (!d) return;
        const t = this.tool;
        const a = d.atom, endAtom = this.atomAt(p, 16);
        // plain click with a bond tool = SELECT (Delete removes it); click empty space = deselect
        if ((t === 'bond' || t === 'select') && !d.draw && !d.moved) {
          this.sel = a ? { type: 'atom', ref: a } : d.bond ? { type: 'bond', ref: d.bond } : null;
          this.draw(); return;
        }
        if (t === 'select') return;
        if (t === 'atom' && a && !d.moved && !d.created) { this.push(); if (a.el !== this.el) { a.el = this.el; this.changed('Atom → ' + this.el); } return; }
        if (t === 'bond' || t === 'wedge' || t === 'dash' || t === 'atom') {
          if (t === 'atom' && d.bond && !d.moved) return;
          if (d.bond && !d.moved) {
            this.push();
            if (t === 'bond') { this.undoStack.pop(); this.cycleOrder(d.bond); }
            else { const near = Math.hypot(p.x - d.bond.a.x, p.y - d.bond.a.y) <= Math.hypot(p.x - d.bond.b.x, p.y - d.bond.b.y) ? d.bond.a : d.bond.b; this.setStereo(d.bond, d.bond.st ? d.bond.a : near, this.stereoTool()); }
            return;
          }
          if (!a) {
            // drag from empty space with a bond tool: draw a brand-new bond to wherever you let go
            if (t === 'bond' && d.moved && !d.bond) {
              const a0 = this.addAtom(this.el, d.start.x, d.start.y);
              let made;
              if (endAtom) made = this.addBond(a0, endAtom, this.order);
              else { const q = this.endPoint(a0, p); made = this.addBond(a0, this.addAtom(this.el, q.x, q.y), this.order); }
              if (!made) this.rollback(); else { this.sel = null; this.draw(); }
            }
            return;
          }
          if (endAtom && endAtom !== a) { if (!this.addBond(a, endAtom, this.order)) this.rollback(); }
          else if (d.moved) {
            const q = this.endPoint(a, p);
            const nx = this.addAtom(this.el, q.x, q.y);
            if (!this.addBond(a, nx, this.order)) this.rollback();
          } else if (!d.created) {
            const o = this.outward(a, BL_PX); const nx = this.addAtom(this.el, o.x, o.y); if (!this.addBond(a, nx, this.order)) this.rollback();
          } else this.changed('Atom added');
        } else if (t === 'atom') {
          if (d.moved) return;
          this.push();
          if (a) { a.el = this.el; this.changed('Atom → ' + this.el); } else { this.addAtom(this.el, p.x, p.y); this.changed('Atom added'); }
        } else if (t === 'erase') {
          if (d.moved) return;
          if (a) { this.push(); this.removeAtom(a); this.changed('Atom deleted'); }
          else if (d.bond) { this.push(); this.bonds = this.bonds.filter(k => k !== d.bond); this.changed('Bond deleted (H added to fill valence)'); }
        } else if (t === 'plus' || t === 'minus') {
          if (a) {
            const nc = a.charge + (t === 'plus' ? 1 : -1), bs = this.bondSum(a);
            if (!chargeOk(a.el, nc)) { this.reject(a.el === 'F' && nc > 0 ? 'Fluorine is never positively charged.' : NAME[a.el] + ' can’t carry a ' + (nc > 0 ? 'second positive' : 'second negative') + ' charge.', [a]); return; }
            if (bs > maxBonds(a.el, nc)) { this.reject(NAME[a.el] + ' with ' + bs + ' bonds can’t be ' + (nc > 0 ? '+' : nc < 0 ? '−' : 'neutral') + ': ' + HINT[a.el], [a]); return; }
            this.push(); a.charge = nc; a.auto = false; this.changed(a.el + ' charge → ' + (nc > 0 ? '+' : nc < 0 ? '−' : '0'));
          }
        } else if (t === 'break') {
          if (d.bond && !d.moved) { this.push(); if (!this.heterolysis(d.bond)) this.undoStack.pop(); }
        } else if (t === 'ring') {
          if (!d.moved) { this.push(); this.placeRing(this.ring === 7 ? 6 : this.ring, p.x, p.y, this.ring === 7); this.changed('Ring added'); }
        } else if (t === 'move') { this.changed(); }
      });
      cv.addEventListener('dragover', e => { e.preventDefault(); e.dataTransfer.dropEffect = 'copy'; this.hover = this.atomAt(this.pt(e)); this.draw(); });
      cv.addEventListener('drop', e => { e.preventDefault(); const t = e.dataTransfer.getData('text/plain'); if (t) this.dropItem(t, this.pt(e)); });
      cv.addEventListener('pointerleave', () => { this.hover = null; this.hoverBond = null; this.draw(); });
    }
    /* ---------- drawing ---------- */
    draw() {
      const c = this.ctx, W = this.W, H = this.H;
      c.clearRect(0, 0, W, H);
      const T = THEME.c;
      c.fillStyle = T.skBg; c.fillRect(0, 0, W, H);
      c.fillStyle = T.skDot;
      for (let x = 20; x < W; x += 23) for (let y = 20; y < H; y += 23) c.fillRect(x, y, 1.2, 1.2);
      const col = el => THEME.col(el);
      c.save(); c.translate(this.view.x, this.view.y); c.scale(this.view.k, this.view.k);
      const sel = this.selValid();
      if (sel && sel.type === 'bond') { c.lineCap = 'round'; c.strokeStyle = T.skPrev; c.globalAlpha = 0.35; c.lineWidth = 12; c.beginPath(); c.moveTo(sel.ref.a.x, sel.ref.a.y); c.lineTo(sel.ref.b.x, sel.ref.b.y); c.stroke(); c.globalAlpha = 1; }
      // preview
      const d = this.drag;
      if (d && d.moved && !d.mode && ['bond', 'wedge', 'dash'].includes(this.tool) && (d.atom || (this.tool === 'bond' && !d.bond))) {
        const o = d.atom || d.start, q = d.atom ? this.endPoint(d.atom, this.mouse) : this.mouse;
        c.strokeStyle = T.skPrev; c.lineWidth = 2.5; c.lineCap = 'round'; c.setLineDash([6, 4]);
        c.beginPath(); c.moveTo(o.x, o.y); c.lineTo(q.x, q.y); c.stroke(); c.setLineDash([]);
        c.beginPath(); c.arc(q.x, q.y, 4, 0, Math.PI * 2); c.fillStyle = T.skPrev; c.fill();
      }
      const hideLbl = a => a.el === 'C' && !a.charge && this.bondsOf(a).length > 0;
      // bonds
      this.bonds.forEach(b => {
        const dx = b.b.x - b.a.x, dy = b.b.y - b.a.y, L = Math.hypot(dx, dy) || 1;
        const ux = dx / L, uy = dy / L, nx = -uy, ny = ux;
        const sa = hideLbl(b.a) ? 0 : 13, sb = hideLbl(b.b) ? 0 : 13;
        const x1 = b.a.x + ux * sa, y1 = b.a.y + uy * sa, x2 = b.b.x - ux * sb, y2 = b.b.y - uy * sb;
        const offs = b.o === 1 ? [0] : b.o === 2 ? [-3.2, 3.2] : [-5, 0, 5];
        const hl = this.hoverBond === b;
        if (b.st) {
          const wcol = hl ? '#22b8ff' : T.skWedge, W = 6.5;
          if (b.st > 0) {
            c.fillStyle = wcol; c.beginPath(); c.moveTo(x1, y1); c.lineTo(x2 + nx * W, y2 + ny * W); c.lineTo(x2 - nx * W, y2 - ny * W); c.closePath(); c.fill();
          } else {
            c.strokeStyle = wcol; c.lineWidth = 1.8; c.lineCap = 'butt';
            for (let k = 1; k <= 7; k++) { const t = k / 7.5, w = W * t, px = x1 + (x2 - x1) * t, py = y1 + (y2 - y1) * t; c.beginPath(); c.moveTo(px + nx * w, py + ny * w); c.lineTo(px - nx * w, py - ny * w); c.stroke(); }
          }
          return;
        }
        offs.forEach(o => {
          const g1 = c.createLinearGradient(x1, y1, x2, y2);
          g1.addColorStop(0, hl ? '#22b8ff' : (b.a.el === 'C' ? T.skBond : col(b.a.el)));
          g1.addColorStop(0.5, hl ? '#22b8ff' : (b.a.el === 'C' ? T.skBond : col(b.a.el)));
          g1.addColorStop(0.5, hl ? '#22b8ff' : (b.b.el === 'C' ? T.skBond : col(b.b.el)));
          g1.addColorStop(1, hl ? '#22b8ff' : (b.b.el === 'C' ? T.skBond : col(b.b.el)));
          c.strokeStyle = g1; c.lineWidth = 2.4; c.lineCap = 'round';
          c.beginPath(); c.moveTo(x1 + nx * o, y1 + ny * o); c.lineTo(x2 + nx * o, y2 + ny * o); c.stroke();
        });
      });
      // atoms
      this.atoms.forEach(a => {
        const bonded = this.bondsOf(a).length > 0;
        const h = this.hCount(a);
        const show = !hideLbl(a);
        const hov = this.hover === a;
        if (hov) { c.beginPath(); c.arc(a.x, a.y, 15, 0, Math.PI * 2); c.strokeStyle = T.skPrev; c.globalAlpha = 0.45; c.lineWidth = 1.5; c.stroke(); c.globalAlpha = 1; }
        if (this.hyper(a)) { c.beginPath(); c.arc(a.x, a.y, 15, 0, Math.PI * 2); c.strokeStyle = '#ff5d5d'; c.lineWidth = 2; c.stroke(); }
        if (show) {
          const txt = a.el;
          const sub = n => String(n).split('').map(d => '₀₁₂₃₄₅₆₇₈₉'[d]).join('');
          const hs = h > 0 ? 'H' + (h > 1 ? sub(h) : '') : '';
          c.font = '700 17px system-ui,sans-serif'; c.textAlign = 'center'; c.textBaseline = 'middle';
          const ns = this.nbrs(a);
          const right = ns.length ? ns.reduce((s, n) => s + (n.x - a.x), 0) > 0 : false;
          const w1 = c.measureText(txt).width, w2 = hs ? c.measureText(hs).width : 0, tot = w1 + w2;
          const xt = right ? a.x + tot / 2 - w1 / 2 : a.x - tot / 2 + w1 / 2;
          const xh = right ? a.x - tot / 2 + w2 / 2 : a.x + tot / 2 - w2 / 2;
          c.fillStyle = col(a.el); c.fillText(txt, xt, a.y);
          if (hs) { c.fillStyle = T.skHs; c.fillText(hs, xh, a.y); }
        }
        if (a.charge) {
          const s = a.charge > 0 ? '+' : '−', cc = a.charge > 0 ? '#ff6b6b' : '#5aa9ff';
          const cx = a.x + 13, cy = a.y - 13;
          c.beginPath(); c.arc(cx, cy, 8, 0, Math.PI * 2); c.lineWidth = 1.8; c.strokeStyle = cc; c.stroke();
          c.fillStyle = cc; c.font = '700 12px system-ui,sans-serif'; c.textAlign = 'center'; c.textBaseline = 'middle';
          c.fillText(Math.abs(a.charge) > 1 ? '2' + s : s, cx, cy + 0.5);
        }
      });
      if (this.snap && this.drag && this.drag.mode === 'move' && this.drag.atom) {
        const a = this.drag.atom, t = this.snap;
        c.save(); c.strokeStyle = T.skPrev; c.lineWidth = 2.5; c.setLineDash([6, 4]); c.beginPath(); c.moveTo(a.x, a.y); c.lineTo(t.x, t.y); c.stroke(); c.setLineDash([]);
        c.shadowColor = T.skPrev; c.shadowBlur = 14; c.lineWidth = 3; c.beginPath(); c.arc(t.x, t.y, 19, 0, Math.PI * 2); c.stroke(); c.restore();
      }
      if (this.flash) this.flash.forEach(a => { c.save(); c.beginPath(); c.arc(a.x, a.y, 19, 0, Math.PI * 2); c.strokeStyle = '#ff4d5e'; c.lineWidth = 3; c.shadowColor = '#ff4d5e'; c.shadowBlur = 16; c.stroke(); c.restore(); });
      if (sel && sel.type === 'atom') {
        c.beginPath(); c.arc(sel.ref.x, sel.ref.y, 17, 0, Math.PI * 2); c.strokeStyle = T.skPrev; c.lineWidth = 2.5; c.shadowColor = T.skPrev; c.shadowBlur = 12; c.stroke(); c.shadowBlur = 0;
      }
      c.restore();
      if (!this.atoms.length) {
        c.fillStyle = T.skHint; c.font = '14px system-ui,sans-serif'; c.textAlign = 'center';
        c.fillText('Drag atoms from the palette · click an atom or bond, then press Delete', W / 2, H / 2 - 8);
        c.fillText('or double-click here to place one', W / 2, H / 2 + 14);
      }
    }
  }
  g.Sketch = Sketch; g.SKETCH_ELS = ORG; g.BL_PX = BL_PX;
})(window);
