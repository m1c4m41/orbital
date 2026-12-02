/* chem.js — element data, SMILES subset parser, 3D embedding (tree builder + force field) */
(function (g) {
  const V3 = THREE.Vector3;

  const EL = {
    H:  { v: 1, rc: .31, vdw: 1.10, col: 0xf4f6fa, bs: .26, en: 2.20, lp: false },
    C:  { v: 4, rc: .76, vdw: 1.70, col: 0x8a929c, bs: .38, en: 2.55, lp: false },
    N:  { v: 3, rc: .71, vdw: 1.55, col: 0x4f6df5, bs: .37, en: 3.04, lp: true },
    O:  { v: 2, rc: .66, vdw: 1.52, col: 0xe5383b, bs: .37, en: 3.44, lp: true },
    F:  { v: 1, rc: .57, vdw: 1.47, col: 0x8fe04b, bs: .33, en: 3.98, lp: true },
    Cl: { v: 1, rc: 1.02, vdw: 1.75, col: 0x2fcf3f, bs: .48, en: 3.16, lp: true },
    Br: { v: 1, rc: 1.20, vdw: 1.85, col: 0xc0562f, bs: .52, en: 2.96, lp: true },
    I:  { v: 1, rc: 1.39, vdw: 1.98, col: 0xa23fd0, bs: .58, en: 2.66, lp: true },
    S:  { v: 2, rc: 1.05, vdw: 1.80, col: 0xe6c200, bs: .50, en: 2.58, lp: true },
  };

  const BL = {
    'C-C': [1.54, 1.34, 1.20], 'C-N': [1.47, 1.28, 1.16], 'C-O': [1.43, 1.21, 1.13],
    'C-H': [1.09], 'H-O': [.96], 'H-N': [1.01], 'C-F': [1.35], 'C-Cl': [1.78], 'Br-C': [1.94],
    'C-I': [2.14], 'C-S': [1.82], 'H-S': [1.34], 'N-N': [1.45, 1.25, 1.10], 'N-O': [1.40, 1.21],
  };
  function bondLen(a, b, o) {
    const k = [a, b].sort().join('-'); const t = BL[k];
    if (t) return t[Math.max(0, Math.min(Math.round(o || 1), t.length) - 1)];
    return EL[a].rc + EL[b].rc;
  }

  /* ---------- graph helpers ---------- */
  function buildAdj(G) {
    G.adj = G.atoms.map(() => []);
    G.bonds.forEach((b, i) => {
      G.adj[b.a].push({ j: b.b, o: b.o, bi: i });
      G.adj[b.b].push({ j: b.a, o: b.o, bi: i });
    });
    return G;
  }
  function geomKind(G, i) {
    const a = G.atoms[i], nb = G.adj[i];
    let dbl = 0, tri = 0;
    nb.forEach(n => { if (n.o >= 3) tri++; else if (n.o >= 2) dbl++; });
    if (tri || dbl >= 2) return 'lin';
    if (dbl) return 'pla';
    if (a.el === 'C' && (a.charge || 0) > 0 && nb.length === 3) return 'pla';
    return 'tet';
  }

  /* ---------- SMILES subset ---------- */
  // atoms: C N O S F Cl Br I, [bracket atoms with H count and charge], - = # ( ) ring digits
  function parseSmiles(s, opts) {
    opts = opts || {};
    const atoms = [], bonds = [], stack = [], ring = {};
    let prev = -1, ord = 1;
    const re = /(\[[^\]]+\])|(Cl|Br|[CNOSFI])|([=#])|(\()|(\))|(\d)|(-)/g;
    let m;
    const add = (i) => { if (prev >= 0) bonds.push({ a: prev, b: i, o: ord }); ord = 1; prev = i; };
    while ((m = re.exec(s))) {
      if (m[1]) {
        const mm = /^\[([A-Z][a-z]?)(H(\d*))?([+-])?(\d*)?\]$/.exec(m[1]);
        if (!mm) throw new Error('Bad atom ' + m[1]);
        const el = mm[1];
        const h = mm[2] ? (mm[3] ? +mm[3] : 1) : 0;
        const ch = mm[4] ? (mm[4] === '+' ? 1 : -1) * (mm[5] ? +mm[5] : 1) : 0;
        atoms.push({ el, charge: ch, lp: EL[el].lp || ch < 0, h, fixedH: true });
        add(atoms.length - 1);
      } else if (m[2]) {
        atoms.push({ el: m[2], charge: 0, lp: EL[m[2]].lp, h: 0, fixedH: false });
        add(atoms.length - 1);
      } else if (m[3]) ord = m[3] === '=' ? 2 : 3;
      else if (m[4]) stack.push(prev);
      else if (m[5]) prev = stack.pop();
      else if (m[6]) {
        if (ring[m[6]] !== undefined) { bonds.push({ a: ring[m[6]], b: prev, o: ord }); delete ring[m[6]]; ord = 1; }
        else ring[m[6]] = prev;
      }
    }
    if (!opts.noH) {
      const n = atoms.length;
      const sums = new Array(n).fill(0);
      bonds.forEach(b => { sums[b.a] += b.o; sums[b.b] += b.o; });
      for (let i = 0; i < n; i++) {
        const a = atoms[i];
        if (!a.fixedH) a.h = Math.max(0, EL[a.el].v - sums[i]);
        for (let k = 0; k < a.h; k++) {
          atoms.push({ el: 'H', charge: 0, lp: false });
          bonds.push({ a: i, b: atoms.length - 1, o: 1 });
        }
      }
    }
    const G = { atoms, bonds };
    buildAdj(G);
    return G;
  }

  /* ---------- direction helpers ---------- */
  function perp(v) {
    const a = Math.abs(v.x) < 0.9 ? new V3(1, 0, 0) : new V3(0, 1, 0);
    return new V3().crossVectors(v, a).normalize();
  }
  // p: unit direction from the atom toward its parent. returns k child directions
  function childDirs(p, k, kind, ref) {
    const a = p.clone().negate();
    if (kind === 'lin') return [a.clone()];
    let u = null;
    if (ref) { u = ref.clone().addScaledVector(a, -ref.dot(a)); if (u.lengthSq() < 1e-4) u = null; }
    if (!u) u = perp(a);
    u.normalize();
    const v = new V3().crossVectors(a, u);
    const th = (kind === 'pla' ? 60 : 70.5) * Math.PI / 180;
    const base = kind === 'pla' ? 0 : Math.PI / 3;
    const step = kind === 'pla' ? Math.PI : 2 * Math.PI / 3;
    const out = [];
    for (let j = 0; j < k; j++) {
      const ph = base + step * j;
      out.push(a.clone().multiplyScalar(Math.cos(th))
        .addScaledVector(u, Math.sin(th) * Math.cos(ph))
        .addScaledVector(v, Math.sin(th) * Math.sin(ph)));
    }
    return out;
  }

  function isTree(G) {
    buildAdj(G);
    // acyclic iff edges = nodes - components
    const n = G.atoms.length, seen = new Array(n).fill(false);
    let comps = 0;
    for (let i = 0; i < n; i++) {
      if (seen[i]) continue;
      comps++;
      const st = [i]; seen[i] = true;
      while (st.length) { const x = st.pop(); G.adj[x].forEach(e => { if (!seen[e.j]) { seen[e.j] = true; st.push(e.j); } }); }
    }
    return G.bonds.length === n - comps;
  }

  // Deterministic tetrahedral builder for acyclic graphs.
  // If `first` is given that neighbour of root is placed along +z, else +z is a virtual (missing) parent.
  function embedTree(G, root, first) {
    buildAdj(G);
    const n = G.atoms.length, pos = new Array(n).fill(null), seen = new Set([root]);
    pos[root] = new V3();
    const nbs = G.adj[root].map(e => e.j);
    const kind = geomKind(G, root);
    const p0 = new V3(0, 0, 1);
    // a root with more neighbours than one "virtual parent" leaves room for (4 on a tetrahedral atom, 3 planar, 2 linear)
    // needs one of them on the axis itself, otherwise two neighbours get the same direction and sit on top of each other
    if (first === undefined) { const cap = kind === 'tet' ? 3 : kind === 'pla' ? 2 : 1; if (nbs.length > cap) first = nbs[0]; }
    let order, dirs;
    if (first !== undefined) {
      order = [first].concat(nbs.filter(j => j !== first));
      dirs = [p0.clone()].concat(childDirs(p0, order.length - 1, kind, null));
    } else {
      order = nbs; dirs = childDirs(p0, order.length, kind, null);
    }
    const place = (par, j, d, ref) => {
      if (seen.has(j) || !d) return;
      seen.add(j);
      const e = G.adj[par].find(x => x.j === j);
      pos[j] = pos[par].clone().addScaledVector(d, bondLen(G.atoms[par].el, G.atoms[j].el, e.o));
      const kids = G.adj[j].map(x => x.j).filter(x => x !== par && !seen.has(x));
      if (!kids.length) return;
      const kd = childDirs(d.clone().negate(), kids.length, geomKind(G, j), ref);
      kids.forEach((c, i) => {
        const r = kids.length > 1 ? kd[(i + 1) % kids.length] : d.clone().negate();
        place(j, c, kd[i], r);
      });
    };
    order.forEach((j, i) => place(root, j, dirs[i], dirs.length > 1 ? dirs[(i + 1) % dirs.length] : null));
    return pos;
  }

  /* ---------- force-field style relaxation (rings, alkenes, ...) ---------- */
  function rng32(seed) { let a = seed >>> 0; return () => { a |= 0; a = a + 0x6D2B79F5 | 0; let t = Math.imul(a ^ a >>> 15, 1 | a); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; }; }
  function graphSeed(G) {   // same molecule graph => same seed, so small edits never reshuffle the 3D shape
    let h = 2166136261;
    const mix = x => { h = Math.imul(h ^ x, 16777619) >>> 0; };
    G.atoms.forEach(a => { for (let k = 0; k < a.el.length; k++) mix(a.el.charCodeAt(k)); });
    G.bonds.forEach(b => { mix(b.a + 1); mix(b.b + 101); mix(b.o); });
    return h;
  }
  function embedFF(G, pos2d, iters, opts) {
    buildAdj(G);
    iters = iters || 1100;
    opts = opts || {};
    const hz = opts.hintZ || [];
    const n = G.atoms.length, P = new Array(n);
    const rng = rng32((opts.seed !== undefined ? opts.seed : graphSeed(G)));
    const rnd = () => rng() - .5;
    for (let i = 0; i < n; i++) if (pos2d[i]) P[i] = new V3(pos2d[i].x, pos2d[i].y, hz[i] !== undefined ? hz[i] + rnd() * 0.1 : rnd() * 0.7);
    for (let i = 0; i < n; i++) if (!P[i]) {
      const par = G.adj[i].length ? G.adj[i][0].j : -1;
      const o = par >= 0 && P[par] ? P[par] : new V3();
      P[i] = o.clone().add(new V3(rnd(), rnd(), rnd()).normalize().multiplyScalar(1.0));
      if (par >= 0 && opts.hDir && opts.hDir[par] !== undefined) P[i].z = o.z + opts.hDir[par] * 0.9;
    }
    const cons = [], skip = new Set();
    const key = (i, j) => i < j ? i * 10000 + j : j * 10000 + i;
    G.bonds.forEach(b => { cons.push([b.a, b.b, bondLen(G.atoms[b.a].el, G.atoms[b.b].el, b.o), 1]); skip.add(key(b.a, b.b)); });
    for (let c = 0; c < n; c++) {
      const nb = G.adj[c], kind = geomKind(G, c);
      if (nb.length >= 5) continue;   // hypervalent / crowded: angle targets are impossible, repulsion spreads the neighbours instead
      const th = (kind === 'lin' ? 180 : kind === 'pla' ? 120 : 109.5) * Math.PI / 180;
      for (let x = 0; x < nb.length; x++) for (let y = x + 1; y < nb.length; y++) {
        const L1 = bondLen(G.atoms[c].el, G.atoms[nb[x].j].el, nb[x].o);
        const L2 = bondLen(G.atoms[c].el, G.atoms[nb[y].j].el, nb[y].o);
        const d = Math.sqrt(L1 * L1 + L2 * L2 - 2 * L1 * L2 * Math.cos(th));
        cons.push([nb[x].j, nb[y].j, d, .8]); skip.add(key(nb[x].j, nb[y].j));
      }
    }
    // E/Z from the drawn 2D layout
    G.bonds.forEach(b => {
      if (b.o !== 2 || !pos2d[b.a] || !pos2d[b.b]) return;
      const A = pos2d[b.a], B = pos2d[b.b];
      const side = (nbr, o) => (B.x - A.x) * (nbr.y - o.y) - (B.y - A.y) * (nbr.x - o.x);
      G.adj[b.a].forEach(ea => { if (ea.j === b.b || !pos2d[ea.j]) return;
        G.adj[b.b].forEach(eb => { if (eb.j === b.a || !pos2d[eb.j]) return;
          const sa = side(pos2d[ea.j], A), sb = side(pos2d[eb.j], B);
          cons.push([ea.j, eb.j, (sa * sb > 0) ? 3.0 : 3.7, .6]);
        }); });
    });
    const rep = [];
    for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) {
      if (skip.has(key(i, j))) continue;
      rep.push([i, j, (EL[G.atoms[i].el].vdw + EL[G.atoms[j].el].vdw) * 0.74]);
    }
    const D = P.map(() => new V3()), cnt = new Array(n);
    const tmp = new V3();
    for (let it = 0; it < iters; it++) {
      for (let i = 0; i < n; i++) { D[i].set(0, 0, 0); cnt[i] = 0; }
      for (const [i, j, L, w] of cons) {
        tmp.subVectors(P[j], P[i]); const d = tmp.length() || 1e-6;
        tmp.multiplyScalar((d - L) / d * 0.5 * w);
        D[i].add(tmp); D[j].sub(tmp); cnt[i]++; cnt[j]++;
      }
      for (const [i, j, r] of rep) {
        tmp.subVectors(P[j], P[i]); const d = tmp.length() || 1e-6;
        if (d < r) { tmp.multiplyScalar((d - r) / d * 0.5 * 0.7); D[i].add(tmp); D[j].sub(tmp); cnt[i]++; cnt[j]++; }
      }
      const relax = it < iters * 0.6 ? 0.55 : 0.35;
      for (let i = 0; i < n; i++) if (cnt[i]) P[i].addScaledVector(D[i], relax / Math.max(1, cnt[i] * 0.45));
      if (it < iters * 0.25) P.forEach(p => { p.x += rnd() * 0.01; p.y += rnd() * 0.01; p.z += rnd() * 0.01; });
    }
    let E = 0;
    for (const [i, j, L, w] of cons) { const d = P[i].distanceTo(P[j]); E += w * (d - L) * (d - L); }
    for (const [i, j, r] of rep) { const d = P[i].distanceTo(P[j]); if (d < r) E += 2 * (r - d) * (r - d); }
    P.energy = E;
    return P;
  }

  /* ---------- stereochemistry ---------- */
  const ZN = { H: 1, C: 6, N: 7, O: 8, F: 9, S: 16, Cl: 17, Br: 35, I: 53 };
  function levelsOf(G, c, start) {
    let fr = [{ a: start, from: c }]; const out = [];
    for (let d = 0; d < 7 && fr.length; d++) {
      const zs = [], next = [];
      fr.forEach(n => {
        if (n.ph) { zs.push(n.z); return; }
        zs.push(ZN[G.atoms[n.a].el] || 0);
        G.adj[n.a].forEach(e => {
          if (e.j !== n.from) next.push({ a: e.j, from: n.a });
          for (let k = 1; k < e.o; k++) next.push({ ph: true, z: ZN[G.atoms[e.j].el] || 0 });
        });
      });
      zs.sort((x, y) => y - x); out.push(zs); fr = next;
    }
    return out;
  }
  function cmpLevels(A, B) {
    for (let d = 0; d < Math.max(A.length, B.length); d++) {
      const a = A[d] || [], b = B[d] || [];
      for (let k = 0; k < Math.max(a.length, b.length); k++) {
        const x = a[k] || 0, y = b[k] || 0; if (x !== y) return x - y;
      }
    }
    return 0;
  }
  // CIP-ranked neighbours (high → low), or null if the centre is not a stereocentre
  function cipRank(G, c) {
    buildAdj(G);
    const nb = G.adj[c];
    if (nb.length !== 4 || nb.some(e => e.o !== 1)) return null;
    const L = nb.map(e => ({ j: e.j, lv: levelsOf(G, c, e.j) }));
    L.sort((p, q) => cmpLevels(q.lv, p.lv));
    for (let i = 0; i < 3; i++) if (cmpLevels(L[i].lv, L[i + 1].lv) === 0) return null;
    return L.map(x => x.j);
  }
  function cipLabel(G, pos, c) {
    const r = cipRank(G, c); if (!r) return null;
    const o = pos[c], a = pos[r[0]].clone().sub(o), b = pos[r[1]].clone().sub(o), d = pos[r[2]].clone().sub(o);
    return a.dot(new V3().crossVectors(b, d)) < 0 ? 'R' : 'S';
  }
  // best of several deterministic attempts: lowest strain wins; wrong wedge/dash handedness is penalised heavily
  function embedStereo(G, pos2d, opts) {
    opts = opts || {};
    const cs = opts.centers || [], base = graphSeed(G);
    let best = null, bestScore = Infinity;
    for (let t = 0; t < 6; t++) {
      const P = embedFF(G, pos2d, 1100, Object.assign({}, opts, { seed: base + t * 7919 }));
      let bad = 0;
      cs.forEach(s => {
        const o = P[s.c], v = P[s.n[0]].clone().sub(o).dot(new V3().crossVectors(P[s.n[1]].clone().sub(o), P[s.n[2]].clone().sub(o)));
        if (Math.sign(v) !== s.want) bad++;
      });
      const score = bad * 1000 + P.energy;
      if (score < bestScore) { bestScore = score; best = P; }
      if (!bad && P.energy < 0.05 * G.atoms.length) break;
    }
    return best;
  }
  // smallest distance between two atoms that are not bonded to each other
  function minClash(G, pos) {
    buildAdj(G); const bonded = new Set(G.bonds.map(b => b.a < b.b ? b.a * 10000 + b.b : b.b * 10000 + b.a));
    let m = 99;
    for (let i = 0; i < pos.length; i++) for (let j = i + 1; j < pos.length; j++) {
      if (!pos[i] || !pos[j] || bonded.has(i * 10000 + j)) continue;
      m = Math.min(m, pos[i].distanceTo(pos[j]));
    }
    return m;
  }

  function center(pts) {
    const c = new V3(); let k = 0;
    pts.forEach(p => { if (p) { c.add(p); k++; } });
    if (k) c.multiplyScalar(1 / k);
    pts.forEach(p => { if (p) p.sub(c); });
    return pts;
  }

  g.Chem = { EL, BL, bondLen, parseSmiles, buildAdj, geomKind, childDirs, perp, embedTree, embedFF, embedStereo, minClash, cipRank, cipLabel, levelsOf, cmpLevels, isTree, center };
})(typeof window !== 'undefined' ? window : globalThis);
