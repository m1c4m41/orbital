/* rxn-engine.js — SN2 / SN1 / E1 / E2 animated mechanisms on alkyl halides.
   Charges (+, −, δ+, δ−) are *derived from the bond orders* at every instant, so they appear and
   disappear exactly as bonds are formed/broken.  Geometry = keyframed rigid groups (with hierarchy). */
(function (g) {
  const { EL, bondLen, parseSmiles, buildAdj, embedTree } = Chem;
  const V3 = THREE.Vector3, Q = THREE.Quaternion;
  const Z = new V3(0, 0, 1);
  const FAR = 5.6;
  const sm = x => { x = Math.max(0, Math.min(1, x)); return x * x * (3 - 2 * x); };

  const NU = [
    { id: 'HO', name: 'HO⁻', full: 'hydroxide', smiles: '[OH-]', attack: 0, strongNu: true, strongBase: true },
    { id: 'MeO', name: 'CH₃O⁻', full: 'methoxide', smiles: '[O-]C', attack: 0, strongNu: true, strongBase: true },
    { id: 'EtO', name: 'CH₃CH₂O⁻', full: 'ethoxide', smiles: '[O-]CC', attack: 0, strongNu: true, strongBase: true },
    { id: 'tBuO', name: '(CH₃)₃CO⁻', full: 'tert-butoxide (bulky)', smiles: '[O-]C(C)(C)C', attack: 0, strongNu: false, strongBase: true, bulky: true },
    { id: 'CN', name: 'CN⁻', full: 'cyanide', smiles: '[C-]#N', attack: 0, strongNu: true, strongBase: false },
    { id: 'I', name: 'I⁻', full: 'iodide', smiles: '[I-]', attack: 0, strongNu: true, strongBase: false },
    { id: 'HS', name: 'HS⁻', full: 'hydrosulfide', smiles: '[SH-]', attack: 0, strongNu: true, strongBase: false },
    { id: 'H2O', name: 'H₂O', full: 'water', smiles: 'O', attack: 0, strongNu: false, strongBase: false, neutral: true },
    { id: 'MeOH', name: 'CH₃OH', full: 'methanol', smiles: 'OC', attack: 0, strongNu: false, strongBase: false, neutral: true },
  ];
  const SUBSTRATES = [
    { id: 'meX', name: 'Methyl halide', smi: 'CX' },
    { id: 'etX', name: 'Ethyl halide (1°)', smi: 'CCX' },
    { id: 'ipX', name: 'Isopropyl halide (2°)', smi: 'CC(C)X' },
    { id: 'buX', name: '2-Halobutane (2°)', smi: 'CCC(C)X' },
    { id: 'tbX', name: 'tert-Butyl halide (3°)', smi: 'CC(C)(C)X' },
    { id: 'tamX', name: '2-Halo-2-methylbutane (3°)', smi: 'CCC(C)(C)X' },
    { id: 'hsX', name: '3-Halo-2-methylbutane (2° → hydride shift)', smi: 'CC(C)C(C)X' },
    { id: 'neoX', name: 'Neopentyl halide (1° → methyl shift)', smi: 'CC(C)(C)CX' },
  ];

  function analyze(G) {
    buildAdj(G);
    let lg = -1, ca = -1;
    for (let i = 0; i < G.atoms.length && lg < 0; i++) {
      const el = G.atoms[i].el;
      if (el === 'Cl' || el === 'Br' || el === 'I') { const e = G.adj[i].find(x => G.atoms[x.j].el === 'C'); if (e) { lg = i; ca = e.j; } }
    }
    if (lg < 0) return null;
    const cN = i => G.adj[i].filter(e => G.atoms[e.j].el === 'C').map(e => e.j);
    const hN = i => G.adj[i].filter(e => G.atoms[e.j].el === 'H').map(e => e.j);
    const bc = cN(ca).slice();
    const deg = bc.length;
    return {
      lg, ca, deg, cN, hN, cls: ['methyl', 'primary', 'secondary', 'tertiary'][Math.min(3, deg)],
      hasBetaH: bc.some(c => hN(c).length > 0),
      neopentyl: deg === 1 && bc.every(c => cN(c).length - 1 >= 3),
    };
  }

  function predict(inf, nu, solvent, temp) {
    const R = [], protic = solvent === 'protic', heat = temp === 'high';
    const sB = nu.strongBase, sN = nu.strongNu, bulky = !!nu.bulky;
    let mech = 'SN2', also = [];
    const d = inf.deg;
    const nuName = nu.name;
    if (d === 0) {
      mech = 'SN2'; R.push('Methyl carbon: no β-carbon, so no elimination, and a methyl cation is far too unstable for SN1 → only SN2.');
      if (!sN) R.push(`${nuName} is a weak nucleophile, so it will be slow.`);
    } else if (d === 1) {
      if (inf.neopentyl) {
        R.push('Neopentyl: the β-carbon is quaternary → SN2 backside attack is blocked by bulk, and there is no β-hydrogen for E2.');
        if (!sN && !sB && protic) { mech = 'SN1'; R.push('Weak nucleophile in a protic solvent: very slow ionisation, but the 1° cation instantly rearranges (methyl shift) to a 3° cation → SN1 with rearrangement.'); }
        else { mech = 'SN2'; R.push('Strong nucleophile: SN2 is the only option but it is extremely slow here.'); }
      } else if (sB && bulky) { mech = 'E2'; also = ['SN2']; R.push('Primary halide, but the base is bulky (cannot reach the carbon) and strongly basic → E2 (Hofmann alkene).'); }
      else if (sN || sB) { mech = 'SN2'; R.push('Unhindered primary carbon + good nucleophile → backside attack (SN2).'); if (sB && heat) { also = ['E2']; R.push('Strong base + heat gives some E2 as a minor product.'); } }
      else { mech = 'SN2'; R.push('Primary cations are too unstable for SN1/E1; with a weak nucleophile the reaction is essentially very slow SN2.'); }
    } else if (d === 2) {
      if (sB) { mech = 'E2'; also = bulky ? [] : ['SN2']; R.push('Secondary halide + strong base → E2 wins' + (bulky ? ' (bulky base cannot do SN2)' : ' (SN2 competes, but E2 is favoured, esp. with heat)') + '.'); }
      else if (sN) { mech = 'SN2'; R.push('Secondary halide + good nucleophile that is only weakly basic (' + nuName + ') → SN2' + (protic ? ' (polar protic solvent slows it by H-bonding the nucleophile)' : ' (polar aprotic solvent speeds it up)') + '.'); }
      else { mech = heat ? 'E1' : 'SN1'; also = [heat ? 'SN1' : 'E1']; R.push('Secondary halide + weak nucleophile/base: the carbocation route (SN1/E1) in a protic solvent. ' + (heat ? 'Heat favours elimination (E1, entropy).' : 'Low temperature favours substitution (SN1).')); if (!protic) R.push('A polar aprotic solvent does not stabilise the carbocation, so this is slow.'); }
    } else {
      if (sB) { mech = 'E2'; R.push('Tertiary halide + strong base → E2 (SN2 impossible: too crowded).'); }
      else { mech = heat ? 'E1' : 'SN1'; also = [heat ? 'SN1' : 'E1']; R.push('Tertiary halide: SN2 is impossible, but the 3° carbocation is stable → SN1/E1. ' + (heat ? 'Heat favours E1.' : 'Cool conditions favour SN1.')); if (!protic) R.push('Polar protic solvent would help ionisation even more.'); }
    }
    if (!inf.hasBetaH && (mech === 'E1' || mech === 'E2')) { mech = 'SN2'; R.push('No β-hydrogen available → elimination is impossible; substitution instead.'); }
    return { mech, also, reasons: R };
  }

  function findRearr(G, inf) {
    const { ca, cN, hN } = inf;
    const degCa = cN(ca).length;
    if (degCa >= 3) return null;
    let best = null;
    cN(ca).forEach(c => {
      const nC = cN(c).length;
      if (hN(c).length && nC > degCa) { const cand = { type: 'H', c, newDeg: nC }; if (!best || cand.newDeg > best.newDeg) best = cand; }
      cN(c).forEach(d => {
        if (d === ca) return;
        const isMe = G.adj[d].length === 4 && G.adj[d].filter(e => G.atoms[e.j].el === 'H').length === 3;
        if (!isMe) return;
        const nd = nC - 1;
        if (nd > degCa) { const cand = { type: 'Me', c, d, newDeg: nd }; if (!best || cand.newDeg > best.newDeg) best = cand; }
      });
    });
    return best;
  }

  /* ======================= stereo helpers ======================= */
  function dihedralDeg(p0, p1, p2, p3) {
    const b1 = p1.clone().sub(p0), b2 = p2.clone().sub(p1), b3 = p3.clone().sub(p2);
    const n1 = new V3().crossVectors(b1, b2), n2 = new V3().crossVectors(b2, b3);
    const m1 = new V3().crossVectors(n1, b2.clone().normalize());
    return Math.atan2(m1.dot(n2), n1.dot(n2)) * 180 / Math.PI;
  }
  // graph of what is actually bonded in a frame (bond order >= 0.75), with positions
  function stageGraph(fr, atoms, bonds) {
    const inc = new Set(), bl = [];
    bonds.forEach((b, i) => { const v = fr.bo[i] || 0; if (v >= 0.75) { bl.push({ a: b.a, b: b.b, o: Math.round(v) }); inc.add(b.a); inc.add(b.b); } });
    const idx = {}, at = [];
    atoms.forEach((a, i) => { if (inc.has(i)) { idx[i] = at.length; at.push({ el: a.el }); } });
    const G = { atoms: at, bonds: bl.map(b => ({ a: idx[b.a], b: idx[b.b], o: b.o })) }; buildAdj(G);
    const pos = at.map(() => null); Object.keys(idx).forEach(i => { pos[idx[i]] = fr.pos[i]; });
    return { G, pos, idx };
  }
  function ezLabel(G, pos, a, b) {
    const top = (x, y) => {
      const ns = G.adj[x].filter(e => e.j !== y); if (ns.length !== 2) return null;
      const c = Chem.cmpLevels(Chem.levelsOf(G, x, ns[0].j), Chem.levelsOf(G, x, ns[1].j));
      return c === 0 ? null : (c > 0 ? ns[0].j : ns[1].j);
    };
    const pa = top(a, b), pb = top(b, a); if (pa === null || pb === null) return null;
    return Math.abs(dihedralDeg(pos[pa], pos[a], pos[b], pos[pb])) < 90 ? 'Z' : 'E';
  }

  /* ======================= major / minor product analysis ======================= */
  const subDig = n => String(n).split('').map(d => '₀₁₂₃₄₅₆₇₈₉'[d]).join('');
  const cloneG = G => ({ atoms: G.atoms.map(a => ({ el: a.el })), bonds: G.bonds.map(b => ({ a: b.a, b: b.b, o: b.o })) });
  function prune(P, rm) {
    const map = {}; const atoms = [];
    P.atoms.forEach((a, i) => { if (!rm.has(i)) { map[i] = atoms.length; atoms.push({ el: a.el }); } });
    const bonds = P.bonds.filter(b => !rm.has(b.a) && !rm.has(b.b)).map(b => ({ a: map[b.a], b: map[b.b], o: b.o }));
    const R = { atoms, bonds }; buildAdj(R); return R;
  }
  function condensed(P) {
    buildAdj(P);
    const heavy = P.atoms.map((a, i) => a.el !== 'H' ? i : -1).filter(i => i >= 0);
    const hc = i => P.adj[i].filter(e => P.atoms[e.j].el === 'H').length;
    const nbr = i => P.adj[i].filter(e => P.atoms[e.j].el !== 'H');
    const lab = i => P.atoms[i].el + (hc(i) ? 'H' + (hc(i) > 1 ? subDig(hc(i)) : '') : '');
    let root = heavy.find(i => nbr(i).length === 1 && P.atoms[i].el === 'C'); if (root === undefined) root = heavy[0];
    const size = (i, p) => 1 + nbr(i).filter(e => e.j !== p).reduce((s, e) => s + size(e.j, i), 0);
    const bsym = o => o === 2 ? '=' : o >= 3 ? '≡' : '';
    const pr = (i, p) => {
      let out = lab(i);
      const kids = nbr(i).filter(e => e.j !== p).sort((a, b) => (size(a.j, i) - size(b.j, i)) || ((P.atoms[a.j].el === 'C' ? 0 : 1) - (P.atoms[b.j].el === 'C' ? 0 : 1)));
      if (!kids.length) return out;
      const last = kids.pop(), groups = {}, order = [];
      kids.forEach(e => { const t = bsym(e.o) + pr(e.j, i); if (!groups[t]) { groups[t] = 0; order.push(t); } groups[t]++; });
      order.forEach(t => { out += '(' + t + ')' + (groups[t] > 1 ? subDig(groups[t]) : ''); });
      return out + bsym(last.o) + pr(last.j, i);
    };
    return pr(root, -1);
  }
  function canonKey(P) {
    buildAdj(P);
    const heavy = P.atoms.map((a, i) => a.el !== 'H' ? i : -1).filter(i => i >= 0);
    const nb = i => P.adj[i].filter(e => P.atoms[e.j].el !== 'H');
    let lab = {}; heavy.forEach(i => lab[i] = P.atoms[i].el + P.adj[i].filter(e => P.atoms[e.j].el === 'H').length);
    const hash = str => { let h = 5381; for (let k = 0; k < str.length; k++) h = ((h << 5) + h + str.charCodeAt(k)) | 0; return (h >>> 0).toString(36); };
    for (let r = 0; r < 6; r++) { const nl = {}; heavy.forEach(i => nl[i] = hash(lab[i] + '(' + nb(i).map(e => e.o + lab[e.j]).sort().join(',') + ')')); lab = nl; }
    return heavy.map(i => lab[i]).sort().join('|');
  }
  function shiftAtom(G, rr) { return rr.type === 'H' ? G.adj[rr.c].find(e => G.atoms[e.j].el === 'H').j : rr.d; }
  function applyShift(P, ca, rr, m) {
    const b = P.bonds.find(b => (b.a === rr.c && b.b === m) || (b.b === rr.c && b.a === m)); if (b) { b.a = ca; b.b = m; }
  }
  const CONJ = { HO: 'H₂O', MeO: 'CH₃OH', EtO: 'CH₃CH₂OH', tBuO: '(CH₃)₃COH', CN: 'HCN', I: 'HI', HS: 'H₂S', H2O: 'H₃O⁺', MeOH: 'CH₃OH₂⁺' };
  const NU_KIND = { HO: 'alcohol', H2O: 'alcohol', MeO: 'ether', EtO: 'ether', tBuO: 'ether', MeOH: 'ether', CN: 'nitrile', I: 'alkyl iodide', HS: 'thiol' };

  function mechShares(inf, nu, solvent, temp) {
    const heat = temp === 'high', sB = nu.strongBase, sN = nu.strongNu, bulky = !!nu.bulky, d = inf.deg;
    let sh = {};
    if (d === 0) sh = { SN2: 1 };
    else if (d === 1) {
      if (inf.neopentyl) sh = (!sN && !sB && solvent === 'protic') ? { SN1: 1 } : { SN2: 1 };
      else if (sB && bulky) sh = { E2: 0.8, SN2: 0.2 };
      else if (sB) sh = heat ? { SN2: 0.7, E2: 0.3 } : { SN2: 0.9, E2: 0.1 };
      else sh = { SN2: 1 };
    } else if (d === 2) {
      if (sB) sh = bulky ? { E2: 0.95, SN2: 0.05 } : heat ? { E2: 0.85, SN2: 0.15 } : { E2: 0.7, SN2: 0.3 };
      else if (sN) sh = { SN2: 0.95, E2: 0.05 };
      else sh = heat ? { E1: 0.6, SN1: 0.4 } : { SN1: 0.65, E1: 0.35 };
    } else {
      if (sB) sh = { E2: 0.95, SN1: 0.05 };
      else sh = heat ? { E1: 0.65, SN1: 0.35 } : { SN1: 0.8, E1: 0.2 };
    }
    if (!inf.hasBetaH) { delete sh.E1; delete sh.E2; }
    const tot = Object.values(sh).reduce((a, b) => a + b, 0) || 1;
    Object.keys(sh).forEach(k => sh[k] /= tot);
    return sh;
  }

  function outcomes(G0, nu, solvent, temp, allowRearr, mirror) {
    const G = cloneG(G0); buildAdj(G);
    const inf = analyze(G); if (!inf) return [];
    const sh = mechShares(inf, nu, solvent, temp);
    const rr = allowRearr !== false ? findRearr(G, inf) : null;
    const m0 = rr ? shiftAtom(G, rr) : -1;
    const engineOrder = inf.cN(inf.ca).filter(c => inf.hN(c).length).map(c => ({ c, nsub: inf.cN(c).length - 1 }))
      .sort((x, y) => (nu.bulky ? x.nsub - y.nsub : y.nsub - x.nsub)).map(x => x.c);
    const list = [];
    Object.keys(sh).forEach(mech => {
      const isSN = mech[0] === 'S';
      const ro = (mech === 'SN1' || mech === 'E1') && rr ? [{ r: true, f: inf.neopentyl ? 1 : 0.8 }, { r: false, f: inf.neopentyl ? 0 : 0.2 }] : [{ r: false, f: 1 }];
      ro.forEach(o => {
        if (o.f <= 0) return;
        const useRR = o.r ? rr : null;
        const base = cloneG(G);
        if (useRR) applyShift(base, inf.ca, useRR, m0);
        buildAdj(base);
        const cc = useRR ? useRR.c : inf.ca;
        if (isSN) {
          const P = cloneG(base); const nuG = parseSmiles(nu.smiles); const off = P.atoms.length;
          nuG.atoms.forEach(a => P.atoms.push({ el: a.el })); nuG.bonds.forEach(b => P.bonds.push({ a: b.a + off, b: b.b + off, o: b.o }));
          P.bonds.push({ a: off + nu.attack, b: cc, o: 1 });
          const rm = new Set([inf.lg]);
          if (nu.neutral) { const h = nuG.adj[nu.attack].find(e => nuG.atoms[e.j].el === 'H'); if (h) rm.add(off + h.j); }
          const R = prune(P, rm);
          list.push({ mech, rearr: o.r, pick: 0, w: sh[mech] * o.f, formula: condensed(R), key: mech + canonKey(R), kind: NU_KIND[nu.id] || 'substitution product', animates: true,
            by: (nu.neutral ? 'H⁺ and ' : '') + G.atoms[inf.lg].el + '⁻' });
        } else {
          const betas = [];
          base.adj[cc].forEach(e => { if (base.atoms[e.j].el === 'C' && base.adj[e.j].some(x => base.atoms[x.j].el === 'H')) betas.push(e.j); });
          const prods = betas.map(bc => {
            const P = cloneG(base); buildAdj(P);
            const h = P.adj[bc].find(e => P.atoms[e.j].el === 'H').j;
            P.bonds.find(b => (b.a === cc && b.b === bc) || (b.a === bc && b.b === cc)).o = 2;
            const R = prune(P, new Set([inf.lg, h]));
            const cs = x => R.adj[x].filter(e => R.atoms[e.j].el === 'C').length;
            // positions of cc,bc in R after pruning shift indices: recompute substitution from graph
            let sub = 0; R.bonds.forEach(b => { if (b.o === 2 && R.atoms[b.a].el === 'C' && R.atoms[b.b].el === 'C') sub = cs(b.a) - 1 + cs(b.b) - 1; });
            return { bc, R, sub };
          });
          const wts = prods.map(p => Math.pow(5, nu.bulky && mech === 'E2' ? -p.sub : p.sub));
          const wt = wts.reduce((a, b) => a + b, 0) || 1;
          const names = ['ethene', 'monosubstituted', 'disubstituted', 'trisubstituted', 'tetrasubstituted'];
          const maxSub = Math.max(...prods.map(p => p.sub)), minSub = Math.min(...prods.map(p => p.sub));
          prods.forEach((p, i) => {
            const zait = p.sub === maxSub, hof = p.sub === minSub;
            const tag = prods.length > 1 && maxSub !== minSub ? (zait ? ' · Zaitsev' : hof ? ' · Hofmann' : '') : '';
            const pk = !o.r ? Math.max(0, engineOrder.indexOf(p.bc)) : 0;
            list.push({ mech, rearr: o.r, pick: pk, w: sh[mech] * o.f * wts[i] / wt, formula: condensed(p.R), key: mech + canonKey(p.R),
              kind: (p.sub === 0 ? 'ethene' : names[Math.min(4, p.sub)] + ' alkene') + tag, animates: o.r ? betas[i] === inf.ca : true,
              by: (CONJ[nu.id] || 'H–base') + ' and ' + G.atoms[inf.lg].el + '⁻' });
          });
        }
      });
    });
    // merge equivalent products
    const merged = {};
    list.forEach(o => {
      const m = merged[o.key];
      if (!m) { merged[o.key] = o; return; }
      const w = m.w + o.w, an = m.animates || o.animates;
      merged[o.key] = (o.rearr && !m.rearr) ? Object.assign({}, o) : m;   // prefer showing the rearranged pathway
      merged[o.key].w = w; merged[o.key].animates = an;
    });
    // ---- stereoisomers: R/S for new stereocentres, E/Z for alkenes (from the real 3D geometry) ----
    const gcopy = () => { const g = { atoms: G0.atoms.map(a => ({ el: a.el, charge: a.charge || 0, lp: !!a.lp })), bonds: G0.bonds.map(b => ({ a: b.a, b: b.b, o: b.o })) }; buildAdj(g); return g; };
    const expanded = [];
    Object.values(merged).forEach(o => {
      const ob = { rearr: o.rearr, pick: o.pick, mirror: !!mirror };
      try {
        if (o.mech === 'SN2') {
          const sc = build(gcopy(), nu, 'SN2', ob); o.cip = sc.stereo.to; o.cipFrom = sc.stereo.from; expanded.push(o);
        } else if (o.mech === 'SN1') {
          const a = build(gcopy(), nu, 'SN1', ob), b = build(gcopy(), nu, 'SN1', Object.assign({ face: 'flip' }, ob));
          if (a.stereo.to && b.stereo.to && a.stereo.to !== b.stereo.to)
            [a, b].forEach((sc, i) => expanded.push(Object.assign({}, o, { w: o.w / 2, face: i ? 'flip' : undefined, cip: sc.stereo.to, racemic: true, key: o.key + sc.stereo.to })));
          else { o.cip = a.stereo.to; expanded.push(o); }
        } else {
          const found = {};
          for (let h = 0; h < 3; h++) {
            try { const sc = build(gcopy(), nu, o.mech, Object.assign({ hSel: h }, ob)); const ez = sc.stereo.ez; if (!ez) break; if (found[ez] === undefined) found[ez] = h; }
            catch (e) { break; }
          }
          const ks = Object.keys(found);
          if (ks.length === 2) ['E', 'Z'].forEach(k => expanded.push(Object.assign({}, o, { w: o.w * (k === 'E' ? 0.8 : 0.2), ez: k, hSel: found[k], key: o.key + k })));
          else if (ks.length === 1) { o.ez = ks[0]; o.hSel = found[ks[0]]; o.stereospecific = o.mech === 'E2'; expanded.push(o); }
          else expanded.push(o);
        }
      } catch (e) { expanded.push(o); }
    });
    const out = expanded.sort((a, b) => b.w - a.w);
    const tot = out.reduce((a, b) => a + b.w, 0) || 1;
    // largest-remainder rounding so the percentages always add up to exactly 100
    out.forEach(o => { o.raw = o.w / tot * 100; o.pct = Math.floor(o.raw); });
    let left = 100 - out.reduce((a, o) => a + o.pct, 0);
    out.slice().sort((a, b) => (b.raw - b.pct) - (a.raw - a.pct)).forEach(o => { if (left > 0) { o.pct++; left--; } });
    out.forEach((o, i) => { o.role = i === 0 ? (out.length === 1 || o.pct >= 97 ? 'only' : 'major') : (o.pct >= 10 ? 'minor' : 'trace'); });
    return out.filter(o => o.pct > 0);
  }

  function build(G0, nu, mech, opts) {
    opts = opts || {};
    const inf = analyze(G0);
    if (!inf) throw new Error('Needs an alkyl halide: a carbon bonded to Cl, Br or I.');
    if (!Chem.isTree(G0)) throw new Error('Rings are not supported by the reaction animator — use an acyclic alkyl halide.');
    const pos0 = embedTree(G0, inf.ca, inf.lg);
    if (pos0.some(p => !p)) throw new Error('Please sketch a single connected molecule.');
    if (opts.mirror) pos0.forEach(p => { p.x = -p.x; });   // mirror image of the substrate (other enantiomer)
    const first = run(G0, inf, nu, mech, opts, pos0, null);
    const second = run(G0, inf, nu, mech, opts, pos0, first.approach);
    second.approach = first.approach;
    return second;
  }

  function run(G, inf, nu, mech, opts, pos0, appr) {
    const { lg, ca } = inf;
    const n0 = G.atoms.length;
    const nuG = parseSmiles(nu.smiles);
    const posN = embedTree(nuG, nu.attack, undefined);
    const A = n0 + nu.attack;
    const atoms = G.atoms.map(a => ({ el: a.el, lp: !!a.lp })).concat(nuG.atoms.map(a => ({ el: a.el, lp: !!a.lp, nu: true })));
    const N = atoms.length;
    const base = pos0.map(p => p.clone()).concat(posN.map(p => p.clone()));
    const bonds = G.bonds.map(b => ({ a: b.a, b: b.b })).concat(nuG.bonds.map(b => ({ a: b.a + n0, b: b.b + n0 })));
    const bo0 = G.bonds.map(b => b.o).concat(nuG.bonds.map(b => b.o));
    const bidx = (i, j) => { let k = bonds.findIndex(b => (b.a === i && b.b === j) || (b.a === j && b.b === i)); if (k < 0) { bonds.push({ a: i, b: j }); bo0.push(0); k = bonds.length - 1; } return k; };

    /* ---- rigid groups with hierarchy ---- */
    const groups = [{ pivot: new V3(), parent: -1 }];
    const atomG = new Array(N).fill(0);
    const addGroup = (pivot, parent) => { groups.push({ pivot: pivot.clone(), parent }); return groups.length - 1; };
    const sub = (root, from) => { const out = [], st = [[root, from]]; while (st.length) { const [x, p] = st.pop(); out.push(x); G.adj[x].forEach(e => { if (e.j !== p) st.push([e.j, x]); }); } return out; };
    const gX = addGroup(base[lg], -1); atomG[lg] = gX;
    const L1 = {}, L2 = {};
    G.adj[ca].forEach(e => { if (e.j === lg) return; const id = addGroup(base[ca], 0); sub(e.j, ca).forEach(a => atomG[a] = id); L1[e.j] = id; });
    const L1ids = Object.keys(L1).map(Number);
    L1ids.forEach(c => G.adj[c].forEach(e => { if (e.j === ca) return; const id = addGroup(base[c], L1[c]); sub(e.j, c).forEach(a => atomG[a] = id); L2[e.j] = id; }));
    const gN = addGroup(base[A], -1);
    for (let k = n0; k < N; k++) atomG[k] = gN;
    const gNH = {};
    nuG.adj[nu.attack].forEach(e => { if (nuG.atoms[e.j].el === 'H') { const id = addGroup(base[A], gN); atomG[n0 + e.j] = id; gNH[n0 + e.j] = id; } });

    /* ---- state ---- */
    const st = { q: groups.map(() => new Q()), t: groups.map(() => new V3()), bo: bo0.slice() };
    const stages = [];
    function push(title, text, arrows, orbs) {
      stages.push({ q: st.q.map(x => x.clone()), t: st.t.map(x => x.clone()), bo: st.bo.slice(), title, text, arrows: arrows || [], orbs: orbs || [] });
    }
    function worldPos(S, i) {
      const p = base[i].clone(); let gid = atomG[i];
      while (gid >= 0) { const G_ = groups[gid]; p.sub(G_.pivot).applyQuaternion(S.q[gid]).add(G_.pivot).add(S.t[gid]); gid = G_.parent; }
      return p;
    }
    const W = i => worldPos(st, i);
    function placeNu(target, side, dist) {
      st.q[gN] = new Q().setFromUnitVectors(Z, side.clone().negate());
      st.t[gN] = target.clone().addScaledVector(side, dist);
    }
    function moveAtomTo(gid, atomIdx, target) {
      const y = target.clone(); const chain = []; let p = groups[gid].parent;
      while (p >= 0) { chain.push(p); p = groups[p].parent; }
      for (let k = chain.length - 1; k >= 0; k--) {
        const Gp = groups[chain[k]];
        y.sub(Gp.pivot).sub(st.t[chain[k]]).applyQuaternion(st.q[chain[k]].clone().invert()).add(Gp.pivot);
      }
      st.q[gid] = new Q(); st.t[gid] = y.sub(base[atomIdx]);
    }
    let drift = Z.clone();
    const lgMove = d => { st.t[gX] = drift.clone().multiplyScalar(d); };
    function branch(c, k, align) {
      const d0 = base[c].clone().sub(base[ca]).normalize();
      const d1 = new V3(d0.x, d0.y, d0.z * k);
      if (d1.lengthSq() < 1e-6) d1.set(0, 0, 1e-3);
      d1.normalize();
      const q = new Q().setFromUnitVectors(d0, d1);
      if (align) q.multiply(new Q().setFromAxisAngle(d0, align));
      st.q[L1[c]] = q;
    }
    const branches = (k, alignMap, except) => L1ids.forEach(c => { if (except && except.has(c)) return; branch(c, k, (alignMap && alignMap[c]) || 0); });
    function plan(c, removed, f, tilt) {
      const q1 = st.q[L1[c]];
      const nb = Z.clone().applyQuaternion(q1.clone().invert());
      const e = base[ca].clone().sub(base[c]).normalize();
      const others = G.adj[c].map(x => x.j).filter(j => j !== ca && !removed.has(j));
      if (others.length !== 2) return;
      const v = others.map(j => base[j].clone().sub(base[c]).normalize());
      const ep = e.clone().addScaledVector(nb, -e.dot(nb)).normalize();
      let t1 = ep.clone().applyAxisAngle(nb, 2 * Math.PI / 3), t2 = ep.clone().applyAxisAngle(nb, -2 * Math.PI / 3);
      if (v[0].dot(t1) + v[1].dot(t2) < v[0].dot(t2) + v[1].dot(t1)) { const s = t1; t1 = t2; t2 = s; }
      [t1, t2].forEach((tg, k) => {
        const target = tg.clone().addScaledVector(nb, tilt).normalize();
        const dir = v[k].clone().lerp(target, f).normalize();
        st.q[L2[others[k]]] = new Q().setFromUnitVectors(v[k], dir);
      });
    }
    function alignAngle(c, h) {
      const axis = base[c].clone().sub(base[ca]).normalize();
      const pp = v => v.clone().addScaledVector(axis, -v.dot(axis));
      const vx = pp(base[lg].clone().sub(base[ca])), vh = pp(base[h].clone().sub(base[c]));
      const ang = Math.atan2(axis.dot(new V3().crossVectors(vx, vh)), vx.dot(vh));
      let d = Math.PI - ang; while (d > Math.PI) d -= 2 * Math.PI; while (d < -Math.PI) d += 2 * Math.PI;
      return d;
    }
    const lgEl = atoms[lg].el, nuEl = atoms[A].el;
    const Lnu = bondLen(nuEl, 'C', 1), LAH = bondLen(nuEl, 'H', 1);
    const O = new V3();
    const ordinal = d => ['methyl', 'primary (1°)', 'secondary (2°)', 'tertiary (3°)'][Math.min(3, d)];
    const bCaLg = bidx(ca, lg);
    let approach = null;
    let regioTxt = '';
    const mkRegio = (cands, pick) => {
      const hi = Math.max(...cands.map(c => c.nsub)), lo = Math.min(...cands.map(c => c.nsub));
      if (hi === lo) return 'Only one kind of β-H is available, so there is a single alkene.';
      if (pick.nsub === hi) return nu.bulky ? 'This route removes the H that gives the more substituted alkene (Zaitsev) — the minor path for a bulky base.' : 'It removes the H that gives the most substituted alkene (Zaitsev) — the major path.';
      return nu.bulky ? 'The bulky base takes the most accessible H, giving the less substituted alkene (Hofmann) — the major path for bulky bases.' : 'This route removes an H that gives the less substituted alkene (Hofmann) — the minor path.';
    };
    const farNu = () => { const T = appr ? appr.target : O, S = appr ? appr.side : new V3(0, 0, -1); placeNu(T, S, FAR); };
    const deprot = () => {
      if (!nu.neutral) return;
      const hN = Object.keys(gNH).map(Number)[0]; if (hN === undefined) return;
      const Aw = W(A), Hw = W(hN), dir = Hw.clone().sub(Aw).normalize();
      const prev = stages[stages.length - 1];
      prev.arrows = [{ from: { mid: [A, hN] }, to: { atom: A } }];
      moveAtomTo(gNH[hN], hN, Hw.clone().addScaledVector(dir, 3.2));
      st.bo[bidx(A, hN)] = 0;
      push('Final step — a base removes H⁺', 'The oxonium ion is acidic. A solvent molecule takes the H⁺ (shown leaving) and the O–H bonding pair stays on oxygen, so the + disappears from O. Neutral product formed.', [], []);
    };

    /* ================= SN2 ================= */
    if (mech === 'SN2') {
      const side = new V3(0, 0, -1);
      farNu();
      const arr = [{ from: { atom: A }, to: { atom: ca } }, { from: { mid: [ca, lg] }, to: { atom: lg } }];
      push('Reactants — backside approach',
        `${nu.full} (${nu.name}) approaches the carbon from the side opposite ${lgEl}, so its lone pair meets the C–${lgEl} σ* orbital. Nothing has reacted yet, so there are no charges on the carbon.`, arr);
      placeNu(O, side, 2.35); lgMove(0.5); branches(0);
      st.bo[bidx(A, ca)] = 0.5; st.bo[bCaLg] = 0.5;
      push('Transition state — both bonds partial',
        `One concerted step: the new ${nuEl}···C bond is half formed while the C···${lgEl} bond is half broken. Carbon is momentarily five-coordinate with its other three groups flattened into a plane. Watch the δ− on both the nucleophile and the leaving group, and the carbon staying neutral. Rate = k[R–X][Nu] (bimolecular).`, arr);
      placeNu(O, side, Lnu); lgMove(3.4); branches(-1);
      st.bo[bidx(A, ca)] = 1; st.bo[bCaLg] = 0;
      push('Products — Walden inversion',
        `${lgEl} leaves with the bonding pair → ${lgEl}⁻ (a − appears). The three remaining groups have flipped like an umbrella in the wind = inversion of configuration. ${nu.neutral ? 'The neutral nucleophile donated its lone pair, so it ends up with a + (oxonium).' : 'The nucleophile gave up its negative charge to form the new bond.'}`, []);
      deprot();
      approach = { target: O.clone(), side };
    }

    /* ================= SN1 / E1 (shared carbocation formation) ================= */
    let rr = null, cc = ca, ccSide = new V3(0, 0, -1);
    if (mech === 'SN1' || mech === 'E1') {
      rr = opts.rearr !== false ? findRearr(G, inf) : null;
      if (rr) { const dc = base[rr.c].clone().sub(base[ca]); dc.z = 0; dc.normalize(); drift = Z.clone().multiplyScalar(0.8).addScaledVector(dc, -0.6).normalize(); }
      else if (opts.face === 'flip' && L1ids.length) { const d0 = base[L1ids[0]].clone().sub(base[ca]); d0.z = 0; d0.normalize(); drift = Z.clone().multiplyScalar(0.5).addScaledVector(d0, -0.85).normalize(); }
      const alignC = rr ? alignAngle(rr.c, rr.type === 'H' ? bestH(rr.c) : rr.d) : 0;
      function bestH(c) { let best = -1, bv = 1e9; G.adj[c].forEach(e => { if (G.atoms[e.j].el === 'H') { const a = Math.abs(alignAngle(c, e.j)); if (a < bv) { bv = a; best = e.j; } } }); return best; }
      const mIdx = rr ? (rr.type === 'H' ? bestH(rr.c) : rr.d) : -1;
      const amap = f => rr ? { [rr.c]: alignC * f } : null;
      // nucleophile (SN1) or base (E1) waits far away
      farNu();
      push('Reactant — the C–' + lgEl + ' bond is polarised',
        `Because ${lgEl} is more electronegative than carbon, C–${lgEl} is polar (C slightly δ+, ${lgEl} slightly δ−). The charge tracker below starts counting once the bond actually stretches. The ${nu.full} is not involved yet — SN1/E1 start with the leaving group alone (unimolecular).`,
        [{ from: { mid: [ca, lg] }, to: { atom: lg } }]);
      lgMove(0.7); branches(0.5, amap(0.5)); st.bo[bCaLg] = 0.5;
      push('Ionisation — rate-determining step',
        `The C–${lgEl} bond stretches (half-broken). Charge separation grows: δ+ builds on carbon, δ− on ${lgEl}. The carbon starts to flatten from tetrahedral towards trigonal planar. A polar protic solvent stabilises this separation.`,
        [{ from: { mid: [ca, lg] }, to: { atom: lg } }]);
      lgMove(3.2); branches(0, amap(1)); st.bo[bCaLg] = 0;
      const dir0 = ordinal(inf.deg);
      const orb0 = [{ atom: ca, axis: Z.clone(), op: 1 }];
      push(`Carbocation formed — ${dir0} C⁺`,
        `${lgEl} left with both electrons: ${lgEl}⁻ (−) and a carbocation (+). The + carbon is sp², planar, with an EMPTY p orbital (the two lobes). More alkyl groups next to it donate electron density by hyperconjugation: the ${dir0} cation is ${inf.deg >= 3 ? 'well stabilised' : inf.deg === 2 ? 'moderately stabilised' : 'poorly stabilised'}.`,
        rr ? [{ from: { mid: [rr.c, mIdx] }, to: { atom: ca } }] : (mech === 'SN1' ? [{ from: { atom: A }, to: { atom: ca } }] : []), orb0);
      cc = ca;
      if (rr) {
        const c = rr.c, m = mIdx, mg = L2[m], Lm = bondLen('C', atoms[m].el, 1);
        const rm = new Set([m]);
        const cb = W(c);
        const mid = cb.clone().multiplyScalar(0.5);
        moveAtomTo(mg, m, mid.clone().add(new V3(0, 0, rr.type === 'H' ? -0.95 : -1.3)));
        plan(c, rm, 0.5, 0);
        st.bo[bidx(m, ca)] = 0.5; st.bo[bidx(m, c)] = 0.5;
        const word = rr.type === 'H' ? 'hydride (H with its bonding pair)' : 'methyl group (with its bonding pair)';
        const catNew = ordinal(rr.newDeg);
        push(rr.type === 'H' ? 'Rearrangement TS — 1,2-hydride shift' : 'Rearrangement TS — 1,2-methyl shift',
          `The ${dir0} cation is not the end of the road. A neighbouring ${word} slides across to the empty p orbital, bridging both carbons. Watch the + get shared: both carbons show δ+ while the migrating group sits half-bonded to each.`,
          [{ from: { mid: [c, m] }, to: { atom: ca } }]);
        moveAtomTo(mg, m, new V3(0, 0, -Lm));
        plan(c, rm, 1, 0);
        branches(-1, null, new Set([c])); branch(c, 0, alignC);
        st.bo[bidx(m, c)] = 0; st.bo[bidx(m, ca)] = 1;
        push(`The + has moved — now a ${catNew} carbocation`,
          `The group has landed on the old cation carbon (now neutral, tetrahedral again) and the + has moved to the neighbouring carbon. The new carbocation is ${catNew}: more substituted, so more stable. Rearrangement happens because it is downhill in energy — this is why SN1/E1 can give a different carbon skeleton than you started with.`,
          mech === 'SN1' ? [{ from: { atom: A }, to: { atom: c } }] : [], [{ atom: c, axis: Z.clone(), op: 1 }]);
        cc = c;
      }
      ccSide = rr ? Z.clone() : new V3(0, 0, -1);
      if (opts.face === 'flip') ccSide.negate();
      const ccLabel = ordinal(rr ? rr.newDeg : inf.deg);

      if (mech === 'SN1') {
        const Tcc = W(cc);
        if (!appr || (appr.target.distanceTo(Tcc) > 0.01)) { /* second pass will fix start */ }
        placeNu(Tcc, ccSide, 2.55);
        st.bo[bidx(A, cc)] = 0.5;
        push('Nucleophile attacks the empty p orbital',
          `${nu.full} donates its lone pair into the empty p orbital of the + carbon (it can attack from EITHER face — that is why SN1 gives a racemic mixture). The + on carbon is being neutralised as the new bond forms; ${nu.neutral ? 'the nucleophile will become +' : 'the nucleophile’s − is being used up'}.`,
          [{ from: { atom: A }, to: { atom: cc } }], [{ atom: cc, axis: Z.clone(), op: 0.6 }]);
        placeNu(Tcc, ccSide, Lnu);
        st.bo[bidx(A, cc)] = 1;
        if (cc === ca) branches(ccSide.z < 0 ? -1 : 1); else { plan(cc, new Set([mIdx]), 1, ccSide.z > 0 ? -0.35 : 0.35); }
        push('Substitution product',
          `New C–${nuEl} bond formed; carbon is sp³ again. Charges: ${nu.neutral ? `${nuEl} now carries + (it shared its lone pair)` : 'overall neutral product'}, and ${lgEl}⁻ is the spectator ion left behind.`, []);
        deprot();
        approach = { target: Tcc.clone(), side: ccSide.clone() };
      } else { // E1
        // choose beta carbon & H
        const cands = [];
        let betaC, hAt, hg, bondCC;
        if (cc === ca) {
          inf.cN(ca).forEach(c => { const hs = inf.hN(c); if (hs.length) cands.push({ c, nsub: inf.cN(c).length - 1, hs }); });
          cands.sort((x, y) => (nu.bulky ? x.nsub - y.nsub : y.nsub - x.nsub));
          if (!cands.length) throw new Error('E1 needs a hydrogen on a carbon next to the cation. ' + (inf.neopentyl ? 'Neopentyl has none until the methyl shift happens — tick “allow carbocation rearrangement”.' : 'This substrate has none, so elimination cannot occur.'));
          const pick = cands[Math.min(opts.pick || 0, cands.length - 1)]; betaC = pick.c; regioTxt = mkRegio(cands, pick);
          if (opts.hSel !== undefined) { hAt = pick.hs[opts.hSel]; if (hAt === undefined) throw new Error('no such hydrogen'); }
          else { let bz = -1; pick.hs.forEach(h => { const dz = Math.abs(W(h).sub(W(betaC)).normalize().z); if (dz > bz) { bz = dz; hAt = h; } }); }
          hg = L2[hAt]; bondCC = bidx(ca, betaC);
        } else {
          // cation on old beta carbon; remove an H from the old cation carbon (ca)
          betaC = ca; regioTxt = 'It removes a β-H from the carbon next to the NEW + (the one the shift just created), giving the more substituted alkene.';
          hAt = inf.hN(ca)[opts.hSel || 0]; if (hAt === undefined) throw new Error('no such hydrogen'); hg = L1[hAt]; bondCC = bidx(ca, cc);
        }
        if (hAt === undefined) throw new Error('No β-hydrogen to eliminate.');
        const Hw = W(hAt), Cbw = W(betaC);
        const side = Hw.clone().sub(Cbw).normalize();
        approach = { target: Hw.clone(), side: side.clone() };
        const bAH = bidx(A, hAt), bCH = bidx(betaC, hAt);
        placeNu(Hw, side, 3.1);
        const arr = [{ from: { atom: A }, to: { atom: hAt } }, { from: { mid: [betaC, hAt] }, to: { mid: [cc, betaC] } }];
        push('Base approaches a β-hydrogen',
          `${nu.full} is not attacking carbon — it grabs a hydrogen from the carbon next to the + (a β-H). ${regioTxt} The C–H bonding pair is about to become the new π bond.`,
          arr, [{ atom: cc, axis: Z.clone(), op: 1 }]);
        const Hts = W(hAt).clone().addScaledVector(side, 0.3);
        if (cc === ca) { plan(betaC, new Set([hAt]), 0.5, 0); } else { branches(-0.5, null, new Set([cc, hAt])); }
        const HwT = W(hAt); placeNu(HwT.clone().addScaledVector(side, 0.3), side, 1.3);
        moveAtomTo(hg, hAt, HwT.clone().addScaledVector(side, 0.3));
        st.bo[bAH] = 0.5; st.bo[bCH] = 0.5; st.bo[bondCC] = 1.5;
        push('E1 transition state — proton half-transferred',
          `The H is half-way between carbon and the base. The C–H electrons are flowing into the C=C π bond, so the + on carbon is fading (δ+) while the base picks up a δ+ too (neutral base) or loses some − (anionic base).`, arr, [{ atom: cc, axis: Z.clone(), op: 0.7 }]);
        // final
        if (cc === ca) plan(betaC, new Set([hAt]), 1, 0); else { branches(0, null, new Set([cc, hAt])); if (mIdx >= 0) { const uc = base[cc].clone().sub(base[ca]); uc.z = 0; uc.normalize(); } }
        const Hw3 = W(hAt);
        const Af = Hw3.clone().addScaledVector(side, 2.6), Hf = Af.clone().addScaledVector(side, -LAH);
        if (cc !== ca && mIdx >= 0) {
          // old migrating group relaxes into the alkene plane
          const mg = L2[mIdx], Lm = bondLen('C', atoms[mIdx].el, 1);
          const dirs = []; L1ids.forEach(c2 => { if (L1[c2] === hg) return; if (c2 === cc) { const d0 = base[c2].clone().sub(base[ca]); d0.z = 0; dirs.push(d0.normalize()); } else { const d0 = base[c2].clone().sub(base[ca]); d0.z = 0; dirs.push(d0.normalize()); } });
          const tgt = dirs.reduce((s, d) => s.sub(d), new V3()).normalize();
          moveAtomTo(mg, mIdx, tgt.multiplyScalar(Lm));
        }
        moveAtomTo(hg, hAt, Hf);
        placeNu(Hf, side, LAH);
        st.bo[bAH] = 1; st.bo[bCH] = 0; st.bo[bondCC] = 2;
        push('Alkene formed',
          `The H⁺ now belongs to the base (${nu.neutral ? 'it becomes +, like H₃O⁺ / CH₃OH₂⁺' : 'the − anion is neutralised: it becomes H–' + nuEl + '…'}). The empty p orbital became the π bond: a planar C=C with its p orbitals overlapping. ${lgEl}⁻ is the spectator.`, []);
      }
    }

    /* ================= E2 ================= */
    if (mech === 'E2') {
      const cands = [];
      inf.cN(ca).forEach(c => { const hs = inf.hN(c); if (hs.length) cands.push({ c, nsub: inf.cN(c).length - 1, hs }); });
      if (!cands.length) throw new Error('E2 needs a hydrogen on a carbon next to the C–' + lgEl + ' carbon. ' + (inf.deg === 0 ? 'Methyl halides have no β-carbon' : 'Neopentyl halides have a quaternary β-carbon (no H)') + ', so elimination cannot happen — try SN2 or SN1.');
      cands.sort((x, y) => (nu.bulky ? x.nsub - y.nsub : y.nsub - x.nsub));
      const cpick = cands[Math.min(opts.pick || 0, cands.length - 1)];
      const betaC = cpick.c; regioTxt = mkRegio(cands, cpick);
      let hAt = -1, bv = 9;
      if (opts.hSel !== undefined) { hAt = cpick.hs[opts.hSel]; if (hAt === undefined) throw new Error('no such hydrogen'); }
      else cpick.hs.forEach(h => { const a = Math.abs(alignAngle(betaC, h)); if (a < bv) { bv = a; hAt = h; } });
      const delta = alignAngle(betaC, hAt), hg = L2[hAt];
      const bAH = bidx(A, hAt), bCH = bidx(betaC, hAt), bondCC = bidx(ca, betaC);
      // geometry of the aligned conformer
      branches(1, { [betaC]: delta });
      const Hw1 = W(hAt), Cb1 = W(betaC), side = Hw1.clone().sub(Cb1).normalize();
      approach = { target: Hw1.clone(), side: side.clone() };
      branches(1, null);
      farNu();
      push('Reactants',
        `${nu.full} (a strong base) and the alkyl halide. In E2 everything happens in ONE step — the base removes a β-H while the C–${lgEl} bond breaks. ${regioTxt} Rate = k[R–X][base].`, []);
      branches(1, { [betaC]: delta });
      placeNu(Hw1, side, 3.2);
      const arr = [{ from: { atom: A }, to: { atom: hAt } }, { from: { mid: [betaC, hAt] }, to: { mid: [ca, betaC] } }, { from: { mid: [ca, lg] }, to: { atom: lg } }];
      push('Align anti-periplanar',
        `Rotation about the Cα–Cβ bond places the β-H exactly opposite (180°) to the C–${lgEl} bond. That anti-periplanar geometry lets the C–H σ electrons overlap the back lobe of the C–${lgEl} σ*, so the π bond can form as ${lgEl} leaves. (In a cyclohexane ring this means both must be AXIAL.) Three electron pairs move together:`, arr);
      branches(0.5, { [betaC]: delta }); plan(betaC, new Set([hAt]), 0.5, 0); lgMove(0.6);
      const HwT = W(hAt);
      moveAtomTo(hg, hAt, HwT.clone().addScaledVector(side, 0.3));
      placeNu(HwT.clone().addScaledVector(side, 0.3), side, 1.3);
      st.bo[bAH] = 0.5; st.bo[bCH] = 0.5; st.bo[bondCC] = 1.5; st.bo[bCaLg] = 0.5;
      push('E2 transition state — everything at once',
        `Four partial bonds at once: base···H and ${lgEl}···C are half-broken/half-formed, Cα–Cβ is 1.5 (between single and double). δ− sits on both the base and the leaving group; carbon atoms stay neutral. The six atoms involved lie in one plane (anti-periplanar).`, arr);
      branches(0, { [betaC]: delta }); plan(betaC, new Set([hAt]), 1, 0); lgMove(3.6);
      const Hw3 = W(hAt);
      const Af = Hw3.clone().addScaledVector(side, 2.6), Hf = Af.clone().addScaledVector(side, -LAH);
      moveAtomTo(hg, hAt, Hf); placeNu(Hf, side, LAH);
      st.bo[bAH] = 1; st.bo[bCH] = 0; st.bo[bondCC] = 2; st.bo[bCaLg] = 0;
      push('Alkene + HB + X⁻',
        `The new C=C π bond is formed (planar sp² carbons, the former C–H electrons now overlap side-by-side). ${lgEl} left as ${lgEl}⁻ (−), and the base picked up H⁺${nu.neutral ? ' so it is now +' : ' and is neutral again'}. Net: one step, no intermediate, no rearrangement.`, []);
    }

    /* ---------- frames ---------- */
    const incident = atoms.map(() => []);
    bonds.forEach((b, k) => { incident[b.a].push(k); incident[b.b].push(k); });
    const qOf = (i, boArr) => {
      let s = 0; incident[i].forEach(k => s += (boArr[k] || 0));
      const V = EL[atoms[i].el].v;
      return atoms[i].lp ? s - V : V - s;
    };
    function refPos(ref, pos) {
      if (ref.atom !== undefined) return pos[ref.atom].clone();
      return pos[ref.mid[0]].clone().add(pos[ref.mid[1]]).multiplyScalar(0.5);
    }
    function frameAt(f) {
      const last = stages.length - 1;
      f = Math.max(0, Math.min(last, f));
      let i = Math.floor(f), u = f - i;
      if (i >= last) { i = last - 1; u = 1; }
      const a = stages[i], b = stages[i + 1], s = sm(u);
      const S = { q: a.q.map((q, k) => q.clone().slerp(b.q[k], s)), t: a.t.map((t, k) => t.clone().lerp(b.t[k], s)), bo: [] };
      for (let k = 0; k < bonds.length; k++) S.bo[k] = (a.bo[k] || 0) * (1 - s) + (b.bo[k] || 0) * s;
      const pos = atoms.map((_, k) => worldPos(S, k));
      const q = atoms.map((_, k) => qOf(k, S.bo));
      const om = {};
      a.orbs.forEach(o => { om[o.atom] = om[o.atom] || { atom: o.atom, axis: o.axis, a: 0, b: 0 }; om[o.atom].a = o.op; });
      b.orbs.forEach(o => { om[o.atom] = om[o.atom] || { atom: o.atom, axis: o.axis, a: 0, b: 0 }; om[o.atom].b = o.op; });
      const orbitals = Object.values(om).map(o => ({ atom: o.atom, axis: o.axis, op: o.a * (1 - s) + o.b * s })).filter(o => o.op > 0.02);
      const arrows = [];
      const addArr = (list, op) => { if (op < 0.03) return; list.forEach(ar => {
        const p0 = refPos(ar.from, pos); let p1 = refPos(ar.to, pos);
        if (ar.to.atom !== undefined) { const d = p1.clone().sub(p0); if (d.length() > 0.6) p1.addScaledVector(d.normalize(), -0.34); }
        if (ar.from.atom !== undefined) { const d = p1.clone().sub(p0); if (d.length() > 0.6) p0.addScaledVector(d.normalize(), 0.3); }
        arrows.push({ p0, p1, op });
      }); };
      addArr(a.arrows, 1 - Math.min(1, u / 0.6));
      // (arrows of the next stage fade in below)
      addArr(b.arrows, Math.max(0, (u - 0.5) / 0.5));
      const kk = Math.round(f), tags = [];
      if (Math.abs(f - kk) < 0.3 && tagList[kk]) tagList[kk].forEach(t => {
        const p = t.mid ? pos[t.mid[0]].clone().add(pos[t.mid[1]]).multiplyScalar(0.5) : pos[t.atom].clone();
        tags.push({ p: p.add(new V3(0, 0.55, 0)), text: t.text, s: 0.9 });
      });
      return { pos, bo: S.bo, q, orbitals, arrows, tags };
    }
    let tagList = [];
    // stereo analysis from the real 3D geometry of every step
    const stereo = { from: null, to: null, ez: null, center: ca };
    const centers = [ca].concat(rr && (mech === 'SN1' || mech === 'E1') ? [rr.c] : []);
    const lastK = stages.length - 1;
    tagList = stages.map((st, k) => {
      const sg = stageGraph(frameAt(k), atoms, bonds), tags = [];
      centers.forEach(c => {
        const gi = sg.idx[c]; if (gi === undefined) return;
        const lab = sg.G.adj[gi].length === 4 ? Chem.cipLabel(sg.G, sg.pos, gi) : null;
        if (lab) { tags.push({ atom: c, text: '(' + lab + ')' }); if (k === 0 && c === ca) stereo.from = lab; if (k === lastK && c === centers[centers.length - 1]) stereo.to = lab; }
        else if (st.orbs.some(o => o.atom === c)) tags.push({ atom: c, text: 'sp²' });
      });
      if (mech[0] === 'E' && k === lastK) sg.G.bonds.forEach(b => {
        if (b.o === 2 && sg.G.atoms[b.a].el === 'C' && sg.G.atoms[b.b].el === 'C') {
          const l = ezLabel(sg.G, sg.pos, b.a, b.b); if (!l) return;
          const rev = {}; Object.keys(sg.idx).forEach(i => rev[sg.idx[i]] = +i);
          tags.push({ mid: [rev[b.a], rev[b.b]], text: '(' + l + ')' }); stereo.ez = l;
        }
      });
      return tags;
    });
    let summary = '';
    if (mech === 'SN2') summary = stereo.from && stereo.to ? `Stereocentre: (${stereo.from}) → (${stereo.to}) — the backside attack inverts the configuration (Walden inversion).` : stereo.from ? `Substrate is (${stereo.from}); the product has no stereocentre.` : '';
    else if (mech === 'SN1') summary = stereo.to ? `The cation is flat (sp²), so the nucleophile can attack either face → (R) + (S) racemic mixture. This animation shows the (${stereo.to}) product.` : '';
    else if (stereo.ez) summary = `Alkene geometry: (${stereo.ez}) — ${stereo.ez === 'E' ? 'the larger groups end up on opposite sides (trans), the more stable and usually major isomer.' : 'the larger groups end up on the same side (cis), usually the minor isomer.'}`;
    else if (mech === 'E2' && stereo.from) summary = `Substrate is (${stereo.from}). E2 is stereospecific: the anti-periplanar H fixes the product geometry.`;
    const pts = [];
    stages.forEach((_, k) => { const fr = frameAt(k); fr.pos.forEach(p => pts.push(p)); });
    return {
      mech, atoms, bonds, stages, frameAt, approach, points: pts, nu, inf, rr, n0, stereo, summary,
      roles: { ca, lg, A, c: rr ? rr.c : -1 },
      cation: mech === 'SN1' || mech === 'E1' ? { before: inf.deg, after: rr ? rr.newDeg : inf.deg, rr } : null,
      info: stages.map(s => ({ title: s.title, text: s.text })),
    };
  }

  g.Rxn = { NU, SUBSTRATES, analyze, predict, build, findRearr, outcomes };
})(window);
