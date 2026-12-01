/* rxn.js — Reactions tab UI: choose substrate / nucleophile / conditions, predict mechanism, play the animation */
(function (g) {
  const V3 = THREE.Vector3;
  const MECH_NAMES = { SN1: 'SN1', SN2: 'SN2', E1: 'E1', E2: 'E2' };
  const MECH_BLURB = {
    SN1: 'Substitution · 2 steps · carbocation intermediate',
    SN2: 'Substitution · 1 step · backside attack, inversion',
    E1: 'Elimination · 2 steps · carbocation then base removes H⁺',
    E2: 'Elimination · 1 step · anti-periplanar H and leaving group',
  };
  const HIA = [312, 270, 249, 231]; // gas-phase hydride affinities (kcal/mol): methyl, 1°, 2°, 3°

  function init(panel, viewer, ctx) {
    const S = { sel: 0, outs: [], opts: { rearr: true, pick: 0 }, mirror: false, active: false, sc: null, f: 0, play: false, mech: 'SN2', auto: true, protic: 'protic', temp: 'low', rearr: true, wait: 0, sub: 'tbX', lg: 'Br', nu: 'HO', pred: null };
    panel.innerHTML = `
      <div class="sec">
        <div class="sec-h"><span>1 · Substrate</span></div>
        <select id="rxSub"></select>
        <div class="row"><label>Leaving group</label><div class="seg" id="rxLg"><button data-v="Cl">Cl</button><button data-v="Br" class="on">Br</button><button data-v="I">I</button></div></div>
        <div class="row small dim" id="rxSubNote"></div>
        <div class="row" id="rxMirrorRow" hidden><label>Starting stereo</label><button class="chip" id="rxMirror" title="Swap to the mirror-image (other enantiomer) of the substrate">⇄ (R)</button><span class="small dim">flip to the other enantiomer</span></div>
      </div>
      <div class="sec">
        <div class="sec-h"><span>2 · Conditions</span></div>
        <div class="row"><label>Nucleophile / base</label><select id="rxNu"></select></div>
        <div class="row"><label>Solvent</label><div class="seg" id="rxSolv"><button data-v="protic" class="on">polar protic</button><button data-v="aprotic">polar aprotic</button></div></div>
        <div class="row"><label>Temperature</label><div class="seg" id="rxTemp"><button data-v="low" class="on">cool</button><button data-v="high">heat 🔥</button></div></div>
        <label class="chk"><input type="checkbox" id="rxRearr" checked> allow carbocation rearrangement (hydride / methyl shift)</label>
      </div>
      <div class="sec">
        <div class="sec-h"><span>3 · Which mechanism?</span></div>
        <div id="rxPred" class="pred"></div>
        <div class="mechbtns" id="rxMech"></div>
        <div class="row small dim">★ = predicted for these conditions. Click any mechanism to watch it anyway.</div>
      </div>
      <div class="sec">
        <div class="sec-h"><span>4 · Products — major &amp; minor</span><span class="hint">click one to watch it</span></div>
        <div id="rxProd"></div>
        <div class="small dim" style="margin-top:6px">Percentages are rule-of-thumb estimates for these conditions (not measured yields).</div>
      </div>
      <div class="sec">
        <div class="sec-h"><span>5 · Carbocation stability</span></div>
        <div id="rxStab"></div>
      </div>
      <div id="rxErr" class="err" hidden></div>`;
    const $ = id => panel.querySelector('#' + id);
    const hud = {
      card: document.getElementById('hud'), title: document.getElementById('hudTitle'), text: document.getElementById('hudText'),
      dots: document.getElementById('hudDots'), led: document.getElementById('hudLedger'), play: document.getElementById('playBtn'),
      prev: document.getElementById('prevBtn'), next: document.getElementById('nextBtn'), slider: document.getElementById('stageSlider'),
      stereo: document.getElementById('hudStereo'), badge: document.getElementById('hudBadge'), role: document.getElementById('hudRole'), form: document.getElementById('hudForm'),
    };

    // fill selects
    const subSel = $('rxSub');
    Rxn.SUBSTRATES.forEach(s => { const o = document.createElement('option'); o.value = s.id; o.textContent = s.name; subSel.appendChild(o); });
    const oSk = document.createElement('option'); oSk.value = 'sketch'; oSk.textContent = '✎ My sketch from the Build tab'; subSel.appendChild(oSk);
    subSel.value = S.sub;
    const nuSel = $('rxNu');
    Rxn.NU.forEach(n => { const o = document.createElement('option'); o.value = n.id; o.textContent = n.name + ' — ' + n.full; nuSel.appendChild(o); });
    nuSel.value = S.nu;

    const seg = (id, key) => { $(id).onclick = e => { const b = e.target.closest('button'); if (!b) return; $(id).querySelectorAll('button').forEach(x => x.classList.toggle('on', x === b)); S[key] = b.dataset.v; refresh(true); }; };
    seg('rxLg', 'lg'); seg('rxSolv', 'protic'); seg('rxTemp', 'temp');
    subSel.onchange = () => { S.sub = subSel.value; refresh(true); };
    nuSel.onchange = () => { S.nu = nuSel.value; refresh(true); };
    $('rxMirror').onclick = () => { S.mirror = !S.mirror; refresh(false); };
    $('rxRearr').onchange = e => { S.rearr = e.target.checked; refresh(false); };

    function getGraph() {
      if (S.sub === 'sketch') {
        const sg = ctx.sketchGraph();
        if (!sg || !sg.G.atoms.length) throw new Error('The Build tab sketch is empty. Draw an alkyl halide (e.g. 2-bromo-2-methylbutane) there, or pick a preset.');
        return sg.G;
      }
      const sub = Rxn.SUBSTRATES.find(x => x.id === S.sub);
      return Chem.parseSmiles(sub.smi.replace('X', S.lg));
    }
    function showErr(msg) { const e = $('rxErr'); e.hidden = !msg; e.textContent = msg || ''; }

    function refresh(repredict) {
      showErr('');
      let G;
      try { G = getGraph(); } catch (e) { showErr(e.message); return; }
      const inf = Rxn.analyze(G);
      if (!inf) { showErr('No alkyl halide found: the molecule needs a carbon bonded to Cl, Br or I.'); return; }
      const nu = Rxn.NU.find(n => n.id === S.nu);
      S.pred = Rxn.predict(inf, nu, S.protic, S.temp);
      S.inf = inf;
      S.outs = Rxn.outcomes(G, nu, S.protic, S.temp, S.rearr, S.mirror);
      if (repredict || S.sel >= S.outs.length) { S.sel = 0; }
      if (repredict && S.outs.length) { S.mech = S.outs[0].mech; S.opts = optsOf(S.outs[0]); }
      if (S.sel >= 0 && S.outs[S.sel] && S.outs[S.sel].mech !== S.mech) S.sel = S.outs.findIndex(o => o.mech === S.mech);
      if (S.pred && S.outs.length) S.pred.mech = S.outs[0].mech;
      $('rxSubNote').textContent = `Reaction carbon: ${inf.cls} (${inf.deg} carbon neighbour${inf.deg === 1 ? '' : 's'})` + (inf.neopentyl ? ' · β-carbon is quaternary (neopentyl)' : '');
      drawPred(nu); drawProd();
      drawStab(G, inf);
      build(G, nu);
    }

    function drawPred(nu) {
      const p = S.pred;
      $('rxPred').innerHTML = `<div class="badge m-${p.mech}">${p.mech}</div> <b>favoured</b>${p.also.length ? ' <span class="dim">· competing: ' + p.also.join(', ') + '</span>' : ''}<ul>${p.reasons.map(r => '<li>' + r + '</li>').join('')}</ul>`;
      $('rxMech').innerHTML = '';
      ['SN1', 'SN2', 'E1', 'E2'].forEach(m => {
        const b = document.createElement('button');
        b.className = 'mbtn m-' + m + (S.mech === m ? ' on' : '');
        b.innerHTML = `<b>${m}${p.mech === m ? ' ★' : ''}</b><span>${MECH_BLURB[m]}</span>`;
        b.onclick = () => { S.mech = m; const i = S.outs.findIndex(o => o.mech === m); S.sel = i; S.opts = i >= 0 ? optsOf(S.outs[i]) : { rearr: S.rearr, pick: 0 }; refresh(false); };
        $('rxMech').appendChild(b);
      });
    }

    const optsOf = o => ({ rearr: o.rearr, pick: o.pick, hSel: o.hSel, face: o.face });
    const stChip = o => o.ez ? `<span class="stchip ez-${o.ez}">${o.ez}</span>` : o.cip ? `<span class="stchip cip-${o.cip}">${o.cip}</span>` : '';
    const stNote = o => o.racemic ? ' <span class="stnote">racemic: attacks either face → (R) + (S) 50:50</span>'
      : o.cipFrom && o.cip ? ` <span class="stnote">inversion: (${o.cipFrom}) → (${o.cip})</span>`
      : o.ez ? ` <span class="stnote">${o.stereospecific ? 'only this geometry is reachable (E2 is stereospecific)' : o.ez === 'E' ? 'trans — more stable' : 'cis — less stable'}</span>` : '';
    function drawProd() {
      const el = $('rxProd'); if (!S.outs.length) { el.innerHTML = '<div class="dim small">No products for this combination.</div>'; return; }
      el.innerHTML = '';
      S.outs.forEach((o, i) => {
        const row = document.createElement('button');
        row.className = 'prod ' + o.role + (i === S.sel ? ' on' : '');
        const role = { only: 'ONLY PRODUCT', major: 'MAJOR', minor: 'MINOR', trace: 'TRACE' }[o.role];
        row.innerHTML = `<div class="ptop"><span class="rolepill r-${o.role}">${role}</span><span class="pmech m-${o.mech}">${o.mech}${o.rearr ? ' · shift' : ''}</span><span class="ppct">${o.pct}%</span></div>
          <div class="pbar"><i style="width:${Math.max(3, o.pct)}%"></i></div>
          <div class="pform">${stChip(o)}${o.formula}</div>
          <div class="pkind">${o.kind} <span class="dim">+ ${o.by}</span>${stNote(o)}${o.animates ? '' : ' <span class="dim">(animation shows the closest route)</span>'}</div>`;
        row.onclick = () => { S.sel = i; S.mech = o.mech; S.opts = optsOf(o); refresh(false); };
        el.appendChild(row);
      });
    }

    function drawStab(G, inf) {
      const rr = Rxn.findRearr(G, inf);
      const names = ['methyl', 'primary', 'secondary', 'tertiary'];
      let h = '<div class="small dim">gas-phase stability of R⁺ (higher = more stable; more alkyl groups donate by hyperconjugation)</div>';
      for (let d = 0; d < 4; d++) {
        const v = HIA[0] - HIA[d], w = 8 + v / 81 * 92;
        const here = d === Math.min(3, inf.deg), there = rr && d === Math.min(3, rr.newDeg);
        h += `<div class="bar"><span class="bl">${names[d]}</span><i style="width:${w}%" class="${here ? 'here' : ''} ${there ? 'there' : ''}"></i><span class="bv">${v ? '+' + v : '0'}</span>${here ? '<em>◀ your cation</em>' : ''}${there ? '<em class="up">◀ after ' + (rr.type === 'H' ? 'H' : 'CH₃') + ' shift</em>' : ''}</div>`;
      }
      if (rr) h += `<div class="small note">This ${names[Math.min(3, inf.deg)]} cation can rearrange to a ${names[Math.min(3, rr.newDeg)]} one by a 1,2-${rr.type === 'H' ? 'hydride' : 'methyl'} shift — in SN1/E1 the + travels and you get a different product.</div>`;
      else if (inf.deg < 3) h += `<div class="small note">No shift makes this cation more stable, so it reacts where it forms.</div>`;
      $('rxStab').innerHTML = h;
    }

    function build(G, nu) {
      try {
        const Gc = JSON.parse(JSON.stringify({ atoms: G.atoms.map(a => ({ el: a.el, charge: a.charge || 0, lp: !!a.lp })), bonds: G.bonds }));
        Chem.buildAdj(Gc);
        S.sc = Rxn.build(Gc, nu, S.mech, { rearr: S.opts.rearr, pick: S.opts.pick, hSel: S.opts.hSel, face: S.opts.face, mirror: S.mirror });
      } catch (e) {
        console.error(e); showErr(e.message); S.sc = null;
        hud.badge.textContent = S.mech; hud.badge.className = 'badge m-' + S.mech;
        hud.title.textContent = 'Not possible for this combination'; hud.text.textContent = e.message;
        hud.dots.innerHTML = ''; hud.led.innerHTML = ''; viewer.setModel({ atoms: [], bonds: [] }); viewer.setFrame({ pos: [], bo: [] });
        return;
      }
      const lab = S.sc.stereo && S.sc.stereo.from;
      $('rxMirrorRow').hidden = !lab; if (lab) $('rxMirror').textContent = '⇄ substrate is (' + lab + ')';
      viewer.setModel({ atoms: S.sc.atoms.map(a => ({ el: a.el })), bonds: S.sc.bonds });
      viewer.lookFrom(new V3(-1, 0.3, 0.38), S.sc.points);
      viewer.fit(S.sc.points, 0.92);
      S.f = 0; S.play = false; S.wait = 0;
      hud.slider.max = (S.sc.stages.length - 1) * 1000;
      buildDots(); apply();
    }

    function buildDots() {
      hud.dots.innerHTML = '';
      S.sc.stages.forEach((st, i) => { const b = document.createElement('button'); b.textContent = i + 1; b.onclick = () => { S.play = false; S.f = i; apply(); }; hud.dots.appendChild(b); });
    }

    function roleName(i) {
      const r = S.sc.roles, a = S.sc.atoms[i];
      if (i === r.ca) return 'Cα';
      if (i === r.c) return 'Cβ';
      if (i === r.lg) return a.el + ' (leaving)';
      if (i === r.A) return a.el + ' (' + (S.mech === 'E1' || S.mech === 'E2' ? 'base' : 'Nu') + ')';
      if (a.el === 'H') return 'H';
      return a.el;
    }

    function apply() {
      const sc = S.sc; if (!sc) return;
      const fr = sc.frameAt(S.f);
      viewer.setFrame(fr);
      const idx = Math.max(0, Math.min(sc.stages.length - 1, Math.round(S.f)));
      const st = sc.stages[idx];
      const so = S.sel >= 0 ? S.outs[S.sel] : null;
      if (hud.role) { hud.role.hidden = !so; if (so) { hud.role.textContent = (so.role === 'only' ? 'ONLY PRODUCT' : so.role.toUpperCase()) + ' · ' + so.pct + '%'; hud.role.className = 'rolepill r-' + so.role; hud.form.textContent = (so.ez ? '(' + so.ez + ')-' : so.cip ? '(' + so.cip + ')-' : '') + so.formula; } }
      hud.badge.textContent = sc.mech;
      hud.badge.className = 'badge m-' + sc.mech;
      hud.title.textContent = `Step ${idx + 1}/${sc.stages.length} · ${st.title}`;
      hud.text.textContent = st.text;
      hud.stereo.textContent = sc.summary || ''; hud.stereo.hidden = !sc.summary;
      [...hud.dots.children].forEach((b, i) => b.classList.toggle('on', i === idx));
      hud.slider.value = Math.round(S.f * 1000);
      hud.play.textContent = S.play ? '❚❚' : '▶';
      // charge ledger
      const items = [];
      fr.q.forEach((q, i) => { const t = chargeText(q); if (t) { if (sc.atoms[i].el === 'H' && Math.abs(q) < 0.8) return; items.push(`<span class="chg ${q > 0 ? 'pos' : 'neg'}">${roleName(i)} ${t.replace('-', '−')}</span>`); } });
      hud.led.innerHTML = items.length ? '<b>Charges now:</b> ' + items.join(' ') : '<b>Charges now:</b> <span class="dim">all atoms neutral</span>';
    }

    hud.play.onclick = () => {
      if (!S.sc) return;
      if (S.f >= S.sc.stages.length - 1 - 1e-6) S.f = 0;
      S.play = !S.play; S.wait = 0; apply();
    };
    hud.prev.onclick = () => { S.play = false; S.f = Math.max(0, Math.ceil(S.f - 1e-6) - 1); apply(); };
    hud.next.onclick = () => { if (!S.sc) return; S.play = false; S.f = Math.min(S.sc.stages.length - 1, Math.floor(S.f + 1e-6) + 1); apply(); };
    hud.slider.oninput = e => { S.play = false; S.f = e.target.value / 1000; apply(); };

    let last = performance.now();
    viewer.tickers.push((now) => {
      const dt = Math.min(0.1, (now - last) / 1000); last = now;
      if (!S.active || !S.play || !S.sc) return;
      const maxF = S.sc.stages.length - 1;
      const nearInt = Math.abs(S.f - Math.round(S.f)) < 1e-3;
      if (nearInt && S.wait > 0) { S.wait -= dt; return; }
      const target = Math.floor(S.f + 1e-4) + 1;
      S.f = Math.min(maxF, S.f + dt / 2.4);
      if (S.f >= target - 1e-4) { S.f = Math.min(maxF, target); S.wait = 1.9; }
      if (S.f >= maxF - 1e-6) { S.play = false; }
      apply();
    });

    const setSeg = (id, v) => $(id).querySelectorAll('button').forEach(b => b.classList.toggle('on', b.dataset.v === v));
    S.getState = () => ({ sub: S.sub, lg: S.lg, nu: S.nu, protic: S.protic, temp: S.temp, rearr: S.rearr, mirror: S.mirror, mech: S.mech, sel: S.sel, opts: S.opts });
    S.setState = o => {
      if (!o) return;
      if (o.sub && [...subSel.options].some(x => x.value === o.sub)) S.sub = o.sub;
      if (o.lg) S.lg = o.lg; if (o.nu && Rxn.NU.some(n => n.id === o.nu)) S.nu = o.nu;
      if (o.protic) S.protic = o.protic; if (o.temp) S.temp = o.temp;
      if (o.rearr !== undefined) S.rearr = !!o.rearr; S.mirror = !!o.mirror;
      subSel.value = S.sub; nuSel.value = S.nu; setSeg('rxLg', S.lg); setSeg('rxSolv', S.protic); setSeg('rxTemp', S.temp); $('rxRearr').checked = S.rearr;
      if (o.mech) { S.mech = o.mech; S.sel = o.sel === undefined ? 0 : o.sel; S.opts = o.opts || S.opts; S.restored = true; }
    };
    S.setActive = (on) => {
      S.active = on;
      if (on) { refresh(!S.did && !S.restored); S.did = true; viewer.showOrbitals = true; }
    };
    S.refresh = refresh;
    return S;
  }
  g.RxnUI = { init };
})(window);
