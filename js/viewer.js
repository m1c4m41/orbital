/* viewer.js — three.js molecule viewer driven by "frames" (positions, fractional bond orders, charges...) */
(function (g) {
  const V3 = THREE.Vector3, EL = Chem.EL;
  const YAX = new V3(0, 1, 0);

  const spriteCache = {};
  function textSprite(text, kind) {
    const k = kind + '|' + text + '|' + THEME.dark;
    if (spriteCache[k]) return spriteCache[k];
    const c = document.createElement('canvas'); c.height = 128;
    if (kind === 'tag') { const mt = document.createElement('canvas').getContext('2d'); mt.font = 'bold 46px system-ui,sans-serif'; c.width = Math.max(128, Math.ceil(mt.measureText(text).width) + 48); } else c.width = 128;
    const x = c.getContext('2d');
    x.textAlign = 'center'; x.textBaseline = 'middle';
    if (kind === 'chg') {
      const pos = text.indexOf('+') >= 0, delta = text.indexOf('δ') >= 0;
      const col = pos ? '#ff6b6b' : '#5aa9ff';
      if (!delta) {
        x.beginPath(); x.arc(64, 64, 50, 0, Math.PI * 2);
        x.fillStyle = THEME.c.spriteBg; x.fill();
        x.lineWidth = 8; x.strokeStyle = col; x.stroke();
        x.fillStyle = col; x.font = 'bold ' + (text.length > 1 ? 54 : 80) + 'px system-ui,sans-serif';
        x.fillText(text.replace('-', '−'), 64, 68);
      } else {
        x.fillStyle = THEME.c.spriteBg;
        x.beginPath(); x.arc(64, 64, 52, 0, Math.PI * 2); x.fill();
        x.fillStyle = col; x.font = 'bold 54px system-ui,sans-serif';
        x.fillText(text.replace('-', '−'), 64, 68);
      }
    } else if (kind === 'el') {
      x.font = 'bold 70px system-ui,sans-serif';
      x.lineWidth = 12; x.strokeStyle = 'rgba(0,0,0,.85)'; x.strokeText(text, 64, 68);
      x.fillStyle = '#fff'; x.fillText(text, 64, 68);
    } else { // generic tag
      x.font = 'bold 46px system-ui,sans-serif';
      x.lineWidth = 12; x.strokeStyle = 'rgba(0,0,0,.9)'; x.strokeText(text, c.width / 2, 68);
      x.fillStyle = '#ffd966'; x.fillText(text, c.width / 2, 68);
    }
    const tex = new THREE.CanvasTexture(c);
    tex.minFilter = THREE.LinearFilter; tex.userData = { aspect: c.width / 128 };
    return (spriteCache[k] = tex);
  }

  class Viewer {
    constructor(el) {
      this.el = el;
      this.renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true, preserveDrawingBuffer: true });
      this.renderer.setPixelRatio(Math.min(2, window.devicePixelRatio || 1));
      el.appendChild(this.renderer.domElement);
      this.scene = new THREE.Scene();
      this.camera = new THREE.PerspectiveCamera(40, 1, 0.1, 400);
      this.camera.position.set(7, 4, 9);
      this.controls = new THREE.OrbitControls(this.camera, this.renderer.domElement);
      this.controls.enableDamping = true; this.controls.dampingFactor = 0.08;
      this.controls.enableRotate = false; // free (trackball-style) rotation is handled below; OrbitControls keeps zoom + pan
      this.spinV = false; this.spinH = false;
      const dom = this.renderer.domElement; let drag = null;
      dom.addEventListener('pointerdown', e => { if (e.button === 0 && !e.shiftKey && !e.ctrlKey) { drag = { x: e.clientX, y: e.clientY }; dom.setPointerCapture(e.pointerId); } });
      dom.addEventListener('pointermove', e => { if (!drag) return; const dx = e.clientX - drag.x, dy = e.clientY - drag.y; drag.x = e.clientX; drag.y = e.clientY; this.rotateBy(dx * 0.008, dy * 0.008); });
      const end = () => { drag = null; }; dom.addEventListener('pointerup', end); dom.addEventListener('pointercancel', end);
      this.scene.add(new THREE.HemisphereLight(0xffffff, 0x334055, 0.75));
      const d1 = new THREE.DirectionalLight(0xffffff, 0.85); d1.position.set(5, 8, 6); this.scene.add(d1);
      const d2 = new THREE.DirectionalLight(0x88aaff, 0.25); d2.position.set(-6, -3, -5); this.scene.add(d2);
      this.root = new THREE.Group(); this.scene.add(this.root);
      this.style = 'bs'; this.showLabels = false; this.showCharges = true; this.showOrbitals = true; this.showArrows = true;
      this.sph = new THREE.SphereGeometry(1, 28, 20);
      this.cyl = new THREE.CylinderGeometry(1, 1, 1, 12, 1, true);
      this.cone = new THREE.ConeGeometry(1, 1, 14);
      this.model = null; this.frame = null;
      this.tickers = [];
      this.autoRotate = false; this.orbMode = 'sp3'; this.orbExplorer = false; this.orbInfo = ''; this.orbSummary = null;
      this.extra = { arrows: [], orbs: [], lines: [], tags: [], shp: [] };
      const ro = new ResizeObserver(() => this.resize()); ro.observe(el);
      this.resize();
      const loop = () => {
        requestAnimationFrame(loop);
        const now = performance.now();
        this.tickers.forEach(f => f(now));
        if (this.spinV) this.rotateBy(0.012, 0); if (this.spinH) this.rotateBy(0, 0.012);
        this.controls.update();
        if (this.frame) this._place();
        this.renderer.render(this.scene, this.camera);
      };
      loop();
    }
    // rotate the model about the screen's vertical (dx) and horizontal (dy) axes — no pole lock, full tumble
    rotateBy(dx, dy) {
      const up = new V3(0, 1, 0).applyQuaternion(this.camera.quaternion), right = new V3(1, 0, 0).applyQuaternion(this.camera.quaternion);
      const q = new THREE.Quaternion().setFromAxisAngle(up, dx).multiply(new THREE.Quaternion().setFromAxisAngle(right, dy));
      this.root.quaternion.premultiply(q);
    }
    resize() {
      const w = this.el.clientWidth || 400, h = this.el.clientHeight || 400;
      this.renderer.setSize(w, h, false);
      this.camera.aspect = w / h;
      if (this.inset) this.camera.setViewOffset(w, h, 0, this.inset / 2, w, h); else this.camera.clearViewOffset();
      this.camera.updateProjectionMatrix();
    }
    clearRoot() {
      while (this.root.children.length) {
        const c = this.root.children.pop();
        c.traverse(o => { if (o.material && o.material.dispose && !o.material.__shared) o.material.dispose(); });
      }
      this.extra = { arrows: [], orbs: [], lines: [], tags: [], shp: [] };
    }
    /* model: {atoms:[{el}], bonds:[{a,b}]} */
    setModel(model) {
      this.clearRoot();
      this.model = model;
      this.adj = model.atoms.map(() => []);
      model.bonds.forEach((b, i) => { this.adj[b.a].push({ j: b.b, bi: i }); this.adj[b.b].push({ j: b.a, bi: i }); });
      const n = model.atoms.length;
      this.atomMeshes = []; this.chgSprites = []; this.elSprites = [];
      for (let i = 0; i < n; i++) {
        const e = EL[model.atoms[i].el] || EL.C;
        const m = new THREE.Mesh(this.sph, new THREE.MeshPhongMaterial({ color: e.col, shininess: 70, specular: 0x444444, transparent: true }));
        this.root.add(m); this.atomMeshes.push(m);
        const sp = new THREE.Sprite(new THREE.SpriteMaterial({ transparent: true, depthTest: false }));
        sp.renderOrder = 20; sp.visible = false; this.root.add(sp); this.chgSprites.push(sp);
        const sl = new THREE.Sprite(new THREE.SpriteMaterial({ map: textSprite(model.atoms[i].el, 'el'), transparent: true, depthTest: false }));
        sl.renderOrder = 19; sl.visible = false; this.root.add(sl); this.elSprites.push(sl);
      }
      this.bondObjs = model.bonds.map(b => {
        const slots = [];
        for (let s = 0; s < 3; s++) {
          const mk = (c) => { const m = new THREE.Mesh(this.cyl, new THREE.MeshPhongMaterial({ color: c, shininess: 40, transparent: true })); m.visible = false; this.root.add(m); return m; };
          const ca = EL[model.atoms[b.a].el].col, cb = EL[model.atoms[b.b].el].col;
          const dashes = [];
          for (let d = 0; d < 7; d++) {
            const m = new THREE.Mesh(this.cyl, new THREE.MeshPhongMaterial({ color: 0xd7deea, transparent: true })); m.visible = false; this.root.add(m); dashes.push(m);
          }
          slots.push({ ha: mk(ca), hb: mk(cb), dashes });
        }
        return { b, slots };
      });
      this.frame = null;
    }
    recolor() {
      if (!this.model) return;
      this.model.atoms.forEach((a, i) => { const e = EL[a.el] || EL.C; this.atomMeshes[i].material.color.setHex(e.col); this.chgSprites[i].userData.t = null; });
      this.bondObjs.forEach(bo => bo.slots.forEach(S => { S.ha.material.color.setHex(EL[this.model.atoms[bo.b.a].el].col); S.hb.material.color.setHex(EL[this.model.atoms[bo.b.b].el].col); }));
      this.extra.tags.forEach(o => { o.t = null; });
    }
    fit(points, extra) {
      const pts = points.filter(Boolean);
      if (!pts.length) return;
      const box = new THREE.Box3().setFromPoints(pts);
      const c = box.getCenter(new V3());
      const r = Math.max(2.4, box.getSize(new V3()).length() / 2 + 1.3) * (extra || 1);
      const dir = this.camera.position.clone().sub(this.controls.target).normalize();
      this.controls.target.copy(c);
      this.camera.position.copy(c).addScaledVector(dir, r / Math.sin(this.camera.fov * Math.PI / 360) * 0.95);
      this.controls.update();
    }
    lookFrom(dir, points) {
      this.camera.position.copy(this.controls.target).add(dir.clone().normalize().multiplyScalar(10));
      this.root.rotation.set(0, 0, 0);
      if (points) this.fit(points);
    }
    atomRadius(el) {
      const e = EL[el] || EL.C;
      if (this.style === 'sf') return e.vdw * 0.95;
      if (this.style === 'stick') return 0.14;
      if (this.style === 'wire') return 0.05;
      return e.bs;
    }
    bondRadius() { return { bs: 0.085, stick: 0.14, wire: 0.03, sf: 0.0 }[this.style]; }
    /* frame: {pos[], bo[], q[], glow{}, ghost{}, orbitals[], arrows[], lines[], tags[]} */
    setFrame(f) { this.frame = f; }
    _place() {
      const f = this.frame, m = this.model; if (!f || !m) return;
      const cam = this.camera;
      const camR = new V3(1, 0, 0).applyQuaternion(cam.quaternion), camU = new V3(0, 1, 0).applyQuaternion(cam.quaternion);
      const inv = new THREE.Quaternion().copy(this.root.quaternion).invert();
      camR.applyQuaternion(inv); camU.applyQuaternion(inv);
      const n = m.atoms.length;
      for (let i = 0; i < n; i++) {
        const mesh = this.atomMeshes[i], p = f.pos[i];
        const hide = (f.hidden && f.hidden[i]) || (this.hideH && m.atoms[i].el === 'H');
        mesh.visible = !hide && !!p;
        if (!mesh.visible) { this.chgSprites[i].visible = false; this.elSprites[i].visible = false; continue; }
        const r = this.atomRadius(m.atoms[i].el) * ((f.glow && f.glow[i]) ? 1.12 : 1) * (this.showOrbitals && this.orbExplorer ? 0.62 : 1);
        mesh.position.copy(p); mesh.scale.setScalar(r);
        const mat = mesh.material;
        const gl = f.glow && f.glow[i];
        mat.emissive.setHex(gl ? gl : 0x000000); mat.emissiveIntensity = gl ? 0.4 : 0;
        mat.opacity = f.ghost && f.ghost[i] !== undefined ? f.ghost[i] : 1;
        // charge label
        const sp = this.chgSprites[i];
        let txt = null;
        if (this.showCharges && f.q) txt = chargeText(f.q[i]);
        if (txt) {
          sp.visible = true;
          if (sp.userData.t !== txt) { sp.material.map = textSprite(txt, 'chg'); sp.material.needsUpdate = true; sp.userData.t = txt; }
          const off = r + 0.28;
          sp.position.copy(p).addScaledVector(camR, off * 0.85).addScaledVector(camU, off * 0.85);
          sp.scale.setScalar(txt.indexOf('δ') >= 0 ? 0.62 : 0.55);
        } else sp.visible = false;
        const sl = this.elSprites[i];
        if (this.showLabels) { sl.visible = true; sl.position.copy(p); sl.scale.setScalar(Math.max(0.42, r * 1.1)); }
        else sl.visible = false;
      }
      // bonds
      const br = this.bondRadius();
      const camDir = new V3(0, 0, -1).applyQuaternion(cam.quaternion).applyQuaternion(inv);
      this.bondObjs.forEach((bo, bi) => {
        const { b, slots } = bo;
        const pa = f.pos[b.a], pb = f.pos[b.b];
        const order = f.bo ? (f.bo[bi] || 0) : 1;
        const hide = !pa || !pb || order < 0.04 || this.style === 'sf' ||
          (f.hidden && (f.hidden[b.a] || f.hidden[b.b])) ||
          (this.hideH && (m.atoms[b.a].el === 'H' || m.atoms[b.b].el === 'H'));
        if (hide) { slots.forEach(s => { s.ha.visible = s.hb.visible = false; s.dashes.forEach(d => d.visible = false); }); return; }
        const d = new V3().subVectors(pb, pa), L = d.length(); if (L < 1e-4) return;
        const dir = d.clone().divideScalar(L);
        let w = new V3().crossVectors(dir, camDir); if (w.lengthSq() < 1e-4) w = new V3().crossVectors(dir, YAX); w.normalize();
        const nvis = Math.max(1, Math.ceil(order - 0.05));
        const gap = this.style === 'stick' ? 0.2 : 0.16;
        const offs = nvis === 1 ? [0] : nvis === 2 ? [-gap / 2, gap / 2] : [-gap, 0, gap];
        const q = new THREE.Quaternion().setFromUnitVectors(YAX, dir);
        const ghostA = f.ghost && f.ghost[b.a] !== undefined ? f.ghost[b.a] : 1;
        const ghostB = f.ghost && f.ghost[b.b] !== undefined ? f.ghost[b.b] : 1;
        const gop = Math.min(ghostA, ghostB);
        for (let s = 0; s < 3; s++) {
          const S = slots[s];
          const sv = Math.max(0, Math.min(1, order - s));
          if (s >= nvis || sv < 0.04) { S.ha.visible = S.hb.visible = false; S.dashes.forEach(x => x.visible = false); continue; }
          const off = w.clone().multiplyScalar(offs[s]);
          const rad = nvis > 1 ? br * 0.78 : br;
          if (sv > 0.96) {
            S.dashes.forEach(x => x.visible = false);
            [[S.ha, 0.25], [S.hb, 0.75]].forEach(([mesh, t]) => {
              mesh.visible = true; mesh.quaternion.copy(q);
              mesh.position.copy(pa).addScaledVector(dir, L * t).add(off);
              mesh.scale.set(rad, L / 2, rad); mesh.material.opacity = gop;
            });
          } else {
            S.ha.visible = S.hb.visible = false;
            const nd = S.dashes.length;
            S.dashes.forEach((mesh, k) => {
              mesh.visible = true; mesh.quaternion.copy(q);
              mesh.position.copy(pa).addScaledVector(dir, L * (k + 0.5) / nd).add(off);
              mesh.scale.set(rad * 0.95, L / nd * 0.5, rad * 0.95);
              mesh.material.opacity = (0.35 + 0.65 * sv) * gop;
            });
          }
        }
      });
      // orbitals
      this._pool('orbs', f.showOrbs !== false && this.showOrbitals ? (f.orbitals || []) : [], (o, spec) => {
        if (!o.a) {
          const mk = (c) => { const mm = new THREE.Mesh(this.sph, new THREE.MeshPhongMaterial({ color: c, transparent: true, opacity: .4, shininess: 90, depthWrite: false })); this.root.add(mm); return mm; };
          o.a = mk(0x6aa8ff); o.b = mk(0xff7d9a);
        }
        const p = f.pos[spec.atom], ax = spec.axis.clone().normalize();
        const q = new THREE.Quaternion().setFromUnitVectors(YAX, ax);
        const len = spec.len || 0.95;
        [[o.a, 1], [o.b, -1]].forEach(([mm, sgn]) => {
          mm.visible = true; mm.quaternion.copy(q);
          mm.position.copy(p).addScaledVector(ax, sgn * len * 0.95);
          mm.scale.set(0.52 * (spec.w || 1), len * 0.9, 0.52 * (spec.w || 1));
          mm.material.opacity = 0.42 * spec.op;
        });
      }, (o) => { if (o.a) { o.a.visible = false; o.b.visible = false; } });
      // dashed helper lines
      this._pool('lines', f.lines || [], (o, spec) => {
        if (!o.d) { o.d = []; for (let k = 0; k < 9; k++) { const mm = new THREE.Mesh(this.cyl, new THREE.MeshBasicMaterial({ transparent: true })); this.root.add(mm); o.d.push(mm); } }
        const dd = new V3().subVectors(spec.b, spec.a), L = dd.length(), dir = dd.clone().divideScalar(L || 1);
        const q = new THREE.Quaternion().setFromUnitVectors(YAX, dir);
        o.d.forEach((mm, k) => {
          mm.visible = true; mm.quaternion.copy(q); mm.material.color.setHex(spec.color || 0xff5d5d); mm.material.opacity = spec.op === undefined ? 0.9 : spec.op;
          mm.position.copy(spec.a).addScaledVector(dir, L * (k + 0.5) / 9); mm.scale.set(0.035, L / 9 * 0.45, 0.035);
        });
      }, (o) => { if (o.d) o.d.forEach(x => x.visible = false); });
      // curved arrows
      this._pool('arrows', f.showArrows !== false && this.showArrows ? (f.arrows || []) : [], (o, spec) => {
        if (!o.tube) {
          o.mat = new THREE.MeshBasicMaterial({ color: 0xffd23f, transparent: true });
          o.tube = new THREE.Mesh(new THREE.BufferGeometry(), o.mat); this.root.add(o.tube);
          o.head = new THREE.Mesh(this.cone, o.mat); this.root.add(o.head);
        }
        const p0 = spec.p0, p1 = spec.p1;
        const dd = new V3().subVectors(p1, p0), L = dd.length(); if (L < 0.05) { o.tube.visible = o.head.visible = false; return; }
        const dir = dd.clone().divideScalar(L);
        let bend = camU.clone().addScaledVector(dir, -camU.dot(dir));
        if (bend.lengthSq() < 0.05) bend = camR.clone().addScaledVector(dir, -camR.dot(dir));
        bend.normalize().multiplyScalar(Math.min(1.6, 0.35 + L * 0.28) * (spec.flip ? -1 : 1));
        const ctrl = p0.clone().add(p1).multiplyScalar(0.5).add(bend);
        const curve = new THREE.QuadraticBezierCurve3(p0, ctrl, p1);
        const tan = curve.getTangent(1).normalize();
        const end = p1.clone().addScaledVector(tan, -0.22);
        const curve2 = new THREE.QuadraticBezierCurve3(p0, ctrl.clone().lerp(end, 0.0).multiplyScalar(1), end);
        o.tube.geometry.dispose(); o.tube.geometry = new THREE.TubeGeometry(curve2, 22, 0.035, 6, false);
        o.tube.visible = true; o.head.visible = true;
        o.head.scale.set(0.11, 0.26, 0.11);
        o.head.quaternion.setFromUnitVectors(YAX, tan);
        o.head.position.copy(p1).addScaledVector(tan, -0.12);
        o.mat.opacity = spec.op === undefined ? 1 : spec.op;
      }, (o) => { if (o.tube) o.tube.visible = o.head.visible = false; });
      // tags (floating text)
      // atomic-orbital explorer (1s / 2s / 2p / sp³ / sp² / sp / hybrids from the real geometry)
      const shapeTags = [];
      const shapes = this.showOrbitals && this.orbExplorer ? this._orbitalShapes(f, shapeTags) : [];
      this._pool('shp', shapes, (o, spec) => {
        if (!o.m) { o.m = new THREE.Mesh(this.sph, new THREE.MeshPhongMaterial({ transparent: true, depthWrite: false, shininess: 90 })); this.root.add(o.m); }
        o.m.visible = true;
        o.m.quaternion.setFromUnitVectors(YAX, spec.axis);
        o.m.position.copy(spec.p).addScaledVector(spec.axis, spec.off);
        o.m.scale.set(spec.w, spec.len, spec.w);
        o.m.material.color.setHex(spec.color); o.m.material.opacity = spec.op;
      }, (o) => { if (o.m) o.m.visible = false; });
      this._pool('tags', (f.tags || []).concat(shapeTags), (o, spec) => {
        if (!o.sp) { o.sp = new THREE.Sprite(new THREE.SpriteMaterial({ transparent: true, depthTest: false })); o.sp.renderOrder = 25; this.root.add(o.sp); }
        if (o.t !== spec.text) { o.sp.material.map = textSprite(spec.text, 'tag'); o.sp.material.needsUpdate = true; o.t = spec.text; }
        const asp = (o.sp.material.map && o.sp.material.map.userData && o.sp.material.map.userData.aspect) || 1, ss = spec.s || 0.62;
        o.sp.visible = true; o.sp.position.copy(spec.p).addScaledVector(camU, 0.15); o.sp.scale.set(ss * asp, ss, 1);
      }, (o) => { if (o.sp) o.sp.visible = false; });
    }
    // Orbitals that really exist in the model. Every atom is analysed from its geometry (neighbours + lone pairs → hybridisation);
    // `this.orbMode` then filters which kind is drawn: 1s / 2s / 2p (atomic), sp3 / sp2 / sp (hybrid sets), p (π / empty p), lp (lone pairs)
    _orbitalShapes(f, tags) {
      const m = this.model, out = [], mode = this.orbMode;
      const VE = { H: 1, C: 4, N: 5, O: 6, F: 7, Cl: 7, Br: 7, I: 7, S: 6 }, SZ = { H: .6, C: 1, N: 1, O: 1, F: .95, S: 1.25, Cl: 1.2, Br: 1.4, I: 1.55 };
      const POS = 0x58a8ff, NEG = 0xff6f91, BOND = 0x3ed6c4, LP = 0xffc83d;
      const sum = { sp3: [], sp2: [], sp: [], p: [], lp: [], s: [], H: [], info: [] };
      const lobe = (p, ax, half, w, color, op) => out.push({ p, axis: ax.clone().normalize(), len: half, w, color, op, off: half });
      const sph = (p, r, color, op) => out.push({ p, axis: new V3(0, 1, 0), len: r, w: r, color, op, off: 0 });
      const dumb = (p, ax, s, op) => { lobe(p, ax, .42 * s, .21 * s, POS, op); lobe(p, ax.clone().negate(), .42 * s, .21 * s, NEG, op); };
      const X = new V3(1, 0, 0), Y = new V3(0, 1, 0), Zv = new V3(0, 0, 1);
      m.atoms.forEach((at, i) => {
        const p = f.pos[i]; if (!p) return;
        if ((f.hidden && f.hidden[i]) || (this.hideH && at.el === 'H')) return;
        const el = at.el, s = SZ[el] || 1, nm = el + (i + 1);
        if (el === 'H') { sum.H.push(nm); if (mode === '1s') sph(p, .3, POS, .45); return; }
        // ---- analyse this atom from its real geometry ----
        const nb = this.adj[i].filter(e => ((f.bo ? f.bo[e.bi] : 1) || 0) >= 0.5 && f.pos[e.j]).map(e => ({ d: f.pos[e.j].clone().sub(p).normalize(), o: Math.round((f.bo ? f.bo[e.bi] : 1) || 1), j: e.j }));
        sum.s.push(nm);
        const atomic = mode === '1s' || mode === '2s' || mode === '2p';
        const drawAtomic = () => {
          if (mode === '1s') sph(p, .26 * s, POS, .45);
          else if (mode === '2s') { sph(p, 1.0 * s, NEG, .2); sph(p, .45 * s, POS, .42); }
          else [X, Y, Zv].forEach(ax => dumb(p, ax, s, .5));
        };
        const q = Math.round((f.q && f.q[i]) || 0), used = nb.reduce((a, b) => a + b.o, 0);
        const lp = Math.max(0, Math.round(((VE[el] || 4) - q - used) / 2)), dom = nb.length + lp;
        if (!nb.length) { if (atomic) drawAtomic(); return; }
        const hyb = dom >= 4 ? 'sp3' : dom === 3 ? 'sp2' : 'sp';
        const ds = nb.map(b => b.d);
        let lps = [];
        if (lp > 0) {
          if (dom >= 4) {
            if (ds.length === 3) lps = [ds[0].clone().add(ds[1]).add(ds[2]).negate()];
            else if (ds.length === 2) {
              const base = ds[0].clone().add(ds[1]).negate().normalize(); let nrm = new V3().crossVectors(ds[0], ds[1]); if (nrm.lengthSq() < 1e-4) nrm = Chem.perp(ds[0]); nrm.normalize();
              const a = 54.75 * Math.PI / 180; lps = [base.clone().multiplyScalar(Math.cos(a)).addScaledVector(nrm, Math.sin(a)), base.clone().multiplyScalar(Math.cos(a)).addScaledVector(nrm, -Math.sin(a))];
            } else if (ds.length === 1) lps = Chem.childDirs(ds[0], lp, 'tet', null);
          } else if (dom === 3) {
            if (ds.length === 2) lps = [ds[0].clone().add(ds[1]).negate()];
            else if (ds.length === 1) {
              const jn = this.adj[nb[0].j].find(e => e.j !== i && f.pos[e.j]); let nrm = jn ? new V3().crossVectors(ds[0], f.pos[jn.j].clone().sub(f.pos[nb[0].j])) : new V3();
              if (nrm.lengthSq() < 1e-4) nrm = Chem.perp(ds[0]); nrm.normalize();
              lps = [ds[0].clone().applyAxisAngle(nrm, 2 * Math.PI / 3), ds[0].clone().applyAxisAngle(nrm, -2 * Math.PI / 3)].slice(0, lp);
            }
          } else if (ds.length === 1) lps = [ds[0].clone().negate()];
        }
        // unhybridised p orbital(s): the π bonds, or the empty p on a carbocation
        let pAx = [];
        if (hyb === 'sp2') {
          const all = ds.concat(lps); let nrm = all.length >= 2 ? new V3().crossVectors(all[0], all[1]) : null;
          if (!nrm || nrm.lengthSq() < 1e-4) nrm = Chem.perp(ds[0]);
          pAx = [nrm];
        } else if (hyb === 'sp') {
          const ax = (ds[0] || lps[0] || X).clone().normalize(), a1 = Chem.perp(ax); pAx = [a1, new V3().crossVectors(ax, a1).normalize()];
        }
        sum[hyb].push(nm); if (pAx.length) sum.p.push(nm); if (lps.length) sum.lp.push(nm);
        sum.info.push(nm + ' ' + { sp3: 'sp³', sp2: 'sp²', sp: 'sp' }[hyb] + (lp ? ' (' + lp + ' lone pair' + (lp > 1 ? 's' : '') + ')' : ''));
        if (atomic) drawAtomic();
        else if (mode === hyb) {
          nb.forEach(b => lobe(p, b.d, .4 * s, .2 * s, BOND, .5));
          lps.forEach(d => lobe(p, d, .42 * s, .24 * s, LP, .5));
          pAx.forEach(ax => dumb(p, ax, s, .4));
        } else if (mode === 'p') pAx.forEach(ax => dumb(p, ax, s, .5));
        else if (mode === 'lp') lps.forEach(d => lobe(p, d, .46 * s, .26 * s, LP, .55));
      });
      this.orbSummary = sum; this.orbInfo = sum.info.join(' · ');
      return out;
    }
    _pool(name, list, show, hide) {
      const pool = this.extra[name];
      while (pool.length < list.length) pool.push({});
      for (let i = 0; i < pool.length; i++) { if (i < list.length) show(pool[i], list[i]); else hide(pool[i]); }
    }
    png() { this.renderer.render(this.scene, this.camera); return this.renderer.domElement.toDataURL('image/png'); }
  }

  function chargeText(q) {
    if (q === undefined || q === null) return null;
    const a = Math.abs(q);
    if (a < 0.17) return null;
    const s = q > 0 ? '+' : '-';
    if (a < 0.8) return 'δ' + s;
    if (a > 1.75) return '2' + s;
    return s;
  }

  g.Viewer = Viewer; g.chargeText = chargeText;
})(window);
