/* theme.js — light / dark theme state shared by CSS (data-theme) and the canvas / WebGL code */
(function (g) {
  const P = {
    dark: {
      skBg: '#0a1530', skDot: 'rgba(130,180,255,.11)', skBond: '#c4d4ee', skMask: '#0a1530', skHs: '#c3d3ee',
      skHover: 'rgba(92,210,255,.18)', skPrev: 'rgba(92,210,255,.75)', skHint: 'rgba(190,210,240,.55)', skWedge: '#eaf2ff',
      ringLine: '#6f8cc0', ringOn: '#eaf2ff', ringOff: 'rgba(140,165,210,.28)', ringLbl: '#5cd2ff',
      H: 0xf4f6fa, spriteBg: 'rgba(6,12,30,.85)',
    },
    light: {
      skBg: '#f6faff', skDot: 'rgba(40,110,200,.13)', skBond: '#3b4f6e', skMask: '#f6faff', skHs: '#4a5d7c',
      skHover: 'rgba(34,184,255,.20)', skPrev: 'rgba(14,150,230,.75)', skHint: 'rgba(60,85,125,.6)', skWedge: '#22344f',
      ringLine: '#7d97bd', ringOn: '#14304f', ringOff: 'rgba(90,120,170,.28)', ringLbl: '#0e9bdc',
      H: 0xd3dcea, spriteBg: 'rgba(255,255,255,.92)',
    },
  };
  // element label colours that stay readable on a white canvas
  const LIGHT_COL = { H: '#6c7d96', C: '#5b6676', F: '#3f9d12', S: '#a88a00', I: '#8a2fc0', Cl: '#18a02c' };
  const T = {
    dark: true, c: P.dark, listeners: [],
    col(el) {
      if (!T.dark && LIGHT_COL[el]) return LIGHT_COL[el];
      const e = window.Chem && Chem.EL[el]; return '#' + (e ? e.col : 0x888888).toString(16).padStart(6, '0');
    },
    set(dark, persist) {
      T.dark = !!dark; T.c = dark ? P.dark : P.light;
      document.documentElement.dataset.theme = dark ? 'dark' : 'light';
      if (window.Chem) Chem.EL.H.col = T.c.H;
      if (persist !== false) { try { localStorage.setItem('orbital-theme', dark ? 'dark' : 'light'); } catch (e) {} }
      T.listeners.forEach(f => f(dark));
    },
    init() {
      let s = null; try { s = localStorage.getItem('orbital-theme'); } catch (e) {}
      const dark = s ? s === 'dark' : !(window.matchMedia && matchMedia('(prefers-color-scheme: light)').matches);
      T.set(dark, false);
    },
  };
  g.THEME = T; T.init();
})(window);
