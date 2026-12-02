// Why does a molecule change colour? — indicator colour from structure.
// Teaching model, not a spectroscopic simulation: see the adult companion.
(() => {
'use strict';
const $ = s => document.querySelector(s);
const REDUCE = matchMedia('(prefers-reduced-motion: reduce)').matches;
const TAU = Math.PI * 2, D2R = Math.PI / 180;
const clamp = (v, a, b) => Math.max(a, Math.min(b, v));
const lerp = (a, b, t) => a + (b - a) * t;
const ease = t => t < .5 ? 4 * t * t * t : 1 - Math.pow(-2 * t + 2, 3) / 2;

// ───────────────────────── colour model ─────────────────────────
// Six-sector teaching colour wheel; complementary colours sit opposite.
const WHEEL = [
  { key: 'red', from: 620, to: 700, hex: '#e0322b' },
  { key: 'orange', from: 585, to: 620, hex: '#f2871b' },
  { key: 'yellow', from: 565, to: 585, hex: '#f3cf1c' },
  { key: 'green', from: 495, to: 565, hex: '#2fa24a' },
  { key: 'blue', from: 440, to: 495, hex: '#2f63d6' },
  { key: 'violet', from: 380, to: 440, hex: '#7b3fd1' }
];
const sectorIndex = nm => WHEEL.findIndex(s => nm >= s.from && nm < s.to + (s.key === 'red' ? 1 : 0));
const complementIndex = i => (i + 3) % 6;
function nmToRGB(nm) {
  let r = 0, g = 0, b = 0;
  if (nm < 440) { r = -(nm - 440) / 60; b = 1; }
  else if (nm < 490) { g = (nm - 440) / 50; b = 1; }
  else if (nm < 510) { g = 1; b = -(nm - 510) / 20; }
  else if (nm < 580) { r = (nm - 510) / 70; g = 1; }
  else if (nm < 645) { r = 1; g = -(nm - 645) / 65; }
  else { r = 1; }
  let f = nm < 420 ? .35 + .65 * (nm - 380) / 40 : nm > 680 ? .35 + .65 * (700 - nm) / 20 : 1;
  f = clamp(f, .3, 1);
  return [r, g, b].map(c => Math.round(255 * Math.pow(c * f, .8)));
}
const LIQUID = {
  clear: '#dfeff0', pink: '#d92b85', blue: '#2456cc', orange: '#ee8a10', red: '#d41f1f', empty: null
};

// ───────────────────────── vectors ─────────────────────────
const V = {
  add: (a, b) => [a[0] + b[0], a[1] + b[1], (a[2] || 0) + (b[2] || 0)],
  sub: (a, b) => [a[0] - b[0], a[1] - b[1], (a[2] || 0) - (b[2] || 0)],
  mul: (a, s) => [a[0] * s, a[1] * s, (a[2] || 0) * s],
  len: a => Math.hypot(a[0], a[1], a[2] || 0),
  norm: a => { const l = Math.hypot(a[0], a[1], a[2] || 0) || 1; return [a[0] / l, a[1] / l, (a[2] || 0) / l]; },
  dir: ang => [Math.cos(ang), Math.sin(ang), 0],
  rot2: (a, ang) => [a[0] * Math.cos(ang) - a[1] * Math.sin(ang), a[0] * Math.sin(ang) + a[1] * Math.cos(ang), a[2] || 0],
  mid: (a, b) => [(a[0] + b[0]) / 2, (a[1] + b[1]) / 2, ((a[2] || 0) + (b[2] || 0)) / 2],
  // Rodrigues rotation of p about the axis through o along unit k.
  rotAbout(p, o, k, ang) {
    const v = V.sub(p, o), c = Math.cos(ang), s = Math.sin(ang);
    const kv = [k[1] * v[2] - k[2] * v[1], k[2] * v[0] - k[0] * v[2], k[0] * v[1] - k[1] * v[0]];
    const kd = k[0] * v[0] + k[1] * v[1] + k[2] * v[2];
    return V.add(o, [v[0] * c + kv[0] * s + k[0] * kd * (1 - c), v[1] * c + kv[1] * s + k[1] * kd * (1 - c), v[2] * c + kv[2] * s + k[2] * kd * (1 - c)]);
  }
};

// ───────────────────────── molecule builders ─────────────────────────
// Each molecule: atoms {id:{el}}, rings [[ids]], forms {name:{pos, bonds, highways, weights, charges, absorb, liquid}}.
function builder() {
  const atoms = {}, pos = {};
  return {
    atoms, pos,
    A(id, el, p) { atoms[id] = { el }; pos[id] = [p[0], p[1], p[2] || 0]; return pos[id]; }
  };
}
function addRingH(b, ids, center, skip = []) {
  ids.forEach((id, k) => {
    if (skip.includes(k)) return;
    const p = b.pos[id];
    b.A(id + 'h', 'H', V.add(p, V.mul(V.norm(V.sub(p, center)), 1.08)));
  });
}
function addMethyl(b, id, at, u) {
  const c = b.A(id, 'C', V.add(at, V.mul(u, 1.5)));
  const side = V.rot2(u, Math.PI / 2);
  b.A(id + 'h1', 'H', V.add(c, V.add(V.mul(u, .36), [0, 0, 1.0])));
  b.A(id + 'h2', 'H', V.add(c, V.add(V.add(V.mul(u, .36), V.mul(side, .86)), [0, 0, -.5])));
  b.A(id + 'h3', 'H', V.add(c, V.add(V.add(V.mul(u, .36), V.mul(side, -.86)), [0, 0, -.5])));
  return c;
}
function hBonds(atoms, parentOf) {
  const out = [];
  for (const id of Object.keys(atoms)) {
    if (atoms[id].el !== 'H') continue;
    const p = parentOf(id); if (p) out.push([p, id, 1]);
  }
  return out;
}
function ring6(b, pre, attach, dirAng) {
  const d = V.dir(dirAng), c = V.add(attach, V.mul(d, 1.4)), ids = [];
  for (let k = 0; k < 6; k++) { const a = dirAng + Math.PI + k * Math.PI / 3; b.A(pre + k, 'C', V.add(c, [1.4 * Math.cos(a), 1.4 * Math.sin(a), 0])); ids.push(pre + k); }
  return { ids, c, d };
}
const ringBonds = (ids, doubles) => ids.map((id, k) => [id, ids[(k + 1) % 6], doubles.includes(k) ? 2 : 1]);
function recenter(forms) {
  const all = Object.values(forms).flatMap(f => Object.values(f.pos));
  const c = [0, 1, 2].map(i => all.reduce((s, p) => s + p[i], 0) / all.length);
  for (const f of Object.values(forms)) for (const id in f.pos) f.pos[id] = V.sub(f.pos[id], c);
}

// Phenolphthalein (alkyl=false) or thymolphthalein (alkyl=true).
function phthalein(alkyl) {
  const b = builder();
  const Cc = b.A('Cc', 'C', [0, .5, 0]);
  const dA = 150 * D2R, dB = 30 * D2R;
  const RA = ring6(b, 'A', V.add(Cc, V.mul(V.dir(dA), 1.5)), dA);
  const RB = ring6(b, 'B', V.add(Cc, V.mul(V.dir(dB), 1.5)), dB);
  const extras = { A: [], B: [] };
  for (const [R, P, side] of [[RA, 'A', -1], [RB, 'B', 1]]) {
    const O = b.A('O' + P, 'O', V.add(b.pos[R.ids[3]], V.mul(R.d, 1.36)));
    b.A('H' + P, 'H', V.add(O, V.mul(V.rot2(R.d, side * 60 * D2R), .97)));
    const skip = [0, 3];
    if (alkyl) {
      // methyl ortho to the central carbon, isopropyl ortho to the O–H
      const mk = P === 'A' ? 5 : 1, ik = P === 'A' ? 2 : 4;
      skip.push(mk, ik);
      const mAt = b.pos[R.ids[mk]], iAt = b.pos[R.ids[ik]];
      addMethyl(b, 'M' + P, mAt, V.norm(V.sub(mAt, R.c)));
      const u = V.norm(V.sub(iAt, R.c));
      const ch = b.A('I' + P, 'C', V.add(iAt, V.mul(u, 1.5)));
      b.A('I' + P + 'h', 'H', V.add(ch, [0, 0, 1.0]));
      addMethyl(b, 'I' + P + 'a', ch, V.norm(V.rot2(u, 55 * D2R)));
      addMethyl(b, 'I' + P + 'b', ch, V.norm(V.rot2(u, -55 * D2R)));
      extras[P].push(mk, ik);
    }
    addRingH(b, R.ids, R.c, skip);
  }
  // five-membered lactone ring below the central carbon
  const P0 = V.add(Cc, [0, -1.19, 0]);
  const pv = k => V.add(P0, [1.19 * Math.cos((90 + 72 * k) * D2R), 1.19 * Math.sin((90 + 72 * k) * D2R), 0]);
  b.A('Ol', 'O', pv(1)); const Ck = b.A('Ck', 'C', pv(2));
  const Cr1 = pv(3), Cr2 = pv(4);
  b.A('Ok', 'O', V.add(Ck, V.mul(V.norm(V.sub(Ck, P0)), 1.22)));
  const m = V.mid(Cr1, Cr2), Q = V.add(m, V.mul(V.norm(V.sub(m, P0)), 1.212));
  const a0 = Math.atan2(Cr2[1] - Q[1], Cr2[0] - Q[0]);
  let s = 1; const test = V.add(Q, [1.4 * Math.cos(a0 + Math.PI / 3), 1.4 * Math.sin(a0 + Math.PI / 3), 0]);
  if (V.len(V.sub(test, Cr1)) > .2) s = -1;
  const RC = [];
  for (let k = 0; k < 6; k++) { const a = a0 + s * k * Math.PI / 3; b.A('C' + k, 'C', V.add(Q, [1.4 * Math.cos(a), 1.4 * Math.sin(a), 0])); RC.push('C' + k); }
  addRingH(b, RC, Q, [0, 1]);

  const parentOf = id => {
    if (id === 'HA') return 'OA'; if (id === 'HB') return 'OB';
    if (/^[ABC]\dh$/.test(id)) return id.slice(0, 2);
    const mm = id.match(/^(M[AB]|I[AB][ab]?)h\d?$/); if (mm) return mm[1];
    return null;
  };
  const alkylBonds = [];
  if (alkyl) for (const P of ['A', 'B']) {
    const mk = P === 'A' ? 5 : 1, ik = P === 'A' ? 2 : 4;
    alkylBonds.push([P + mk, 'M' + P, 1], [P + ik, 'I' + P, 1], ['I' + P, 'I' + P + 'a', 1], ['I' + P, 'I' + P + 'b', 1]);
  }
  const common = [
    ['Cc', 'A0', 1], ['Cc', 'C0', 1], ['Ok', 'Ck', 2], ['Ck', 'C1', 1],
    ['A3', 'OA', 1], ...ringBonds(RA.ids, [0, 2, 4]), ...ringBonds(RC, [0, 2, 4]),
    ...alkylBonds, ...hBonds(b.atoms, parentOf).filter(x => !['HA', 'HB'].includes(x[1]))
  ];
  const lactone = {
    bonds: [...common, ['Cc', 'B0', 1], ['Cc', 'Ol', 1], ['Ol', 'Ck', 1], ['B3', 'OB', 1], ['OA', 'HA', 1], ['OB', 'HB', 1], ...ringBonds(RB.ids, [0, 2, 4])],
    highways: [[...RA.ids, 'OA'], [...RB.ids, 'OB'], [...RC, 'Ck', 'Ok']],
    charges: {}, absorb: 'uv', liquid: 'clear'
  };
  const dianion = {
    bonds: [...common, ['Cc', 'B0', 2], ['Ol', 'Ck', 1], ['B3', 'OB', 2], ...ringBonds(RB.ids, [1, 4]).map(x => x)],
    highways: [[...RA.ids, 'OA', 'Cc', ...RB.ids, 'OB'], [...RC, 'Ck', 'Ok', 'Ol']],
    charges: { OA: '-', Ol: '-' }, absorb: alkyl ? 595 : 552, liquid: alkyl ? 'blue' : 'pink',
    gone: ['HA', 'HB']
  };
  // quinoid ring B: ring bonds 1–2 and 4–5 double (indices 1 and 4 in ringBonds order)
  // geometry
  const group = (P) => Object.keys(b.atoms).filter(id => id.startsWith(P) && id !== 'Cc' || id === 'O' + P || id === 'H' + P || id.startsWith('M' + P) || id.startsWith('I' + P));
  const lower = Object.keys(b.atoms).filter(id => /^C\d$/.test(id) || ['Ol', 'Ck', 'Ok'].includes(id));
  function shape(twistA, twistB, lowerTilt, opened) {
    const p = {};
    for (const id in b.pos) p[id] = b.pos[id].slice();
    if (opened) {
      const u1 = V.norm(V.sub(p.C1, p.Ck)), u2 = V.norm(V.sub(p.Ok, p.Ck));
      p.Ol = V.sub(p.Ck, V.mul(V.norm(V.add(u1, u2)), 1.26));
    }
    for (const [P, ang, R] of [['A', twistA, RA], ['B', twistB, RB]]) {
      const o = p[R.ids[0]];
      for (const id of group(P)) p[id] = V.rotAbout(p[id], o, R.d, ang);
    }
    const axis = opened ? V.norm(V.sub(p.C0, p.Cc)) : [1, 0, 0];
    for (const id of lower) p[id] = V.rotAbout(p[id], p.Cc, axis, lowerTilt);
    for (const id of Object.keys(p)) if (/^C\dh$/.test(id)) p[id] = V.rotAbout(p[id], p.Cc, axis, lowerTilt);
    return p;
  }
  lactone.pos = shape(-50 * D2R, 50 * D2R, -38 * D2R, false);
  dianion.pos = shape(-12 * D2R, 12 * D2R, 80 * D2R, true);
  // keep the departed hydrogens next to their oxygens (hidden in this form)
  dianion.pos.HA = lactone.pos.HA.slice(); dianion.pos.HB = lactone.pos.HB.slice();
  // electron pairs on the two O–H oxygens (shown in the key tour and step-by-step view)
  const outDirs = (O, A) => { const u = V.norm(V.sub(lactone.pos[O], lactone.pos[A])); return [V.add(V.mul(u, .55), [0, 0, .85]), V.add(V.mul(u, .55), [0, 0, -.85])]; };
  const [a1, a2] = outDirs('OA', 'A3'), [b1, b2] = outDirs('OB', 'B3');
  const uA = V.norm(V.sub(lactone.pos.OA, lactone.pos.A3)), uB = V.norm(V.sub(lactone.pos.OB, lactone.pos.B3));
  lactone.pairs = [lone('oa1', 'OA', a1), lone('oa2', 'OA', a2), bp('oah', 'OA', 'HA'), lone('ob1', 'OB', b1), lone('ob2', 'OB', b2), bp('obh', 'OB', 'HB')];
  const noOH = b => (b[0] === 'OA' && b[1] === 'HA') || (b[0] === 'OB' && b[1] === 'HB') ? [b[0], b[1], 0] : b;
  // step 1: both O–H hydrogens gone; each oxygen keeps its bond pair as a spare pair
  const diphenolate = { pos: lactone.pos, bonds: lactone.bonds.map(noOH), highways: lactone.highways, charges: { OA: '-', OB: '-' }, absorb: 'uv', liquid: 'clear', gone: ['HA', 'HB'],
    pairs: [lone('oa1', 'OA', a1), lone('oa2', 'OA', a2), lone('oah', 'OA', uA), lone('ob1', 'OB', b1), lone('ob2', 'OB', b2), lone('obh', 'OB', uB)] };
  // step 2: the spare pair on OB pushes into ring B (quinoid ring, charge pushed onto B0)
  const pushA = { pos: lactone.pos, bonds: [...dianion.bonds.map(b => b[0] === 'Cc' && b[1] === 'B0' ? ['Cc', 'B0', 1] : b), ['Cc', 'Ol', 1]],
    highways: [[...RA.ids, 'OA'], [...RB.ids, 'OB'], [...RC, 'Ck', 'Ok']], charges: { OA: '-', B0: '-' }, absorb: 'uv', liquid: 'clear', gone: ['HA', 'HB'],
    pairs: [lone('oa1', 'OA', a1), lone('oa2', 'OA', a2), lone('oah', 'OA', uA), lone('ob1', 'OB', b1), lone('ob2', 'OB', b2), lone('obh', 'B0', [0, 0, 1])] };
  dianion.pairs = [lone('oa1', 'OA', a1), lone('oa2', 'OA', a2), lone('oah', 'OA', uA), lone('ob1', 'OB', b1), lone('ob2', 'OB', b2), bp('obh', 'Cc', 'B0')];
  const forms = { acid: lactone, base: dianion, diphenolate, pushA };
  recenter(forms);
  return {
    atoms: b.atoms, forms,
    rings: [RA.ids, RB.ids, RC, ['Cc', 'Ol', 'Ck', 'C1', 'C0']],
    key: { centre: 'Cc', acidH: ['HA', 'HB'], acidO: ['OA', 'OB'] }
  };
}

function methylOrange() {
  const b = builder();
  const RD = ring6(b, 'D', [-4.8, 0, 0], 0);
  const Nm = b.A('Nm', 'N', [-6.18, 0, 0]);
  for (const [id, ang] of [['Ma', 128], ['Mb', 232]]) addMethyl(b, id, Nm, V.dir(ang * D2R));
  const Na = b.A('Na', 'N', V.add(b.pos.D3, V.mul(V.dir(30 * D2R), 1.38)));
  const Nb = b.A('Nb', 'N', V.add(Na, V.mul(V.dir(-30 * D2R), 1.25)));
  const E0 = V.add(Nb, V.mul(V.dir(30 * D2R), 1.38));
  const RE = ring6(b, 'E', E0, 0);
  const S = b.A('S', 'S', V.add(b.pos.E3, [1.77, 0, 0]));
  b.A('O1', 'O', V.add(S, [.55, 1.34, 0])); b.A('O2', 'O', V.add(S, [.55, -.67, 1.16])); b.A('O3', 'O', V.add(S, [.55, -.67, -1.16]));
  b.A('HN', 'H', V.add(Nb, [0, -1.02, 0]));
  addRingH(b, RD.ids, RD.c, [0, 3]); addRingH(b, RE.ids, RE.c, [0, 3]);
  const parentOf = id => {
    if (id === 'HN') return null;
    if (/^[DE]\dh$/.test(id)) return id.slice(0, 2);
    const mm = id.match(/^(M[ab])h\d$/); if (mm) return mm[1];
    return null;
  };
  const common = [['Nm', 'Ma', 1], ['Nm', 'Mb', 1], ['Na', 'Nb', 0], ['Nb', 'E0', 1], ['E3', 'S', 1], ['S', 'O1', 1], ['S', 'O2', 2], ['S', 'O3', 2],
    ...ringBonds(RE.ids, [0, 2, 4]), ...hBonds(b.atoms, parentOf)];
  const strip = (arr, a, b2) => arr.filter(x => !(x[0] === a && x[1] === b2));
  const base = {
    bonds: [...strip(common, 'Na', 'Nb'), ['Na', 'Nb', 2], ['Nm', 'D0', 1], ['D3', 'Na', 1], ...ringBonds(RD.ids, [0, 2, 4])],
    highways: [['Nm', ...RD.ids, 'Na', 'Nb', ...RE.ids]],
    weights: { 'D3-Na': .2, 'Na-Nb': .12, 'Nb-E0': .2, ring2: .45 },
    charges: { O1: '-' }, absorb: 465, liquid: 'orange', gone: ['HN']
  };
  const acid = {
    bonds: [...strip(common, 'Na', 'Nb'), ['Na', 'Nb', 1], ['Nm', 'D0', 2], ['D3', 'Na', 2], ['Nb', 'HN', 1], ...ringBonds(RD.ids, [1, 4])],
    highways: [['Nm', ...RD.ids, 'Na', 'Nb', ...RE.ids]],
    weights: {}, charges: { O1: '-', Nm: '+' }, absorb: 505, liquid: 'red'
  };
  base.pos = { ...b.pos }; acid.pos = { ...b.pos };
  const forms = { base, acid };
  recenter(forms);
  base.slosh = .45; acid.slosh = 1;
  return { atoms: b.atoms, forms, rings: [RD.ids, RE.ids], ring2: RE.ids, sloshPath: ['Nm', 'D0', 'D1', 'D2', 'D3', 'Na', 'Nb', 'E0', 'E1', 'E2', 'E3'], key: { bridgeN: 'Nb', H: 'HN' } };
}

// Two chains for the highway-length transfer task.
function polyenes() {
  const b = builder(), bonds = [], hw = [];
  function chain(pre, n, conj, y0, x0) {
    const ids = [];
    for (let i = 0; i < n; i++) ids.push(b.A(pre + i, 'C', [x0 + i * 1.25, y0 + (i % 2) * .72, 0]) && pre + i);
    for (let i = 0; i < n - 1; i++) bonds.push([ids[i], ids[i + 1], i < conj * 2 && i % 2 === 0 ? 2 : 1]);
    for (let i = 0; i < n; i++) {
      const p = b.pos[ids[i]], up = i % 2 ? 1 : -1, sp2 = i < conj * 2;
      const hs = sp2 ? (i === 0 ? [[-.95, -.55, 0], [0, up * 1.05, 0]] : i === n - 1 ? [[.95, up * -.55 + (up > 0 ? .6 : 0), 0], [0, up * 1.05, 0]] : [[0, up * 1.05, 0]])
        : (i === n - 1 ? [[.7, 0, .75], [.7, 0, -.75], [.35, up * .95, 0]] : [[0, up * .6, .85], [0, up * .6, -.85]]);
      hs.forEach((d, k) => { const id = pre + i + 'h' + k; b.A(id, 'H', V.add(p, d)); bonds.push([ids[i], id, 1]); });
    }
    hw.push(ids.slice(0, conj * 2));
    return ids;
  }
  const big = chain('P', 14, 3, 2.6, -8.1);
  const small = chain('Q', 12, 6, -2.9, -6.9);
  const forms = { only: { pos: { ...b.pos }, bonds, highways: hw, charges: {}, absorb: null, liquid: null } };
  recenter(forms);
  return { atoms: b.atoms, forms, rings: [], groups: { big, small } };
}

// A conjugated chain that grows from 1 to 11 double bonds (forms n1..n11).
// Absorption peaks: n=1–4 from textbook tables; n≥5 approximate (≈30 nm per bond, carotenoid data).
const CHAIN_NM = [null, 171, 217, 258, 290, 320, 345, 400, 420, 440, 455, 470];
const CHAIN_COL = { 7: '#f4ea9c', 8: '#f3dc4a', 9: '#f3bb22', 10: '#ef9419', 11: '#e2611f' };
function chainDef() {
  const atoms = {}, forms = {};
  for (let i = 0; i < 22; i++) { atoms['C' + i] = { el: 'C' }; atoms['C' + i + 'h'] = { el: 'H' }; }
  atoms.S0 = { el: 'H' }; atoms.E0 = { el: 'H' };
  for (let n = 1; n <= 11; n++) {
    const pos = {}, bonds = [], gone = [], L = 2 * n - 1, x0 = -L * 1.25 / 2;
    const cp = i => [x0 + i * 1.25, (i % 2) * .72 - .36, 0];
    for (let i = 0; i < 22; i++) {
      const up = i % 2 ? 1 : -1;
      if (i <= L) { pos['C' + i] = cp(i); pos['C' + i + 'h'] = V.add(cp(i), [0, up * 1.05, 0]); }
      else { pos['C' + i] = cp(L); pos['C' + i + 'h'] = cp(L); gone.push('C' + i, 'C' + i + 'h'); }
    }
    pos.S0 = V.add(cp(0), [-.95, .55, 0]); pos.E0 = V.add(cp(L), [.95, -.55, 0]);
    for (let i = 0; i < 21; i++) bonds.push(['C' + i, 'C' + (i + 1), i < L ? (i % 2 ? 1 : 2) : 0]);
    for (let i = 0; i < 22; i++) bonds.push(['C' + i, 'C' + i + 'h', 1]);
    bonds.push(['C0', 'S0', 1]);
    for (let i = 1; i < 22; i += 2) bonds.push(['C' + i, 'E0', i === L ? 1 : 0]);
    const hw = []; for (let i = 0; i <= L; i++) hw.push('C' + i);
    forms['n' + n] = { pos, bonds, highways: [hw], charges: {}, gone, absorb: CHAIN_NM[n] };
  }
  return { atoms, forms, rings: [] };
}

// Small molecules for "what are acids and bases?" — hand-placed 3D layouts.
const lone = (id, atom, dir) => ({ id, kind: 'lone', atom, dir });
const bp = (id, a, b) => ({ id, kind: 'bond', a, b });
function hclWater() {
  // apart → near (H points at water's spare pair) → stretch (bond breaking / forming) → after → separated
  const atoms = { Cl: { el: 'Cl' }, H1: { el: 'H' }, Ow: { el: 'O' }, Hw1: { el: 'H' }, Hw2: { el: 'H' } };
  const water = (O, tilt = 0) => ({ Ow: O, Hw1: V.add(O, [.55, .78, tilt]), Hw2: V.add(O, [.55, -.78, tilt]) });
  const h3o = O => ({ Ow: O, H1: V.add(O, [-.94, 0, .3]), Hw1: V.add(O, [.46, .82, .3]), Hw2: V.add(O, [.46, -.82, .3]) });
  const clPairs = [lone('c1', 'Cl', [-.5, .85, 0]), lone('c2', 'Cl', [-.5, -.85, 0]), lone('c3', 'Cl', [-.6, 0, .8])];
  const wPairs = [bp('w1', 'Ow', 'Hw1'), bp('w2', 'Ow', 'Hw2')];
  const mk = (pos, hcl, ho, charges, pairs) => ({ pos, bonds: [['H1', 'Cl', hcl], ['Ow', 'Hw1', 1], ['Ow', 'Hw2', 1], ['H1', 'Ow', ho]], highways: [], charges, pairs: [...clPairs, ...wPairs, ...pairs] });
  const before = [bp('pHCl', 'H1', 'Cl'), lone('wl1', 'Ow', [-1, 0, .25]), lone('wl2', 'Ow', [-.3, 0, -.95])];
  return { atoms, rings: [], forms: {
    apart: mk({ Cl: [-4.4, 0, 0], H1: [-3.12, 0, 0], ...water([2.0, 0, 0]) }, 1, 0, {}, before),
    near: mk({ Cl: [-2.9, 0, 0], H1: [-1.62, 0, 0], ...water([.3, 0, 0]) }, 1, 0, {}, before),
    stretch: mk({ Cl: [-2.9, 0, 0], H1: [-.95, 0, .1], ...water([.3, 0, 0]) }, .5, .5, {}, [bp('pHCl', 'H1', 'Cl'), bp('wl1', 'Ow', 'H1'), lone('wl2', 'Ow', [-.3, 0, -.95])]),
    after: mk({ Cl: [-3.1, 0, 0], ...h3o([.3, 0, 0]) }, 0, 1, { Cl: '-', Ow: '+' }, [lone('pHCl', 'Cl', [1, 0, 0]), bp('wl1', 'Ow', 'H1'), lone('wl2', 'Ow', [0, 0, -1])]),
    separated: mk({ Cl: [-4.6, -.6, 0], ...h3o([1.9, .3, 0]) }, 0, 1, { Cl: '-', Ow: '+' }, [lone('pHCl', 'Cl', [1, 0, 0]), bp('wl1', 'Ow', 'H1'), lone('wl2', 'Ow', [0, 0, -1])])
  } };
}
const PYR = [[.33, .94, 0], [.33, -.47, .82], [.33, -.47, -.82]]; // three H around a lone pair pointing −x
function hydroniumAmmonia() {
  const atoms = { Ow: { el: 'O' }, Ha: { el: 'H' }, Hb: { el: 'H' }, Hc: { el: 'H' }, N: { el: 'N' }, Hn1: { el: 'H' }, Hn2: { el: 'H' }, Hn3: { el: 'H' } };
  const M = d => V.mul(d, -1);
  const nh3 = N => ({ N, Hn1: V.add(N, V.mul(PYR[0], 1.02)), Hn2: V.add(N, V.mul(PYR[1], 1.02)), Hn3: V.add(N, V.mul(PYR[2], 1.02)) });
  const h3o = O => ({ Ow: O, Hc: V.add(O, [.96, 0, 0]), Ha: V.add(O, V.mul(M(PYR[1]), .97)), Hb: V.add(O, V.mul(M(PYR[2]), .97)) });
  const h2o = O => ({ Ow: O, Ha: V.add(O, V.mul(M(PYR[1]), .97)), Hb: V.add(O, V.mul(M(PYR[2]), .97)) });
  const nPairs = [bp('n1', 'N', 'Hn1'), bp('n2', 'N', 'Hn2'), bp('n3', 'N', 'Hn3')], oPairs = [bp('oa', 'Ow', 'Ha'), bp('ob', 'Ow', 'Hb'), lone('ol', 'Ow', [-1, .6, 0])];
  const bonds = (oc, nc) => [['Ow', 'Ha', 1], ['Ow', 'Hb', 1], ['Ow', 'Hc', oc], ['N', 'Hc', nc], ['N', 'Hn1', 1], ['N', 'Hn2', 1], ['N', 'Hn3', 1]];
  const pre = [bp('oc', 'Ow', 'Hc'), lone('nl', 'N', [-1, 0, 0])], post = [lone('oc', 'Ow', [1, 0, 0]), bp('nl', 'N', 'Hc')];
  return { atoms, rings: [], forms: {
    apart: { pos: { ...h3o([-3.2, 0, 0]), ...nh3([2.4, 0, 0]) }, bonds: bonds(1, 0), highways: [], charges: { Ow: '+' }, pairs: [...oPairs, ...nPairs, ...pre] },
    near: { pos: { ...h3o([-1.9, 0, 0]), ...nh3([.95, 0, 0]) }, bonds: bonds(1, 0), highways: [], charges: { Ow: '+' }, pairs: [...oPairs, ...nPairs, ...pre] },
    after: { pos: { ...h2o([-2.1, 0, 0]), Hc: V.add([.95, 0, 0], [-1.03, 0, 0]), ...nh3([.95, 0, 0]) }, bonds: bonds(0, 1), highways: [], charges: { N: '+' }, pairs: [...oPairs, ...nPairs, ...post] },
    separated: { pos: { ...h2o([-3.4, -.3, 0]), Hc: V.add([2.0, .2, 0], [-1.03, 0, 0]), ...nh3([2.0, .2, 0]) }, bonds: bonds(0, 1), highways: [], charges: { N: '+' }, pairs: [...oPairs, ...nPairs, ...post] }
  } };
}
function aceticAmmonia() {
  const atoms = { Cm: { el: 'C' }, Hm1: { el: 'H' }, Hm2: { el: 'H' }, Hm3: { el: 'H' }, Ck: { el: 'C' }, Od: { el: 'O' }, Oh: { el: 'O' }, Hh: { el: 'H' },
    N: { el: 'N' }, Hn1: { el: 'H' }, Hn2: { el: 'H' }, Hn3: { el: 'H' } };
  const Cm = [-4.3, .3, 0], Ck = [-2.8, .3, 0], Od = [-2.15, 1.35, 0], Oh = [-2.15, -.8, 0], N = [1.25, -.8, 0];
  const base = {
    Cm, Ck, Od, Oh, N, Hm1: V.add(Cm, [-.4, .95, 0]), Hm2: V.add(Cm, [-.4, -.45, .84]), Hm3: V.add(Cm, [-.4, -.45, -.84]),
    Hn1: V.add(N, V.mul(PYR[0], 1.02)), Hn2: V.add(N, V.mul(PYR[1], 1.02)), Hn3: V.add(N, V.mul(PYR[2], 1.02))
  };
  const common = [['Cm', 'Hm1', 1], ['Cm', 'Hm2', 1], ['Cm', 'Hm3', 1], ['Cm', 'Ck', 1], ['N', 'Hn1', 1], ['N', 'Hn2', 1], ['N', 'Hn3', 1]];
  const before = {
    pos: { ...base, Hh: V.add(Oh, [.97, 0, 0]) },
    bonds: [...common, ['Ck', 'Od', 2], ['Ck', 'Oh', 1], ['Oh', 'Hh', 1], ['N', 'Hh', 0]], highways: [], charges: {},
    pairs: [bp('oh', 'Oh', 'Hh'), lone('nl', 'N', [-1, 0, 0]), lone('od1', 'Od', [.2, 1, 0]), lone('oh1', 'Oh', [-.3, -1, 0])]
  };
  const after = {
    pos: { ...base, Hh: V.add(N, [-1.03, 0, 0]) },
    bonds: [...common, ['Ck', 'Od', 1.5], ['Ck', 'Oh', 1.5], ['Oh', 'Hh', 0], ['N', 'Hh', 1]], highways: [], charges: { Oh: '-', N: '+' },
    pairs: [lone('oh', 'Oh', [1, 0, 0]), bp('nl', 'N', 'Hh'), lone('od1', 'Od', [.2, 1, 0]), lone('oh1', 'Oh', [-.3, -1, 0])]
  };
  // the extra pair hops: double bond to one oxygen, minus charge on the other, then swap
  const afterA = { ...after, bonds: [...common, ['Ck', 'Od', 2], ['Ck', 'Oh', 1], ['Oh', 'Hh', 0], ['N', 'Hh', 1]], charges: { Oh: '-', N: '+' },
    pairs: [lone('oh', 'Oh', [1, -.3, 0]), bp('nl', 'N', 'Hh'), lone('od1', 'Od', [.2, 1, 0]), lone('oh1', 'Oh', [-.3, -1, 0]), lone('hop', 'Oh', [.2, -1, .6])] };
  const afterB = { ...after, bonds: [...common, ['Ck', 'Od', 1], ['Ck', 'Oh', 2], ['Oh', 'Hh', 0], ['N', 'Hh', 1]], charges: { Od: '-', N: '+' },
    pairs: [lone('oh', 'Oh', [1, -.3, 0]), bp('nl', 'N', 'Hh'), lone('od1', 'Od', [.2, 1, 0]), lone('oh1', 'Oh', [-.3, -1, 0]), lone('hop', 'Od', [.2, 1, .6])] };
  return { atoms, forms: { before, after, afterA, afterB }, rings: [] };
}
function fizz() {
  const atoms = { C: { el: 'C' }, O1: { el: 'O' }, O2: { el: 'O' }, O3: { el: 'O' }, H3: { el: 'H' }, H2: { el: 'H' } };
  const bic = { C: [0, 0, 0], O1: [0, 1.25, 0], O2: [1.1, -.63, 0], O3: [-1.1, -.63, 0], H3: [-1.95, -.12, 0], H2: [2.0, -1.2, 0] };
  const carb = { ...bic, H2: [1.95, -.12, 0] };
  const split = { C: [.2, 2.6, 0], O1: [-.98, 2.6, 0], O2: [1.38, 2.6, 0], O3: [0, -1.6, 0], H3: [-.76, -1.0, 0], H2: [.76, -1.0, 0] };
  const b = (o1, o2, o3, h2, co3) => [['C', 'O1', o1], ['C', 'O2', o2], ['C', 'O3', co3], ['O3', 'H3', 1], ['O2', 'H2', h2], ['O3', 'H2', o3]];
  return {
    atoms, rings: [], forms: {
      bicarb: { pos: bic, bonds: b(2, 1, 0, 0, 1), highways: [], charges: { O2: '-' }, gone: ['H2'] },
      carbonic: { pos: carb, bonds: b(2, 1, 0, 1, 1), highways: [], charges: {} },
      split: { pos: split, bonds: b(2, 2, 1, 0, 0), highways: [], charges: {} }
    }
  };
}
function methylamine() {
  const atoms = { C: { el: 'C' }, H1: { el: 'H' }, H2: { el: 'H' }, H3: { el: 'H' }, N: { el: 'N' }, Hn1: { el: 'H' }, Hn2: { el: 'H' } };
  const C = [-.75, 0, 0], N = [.72, 0, 0];
  const pos = { C, N, H1: V.add(C, [-.4, .95, 0]), H2: V.add(C, [-.4, -.45, .84]), H3: V.add(C, [-.4, -.45, -.84]), Hn1: V.add(N, [.35, -.5, .8]), Hn2: V.add(N, [.35, -.5, -.8]) };
  const bonds = [['C', 'H1', 1], ['C', 'H2', 1], ['C', 'H3', 1], ['C', 'N', 1], ['N', 'Hn1', 1], ['N', 'Hn2', 1]];
  return { atoms, rings: [], forms: { only: { pos, bonds, highways: [], charges: {}, pairs: [lone('nl', 'N', [.4, 1, 0]), bp('cn', 'C', 'N'), bp('n1', 'N', 'Hn1'), bp('n2', 'N', 'Hn2')] } } };
}

// Side quest: atoms share electrons to make bonds. Each form bonds one more hydrogen.
function joinDef(centre, hDirs, loneDirs) {
  const atoms = { X: { el: centre } }, n = hDirs.length, forms = {};
  hDirs.forEach((_, i) => { atoms['H' + i] = { el: 'H' }; });
  const wait = i => [1.5, 1.6 - i * 1.1, 0], X0 = [-1.5, 0, 0];
  for (let k = 0; k <= n; k++) {
    const pos = { X: X0 }, bonds = [], pairs = loneDirs.map((d, i) => lone('l' + i, 'X', d));
    hDirs.forEach((d, i) => {
      const bonded = i < k;
      pos['H' + i] = bonded ? V.add(X0, V.mul(V.norm(d), 1.05)) : wait(i);
      bonds.push(['X', 'H' + i, bonded ? 1 : 0]);
      if (bonded) { pairs.push({ id: 'x' + i, kind: 'bond1', a: 'X', b: 'H' + i, side: -1 }, { id: 'h' + i, kind: 'bond1', a: 'X', b: 'H' + i, side: 1 }); }
      else { pairs.push({ id: 'x' + i, kind: 'single', atom: 'X', dir: d }, { id: 'h' + i, kind: 'single', atom: 'H' + i, dir: [-1, 0, 0] }); }
    });
    forms['k' + k] = { pos, bonds, highways: [], charges: {}, pairs };
  }
  return { atoms, rings: [], forms };
}
const TETRA = [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]].map(V.norm);
// Real shapes: four electron groups (bonds or spare pairs) spread out to the corners of a tetrahedron,
// about 109.5° apart. Methane is a tetrahedron, ammonia a pyramid with its spare pair on top,
// and water is bent, with its two spare pairs sticking out in front and behind.
const T_UP = [0, 1, 0], T_LOW = [90, 210, 330].map(a => [.943 * Math.cos(a * D2R), -1 / 3, .943 * Math.sin(a * D2R)]);
const joinWater = () => joinDef('O', [[.816, -.577, 0], [-.816, -.577, 0]], [[0, .577, .816], [0, .577, -.816]]);
const joinAmmonia = () => joinDef('N', T_LOW, [T_UP]);
const joinMethane = () => joinDef('C', [T_UP, ...T_LOW], []);

// Red cabbage: cyanidin (anthocyanin core, sugars left off) in four forms.
function cyanidin() {
  const b = builder(), R = 1.4, hex = (c, a) => V.add(c, [R * Math.cos(a * D2R), R * Math.sin(a * D2R), 0]);
  const C0 = [0, 0, 0];
  const ringC = { O1: 150, C2: 90, C3: 30, C4: -30, C4a: -90, C8a: -150 };
  for (const [id, a] of Object.entries(ringC)) b.A(id, id === 'O1' ? 'O' : 'C', hex(C0, a));
  const A0 = [-1.2125, -2.1, 0];
  for (const [id, a] of Object.entries({ C5: -30, C6: -90, C7: -150, C8: 150 })) b.A(id, 'C', hex(A0, a));
  const RB = ring6(b, 'B', V.add(b.pos.C2, [0, 1.48, 0]), 90 * D2R);
  const sub = (O, at, center, hid, side = 1) => { const u = V.norm(V.sub(b.pos[at], center)); const o = b.A(O, 'O', V.add(b.pos[at], V.mul(u, 1.36))); b.A(hid, 'H', V.add(o, V.mul(V.rot2(u, side * 60 * D2R), .97))); };
  sub('O3', 'C3', C0, 'H3o'); sub('O5', 'C5', A0, 'H5o'); sub('O7', 'C7', A0, 'H7o', -1);
  sub('O3p', 'B2', RB.c, 'H3p'); sub('O4p', 'B3', RB.c, 'H4p');
  const hOn = (at, center, id) => b.A(id, 'H', V.add(b.pos[at], V.mul(V.norm(V.sub(b.pos[at], center)), 1.08)));
  hOn('C4', C0, 'H4'); hOn('C6', A0, 'H6'); hOn('C8', A0, 'H8'); hOn('B1', RB.c, 'HB1'); hOn('B4', RB.c, 'HB4'); hOn('B5', RB.c, 'HB5');
  b.A('Ox', 'O', V.add(b.pos.C2, [-1.05, .6, 0])); // oxygen from water, only in the open (chalcone) form
  const hs = [['C4', 'H4'], ['C6', 'H6'], ['C8', 'H8'], ['B1', 'HB1'], ['B4', 'HB4'], ['B5', 'HB5'], ['C3', 'O3'], ['O3', 'H3o'], ['C5', 'O5'], ['O5', 'H5o'], ['C7', 'O7'], ['B2', 'O3p'], ['O3p', 'H3p'], ['B3', 'O4p'], ['C2', 'B0']];
  const ringBo = ringBonds(RB.ids, [0, 2, 4]);
  const base = o => [...hs.map(([a, c]) => [a, c, 1]), ...ringBo, ...o];
  const core = [...Object.keys(ringC), 'C5', 'C6', 'C7', 'C8', ...RB.ids];
  const forms = {
    red: { bonds: base([['O1', 'C2', 2], ['C2', 'C3', 1], ['C3', 'C4', 2], ['C4', 'C4a', 1], ['C4a', 'C8a', 2], ['C8a', 'O1', 1], ['C4a', 'C5', 1], ['C5', 'C6', 2], ['C6', 'C7', 1], ['C7', 'C8', 2], ['C8', 'C8a', 1], ['O7', 'H7o', 1], ['O4p', 'H4p', 1], ['C2', 'Ox', 0]]),
      highways: [core], charges: { O1: '+' }, absorb: 520, liquid: '#c81d4a', gone: ['Ox'] },
    purple: { bonds: base([['O1', 'C2', 1], ['C2', 'C3', 2], ['C3', 'C4', 1], ['C4', 'C4a', 2], ['C4a', 'C8a', 1], ['C8a', 'O1', 1], ['C4a', 'C5', 1], ['C5', 'C6', 2], ['C6', 'C7', 1], ['C7', 'C8', 1], ['C8', 'C8a', 2], ['C7', 'O7', 2], ['O7', 'H7o', 0], ['O4p', 'H4p', 1], ['C2', 'Ox', 0]]),
      highways: [[...core, 'O7']], charges: {}, absorb: 565, liquid: '#7a3fa0', gone: ['Ox', 'H7o'] },
    blue: { bonds: base([['O1', 'C2', 1], ['C2', 'C3', 2], ['C3', 'C4', 1], ['C4', 'C4a', 2], ['C4a', 'C8a', 1], ['C8a', 'O1', 1], ['C4a', 'C5', 1], ['C5', 'C6', 2], ['C6', 'C7', 1], ['C7', 'C8', 1], ['C8', 'C8a', 2], ['C7', 'O7', 2], ['O7', 'H7o', 0], ['O4p', 'H4p', 0], ['C2', 'Ox', 0]]),
      highways: [[...core, 'O7', 'O4p']], charges: { O4p: '-' }, absorb: 600, liquid: '#3f5fc8', gone: ['Ox', 'H7o', 'H4p'] },
    yellow: { bonds: base([['O1', 'C2', 0], ['C2', 'C3', 1], ['C3', 'C4', 2], ['C4', 'C4a', 1], ['C4a', 'C8a', 2], ['C8a', 'O1', 1], ['C4a', 'C5', 1], ['C5', 'C6', 2], ['C6', 'C7', 1], ['C7', 'C8', 2], ['C8', 'C8a', 1], ['O7', 'H7o', 0], ['O4p', 'H4p', 0], ['C2', 'Ox', 2]]),
      highways: [[...core.filter(x => x !== 'O1'), 'Ox']], charges: { O1: '-', O7: '-', O4p: '-' }, absorb: 410, liquid: '#d8c22a', gone: ['H7o', 'H4p'] }
  };
  for (const [name, f] of Object.entries(forms)) {
    const pos = {}; for (const id in b.pos) pos[id] = b.pos[id].slice();
    if (name === 'yellow') { // the middle ring springs open
      const shiftB = [1.5, .5, 0];
      for (const id of [...RB.ids, 'O3p', 'H3p', 'O4p', 'H4p', 'HB1', 'HB4', 'HB5']) pos[id] = V.add(pos[id], shiftB);
      pos.C2 = V.add(pos.C2, [1.05, .35, 0]); pos.Ox = V.add(pos.C2, [-.9, .75, 0]);
    }
    f.pos = pos;
  }
  recenter(forms);
  return { atoms: b.atoms, forms, rings: [Object.keys(ringC), ['C4a', 'C5', 'C6', 'C7', 'C8', 'C8a'], RB.ids] };
}

// ───────────────────────── Three.js scene ─────────────────────────
const canvasHost = $('#world');
let renderer;
try {
  renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true }); renderer.setClearColor(0x000000, 0);
} catch (e) { $('#fail').hidden = false; return; }
renderer.setPixelRatio(Math.min(devicePixelRatio, 1.5));
canvasHost.append(renderer.domElement);
const scene = new THREE.Scene();
const NAVY = new THREE.Color('#0b1a2e');
scene.background = null; // the page's Midnight / Instrument gradient shows through
const camera = new THREE.PerspectiveCamera(34, 1, .1, 200);
const insetRenderer = new THREE.WebGLRenderer({ antialias: true });
insetRenderer.setPixelRatio(Math.min(devicePixelRatio, 2));
$('#inset').append(insetRenderer.domElement);
const insetCam = new THREE.PerspectiveCamera(30, 1, .1, 60);
insetCam.position.set(0, 1.25, 4.3); insetCam.lookAt(0, 1.0, 0);

const grad = new THREE.DataTexture(new Uint8Array([105, 175, 255]), 3, 1, THREE.RedFormat);
grad.minFilter = grad.magFilter = THREE.NearestFilter; grad.needsUpdate = true;
const toon = (color, extra = {}) => new THREE.MeshToonMaterial({ color, gradientMap: grad, ...extra });
const INK = new THREE.MeshBasicMaterial({ color: 0x141414, side: THREE.BackSide });
function outline(mesh, s = 1.05, mat = INK) {
  const h = new THREE.Mesh(mesh.geometry, mat); h.scale.setScalar(s); mesh.add(h); return mesh;
}
scene.add(new THREE.AmbientLight(0xffffff, 1.1));
const sun = new THREE.DirectionalLight(0xffffff, 2.4); sun.position.set(-4, 9, 8); scene.add(sun);

// Bench world
const bench = new THREE.Group(); scene.add(bench);
// scene palette: Midnight lab for the story, Instrument (amber on near-black) for side quests
const PAL = {
  story: { top: '#22416a', front: '#0f2440', shelf: '#1d3a5e', disc: '#10243f', ring: '#4f7fb0', water: '#28466e', waterH: '#3a5d8a', glow: '#35dcff' },
  lab: { top: '#3a2c18', front: '#1a1309', shelf: '#4a3820', disc: '#17110a', ring: '#8a6631', water: '#4a3a22', waterH: '#5e4a2c', glow: '#ffb547' }
};
const SM = { top: toon(PAL.story.top), front: toon(PAL.story.front), shelf: toon(PAL.story.shelf), water: toon(PAL.story.water), waterH: toon(PAL.story.waterH),
  disc: new THREE.MeshBasicMaterial({ color: PAL.story.disc }), ring: new THREE.MeshBasicMaterial({ color: PAL.story.ring }) };
let benchCab = null; const shelfProps = [];
// The back shelf lives in its own group so it can be fitted to each screen (see placeShelf): its left
// end sits at the group's origin, on the shelf's top surface, and the board runs far off both sides.
const shelfGroup = new THREE.Group(), SHELF_H = 1.9, SHELF_MIN_Y = 3.1; bench.add(shelfGroup);
{
  const top = outline(new THREE.Mesh(new THREE.BoxGeometry(16, .5, 6), SM.top), 1.01); top.position.set(0, -.25, -.4); bench.add(top);
  const front = new THREE.Mesh(new THREE.BoxGeometry(40, 14, .2), SM.front); front.position.set(0, -7.4, 2.5); bench.add(front);
  // shelf + bottles
  const shelf = outline(new THREE.Mesh(new THREE.BoxGeometry(80, .22, 1.1), SM.shelf), 1.02); shelf.position.set(0, -.11, 0); shelfGroup.add(shelf);
  const bottle = (x, body, cap, h = 1.3) => {
    const g = new THREE.Group();
    const b = outline(new THREE.Mesh(new THREE.CylinderGeometry(.42, .42, h, 28), toon(body)), 1.07); b.position.y = h / 2; g.add(b);
    const n = outline(new THREE.Mesh(new THREE.CylinderGeometry(.2, .32, .35, 20), toon(body)), 1.1); n.position.y = h + .17; g.add(n);
    const c = outline(new THREE.Mesh(new THREE.CylinderGeometry(.24, .24, .28, 20), toon(cap)), 1.1); c.position.y = h + .45; g.add(c);
    const l = new THREE.Mesh(new THREE.CylinderGeometry(.43, .43, h * .4, 28, 1, true), toon('#fdfcfa')); l.position.y = h * .5; g.add(l);
    g.position.set(x + 5.5, 0, 0); shelfGroup.add(g); return g;
  };
  shelfProps.push(bottle(-5, '#7a4a2a', '#e0322b'), bottle(-3.8, '#d9e6ea', '#2f63d6', 1.1), bottle(-2.6, '#8fbfa8', '#f3cf1c', .9));
  const flask = outline(new THREE.Mesh(new THREE.ConeGeometry(.55, 1.1, 28), toon('#cfe9f2')), 1.07); flask.position.set(5.9, .56, 0); shelfGroup.add(flask); shelfProps.push(flask);
  // red cabbage
  const cab = new THREE.Group();
  const core = outline(new THREE.Mesh(new THREE.SphereGeometry(.75, 32, 20), toon('#7d3f98')), 1.05); cab.add(core);
  for (let i = 0; i < 5; i++) {
    const leaf = outline(new THREE.Mesh(new THREE.SphereGeometry(.62, 24, 14, 0, Math.PI), toon(i % 2 ? '#9a56b4' : '#6d3487')), 1.05);
    leaf.rotation.set(.3, i * 1.25, .5); leaf.position.set(Math.cos(i * 1.25) * .3, -.1, Math.sin(i * 1.25) * .3); cab.add(leaf);
  }
  cab.position.set(5.6, .7, -1.6); bench.add(cab);
  const half = outline(new THREE.Mesh(new THREE.CylinderGeometry(.6, .6, .18, 32), toon('#e9d7ee')), 1.06); half.position.set(6.3, .1, -.4); half.rotation.z = .1; cab.add(half); half.position.sub(cab.position);
  benchCab = cab;
}
// lamp, beams and screen
const lamp = new THREE.Group(); bench.add(lamp);
{
  const base = outline(new THREE.Mesh(new THREE.CylinderGeometry(.7, .8, .22, 32), toon('#3d4450')), 1.05); base.position.y = .11; lamp.add(base);
  const pole = outline(new THREE.Mesh(new THREE.CylinderGeometry(.08, .08, 1.0, 12), toon('#3d4450')), 1.25); pole.position.y = .6; lamp.add(pole);
  const head = outline(new THREE.Mesh(new THREE.CylinderGeometry(.42, .3, .9, 28), toon('#f42324')), 1.06); head.rotation.z = -Math.PI / 2; head.position.set(.25, 1.1, 0); lamp.add(head);
  const lens = new THREE.Mesh(new THREE.CircleGeometry(.38, 28), new THREE.MeshBasicMaterial({ color: 0xfff8dc })); lens.rotation.y = Math.PI / 2; lens.position.set(.71, 1.1, 0); lamp.add(lens);
  lamp.position.set(-5.2, 0, 0);
}
const beamMat = new THREE.MeshBasicMaterial({ color: 0xfff1b8, transparent: true, opacity: .95, depthWrite: false });
const beamIn = new THREE.Mesh(new THREE.CylinderGeometry(.2, .2, 1, 20), beamMat);
beamIn.rotation.z = Math.PI / 2; bench.add(beamIn);
// the light leaving the glass fades away gently (there's no screen to catch it)
const beamFade = (() => { const c = document.createElement('canvas'); c.width = 4; c.height = 128; const g = c.getContext('2d'), gr = g.createLinearGradient(0, 0, 0, 128); gr.addColorStop(0, '#fff'); gr.addColorStop(.45, '#fff'); gr.addColorStop(1, '#000'); g.fillStyle = gr; g.fillRect(0, 0, 4, 128); return new THREE.CanvasTexture(c); })();
const beamOutMat = new THREE.MeshBasicMaterial({ color: 0xffffff, transparent: true, opacity: .8, depthWrite: false, alphaMap: beamFade });
const beamOut = new THREE.Mesh(new THREE.CylinderGeometry(.2, .2, 1, 20), beamOutMat); beamOut.rotation.z = Math.PI / 2; bench.add(beamOut);
const screen = new THREE.Group(); bench.add(screen);
{
  const card = outline(new THREE.Mesh(new THREE.BoxGeometry(.14, 2.3, 2.0), toon('#fdfcfa')), 1.04); card.position.y = 1.15; screen.add(card);
  const foot = outline(new THREE.Mesh(new THREE.BoxGeometry(.7, .14, 1.4), toon('#3d4450')), 1.06); foot.position.y = .07; screen.add(foot);
  screen.position.set(4.3, 0, 0); screen.rotation.y = -.55;
  screen.children.forEach(m => { m.visible = false; }); // removed: the coloured beam already shows the colour that comes out
}
const spotMat = new THREE.MeshBasicMaterial({ color: 0xffffff });
const spot = new THREE.Mesh(new THREE.CircleGeometry(.42, 32), spotMat); spot.rotation.y = -Math.PI / 2; spot.position.set(-.08, 1.1, 0); screen.add(spot); spot.material.visible = false;

function makeGlass(x) {
  const g = new THREE.Group();
  const glassMat = new THREE.MeshToonMaterial({ color: '#e7f6ff', gradientMap: grad, transparent: true, opacity: .28, depthWrite: false });
  const body = new THREE.Mesh(new THREE.CylinderGeometry(1.0, .92, 2.6, 40, 1, true), glassMat); body.position.y = 1.3;
  // cel outline: rim, base ring and the two silhouette edges (a back-face hull would show through the glass)
  const inkLine = new THREE.MeshBasicMaterial({ color: 0x141414 });
  for (const sx of [-1, 1]) { const e = new THREE.Mesh(new THREE.CylinderGeometry(.024, .024, 2.6, 8), inkLine); e.position.set(sx * .965, 1.3, 0); e.rotation.z = sx * -.031; g.add(e); }
  const foot = new THREE.Mesh(new THREE.TorusGeometry(.93, .024, 8, 64), inkLine); foot.rotation.x = Math.PI / 2; foot.position.y = .01; g.add(foot);
  const rim = new THREE.Mesh(new THREE.TorusGeometry(1.0, .03, 8, 64), new THREE.MeshBasicMaterial({ color: 0x141414 })); rim.rotation.x = Math.PI / 2; rim.position.y = 2.6; g.add(rim);
  const bottom = outline(new THREE.Mesh(new THREE.CylinderGeometry(.92, .92, .16, 40), toon('#d6eef8')), 1.02); bottom.position.y = .08; g.add(bottom);
  const liqMat = toon('#dfeff0', { transparent: true, opacity: .85 });
  const liq = new THREE.Mesh(new THREE.CylinderGeometry(.9, .86, 1.7, 40), liqMat); liq.position.y = 1.0; g.add(liq);
  const surfMat = new THREE.MeshBasicMaterial({ color: 0xffffff, transparent: true, opacity: .9 });
  const surf = new THREE.Mesh(new THREE.CircleGeometry(.9, 40), surfMat); surf.rotation.x = -Math.PI / 2; surf.position.y = 1.851; g.add(surf);
  const shine = new THREE.Mesh(new THREE.PlaneGeometry(.12, 1.9), new THREE.MeshBasicMaterial({ color: 0xffffff, transparent: true, opacity: .7 })); shine.position.set(-.55, 1.4, .82); g.add(shine);
  g.add(body);
  const cloth = outline(new THREE.Mesh(new THREE.ConeGeometry(1.35, 3.1, 40, 1, true), toon('#6b5ca5', { side: THREE.DoubleSide })), 1.03);
  cloth.position.y = 1.55; cloth.visible = false; g.add(cloth);
  const knob = outline(new THREE.Mesh(new THREE.SphereGeometry(.22, 20, 12), toon('#f3cf1c')), 1.12); knob.position.y = 1.65; cloth.add(knob);
  g.position.x = x; bench.add(g);
  const col = new THREE.Color();
  return {
    g, cloth, current: '#dfeff0',
    set(hex) {
      this.current = hex;
      liq.visible = surf.visible = !!hex;
      if (!hex) return;
      col.set(hex); liqMat.color.copy(col);
      // near-colourless liquids (water, a splash of lemon) stay see-through
      const hx = col.getHex(), pale = ((hx >> 16) & 255) + ((hx >> 8) & 255) + (hx & 255) > 2.55 * 255; // judged on the colour as written, not the linear value
      liqMat.opacity = pale ? .2 : .97;
      surfMat.color.copy(col).lerp(new THREE.Color('#ffffff'), .35);
      surfMat.opacity = pale ? .35 : .95;
    }
  };
}
const glasses = [makeGlass(0), makeGlass(-2.7), makeGlass(2.7)];
const mainGlass = glasses[0];
const glowTex = (() => { const c = document.createElement('canvas'); c.width = c.height = 128; const g = c.getContext('2d'); const r = g.createRadialGradient(64, 64, 0, 64, 64, 64); r.addColorStop(0, 'rgba(255,255,255,.42)'); r.addColorStop(.5, 'rgba(255,255,255,.12)'); r.addColorStop(1, 'rgba(255,255,255,0)'); g.fillStyle = r; g.fillRect(0, 0, 128, 128); const t = new THREE.CanvasTexture(c); t.colorSpace = THREE.SRGBColorSpace; return t; })();
const glassGlow = new THREE.Sprite(new THREE.SpriteMaterial({ map: glowTex, color: PAL.story.glow, transparent: true, depthWrite: false, opacity: .55 }));
glassGlow.scale.set(7, 6, 1); glassGlow.position.set(0, 1.3, -1.6); mainGlass.g.add(glassGlow);
// the "?" tag on the mystery liquid (step 1)
const mysteryTag = new THREE.Sprite(new THREE.SpriteMaterial({ map: labelTexture((g, w, h) => { g.fillStyle = '#eef3f8'; g.strokeStyle = '#040b16'; g.lineWidth = 4; g.beginPath(); g.roundRect(10, 10, w - 20, h - 20, 22); g.fill(); g.stroke(); g.fillStyle = '#0b1a2e'; g.font = '700 84px "Baloo 2", sans-serif'; g.textAlign = 'center'; g.textBaseline = 'middle'; g.fillText('?', w / 2, h / 2 + 6); }), transparent: true }));
mysteryTag.scale.setScalar(.62); mysteryTag.position.set(.62, .75, 1.02); mysteryTag.material.rotation = -.12; mysteryTag.renderOrder = 6; mainGlass.g.add(mysteryTag); mysteryTag.visible = false;
function setScenePalette(lab) {
  const P = lab ? PAL.lab : PAL.story;
  for (const k of ['top', 'front', 'shelf', 'water', 'waterH', 'disc', 'ring']) SM[k].color.set(P[k]);
  glassGlow.material.color.set(P.glow);
  insetRenderer.setClearColor(lab ? '#17110a' : '#0b1a2e');
}
function setBeam(on, seenHex) {
  beamIn.visible = beamOut.visible = spot.visible = on;
  const gx = mainGlass.g.position.x, lx = -4.3, sx = 4.15;
  beamIn.scale.y = gx - 1 - lx; beamIn.position.set((lx + gx - 1) / 2, 1.1, 0);
  beamOut.scale.y = sx - gx - 1; beamOut.position.set((gx + 1 + sx) / 2, 1.1, 0);
  const c = new THREE.Color(seenHex && seenHex !== LIQUID.clear ? seenHex : '#ffffff');
  beamOutMat.color.copy(c); spotMat.color.copy(c);
}

// Molecule stage (far above the bench, seen through the "magnifier")
const molStage = new THREE.Group(); molStage.position.set(0, 60, 0); scene.add(molStage);
{
  const disc = new THREE.Mesh(new THREE.CircleGeometry(19, 72), SM.disc); disc.position.set(3, 0, -7); molStage.add(disc);
  const ring = new THREE.Mesh(new THREE.TorusGeometry(19, .16, 8, 120), SM.ring); ring.position.set(3, 0, -7); molStage.add(ring);
  // drifting water molecules give the liquid context
  const wMat = SM.water, hMat = SM.waterH;
  for (let i = 0; i < 18; i++) {
    const w = new THREE.Group();
    const o = new THREE.Mesh(new THREE.SphereGeometry(.34, 16, 10), wMat); w.add(o);
    for (const s of [-1, 1]) { const h = new THREE.Mesh(new THREE.SphereGeometry(.22, 12, 8), hMat); h.position.set(s * .4, -.3, 0); w.add(h); }
    const a = i * 2.39996, r = 6 + (i * 37 % 9);
    w.position.set(Math.cos(a) * r, Math.sin(a) * r * .62, -3 - (i % 3));
    w.userData = { a, r, sp: .04 + (i % 5) * .012, z: w.position.z };
    molStage.add(w);
  }
}

// ───────────────────────── text sprites ─────────────────────────
function labelTexture(draw, w = 128, h = 128, ss = 2) {
  const c = document.createElement('canvas'); c.width = w * ss; c.height = h * ss;
  const g = c.getContext('2d'); g.scale(ss, ss); draw(g, w, h);
  const t = new THREE.CanvasTexture(c); t.colorSpace = THREE.SRGBColorSpace;
  t.anisotropy = Math.min(8, renderer.capabilities.getMaxAnisotropy()); return t;
}
function symbolSprite(text, fill, stroke, scale = .5) {
  const tex = labelTexture((g, w, h) => {
    g.font = '600 88px "Baloo 2", sans-serif'; g.textAlign = 'center'; g.textBaseline = 'middle';
    g.lineWidth = 10; g.strokeStyle = stroke; g.lineJoin = 'round'; g.strokeText(text, w / 2, h / 2 + 6);
    g.fillStyle = fill; g.fillText(text, w / 2, h / 2 + 6);
  });
  const s = new THREE.Sprite(new THREE.SpriteMaterial({ map: tex, depthTest: true, depthWrite: false }));
  s.scale.setScalar(scale); s.renderOrder = 5; return s;
}
function chargeSprite(sign) {
  const tex = labelTexture((g, w, h) => {
    g.fillStyle = '#fdfcfa'; g.strokeStyle = '#141414'; g.lineWidth = 9;
    g.beginPath(); g.arc(w / 2, h / 2, 46, 0, TAU); g.fill(); g.stroke();
    g.lineWidth = 12; g.lineCap = 'round'; g.beginPath(); g.moveTo(w / 2 - 22, h / 2); g.lineTo(w / 2 + 22, h / 2);
    if (sign === '+') { g.moveTo(w / 2, h / 2 - 22); g.lineTo(w / 2, h / 2 + 22); }
    g.stroke();
  });
  const s = new THREE.Sprite(new THREE.SpriteMaterial({ map: tex, depthTest: false }));
  s.scale.setScalar(.36); s.renderOrder = 8; return s;
}
function ionTexture(main, sign) {
  return labelTexture((g, w, h) => {
    g.font = '600 74px "Baloo 2", sans-serif'; g.textBaseline = 'middle'; g.textAlign = 'right';
    g.lineWidth = 10; g.strokeStyle = '#141414'; g.lineJoin = 'round'; g.fillStyle = '#fdfcfa';
    g.strokeText(main, w * .66, h / 2 + 8); g.fillText(main, w * .66, h / 2 + 8);
    g.font = '700 70px "Baloo 2", sans-serif'; g.textAlign = 'left';
    g.strokeText(sign, w * .68, h / 2 - 22); g.fillText(sign, w * .68, h / 2 - 22);
  }, 256, 128);
}
const ringTex = labelTexture((g, w, h) => { g.strokeStyle = '#fff'; g.lineWidth = 2.2; g.beginPath(); g.arc(w / 2, h / 2, 58, 0, TAU); g.stroke(); }, 128, 128, 4);

// ───────────────────────── molecule view ─────────────────────────
const EL = {
  C: { r: .34, c: '#4a5262' }, H: { r: .22, c: '#f4f1ea' }, O: { r: .38, c: '#e5483f' },
  N: { r: .38, c: '#3f7fe0' }, S: { r: .44, c: '#f2c230' }, Cl: { r: .48, c: '#5fbf4a' }
};
// Pauling electronegativity: who pulls shared electrons harder
const EN = { H: 2.2, C: 2.55, N: 3.04, O: 3.44, Cl: 3.16, S: 2.58 };
const PAIR_MAT = new THREE.MeshBasicMaterial({ color: '#ffd84a' });
const bondKey = (a, b) => a < b ? a + '|' + b : b + '|' + a;
const cylGeo = new THREE.CylinderGeometry(1, 1, 1, 14, 1, true);
const sphGeo = new THREE.SphereGeometry(1, 28, 18);
const BOND_MAT = toon('#ddd6c6');
const HW_MAT = () => new THREE.MeshBasicMaterial({ color: '#35dcff', transparent: true, opacity: 0, depthWrite: false, blending: THREE.AdditiveBlending });
const DOT_MAT = new THREE.MeshBasicMaterial({ color: '#ffd84a' });

class MolView {
  constructor(def) {
    this.def = def; this.group = new THREE.Group(); molStage.add(this.group);
    this.atomObj = {}; this.bondObj = {}; this.override = {}; this.hiddenAtoms = new Set();
    this.from = this.to = Object.keys(def.forms)[0]; this.t = 1; this.highwayShown = 1; this.dots = [];
    for (const [id, a] of Object.entries(def.atoms)) {
      const e = EL[a.el], m = new THREE.Mesh(sphGeo, toon(e.c));
      m.scale.setScalar(e.r); outline(m, 1 + .05 / e.r);
      m.userData.id = id; this.group.add(m);
      const o = { mesh: m, r: e.r, el: a.el, pos: new THREE.Vector3(), vis: 1 };
      if (['O', 'N', 'S', 'Cl'].includes(a.el)) {
        o.label = symbolSprite(a.el, a.el === 'S' ? '#141414' : '#fdfcfa', a.el === 'S' ? '#f2c230' : '#141414', .46); this.group.add(o.label);
      }
      o.charge = chargeSprite('-'); o.chargePlus = chargeSprite('+'); o.charge.visible = o.chargePlus.visible = false;
      this.group.add(o.charge, o.chargePlus);
      this.atomObj[id] = o;
    }
    const keys = new Set();
    for (const f of Object.values(def.forms)) for (const [a, b] of f.bonds) keys.add(bondKey(a, b));
    const neighbours = {};
    for (const k of keys) { const [a, b] = k.split('|'); (neighbours[a] ||= []).push(b); (neighbours[b] ||= []).push(a); }
    for (const k of keys) {
      const [a, b] = k.split('|');
      const s1 = new THREE.Mesh(cylGeo, BOND_MAT), s2 = new THREE.Mesh(cylGeo, BOND_MAT);
      const h1 = new THREE.Mesh(cylGeo, INK), h2 = new THREE.Mesh(cylGeo, INK);
      const hw = new THREE.Mesh(cylGeo, HW_MAT());
      this.group.add(h1, h2, s1, s2, hw);
      const ring = def.rings.find(r => r.includes(a) && r.includes(b));
      const ref = (neighbours[a] || []).find(x => x !== b && def.atoms[x].el !== 'H') || (neighbours[b] || []).find(x => x !== a && def.atoms[x].el !== 'H');
      this.bondObj[k] = { a, b, s1, s2, h1, h2, hw, ring, ref, order: 0, glow: 0 };
    }
    this.formData = {};
    for (const [name, f] of Object.entries(def.forms)) {
      const orders = {}, glow = {};
      for (const [a, b, o] of f.bonds) orders[bondKey(a, b)] = o;
      for (const h of f.highways) for (const k of keys) { const [a, b] = k.split('|'); if (h.includes(a) && h.includes(b) && (orders[k] || 0) > 0) glow[k] = 1; }
      const w = f.weights || {};
      for (const k of Object.keys(glow)) {
        const [a, b] = k.split('|'), named = w[a + '-' + b] ?? w[b + '-' + a];
        if (named !== undefined) glow[k] = named;
        else if (w.ring2 !== undefined && def.ring2 && def.ring2.includes(a) && def.ring2.includes(b)) glow[k] = w.ring2;
      }
      // highway pieces: size of each connected piece sets how fast it "rings"
      const parent = {}, find = x => parent[x] === x ? x : (parent[x] = find(parent[x]));
      for (const k of Object.keys(glow)) { const [a, b] = k.split('|'); parent[a] ??= a; parent[b] ??= b; parent[find(a)] = find(b); }
      const size = {}; for (const a of Object.keys(parent)) size[find(a)] = (size[find(a)] || 0) + 1;
      const pieceSize = {}; for (const k of Object.keys(glow)) pieceSize[k] = size[find(k.split('|')[0])];
      const pairs = {}; for (const pr of f.pairs || []) pairs[pr.id] = pr;
      this.formData[name] = { orders, glow, pieceSize, pairs, slosh: f.slosh ?? 1, gone: new Set(f.gone || []) };
    }
    // electron pairs (two yellow dots each)
    this.pairsShown = 0; this.pairObj = {};
    for (const fd of Object.values(this.formData)) for (const id of Object.keys(fd.pairs)) if (!this.pairObj[id]) {
      this.pairObj[id] = [0, 1].map(() => { const m = new THREE.Mesh(sphGeo, PAIR_MAT); outline(m, 1.45); m.scale.setScalar(.08); m.renderOrder = 7; this.group.add(m); return m; });
    }
    // sloshing electrons along an ordered path (push-pull picture)
    this.sloshOn = false; this.sloshDots = [];
    if (def.sloshPath) for (let i = 0; i < 7; i++) { const m = outline(new THREE.Mesh(sphGeo, DOT_MAT), 1.35); m.scale.setScalar(.15); m.renderOrder = 6; m.visible = false; this.group.add(m); this.sloshDots.push(m); }
    this.notes = false; this.time = 0;
    let rad = 0; for (const f of Object.values(def.forms)) for (const p of Object.values(f.pos)) rad = Math.max(rad, Math.hypot(...p));
    this.radius = rad + .6;
    // half-width and half-height over every form, so the camera can frame the widest moment
    let ex = 0, ey = 0;
    for (const [name, f] of Object.entries(def.forms)) for (const [id, p] of Object.entries(f.pos)) { if ((f.gone || []).includes(id)) continue; ex = Math.max(ex, Math.abs(p[0])); ey = Math.max(ey, Math.abs(p[1])); }
    this.ext = [ex + .9, ey + .9];
    this.rotX = 0; this.rotY = 0; this.tRotX = 0; this.tRotY = 0;
    this.group.visible = false;
    this.halos = [];
    this.update(0);
  }
  get form() { return this.to; }
  setForm(name) { this.from = this.to = name; this.t = 1; this.rebuildDots(); }
  morph(name, dur = 2.2) {
    this.from = this.to; this.to = name; this.t = 0;
    return tween(dur, t => { this.t = ease(t); }).then(() => { this.from = name; this.t = 1; this.rebuildDots(); });
  }
  atomPos(id) {
    if (this.override[id]) return this.override[id];
    const f = this.def.forms[this.from].pos[id], g = this.def.forms[this.to].pos[id];
    return [lerp(f[0], g[0], this.t), lerp(f[1], g[1], this.t), lerp(f[2], g[2], this.t)];
  }
  atomWorld(id) { return this.group.localToWorld(this.atomObj[id].pos.clone()); }
  update(dt) {
    const F = this.formData[this.from], T = this.formData[this.to], t = this.t;
    // zoomed in, atoms and sticks grow more slowly than the molecule, so lines stay crisp
    const TH = this === activeMol ? molThin() : 1;
    const ss = (sp, k = TH) => { sp.userData.s0 ??= sp.scale.x; sp.scale.setScalar(sp.userData.s0 * k); };
    this.rotX += (this.tRotX - this.rotX) * Math.min(1, dt * 8); this.rotY += (this.tRotY - this.rotY) * Math.min(1, dt * 8);
    this.group.rotation.set(this.rotX, this.rotY, 0);
    // camera direction in local space, for labels
    this.group.updateMatrixWorld();
    const inv = new THREE.Matrix4().copy(this.group.matrixWorld).invert();
    const camLocal = camera.position.clone().applyMatrix4(inv);
    const up = new THREE.Vector3(0, 1, 0).transformDirection(inv), right = new THREE.Vector3(1, 0, 0).transformDirection(inv);
    for (const [id, o] of Object.entries(this.atomObj)) {
      const p = this.atomPos(id); o.pos.set(p[0], p[1], p[2]);
      let vis = 1;
      if (!this.override[id]) {
        const gf = F.gone.has(id), gt = T.gone.has(id);
        vis = gf && gt ? 0 : gf ? t : gt ? 1 - t : 1;
      }
      if (this.hiddenAtoms.has(id)) vis = 0;
      o.vis = vis;
      o.mesh.visible = vis > .02; o.mesh.position.copy(o.pos); o.mesh.scale.setScalar(o.r * TH * Math.max(vis, .02));
      const toCam = camLocal.clone().sub(o.pos).normalize();
      if (o.label) { o.label.visible = vis > .5; o.label.position.copy(o.pos).addScaledVector(toCam, o.r * TH + .02); ss(o.label); }
      const cf = this.def.forms[this.from].charges[id], ct = this.def.forms[this.to].charges[id];
      const cv = t < .5 ? cf : ct;
      const cp = o.pos.clone().addScaledVector(right, (o.r + .12) * TH).addScaledVector(up, (o.r + .1) * TH).addScaledVector(toCam, .4);
      ss(o.charge); ss(o.chargePlus);
      o.charge.visible = cv === '-' && vis > .5; o.chargePlus.visible = cv === '+' && vis > .5;
      o.charge.position.copy(cp); o.chargePlus.position.copy(cp);
    }
    this.time += dt;
    // electron pairs
    const pairPlace = (pr) => {
      if (!pr) return null;
      if (pr.kind === 'bond') {
        const A = this.atomObj[pr.a], B = this.atomObj[pr.b];
        // place the shared pair in the gap between the two atoms, shifted toward the stronger puller
        const d = B.pos.clone().sub(A.pos), len = d.length(), u = d.clone().normalize();
        const gap0 = A.r + .06, gap1 = len - B.r - .06, f = clamp(.5 + (EN[B.el] - EN[A.el]) * .55, .08, .92);
        const c = A.pos.clone().addScaledVector(u, lerp(gap0, gap1, f));
        return { c, d };
      }
      if (pr.kind === 'bond1') {
        const A = this.atomObj[pr.a], B = this.atomObj[pr.b], d = B.pos.clone().sub(A.pos), len = d.length(), u = d.clone().normalize();
        const c = A.pos.clone().addScaledVector(u, lerp(A.r + .06, len - B.r - .06, .5));
        return { c, d, side: pr.side };
      }
      const A = this.atomObj[pr.atom], d = new THREE.Vector3(...pr.dir).normalize();
      return { c: A.pos.clone().addScaledVector(d, A.r + .3), d, single: pr.kind === 'single' };
    };
    for (const [id, dots] of Object.entries(this.pairObj)) {
      const pf = pairPlace(F.pairs[id]), pt = pairPlace(T.pairs[id]);
      let c, d, vis = 1;
      const solo = (pt || pf) && ((pt || pf).single || (pt || pf).side !== undefined), side = (pt || pf)?.side;
      if (pf && pt) { c = pf.c.lerp(pt.c, t); d = pf.d.lerp(pt.d, t); }
      else if (pf) { c = pf.c; d = pf.d; vis = 1 - t; } else if (pt) { c = pt.c; d = pt.d; vis = t; } else vis = 0;
      const show = this.pairsShown > .5 && vis > .3;
      dots.forEach((m, i) => {
        m.visible = show && !(solo && i); if (!m.visible) return;
        const off = d.clone().cross(camLocal.clone().sub(c)).normalize().multiplyScalar(solo ? (side ? side * .11 : 0) : i ? .11 : -.11);
        m.position.copy(c).add(off.multiplyScalar(TH)).addScaledVector(camLocal.clone().sub(c).normalize(), .14); m.scale.setScalar(.08 * TH);
      });
    }
    const yAxis = new THREE.Vector3(0, 1, 0);
    for (const [k, b] of Object.entries(this.bondObj)) {
      const oa = this.atomObj[b.a], ob = this.atomObj[b.b];
      const order = (this.override[b.a] || this.override[b.b]) ? 0 : lerp(F.orders[k] || 0, T.orders[k] || 0, t) * Math.min(oa.vis, ob.vis);
      const glow = lerp(F.glow[k] || 0, T.glow[k] || 0, t) * this.highwayShown;
      const A = oa.pos, B = ob.pos, dir = B.clone().sub(A), len = dir.length(); dir.normalize();
      const q = new THREE.Quaternion().setFromUnitVectors(yAxis, dir);
      let perp;
      if (b.ring) {
        const c = new THREE.Vector3(); for (const id of b.ring) c.add(this.atomObj[id].pos); c.multiplyScalar(1 / b.ring.length);
        perp = c.sub(A); perp.addScaledVector(dir, -perp.dot(dir)).normalize();
      } else if (b.ref) {
        perp = this.atomObj[b.ref].pos.clone().sub(A); perp.addScaledVector(dir, -perp.dot(dir));
        if (perp.lengthSq() < 1e-4) perp.set(0, 0, 1); perp.normalize();
      } else perp = new THREE.Vector3(0, 0, 1).cross(dir).normalize();
      const single = clamp(order, 0, 1), dbl = clamp(order - 1, 0, 1);
      const mid = A.clone().add(B).multiplyScalar(.5);
      const place = (m, offset, r, shrink) => {
        m.visible = r > .004; m.quaternion.copy(q); m.position.copy(mid).addScaledVector(perp, offset);
        m.scale.set(r * TH, len * shrink, r * TH);
      };
      const off1 = (b.ring ? 0 : -.11 * dbl) * TH, off2 = (b.ring ? .24 * dbl : .11 * dbl) * TH, shrink2 = b.ring ? .62 : 1;
      place(b.s1, off1, .085 * single, 1); place(b.h1, off1, (.085 + .03) * single, 1);
      place(b.s2, off2, .07 * dbl, shrink2); place(b.h2, off2, (.07 + .03) * dbl, shrink2 * .97);
      let ring = 1;
      if (this.notes && !REDUCE) { const sz = (t < .5 ? F.pieceSize[k] : T.pieceSize[k]) || 6; ring = 1 + .32 * Math.sin(this.time * 70 / sz); }
      b.hw.visible = glow > .01; b.hw.quaternion.copy(q); b.hw.position.copy(mid); b.hw.scale.set(.3 * (.4 + .6 * glow) * ring * TH, len * .92, .3 * (.4 + .6 * glow) * ring * TH);
      b.hw.material.opacity = .9 * glow;
      b.glow = glow;
    }
    // electrons wandering along the current highways
    for (const d of this.dots) {
      d.t += dt * d.speed / d.len;
      if (d.t >= 1) {
        d.t = 0; const at = d.to, opts = (this.adj[at] || []).filter(n => n.k !== d.k);
        const pool = opts.length ? opts : this.adj[at];
        let total = pool.reduce((s, n) => s + n.w, 0), r = Math.random() * total, pick = pool[0];
        for (const n of pool) { r -= n.w; if (r <= 0) { pick = n; break; } }
        d.from = at; d.to = pick.to; d.k = pick.k;
      }
      const A = this.atomObj[d.from].pos, B = this.atomObj[d.to].pos; d.len = Math.max(.5, A.distanceTo(B));
      d.mesh.position.lerpVectors(A, B, d.t); d.mesh.position.z += d.side * .34;
      d.mesh.visible = this.highwayShown > .5 && this.t === 1 && !REDUCE && !this.sloshOn;
    }
    if (this.sloshDots.length) {
      const path = this.def.sloshPath.map(id => this.atomObj[id].pos);
      const seg = [0]; for (let i = 1; i < path.length; i++) seg.push(seg[i - 1] + path[i].distanceTo(path[i - 1]));
      const L = seg[seg.length - 1], ext = lerp(F.slosh, T.slosh, t) * L;
      const at = s => { s = clamp(s, 0, L); let i = 1; while (i < seg.length - 1 && seg[i] < s) i++; const u = (s - seg[i - 1]) / (seg[i] - seg[i - 1] || 1); return path[i - 1].clone().lerp(path[i], u); };
      const centre = ext * (.5 - .5 * Math.cos(this.time * 1.7));
      this.sloshDots.forEach((m, i) => {
        m.visible = this.sloshOn && this.highwayShown > .5;
        if (m.visible) { const q = at(clamp(centre + (i - 3) * .42, 0, ext)); m.position.copy(q).addScaledVector(camLocal.clone().sub(q).normalize(), .3); }
      });
    }
    for (const h of this.halos) { h.sprite.position.copy(this.atomObj[h.id].pos).addScaledVector(camLocal.clone().sub(this.atomObj[h.id].pos).normalize(), .5); const s = h.base * TH * (1 + .12 * Math.sin(performance.now() / 260)); h.sprite.scale.setScalar(s); }
  }
  rebuildDots() {
    for (const d of this.dots) this.group.remove(d.mesh);
    this.dots = []; this.adj = {};
    const F = this.formData[this.from];
    for (const [k, w] of Object.entries(F.glow)) {
      const [a, b] = k.split('|');
      (this.adj[a] ||= []).push({ to: b, k, w }); (this.adj[b] ||= []).push({ to: a, k, w });
    }
    const nodes = Object.keys(this.adj);
    const n = Math.round(nodes.length * .55);
    for (let i = 0; i < n; i++) {
      const at = nodes[(i * 7) % nodes.length], nb = this.adj[at][0];
      const m = outline(new THREE.Mesh(sphGeo, DOT_MAT), 1.35); m.scale.setScalar(.13); m.renderOrder = 6; this.group.add(m);
      this.dots.push({ mesh: m, from: at, to: nb.to, k: nb.k, t: Math.random(), speed: 2.2 + Math.random() * 1.4, len: 1.4, side: i % 2 ? 1 : -1 });
    }
  }
  setHalos(ids, color = '#ffd84a') {
    for (const h of this.halos) this.group.remove(h.sprite);
    this.halos = ids.map(id => {
      const sp = new THREE.Sprite(new THREE.SpriteMaterial({ map: ringTex, color, depthTest: false, transparent: true }));
      sp.renderOrder = 9; this.group.add(sp);
      return { id, sprite: sp, base: (this.atomObj[id].r + .48) / .44 };
    });
  }
}

// name chips under molecules; text can change with the molecule's form
function chipTexture(text) {
  return labelTexture((g, w, h) => {
    g.font = '500 44px "Baloo 2", sans-serif'; const tw = g.measureText(text).width, bw = Math.min(w - 8, tw + 48);
    g.fillStyle = 'rgba(14,32,56,.88)'; g.strokeStyle = '#3a5a82'; g.lineWidth = 2; g.beginPath(); g.roundRect((w - bw) / 2, 10, bw, h - 20, 30); g.fill(); g.stroke();
    g.fillStyle = '#eef3f8'; g.textAlign = 'center'; g.textBaseline = 'middle'; g.fillText(text, w / 2, h / 2 + 3);
  }, 640, 92);
}
function addLabels(v, list) {
  v.labels = list.map(l => {
    const sp = new THREE.Sprite(new THREE.SpriteMaterial({ transparent: true, depthTest: false, sizeAttenuation: false })); sp.renderOrder = 8; sp.center.set(.5, 1); sp.scale.set(.27, .039, 1); v.group.add(sp);
    return { ...l, sp, shown: null };
  });
}
function updateLabels(v) {
  const form = v.t < .5 ? v.from : v.to;
  for (const l of v.labels) {
    const text = typeof l.text === 'string' ? l.text : l.text[form] || '';
    if (text !== l.shown) { l.shown = text; if (text) { l.sp.material.map = chipTexture(text); l.sp.material.needsUpdate = true; } }
    const ids = (l.atoms || Object.keys(v.atomObj)).filter(id => v.atomObj[id].vis > .5);
    l.sp.visible = !!text && ids.length > 0 && v.labelsOn !== false;
    if (!l.sp.visible) continue;
    let x = 0, minY = Infinity; for (const id of ids) { const p = v.atomObj[id].pos; x += p.x; minY = Math.min(minY, p.y - v.atomObj[id].r); }
    // the chip's top edge sits just under the lowest atom; it keeps the same small size at any zoom
    l.sp.position.set(x / ids.length, minY - .25, 1.2);
    const f = clamp(innerWidth / innerHeight * .9, .62, 1) * .8 / (v === activeMol ? zoomer.z : 1); l.sp.scale.set(.27 * f, .039 * f, 1);
  }
}

// ───────────────────────── tokens (H⁺, OH⁻, water) ─────────────────────────
function makeToken(kind) {
  const g = new THREE.Group();
  if (kind === 'H') {
    g.add(outline(new THREE.Mesh(sphGeo, toon(EL.H.c)), 1.2)); g.children[0].scale.setScalar(.26);
  } else {
    const o = outline(new THREE.Mesh(sphGeo, toon(EL.O.c)), 1.14); o.scale.setScalar(.36); g.add(o);
    const h = outline(new THREE.Mesh(sphGeo, toon(EL.H.c)), 1.2); h.scale.setScalar(.22); h.position.set(.42, .3, 0); g.add(h);
  }
  const sp = new THREE.Sprite(new THREE.SpriteMaterial({ map: ionTexture(kind === 'H' ? 'H' : 'OH', kind === 'H' ? '+' : '−'), depthTest: false }));
  sp.scale.set(1.3, .65, 1); sp.position.set(0, .75, 0); sp.renderOrder = 10; g.add(sp);
  g.userData.label = sp;
  return g;
}

// ───────────────────────── tweening + render loop ─────────────────────────
const tweens = [];
function tween(dur, fn) {
  return new Promise(res => {
    if (REDUCE) dur = Math.min(dur, .05);
    tweens.push({ t: 0, dur, fn, res });
  });
}
const sleep = s => tween(s, () => {});
const views = {}; let activeMol = null;
let camFrom = null, camTo = null, camT = 1, camId = 0, refitPending = false;
const camState = { pos: new THREE.Vector3(0, 3.2, 12), look: new THREE.Vector3(0, 1.2, 0), offX: 0, offY: 0 };
let shelfFor = '', shelfCheck = 0;
const shelfCam = new THREE.PerspectiveCamera(), shelfRay = new THREE.Raycaster(), shelfPlane = new THREE.Plane(new THREE.Vector3(0, 0, 1), 3.3);
// Keep the back shelf whole on every screen: its props sit just under the top bar, starting a little
// in from the left edge of the scene. Worked out for where the camera is going, so it doesn't slide
// while the camera glides. Short screens get smaller props rather than a shelf on top of the glass.
function placeShelf(pos, look) {
  shelfCam.copy(camera); shelfCam.position.set(...pos); shelfCam.lookAt(new THREE.Vector3(...look)); shelfCam.updateMatrixWorld(true);
  const vr = visRect(), hit = new THREE.Vector3(); shelfFor = [vr.x, vr.y, innerWidth, innerHeight].join();
  shelfRay.setFromCamera(new THREE.Vector2((vr.x + 18) / innerWidth * 2 - 1, -((vr.y + 14) / innerHeight) * 2 + 1), shelfCam);
  if (!shelfRay.ray.intersectPlane(shelfPlane, hit)) return;
  bench.worldToLocal(hit);
  const k = clamp((hit.y - SHELF_MIN_Y) / SHELF_H, .55, 1);
  shelfGroup.scale.setScalar(k); shelfGroup.position.set(hit.x, Math.min(hit.y - SHELF_H * k, 5.4), -3.3);
}
function setCamera(pos, look, dur = 1.4) {
  if (!activeMol) placeShelf(pos, look);
  camFrom = { pos: camState.pos.clone(), look: camState.look.clone() };
  camTo = { pos: new THREE.Vector3(...pos), look: new THREE.Vector3(...look) };
  const id = ++camId; camT = 0; return tween(dur, t => { if (id === camId) camT = ease(t); });
}
let lastT = performance.now();
const DEV_SPEED = location.hash === '#dev' ? 8 : 1; // validation only: the browser pane may throttle frames
function frame(now) { step(now); requestAnimationFrame(frame); }
// validation only: keep animating when the browser pane reports the page as hidden
if (DEV_SPEED > 1) setInterval(() => { if (document.hidden) step(performance.now()); }, 40);
function step(now) {
  const dt = Math.min(.1, (now - lastT) / 1000) * DEV_SPEED; lastT = now;
  for (let i = tweens.length - 1; i >= 0; i--) {
    const tw = tweens[i]; tw.t += dt / tw.dur; const k = Math.min(1, tw.t); tw.fn(k);
    if (k >= 1) { tweens.splice(i, 1); tw.res(); }
  }
  if (camTo) { camState.pos.lerpVectors(camFrom.pos, camTo.pos, camT); camState.look.lerpVectors(camFrom.look, camTo.look, camT); if (camT >= 1) { camTo = null; if (refitPending) { refitPending = false; refit(.35); } } }
  camera.position.copy(camState.pos); camera.lookAt(camState.look);
  for (const w of molStage.children) if (w.userData.sp) {
    w.userData.a += w.userData.sp * dt * .4;
    w.position.x = Math.cos(w.userData.a) * w.userData.r; w.position.y = Math.sin(w.userData.a) * w.userData.r * .62;
    w.rotation.z += dt * .3;
  }
  for (const v of Object.values(views)) if (v.group.visible) {
    if (!REDUCE && !dragging && v === activeMol && v.idle) v.tRotY = Math.sin(now / 2600) * .35;
    v.update(dt); if (v.labels) updateLabels(v);
  }
  // cover molecule bob
  if (coverMol && coverMol.group.visible && !REDUCE) { coverMol.tRotY = Math.sin(now / 2000) * .45 + .25; coverMol.tRotX = .15; }
  renderer.render(scene, camera);
  if (!$('#inset').hidden) insetRenderer.render(scene, insetCam);
  if (packets.on) drawPackets(dt);
  if (crowd.on) drawCrowd(dt);
  if (stringViz) stringViz.update(dt);
  updateKbdTarget(); updateStageActs();
  // the visible area can change after a camera move starts (the cover closing, a resize): fit the shelf again once settled
  if (!activeMol && !camTo && (shelfCheck += dt) > .4) { shelfCheck = 0; const vr = visRect(); if ([vr.x, vr.y, innerWidth, innerHeight].join() !== shelfFor) placeShelf(camState.pos.toArray(), camState.look.toArray()); }
  placeMeter();
}
// The part of the screen the 3D scene can use: below the top bar, left of the panel
// (or above the bottom sheet on phones). The camera is offset so the scene is centred in it.
const NARROW = () => innerWidth <= 820;
let bottlesShown = false;
const meterUnderGlass = () => !NARROW() && !activeMol && $('#packets').hidden && !$('#meter').hidden;
// keep the spectrum card centred just below the glass while the camera moves
function placeMeter() {
  const target = mainGlass.g.visible ? mainGlass.g : solid.visible ? solid : null, m = $('#meter'), on = meterUnderGlass() && !!target;
  m.classList.toggle('under-glass', on);
  if (!on) { m.style.top = m.style.left = ''; return; }
  const [x, y] = project(target.localToWorld(new THREE.Vector3(0, 0, 1.1)));
  const vr = visRect(), w = m.offsetWidth, h = m.offsetHeight;
  m.style.left = clamp(x - w / 2, vr.x + 12, vr.x + vr.w - w - 12) + 'px';
  m.style.top = Math.min(y + 18, innerHeight - h - 16) + 'px';
}
function visRect(noStrip = false) {
  const w = innerWidth, h = innerHeight, css = getComputedStyle(document.documentElement);
  if (document.body.classList.contains('question-cover-open')) return { x: 0, y: 0, w, h, cover: true };
  const th = $('#top').offsetHeight + ($('#questbar').hidden ? 0 : $('#questbar').offsetHeight + 6);
  // the light meter (bottom) and the chart (right) keep their own space, so the scene is framed beside them
  const on = sel => { const el = $(sel); return !el.hidden && el.offsetHeight > 0 ? el : null; };
  const m = on('#meter') || on('#phbar'), c = on('#chart');
  if (NARROW()) {
    const sh = $('#explain').offsetHeight, mh = m ? m.offsetHeight + 16 : 0, strip = !noStrip && activeMol && bottlesShown && !m ? 86 : 0;
    return { x: 0, y: th, w, h: Math.max(120, h - th - sh - mh - strip) };
  }
  const pw = $('#explain').offsetWidth + parseFloat(css.getPropertyValue('--gap')) * 2;
  // on the bench the meter sits just under the glass, over the bench front, so it needs no space of its own
  const mh = m && !meterUnderGlass() ? m.offsetHeight + 34 : 0, cw = c ? c.offsetWidth + 30 : 0;
  return { x: 0, y: th, w: Math.max(200, w - pw - cw), h: h - th - mh };
}
// camera distance so a box of half-size (hw, hh) around the look point fits the visible rect
function fitDist(hw, hh) {
  const r = visRect(), t = Math.tan(17 * D2R), aspect = innerWidth / innerHeight;
  return Math.max(hw / (t * aspect * r.w / innerWidth), hh / (t * r.h / innerHeight));
}
function resize() {
  const w = innerWidth, h = innerHeight;
  renderer.setSize(w, h, false); camera.aspect = w / h;
  const vr = visRect();
  applyView();
  const r = $('#inset').getBoundingClientRect();
  if (r.width) { insetRenderer.setSize(r.width, r.height); insetCam.aspect = 1; insetCam.updateProjectionMatrix(); }
  document.documentElement.style.setProperty('--controls-h', $('#controls').offsetHeight + 'px');
  drawMeter();
}
camState.offX = .12;
addEventListener('resize', () => { sizeSheet(); resize(); });
// Zoom and pan for molecules: pinch, scroll wheel, the +/− buttons or the + and − keys.
// The look point is drawn at the visible area's centre plus a pan offset (in pixels);
// zooming keeps the point under the fingers (or cursor) still.
const zoomer = { z: 1, panX: 0, panY: 0, bottles: false };
const ZMIN = .6, ZMAX = 3.2;
function applyView() {
  const w = innerWidth, h = innerHeight, vr = visRect();
  const cx = vr.x + vr.w / 2 + zoomer.panX, cy = vr.y + vr.h / 2 + zoomer.panY;
  camera.zoom = zoomer.z;
  camera.setViewOffset(w, h, vr.cover ? -w * camState.offX : w / 2 - cx, vr.cover ? 0 : h / 2 - cy, w, h);
  camera.updateProjectionMatrix();
  if (zoomer.bottles) placeCamBottles();
}
function clampPan() {
  // never let the molecule's centre leave the visible area
  const vr = visRect(), mx = vr.w * .45, my = vr.h * .45;
  zoomer.panX = clamp(zoomer.panX, -mx, mx); zoomer.panY = clamp(zoomer.panY, -my, my);
  if (zoomer.z < .999) zoomer.panX = zoomer.panY = 0;
}
function zoomAt(k, x, y) {
  if (!activeMol || activeMol === coverMol) return;
  const vr = visRect();
  if (x === undefined) { x = vr.x + vr.w / 2 + zoomer.panX; y = vr.y + vr.h / 2 + zoomer.panY; }
  const z1 = clamp(zoomer.z * k, ZMIN, ZMAX); k = z1 / zoomer.z; if (k === 1) return;
  const cx = vr.x + vr.w / 2 + zoomer.panX, cy = vr.y + vr.h / 2 + zoomer.panY;
  zoomer.panX = x - (x - cx) * k - (vr.x + vr.w / 2); zoomer.panY = y - (y - cy) * k - (vr.y + vr.h / 2);
  zoomer.z = z1; clampPan(); applyView(); zoomUI();
}
const molThin = () => zoomer.z > 1 ? Math.pow(zoomer.z, -.55) : 1;
function panBy(dx, dy) { zoomer.panX += dx; zoomer.panY += dy; clampPan(); applyView(); zoomUI(); }
function resetZoom() { zoomer.z = 1; zoomer.panX = zoomer.panY = 0; applyView(); zoomUI(); }
function zoomUI() {
  const on = !!activeMol && activeMol !== coverMol;
  $('#zoom').hidden = !on; if (!on) return;
  $('#zoom-in').disabled = zoomer.z >= ZMAX - .001; $('#zoom-out').disabled = zoomer.z <= ZMIN + .001;
  $('#zoom-reset').hidden = Math.abs(zoomer.z - 1) < .01 && !zoomer.panX && !zoomer.panY;
}
$('#zoom-in').addEventListener('click', () => zoomAt(1.35));
$('#zoom-out').addEventListener('click', () => zoomAt(1 / 1.35));
$('#zoom-reset').addEventListener('click', resetZoom);

// ───────────────────────── meter: spectrum + wheel ─────────────────────────
const meter = { absorb: null, wheel: true, spectrum: true, tappable: false, marker: null };
const NM0 = 330, NM1 = 700;
function drawMeter() {
  const c = $('#spectrum'), g = c.getContext('2d'), W = c.width, H = c.height;
  g.clearRect(0, 0, W, H);
  const x0 = 10, x1 = W - 10, y0 = 18, y1 = 80, X = nm => x0 + (nm - NM0) / (NM1 - NM0) * (x1 - x0);
  // UV zone
  g.fillStyle = '#2b2440'; g.fillRect(X(NM0), y0, X(380) - X(NM0), y1 - y0);
  g.save(); g.beginPath(); g.rect(X(NM0), y0, X(380) - X(NM0), y1 - y0); g.clip();
  g.strokeStyle = '#4a3f6b'; g.lineWidth = 3; for (let i = -80; i < 120; i += 12) { g.beginPath(); g.moveTo(X(NM0) + i, y1); g.lineTo(X(NM0) + i + 60, y0); g.stroke(); }
  g.restore();
  for (let x = Math.floor(X(380)); x <= x1; x++) {
    const nm = NM0 + (x - x0) / (x1 - x0) * (NM1 - NM0); const [r, gg, b] = nmToRGB(nm);
    g.fillStyle = `rgb(${r},${gg},${b})`; g.fillRect(x, y0, 1.5, y1 - y0);
  }
  const extra = Array.isArray(meter.absorb) ? meter.absorb.slice(1) : [], main = Array.isArray(meter.absorb) ? meter.absorb[0] : meter.absorb;
  const all = main === 'all', a = main === 'uv' ? 350 : all ? null : main && Math.max(main, 336), inUV = a && a < 380;
  // the absorbed colours are lifted out of the strip, leaving a gap
  const gap = (lo, hi) => {
    g.fillStyle = '#fdfcfa'; g.fillRect(X(lo), y0, X(hi) - X(lo), y1 - y0);
    g.save(); g.beginPath(); g.rect(X(lo), y0, X(hi) - X(lo), y1 - y0); g.clip();
    g.strokeStyle = '#d9d2c3'; g.lineWidth = 3; for (let i = -80; i < 700; i += 12) { g.beginPath(); g.moveTo(X(lo) + i, y1); g.lineTo(X(lo) + i + 60, y0); g.stroke(); }
    g.restore(); g.setLineDash([7, 6]); g.strokeStyle = '#242722'; g.lineWidth = 3; g.strokeRect(X(lo), y0 + 2, X(hi) - X(lo), y1 - y0 - 4); g.setLineDash([]);
  };
  if (all) gap(380, 700);
  for (const e of extra) { gap(clamp(e - 28, NM0, NM1), clamp(e + 28, NM0, NM1)); const [r2, g2, b2] = nmToRGB(e); g.fillStyle = `rgb(${r2},${g2},${b2})`; g.strokeStyle = '#141414'; g.lineWidth = 3; g.beginPath(); g.roundRect(X(e) - 22, -1, 44, 15, 6); g.fill(); g.stroke(); }
  if (a) {
    const lo = clamp(a - 28, NM0, NM1), hi = clamp(a + 28, NM0, NM1); gap(lo, hi);
    const [r, gg, b] = inUV ? [120, 100, 170] : nmToRGB(a);
    g.fillStyle = `rgb(${r},${gg},${b})`; g.strokeStyle = '#141414'; g.lineWidth = 3;
    g.beginPath(); g.roundRect(X(a) - 22, -1, 44, 15, 6); g.fill(); g.stroke();
  }
  g.lineWidth = 2; g.strokeStyle = '#242722'; g.strokeRect(x0, y0, x1 - x0, y1 - y0);
  g.fillStyle = '#141414'; g.font = '500 24px "Baloo 2", sans-serif'; g.textAlign = 'center'; g.textBaseline = 'top';
  g.fillStyle = '#fdfcfa'; g.fillText('UV', (X(NM0) + X(380)) / 2, y0 + 18);
  g.fillStyle = '#141414';
  for (const nm of [400, 500, 600]) { g.fillRect(X(nm) - 1, y1, 3, 9); g.fillText(nm, X(nm), y1 + 12); }
  g.textAlign = 'right'; g.fillText('700 nm', x1, y1 + 12);
  // wheel
  const wc = $('#wheel'), wg = wc.getContext('2d'), S = wc.width, cx = S / 2, cy = S / 2;
  wg.clearRect(0, 0, S, S);
  const absIdx = a && !inUV ? sectorIndex(a) : -1, extraIdx = extra.map(sectorIndex), seenIdx = meter.seen ?? (absIdx >= 0 ? complementIndex(absIdx) : -1);
  WHEEL.forEach((s, i) => {
    const a0 = -Math.PI / 2 + i * TAU / 6 - TAU / 12, a1 = a0 + TAU / 6;
    const ro = i === seenIdx ? 80 : i === absIdx ? 62 : 72, ri = 24;
    wg.beginPath(); wg.arc(cx, cy, ro, a0, a1); wg.arc(cx, cy, ri, a1, a0, true); wg.closePath();
    wg.fillStyle = s.hex; wg.fill();
    if (i === absIdx || extraIdx.includes(i) || main === 'all') { wg.fillStyle = 'rgba(14,14,20,.62)'; wg.fill(); }
    wg.lineWidth = i === seenIdx ? 4 : 1.5; wg.strokeStyle = '#242722'; wg.stroke();
  });
  if (absIdx >= 0 && !extra.length) {
    const ang = i => -Math.PI / 2 + i * TAU / 6;
    const p = (i, r) => [cx + Math.cos(ang(i)) * r, cy + Math.sin(ang(i)) * r];
    const [ax, ay] = p(absIdx, 44), [bx, by] = p(seenIdx, 52);
    wg.strokeStyle = '#141414'; wg.fillStyle = '#141414'; wg.lineWidth = 6; wg.lineCap = 'round';
    wg.beginPath(); wg.moveTo(ax, ay); wg.lineTo(bx, by); wg.stroke();
    const th = Math.atan2(by - ay, bx - ax);
    wg.beginPath(); wg.moveTo(bx + Math.cos(th) * 6, by + Math.sin(th) * 6); wg.lineTo(bx - Math.cos(th - .5) * 18, by - Math.sin(th - .5) * 18); wg.lineTo(bx - Math.cos(th + .5) * 18, by - Math.sin(th + .5) * 18); wg.closePath(); wg.fill();
  }
  $('#wheel').hidden = !meter.wheel; $('#spectrum').hidden = !meter.spectrum;
  $('#meter').hidden = !meter.wheel && !meter.spectrum;
  $('#spectrum').classList.toggle('tappable', meter.tappable);
  $('#spectrum').tabIndex = meter.tappable ? 0 : -1;
  $('#spectrum').setAttribute('aria-label', meter.tappable ? 'Spectrum: use left and right arrows to choose a colour to absorb'
    : a ? `Spectrum: light around ${inUV ? 'ultraviolet' : Math.round(a) + ' nanometres'} is absorbed` : 'Spectrum: nothing absorbed');
  $('#wheel').setAttribute('aria-label', seenIdx >= 0 ? `Colour wheel: ${WHEEL[absIdx].key} absorbed, ${WHEEL[seenIdx].key} seen` : 'Colour wheel');
}
function slideAbsorb(to, dur = 1.6) {
  const nf = meter.absorb === 'uv' ? 350 : meter.absorb ?? (to === 'uv' ? 350 : to), nt = to === 'uv' ? 350 : to;
  return tween(dur, t => { meter.absorb = t >= 1 ? to : lerp(nf, nt, ease(t)); drawMeter(); });
}

// ───────────────────────── UI helpers ─────────────────────────
const ICON = {
  plus: 'M12 5v14M5 12h14', minus: 'M5 12h14', arrow: 'M4 12h15m-6-6 6 6-6 6', up: 'M12 20V5m-6 6 6-6 6 6', down: 'M12 4v15m-6-6 6 6 6-6', zoom: 'M10.5 17a6.5 6.5 0 1 0 0-13 6.5 6.5 0 0 0 0 13ZM15.5 15.5 20 20M10.5 7.5v6M7.5 10.5h6',
  back: 'M20 12H5m6-6-6 6 6 6', check: 'm5 12.5 4.5 4.5L19 7', hint: 'M9 18h6M10 21h4M12 3a6 6 0 0 0-3.5 10.9c.6.4 1 1.1 1 1.8V16h5v-.3c0-.7.4-1.4 1-1.8A6 6 0 0 0 12 3Z',
  acid: 'M12 3s-5 6.2-5 10a5 5 0 0 0 10 0c0-3.8-5-10-5-10Z', base: 'M8 3h8M9 3v6.5L4.5 18A2 2 0 0 0 6.3 21h11.4a2 2 0 0 0 1.8-3L15 9.5V3',
  replay: 'M3 12a9 9 0 1 0 3-6.7L3 8M3 3v5h5', star: 'm12 3 2.7 5.6 6.1.9-4.4 4.3 1 6.1L12 17l-5.4 2.9 1-6.1-4.4-4.3 6.1-.9Z',
  flask: 'M9 3h6M10 3v6L5 19a1.5 1.5 0 0 0 1.3 2h11.4a1.5 1.5 0 0 0 1.3-2L14 9V3M7.5 15h9', mol: 'M7 7a2.5 2.5 0 1 0 0 .01M17 7a2.5 2.5 0 1 0 0 .01M12 17a2.5 2.5 0 1 0 0 .01M9 8.5l2 6.2M15 8.5l-2 6.2M9.5 7h5',
  question: 'M9 9a3 3 0 1 1 4.5 2.6c-.9.5-1.5 1.2-1.5 2.2V15M12 19h.01', leaf: 'M5 19c0-8 6-14 15-14 0 9-6 15-14 15M5 19l7-7'
};
function svg(path) { return `<svg viewBox="0 0 24 24" aria-hidden="true"><path d="${path}"/></svg>`; }
const textPages = { pages: [], i: 0, held: null };
function showText(html) { const el = $('#instruction'); el.innerHTML = html; el.classList.remove('fresh'); void el.offsetWidth; if (html) el.classList.add('fresh'); }
function splitPages(html) {
  const limit = NARROW() ? 190 : 330, plain = s => s.replace(/<[^>]+>/g, '');
  if (plain(html).length <= limit) return [html];
  const sentences = html.match(/[^.!?…]+(?:[.!?…]+|$)\s*/g) || [html], pages = [];
  let cur = '';
  for (const sn of sentences) { if (cur && plain(cur + sn).length > limit) { pages.push(cur.trim()); cur = ''; } cur += sn; }
  if (cur.trim()) pages.push(cur.trim());
  return pages;
}
function say(html) {
  textPages.pages = splitPages(html); textPages.i = 0; textPages.held = null;
  showText(textPages.pages[0]);
  if (textPages.pages.length > 1) renderControls([{ label: 'More', icon: 'arrow', primary: true, always: true, onClick: morePage }]);
}
function morePage() {
  textPages.i++; showText(textPages.pages[textPages.i]);
  if (textPages.i < textPages.pages.length - 1) return;
  const held = textPages.held; textPages.held = null; renderControls(held || []);
}
// old screens name their layer; the panel shows the story's own step names instead
function setTitle(t) { story.oldTitle = t; if (!story.step && !story.quest) $('#title').textContent = t; }
function sub(html) { const el = $('#sub'); el.innerHTML = html || ''; el.hidden = !html; }
function predictTag(text) { const el = $('#predict'); el.textContent = text || ''; el.hidden = !text; }
function clearPanel() { sub(''); predictTag(''); $('#predict').classList.remove('done'); $('#choices').innerHTML = ''; delete $('#choices').dataset.locked; $('#extra').innerHTML = ''; }
function controls(specs) {
  // while a long explanation still has pages left, keep its buttons until the last page
  if (textPages.pages.length > 1 && textPages.i < textPages.pages.length - 1) { textPages.held = specs; return $('#controls'); }
  // clearing the buttons while something plays: keep them in place, greyed out, until the next ones arrive
  // (Back and Key stay usable). A new screen still starts empty: go() and back() call renderControls directly.
  if (!specs.length) {
    const box = $('#controls'), btns = [...box.querySelectorAll('button')].filter(b => !b.dataset.always);
    if (btns.length) { btns.forEach(b => { b.disabled = true; }); return box; }
  }
  return renderControls(specs);
}
function renderControls(specs) {
  const box = $('#controls'), opts = $('#choices'); box.innerHTML = '';
  if (specs.some(s => s.opt)) opts.innerHTML = '';
  const ex = typeof extraControls === 'function' ? extraControls(specs) : [];
  specs = [...ex.filter(e => e.label === 'Back'), ...specs, ...ex.filter(e => e.label !== 'Back')];
  for (const s of specs) {
    const b = document.createElement('button'); b.type = 'button';
    if (s.opt) {
      b.className = 'opt'; b.innerHTML = (s.swatch ? `<span class="sw" style="background:${s.swatch}" aria-hidden="true"></span>` : '') + '<span class="ml-button-label"></span>';
      b.querySelector('.ml-button-label').textContent = s.label;
      if (s.pressed !== undefined) b.setAttribute('aria-pressed', String(!!s.pressed));
      b.addEventListener('click', () => { if (!busy) s.onClick(b); });
      opts.append(b); continue;
    }
    b.className = 'ml-control' + (s.primary ? ' ml-control--primary' : '') + (s.quest ? ' ml-control--quest' : '');
    b.innerHTML = (s.swatch ? `<span class="swatch" style="background:${s.swatch}" aria-hidden="true"></span>` : s.icon ? svg(ICON[s.icon]) : '') + `<span class="ml-button-label"></span>`;
    b.querySelector('.ml-button-label').textContent = s.label;
    if (s.pressed !== undefined) b.setAttribute('aria-pressed', String(!!s.pressed));
    if (s.disabled) b.disabled = true;
    if (s.id) b.id = s.id;
    if (s.always) b.dataset.always = '1';
    if (s.small) b.classList.add('ml-control--small');
    b.addEventListener('click', () => { if (!busy || s.always) s.onClick(b); });
    box.append(b);
  }
  requestAnimationFrame(() => document.documentElement.style.setProperty('--controls-h', box.offsetHeight + 'px'));
  return box;
}
function choiceGroup(options, onCommit, checkLabel = 'Check') {
  let chosen = null;
  const specs = options.map(o => ({ ...o, opt: true, pressed: false, onClick: b => { chosen = o.value; $('#choices').querySelectorAll('[aria-pressed]').forEach(x => x.setAttribute('aria-pressed', String(x === b))); $('#commit').disabled = false; } }));
  specs.push({ label: checkLabel, icon: 'check', primary: true, disabled: true, id: 'commit', onClick: () => { if (chosen !== null) onCommit(chosen); } });
  const box = controls(specs);
  return box;
}
// Predict first: one tap commits a prediction, then the step shows what really happens.
// lead (optional) is feedback on the last screen, so the new question goes under it.
function predict({ tag = 'Predict first', lead, q, options, onPick }) {
  if (lead) { say(lead); sub(`<span class="predict">${tag}</span><span class="q">${q}</span>`); predictTag(''); }
  else { predictTag(tag); say(q); }
  const box = $('#choices'); box.innerHTML = ''; delete box.dataset.locked;
  for (const o of options) {
    const b = document.createElement('button'); b.type = 'button'; b.className = 'opt'; b.dataset.value = o.value;
    b.innerHTML = (o.swatch ? `<span class="sw" style="background:${o.swatch}" aria-hidden="true"></span>` : '') + '<span class="ml-button-label"></span><span class="mark"></span>';
    b.querySelector('.ml-button-label').textContent = o.label;
    b.addEventListener('click', () => {
      if (busy || box.dataset.locked) return; box.dataset.locked = '1';
      box.querySelectorAll('.opt').forEach(x => { x.disabled = true; x.setAttribute('aria-pressed', String(x === b)); });
      b.querySelector('.mark').textContent = 'your guess';
      onPick(o.value);
    });
    box.append(b);
  }
  return box;
}
// after the reveal: show the prediction again, marked against what happened (text marks, not just colour)
function showPrediction(options, guess, actual, rightMark = 'what happened') {
  const box = $('#choices'); box.innerHTML = ''; box.dataset.locked = '1';
  for (const o of options) {
    const b = document.createElement('button'); b.type = 'button'; b.className = 'opt'; b.disabled = true;
    const ok = o.value === actual, mine = o.value === guess;
    b.classList.add(ok ? 'right' : mine ? 'wrong' : 'faded');
    b.innerHTML = '<span class="ml-button-label"></span><span class="mark"></span>';
    b.querySelector('.ml-button-label').textContent = o.label;
    b.querySelector('.mark').textContent = ok ? (mine ? '✓ your guess' : '✓ ' + rightMark) : mine ? 'your guess' : '';
    box.append(b);
  }
}
function setDots(n, filled = [], miss = []) {
  const d = $('#dots'); d.innerHTML = '';
  for (let i = 0; i < n; i++) { const e = document.createElement('i'); if (filled.includes(i)) e.className = 'on'; if (miss.includes(i)) e.className = 'miss'; d.append(e); }
}
function showMeter(opts) { Object.assign(meter, { wheel: true, spectrum: true, tappable: false, seen: undefined }, opts); drawMeter(); $('#app').classList.toggle('has-meter', !$('#meter').hidden); }
function setInset(on) { $('#inset').hidden = !on; if (on) resize(); if (typeof afterInset === 'function') afterInset(on); }
let busy = false;
const shuffle = a => { const r = a.slice(); for (let i = r.length - 1; i > 0; i--) { const j = Math.floor(Math.random() * (i + 1)); [r[i], r[j]] = [r[j], r[i]]; } return r; };

// ───────────────────────── views: bench / molecule ─────────────────────────
const BENCH_CAM = [[0, 3.9, 16], [0, 1.35, 0]];
// Pull the camera back on portrait screens so the bench keeps its width.
function portraitFit(pos, look) {
  const k = clamp(.95 / (innerWidth / innerHeight), 1, 2.4);
  return pos.map((v, i) => look[i] + (v - look[i]) * k);
}
function benchCam(wide) {
  // wide: lamp and screen in view; otherwise just the glass and the two bottles
  const look = [0, wide ? 1.5 : 1.4, 0], d = fitDist(wide === 'beam' ? 6.4 : wide === 'ladder' ? 6.5 : wide ? (NARROW() ? 4.6 : 5.0) : NARROW() ? 3.5 : 4.3, wide ? 2.5 : 2.3) * 1.04;
  const dir = new THREE.Vector3(0, 2.55, 16).normalize();
  return [[look[0], look[1] + dir.y * d, dir.z * d], look];
}
function benchView({ beam = true, lineup = false } = {}) {
  hideExtras(); activeMol = null; pick = null; lastFit = null; document.body.classList.remove('mol-bottles'); zoomer.z = 1; zoomer.panX = zoomer.panY = 0; zoomUI();
  for (const v of Object.values(views)) v.group.visible = false;
  if (coverMol) coverMol.group.visible = false;
  lamp.visible = beam; setBeam(beam, mainGlass.current);
  screen.visible = beam;
  // the two spare glasses are only for the opening picture; steps place their own glasses
  glasses[1].g.visible = glasses[2].g.visible = false;
  setInset(false); resize();
  const mode = beam ? 'beam' : lineup; lastFit = () => benchCam(mode);
  const [pos, look] = benchCam(mode);
  if (camState.pos.y > 30) { camTo = null; camState.pos.set(pos[0], pos[1] + 2, pos[2] * 1.2); camState.look.set(...look); }
  return setCamera(pos, look, 1.2);
}
// room for the name chip under the molecule
function molFit(mol) { const [hw, hh] = mol.ext, lab = mol.labels ? 1.1 : 0; return Math.max(fitDist(hw, hh + lab / 2) * 1.02, 9.5) * (mol.zoom || 1); }
let lastFit = null;
// re-frame the current view after the visible area changes (window size, chart or meter shown)
function refit(dur = .45) { if (!lastFit) return; if (camTo) { refitPending = true; return; } resize(); const [p, l] = lastFit(); return setCamera(p, l, dur); }
let refitTimer = 0;
addEventListener('resize', () => { clearTimeout(refitTimer); refitTimer = setTimeout(() => refit(.3), 120); });
function molView(mol, { highways = true, cut = true, pairs = false, notes = false, slosh = false } = {}) {
  hideExtras();
  for (const v of Object.values(views)) v.group.visible = v === mol;
  activeMol = mol; mol.group.visible = true; mol.highwayShown = highways ? 1 : 0; zoomer.z = 1; zoomer.panX = zoomer.panY = 0; zoomUI();
  mol.pairsShown = pairs ? 1 : 0; mol.notes = notes; mol.sloshOn = slosh;
  mol.tRotX = mol.tRotY = mol.rotX = mol.rotY = 0; mol.idle = true;
  resize();
  // room for the name chip under the molecule
  const fitMin = molFit(mol); lastFit = () => [[0, 59.3, molFit(mol) * 1.16], [0, 59.3, 0]];
  if (cut) { camTo = null; camState.pos.set(0, 59.3, fitMin * 1.9); camState.look.set(0, 59.3, 0); }
  return setCamera([0, 59.3, fitMin * 1.16], [0, 59.3, 0], 1.1);
}
function zoomTransition(mol, opts) {
  // dive into the glass, then cut to the molecular stage
  const g = mainGlass.g.position;
  return setCamera(portraitFit([g.x, 1.2, 2.2], [g.x, 1.0, 0]), [g.x, 1.0, 0], .7).then(() => molView(mol, opts));
}

// ───────────────────────── picking (pointer + keyboard) ─────────────────────────
let pick = null; // {candidates:[ids], onPick(id)}
let dragging = false, down = null;
const world = $('#world');
const touches = new Map(); let pinch = null;
const pinchInfo = () => { const [a, b] = [...touches.values()]; return { d: Math.hypot(a.x - b.x, a.y - b.y), x: (a.x + b.x) / 2, y: (a.y + b.y) / 2 }; };
world.addEventListener('pointerdown', e => {
  touches.set(e.pointerId, { x: e.clientX, y: e.clientY }); try { world.setPointerCapture(e.pointerId); } catch { /* synthetic or stale pointer */ }
  if (touches.size === 2 && activeMol && activeMol !== coverMol) { down = null; dragging = false; pinch = pinchInfo(); return; }
  if (touches.size > 1) return;
  // space + drag, right-drag or middle-drag moves the view instead of turning the molecule
  const pan = !!activeMol && activeMol !== coverMol && (spaceHeld || e.button === 1 || e.button === 2);
  down = { x: e.clientX, y: e.clientY, lx: e.clientX, ly: e.clientY, rx: activeMol?.tRotX, ry: activeMol?.tRotY, moved: false, pan };
  if (pan) world.classList.add('panning');
});
world.addEventListener('pointermove', e => {
  if (touches.has(e.pointerId)) touches.set(e.pointerId, { x: e.clientX, y: e.clientY });
  if (pinch && touches.size >= 2) {
    const p = pinchInfo();
    panBy(p.x - pinch.x, p.y - pinch.y); if (pinch.d > 8) zoomAt(p.d / pinch.d, p.x, p.y);
    pinch = p; return;
  }
  if (!down) return;
  const dx = e.clientX - down.x, dy = e.clientY - down.y;
  if (down.pan) { down.moved = true; panBy(e.clientX - down.lx, e.clientY - down.ly); down.lx = e.clientX; down.ly = e.clientY; return; }
  if (!down.moved && Math.hypot(dx, dy) > 7) down.moved = true;
  if (down.moved && activeMol) {
    dragging = true; activeMol.idle = false;
    activeMol.tRotY = clamp(down.ry + dx * .008, -1.4, 1.4); activeMol.tRotX = clamp(down.rx + dy * .006, -.9, .9);
  }
});
const lift = e => { touches.delete(e.pointerId); if (touches.size < 2) pinch = null; };
world.addEventListener('pointerup', e => {
  const wasPinch = !!pinch || touches.size > 1; lift(e);
  world.classList.remove('panning');
  if (wasPinch) { down = null; dragging = false; return; }
  if (!down) return; const wasMoved = down.moved; down = null; dragging = false;
  if (wasMoved) return;
  if (typeof bottleTap === 'function' && bottleTap(e.clientX, e.clientY)) return;
  if (activeMol && pick) { const id = nearestAtom(e.clientX, e.clientY); if (id) pick.onPick(id); }
  else if (!activeMol && benchTap) { benchTap(e.clientX, e.clientY); }
});
world.addEventListener('pointercancel', e => { lift(e); down = null; dragging = false; world.classList.remove('panning'); });
world.addEventListener('contextmenu', e => { if (activeMol) e.preventDefault(); });
let spaceHeld = false;
const typing = t => t && (t.isContentEditable || /^(INPUT|TEXTAREA|SELECT|BUTTON)$/.test(t.tagName));
addEventListener('keydown', e => {
  if (e.code !== 'Space' || !activeMol || activeMol === coverMol || typing(e.target)) return;
  e.preventDefault(); if (!spaceHeld) { spaceHeld = true; world.classList.add('can-pan'); }
});
addEventListener('keyup', e => { if (e.code === 'Space') { spaceHeld = false; world.classList.remove('can-pan'); } });
addEventListener('blur', () => { spaceHeld = false; world.classList.remove('can-pan'); });
world.addEventListener('wheel', e => {
  if (!activeMol || activeMol === coverMol) return;
  e.preventDefault();
  // trackpad pinch arrives as a wheel event with ctrlKey and small deltas
  const dy = e.deltaMode === 1 ? e.deltaY * 16 : e.deltaY;
  zoomAt(Math.exp(-dy * (e.ctrlKey ? .01 : .0015)), e.clientX, e.clientY);
}, { passive: false });
function project(v) { const p = v.clone().project(camera); return [(p.x + 1) / 2 * innerWidth, (1 - p.y) / 2 * innerHeight, p.z]; }
function pickWorld(id) {
  if (id.startsWith('pair:')) { const dots = activeMol.pairObj[id.slice(5)].filter(m => m.visible); if (!dots.length) return null; const c = new THREE.Vector3(); dots.forEach(m => c.add(m.getWorldPosition(new THREE.Vector3()))); return c.multiplyScalar(1 / dots.length); }
  return activeMol.atomObj[id].vis < .5 ? null : activeMol.atomWorld(id);
}
function nearestAtom(x, y) {
  let best = null, bd = Infinity;
  for (const id of pick.candidates) {
    const w = pickWorld(id); if (!w) continue;
    const [sx, sy, sz] = project(w);
    const d = Math.hypot(sx - x, sy - y) + sz * 4 - (id.startsWith('pair:') ? 8 : 0);
    const tol = id.startsWith('pair:') ? 26 : Math.max(30, projRadius(id) + 10);
    if (Math.hypot(sx - x, sy - y) < tol && d < bd) { bd = d; best = id; }
  }
  return best;
}
function projRadius(id) {
  const w = activeMol.atomWorld(id), d = w.distanceTo(camera.position);
  return activeMol.atomObj[id].r * zoomer.z / (d * Math.tan(17 * D2R)) * innerHeight / 2;
}
let kbdIndex = -1;
function kbdOrder() {
  return pick.candidates.filter(id => pickWorld(id)).map(id => ({ id, p: project(pickWorld(id)) })).sort((a, b) => a.p[0] - b.p[0] || a.p[1] - b.p[1]).map(o => o.id);
}
world.addEventListener('keydown', e => {
  if (!activeMol) return;
  if (e.key === '+' || e.key === '=') { e.preventDefault(); return zoomAt(1.2); }
  if (e.key === '-' || e.key === '_') { e.preventDefault(); return zoomAt(1 / 1.2); }
  if (e.key === '0') { e.preventDefault(); return resetZoom(); }
  if (pick && ['ArrowRight', 'ArrowLeft', 'ArrowUp', 'ArrowDown'].includes(e.key)) {
    e.preventDefault(); const ord = kbdOrder(); if (!ord.length) return;
    const cur = ord.indexOf(pick.kbd); const step = e.key === 'ArrowRight' || e.key === 'ArrowDown' ? 1 : -1;
    pick.kbd = ord[(cur + step + ord.length) % ord.length];
  } else if (pick && (e.key === 'Enter' || e.key === ' ') && pick.kbd) { e.preventDefault(); pick.onPick(pick.kbd); }
  else if (!pick && ['ArrowRight', 'ArrowLeft'].includes(e.key)) { activeMol.idle = false; activeMol.tRotY = clamp(activeMol.tRotY + (e.key === 'ArrowRight' ? .2 : -.2), -1.4, 1.4); }
});
function updateKbdTarget() {
  const t = $('#kbd-target');
  if (!pick || !pick.kbd || !activeMol || document.activeElement !== world || !world.matches(':focus-visible')) { t.hidden = true; return; }
  const w = pickWorld(pick.kbd); if (!w) { t.hidden = true; return; } const [x, y] = project(w); t.hidden = false; t.style.left = x + 'px'; t.style.top = y + 'px';
}
function startPick(candidates, onPick, label) {
  pick = { candidates, onPick, kbd: null };
  world.tabIndex = 0; world.setAttribute('aria-label', label || 'Molecule model. Use arrow keys to move between atoms and Enter to choose one.');
}
function endPick() { pick = null; world.tabIndex = -1; world.setAttribute('aria-label', 'Molecule model. Drag to turn it.'); }
let benchTap = null;

// ───────────────────────── stage actions ─────────────────────────
// Everything the child does happens on the stage; the panel keeps the story, the questions and
// moving on (Next, Back, Hint). Anything tappable on the stage wears the same thin dashed yellow
// outline: a frame around a thing in the scene, or a button standing on the stage.
const _sb = new THREE.Box3(), _sv = new THREE.Vector3();
const shownIn3D = o => { for (let p = o; p; p = p.parent) if (!p.visible) return false; return true; };
function screenRect(objs) {
  let x0 = 1e9, y0 = 1e9, x1 = -1e9, y1 = -1e9;
  for (const o of [].concat(objs)) {
    if (!o || !shownIn3D(o)) continue;
    _sb.makeEmpty(); o.updateWorldMatrix(true, true);
    o.traverseVisible(c => { if (c.isMesh && c.geometry && c.material !== INK) { if (!c.geometry.boundingBox) c.geometry.computeBoundingBox(); _sb.union(c.geometry.boundingBox.clone().applyMatrix4(c.matrixWorld)); } });
    if (_sb.isEmpty()) continue;
    for (let i = 0; i < 8; i++) {
      _sv.set(i & 1 ? _sb.max.x : _sb.min.x, i & 2 ? _sb.max.y : _sb.min.y, i & 4 ? _sb.max.z : _sb.min.z);
      const [x, y] = project(_sv); x0 = Math.min(x0, x); y0 = Math.min(y0, y); x1 = Math.max(x1, x); y1 = Math.max(y1, y);
    }
  }
  return x1 > x0 ? { x: x0, y: y0, w: x1 - x0, h: y1 - y0 } : null;
}
// a frame around some atoms of the molecule on show (r: the atom's radius on screen, roughly)
function atomsRect(ids, r = 22) {
  if (!activeMol) return null; let x0 = 1e9, y0 = 1e9, x1 = -1e9, y1 = -1e9, any = false;
  for (const id of ids) { const w = pickWorld(id); if (!w) continue; any = true; const [x, y] = project(w); x0 = Math.min(x0, x - r); y0 = Math.min(y0, y - r); x1 = Math.max(x1, x + r); y1 = Math.max(y1, y + r); }
  return any ? { x: x0, y: y0, w: x1 - x0, h: y1 - y0 } : null;
}
const stageActs = new Set();
const above = (r, gap = 34) => r && { x: r.x + r.w / 2, y: r.y - gap };
const below = (r, gap = 30) => r && { x: r.x + r.w / 2, y: r.y + r.h + gap };
// kind 'frame': rect() gives {x,y,w,h} to outline (pad adds room around it); chip is an optional word under it.
// kind 'button': rect() gives {x,y}, the button's centre. kind 'progress': a bar that fills by itself.
function stageAct({ kind = 'frame', rect, label, chip, icon, onTap, pad = 8, persist = false, when = null, cls = '', locked = null }) {
  const el = document.createElement(kind === 'progress' || kind === 'tag' ? 'div' : 'button');
  el.className = 'stg stg-' + kind + (cls ? ' ' + cls : '') + (kind === 'button' && chip === '' ? ' icon-only' : '');
  if (kind === 'tag') { el.textContent = label; }
  else if (kind === 'progress') { el.setAttribute('role', 'progressbar'); el.setAttribute('aria-label', label); el.innerHTML = '<i></i><span></span>'; el.querySelector('span').textContent = label; }
  else {
    el.type = 'button'; el.setAttribute('aria-label', label);
    if (kind === 'button') { el.innerHTML = (icon ? svg(ICON[icon]) : '') + (chip === '' ? '' : '<span></span>'); if (chip !== '') el.querySelector('span').textContent = chip || label; }
    else if (chip) { const c = document.createElement('span'); c.className = 'stg-chip'; c.innerHTML = (icon ? svg(ICON[icon]) : ''); c.append(chip); el.append(c); }
    el.addEventListener('click', e => { e.stopPropagation(); if (busy || (when && !when())) return; onTap(); });
    el.addEventListener('pointerdown', e => e.stopPropagation());
  }
  $('#stage-acts').append(el);
  const a = { el, kind, rect, pad, persist, when, locked, remove() { el.remove(); stageActs.delete(a); }, set(k) { el.querySelector('i').style.width = (k * 100).toFixed(1) + '%'; } };
  stageActs.add(a); placeStageAct(a); return a;
}
function placeStageAct(a) {
  const r = a.rect(); if (!r) { a.el.hidden = true; return; }
  a.el.hidden = false; const s = a.el.style;
  if (a.kind === 'frame') { s.left = (r.x - a.pad) + 'px'; s.top = (r.y - a.pad) + 'px'; s.width = (r.w + a.pad * 2) + 'px'; s.height = (r.h + a.pad * 2) + 'px'; }
  else { s.left = r.x + 'px'; s.top = r.y + 'px'; }
  a.el.classList.toggle('off', (a.kind !== 'progress' && a.kind !== 'tag' && busy) || (a.when ? !a.when() : false));
  if (a.locked) a.el.classList.toggle('locked', !!a.locked());
}
function updateStageActs() { for (const a of stageActs) placeStageAct(a); }
function clearStageActs() { for (const a of [...stageActs]) if (!a.persist) a.remove(); }
// one-off actions: the outline goes away as soon as it's used
const tapOnce = (spec) => { const a = stageAct({ ...spec, onTap: () => { a.remove(); spec.onTap(); } }); return a; };
function glassAt(x, y) {
  const ray = new THREE.Raycaster(); ray.setFromCamera(new THREE.Vector2(x / innerWidth * 2 - 1, -(y / innerHeight) * 2 + 1), camera);
  for (let i = 0; i < glasses.length; i++) if (glasses[i].g.visible && ray.intersectObject(glasses[i].g, true).length) return i;
  return -1;
}

// ───────────────────────── token animations ─────────────────────────
const liveTokens = [];
async function baseTakes(mol, hIds, from) {
  // OH⁻ ions pour from the base bottle, pull each H⁺ off, and leave as water
  const tokens = hIds.map(() => makeToken('OH')); liveTokens.push(...tokens.map(t => [mol, t]));
  const src = from ? mol.group.worldToLocal(from.clone()) : null;
  const starts = hIds.map((id, i) => src ? src.clone().add(new THREE.Vector3(i * .6, 0, 0)) : mol.atomObj[id].pos.clone().add(new THREE.Vector3(i ? 7 : -7, 4, 2)));
  tokens.forEach((t, i) => { t.position.copy(starts[i]); mol.group.add(t); });
  await tween(1.1, k => tokens.forEach((t, i) => t.position.lerpVectors(starts[i], mol.atomObj[hIds[i]].pos.clone().add(new THREE.Vector3(i ? .55 : -.55, .55, .3)), ease(k))));
  const hp = hIds.map(id => mol.atomObj[id].pos.clone());
  tokens.forEach(t => t.userData.label.material.map = ionTexture('H₂O', ' '));
  await tween(1.0, k => tokens.forEach((t, i) => {
    const away = hp[i].clone().add(new THREE.Vector3(i ? 5 : -5, -3, -3));
    const p = new THREE.Vector3().lerpVectors(hp[i], away, ease(k));
    t.position.copy(p).add(new THREE.Vector3(i ? .55 : -.55, .55, .3)); mol.override[hIds[i]] = [p.x, p.y, p.z];
  }));
  tokens.forEach(t => { const w = t.getWorldPosition(new THREE.Vector3()); mol.group.remove(t); if (typeof joinSolution === 'function') joinSolution(w); });
  hIds.forEach(id => { delete mol.override[id]; mol.hiddenAtoms.add(id); });
}
async function acidGives(mol, hIds, from, targetForm) {
  const tokens = hIds.map(() => makeToken('H')); liveTokens.push(...tokens.map(t => [mol, t]));
  const targets = hIds.map(id => {
    const fname = targetForm || Object.keys(mol.def.forms).find(n => !mol.formData[n].gone.has(id)), f = mol.def.forms[fname];
    const bond = f.bonds.find(b => (b[0] === id || b[1] === id) && b[2] > 0), host = bond && (bond[0] === id ? bond[1] : bond[0]);
    if (!host) return new THREE.Vector3(...f.pos[id]);
    const off = new THREE.Vector3(...V.sub(f.pos[id], f.pos[host]));
    return mol.atomObj[host].pos.clone().add(off);
  });
  const src = from ? mol.group.worldToLocal(from.clone()) : null;
  const starts = targets.map((p, i) => src ? src.clone().add(new THREE.Vector3(i * .6, 0, 0)) : p.clone().add(new THREE.Vector3(i ? 7 : -7, 5, 2)));
  tokens.forEach((t, i) => { t.position.copy(starts[i]); mol.group.add(t); });
  await tween(1.2, k => tokens.forEach((t, i) => t.position.lerpVectors(starts[i], targets[i], ease(k))));
  tokens.forEach(t => mol.group.remove(t));
  hIds.forEach(id => mol.hiddenAtoms.delete(id));
}

// ───────────────────────── extras: solid block, eye, bubbles, string ─────────────────────────
const solid = new THREE.Group(); bench.add(solid);
const blockMat = toon('#fdfcfa');
{
  const blk = outline(new THREE.Mesh(new THREE.BoxGeometry(1.7, 1.7, 1.7), blockMat), 1.04); blk.position.y = .85; blk.rotation.y = .5; solid.add(blk); solid.userData.block = blk;
  blk.add(new THREE.LineSegments(new THREE.EdgesGeometry(blk.geometry), new THREE.LineBasicMaterial({ color: '#141414' })));
  // a cover the same shape as the block, so nothing changes shape when it is lifted
  const cloth = outline(new THREE.Mesh(new THREE.BoxGeometry(1.9, 1.9, 1.9), toon('#8b95a3')), 1.03);
  cloth.position.y = .95; cloth.rotation.y = .5; cloth.visible = false; solid.add(cloth); solid.userData.cloth = cloth;
  const knob = outline(new THREE.Mesh(new THREE.SphereGeometry(.2, 16, 10), toon('#c9ced6')), 1.12); knob.position.y = 1.1; cloth.add(knob);
}
solid.visible = false;
function coverSolid(on) {
  solid.userData.cloth.visible = on; solid.userData.block.visible = !on;
  // the light stops at whichever surface is in front: the cover, or the block
  const lx = -4.3, hit = on ? -.95 / Math.cos(.5) : BLOCK_HIT; beamIn.scale.y = hit - lx; beamIn.position.set((lx + hit) / 2, 1.1, 0);
}
const eye = new THREE.Group(); bench.add(eye);
{
  const ball = outline(new THREE.Mesh(new THREE.SphereGeometry(.55, 32, 20), toon('#fdfcfa')), 1.06); eye.add(ball);
  const iris = new THREE.Mesh(new THREE.CircleGeometry(.28, 32), new THREE.MeshBasicMaterial({ color: '#3f7fe0' })); iris.position.z = .551; eye.add(iris);
  const pupil = new THREE.Mesh(new THREE.CircleGeometry(.14, 24), new THREE.MeshBasicMaterial({ color: '#141414' })); pupil.position.z = .553; eye.add(pupil);
  const glint = new THREE.Mesh(new THREE.CircleGeometry(.05, 12), new THREE.MeshBasicMaterial({ color: '#ffffff' })); glint.position.set(.08, .08, .556); eye.add(glint);
  eye.position.set(-2.5, 3.4, 1.4); eye.lookAt(new THREE.Vector3(.2, 2.6, 14));
  eye.children.forEach(m => { m.visible = false; }); // replaced by a small "You see" badge
  const pill = new THREE.Sprite(new THREE.SpriteMaterial({ transparent: true, depthTest: false, map: labelTexture((g, w, h) => {
    g.fillStyle = 'rgba(14,32,56,.94)'; g.strokeStyle = '#5b7aa3'; g.lineWidth = 3; g.beginPath(); g.roundRect(4, 4, w - 8, h - 8, (h - 8) / 2); g.fill(); g.stroke();
    // a small eye: almond outline, iris and pupil
    const cx = 62, cy = h / 2; g.strokeStyle = '#eef3f8'; g.lineWidth = 5; g.lineJoin = 'round';
    g.beginPath(); g.moveTo(cx - 28, cy); g.quadraticCurveTo(cx, cy - 26, cx + 28, cy); g.quadraticCurveTo(cx, cy + 26, cx - 28, cy); g.stroke();
    g.fillStyle = '#35dcff'; g.beginPath(); g.arc(cx, cy, 10, 0, TAU); g.fill(); g.fillStyle = '#0b1a2e'; g.beginPath(); g.arc(cx, cy, 4.5, 0, TAU); g.fill();
    g.fillStyle = '#eef3f8'; g.font = '600 46px "Baloo 2", sans-serif'; g.textBaseline = 'middle'; g.fillText('You see', 104, cy + 3);
  }, 300, 100) }));
  pill.scale.set(1.5, .5, 1); pill.renderOrder = 9; eye.add(pill);
}
eye.visible = false;
const bounceMat = new THREE.MeshBasicMaterial({ color: 0xffffff, transparent: true, opacity: .6, depthWrite: false });
const bounceGlow = new THREE.MeshBasicMaterial({ color: 0xffffff, transparent: true, opacity: .16, depthWrite: false });
const bounce = new THREE.Group(); bench.add(bounce); bounce.visible = false;
// where the incoming beam meets the block's front face (the block is turned, so that face is a little left of x = -.85)
const BLOCK_HIT = -.85 / Math.cos(.5);
{
  const a = new THREE.Vector3(BLOCK_HIT, 1.1, 0), b = eye.position.clone().add(new THREE.Vector3(.35, -.3, 0)), d = b.clone().sub(a), L = d.length() - .25;
  const core = new THREE.Mesh(new THREE.CylinderGeometry(.06, .06, L, 12), bounceMat), glow = new THREE.Mesh(new THREE.CylinderGeometry(.2, .2, L, 16), bounceGlow);
  const tip = new THREE.Mesh(new THREE.ConeGeometry(.15, .34, 16), bounceMat); tip.position.y = L / 2 + .12;
  bounce.add(core, glow, tip);
  bounce.position.copy(a).addScaledVector(d.clone().normalize(), L / 2); bounce.quaternion.setFromUnitVectors(new THREE.Vector3(0, 1, 0), d.normalize());
}
let lightMode = 'liquid';
function setLightMode(mode, seenHex) {
  lightMode = mode;
  const liquid = mode === 'liquid';
  mainGlass.g.visible = liquid; solid.visible = !liquid; eye.visible = !liquid; screen.visible = liquid;
  lamp.visible = true; beamIn.visible = true;
  beamOut.visible = spot.visible = liquid && seenHex !== null;
  bounce.visible = !liquid && seenHex !== '#141414' && seenHex !== null;
  const c = seenHex ?? '#fdfcfa';
  const glassy = seenHex === 'glass';
  blockMat.transparent = glassy; blockMat.opacity = glassy ? .3 : 1; blockMat.needsUpdate = true;
  if (glassy) bounce.visible = false;
  if (liquid) { mainGlass.set(c === '#fdfcfa' || glassy ? LIQUID.clear : c); setBeam(true, c === '#fdfcfa' || glassy ? null : c); }
  else {
    // a white block gets a slightly cool tint so its faces stay readable in bright light
    blockMat.color.set(glassy ? '#dff3fb' : c === '#fdfcfa' ? '#e6ecf4' : c); bounceMat.color.set(c); bounceGlow.color.set(c);
    // the light stops at the block's surface and bounces off it; it doesn't go inside
    const lx = -4.3, hit = BLOCK_HIT; beamIn.scale.y = hit - lx; beamIn.position.set((lx + hit) / 2, 1.1, 0);
  }
}
function hideExtras() {
  solid.visible = eye.visible = bounce.visible = false; coverSolid(false);
  packets.on = false; $('#packets').hidden = true; if (typeof showCrowd === 'function') showCrowd(false); $('#chart').hidden = true; $('#palette').hidden = true; $('#gallery').hidden = true;
  if (stringViz) stringViz.show(false);
  for (const b of bubbles) molStage.remove(b.m); bubbles.length = 0;
}
const bubbles = [];
const bubbleTex = labelTexture((g, w, h) => { g.strokeStyle = '#cfefff'; g.lineWidth = 3; g.beginPath(); g.arc(w / 2, h / 2, 46, 0, TAU); g.stroke(); g.fillStyle = 'rgba(207,239,255,.18)'; g.fill(); });
function spawnBubbles(n = 26) {
  for (let i = 0; i < n; i++) {
    const m = new THREE.Sprite(new THREE.SpriteMaterial({ map: bubbleTex, transparent: true, depthWrite: false }));
    m.scale.setScalar(.3 + Math.random() * .5);
    m.position.set(-6 + Math.random() * 12, -7 - Math.random() * 6, -1 + Math.random() * 2); molStage.add(m);
    bubbles.push({ m, v: 1.6 + Math.random() * 1.6, w: Math.random() * TAU });
  }
}
class StringViz {
  constructor(mol) {
    this.mol = mol; this.beads = []; this.t = 0; this.visible = false;
    for (let i = 0; i < 46; i++) { const m = new THREE.Mesh(sphGeo, new THREE.MeshBasicMaterial({ color: '#ffe9a8' })); m.scale.setScalar(.11); mol.group.add(m); this.beads.push(m); }
    this.pegs = [0, 1].map(() => { const m = outline(new THREE.Mesh(new THREE.CylinderGeometry(.13, .13, .7, 16), toon('#c98d52')), 1.2); mol.group.add(m); return m; });
    this.show(false);
  }
  show(on) { this.visible = on; for (const b of this.beads) b.visible = on; for (const p of this.pegs) p.visible = on; }
  update(dt) {
    for (const b of bubbles) { b.m.position.y += b.v * dt; b.m.position.x += Math.sin(b.m.position.y + b.w) * .01; if (b.m.position.y > 9) b.m.position.y = -8; }
    if (!this.visible) return;
    this.t += dt;
    const ends = Object.entries(this.mol.atomObj).filter(([id, o]) => /^C\d+$/.test(id) && o.vis > .5).map(([, o]) => o.pos.x);
    const x0 = Math.min(...ends), x1 = Math.max(...ends), L = Math.max(.8, x1 - x0), y = 2.1;
    const w = 34 / L, amp = REDUCE ? 0 : .6 * Math.sin(this.t * w);
    this.beads.forEach((b, i) => { const u = i / (this.beads.length - 1); b.position.set(x0 + u * L, y + amp * Math.sin(Math.PI * u), 0); });
    this.pegs[0].position.set(x0, y - .15, 0); this.pegs[1].position.set(x1, y - .15, 0);
  }
}
let stringViz = null;

// ───────────────────────── acid and base bottles ─────────────────────────
function bottleLabel(name, ion, sign, accent) {
  return labelTexture((g, w, h) => {
    g.fillStyle = '#fdfcfa'; g.strokeStyle = accent; g.lineWidth = 3.5; g.beginPath(); g.roundRect(8, 8, w - 16, h - 16, 18); g.fill(); g.stroke();
    g.fillStyle = '#141414'; g.textAlign = 'center'; g.textBaseline = 'middle';
    g.font = '600 52px "Baloo 2", sans-serif'; g.fillText(name, w / 2, h * .36);
    g.font = '600 40px "Baloo 2", sans-serif'; g.fillText(ion, w / 2 - 8, h * .72); g.font = '700 30px "Baloo 2", sans-serif'; g.fillText(sign, w / 2 + (ion.length > 1 ? 30 : 18), h * .62);
  }, 200, 160);
}
const tapMeTex = labelTexture((g, w, h) => { g.strokeStyle = '#ffd84a'; g.lineWidth = 1.6; g.lineCap = 'round'; g.setLineDash([5, 5]); g.beginPath(); g.arc(w / 2, h / 2, 56, 0, TAU); g.stroke(); }, 128, 128, 6);
// ── Bottle artwork: PNGs on a bright green background, keyed out and cropped as they load ──
const ART = window.__ASSETS || {};
const artCache = {};
// green pixels become transparent; edge pixels are softened and lose their green tint
function keyGreen(img, label, part) {
  // part: [x, y, w, h] as fractions, for a picture that holds more than one thing
  const [px, py, pw, ph] = part || [0, 0, 1, 1], sw = Math.round(img.width * pw), sh = Math.round(img.height * ph);
  const c = document.createElement('canvas'); c.width = sw; c.height = sh;
  const g = c.getContext('2d'); g.drawImage(img, Math.round(img.width * px), Math.round(img.height * py), sw, sh, 0, 0, sw, sh);
  const d = g.getImageData(0, 0, c.width, c.height), p = d.data;
  let x0 = c.width, y0 = c.height, x1 = 0, y1 = 0;
  // the background colour is whatever fills the corners (bright or muted green)
  const W = c.width, H = c.height, bg = [0, 0, 0];
  for (const [x, y] of [[2, 2], [W - 3, 2], [2, H - 3], [W - 3, H - 3]]) { const j = (y * W + x) * 4; for (let k = 0; k < 3; k++) bg[k] += p[j + k] / 4; }
  for (let i = 0; i < p.length; i += 4) {
    const r = p[i], gg = p[i + 1], b = p[i + 2], dist = Math.hypot(r - bg[0], gg - bg[1], b - bg[2]);
    // two tests, so pictures with more than one green (a background and a green "table") still come out clean:
    // close to the corner colour, or strongly green whatever its shade
    const over = gg - Math.max(r, b), aDist = clamp((dist - 42) / 68, 0, 1), aOver = clamp((70 - over) / 45, 0, 1), a = Math.min(aDist, aOver);
    if (a <= 0) { p[i + 3] = 0; continue; }
    if (a < 1) {
      p[i + 3] = Math.round(255 * a);
      if (aDist <= aOver) for (let k = 0; k < 3; k++) p[i + k] = clamp(Math.round((p[i + k] - bg[k] * (1 - a)) / a), 0, 255); // take the background's share back out
      else p[i + 1] = Math.max(r, b); // or just remove the green tint
    }
    const k = i / 4, x = k % c.width, y = (k / c.width) | 0;
    if (p[i + 3] > 40) { x0 = Math.min(x0, x); x1 = Math.max(x1, x); y0 = Math.min(y0, y); y1 = Math.max(y1, y); }
  }
  g.putImageData(d, 0, 0);
  if (label) label(g, img.width / 896);
  // crop to the bottle, with a little room
  const m = 4, w = x1 - x0 + 1 + m * 2, h = y1 - y0 + 1 + m * 2, out = document.createElement('canvas'); out.width = w; out.height = h;
  out.getContext('2d').drawImage(c, x0 - m, y0 - m, w, h, 0, 0, w, h);
  return out;
}
// label text on the blank bottles, centred on their paper label (measured on the 896×1200 original)
const bottleText = (big, small) => (g, k) => {
  g.fillStyle = '#2a2418'; g.textAlign = 'center'; g.textBaseline = 'middle';
  g.font = `600 ${Math.round(92 * k)}px "Baloo 2", sans-serif`; g.fillText(big, 448 * k, 800 * k);
  g.font = `600 ${Math.round(64 * k)}px "Baloo 2", sans-serif`; g.fillText(small, 448 * k, 900 * k);
};
// Until step 3 names them, the kitchen bottles hide the "(Acid)" / "(Base)" line printed on their labels:
// each column of that line is repainted with the clean label paper just below it (measured on the 896-wide scale)
const hideKind = (g, k) => {
  const x0 = Math.round(367 * k), x1 = Math.round(529 * k), y0 = Math.round(905 * k), y1 = Math.round(975 * k), ys = Math.round(978 * k);
  const d = g.getImageData(x0, y0, x1 - x0, y1 - y0), src = g.getImageData(x0, ys, x1 - x0, 1).data;
  for (let y = 0; y < d.height; y++) for (let x = 0; x < d.width; x++) for (let c = 0; c < 4; c++) d.data[(y * d.width + x) * 4 + c] = src[x * 4 + c];
  g.putImageData(d, x0, y0);
};
const ART_LOOK = { lemon: ['lemon'], soda: ['soda'], lemonPlain: ['lemon', hideKind], sodaPlain: ['soda', hideKind], acid: ['acid-blank', bottleText('Acid', 'H⁺')], base: ['base-blank', bottleText('Base', 'OH⁻')],
  cabbage: ['red-cabbage', null, [0, 0, .5, 1]], bowl: ['red-cabbage', null, [.5, 0, .5, 1]],
  beaker: ['beaker'], flask: ['flask'], tubes: ['test-tubes'], lamp: ['lamp'] };
// returns a texture right away; it fills in (and resizes its bottle) once the image and font are ready
function artTexture(look) {
  if (artCache[look]) return artCache[look];
  const [file, label, part] = ART_LOOK[look] || [];
  if (!ART[file]) return null;
  const tex = new THREE.CanvasTexture(document.createElement('canvas')); tex.colorSpace = THREE.SRGBColorSpace; tex.anisotropy = 4;
  tex.userData = { aspect: .38, users: [] };
  const img = new Image();
  img.onload = () => (document.fonts?.load('600 40px "Baloo 2"') || Promise.resolve()).catch(() => {}).then(() => {
    // the placeholder may already be on the GPU at a different size, so free it before the real picture goes up
    const cv = keyGreen(img, label, part); tex.dispose(); tex.image = cv; tex.needsUpdate = true;
    tex.userData.aspect = cv.width / cv.height; tex.userData.users.forEach(fit => fit());
  });
  img.src = ART[file];
  return artCache[look] = tex;
}
const ART_H = 2.55;
function setBottleArt(b, look) {
  const u = b.userData, tex = artTexture(look); if (!tex || !u.art) return false;
  u.art.material.map = tex; u.art.material.needsUpdate = true; u.art.visible = true;
  const fit = () => { if (u.art.material.map === tex) u.art.scale.set(ART_H * tex.userData.aspect, ART_H, 1); };
  if (!tex.userData.users.includes(fit)) tex.userData.users.push(fit);
  fit();
  for (const m of u.parts) m.visible = false;
  return true;
}
function artCutout(look, height, parent) {
  const tex = artTexture(look); if (!tex) return null;
  const m = new THREE.Mesh(new THREE.PlaneGeometry(1, 1).translate(0, .5, 0), new THREE.MeshBasicMaterial({ map: tex, transparent: true, depthWrite: false, alphaTest: .02 }));
  m.renderOrder = 2; const fit = () => m.scale.set(height * tex.userData.aspect, height, 1); tex.userData.users.push(fit); fit();
  parent.add(m); return m;
}
function makeBottle(kind) {
  const g = new THREE.Group(), acid = kind === 'acid';
  const body = outline(new THREE.Mesh(new THREE.CylinderGeometry(.48, .52, 1.25, 28), toon('#e9f4f7', { transparent: true, opacity: .55 })), 1.03); body.position.y = .62; g.add(body);
  const liq = new THREE.Mesh(new THREE.CylinderGeometry(.44, .48, .8, 28), toon('#f4fbfd', { transparent: true, opacity: .75 })); liq.position.y = .45; g.add(liq);
  const shoulder = outline(new THREE.Mesh(new THREE.CylinderGeometry(.2, .48, .32, 28), toon('#e9f4f7', { transparent: true, opacity: .55 })), 1.04); shoulder.position.y = 1.41; g.add(shoulder);
  const bulb = outline(new THREE.Mesh(new THREE.SphereGeometry(.25, 20, 14), toon(acid ? '#e0322b' : '#2f63d6')), 1.05); bulb.position.y = 1.78; bulb.scale.y = 1.3; g.add(bulb);
  const lab = new THREE.Sprite(new THREE.SpriteMaterial({ map: bottleLabel(acid ? 'Acid' : 'Base', acid ? 'H' : 'OH', acid ? '+' : '−', acid ? '#e0322b' : '#2f63d6') })); lab.scale.set(.95, .76, 1); lab.position.set(0, .66, .56); lab.renderOrder = 4; g.add(lab);
  const halo = new THREE.Sprite(new THREE.SpriteMaterial({ map: tapMeTex, transparent: true, depthTest: false })); halo.scale.setScalar(2.6); halo.position.y = .9; halo.renderOrder = 9; g.add(halo);
  g.userData = { kind, halo, body, lab, bulb, liq, parts: [body, liq, shoulder, bulb, lab] };
  // the artwork version: one flat picture standing on the bench, used for tapping too
  const art = new THREE.Mesh(new THREE.PlaneGeometry(1, 1).translate(0, .5, 0), new THREE.MeshBasicMaterial({ transparent: true, depthWrite: false, alphaTest: .02 }));
  art.visible = false; art.renderOrder = 3; g.add(art); g.userData.art = art;
  if (setBottleArt(g, kind)) g.userData.body = art;
  return g;
}
// The same two bottles, dressed as lab acid/base or as kitchen lemon juice / baking soda water
function kitchenLabel(l1, l2, accent) {
  return labelTexture((g, w, h) => {
    g.fillStyle = '#fdfcfa'; g.strokeStyle = accent; g.lineWidth = 3.5; g.beginPath(); g.roundRect(8, 8, w - 16, h - 16, 18); g.fill(); g.stroke();
    g.fillStyle = '#141414'; g.textAlign = 'center'; g.textBaseline = 'middle';
    g.font = '600 46px "Baloo 2", sans-serif'; g.fillText(l1, w / 2, h * .37); g.font = '500 34px "Baloo 2", sans-serif'; g.fillText(l2, w / 2, h * .7);
  }, 200, 160);
}
const DRESS = {
  lab: { acid: { name: 'acid', bulb: '#e0322b', liq: '#f4fbfd', drop: '#cfeefa' }, base: { name: 'base', bulb: '#2f63d6', liq: '#f4fbfd', drop: '#cfeefa' } },
  kitchen: { acid: { name: 'lemon juice', bulb: '#f3cf1c', liq: '#f5d547', drop: '#f5d547', label: ['Lemon', 'juice', '#d9a80a'] },
    base: { name: 'baking soda water', bulb: '#fdfcfa', liq: '#eef7fa', drop: '#e8f6fa', label: ['Baking', 'soda', '#8fb5c4'] } }
};
let dressed = 'lab';
const labTex = {};
function dressBottles(mode) {
  if (mode === dressed) return; dressed = mode;
  for (const kind of ['acid', 'base']) {
    const d = DRESS[mode][kind];
    for (const b of [benchBottles[kind], camBottles[kind]]) {
      const u = b.userData;
      labTex[kind] = labTex[kind] || u.lab.material.map;
      u.lab.material.map = d.label ? kitchenLabel(...d.label) : labTex[kind]; u.lab.material.needsUpdate = true;
      u.bulb.material.color.set(d.bulb); u.liq.material.color.set(d.liq);
      setBottleArt(b, bottleLook(kind));
    }
    dropMat[kind].color.set(d.drop);
  }
}
// whether each kitchen bottle shows its "(Acid)" / "(Base)" line yet
const bottleNamed = { acid: true, base: true };
const bottleLook = kind => dressed !== 'kitchen' ? kind : (kind === 'acid' ? 'lemon' : 'soda') + (bottleNamed[kind] ? '' : 'Plain');
function nameBottles(names) {
  for (const kind of ['acid', 'base']) {
    if (names[kind] === undefined || names[kind] === bottleNamed[kind]) continue;
    bottleNamed[kind] = names[kind];
    for (const b of [benchBottles[kind], camBottles[kind]]) setBottleArt(b, bottleLook(kind));
  }
}
const benchBottles = { acid: makeBottle('acid'), base: makeBottle('base') };
benchBottles.acid.position.set(-2.35, 0, 1.1); benchBottles.base.position.set(2.35, 0, 1.1);
bench.add(benchBottles.acid, benchBottles.base);
scene.add(camera);
const camBottles = { acid: makeBottle('acid'), base: makeBottle('base') };
camera.add(camBottles.acid, camBottles.base); zoomer.bottles = true;
const bottleState = { acid: null, base: null };
function placeCamBottles() {
  // bottom-left, below the explanation, clear of the molecule
  // They ride with the camera at depth 8, so convert screen spots (bottom-left of the visible
  // area) into camera space, undoing the molecule zoom and pan so they stay still on screen.
  const narrow = NARROW(), vr = visRect(true), z = zoomer.z, k = innerHeight / 2 / (8 * Math.tan(17 * D2R));
  const cx = vr.x + vr.w / 2 + zoomer.panX, cy = vr.y + vr.h / 2 + zoomer.panY, sc = narrow ? .3 : .36;
  // phones: with the meter showing, the bottles share its row (the meter moves over to make room)
  const mr = narrow && !$('#meter').hidden ? $('#meter').getBoundingClientRect() : null;
  const half = .55 * sc * k, tx = vr.x + 12 + half, gap = 2 * half + (narrow ? 6 : 12);
  const ty = mr ? mr.top + mr.height / 2 + 6 : vr.y + vr.h - (narrow ? 40 : 96);
  document.documentElement.style.setProperty('--bw', Math.round(tx + gap + half + 10) + 'px');
  const at = x => [(x - cx) / (k * z), (cy - ty) / (k * z) - .9 * sc / z];
  camBottles.acid.position.set(...at(tx), -8); camBottles.base.position.set(...at(tx + gap), -8);
  for (const b of Object.values(camBottles)) { b.scale.setScalar(sc / z); b.rotation.set(0, 0, 0); }
}
function setBottles(handlers, show) {
  handlers = handlers || {};
  bottleState.acid = handlers.acid || null; bottleState.base = handlers.base || null;
  if (bottleState.acid || bottleState.base) bottlesUsedHere = true;
  const mol = !!activeMol, present = show ?? !!(bottleState.acid || bottleState.base); bottlesShown = present;
  document.body.classList.toggle('mol-bottles', mol && present);
  for (const k of ['acid', 'base']) {
    const on = !!bottleState[k];
    // both bottles stay on the bench together; only the one you can use glows
    benchBottles[k].visible = !mol && present; camBottles[k].visible = mol && present;
    // the dashed stage outline marks the bottle you can use, so the old glow stays off
    benchBottles[k].userData.halo.visible = camBottles[k].userData.halo.visible = false;
  }
  placeCamBottles();
  if (!bottleActs) bottleActs = ['acid', 'base'].map(k => {
    const bottle = () => activeMol ? camBottles[k] : benchBottles[k];
    const a = stageAct({ persist: true, pad: 10, cls: 'bottle', label: 'Add ' + k, chip: 'Not yet', locked: () => !bottleState[k], rect: () => bottle().visible && (bottleState[k] || bottlesUsedHere) ? screenRect(bottle().userData.body) : null,
      onTap: () => { if (!bottleState[k]) return nudgeBottle(bottle(), k); const f = bottleState[k]; bottleState.acid = bottleState.base = null; f?.(); } });
    return a;
  });
  for (const [i, k] of ['acid', 'base'].entries()) bottleActs[i].el.setAttribute('aria-label', 'Add ' + DRESS[dressed][k].name);
}
let bottleActs = null, bottlesUsedHere = false; // the "Not yet" tag only shows on screens where the bottles get used
function bottleTap(x, y) {
  const ray = new THREE.Raycaster(); ray.setFromCamera(new THREE.Vector2(x / innerWidth * 2 - 1, -(y / innerHeight) * 2 + 1), camera);
  for (const k of ['acid', 'base']) {
    const b = activeMol ? camBottles[k] : benchBottles[k];
    if (!b.visible || busy || !ray.intersectObject(b.userData.body, true).length) continue;
    if (bottleState[k]) { bottleState[k](); return true; }
    nudgeBottle(b, k); return true;
  }
  return false;
}
// A bottle you can't use right now wears a small "Not yet" tag. Tapping it gives the bottle a little
// shake and a bubble that points at what to do instead: the other bottle, the question, another
// outlined thing on the stage, or the button that carries on.
function nudgeBottle(b, kind) {
  const r0 = b.rotation.z; tween(.5, t => { b.rotation.z = r0 + Math.sin(t * TAU * 2) * .12 * (1 - t); });
  const other = kind === 'acid' ? 'base' : 'acid', live = el => el && !el.hidden && !el.classList.contains('off') && el.getClientRects().length;
  const stageThing = [...stageActs].find(a => a.kind !== 'progress' && a.kind !== 'tag' && !bottleActs?.some(x => x === a) && live(a.el));
  const choice = $('#choices .opt:not(:disabled)'), go = $('#controls .ml-control--primary:not(:disabled)');
  let msg, target;
  if (bottleState[other]) { msg = `Not this one. Try the ${DRESS[dressed][other].name}.`; target = bottleActs[other === 'acid' ? 0 : 1].el; }
  else if (choice) { msg = 'First, answer the question.'; target = $('#choices'); }
  else if (stageThing) { msg = 'First, tap the thing with the yellow outline.'; target = stageThing.el; }
  else if (go) { msg = `Tap “${go.textContent.trim()}” to carry on.`; target = go; }
  else msg = busy ? 'Wait a moment: watch what happens.' : 'You don’t need this bottle right now.';
  pointFrom(screenRect(b.userData.body), msg, target);
}
let pointer = null;
function pointFrom(r, msg, target) {
  pointer?.remove(); if (!r) return;
  const el = document.createElement('div'); el.className = 'stg-point'; el.setAttribute('role', 'status');
  el.innerHTML = '<span></span>' + (target ? svg(ICON.arrow) : ''); el.querySelector('span').textContent = msg;
  $('#stage-acts').append(el);
  const x = r.x + r.w / 2, y = Math.max(70, r.y - 14);
  el.style.left = clamp(x, 120, innerWidth - 120) + 'px'; el.style.top = y + 'px';
  if (target) {
    const t = target.getBoundingClientRect(), e = el.getBoundingClientRect();
    const ang = Math.atan2(t.top + t.height / 2 - (e.top + e.height / 2), t.left + t.width / 2 - (e.left + e.width / 2));
    el.querySelector('svg').style.transform = `rotate(${ang}rad)`;
    target.classList.remove('point-here'); void target.offsetWidth; target.classList.add('point-here');
    setTimeout(() => target.classList.remove('point-here'), 2400);
  }
  pointer = el; setTimeout(() => { if (pointer === el) { el.remove(); pointer = null; } }, 3200);
}
function bottleMouth(b) { return b.localToWorld(new THREE.Vector3(0, b.userData.art?.visible ? 2.5 : 2.0, 0)); }
async function tipBottle(b, onPour, glass = mainGlass) {
  const home = b.position.clone(), r0 = b.rotation.z, dir = b.userData.kind === 'acid' ? -1 : 1, isBench = b.parent === bench;
  b.userData.halo.visible = false;
  // bench: place the bottle so its mouth ends right above the middle of the glass
  const ang = dir * (isBench ? 1.9 : 2.7), ml = b.userData.art?.visible ? 2.5 : 2.0, mouth = new THREE.Vector3(-Math.sin(ang) * ml, Math.cos(ang) * ml, 0);
  const lift = isBench ? new THREE.Vector3(glass.g.position.x, 3.05, .1).sub(mouth).sub(home) : new THREE.Vector3(0, 1.1, 0);
  await tween(.55, t => { const k = ease(t); b.position.copy(home).addScaledVector(lift, k); b.rotation.z = r0 + ang * k; });
  if (onPour) await onPour(); else await sleep(.3);
  await tween(.45, t => { const k = ease(t); b.position.copy(home).addScaledVector(lift, 1 - k); b.rotation.z = r0 + ang * (1 - k); });
}
const dropMat = { acid: new THREE.MeshBasicMaterial({ color: '#cfeefa' }), base: new THREE.MeshBasicMaterial({ color: '#cfeefa' }) };
async function addToGlass(kind, toHex, glass = mainGlass) {
  busy = true;
  const b = benchBottles[kind];
  await tipBottle(b, async () => {
    const m0 = bottleMouth(b), drops = [];
    for (let i = 0; i < 3; i++) { const d = new THREE.Mesh(sphGeo, dropMat[kind]); d.scale.setScalar(.12); d.position.copy(m0); scene.add(d); drops.push(d); }
    await tween(.7, t => drops.forEach((d, i) => { const k = clamp(t * 1.6 - i * .25, 0, 1); d.position.set(m0.x, lerp(m0.y, 1.85, k * k), m0.z); d.visible = k > 0 && k < 1; }));
    drops.forEach(d => scene.remove(d));
  }, glass);
  await fadeGlass(toHex, 1, glass);
  busy = false;
}
const takeH = (mol, ids) => { busy = true; return tipBottle(camBottles.base, () => baseTakes(mol, ids, bottleMouth(camBottles.base))); };
const giveH = (mol, ids, form) => { busy = true; return tipBottle(camBottles.acid, () => acidGives(mol, ids, bottleMouth(camBottles.acid), form)); };

// a pair of yellow electron dots travelling along atoms (domino view)
async function flowPair(mol, ids, dur = 1.6) {
  const dots = [0, 1].map(() => { const m = outline(new THREE.Mesh(sphGeo, PAIR_MAT), 1.45); m.scale.setScalar(.13); m.renderOrder = 9; mol.group.add(m); liveTokens.push([mol, m]); return m; });
  const pts = ids.map(id => mol.atomObj[id].pos);
  await tween(dur, t => {
    const f = ease(t) * (pts.length - 1), i = Math.min(pts.length - 2, Math.floor(f)), u = f - i;
    const p = pts[i].clone().lerp(pts[i + 1], u);
    dots.forEach((m, k) => m.position.copy(p).add(new THREE.Vector3(0, k ? .14 : -.14, .35)));
  });
  dots.forEach(m => mol.group.remove(m));
}

// ───────────────────────── light packets (2D energy-step model) ─────────────────────────
const PACKETS = [350, 415, 465, 530, 575, 605, 650]; // UV, violet, blue, green, yellow, orange, red
// simple additive colours for mixing what gets through (a full rainbow adds up to white)
const PACKET_RGB = [null, [140, 0, 255], [0, 80, 255], [0, 255, 0], [255, 255, 0], [255, 140, 0], [255, 0, 0]];
const RGB_FULL = PACKET_RGB.slice(1).reduce((a, c) => a.map((v, k) => v + c[k]), [0, 0, 0]);
const E_OF = nm => 1240 / nm, NM_OF = e => 1240 / e;
const packets = { on: false, level: 3, electron: true, photons: [], caught: new Set(), jump: 0, heat: [], draggable: false, drag: false, onCatch: null, mix: null, speed: 115 };
const pc = $('#packets'), pg = pc.getContext('2d');
function packetLayout() {
  // everything sits in the visible scene area: left of the panel, or above the bottom sheet
  const W = pc.clientWidth, H = pc.clientHeight, R = visRect(), narrow = R.w <= 620;
  // on phones the colour buttons sit along the top, so the energy steps start lower down
  const y0 = R.y + R.h * (narrow ? .84 : .64), k = narrow ? Math.max(12, Math.min(R.h * .11, (y0 - R.y - 62) / 3.6)) : Math.min(R.h * .11, 90);
  return { W, H, k, narrow, sx: R.x + (narrow ? 44 : Math.max(70, R.w * .1)), ex: R.x + R.w * (narrow ? .44 : .42), y0, gx: R.x + R.w * (narrow ? .72 : .7), scx: R.x + R.w * (narrow ? .92 : .9) };
}
const gapE = () => E_OF(PACKETS[packets.level]);
function setLevel(i) { packets.level = clamp(i, 0, PACKETS.length - 1); meter.absorb = packets.electron ? PACKETS[packets.level] : null; drawMeter(); }
function resetMix() { packets.mix = [0, 0, 0]; packets.arrived = 0; }
function sendPacket(nm, delay = 0) { const L = packetLayout(); packets.photons.push({ x: L.sx + 20 - delay * packets.speed, nm, e: E_OF(nm), done: false, a: 1, idx: PACKETS.indexOf(nm) }); }
function parade() {
  resetMix(); PACKETS.forEach((nm, i) => sendPacket(nm, i * .95));
  const L = packetLayout();
  return sleep(((L.scx - L.sx) + PACKETS.length * .95 * packets.speed) / packets.speed + .3).then(() => {
    // the liquid looks like the light that made it through
    const caughtVisible = packets.electron && packets.level > 0;
    packets.liquid = caughtVisible ? mixColour() : null;
  });
}
function mixColour() {
  if (!packets.mix || !packets.arrived) return null;
  if (packets.arrived === 1) { const c = packets.mix; return `rgb(${c[0]},${c[1]},${c[2]})`; }
  const c = packets.mix.map((v, k) => Math.round(255 * Math.pow(v / RGB_FULL[k], 3)));
  return `rgb(${c[0]},${c[1]},${c[2]})`;
}
function drawPackets(dt) {
  const L = packetLayout(), { W, H, k, ex, y0, gx, sx, scx } = L;
  const dpr = Math.min(devicePixelRatio, 2);
  if (pc.width !== Math.round(W * dpr)) { pc.width = Math.round(W * dpr); pc.height = Math.round(H * dpr); placePalette(); }
  pg.setTransform(dpr, 0, 0, dpr, 0, 0); pg.clearRect(0, 0, W, H);
  const bg = pg.createRadialGradient(ex, y0 - H * .2, 40, ex, y0 - H * .2, W * .8); bg.addColorStop(0, '#16325a'); bg.addColorStop(1, '#0b1a2e');
  pg.fillStyle = bg; pg.fillRect(0, 0, W, H);
  const ty = y0 - 18;
  pg.strokeStyle = 'rgba(139,200,250,.25)'; pg.lineWidth = 2; pg.setLineDash([4, 8]); pg.beginPath(); pg.moveTo(sx, ty); pg.lineTo(scx, ty); pg.stroke(); pg.setLineDash([]);
  // a dark flashlight
  pg.lineWidth = 3; pg.strokeStyle = '#141414'; pg.fillStyle = '#3d4450';
  pg.beginPath(); pg.roundRect(sx - 52, ty - 13, 44, 26, 6); pg.fill(); pg.stroke();
  pg.beginPath(); pg.moveTo(sx - 10, ty - 13); pg.lineTo(sx + 8, ty - 22); pg.lineTo(sx + 8, ty + 22); pg.lineTo(sx - 10, ty + 13); pg.closePath(); pg.fill(); pg.stroke();
  pg.fillStyle = '#fff1b8'; pg.beginPath(); pg.ellipse(sx + 9, ty, 6, 19, 0, 0, TAU); pg.fill(); pg.stroke();
  pg.fillStyle = '#ffda72'; pg.beginPath(); pg.roundRect(sx - 40, ty - 18, 12, 6, 2); pg.fill(); pg.stroke();
  // electron energy steps
  const top = y0 - gapE() * k, half = L.narrow ? 48 : 70;
  if (packets.electron) {
    for (let i = 0; i < PACKETS.length; i++) { const yy = y0 - E_OF(PACKETS[i]) * k - 6; pg.strokeStyle = 'rgba(253,252,250,.16)'; pg.lineWidth = 2; pg.beginPath(); pg.moveTo(ex - half, yy); pg.lineTo(ex + half, yy); pg.stroke(); const [r3, g3, b3] = i ? nmToRGB(PACKETS[i]) : [120, 100, 170]; pg.fillStyle = `rgb(${r3},${g3},${b3})`; pg.strokeStyle = '#141414'; pg.lineWidth = 2; pg.beginPath(); pg.arc(ex - half - 14, yy, 6, 0, TAU); pg.fill(); pg.stroke(); }
    pg.fillStyle = '#fdfcfa'; pg.strokeStyle = '#141414'; pg.lineWidth = 3;
    pg.beginPath(); pg.roundRect(ex - half, y0, half * 2, 12, 5); pg.fill(); pg.stroke();
    pg.beginPath(); pg.roundRect(ex - half, top - 12, half * 2, 12, 5); pg.fillStyle = packets.draggable ? '#ffda72' : '#fdfcfa'; pg.fill(); pg.stroke();
    if (packets.draggable) { pg.fillStyle = '#141414'; for (const dx of [-10, 0, 10]) { pg.beginPath(); pg.arc(ex + dx, top - 6, 2.2, 0, TAU); pg.fill(); } }
    const ax = ex + half + 18; pg.strokeStyle = '#8bc8fa'; pg.lineWidth = 4; pg.lineCap = 'round';
    pg.beginPath(); pg.moveTo(ax, y0 - 4); pg.lineTo(ax, top + 4); pg.stroke();
    for (const [yy, d] of [[top + 4, 1], [y0 - 4, -1]]) { pg.beginPath(); pg.moveTo(ax - 8, yy + 10 * d); pg.lineTo(ax, yy); pg.lineTo(ax + 8, yy + 10 * d); pg.stroke(); }
  }
  // the glass of solution (drawn under the packets so they visibly pass through it)
  const gw = L.narrow ? 52 : 70, gh = L.narrow ? 80 : 104, gyTop = ty - gh * .55, tint = mixColour();
  pg.fillStyle = packets.liquid || 'rgba(223,239,240,.22)';
  pg.beginPath(); pg.moveTo(gx - gw / 2 + 4, gyTop + gh * .25); pg.lineTo(gx + gw / 2 - 4, gyTop + gh * .25); pg.lineTo(gx + gw / 2 - 8, gyTop + gh - 4); pg.lineTo(gx - gw / 2 + 8, gyTop + gh - 4); pg.closePath(); pg.fill();
  // photons
  for (const ph of packets.photons) {
    ph.x += dt * packets.speed;
    if (ph.x < sx) continue;
    if (packets.electron && !ph.done && ph.x >= ex - 8) {
      ph.done = true;
      if (Math.abs(ph.e - gapE()) < .05) { ph.caught = true; packets.jump = 1; packets.caught.add(ph.nm < 380 ? 'uv' : sectorIndex(ph.nm)); packets.onCatch?.(ph.nm); for (let i = 0; i < 4; i++) packets.heat.push({ x: ex - 20 + i * 14, y: y0 - 10, a: 1 }); }
    }
    if (ph.caught) { ph.a -= dt * 4; continue; }
    if (!ph.arrived && ph.x >= scx - 10) {
      ph.arrived = true; ph.a = 0;
      if (ph.idx > 0) { if (!packets.mix) resetMix(); packets.mix = packets.mix.map((v, k2) => v + PACKET_RGB[ph.idx][k2]); packets.arrived++; }
    }
    const uv = ph.nm < 380, [r, g2, b] = uv ? [140, 110, 200] : nmToRGB(ph.nm), col = `rgb(${r},${g2},${b})`;
    const wl = 13 + (ph.nm - 300) / 20;
    pg.save(); pg.globalAlpha = clamp(ph.a, 0, 1);
    pg.strokeStyle = uv ? '#9b8cd8' : col; pg.lineWidth = 4; pg.setLineDash(uv ? [6, 5] : []);
    pg.beginPath(); pg.moveTo(ph.x, ty); pg.lineTo(ph.x, y0 - ph.e * k); pg.stroke();
    pg.setLineDash([]); pg.fillStyle = uv ? '#9b8cd8' : col; pg.strokeStyle = '#141414'; pg.lineWidth = 2.5;
    pg.beginPath(); pg.arc(ph.x, y0 - ph.e * k, 7, 0, TAU); pg.fill(); pg.stroke();
    pg.strokeStyle = uv ? '#9b8cd8' : col; pg.lineWidth = 5; pg.setLineDash(uv ? [5, 4] : []);
    pg.beginPath(); for (let i = 0; i <= 36; i++) { const xx = ph.x - 50 + i * 50 / 36; pg.lineTo(xx, ty + Math.sin((xx - ph.x) / wl * TAU) * 9); } pg.stroke();
    pg.restore();
  }
  packets.photons = packets.photons.filter(p => p.a > 0);
  // glass outline on top
  pg.strokeStyle = '#fdfcfa'; pg.lineWidth = 3.5; pg.beginPath(); pg.moveTo(gx - gw / 2, gyTop); pg.lineTo(gx - gw / 2 + 6, gyTop + gh); pg.lineTo(gx + gw / 2 - 6, gyTop + gh); pg.lineTo(gx + gw / 2, gyTop); pg.stroke();
  // the screen where everything that got through mixes together
  const sr = L.narrow ? 26 : 36;
  pg.fillStyle = '#fdfcfa'; pg.strokeStyle = '#141414'; pg.lineWidth = 3;
  pg.beginPath(); pg.roundRect(scx - 8, ty - sr - 22, 16, (sr + 22) * 2, 6); pg.fill(); pg.stroke();
  pg.fillStyle = '#3d4450'; pg.beginPath(); pg.roundRect(scx - 18, ty + sr + 20, 36, 10, 4); pg.fill(); pg.stroke();
  if (tint) { pg.fillStyle = tint; pg.strokeStyle = '#141414'; pg.lineWidth = 2.5; pg.beginPath(); pg.ellipse(scx - 9, ty, 9, sr, 0, 0, TAU); pg.fill(); pg.stroke(); }
  // electron, and the heat it gives off as it drops back
  if (packets.electron) {
    packets.jump = Math.max(0, packets.jump - dt * .9);
    const lift = packets.jump > .55 ? 1 : packets.jump / .55, ey = lerp(y0 - 16, top - 28, ease(lift));
    if (packets.jump > 0) { pg.fillStyle = 'rgba(255,216,74,.25)'; pg.beginPath(); pg.arc(ex, ey, 26, 0, TAU); pg.fill(); }
    pg.fillStyle = '#ffd84a'; pg.strokeStyle = '#141414'; pg.lineWidth = 3; pg.beginPath(); pg.arc(ex, ey, 13, 0, TAU); pg.fill(); pg.stroke();
    pg.fillStyle = '#141414'; pg.fillRect(ex - 6, ey - 1.5, 12, 3);
    if (packets.jump > 0 && packets.jump < .5 && !packets.heated) { packets.heated = true; for (let i = 0; i < 5; i++) packets.heat.push({ x: ex - 28 + i * 14, y: y0 - 12, a: 1 }); }
    if (packets.jump > .9) packets.heated = false;
    for (const h of packets.heat) { h.y -= dt * 36; h.a -= dt * .8; pg.strokeStyle = `rgba(242,135,27,${clamp(h.a, 0, 1)})`; pg.lineWidth = 3; pg.beginPath(); for (let i = 0; i < 10; i++) pg.lineTo(h.x + Math.sin(i + h.y / 6) * 4, h.y - i * 3); pg.stroke(); }
    packets.heat = packets.heat.filter(h => h.a > 0);
  }
}
pc.addEventListener('pointerdown', e => {
  if (!packets.draggable) return;
  const L = packetLayout(), r = pc.getBoundingClientRect(), y = e.clientY - r.top, top = L.y0 - gapE() * L.k;
  if (Math.abs(y - top) < 40 && Math.abs(e.clientX - r.left - L.ex) < 140) { packets.drag = true; pc.setPointerCapture(e.pointerId); }
});
pc.addEventListener('pointermove', e => {
  if (!packets.drag) return; const L = packetLayout(), r = pc.getBoundingClientRect(), E = (L.y0 - (e.clientY - r.top)) / L.k;
  // energy levels come in fixed steps, so the step snaps
  let best = 0; PACKETS.forEach((nm, i) => { if (Math.abs(E_OF(nm) - E) < Math.abs(E_OF(PACKETS[best]) - E)) best = i; });
  if (best !== packets.level) setLevel(best);
});
pc.addEventListener('pointerup', () => { packets.drag = false; });
pc.addEventListener('keydown', e => { if (!packets.draggable) return; if (e.key === 'ArrowUp' || e.key === 'ArrowDown') { e.preventDefault(); setLevel(packets.level + (e.key === 'ArrowUp' ? -1 : 1)); } });
const COLOUR_NAMES = ['ultraviolet', 'violet', 'blue', 'green', 'yellow', 'orange', 'red'];
function placePalette() {
  const L = packetLayout(), p = $('#palette');
  if (L.narrow) { const vr = visRect(); p.style.left = '10px'; p.style.top = (vr.y + 6) + 'px'; return; }
  p.style.left = Math.max(12, L.sx - 52) + 'px'; p.style.top = (L.y0 + 48) + 'px';
}
function showPalette(on) {
  const p = $('#palette'); p.hidden = !on; if (!on) return;
  if (!p.children.length) {
    PACKETS.forEach((nm, i) => {
      const b = document.createElement('button'); b.type = 'button'; b.setAttribute('aria-label', 'Send a ' + COLOUR_NAMES[i] + ' packet');
      const [r, g, bl] = nm < 380 ? [120, 100, 170] : nmToRGB(nm); b.style.background = `rgb(${r},${g},${bl})`;
      if (nm < 380) b.style.backgroundImage = 'repeating-linear-gradient(45deg,#0000 0 5px,#ffffff33 5px 9px)';
      b.onclick = () => { resetMix(); packets.liquid = null; sendPacket(nm); };
      p.append(b);
    });
    const rb = document.createElement('button'); rb.type = 'button'; rb.className = 'rainbow'; rb.textContent = 'Rainbow';
    rb.setAttribute('aria-label', 'Send the whole rainbow'); rb.onclick = () => { const run = parade(); packets.onParade?.(run); }; p.append(rb);
  }
  placePalette();
}

// ───────────────────────── highway chart ─────────────────────────
const chartSeen = new Set();
function drawChart(current) {
  const c = $('#chart'), g = c.getContext('2d'), W = c.width, H = c.height;
  g.clearRect(0, 0, W, H);
  const l = 78, r = W - 26, t = 26, b = H - 62, X = n => l + (n - 1) / 10 * (r - l), Y = nm => b - (nm - 150) / (500 - 150) * (b - t);
  for (let nm = 380; nm <= 500; nm += 2) { const [rr, gg, bb] = nmToRGB(nm); g.fillStyle = `rgba(${rr},${gg},${bb},.28)`; g.fillRect(l, Y(nm + 2), r - l, Y(nm) - Y(nm + 2) + .5); }
  g.fillStyle = 'rgba(43,36,64,.12)'; g.fillRect(l, Y(380), r - l, b - Y(380));
  g.strokeStyle = '#242722'; g.lineWidth = 3; g.beginPath(); g.moveTo(l, t); g.lineTo(l, b); g.lineTo(r, b); g.stroke();
  g.fillStyle = '#141414'; g.font = '500 22px "Baloo 2", sans-serif'; g.textAlign = 'right'; g.textBaseline = 'middle';
  for (const nm of [200, 300, 400, 500]) { g.fillText(nm, l - 10, Y(nm)); g.fillRect(l - 6, Y(nm) - 1, 6, 2); }
  g.textAlign = 'center'; g.textBaseline = 'top';
  for (const n of [1, 3, 5, 7, 9, 11]) g.fillText(n, X(n), b + 8);
  g.fillText('double bonds', (l + r) / 2, b + 32);
  g.save(); g.translate(20, (t + b) / 2); g.rotate(-Math.PI / 2); g.fillText('nm', 0, -8); g.restore();
  g.textAlign = 'left'; g.font = '500 20px "Baloo 2", sans-serif'; g.fillStyle = '#4a3f6b'; g.fillText('UV', l + 8, b - 28);
  const pts = [...chartSeen].sort((a, b) => a - b);
  g.strokeStyle = 'rgba(36,39,34,.35)'; g.lineWidth = 2; g.setLineDash([5, 5]); g.beginPath(); pts.forEach((n, i) => i ? g.lineTo(X(n), Y(CHAIN_NM[n])) : g.moveTo(X(n), Y(CHAIN_NM[n]))); g.stroke(); g.setLineDash([]);
  for (const n of pts) {
    g.fillStyle = CHAIN_COL[n] || '#fdfcfa'; g.strokeStyle = '#141414'; g.lineWidth = 3;
    g.beginPath(); g.arc(X(n), Y(CHAIN_NM[n]), n === current ? 11 : 8, 0, TAU); g.fill(); g.stroke();
    if (n === current) { g.strokeStyle = '#774dc7'; g.lineWidth = 4; g.beginPath(); g.arc(X(n), Y(CHAIN_NM[n]), 17, 0, TAU); g.stroke(); }
  }
  c.setAttribute('aria-label', `Chart: ${pts.map(n => n + ' double bonds absorb about ' + CHAIN_NM[n] + ' nanometres').join('; ')}`);
}

// ───────────────────────── layer names (older screens still use them) ─────────────────────────
const LAYERS = ['The colour change', 'Acids and bases', 'Why things have colour', 'The indicator’s highway'];
function setOnion() {}
// older screens end a layer with peel(); in the story it simply leads on to the next step
function peel(layer, question, onGo) {
  if (story.quest) return goTo(QUESTS[story.quest].end);
  if (story.step) return goTo(STEPS[story.step - 1].end);
  return go(onGo);
}
function closePeel() {}

// ───────────────────────── molecule key (refresher) ─────────────────────────
const atomDot = (fill, letter, dark) => `<svg viewBox="0 0 58 30"><circle cx="15" cy="15" r="12" fill="${fill}" stroke="#141414" stroke-width="2.5"/>${letter ? `<text x="15" y="20" text-anchor="middle" font-family="Baloo 2" font-weight="600" font-size="13" fill="${dark ? '#141414' : '#fdfcfa'}">${letter}</text>` : ''}</svg>`;
const KEY_HTML = `<ul class="key">
 <li>${atomDot('#4a5262')}Carbon atom (grey)</li>
 <li>${atomDot('#f4f1ea', '', true)}Hydrogen atom (white)</li>
 <li><svg viewBox="0 0 58 30"><circle cx="12" cy="15" r="10" fill="#e5483f" stroke="#141414" stroke-width="2.5"/><text x="12" y="19.5" text-anchor="middle" font-family="Baloo 2" font-weight="600" font-size="12" fill="#fdfcfa">O</text><circle cx="40" cy="15" r="10" fill="#3f7fe0" stroke="#141414" stroke-width="2.5"/><text x="40" y="19.5" text-anchor="middle" font-family="Baloo 2" font-weight="600" font-size="12" fill="#fdfcfa">N</text></svg><span>Other atoms carry their letter</span></li>
 <li><svg viewBox="0 0 58 30"><rect x="4" y="13" width="50" height="5" rx="2" fill="#ddd6c6" stroke="#141414" stroke-width="2"/></svg><span>Bond: one shared pair of electrons</span></li>
 <li><svg viewBox="0 0 58 30"><rect x="4" y="8" width="50" height="5" rx="2" fill="#ddd6c6" stroke="#141414" stroke-width="2"/><rect x="4" y="18" width="50" height="5" rx="2" fill="#ddd6c6" stroke="#141414" stroke-width="2"/></svg><span>Double bond: two shared pairs</span></li>
 <li><svg viewBox="0 0 58 30"><circle cx="22" cy="15" r="5" fill="#ffd84a" stroke="#141414" stroke-width="2"/><circle cx="36" cy="15" r="5" fill="#ffd84a" stroke="#141414" stroke-width="2"/></svg><span>Yellow dots: electrons</span></li>
 <li><svg viewBox="0 0 58 30"><rect x="4" y="10" width="50" height="11" rx="5" fill="#35dcff" opacity=".8"/></svg><span>Glow: electron highway</span></li>
 <li><svg viewBox="0 0 58 30"><circle cx="15" cy="15" r="10" fill="#fdfcfa" stroke="#141414" stroke-width="2.5"/><path d="M10 15h10M15 10v10" stroke="#141414" stroke-width="3"/><circle cx="42" cy="15" r="10" fill="#fdfcfa" stroke="#141414" stroke-width="2.5"/><path d="M37 15h10" stroke="#141414" stroke-width="3"/></svg><span>Plus or minus: an electric charge</span></li>
</ul>`;
$('#legend').innerHTML = `<button type="button" class="legend-close" aria-label="Close key"><svg viewBox="0 0 24 24" aria-hidden="true"><path d="m6 6 12 12M6 18 18 6"/></svg></button>` + KEY_HTML;
function legendOff() { $('#legend').hidden = true; }
function toggleLegend(btn) {
  const L = $('#legend'); if (!L.hidden) return legendOff();
  L.hidden = false; const r = btn.getBoundingClientRect(), w = L.offsetWidth, h = L.offsetHeight;
  L.style.left = clamp(r.left, 12, innerWidth - w - 12) + 'px';
  L.style.top = (r.bottom + h + 10 <= innerHeight ? r.bottom + 10 : Math.max(12, r.top - h - 10)) + 'px';
  L.querySelector('button').focus();
}
document.addEventListener('keydown', e => { if (e.key === 'Escape' && !$('#legend').hidden) legendOff(); });
$('#legend').addEventListener('click', e => { if (e.target.closest('.legend-close')) legendOff(); });

// ───────────────────────── step engine: every screen can be rebuilt, so Back works ─────────────────────────
const hist = [];
let noExtras = false;
function cancelAll() {
  tweens.length = 0; camTo = null; busy = false; endPick(); legendOff();
  for (const [m, t] of liveTokens) m.group.remove(t); liveTokens.length = 0;
  for (const v of Object.values(views)) { v.setHalos([]); v.override = {}; if (v.glow) v.glow.visible = false; }
  for (const b of [...Object.values(benchBottles), ...Object.values(camBottles)]) b.rotation.z = 0;
  benchBottles.acid.position.set(-2.35, 0, 1.1); benchBottles.base.position.set(2.35, 0, 1.1); placeCamBottles();
  $('#zoomwipe').hidden = true; spectrumHandler = null; benchTap = null; packets.onCatch = null; packets.onParade = null; clearStageActs(); bottlesUsedHere = false;
  closeBwa(); clearPanel(); hideSort();
  try { showLadder(false); showPhBar(false); } catch { /* not built yet during start-up */ }
  benchCab.scale.setScalar(1); benchCab.position.set(5.6, .7, -1.6); if (typeof chunks !== 'undefined') { chunks.visible = false; showBowl(false); jgLiq.scale.y = 1; jgLiq.position.y = 1; } glassLabel.scale.set(2.6, .69, 1);
}
function go(fn) { fn = boundary(fn); crossing = false; hist.push(fn); cancelAll(); track(fn); say(''); renderControls([]); return fn(); }
function back() { if (hist.length < 2) return; hist.pop(); cancelAll(); const fn = hist[hist.length - 1]; track(fn); say(''); renderControls([]); fn(); }
function extraControls() {
  if (noExtras || opening?.isOpen) return [];
  const out = [];
  if (activeMol && activeMol !== coverMol) out.push({ label: 'Key', icon: 'key', quiet: true, always: true, onClick: b => toggleLegend(b) });
  if (hist.length > 1) out.push({ label: 'Back', icon: 'back', quiet: true, small: true, always: true, onClick: back });
  return out;
}
ICON.key = 'M15 7a4 4 0 1 1-3.4 6.1L4 20.7V17h3v-3h3l1.4-1.4A4 4 0 0 1 15 7Zm1 2h.01';
function molOptions(v, { highways = false, pairs = false, notes = false, slosh = false } = {}) {
  v.highwayShown = highways ? 1 : 0; v.pairsShown = pairs ? 1 : 0; v.notes = notes; v.sloshOn = slosh;
}
async function stage(o) {
  if (o.title !== undefined) setTitle(o.title);
  const early = !story.quest && story.step >= 1 && story.step <= 3;
  dressBottles(o.dress || 'lab'); nameBottles({ acid: !early, base: !early });
  mysteryTag.visible = !!o.mystery; benchCab.visible = !!o.cabbage;
  if (o.view === 'bench') {
    hideExtras(); centreGlass(o.glass === undefined ? LIQUID.clear : o.glass);
    showMeter(o.meter || { wheel: false, spectrum: false });
    const cam = benchView({ beam: !!o.beam, lineup: o.lineup || false });
    setSolution(o.solution !== undefined ? o.solution : '');
    setBottles(o.bottles, o.showBottles);
    void cam; // the camera glides in while the screen finishes setting up (nothing left over shows meanwhile)
  } else if (o.view === 'mol') {
    const v = o.mol; resetMol(v, o.form);
    if (o.keepGone) v.hiddenAtoms.clear();
    for (const id of o.hide || []) v.hiddenAtoms.add(id);
    if (o.glass !== undefined) centreGlass(o.glass);
    const hadMeter = !$('#meter').hidden; bottlesShown = !!(o.showBottles ?? (o.bottles && (o.bottles.acid || o.bottles.base)));
    showMeter(o.meter || { wheel: false, spectrum: false });
    if (activeMol === v && !o.recam) { hideExtras(); molOptions(v, o); if (hadMeter !== !$('#meter').hidden) refit(); }
    else molView(v, { highways: !!o.highways, pairs: !!o.pairs, notes: !!o.notes, slosh: !!o.slosh });
    setInset(!!o.inset); setBottles(o.bottles, o.showBottles);
    if (o.halos) v.setHalos(o.halos);
  }
  setSolution(o.solution !== undefined ? o.solution : o.view === 'mol' ? SOLN(o.mol) : '');
}

// zoom: dive into the glass, a circle of molecule-world opens around it, with the magnification
let seenKey = false;
async function zoomDive(mol, opts) {
  busy = true; const g = mainGlass.g.position;
  await setCamera(portraitFit([g.x, 1.2, 3.2], [g.x, 1.0, 0]), [g.x, 1.0, 0], .8);
  const wipe = $('#zoomwipe'), tag = $('#scaletag'), [sx, sy] = project(new THREE.Vector3(g.x, 1.0, 0));
  wipe.hidden = false;
  await tween(.8, t => { wipe.style.clipPath = `circle(${ease(t) * 150}% at ${sx}px ${sy}px)`; tag.style.opacity = clamp(t * 2 - .4, 0, 1); });
  await molView(mol, { cut: true, ...opts });
  await sleep(.35);
  await tween(.6, t => { wipe.style.opacity = 1 - t; tag.style.opacity = 1 - t; });
  wipe.hidden = true; wipe.style.opacity = 1; busy = false;
}
// the inset is a magnifier held over the glass
const lensMark = new THREE.Sprite(new THREE.SpriteMaterial({ map: ringTex, color: '#ffd84a', depthTest: false, transparent: true }));
lensMark.position.set(0, 1.0, 1.0); lensMark.scale.setScalar(.55); lensMark.layers.set(1); scene.add(lensMark); insetCam.layers.enable(1);
function afterInset(on) {
  const h = $('#inset-handle'); h.hidden = !on; $('#inset-label').hidden = !on || !solutionName; if (!on) return; positionInsetLabel();
  const r = $('#inset').getBoundingClientRect(), R = r.width / 2, cx = r.left + R, cy = r.top + R;
  h.style.left = (cx - R * .72 - 11) + 'px'; h.style.top = (cy + R * .72 - 4) + 'px'; h.style.transform = 'rotate(45deg)';
}
addEventListener('resize', () => { if (!$('#inset').hidden) afterInset(true); placeCamBottles(); });

let solutionName = '';
const SOLN = m => m === views.phenol ? 'Phenolphthalein solution' : m === views.methyl ? 'Methyl orange solution' : m === views.thymol ? 'Thymolphthalein solution' : m === views.cyan ? 'Red cabbage juice' : m === views.chain ? 'Test molecule in solution' : '';
const glassLabel = new THREE.Sprite(new THREE.SpriteMaterial({ transparent: true })); glassLabel.scale.set(2.6, .69, 1); glassLabel.position.set(0, .6, 1.05); glassLabel.renderOrder = 6; glasses[0].g.add(glassLabel); glassLabel.visible = false;
function setSolution(name) {
  solutionName = name || '';
  const chip = $('#inset-label'); chip.hidden = !solutionName || $('#inset').hidden; chip.textContent = solutionName;
  if (solutionName) { glassLabel.material.map = labelTexture((g, w, h) => { g.fillStyle = '#fdfcfa'; g.strokeStyle = '#242722'; g.lineWidth = 3; g.beginPath(); g.roundRect(4, 4, w - 8, h - 8, 26); g.fill(); g.stroke(); g.fillStyle = '#141414'; g.font = '600 40px "Baloo 2", sans-serif'; g.textAlign = 'center'; g.textBaseline = 'middle'; g.fillText(solutionName, w / 2, h / 2 + 3); }, 512, 136); glassLabel.material.needsUpdate = true; }
  glassLabel.visible = !!solutionName && !activeMol;
  positionInsetLabel();
}
function positionInsetLabel() {
  const chip = $('#inset-label'); if (chip.hidden) return; const r = $('#inset').getBoundingClientRect();
  chip.style.left = (r.left + r.width / 2) + 'px'; chip.style.top = (r.bottom + 8) + 'px';
}
// the water made when a base takes an H⁺ drifts off and becomes part of the surrounding water
function joinSolution(worldPos) {
  const p = molStage.worldToLocal(worldPos.clone()), w = new THREE.Group(), wMat = SM.water, hMat = SM.waterH;
  w.add(new THREE.Mesh(new THREE.SphereGeometry(.34, 16, 10), wMat));
  for (const s2 of [-1, 1]) { const h = new THREE.Mesh(new THREE.SphereGeometry(.22, 12, 8), hMat); h.position.set(s2 * .4, -.3, 0); w.add(h); }
  const a = Math.atan2(p.y / .62, p.x), r = Math.max(4, Math.hypot(p.x, p.y / .62));
  w.position.copy(p); w.userData = { a, r, sp: .05, z: -3 }; molStage.add(w);
}
// ───────────────────────── lesson state ─────────────────────────
const progress = { checked: false };
let evidence = { items: {} };
let coverMol = null;
function resetMol(v, form) {
  v.hiddenAtoms.clear(); v.override = {}; v.setForm(form);
  for (const id of Object.keys(v.atomObj)) if (v.formData[form].gone.has(id)) v.hiddenAtoms.add(id);
  v.setHalos([]);
}
function centreGlass(colour) {
  glasses.forEach((g, k) => { g.g.visible = k === 0; g.cloth.visible = false; });
  glasses[1].g.position.x = -2.7; glasses[2].g.position.x = 2.7;
  glasses[0].g.position.x = 0; glasses[0].set(colour);
}
function fadeGlass(toHex, dur = 1.2, glass = mainGlass) {
  const from = new THREE.Color(glass.current || LIQUID.clear), to = new THREE.Color(toHex), c = new THREE.Color();
  return tween(dur, t => { c.copy(from).lerp(to, ease(t)); glass.set('#' + c.getHexString()); }).then(() => glass.set(toHex));
}
const next = (label, fn, icon = 'arrow') => ({ label, icon, primary: true, onClick: () => go(fn) });
const act = (label, icon, fn) => ({ label, icon, primary: true, onClick: fn });
// one tap-question pattern: feedback on every tap, a clear Next when solved
function tapQuestion(v, { candidates, correct, wrong, right, hint, onSolved, nextLabel = 'Next' }) {
  const specs = hint ? [{ label: 'Hint', icon: 'hint', onClick: () => { v.setHalos(hint.ids); say(hint.text); } }] : [];
  controls(specs);
  startPick(candidates, id => {
    if (!correct.includes(id)) { v.setHalos([id], '#fdae1c'); say(typeof wrong === 'function' ? wrong(id) : wrong); return; }
    endPick(); v.setHalos(correct, '#7dff9b'); say(right);
    controls([act(nextLabel, 'arrow', onSolved)]);
  });
}

async function showCover() {
  busy = false; cancelAll(); hist.length = 0; hideExtras(); closeBasics();
  story.step = 0; story.quest = null; setLab(false); renderStepper();
  mysteryTag.visible = false; benchCab.visible = false; dressBottles('lab');
  for (const v of Object.values(views)) v.group.visible = false;
  activeMol = null;
  glasses[0].set(LIQUID.pink); glasses[1].set(LIQUID.orange); glasses[2].set(LIQUID.red);
  glasses.forEach(g => { g.cloth.visible = false; g.g.visible = true; });
  glasses[0].g.position.x = 0; glasses[1].g.position.x = -2.7; glasses[2].g.position.x = 2.7;
  lamp.visible = true; screen.visible = false; setBeam(true, LIQUID.pink); beamOut.visible = spot.visible = false;
  setInset(false); controls([]); say(''); setTitle(''); showMeter({ wheel: false, spectrum: false }); setBottles({});
  coverMol.group.visible = true;
  opening.show(true);
  camState.offX = .2; resize();
  { const look = innerWidth <= 800 ? [.6, 2.6, 0] : [.6, 2.3, 0]; camState.pos.set(...portraitFit([.6, 4.4, 17.5], look)); camState.look.set(...look); camTo = null; }
}
function startLesson() {
  evidence = { items: {} }; progress.checked = false; chartSeen.clear(); seenKey = false;
  coverMol.group.visible = false; hist.length = 0;
  sizeSheet(); resize();
  go(saved.last > 1 ? welcomeBack : s1a);
}

// ───────────────────────── story: steps, side quests, progress ─────────────────────────
// One table drives the step bar, progress and side quests. Each step points at its first screen;
// SCREEN maps every screen function to the step or side quest it belongs to.
// Every step finishes on an end card (sum = the one-line takeaway). That card is the only place,
// besides the step bar once the step is done, where side quests are offered.
const STEPS = [
  { t: 'The mystery liquid', sum: 'One liquid, lots of colours. Lemon juice pushes it towards pink, baking soda pushes it back through purple to blue, and it can go back and forth again and again.' },
  { t: 'What’s in the glass?', sum: 'Red cabbage juice is easy to make at home: chop up some red cabbage and soak it in hot water.' },
  { t: 'Acids and bases', sum: 'Acids like lemon juice turn red cabbage juice pink. Bases like baking soda turn it blue. A liquid that changes colour with acids and bases is called a pH indicator.' },
  { t: 'Zoom into the juice', sum: 'Red cabbage juice is full of indicator molecules. Tiny H⁺ pieces clip on and off them: acids add H⁺ and bases pull it off, and the colour changes each time.' },
  { t: 'How acids give and bases grab H⁺', sum: 'Acids give away H⁺. Bases grab H⁺ with a spare pair of electrons.' },
  { t: 'New shape, new colour', sum: 'Each shape soaks up a different colour of light. The pink shape soaks up green and the blue shape soaks up orange, so we see a different colour.' },
  { t: 'Phenolphthalein: clear to pink', early: true, sum: 'In base, phenolphthalein’s roadblock goes flat, its highways join into one, and it turns pink.' },
  { t: 'The pH scale', sum: 'The pH scale says how acidic or basic something is. Low numbers are acids, 7 is neither, and high numbers are bases. Each step means 10 times more or less H⁺.' },
  { t: 'Try it at home', sum: 'Acids turn red cabbage juice pink. Bases turn it blue or green. Neutral things, like water, leave it purple. Make some juice and test things in your kitchen!' }
];
const QUESTS = {
  bonds: { from: 5, t: 'Molecules and bonds', ask: 'How do atoms join up to make molecules?', sum: 'Atoms join by sharing pairs of electrons. Spare pairs are what grab H⁺.' },
  reactions: { from: 5, t: 'Other acid and base reactions', ask: 'What else happens when acids meet bases? Fizz, and more.', sum: 'Acids and bases react in other ways too, like the fizz when baking soda meets an acid.' },
  colour: { from: 6, t: 'How things get their colour', ask: 'Why are carrots orange, leaves green and white things white?', sum: 'Things look coloured because of the light they soak up. What’s left over is the colour you see.' },
  highway: { from: 7, t: 'Why a longer highway', ask: 'Why does a longer highway soak up redder light?', sum: 'A longer highway is like a longer guitar string: a smaller energy jump, so it soaks up redder light.' },
  more: { from: 7, t: 'More indicators', ask: 'Meet more indicators: methyl orange, and all the colours red cabbage can make.', sum: 'Different indicators change in different ways, but it’s always H⁺ reshaping an electron highway.' }
};
const SCREEN = new Map();
const story = { step: 0, quest: null, returnTo: null, oldTitle: '' };
function buildStory() {
  const S = (n, fn, more = []) => { STEPS[n - 1].fn = fn; for (const f of [fn, ...more]) SCREEN.set(f, { step: n }); };
  const Q = (id, fn, more = []) => { QUESTS[id].fn = fn; for (const f of [fn, ...more]) SCREEN.set(f, { quest: id }); };
  S(1, s1a);
  S(2, s2a); S(3, s3a);
  S(4, z4a, [z4b, z4c, z4d]);
  S(5, s5a, [s5b, s5c, s5d, s5e]);
  S(6, s7a, [s7b, s7c]);
  // step 7 still runs the earlier version's screens until it is ported
  S(7, l4a, [l4b, l4c, l4d, l4s1, l4s1b, l4s2, l4s3, l4all, l4done]);
  S(8, s9a, [s9b, s9c, s9d, s9e]);
  S(9, s4a);
  Q('bonds', sq1, [sq2, sq3, sq4, sqEnd, l2i, l2j, l2j2, l2j3]);
  Q('reactions', l2k, [l2l]);
  Q('colour', l3b, [l3b2, l3c, l3d, l3e, l3f, l3g, gq]);
  Q('highway', l3h);
  Q('more', l4m1, [l4m2, l4m3, cab0]);
  STEPS.forEach((s, i) => { if (!s.fn) { s.fn = soon(i + 1); SCREEN.set(s.fn, { step: i + 1 }); } });
  // end cards: step 1 has its own (it answers the child's prediction); built-later steps end on their placeholder
  STEPS.forEach((s, i) => { const n = i + 1; s.end = ({ 1: s1e, 2: s2b, 3: s3e, 4: z4e, 5: s5f, 6: s7d, 8: s9f, 9: s4b })[n] || (s.fn.isSoon ? s.fn : stepEnd(n)); SCREEN.set(s.end, { step: n, end: true }); });
  for (const [id, q] of Object.entries(QUESTS)) { q.end = questEnd(id); SCREEN.set(q.end, { quest: id, end: true }); }
  SCREEN.set(welcomeBack, { step: 0 });
}
// Older screens run on into the next layer. A step or side quest never flows into another one:
// the flow stops at its end card instead, and only the child's own choice crosses over.
let crossing = false;
function goTo(fn) { crossing = true; return go(fn); }
function boundary(fn) {
  const m = SCREEN.get(fn); if (!m || crossing) return fn;
  if (story.quest) return m.quest === story.quest ? fn : QUESTS[story.quest].end;
  if (story.step && (m.quest || (m.step && m.step !== story.step))) return STEPS[story.step - 1].end;
  return fn;
}
// remembered between visits so a child can carry on another day (storage may be unavailable)
const SAVE_KEY = 'indicator-story-v5'; // v5: steps 3 and 4 new, the sort moved to step 9
const saved = (() => {
  try { const o = JSON.parse(localStorage.getItem(SAVE_KEY) || '{}'); return { visited: o.visited || [], done: o.done || [], quests: o.quests || [], questsDone: o.questsDone || [], last: o.last || 0 }; }
  catch { return { visited: [], done: [], quests: [], questsDone: [], last: 0 }; }
})();
function save() { try { localStorage.setItem(SAVE_KEY, JSON.stringify(saved)); } catch { /* fine without it */ } }
function track(fn) {
  const m = SCREEN.get(fn);
  if (m) {
    story.quest = m.quest || null; story.step = m.quest ? QUESTS[m.quest].from : m.step;
    if (story.step && !story.quest && !saved.visited.includes(story.step)) saved.visited.push(story.step);
    if (story.quest && !saved.quests.includes(story.quest)) saved.quests.push(story.quest);
    if (m.end && story.quest && !saved.questsDone.includes(story.quest)) saved.questsDone.push(story.quest);
    if (m.end && !story.quest && story.step && !saved.done.includes(story.step)) saved.done.push(story.step);
    if (story.step && !story.quest) saved.last = story.step;
    save(); setLab(!!story.quest);
  }
  updateHeader(); renderStepper();
}
function setLab(on) {
  const was = document.body.classList.contains('lab');
  document.body.classList.toggle('lab', on); $('#questbar').hidden = !on; setScenePalette(on);
  if (was !== on) requestAnimationFrame(resize);
}
function updateHeader() {
  const q = story.quest && QUESTS[story.quest], s = story.step && STEPS[story.step - 1];
  $('#eyebrow').textContent = q ? `Side quest · from step ${q.from}` : s ? `Step ${story.step} of ${STEPS.length}${s.early ? ' · early version' : ''}` : '';
  $('#title').textContent = q ? q.t : s ? s.t : story.oldTitle;
  $('#where').textContent = q ? `Side quest from step ${q.from}` : s ? `Step ${story.step} · ${s.t}` : '';
  if (q) { $('#quest-k').textContent = `Side quest // from step ${q.from}`; $('#quest-t').textContent = q.t; }
}
const FLASK = `<svg viewBox="0 0 24 24" aria-hidden="true"><path d="M9 3h6M10 3v6l-5.5 9.5A2 2 0 0 0 6.2 21h11.6a2 2 0 0 0 1.7-2.5L14 9V3"/><path d="M7.5 15h9"/></svg>`;
function renderStepper() {
  const out = [], n0 = story.step;
  STEPS.forEach((s, i) => {
    const n = i + 1, here = n === n0;
    const cls = here ? (story.quest ? 'from' : 'now') : saved.done.includes(n) ? 'done' : saved.visited.includes(n) ? 'seen' : '';
    const label = `Step ${n}: ${s.t}${here && !story.quest ? ' (you are here)' : ''}`;
    let br = '';
    Object.entries(QUESTS).filter(([, q]) => q.from === n).forEach(([id, q], k) => {
      const locked = !saved.done.includes(n) && story.quest !== id;
      const st = story.quest === id ? 'here' : saved.questsDone.includes(id) ? 'seen' : locked ? 'locked' : 'open';
      const tip = locked ? `Side quest: ${q.t}. Finish step ${n} to open it.` : `Side quest: ${q.t}`;
      br += `<button type="button" class="br k${k} ${st}" data-quest="${id}" title="${tip}" aria-label="${tip}"${locked ? ' aria-disabled="true"' : ''}><span class="bnode">${FLASK}</span></button>`;
    });
    out.push(`<div class="cell"><button type="button" class="st ${cls}" data-step="${n}" title="${n}. ${s.t}" aria-label="${label}"${here && !story.quest ? ' aria-current="step"' : ''}>${n}</button>${br}</div>`);
    if (n < STEPS.length) out.push(`<span class="ln ${saved.visited.includes(n + 1) ? 'done' : ''}" aria-hidden="true"></span>`);
  });
  $('#stepper').innerHTML = out.join('');
  document.documentElement.style.setProperty('--th', $('#top').offsetHeight + 'px');
  $('#stepper .now, #stepper .here')?.scrollIntoView({ block: 'nearest', inline: 'center' });
}
$('#stepper').addEventListener('click', e => {
  const st = e.target.closest('[data-step]'), br = e.target.closest('[data-quest]');
  if (busy) return;
  if (st) jumpTo(+st.dataset.step); else if (br && br.getAttribute('aria-disabled') !== 'true') enterQuest(br.dataset.quest);
});
function jumpTo(n) { closeBasics(); return goTo(STEPS[n - 1].fn); }
function enterQuest(id) { closeBasics(); return goTo(QUESTS[id].fn); }
// leaving a side quest always lands back on its step's end card, where the choice was made
function exitQuest() { return goTo(STEPS[(QUESTS[story.quest]?.from || 1) - 1].end); }
// the decision point at the end of a step: the takeaway, optional side quests, and the way on
function endCard(n, { lead, bwa } = {}) {
  const s = STEPS[n - 1];
  predictTag('✓ Step complete'); $('#predict').classList.add('done');
  if (lead) { say(lead); sub(s.sum); } else say(s.sum || '');
  const qs = Object.entries(QUESTS).filter(([, q]) => q.from === n);
  extras((bwa ? [].concat(bwa).map(bwaButton).join('') : '') + qs.map(([id, q]) => offer(id, q.ask)).join(''));
  controls(n < STEPS.length ? [act(`On to step ${n + 1}`, 'arrow', () => jumpTo(n + 1))] : [act('Back to the start', 'replay', () => showCover())]);
}
const END_BWA = { 7: 'twoH' };
const END_SCENE = {
  7: () => ({ view: 'mol', mol: views.phenol, form: 'base', highways: true, inset: true, glass: LIQUID.pink })
};
function stepEnd(n) {
  return async function () { stage((END_SCENE[n] || (() => ({ view: 'bench', glass: CABC.purple })))()); endCard(n, { bwa: END_BWA[n] }); };
}
function questEnd(id) {
  const q = QUESTS[id];
  return async function () {
    stage({ view: 'bench', glass: LIQUID.clear, solution: '' });
    predictTag('✓ Side quest complete'); $('#predict').classList.add('done');
    say(q.sum);
    controls([act(`Back to step ${q.from}`, 'back', exitQuest)]);
  };
}
$('#quest-exit').addEventListener('click', () => { if (!busy) exitQuest(); });
// a side-quest offer card and "But what about…" buttons live in the panel's extra slot
function extras(html) { $('#extra').innerHTML = html; }
const offer = (id, prompt) => { const done = saved.questsDone.includes(id); return `<div class="offer"><div class="ic">${FLASK}</div><span class="k">Side quest · ${done ? 'done ✓' : 'optional'}</span><b>${prompt}</b>
  <button type="button" class="ml-control ml-control--quest go-quest" data-quest="${id}">${FLASK}<span class="ml-button-label">${done ? 'Go again' : 'Go to the virtual lab'}</span></button></div>`; };
const BWA = {
  twoH: { q: 'Why could only two pieces come off the red cabbage molecule?', a: 'Those two oxygens sit at the ends of the molecule’s electron highway. When their H⁺ leaves, the electrons left behind can spread along the whole highway, so letting go is easy. The other O–H groups are joined where the electrons can’t spread as far, so their H⁺ holds on tighter.' },
  look: { q: 'Can you tell pH just by looking at any coloured liquid?', a: 'Nope! Liquids are red, blue or yellow for lots of reasons, like food colouring or fruit juice. An indicator is special because its colour changes when you add an acid or a base.' },
  hplus: { q: 'Why do molecules sometimes give up H⁺ and sometimes give up electrons?', a: 'Giving up H⁺ means passing a proton along. That’s what acids, bases and pH are about. Giving up or sharing electrons is about bonding: how atoms link together or carry charge. Which one a molecule does depends on what it holds loosely.' },
  gas: { q: 'Why are most gases colourless, and when are they not?', a: 'Nitrogen, oxygen and carbon dioxide don’t absorb any visible light, so light goes straight through. A few gases do: nitrogen dioxide is brownish red and chlorine is greenish yellow.' },
  water: { q: 'What if a base goes into plain water, with no acid around?', a: 'It takes an H⁺ from a water molecule instead! Water can give H⁺ away as well as take it. The water molecule that loses its H⁺ becomes hydroxide, OH⁻. So acids in water make extra H₃O⁺, and bases in water make extra OH⁻. Even pure water does this a tiny bit to itself, making equal amounts of both, which is why it’s neutral.' },
  seven: { q: 'Why don’t all indicators change at pH 7?', a: 'Each indicator molecule gives up its H⁺ more or less easily, so each one changes over its own range. Mix several and you get a universal indicator, with a rainbow across the whole scale.' }
};
const bwaButton = id => `<button type="button" class="bwa" data-bwa="${id}"><b>But what about…</b> ${BWA[id].q}</button>`;
let bwaFrom = null;
function openBwa(id, from) {
  bwaFrom = from || document.activeElement; $('#bwa-q').textContent = BWA[id].q; $('#bwa-a').textContent = BWA[id].a;
  $('#bwa').hidden = false; $('#bwa-close').focus();
}
function closeBwa() { if ($('#bwa').hidden) return; $('#bwa').hidden = true; bwaFrom?.focus?.({ preventScroll: true }); bwaFrom = null; }
$('#bwa-close').addEventListener('click', closeBwa);
$('#bwa').addEventListener('click', e => { if (e.target === $('#bwa')) closeBwa(); });
$('#bwa').addEventListener('keydown', e => { if (e.key === 'Tab') { e.preventDefault(); $('#bwa-close').focus(); } });
$('#explain').addEventListener('click', e => {
  const b = e.target.closest('[data-bwa]'), q = e.target.closest('.go-quest'), basic = e.target.closest('[data-basic]');
  if (b) openBwa(b.dataset.bwa, b); else if (q && !busy) enterQuest(q.dataset.quest); else if (basic) openBasics(basic.dataset.basic);
});
// Basics: short primers a child can open any time, plus the symbols key
const FIG = {
  atoms: `<svg class="fig" viewBox="0 0 300 170" aria-hidden="true"><g fill="none" stroke="#2c4566" stroke-width="1.5"><ellipse cx="150" cy="85" rx="120" ry="58"/><ellipse cx="150" cy="85" rx="70" ry="36"/></g>
    <g stroke="#040b16" stroke-width="2"><circle cx="142" cy="80" r="11" fill="#e5483f"/><circle cx="158" cy="80" r="11" fill="#8a96a8"/><circle cx="150" cy="93" r="11" fill="#e5483f"/><circle cx="135" cy="94" r="11" fill="#8a96a8"/><circle cx="165" cy="94" r="11" fill="#e5483f"/><circle cx="150" cy="69" r="11" fill="#8a96a8"/></g>
    <g fill="#fdfcfa" font-family="Baloo 2" font-size="12" font-weight="700" text-anchor="middle"><text x="142" y="84">+</text><text x="150" y="97">+</text><text x="165" y="98">+</text></g>
    <g fill="#ffd84a" stroke="#040b16" stroke-width="2"><circle cx="80" cy="85" r="7"/><circle cx="220" cy="85" r="7"/><circle cx="150" cy="27" r="7"/><circle cx="150" cy="143" r="7"/><circle cx="180" cy="60" r="7"/><circle cx="120" cy="110" r="7"/></g></svg>`,
  molecules: `<svg class="fig" viewBox="0 0 300 160" aria-hidden="true"><g stroke="#040b16" stroke-width="2"><path d="M150 70 95 115M150 70l55 45" stroke="#ddd6c6" stroke-width="9" stroke-linecap="round"/>
    <circle cx="150" cy="70" r="30" fill="#e5483f"/><circle cx="95" cy="115" r="19" fill="#f4f1ea"/><circle cx="205" cy="115" r="19" fill="#f4f1ea"/></g>
    <text x="150" y="79" text-anchor="middle" font-family="Baloo 2" font-size="24" font-weight="700" fill="#fdfcfa">O</text>
    <g fill="#ffd84a" stroke="#040b16" stroke-width="2"><circle cx="118" cy="88" r="5"/><circle cx="127" cy="98" r="5"/><circle cx="173" cy="98" r="5"/><circle cx="182" cy="88" r="5"/><circle cx="140" cy="31" r="5"/><circle cx="160" cy="31" r="5"/></g></svg>`,
  hplus: `<svg class="fig" viewBox="0 0 300 140" aria-hidden="true"><circle cx="70" cy="70" r="46" fill="none" stroke="#2c4566" stroke-width="1.5"/>
    <circle cx="70" cy="70" r="13" fill="#e5483f" stroke="#040b16" stroke-width="2"/><text x="70" y="75" text-anchor="middle" font-family="Baloo 2" font-size="15" font-weight="700" fill="#fdfcfa">+</text>
    <circle cx="116" cy="70" r="7" fill="#ffd84a" stroke="#040b16" stroke-width="2"/>
    <path d="M140 70h40m-10-9 10 9-10 9" fill="none" stroke="#9fb2c9" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"/>
    <circle cx="232" cy="70" r="13" fill="#e5483f" stroke="#040b16" stroke-width="2"/><text x="232" y="75" text-anchor="middle" font-family="Baloo 2" font-size="15" font-weight="700" fill="#fdfcfa">+</text>
    <text x="70" y="134" text-anchor="middle" font-family="Baloo 2" font-size="15" fill="#9fb2c9">hydrogen atom</text><text x="232" y="134" text-anchor="middle" font-family="Baloo 2" font-size="15" fill="#9fb2c9">H⁺: just a proton</text></svg>`
};
const BASICS = [
  { id: 'atoms', tab: 'Atoms', h: 'Atoms, protons and electrons', p: ['Everything is made of tiny atoms. In the middle are protons, with a plus charge, and usually neutrons. Much lighter electrons, with a minus charge, move around the outside.', 'The number of protons decides which element an atom is. Moving electrons or H⁺ around changes an atom’s charge and how it behaves.'] },
  { id: 'molecules', tab: 'Molecules', h: 'How molecules form', p: ['When atoms join, they make a molecule. They hold together by sharing pairs of electrons. Each shared pair is a bond, and the bonds hold the molecule in its 3D shape.', 'This is water: one oxygen sharing a pair with each of two hydrogens. The oxygen also keeps two spare pairs of its own.'] },
  { id: 'hplus', tab: 'H⁺', h: 'What is H⁺ anyway?', p: ['A hydrogen atom is just one proton and one electron. Take the electron away and what’s left is H⁺: a single proton with a plus charge.', 'Acids give H⁺ away. Bases grab it. That swap is what this whole story is about.'] },
  { id: 'symbols', tab: 'Symbols', h: 'What the symbols mean', key: true }
];
let basicsFrom = null;
function openBasics(id = 'atoms') {
  const B = $('#basics'); if (B.hidden) basicsFrom = document.activeElement;
  B.querySelector('.btabs').innerHTML = BASICS.map(b => `<button type="button" class="btab" role="tab" data-b="${b.id}" aria-selected="${b.id === id}">${b.tab}</button>`).join('');
  const b = BASICS.find(x => x.id === id) || BASICS[0];
  $('#basics-body').innerHTML = `<h3>${b.h}</h3>` + (b.key ? KEY_HTML : (FIG[b.id] || '') + b.p.map(t => `<p>${t}</p>`).join(''));
  B.hidden = false; $('#basics-btn').setAttribute('aria-expanded', 'true');
  B.querySelector(`[data-b="${b.id}"]`).focus({ preventScroll: true });
}
function closeBasics() {
  const B = $('#basics'); if (B.hidden) return; B.hidden = true; $('#basics-btn').setAttribute('aria-expanded', 'false');
  if (basicsFrom && document.contains(basicsFrom)) basicsFrom.focus({ preventScroll: true }); basicsFrom = null;
}
$('#basics-btn').addEventListener('click', () => $('#basics').hidden ? openBasics() : closeBasics());
$('#basics-close').addEventListener('click', closeBasics);
$('#basics').addEventListener('click', e => { const t = e.target.closest('[data-b]'); if (t) openBasics(t.dataset.b); });
document.addEventListener('keydown', e => { if (e.key !== 'Escape') return; if (!$('#bwa').hidden) closeBwa(); else if (!$('#basics').hidden) closeBasics(); });
// phones: the text panel is a bottom sheet; drag its handle to see more of the scene
let sheetFrac = .44, sheetNeed = 0;
function sizeSheet() {
  const base = clamp(sheetFrac, .22, .74) * innerHeight, px = Math.max(base, Math.min(sheetNeed, .6 * innerHeight));
  document.documentElement.style.setProperty('--sh', NARROW() ? Math.round(px) + 'px' : '0px');
}
// grow the sheet so the answers and buttons fit without scrolling
function fitSheet() {
  if (!NARROW() || document.body.classList.contains('question-cover-open')) return;
  const el = $('#explain'), h0 = el.offsetHeight; el.style.height = 'auto'; const need = el.scrollHeight + 2; el.style.height = '';
  if (Math.abs(need - sheetNeed) < 4) return; sheetNeed = need; sizeSheet();
  if (el.offsetHeight !== h0) { resize(); if (packets.on) placePalette(); refit(.35); }
}
{ let raf = 0; new MutationObserver(() => { cancelAnimationFrame(raf); raf = requestAnimationFrame(fitSheet); }).observe($('#explain'), { childList: true, subtree: true, characterData: true }); }
{
  const grip = $('#grip'); let drag = null;
  grip.addEventListener('pointerdown', e => { drag = { y: e.clientY, f: sheetFrac, moved: false }; grip.setPointerCapture(e.pointerId); });
  grip.addEventListener('pointermove', e => {
    if (!drag) return; const dy = e.clientY - drag.y; if (Math.abs(dy) > 4) drag.moved = true;
    if (drag.moved) { sheetFrac = clamp(drag.f - dy / innerHeight, .22, .74); sheetNeed = 0; sizeSheet(); resize(); }
  });
  grip.addEventListener('pointerup', () => { if (drag && !drag.moved) { sheetFrac = sheetFrac > .34 ? .26 : .44; sheetNeed = 0; sizeSheet(); resize(); } if (drag) refit(.3); drag = null; });
  grip.addEventListener('pointercancel', () => { drag = null; });
}
// steps not built yet in this preview
function soon(n) {
  const f = async function () {
    stage({ view: 'bench', glass: CABC.purple, dress: 'kitchen', showBottles: false, solution: '' });
    say(`Step ${n} isn’t built yet in this preview.`);
    sub('Jump to another step with the step bar at the top.');
    controls(n < STEPS.length ? [act(`On to step ${n + 1}`, 'arrow', () => jumpTo(n + 1))] : []);
  };
  f.isSoon = true; return f;
}
async function welcomeBack() {
  const n = clamp(saved.last, 1, STEPS.length);
  stage({ view: 'bench', glass: CABC.purple, dress: 'kitchen', mystery: true, showBottles: true, solution: '' });
  say(`Welcome back! Last time you got to step ${n}, “${STEPS[n - 1].t}”.`);
  controls([{ label: 'Start from step 1', icon: 'replay', onClick: () => goTo(s1a) }, act(`Carry on from step ${n}`, 'arrow', () => jumpTo(n))]);
}

// ═════ Step 1: the mystery liquid ═════
// Red cabbage juice, though the child doesn't know that yet: the cabbage on the bench is hidden.
// Explore first, drop by drop: each tap moves the colour one notch. Lemon juice can only make it so pink,
// baking soda only so blue, and baking soda passes back through purple (with a fizz) on the way.
// One prediction, once there's a pattern to reason from: the first time the colour heads back towards purple.
const CABC = { purple: '#55288c', pink: '#c8145e', blue: '#1c55c4' };
const NOTCH = ['#b80f4c', CABC.pink, '#8a2384', CABC.purple, '#3a3aa6', CABC.blue, '#1d7f92'];
const guessLine = (opts, v) => { const o = opts.find(x => x.value === v); return o ? `Your guess: <b>${o.label.toLowerCase()}</b>` : ''; };
const s1 = { lvl: 3, seen: new Set([3]), p: null, dir: 0, told: false };
const S1_BACK = { soda: [{ value: 'stop', label: 'It goes back to purple, then stops changing' }, { value: 'on', label: 'It goes back to purple, then turns a new colour' }, { value: 'same', label: 'It goes pinker again' }],
  lemon: [{ value: 'stop', label: 'It goes back to purple, then stops changing' }, { value: 'on', label: 'It goes back to purple, then turns a new colour' }, { value: 'same', label: 'It goes bluer again' }] };
function showStrip() {
  // where the colour is: lemon juice pushes left, baking soda pushes right; a box fills in once you've seen that colour
  const el = $('#phbar'); el.hidden = false; el.classList.add('strip');
  el.innerHTML = `<div class="phcells s7" aria-label="How far the colour has moved">${NOTCH.map((c, i) => `<span class="phc${s1.seen.has(i) ? ' on' : ''}${i === s1.lvl ? ' here' : ''}${i === 3 ? ' mid' : ''}" style="--c:${c}"></span>`).join('')}</div>
    <div class="phends" aria-hidden="true"><span>← lemon juice</span><span>where it started</span><span>baking soda →</span></div>`;
}
// a fizz of bubbles rising in a glass (baking soda meeting an acid makes carbon dioxide gas)
async function fizzUp(glass = mainGlass, n = 16) {
  const g = glass.g, s = g.scale.x, ms = [];
  for (let i = 0; i < n; i++) {
    const m = new THREE.Sprite(new THREE.SpriteMaterial({ map: bubbleTex, transparent: true, depthWrite: false })); m.renderOrder = 7;
    m.scale.setScalar((.1 + Math.random() * .12) * s); m.userData = { x: (Math.random() - .5) * 1.4 * s, z: .3 + Math.random() * .5, d: Math.random() * .5 };
    bench.add(m); ms.push(m);
  }
  await tween(1.6, t => ms.forEach(m => { const k = clamp((t * 1.6 - m.userData.d), 0, 1); m.visible = k > 0 && k < 1; m.position.set(g.position.x + m.userData.x, (.3 + k * 1.5) * s, m.userData.z); }));
  ms.forEach(m => bench.remove(m));
}
async function s1a() {
  Object.assign(s1, { lvl: 3, seen: new Set([3]), p: null, dir: 0, told: false, asking: false });
  let done = false;
  const opts = () => S1_BACK[s1.dir < 0 ? 'lemon' : 'soda'];
  const arm = () => {
    setBottles({ acid: () => add(-1), base: () => add(1) });
    const both = [...s1.seen].some(i => i < 3) && [...s1.seen].some(i => i > 3);
    controls(both && s1.p ? [act('I’ve seen enough', 'check', () => go(s1e))] : []);
  };
  const add = async d => {
    if (busy || s1.asking) return;
    const from = s1.lvl, to = clamp(from + d, 0, 6);
    setBottles({}, true); controls([]); sub(''); if (s1.told || !s1.p) { $('#choices').innerHTML = ''; }
    const fizzy = d > 0 && from < 3;
    await Promise.all([addToGlass(d < 0 ? 'acid' : 'base', NOTCH[to]), fizzy ? sleep(.9).then(() => fizzUp()) : null]);
    s1.lvl = to; s1.seen.add(to); showStrip();
    // the first time it heads back towards purple: predict what happens if you keep going
    if (!s1.p && from !== 3 && Math.sign(3 - from) === d) {
      s1.dir = d; s1.asking = true; busy = false;
      return predict({ tag: 'Predict', lead: (fizzy ? 'Fizz! ' : '') + (d > 0 ? 'A little less pink.' : 'A little less blue.'),
        q: `What will happen if we keep adding ${d > 0 ? 'baking soda' : 'lemon juice'}?`, options: opts(), onPick: v => {
          s1.p = v; s1.asking = false; say(`Let’s find out. Keep adding ${d > 0 ? 'baking soda' : 'lemon juice'}.`); sub(guessLine(opts(), v)); arm();
        } });
    }
    let t;
    if (from === to) t = d < 0 ? 'Nothing more happened: that’s as pink as lemon juice can make it. Try the other bottle.' : 'Nothing more happened: that’s as blue as baking soda can make it. Try the other bottle.';
    else if (to === 3) t = (fizzy ? 'Fizz! ' : '') + 'Back to purple, just like it started!';
    else if (s1.p && !s1.told && Math.sign(to - 3) === s1.dir) {
      s1.told = true; showPrediction(opts(), s1.p, 'on');
      t = { on: 'You called it! It went back to purple, then kept going to a new colour.', stop: 'It didn’t stop at purple: it kept going to a new colour!', same: `Not ${s1.dir > 0 ? 'pinker' : 'bluer'}: it went past purple to a new colour!` }[s1.p];
    } else if (to < 3) t = (fizzy ? 'Fizz! ' : '') + (d > 0 ? 'Less pink.' : ['Even pinker!', 'Pinker!', 'It’s changing colour: a little pink!'][to]);
    else t = d < 0 ? 'Less blue.' : ['', '', '', '', 'It’s changing colour: a little blue!', 'Bluer!', 'Blue-green!'][to];
    if (s1.p && !s1.told && to !== 3 && from !== to) t += ` Keep adding ${s1.dir > 0 ? 'baking soda' : 'lemon juice'}.`;
    say(t); arm();
    if (s1.told && !done && [...s1.seen].some(i => i < 3) && [...s1.seen].some(i => i > 3)) { done = true; sub('Switch it back and forth as much as you like.'); }
  };
  await stage({ view: 'bench', glass: NOTCH[3], dress: 'kitchen', mystery: true, showBottles: true, solution: '' });
  showStrip();
  say('Here’s a glass of mystery liquid. What does it do? Tap a bottle to add a few drops.');
  arm();
}
async function s1e() {
  await stage({ view: 'bench', glass: NOTCH[s1.lvl] || CABC.purple, dress: 'kitchen', mystery: true, showBottles: true, solution: '' });
  showStrip();
  endCard(1);
}

// ═════ Step 2: what's in the glass? ═════
// Make the juice: chop a red cabbage, add hot water, watch the purple come out. It matches the mystery liquid.
const jg = mainGlass; // the glass the juice is made in
const jgLiq = jg.g.children.find(m => m.geometry?.parameters?.height === 1.7);
const chunks = new THREE.Group(); bench.add(chunks); chunks.visible = false;
for (let i = 0; i < 9; i++) { const m = outline(new THREE.Mesh(new THREE.BoxGeometry(.32, .14, .26), toon(i % 2 ? '#9a56b4' : '#6d3487')), 1.08); m.rotation.set(Math.random(), Math.random() * 3, Math.random()); chunks.add(m); }
// artwork for the cabbage and the bowl of chopped cabbage, when the picture has been supplied
const cabArt = artCutout('cabbage', 1.75, benchCab), bowlArt = artCutout('bowl', 1.5, bench);
if (cabArt) { cabArt.position.y = -.72; benchCab.children.forEach(m => { if (m !== cabArt) m.visible = false; }); }
if (bowlArt) bowlArt.visible = false;
// the lamp picture replaces the drawn lamp; its lens sits where the light beam starts
{ const art = artCutout('lamp', 1.5, lamp); if (art) { art.position.set(.1, 0, .2); lamp.children.forEach(m => { if (m !== art) m.visible = false; }); } }
// shelf artwork: any supplied picture replaces the drawn shelf bottles
{
  const shelf = [['beaker', 1.55, -4.7], ['flask', 1.85, -2.6], ['tubes', 1.55, -.3]].map(([look, h, x]) => { const m = artCutout(look, h, shelfGroup); if (m) m.position.set(x + 5.5, 0, .05); return m; });
  if (shelf.some(Boolean)) shelfProps.forEach(m => { m.visible = false; });
}
function showBowl(on, k = 1) {
  if (!bowlArt) return; bowlArt.visible = on; bowlArt.position.set(benchCab.position.x, 0, benchCab.position.z + .2);
  const t = bowlArt.material.map.userData; bowlArt.scale.set(1.5 * t.aspect * k, 1.5 * k, 1);
}
function placeChunks(k = 1) {
  // k: 0 = on the cabbage, 1 = settled at the bottom of the new glass
  const x = jg.g.position.x;
  chunks.children.forEach((m, i) => { const a = i * 2.4, r = .25 + (i % 3) * .18; const sx = benchCab.position.x - .3, sy = 1.2;
    m.position.set(lerp(sx + Math.cos(a) * .3, x + Math.cos(a) * r, k), lerp(sy, .24 + (i % 2) * .12, k) + Math.sin(k * Math.PI) * 1.2, lerp(-.6, Math.sin(a) * r, k)); });
}
async function s2a() {
  // one glass: the child makes the juice in it, then finds out it's the mystery liquid
  const steps = { chop: false };
  const st = stage({ view: 'bench', glass: null, dress: 'kitchen', showBottles: false, solution: '', cabbage: true });
  jg.g.position.x = -.9; benchCab.position.set(2.6, .7, -.4); setBottles({}, false);
  await st;
  say('So what is the mystery liquid? Let’s make some ourselves. Tap the red cabbage to chop it up.');
  const chop = async () => {
    if (busy || steps.chop) return; steps.chop = true; busy = true; benchTap = null; controls([]);
    if (bowlArt) {
      await tween(.35, t => benchCab.scale.setScalar(1 - ease(t))); benchCab.visible = false;
      await tween(.35, t => showBowl(true, .01 + ease(t)));
    } else await tween(.5, t => benchCab.scale.setScalar(1 - .45 * ease(t)));
    chunks.visible = true; placeChunks(0);
    await tween(.9, t => placeChunks(ease(t)));
    busy = false; say('Chop, chop! Now pour in some hot water.');
    tapOnce({ kind: 'button', label: 'Pour in hot water', icon: 'acid', rect: () => above(screenRect(jg.g)), onTap: water });
  };
  const water = async () => {
    if (busy) return; busy = true; controls([]);
    jg.set(LIQUID.clear); const liq = jgLiq;
    if (liq) { await tween(.8, t => { liq.scale.y = .05 + .95 * ease(t); liq.position.y = .1 + .9 * ease(t); }); }
    busy = false; soak();
  };
  const soak = async () => {
    busy = true; say('Now it soaks for a while. The colour is coming out of the cabbage…');
    const bar = stageAct({ kind: 'progress', label: 'Soaking…', rect: () => below(screenRect(jg.g)) });
    await Promise.all([fadeGlass(CABC.purple, 3.2, jg), tween(3.2, k => bar.set(k))]); bar.remove(); busy = false;
    say('Purple! Does this colour look familiar?');
    controls([act('What is the mystery liquid?', 'question', reveal)]);
  };
  const reveal = async () => {
    busy = true; controls([]); say('Here’s the mystery liquid from step 1…');
    const mg = glasses[1], x0 = jg.g.position.x, b0 = benchCab.position.x; mg.set(CABC.purple); mg.g.position.x = -7; mg.g.visible = true;
    await tween(1, t => { const k = ease(t); mg.g.position.x = lerp(-7, REVEAL_X.mystery, k); jg.g.position.x = lerp(x0, REVEAL_X.juice, k);
      benchCab.position.x = lerp(b0, REVEAL_X.bowl, k); if (bowlArt) bowlArt.position.x = benchCab.position.x; placeChunks(1); });
    mysteryLabel();
    setSolution('Red cabbage juice');
    await tween(.5, t => { const k = ease(t); glassLabel.scale.set(2.6 * k, .69 * k, 1); });
    busy = false; go(s2b);
  };
  tapOnce({ label: 'Chop the red cabbage', chip: 'Chop', icon: 'leaf', rect: () => screenRect(benchCab), onTap: chop });
}
// where the two glasses stand once the mystery liquid joins the juice you made
const REVEAL_X = { mystery: -1.95, juice: .45, bowl: 2.95 };
const mysteryLabel = () => stageAct({ kind: 'tag', label: 'Mystery liquid', rect: () => below(screenRect(glasses[1].g), 20) });
async function s2b() {
  const st = stage({ view: 'bench', glass: CABC.purple, dress: 'kitchen', showBottles: false, solution: 'Red cabbage juice', cabbage: true });
  jg.g.position.x = REVEAL_X.juice; benchCab.position.set(REVEAL_X.bowl, .7, -.4); benchCab.scale.setScalar(.55); chunks.visible = true; placeChunks(1);
  if (bowlArt) { benchCab.visible = false; showBowl(true); }
  await st;
  const mg = glasses[1]; mg.set(CABC.purple); mg.g.position.x = REVEAL_X.mystery; mg.g.visible = true; mysteryLabel();
  endCard(2, { lead: 'Same purple! The mystery liquid was red cabbage juice all along.' });
}

// ═════ Step 3: acids and bases ═════
// Give the two bottles from step 1 their names: lemon juice is an acid, baking soda is a base.
const nameTag = (kind, text) => stageAct({ kind: 'tag', label: text, rect: () => above(screenRect(benchBottles[kind].userData.body), 26) });
async function s3a() {
  await stage({ view: 'bench', glass: CABC.purple, dress: 'kitchen', showBottles: true, solution: 'Red cabbage juice' });
  say('Remember step 1? Lemon juice turned the juice pink and baking soda turned it blue. Scientists have names for these two. Tap the lemon juice.');
  const base = async () => {
    say('Baking soda pushes it back…');
    await addToGlass('base', CABC.blue); nameTag('base', 'Base'); nameBottles({ base: true });
    say('Baking soda is a <b>base</b>. Bases turn red cabbage juice blue.');
    controls([next('Next', s3e)]);
  };
  const acid = async () => {
    say('A few drops of lemon juice…');
    await addToGlass('acid', CABC.pink); nameTag('acid', 'Acid'); nameBottles({ acid: true });
    say('Lemon juice is an <b>acid</b>. Acids turn red cabbage juice pink. Now tap the baking soda.');
    setBottles({ base }, true);
  };
  setBottles({ acid }, true);
}
async function s3e() {
  await stage({ view: 'bench', glass: CABC.blue, dress: 'kitchen', showBottles: true, solution: 'Red cabbage juice' });
  nameTag('acid', 'Acid'); nameTag('base', 'Base'); nameBottles({ acid: true, base: true });
  endCard(3, { lead: 'Now both bottles have names!', bwa: 'look' });
}

// ═════ Step 9: try it at home (sorting kitchen things) ═════
// Predict first by sorting, then test every item with red cabbage juice.
const I4 = (body) => `<svg viewBox="0 0 40 40" aria-hidden="true" stroke="#040b16" stroke-width="1.5" stroke-linejoin="round" stroke-linecap="round">${body}</svg>`;
const SORT_ITEMS = [
  { id: 'lemon', name: 'Lemon juice', truth: 'acid', hex: '#d01a5e', ic: I4('<ellipse cx="20" cy="21" rx="13" ry="10" fill="#f3cf1c"/><path d="M33 21l3-1M7 21l-3 1" fill="none" stroke="#f3cf1c" stroke-width="2.5"/><path d="M14 18q6-4 12 0" fill="none" stroke="#c99b06"/>') },
  { id: 'vinegar', name: 'Vinegar', truth: 'acid', hex: '#c8145e', ic: I4('<path d="M16 6h8v5l3 5v18a2 2 0 0 1-2 2H15a2 2 0 0 1-2-2V16l3-5Z" fill="#d9c58e"/><rect x="15" y="20" width="10" height="8" rx="1.5" fill="#fdfcfa"/><rect x="16" y="3" width="8" height="4" rx="1" fill="#7a4a2a"/>') },
  { id: 'fizzy', name: 'Fizzy drink', truth: 'acid', hex: '#a3287a', ic: I4('<path d="M12 9h16l-1 25a2 2 0 0 1-2 2H15a2 2 0 0 1-2-2Z" fill="#e0322b"/><path d="M13 9l1-3h12l1 3" fill="#c9ced6"/><g fill="none" stroke="#fdfcfa"><circle cx="18" cy="20" r="1.6"/><circle cx="23" cy="25" r="1.2"/><circle cx="19" cy="29" r="1"/></g>') },
  { id: 'water', name: 'Tap water', truth: 'neutral', hex: CABC.purple, ic: I4('<path d="M20 5s-10 12-10 19a10 10 0 0 0 20 0C30 17 20 5 20 5Z" fill="#6fb7e8"/><path d="M15 25a5 5 0 0 0 4 5" fill="none" stroke="#fdfcfa"/>') },
  { id: 'soda', name: 'Baking soda', truth: 'base', hex: CABC.blue, ic: I4('<path d="M9 13l11-6 11 6v19l-11 5-11-5Z" fill="#fdfcfa"/><path d="M9 13l11 5 11-5M20 18v19" fill="none"/><path d="M11 22l7 3.2v5L11 27Z" fill="#e0322b" stroke="none"/>') },
  { id: 'soap', name: 'Soap', truth: 'base', hex: '#20806a', ic: I4('<path d="M13 16h14v18a2 2 0 0 1-2 2H15a2 2 0 0 1-2-2Z" fill="#6ad1b0"/><path d="M18 16v-5h4v5M22 11h7v3" fill="#c9ced6"/><path d="M16 22h8" fill="none" stroke="#fdfcfa"/>') },
  { id: 'egg', name: 'Egg white', truth: 'base', hex: '#2a78a8', ic: I4('<path d="M20 5c-7 0-11 11-11 18a11 11 0 0 0 22 0C31 16 27 5 20 5Z" fill="#fdfcfa"/><path d="M14 23a6 6 0 0 0 4 6" fill="none" stroke="#c9ced6"/>') }
];
SORT_ITEMS.push(
  { id: 'coffee', name: 'Black coffee', truth: 'acid', hex: '#7c2a8e', ic: I4('<path d="M9 13h18v13a6 6 0 0 1-6 6h-6a6 6 0 0 1-6-6Z" fill="#fdfcfa"/><path d="M27 16h3a3 3 0 0 1 0 6h-3" fill="none"/><ellipse cx="18" cy="13.6" rx="8.2" ry="1.8" fill="#4a2c1a"/><path d="M14 9c0-2 2-2 2-4M20 9c0-2 2-2 2-4" fill="none" stroke="#9fb2c9"/>') },
  { id: 'salt', name: 'Salt water', truth: 'neutral', hex: CABC.purple, ic: I4('<path d="M10 7h20l-2 27a2 2 0 0 1-2 2H14a2 2 0 0 1-2-2Z" fill="#e8f4fb"/><path d="M11.1 18h17.8l-1.3 16a2 2 0 0 1-2 2H14.4a2 2 0 0 1-2-2Z" fill="#9fd0ee"/><g fill="#fdfcfa" stroke-width="1"><rect x="15.5" y="27" width="3" height="3"/><rect x="21" y="30" width="3" height="3"/><rect x="23" y="23.5" width="2.6" height="2.6"/></g>') },
  { id: 'magnesia', name: 'Milk of magnesia', truth: 'base', hex: '#1f8f86', ic: I4('<path d="M15 6h10v5l3 4v19a2 2 0 0 1-2 2H14a2 2 0 0 1-2-2V15l3-4Z" fill="#3f7fd6"/><rect x="14.5" y="2.5" width="11" height="4.5" rx="1" fill="#fdfcfa"/><rect x="14.5" y="19" width="11" height="10" rx="1.5" fill="#fdfcfa"/><path d="M17 24h6" fill="none" stroke="#3f7fd6"/>') }
);
// cards you're not sure about just stay in the tray
const BINS = [{ id: 'acid', label: 'Acid' }, { id: 'neutral', label: 'Neutral' }, { id: 'base', label: 'Base' }];
const s4 = { place: {} };
function cardHTML(it, extra = '') { return `<button type="button" class="sc" data-item="${it.id}" aria-pressed="false">${it.ic}<span>${it.name}</span>${extra}</button>`; }
function showSort(html) {
  const el = $('#sort'); el.innerHTML = html; el.hidden = false;
  if (NARROW() && sheetFrac > .36) { s4.sheet = sheetFrac; sheetFrac = .34; sizeSheet(); resize(); }
}
function hideSort() {
  $('#sort').hidden = true; $('#sort').innerHTML = '';
  if (s4.sheet) { sheetFrac = s4.sheet; s4.sheet = null; sizeSheet(); resize(); }
}
async function s4a() {
  s4.place = {};
  stage({ view: 'bench', glass: CABC.purple, dress: 'kitchen', showBottles: false, solution: 'Red cabbage juice' });
  predictTag('Predict first');
  say('Lemon juice is an acid and baking soda is a base. What about these? Sort them into acid, neutral or base.');
  sub('Drag a card into a box, or tap a card and then a box. Not sure? Just leave it where it is.');
  showSort(`<div class="tray" data-bin="tray" aria-label="Cards to sort">${shuffle(SORT_ITEMS).map(it => cardHTML(it)).join('')}</div>
    <div class="bins">${BINS.map(b => `<section class="bin" data-bin="${b.id}"><button type="button" class="binh" data-bin="${b.id}">${b.label}</button><div class="binlist"></div></section>`).join('')}</div>
    <button type="button" class="stg stg-button sort-go" hidden>${svg(ICON.flask)}<span>Test them with red cabbage juice</span></button>`);
  const root = $('#sort'); let sel = null, drag = null;
  const select = c => { sel = sel === c ? null : c; root.querySelectorAll('.sc').forEach(x => x.setAttribute('aria-pressed', String(x === sel))); root.classList.toggle('picking', !!sel); };
  const placeIn = (c, bin) => {
    const zone = bin === 'tray' ? root.querySelector('.tray') : root.querySelector(`.bin[data-bin="${bin}"] .binlist`);
    zone.append(c); if (bin === 'tray') delete s4.place[c.dataset.item]; else s4.place[c.dataset.item] = bin;
    select(null); c.focus({ preventScroll: true });
    const left = root.querySelectorAll('.tray .sc').length, placed = SORT_ITEMS.length - left;
    root.querySelector('.sort-go').hidden = !placed;
    if (!left) { say('All sorted! Now let’s test them.'); sub('You can still move a card if you change your mind.'); }
    else if (placed === 1) sub('Sort as many as you like, then test them. Any left at the top count as “not sure”.');
  };
  root.addEventListener('click', e => {
    if (e.target.closest('.sort-go')) return go(s4b);
    if (drag?.moved) return;
    const c = e.target.closest('.sc'); if (c) return select(c);
    const b = e.target.closest('[data-bin]'); if (b && sel) placeIn(sel, b.dataset.bin);
  });
  root.addEventListener('pointerdown', e => {
    const c = e.target.closest('.sc'); if (!c) return;
    const r = c.getBoundingClientRect(); drag = { c, x: e.clientX, y: e.clientY, dx: e.clientX - r.left, dy: e.clientY - r.top, moved: false };
    c.setPointerCapture(e.pointerId);
  });
  root.addEventListener('pointermove', e => {
    if (!drag) return; const { c } = drag;
    if (!drag.moved && Math.hypot(e.clientX - drag.x, e.clientY - drag.y) < 7) return;
    if (!drag.moved) { drag.moved = true; c.classList.add('dragging'); }
    c.style.translate = `${e.clientX - drag.x}px ${e.clientY - drag.y}px`;
    c.style.visibility = 'hidden'; const under = document.elementFromPoint(e.clientX, e.clientY)?.closest('[data-bin]'); c.style.visibility = '';
    root.querySelectorAll('.hot').forEach(x => x.classList.remove('hot'));
    under?.closest('.bin, .tray')?.classList.add('hot'); drag.over = under?.dataset.bin;
  });
  const end = () => {
    if (!drag) return; const { c, moved, over } = drag;
    c.style.translate = ''; c.classList.remove('dragging'); root.querySelectorAll('.hot').forEach(x => x.classList.remove('hot'));
    if (moved && over) placeIn(c, over);
    setTimeout(() => { drag = null; }, 0);
  };
  root.addEventListener('pointerup', end); root.addEventListener('pointercancel', end);
}
async function s4b() {
  stage({ view: 'bench', glass: CABC.purple, dress: 'kitchen', showBottles: false, solution: 'Red cabbage juice' });
  const GROUPS = [{ id: 'acid', label: 'Acid', note: 'turns it pink' }, { id: 'neutral', label: 'Neutral', note: 'stays purple' }, { id: 'base', label: 'Base', note: 'turns it blue or green' }];
  const sure = SORT_ITEMS.filter(it => s4.place[it.id]);
  const right = sure.filter(it => s4.place[it.id] === it.truth).length;
  let k = 0;
  showSort(`<div class="bins result">${GROUPS.map(g => `<section class="bin"><div class="binh">${g.label}<small>${g.note}</small></div><div class="binlist">${SORT_ITEMS.filter(it => it.truth === g.id).map(it => {
    const said = s4.place[it.id], ok = said === it.truth, mark = !said ? 'you weren’t sure' : ok ? '✓ you said ' + said : 'you said ' + said;
    return `<div class="sc tested ${ok ? 'ok' : said ? 'off' : ''}" style="--d:${(k++) * .18}s">${it.ic}<span>${it.name}<em>${mark}</em></span><i class="mini" style="--c:${it.hex}" aria-hidden="true"></i></div>`;
  }).join('')}</div></section>`).join('')}</div>`);
  const lead = !sure.length ? 'Now you know! The cabbage juice sorted them for us.' : right === sure.length ? `All ${right} you were sure about were right!` : `You got ${right} of the ${sure.length} you were sure about.`;
  endCard(9, { lead: lead + ' Water and salt water are neutral: the cabbage juice stays purple.' });
}

// ═════ Step 5: how acids give and bases grab H⁺ ═════
// Zoom into a simple acid in water. Predict (by tapping) where its H⁺ will land, then see a base grab one.
const s5 = { tap: null };
const HCL_SOLN = 'Hydrochloric acid';
const hclStage = (form, extra = {}) => stage({ view: 'mol', mol: views.hcl, form, pairs: true, inset: true, glass: LIQUID.clear, solution: HCL_SOLN, ...extra });
async function s5a() {
  stage({ view: 'bench', glass: LIQUID.clear, showBottles: false, solution: HCL_SOLN });
  say('Acids give away H⁺ and bases grab it. But how? Lemon’s acid is a big molecule, so let’s zoom into a simpler acid mixed with water. Tap the glass to zoom in.');
  tapOnce({ label: 'Zoom into the glass', chip: 'Zoom in', icon: 'zoom', rect: () => screenRect(mainGlass.g), onTap: async () => {
    controls([]); say('Zooming in…');
    resetMol(views.hcl, 'apart'); await zoomDive(views.hcl, { pairs: true });
    go(s5b);
  } });
}
async function s5b() {
  await hclStage('apart');
  say('Each ball is an atom: green is chlorine, white is hydrogen and red is oxygen. Each stick is a bond: two atoms sharing a pair of electrons. Electrons are far too small to see, so we draw them as yellow dots, two for each pair. Drag to turn the molecules. Pinch or scroll to zoom, and hold the space bar (or use two fingers) to move them around.');
  controls([next('Got it', s5c, 'check')]);
}
async function s5c() {
  const v = views.hcl; await hclStage('apart');
  predictTag('Predict first');
  say('On the left is hydrogen chloride, an acid. It’s about to give its hydrogen away to the water on the right. Where on the water will the H<sup>+</sup> land? Tap the spot.');
  const water = ['Ow', 'Hw1', 'Hw2', 'pair:wl1', 'pair:wl2', 'pair:w1', 'pair:w2'], acid = ['Cl', 'H1', 'pair:pHCl', 'pair:c1', 'pair:c2', 'pair:c3'];
  startPick([...water, ...acid], async id => {
    if (acid.includes(id)) { say('That’s part of the acid. Tap somewhere on the water molecule, on the right.'); return; }
    endPick(); s5.tap = id.startsWith('pair:wl') || id === 'Ow' ? 'pair' : id.startsWith('pair:') ? 'bond' : 'h';
    v.setHalos([id.startsWith('pair:') ? 'Ow' : id], '#ffd84a');
    predictTag('Your guess is in'); controls([]); say('Let’s watch.');
    await sleep(.6); v.setHalos([]);
    say('The molecules drift closer. The acid’s hydrogen points at the water…');
    await v.morph('near', 1.8);
    say('…the old bond stretches while a new one forms…');
    await v.morph('stretch', 1.8); await v.morph('after', 1.4);
    say('…and it snaps!');
    await v.morph('separated', 1.4);
    go(s5d);
  }, 'Molecule model. Use arrow keys to move between atoms and electron pairs, and Enter to choose one.');
}
async function s5d() {
  await hclStage('separated', { halos: ['Ow'] });
  const lead = { pair: 'You got it! It landed on one of water’s spare pairs: two electrons the oxygen wasn’t sharing with anything.',
    bond: 'Close: it landed on the oxygen, but on a spare pair, not the pairs already holding hydrogens.',
    h: 'Not on a hydrogen: it landed on one of the oxygen’s spare pairs, two electrons it wasn’t sharing.' }[s5.tap] || 'It landed on one of water’s spare pairs.';
  say(lead + ' Water became hydronium, H<sub>3</sub>O<sup>+</sup>. Chlorine kept both electrons from the old bond and became a chloride ion.');
  sub('That’s what makes something an acid: it gives away H<sup>+</sup>.');
  extras('<button type="button" class="bwa" data-basic="hplus"><b>Basics</b> What is H⁺ anyway?</button>');
  controls([next('Now a base', s5e)]);
}
async function s5e() {
  const v = views.amm;
  await stage({ view: 'mol', mol: v, form: 'apart', pairs: true, inset: true, glass: LIQUID.clear, solution: 'Acid and base in water' });
  predictTag('Predict');
  say('Here’s the hydronium again, next to ammonia, a base like baking soda. Which of ammonia’s electrons will grab the H<sup>+</sup>? Tap those yellow dots.');
  const pairs = ['nl', 'n1', 'n2', 'n3'].map(id => 'pair:' + id);
  controls([{ label: 'Hint', icon: 'hint', onClick: () => { v.setHalos(['N']); say('Three pairs are busy holding hydrogens. Look for the pair that sits on the nitrogen by itself.'); } }]);
  startPick([...pairs, 'N', 'Hn1', 'Hn2', 'Hn3'], id => {
    if (id === 'pair:nl') {
      endPick(); v.setHalos(['N'], '#7dff9b'); controls([]);
      say('Yes! That’s nitrogen’s spare pair, free to reach out. Watch…');
      (async () => { await sleep(.8); v.setHalos([]); await v.morph('near', 1.6); await v.morph('after', 1.4); await v.morph('separated', 1.4); go(s5f); })();
    } else if (id.startsWith('pair:')) say('Those electrons are already busy holding a hydrogen. Find the pair that isn’t holding anything.');
    else say('Tap the electrons themselves: the yellow dots. Which pair isn’t holding a hydrogen?');
  });
}
async function s5f() {
  await stage({ view: 'mol', mol: views.amm, form: 'separated', pairs: true, inset: true, glass: LIQUID.clear, solution: 'Acid and base in water' });
  endCard(5, { lead: 'Caught! Ammonia grabbed the H⁺ with its spare pair and became ammonium.', bwa: ['water', 'hplus'] });
}

// ═════ Step 4: zoom into the juice ═════
// Beat 1: the purple juice is packed with molecules. Beat 2: one indicator molecule has two clip-on
// pieces; the child drags them off and on and watches the colour change. Beat 3: the pieces are H⁺,
// lemon juice brings more of them and baking soda pulls them off.
const OH_H = ['H3o', 'H5o', 'H7o', 'H3p', 'H4p'], CH_H = ['H4', 'H6', 'H8', 'HB1', 'HB4', 'HB5'];
const cabMol = (form, glass, extra = {}) => stage({ view: 'mol', mol: views.cyan, form, inset: true, glass, dress: 'kitchen', solution: 'Red cabbage juice', ...extra });
const CAB_HEX = { red: CABC.pink, purple: CABC.purple, blue: CABC.blue };

// a soft glow behind the molecule, tinted the colour of the juice
// (reuses glowTex, the soft round glow made for the glasses)
function molGlow(v, hex, dur = 1) {
  if (!v.glow) { v.glow = new THREE.Sprite(new THREE.SpriteMaterial({ map: glowTex, transparent: true, depthWrite: false, opacity: .4 })); v.glow.scale.setScalar(15); v.glow.position.z = -2; v.glow.renderOrder = -1; v.group.add(v.glow); }
  const c0 = v.glow.visible ? v.glow.material.color.clone() : new THREE.Color(hex), c1 = new THREE.Color(hex); v.glow.visible = true;
  return tween(dur, t => v.glow.material.color.copy(c0).lerp(c1, ease(t)));
}

// Beat 1: a crowd of molecules, drawn flat: purple indicator molecules among lots of water
const crowd = { on: false, items: [], t: 0 };
const cc = $('#crowd'), cg = cc.getContext('2d');
function showCrowd(on) {
  crowd.on = on; cc.hidden = !on; if (!on) return;
  const vr = visRect(), W = innerWidth, H = innerHeight, rnd = (a, b) => a + Math.random() * (b - a);
  crowd.items = [];
  for (let i = 0; i < 260; i++) crowd.items.push({ k: 'w', x: rnd(0, W), y: rnd(0, H), a: rnd(0, TAU), s: rnd(.7, 1.1), sp: rnd(.2, .6), ph: rnd(0, TAU) });
  for (let i = 0; i < 46; i++) crowd.items.push({ k: 'm', x: rnd(0, W), y: rnd(0, H), a: rnd(0, TAU), s: rnd(.7, 1.05), sp: rnd(.1, .3), ph: rnd(0, TAU) });
  // the one we'll zoom into sits in the middle of the scene, a little bigger
  crowd.focus = { k: 'm', x: vr.x + vr.w * .5, y: vr.y + vr.h * .52, a: -.3, s: 1.7, sp: .05, ph: 0, focus: true };
  crowd.items.push(crowd.focus);
}
function drawCrowd(dt) {
  const dpr = Math.min(devicePixelRatio, 2), W = innerWidth, H = innerHeight;
  if (cc.width !== W * dpr) { cc.width = W * dpr; cc.height = H * dpr; }
  cg.setTransform(dpr, 0, 0, dpr, 0, 0); crowd.t += dt;
  const bg = cg.createRadialGradient(W * .4, H * .5, 40, W * .4, H * .5, W * .8); bg.addColorStop(0, '#2a1f4a'); bg.addColorStop(1, '#120c24');
  cg.fillStyle = bg; cg.fillRect(0, 0, W, H);
  const hex = (x, y, r) => { cg.beginPath(); for (let i = 0; i < 6; i++) { const a = i * Math.PI / 3 + Math.PI / 6; cg.lineTo(x + r * Math.cos(a), y + r * Math.sin(a)); } cg.closePath(); };
  for (const it of crowd.items) {
    if (!it.focus) { it.x += Math.cos(it.ph + crowd.t * .3) * it.sp * 8 * dt; it.y += Math.sin(it.ph * 1.3 + crowd.t * .25) * it.sp * 8 * dt; it.a += it.sp * dt * .4; }
    cg.save(); cg.translate(it.x, it.y); cg.rotate(it.a + (it.focus ? Math.sin(crowd.t * .8) * .08 : 0)); cg.scale(it.s, it.s);
    if (it.k === 'w') { // water: one red oxygen, two white hydrogens
      cg.fillStyle = '#fdfcfa'; for (const sx of [-5, 5]) { cg.beginPath(); cg.arc(sx, 4, 2.6, 0, TAU); cg.fill(); }
      cg.fillStyle = '#e0322b'; cg.beginPath(); cg.arc(0, 0, 4, 0, TAU); cg.fill();
    } else { // an indicator molecule: two joined rings and one more, purple
      cg.fillStyle = it.focus ? '#9a5fd6' : '#7a3fa0'; cg.strokeStyle = '#e6d4ff'; cg.lineWidth = 1.6;
      const r = 7; for (const [x, y] of [[-r * 1.73, 0], [0, 0], [r * 1.73 * .5 + r * .9, -r * 1.5 - 2]]) { hex(x, y, r); cg.fill(); cg.stroke(); }
    }
    cg.restore();
  }
}
// the zoom from the glass into the crowd, and from the crowd onto one molecule
async function wipeTo(sx, sy, scale, show) {
  const wipe = $('#zoomwipe'), tag = $('#scaletag'); tag.textContent = scale; wipe.hidden = false;
  await tween(.8, t => { wipe.style.clipPath = `circle(${ease(t) * 150}% at ${sx}px ${sy}px)`; tag.style.opacity = clamp(t * 2 - .4, 0, 1); });
  await show(); await sleep(.3);
  await tween(.6, t => { wipe.style.opacity = 1 - t; tag.style.opacity = 1 - t; });
  wipe.hidden = true; wipe.style.opacity = 1; tag.textContent = '× 10 000 000';
}
async function z4a() {
  await stage({ view: 'bench', glass: CABC.purple, dress: 'kitchen', showBottles: false, solution: 'Red cabbage juice' });
  say('Lemon juice and baking soda change the colour of red cabbage juice. But what is the juice made of? Tap the glass to zoom in.');
  tapOnce({ label: 'Zoom into the glass', chip: 'Zoom in', icon: 'zoom', rect: () => screenRect(mainGlass.g), onTap: async () => {
    busy = true; say('Zooming in…'); const g = mainGlass.g.position;
    await setCamera(portraitFit([g.x, 1.2, 3.2], [g.x, 1.0, 0]), [g.x, 1.0, 0], .8);
    const [sx, sy] = project(new THREE.Vector3(g.x, 1.0, 0));
    await wipeTo(sx, sy, '× 1 000 000', async () => showCrowd(true));
    busy = false; go(z4b);
  } });
}
async function z4b() {
  const st = stage({ view: 'bench', glass: CABC.purple, dress: 'kitchen', showBottles: false, solution: '' }); showCrowd(true); await st;
  say('The juice is packed with zillions of tiny pieces called <b>molecules</b>. Most of them are water. The purple ones are <b>indicator molecules</b>: they give red cabbage juice its colour.');
  sub('Tap the big purple one to look closer.');
  tapOnce({ label: 'Zoom into one indicator molecule', chip: 'Zoom in', icon: 'zoom', pad: 10, rect: () => { const f = crowd.focus, r = 30 * f.s; return { x: f.x - r, y: f.y - r, w: r * 2, h: r * 2 }; }, onTap: async () => {
    busy = true; sub('');
    await wipeTo(crowd.focus.x, crowd.focus.y, '× 10 000 000', async () => { showCrowd(false); resetMol(views.cyan, 'purple'); await molView(views.cyan, { highways: false }); });
    busy = false; go(z4c);
  } });
}
// Beat 2: two clip-on pieces. Which one can move depends on which is on (each pattern is a real form):
// both on = red (pink juice), only the right-hand one on = purple, both off = blue.
const PIECE_OF = { H7o: 'O7', H4p: 'O4p' };
const cabFormOf = on => on.H7o ? 'red' : on.H4p ? 'purple' : 'blue';
const canMove = (id, on) => id === 'H7o' ? on.H4p : !on.H7o;
function screenToLocal(v, x, y, near) {
  const ray = new THREE.Raycaster(); ray.setFromCamera(new THREE.Vector2(x / innerWidth * 2 - 1, -(y / innerHeight) * 2 + 1), camera);
  const plane = new THREE.Plane().setFromNormalAndCoplanarPoint(camera.getWorldDirection(new THREE.Vector3()).negate(), v.group.localToWorld(near.clone()));
  const p = new THREE.Vector3(); return ray.ray.intersectPlane(plane, p) ? v.group.worldToLocal(p) : null;
}
async function z4c() {
  const v = views.cyan; await cabMol('purple', CABC.purple);
  v.idle = false; v.tRotX = v.tRotY = 0; molGlow(v, CABC.purple, .01);
  const sock = id => new THREE.Vector3(...v.def.forms.red.pos[id]);
  const looseAt = id => { const o = new THREE.Vector3(...v.def.forms.red.pos[PIECE_OF[id]]); return sock(id).add(sock(id).sub(o).normalize().multiplyScalar(1.6)); };
  const on = { H7o: false, H4p: true }, seen = new Set(['purple']);
  v.hiddenAtoms.delete('H7o'); v.override.H7o = looseAt('H7o').toArray();
  say('Here’s one indicator molecule up close. See the two glowing pieces? They clip on and off. Drag one and watch the colour!');
  const SAY = { red: 'Pink! With both pieces clipped on, the molecule turns the juice pink.', purple: 'Purple: one piece on, one piece off.', blue: 'Blue! With both pieces pulled off, the juice turns blue.' };
  const settle = async id => {
    busy = true; const form = cabFormOf(on); seen.add(form);
    const from = new THREE.Vector3(...v.override[id]), to = on[id] ? sock(id) : null;
    await Promise.all([v.morph(form, 1.2), fadeGlass(CAB_HEX[form], 1), molGlow(v, CAB_HEX[form], 1), to ? tween(.35, t => { v.override[id] = from.clone().lerp(to, ease(t)).toArray(); }) : null]);
    if (on[id]) delete v.override[id];
    busy = false;
    if (seen.size === 3) { say('The colour changes whenever a piece clips on or comes off!'); sub('Only these two pieces can come off. We’ll find out why later.'); controls([next('Next', z4d)]); }
    else say(SAY[form]);
  };
  // a dashed ring on each piece you can move now, and a fainter one on the empty socket it fits
  for (const id of Object.keys(PIECE_OF)) {
    const ring = stageAct({ label: 'Drag this piece', cls: 'round grab', pad: 4, rect: () => canMove(id, on) && !busy ? atomsRect([id], 22) : null, onTap: () => {} });
    stageAct({ label: 'Empty socket', cls: 'round socket', pad: 2, rect: () => {
      if (on[id] || !canMove(id, on)) return null; const [x, y] = project(v.group.localToWorld(sock(id))); return { x: x - 18, y: y - 18, w: 36, h: 36 };
    }, onTap: () => {} });
    let drag = false;
    ring.el.addEventListener('pointerdown', e => {
      if (busy || !canMove(id, on)) return; drag = true; ring.el.setPointerCapture(e.pointerId);
      if (on[id]) v.override[id] = sock(id).toArray(); // unclip: it now follows your finger
    });
    ring.el.addEventListener('pointermove', e => { if (!drag) return; const p = screenToLocal(v, e.clientX, e.clientY, new THREE.Vector3(...v.override[id])); if (p) v.override[id] = p.toArray(); });
    const drop = () => {
      if (!drag) return; drag = false;
      const p = new THREE.Vector3(...v.override[id]), d = p.distanceTo(sock(id));
      if (on[id] && d > 1.1) { on[id] = false; if (d > 3.2) v.override[id] = sock(id).add(p.sub(sock(id)).setLength(3.2)).toArray(); settle(id); }
      else if (on[id]) { const from = p.clone(); tween(.25, t => { v.override[id] = from.clone().lerp(sock(id), ease(t)).toArray(); }).then(() => { delete v.override[id]; }); }
      else if (d < 1.2) { on[id] = true; settle(id); }
      else if (d > 3.2) v.override[id] = sock(id).add(p.sub(sock(id)).setLength(3.2)).toArray();
    };
    ring.el.addEventListener('pointerup', drop); ring.el.addEventListener('pointercancel', drop);
  }
  // the other hydrogens don't come off
  startPick([...OH_H, ...CH_H].filter(id => !PIECE_OF[id]), () => say('That one’s held on tight. Try one of the glowing pieces.'),
    'Molecule model. The two glowing pieces can be dragged on and off.');
}
// Beat 3: the pieces are H⁺; an acid brings them, a base takes them away
async function z4d() {
  const v = views.cyan;
  await cabMol('purple', CABC.purple, { halos: ['H4p'] }); molGlow(v, CABC.purple, .01);
  say('That tiny clip-on piece has a name: it’s a <b>hydrogen ion</b>, written H<sup>+</sup>. It’s a hydrogen atom without its electron: just a tiny proton, looking for somewhere to dock.');
  sub('Lemon juice is an acid: it’s full of H<sup>+</sup> that pop off into the water. Tap the lemon juice.');
  const soda = async () => {
    sub(''); v.setHalos([]); say('Baking soda pulls the H<sup>+</sup> off…');
    await takeH(v, ['H7o']); busy = true; await Promise.all([v.morph('purple', 1.4), fadeGlass(CABC.purple, 1), molGlow(v, CABC.purple, 1)]);
    await takeH(v, ['H4p']); busy = true; await Promise.all([v.morph('blue', 1.4), fadeGlass(CABC.blue, 1), molGlow(v, CABC.blue, 1)]);
    busy = false; say('Both H<sup>+</sup> pulled off, and the juice is blue.'); controls([next('Next', z4e)]);
  };
  const lemon = async () => {
    sub(''); v.setHalos([]); say('The H<sup>+</sup> from the lemon juice find an empty socket and clip on…');
    await giveH(v, ['H7o'], 'red'); busy = true; await Promise.all([v.morph('red', 1.4), fadeGlass(CABC.pink, 1), molGlow(v, CABC.pink, 1)]);
    busy = false; say('Pink! The acid brought H<sup>+</sup>, and it clipped on.');
    sub('Baking soda is a base: its OH<sup>−</sup> pieces pull H<sup>+</sup> away, like little magnets. Tap the baking soda.'); setBottles({ base: soda }, true);
  };
  setBottles({ acid: lemon }, true);
}
async function z4e() {
  await cabMol('blue', CABC.blue, { showBottles: true }); molGlow(views.cyan, CABC.blue, .01);
  endCard(4, { lead: 'Acids bring H⁺ that clip onto the indicator. Bases pull it off. Each time, the molecule changes shape, and colour.' });
}

// ═════ Step 7: new shape, new colour ═════
// Light through the glass: predict which colour the pink shape soaks up, then the blue shape, then free play.
const s7 = { p1: null, p2: null, tries: 0 };
const S7_PINK = [{ value: 'pink', label: 'Pink', swatch: '#e04a8c' }, { value: 'green', label: 'Green', swatch: WHEEL[3].hex }, { value: 'blue', label: 'Blue', swatch: WHEEL[4].hex }];
const S7_BLUE = [{ value: 'blue', label: 'Blue', swatch: WHEEL[4].hex }, { value: 'orange', label: 'Orange', swatch: WHEEL[1].hex }, { value: 'green', label: 'Green', swatch: WHEEL[3].hex }];
const beamBench = (hex, absorb = null, extra = {}) => stage({ view: 'bench', beam: true, glass: hex, dress: 'kitchen', solution: 'Red cabbage juice', meter: { absorb }, ...extra }).then(() => setBeam(true, hex));
async function s7a() {
  beamBench(CABC.pink);
  predict({ q: 'White light from the lamp has every colour in it. The pink juice soaks up one colour, and the rest comes out the other side. Which colour does it soak up?', options: S7_PINK, onPick: async v => {
    s7.p1 = v; busy = true; say('Let’s look at the light…');
    await slideAbsorb(530, 1.4); busy = false;
    showPrediction(S7_PINK, v, 'green');
    say({ green: 'Yes! It soaks up green. All the other colours mixed together look pink.',
      pink: 'Not pink: pink is what’s left over! It soaks up green, and all the other colours mixed together look pink.',
      blue: 'Not blue: it soaks up green. All the other colours mixed together look pink.' }[v]);
    sub('Green and pink sit opposite each other on the colour wheel.');
    controls([next('Now the blue shape', s7b)]);
  } });
}
async function s7b() {
  beamBench(CABC.blue);
  predict({ q: 'Baking soda gave the molecule a new shape, and the juice turned blue. Which colour does the blue shape soak up?', options: S7_BLUE, onPick: async v => {
    s7.p2 = v; busy = true; say('Let’s look…');
    await slideAbsorb(600, 1.4); busy = false;
    showPrediction(S7_BLUE, v, 'orange');
    say({ orange: 'Right! It soaks up orange, the colour opposite blue on the wheel.',
      blue: 'Not blue: blue is what’s left over. It soaks up orange, the colour opposite blue.',
      green: 'Not green: it soaks up orange, the colour opposite blue on the wheel.' }[v]);
    sub('So the new shape soaks up a different colour, and that’s why it looks different.');
    controls([next('Try any colour', s7c)]);
  } });
}
async function s7c() {
  s7.tries = 0;
  await beamBench(LIQUID.clear, null, { solution: '', meter: { absorb: null, tappable: true } });
  say('Your turn. Imagine a liquid that soaks up any colour you like. Tap a colour on the spectrum and see what colour is left over.');
  spectrumHandler = nm => {
    nm = clamp(nm, 381, 699); meter.absorb = nm; drawMeter();
    const i = sectorIndex(nm), seen = WHEEL[complementIndex(i)];
    mainGlass.set(seen.hex); setBeam(true, seen.hex); s7.tries++;
    say(`It soaks up ${WHEEL[i].key}, so it looks ${seen.key}.${s7.tries < 3 ? ' Try another colour.' : ''}`);
    controls(s7.tries >= 2 ? [act('I’ve got it', 'check', () => go(s7d))] : []);
  };
  spectrumHandler.uv = () => {
    meter.absorb = 'uv'; drawMeter(); mainGlass.set(LIQUID.clear); setBeam(true, null); s7.tries++;
    say('That’s ultraviolet, which our eyes can’t see. Soaking it up takes away nothing we can see, so the liquid looks clear, like water.');
    controls(s7.tries >= 2 ? [act('I’ve got it', 'check', () => go(s7d))] : []);
  };
}
async function s7d() {
  await beamBench(CABC.blue, 600);
  endCard(6, { lead: s7.p1 === 'green' && s7.p2 === 'orange' ? 'You predicted both colours!' : 'The colour you see is the light that’s left over.' });
}

// ═════ Step 9: the pH scale ═════
// Water a strong acid down, one glass at a time: each glass has 10 times less H⁺, and the cabbage
// juice in it changes from red through pink to purple. The numbers that appear are the pH scale.
// A plain lab acid is used (not lemon juice): a strong acid rises exactly one pH step per 10× dilution.
const PH_HEX = { 1: '#d0103a', 2: '#d01a55', 3: '#c81e6a', 4: '#a8287e', 5: '#8a2d8e', 6: '#6a2c92', 7: CABC.purple,
  8: '#3c3aa0', 9: CABC.blue, 10: '#1f78a8', 11: '#1f9a7a', 12: '#47ad4a', 13: '#a3bf34', 14: '#d8c22a' };
const PH_ITEMS = [['lemon', 2, 0], ['vinegar', 3, 1], ['fizzy', 3, 2], ['coffee', 5, 0], ['water', 7, 0], ['salt', 7, 1], ['egg', 8, 2], ['soda', 9, 0], ['soap', 10, 1], ['magnesia', 10.5, 2]]; // [item, about pH, row]
const S9_OPTS = [{ value: 'same', label: 'It stays the same pink' }, { value: 'purple', label: 'It slowly goes back to purple' }, { value: 'blue', label: 'It turns blue' }];
const s9 = { p: null, filled: new Set(), soap: null };
const ladder = Array.from({ length: 7 }, (_, i) => { const gl = makeGlass(-3.6 + i * 1.2); gl.g.scale.setScalar(.52); gl.g.visible = false; return gl; });
const ladderTags = ladder.map(gl => { const t = new THREE.Sprite(new THREE.SpriteMaterial({ transparent: true, depthTest: false })); t.scale.set(4.2, .6, 1); t.position.set(0, -.8, 2); t.renderOrder = 7; t.visible = false; gl.g.add(t); return t; });
function showLadder(on, hex = CABC.purple) {
  ladder.forEach((gl, i) => { gl.g.visible = on; gl.set(hex); ladderTags[i].visible = false; });
  glassGlow.visible = !on; if (on) { benchCab.visible = false; glasses.forEach(g => { g.g.visible = false; }); }
}
function tagGlass(i, ph) { const t = ladderTags[i]; t.material.map = chipTexture('pH ' + ph); t.material.needsUpdate = true; t.visible = true; }
async function pourAcross(from, to, hex) {
  // a few drops arc from one small glass into the next, which is mostly water
  busy = true;
  const a = ladder[from].g.position, b = ladder[to].g.position, drops = [];
  const c0 = new THREE.Color(ladder[from].current);
  for (let i = 0; i < 3; i++) { const d = new THREE.Mesh(sphGeo, new THREE.MeshBasicMaterial({ color: c0 })); d.scale.setScalar(.09); scene.add(d); drops.push(d); }
  await tween(.7, t => drops.forEach((d, i) => { const k = clamp(t * 1.5 - i * .22, 0, 1); d.visible = k > 0 && k < 1; d.position.set(lerp(a.x, b.x, k), 1.5 + Math.sin(k * Math.PI) * 1.1 - k * .4, .2); }));
  drops.forEach(d => scene.remove(d));
  await fadeGlass(hex, .7, ladder[to]); busy = false;
}
function showPhBar(on) {
  const el = $('#phbar'); el.hidden = !on; el.classList.remove('strip'); if (!on) { el.innerHTML = ''; return; }
  el.innerHTML = `<div class="phmarks" aria-hidden="true"></div><div class="phcells" role="group" aria-label="The pH scale">${Array.from({ length: 14 }, (_, k) => `<button type="button" class="phc" data-ph="${k + 1}" disabled><span>${k + 1}</span></button>`).join('')}</div>
    <div class="phends" aria-hidden="true"><span>more acidic</span><span>neutral</span><span>more basic</span></div>`;
  refit();
}
function fillPh(ph) { s9.filled.add(ph); const c = $(`#phbar .phc[data-ph="${ph}"]`); if (c) { c.style.setProperty('--c', PH_HEX[ph]); c.classList.add('on'); } }
const phStage = (extra = {}) => stage({ view: 'bench', glass: CABC.purple, dress: 'lab', showBottles: true, solution: '', lineup: 'ladder', ...extra });
async function s9a() {
  s9.filled.clear();
  await stage({ view: 'bench', glass: CABC.pink, dress: 'kitchen', showBottles: false, solution: 'Red cabbage juice' });
  predict({ q: 'Lemon juice and vinegar both turn red cabbage juice pink. But some acids are stronger than others. If we take a strong acid and keep watering it down, what will happen to its colour in the juice?', options: S9_OPTS, onPick: v => { s9.p = v; go(s9b); } });
}
// tap a glass in the row to pour a few drops of it into the next glass
const waterDown = (i, fn) => tapOnce({ label: 'Water it down into the next glass', chip: 'Water it down', icon: 'acid', pad: 6, rect: () => screenRect(ladder[i].g), onTap: fn });
async function s9b() {
  let i = 0;
  const water = async () => {
    if (busy) return; controls([]); setBottles({}, true);
    await pourAcross(i, i + 1, PH_HEX[i + 2]); i++; tagGlass(i, i + 1); fillPh(i + 1);
    say(i < 6 ? `pH ${i + 1}: ten times less H<sup>+</sup> than the glass before.` : 'The last glass is almost plain water: pH 7.');
    if (i < 6) waterDown(i, water); else { await sleep(.9); go(s9c); }
  };
  const first = async () => {
    controls([]); setBottles({}, true); sub('');
    await addToGlass('acid', PH_HEX[1], ladder[0]); tagGlass(0, 1); fillPh(1);
    say('Bright red. Now tap it to pour a few drops into the next glass, which is mostly water. That makes it 10 times weaker.');
    waterDown(0, water);
  };
  const st = phStage({ bottles: { acid: first } });
  showLadder(true); showPhBar(true); benchBottles.base.visible = false; benchBottles.acid.position.set(-5.0, 0, .6);
  say('Each little glass has red cabbage juice in water. Tap the acid bottle to add a strong acid to the first one.');
  await st;
  sub(guessLine(S9_OPTS, s9.p));
}
async function s9c() {
  const back = async () => {
    controls([]); let i = 6;
    ladder.forEach(gl => gl.set(CABC.purple)); ladderTags.forEach(t => { t.visible = false; });
    say('Now a strong base, poured into the last glass…');
    await addToGlass('base', PH_HEX[14], ladder[6]); tagGlass(6, 14); fillPh(14);
    say('Yellow! And now water it down, glass by glass.');
    const step = async () => {
      if (busy) return; controls([]);
      await pourAcross(i, i - 1, PH_HEX[14 - (7 - i)]); i--; const ph = 14 - (6 - i); tagGlass(i, ph); fillPh(ph);
      if (i > 0) waterDown(i, step); else { await sleep(.9); go(s9d); }
    };
    waterDown(i, step);
  };
  const st = phStage({ bottles: { base: back } });
  showLadder(true); showPhBar(true); for (const ph of s9.filled) fillPh(ph);
  for (let k = 0; k < 7; k++) { ladder[k].set(PH_HEX[k + 1]); tagGlass(k, k + 1); }
  await st;
  benchBottles.acid.visible = false; benchBottles.base.position.set(5.0, 0, .6);
  say({ purple: 'You called it! The colour slowly went back to purple.', same: 'It didn’t stay the same: as it got weaker, the colour slowly went back to purple.',
    blue: 'Not blue: watering an acid down makes it weaker, so it slowly goes back to purple, the colour of plain water.' }[s9.p] || 'As it got weaker, the colour slowly went back to purple.');
  sub('These numbers are the <b>pH scale</b>. pH 1 has the most H<sup>+</sup>, and each step up has 10 times less. Plain water is pH 7. Now let’s try a base. Tap the base bottle.');
}
async function s9d() {
  const st = phStage({ showBottles: false });
  showLadder(true); showPhBar(true); for (let ph = 1; ph <= 14; ph++) fillPh(ph);
  for (let k = 0; k < 7; k++) { ladder[k].set(PH_HEX[k + 8]); tagGlass(k, k + 8); }
  await st;
  predictTag('Predict');
  say('Bases work the other way: pH 14 is a strong base, and 8 is a very weak one. So where do you think soap goes on the scale? Tap a number.');
  const cells = [...document.querySelectorAll('#phbar .phc')];
  cells.forEach(c => { c.disabled = false; c.onclick = () => { if (s9.soap !== null) return; s9.soap = +c.dataset.ph; c.classList.add('guess'); cells.forEach(x => { x.disabled = true; }); go(s9e); }; });
  s9.soap = null;
}
async function s9e() {
  const st = phStage({ showBottles: false });
  showLadder(true); showPhBar(true); for (let ph = 1; ph <= 14; ph++) fillPh(ph);
  for (let k = 0; k < 7; k++) { ladder[k].set(PH_HEX[k + 8]); tagGlass(k, k + 8); }
  await st;
  if (s9.soap) $(`#phbar .phc[data-ph="${s9.soap}"]`)?.classList.add('guess');
  const marks = $('#phbar .phmarks'); let k = 0;
  marks.innerHTML = PH_ITEMS.map(([id, ph, row]) => { const it = SORT_ITEMS.find(x => x.id === id);
    return `<span class="phm" style="--x:${(ph - .5) / 14};--row:${row};--d:${(k++) * .15}s" title="${it.name}: about pH ${ph}">${it.ic}<i>${it.name}</i></span>`; }).join('');
  const d = s9.soap == null ? null : Math.abs(s9.soap - 10);
  say((d === 0 ? 'Spot on! Soap is about pH 10.' : d !== null && d <= 1 ? `Close! Soap is about pH 10, and you said ${s9.soap}.` : d !== null && s9.soap > 7 ? `Right side! Soap is a base, at about pH 10. You said ${s9.soap}.` : 'Soap is a base, at about pH 10.')
    + ' Here are some things from around the house, on the scale.');
  sub('These are rough numbers: real ones change from brand to brand.');
  controls([next('Finish this step', s9f, 'check')]);
}
async function s9f() {
  const st = phStage({ showBottles: false });
  showLadder(true); showPhBar(true); for (let ph = 1; ph <= 14; ph++) fillPh(ph);
  for (let k = 0; k < 7; k++) { ladder[k].set(PH_HEX[k * 2 + 1 > 14 ? 14 : k * 2 + 1]); tagGlass(k, k * 2 + 1); }
  await st;
  endCard(8, { bwa: 'seven' });
}

// ═════ Layer 1: the colour change ═════
async function l1a() {
  await stage({ title: LAYERS[0], layer: 0, view: 'bench', solution: 'Phenolphthalein solution', showBottles: true, glass: LIQUID.clear, bottles: { base: () => pour() } });
  say('This glass holds phenolphthalein, an indicator. Tap the base bottle to add a few drops.');
  const pour = async () => { say('Drip, drip…'); controls([]); await addToGlass('base', LIQUID.pink); go(l1b); };
  controls([act('Add base', 'base', pour)]);
}
async function l1b() {
  await stage({ title: LAYERS[0], layer: 0, view: 'bench', solution: 'Phenolphthalein solution', showBottles: true, glass: LIQUID.pink, bottles: { acid: () => pour() } });
  say('It turned pink! Now tap the acid bottle.');
  const pour = async () => { say('Drip, drip…'); controls([]); await addToGlass('acid', LIQUID.clear); go(l1c); };
  controls([act('Add acid', 'acid', pour)]);
}
async function l1c() {
  await stage({ title: LAYERS[0], layer: 0, view: 'bench', solution: 'Phenolphthalein solution', showBottles: true, glass: LIQUID.clear });
  say('Clear again. Something inside is switching back and forth. Let’s zoom in about ten million times.');
  controls([act('Zoom in', 'zoom', async () => {
    controls([]); say('Zooming in…');
    resetMol(views.phenol, 'acid'); await zoomDive(views.phenol, { highways: false });
    go(seenKey ? l1e : tour1);
  })]);
}
async function tour1() {
  await stage({ title: LAYERS[0], layer: 0, view: 'mol', mol: views.phenol, form: 'acid', inset: true, glass: LIQUID.clear, halos: ['C4', 'A2h', 'OA'] });
  say('We’ve zoomed into the liquid. It is a solution: mostly water molecules (the blue-grey ones floating around) with phenolphthalein molecules mixed in. In the middle is one phenolphthalein molecule. Each ball is an atom: grey is carbon, white is hydrogen and red is oxygen, with its letter.');
  controls([next('Next', tour2)]);
}
async function tour2() {
  await stage({ title: LAYERS[0], layer: 0, view: 'mol', mol: views.phenol, form: 'acid', inset: true, glass: LIQUID.clear, halos: ['A2', 'A3'] });
  say('Each stick is a bond: two atoms sharing a pair of electrons. A double stick is a double bond, two shared pairs. The circled atoms share one.');
  controls([next('Next', tour3)]);
}
async function tour3() {
  await stage({ title: LAYERS[0], layer: 0, view: 'mol', mol: views.phenol, form: 'acid', inset: true, glass: LIQUID.clear, pairs: true, halos: ['OA', 'OB'] });
  say('Electrons are far too small to see. When they matter, we draw them as yellow dots, two for each pair. The magnifier at the side shows where we are. Tap Key any time for a reminder.');
  controls([next('Got it', () => { seenKey = true; return l1e(); }, 'check')]);
}
async function l1e() {
  const v = views.phenol;
  await stage({ title: LAYERS[0], layer: 0, view: 'mol', mol: v, form: 'acid', inset: true, glass: LIQUID.clear, bottles: { base: () => pour() } });
  say('Watch this molecule’s shape. Tap the base bottle.');
  const pour = async () => {
    controls([]); say('The base pulls off two H<sup>+</sup> ions…');
    await takeH(v, ['HA', 'HB']);
    say('…and the molecule rebuilds itself: a ring snaps open.');
    await Promise.all([v.morph('base', 2.6), sleep(1.2).then(() => fadeGlass(LIQUID.pink, 1))]);
    go(l1f);
  };
  controls([act('Add base', 'base', pour)]);
}
async function l1f() {
  const v = views.phenol;
  await stage({ title: LAYERS[0], layer: 0, view: 'mol', mol: v, form: 'base', inset: true, glass: LIQUID.pink, bottles: { acid: () => pour() } });
  say('Same atoms, new shape, new colour. Now tap the acid bottle.');
  const pour = async () => {
    controls([]); await acidifyPhenol(v); go(l1g);
  };
  controls([act('Add acid', 'acid', pour)]);
}
async function l1g() {
  await stage({ title: LAYERS[0], layer: 0, view: 'mol', mol: views.phenol, form: 'acid', inset: true, glass: LIQUID.clear });
  say('…and the ring closes again. So acids and bases change the indicator’s structure.');
  controls([act('Why do they do that?', 'question', () => peel(1, 'But why do acids and bases change a molecule’s structure?', l2Intro))]);
}

async function acidifyPhenol(v) {
  say('The acid bottle drops in H<sup>+</sup> ions. Watch the circled oxygens…');
  v.setHalos(['OA', 'OB']);
  await giveH(v, ['HA', 'HB'], 'acid'); busy = true;
  say('Each one grabs an H<sup>+</sup> with a spare pair.');
  await sleep(1.6); v.setHalos(['Ol', 'Cc']);
  say('Now the bottom oxygen reaches for the centre carbon. Watch the ring close…');
  await Promise.all([v.morph('acid', 4), sleep(2.2).then(() => fadeGlass(LIQUID.clear, 1.6))]);
  v.setHalos([]); await sleep(.6);
}
// ═════ Layer 2: what are acids and bases? ═════
async function l2Intro() {
  await stage({ title: LAYERS[1], layer: 1, view: 'mol', mol: views.jw, form: 'k2', pairs: true });
  say('To understand acids and bases, it helps to know how atoms join into molecules. Want a quick look first?');
  controls([next('How atoms join', sq1, 'mol'), { label: 'Skip', icon: 'arrow', onClick: () => go(l2a) }]);
}
const hcl = (form, extra = {}) => stage({ title: LAYERS[1], layer: 1, view: 'mol', mol: views.hcl, form, pairs: true, ...extra });
async function l2a() {
  await hcl('apart');
  say('This is hydrogen chloride, an acid. Chlorine pulls the shared pair of electrons toward itself, so its hydrogen is left almost bare.');
  controls([next('Next', l2b)]);
}
async function l2b() {
  await hcl('apart', { halos: ['Ow'] });
  say('The water on the right has two spare pairs: electrons it isn’t sharing. Let’s bring the molecules together.');
  controls([act('Bring together', 'arrow', async () => {
    controls([]); say('They drift closer. The bare hydrogen points at one of water’s spare pairs.');
    views.hcl.setHalos([]); await views.hcl.morph('near', 1.8); go(l2c);
  })]);
}
async function l2c() {
  await hcl('near');
  say('Why the tug? The almost-bare hydrogen is slightly positive, and the spare pair is negative. Opposite charges pull on each other.');
  controls([act('Next', 'arrow', async () => {
    controls([]); say('The H–Cl bond stretches as the water starts sharing its pair with the hydrogen…');
    await views.hcl.morph('stretch', 1.8); go(l2d);
  })]);
}
async function l2d() {
  await hcl('stretch');
  say('Right now the old bond is breaking while the new one forms.');
  controls([act('Next', 'arrow', async () => {
    controls([]); say('The bond snaps…');
    await views.hcl.morph('after', 1.4); go(l2e);
  })]);
}
async function l2e() {
  await hcl('after');
  say('Chlorine kept both electrons from the old bond, so it is now a charged ion, Cl<sup>−</sup>. The water holds the H<sup>+</sup> and becomes H<sub>3</sub>O<sup>+</sup>.');
  controls([act('Next', 'arrow', async () => {
    controls([]); say('The two ions drift apart into the surrounding water.');
    await views.hcl.morph('separated', 1.6); go(l2f);
  })]);
}
async function l2f() {
  await hcl('separated');
  say('That is what an acid does: it gives away H<sup>+</sup>.');
  controls([next('Next', l2g)]);
}
async function l2g() {
  const v = views.amm;
  await stage({ title: LAYERS[1], layer: 1, view: 'mol', mol: v, form: 'apart', pairs: true });
  say('Ammonia, on the right, is a base. Which of ammonia’s electrons will pull the H<sup>+</sup> away from H<sub>3</sub>O<sup>+</sup>? Tap those yellow dots.');
  const pairs = ['nl', 'n1', 'n2', 'n3'].map(id => 'pair:' + id);
  controls([{ label: 'Hint', icon: 'hint', onClick: () => { v.setHalos(['N']); say('Three pairs are already busy holding hydrogens. Look for the pair that isn’t between two atoms.'); } }]);
  startPick([...pairs, 'N', 'Hn1', 'Hn2', 'Hn3'], id => {
    if (id === 'pair:nl') {
      endPick(); v.setHalos(['N'], '#7dff9b');
      say('Yes! That’s nitrogen’s spare pair: two electrons not being shared with anything. They are free to reach out and grab the H<sup>+</sup>.');
      controls([act('Watch', 'arrow', async () => {
        controls([]); v.setHalos([]); say('They drift close, and the spare pair reaches for the H<sup>+</sup>…');
        await v.morph('near', 1.6); await v.morph('after', 1.4); await v.morph('separated', 1.4); go(l2h);
      })]);
    } else if (id.startsWith('pair:')) say('Those electrons are already busy: they hold a hydrogen in a bond. Find the pair that isn’t holding anything.');
    else say('Tap the electrons themselves: the yellow dots. Which pair isn’t holding a hydrogen?');
  });
}
async function l2h() {
  await stage({ title: LAYERS[1], layer: 1, view: 'mol', mol: views.amm, form: 'separated', pairs: true });
  say('Caught! Ammonia became ammonium, NH<sub>4</sub><sup>+</sup>. A base grabs H<sup>+</sup> with a spare pair.');
  controls([next('Next', l2i)]);
}
async function l2i() {
  const v = views.acetic;
  await stage({ title: LAYERS[1], layer: 1, view: 'mol', mol: v, form: 'before', pairs: true });
  say('On the left is acetic acid, the acid in vinegar. On the right is ammonia. Both have spare pairs and both have hydrogens. Vinegar’s H<sup>+</sup> sits on an oxygen. Who will end up holding it? Tap that molecule.');
  predictTag('Predict');
  const pickMol = async val => {
    acts.forEach(a => a.remove()); predictTag('Your guess is in'); controls([]); say(val === 'take' ? 'Good thinking. Watch.' : 'Let’s see. Watch.');
    await v.morph('after', 2.2); go(l2j);
  };
  const acts = [['keep', ['Cm', 'Hm1', 'Hm2', 'Hm3', 'Ck', 'Od', 'Oh', 'Hh'], 'Vinegar keeps it'], ['take', ['N', 'Hn1', 'Hn2', 'Hn3'], 'Ammonia takes it']]
    .map(([val, ids, label]) => stageAct({ label, rect: () => atomsRect(ids, 26), onTap: () => pickMol(val) }));
}
async function l2j() {
  await stage({ title: LAYERS[1], layer: 1, view: 'mol', mol: views.acetic, form: 'after', pairs: true, halos: ['N'] });
  say('Ammonia takes it. Think of a tug-of-war over the H<sup>+</sup>. Oxygen holds on to electrons very tightly, so it’s happy to keep them and let the H<sup>+</sup> go. Nitrogen holds its spare pair more loosely, so it shares it easily. That makes nitrogen the better grabber.');
  controls([next('Next', l2j2)]);
}
async function l2j2() {
  const v = views.acetic;
  await stage({ title: LAYERS[1], layer: 1, view: 'mol', mol: v, form: 'afterA', pairs: true, halos: ['Od', 'Oh'] });
  say('There’s a second reason. Watch the left molecule. Its extra pair of electrons isn’t stuck on one oxygen. Both oxygens hold electrons equally well, and both are joined to the same carbon, so the pair can hop between them through that carbon. The double bond and the minus charge swap places, over and over.');
  controls([next('Why does that help?', l2j3)]);
  const me = hist[hist.length - 1];
  while (hist[hist.length - 1] === me && activeMol === v) {
    await v.morph(v.to === 'afterA' ? 'afterB' : 'afterA', 1.1); await sleep(.6);
  }
}
async function l2j3() {
  const v = views.acetic;
  await stage({ title: LAYERS[1], layer: 1, view: 'mol', mol: v, form: 'after', pairs: true, halos: ['Od', 'Oh'] });
  say('Spread between two oxygens, the extra charge is easier to carry, like a heavy bag held with two hands. So vinegar doesn’t mind letting its H<sup>+</sup> go. This idea, electrons spreading out, comes back when we get to colour.');
  controls([act('Finish', 'check', () => goTo(QUESTS.bonds.end))]);
}
async function l2k() {
  const v = views.fizz;
  await stage({ title: LAYERS[1], layer: 1, view: 'mol', mol: v, form: 'bicarb', bottles: { acid: () => pour() } });
  say('Sometimes an H<sup>+</sup> makes a molecule fall apart. This is part of baking soda. Tap the acid bottle.');
  const pour = async () => {
    controls([]); say('The H<sup>+</sup> lands on the oxygen with the spare pairs…');
    await giveH(v, ['H2'], 'carbonic'); await v.morph('carbonic', 1.2);
    say('…making carbonic acid.');
    await sleep(1.4); go(l2l);
  };
}
async function l2l() {
  const v = views.fizz;
  await stage({ title: LAYERS[1], layer: 1, view: 'mol', mol: v, form: 'carbonic' });
  say('Carbonic acid is wobbly: one carbon trying to hold three oxygens, two of them carrying hydrogens. The same atoms are much more stable as two separate molecules: carbon dioxide, held together by two strong double bonds, and water.');
  controls([act('Watch it fall apart', 'arrow', async () => {
    controls([]); say('So it splits…');
    await v.morph('split', 2.6); spawnBubbles();
    say('…into carbon dioxide and water. Carbon dioxide is a gas, so it bubbles out. That’s the fizz when baking soda meets vinegar!');
    controls([act('Finish', 'check', () => goTo(QUESTS.reactions.end))]);
  })]);
}
async function l2m() {
  const v = views.phenol;
  await stage({ title: LAYERS[1], layer: 1, view: 'mol', mol: v, form: 'base', hide: ['HA', 'HB'], inset: true, glass: LIQUID.pink, pairs: true, halos: ['OA', 'OB'], bottles: { acid: () => pour() } });
  say('Back to phenolphthalein. The circled oxygens have spare pairs too. That’s where an acid’s H<sup>+</sup> lands. Tap the acid bottle.');
  const pour = async () => {
    controls([]); v.setHalos([]); await acidifyPhenol(v); go(l2n);
  };
  controls([act('Add acid', 'acid', pour)]);
}
async function l2n() {
  await stage({ title: LAYERS[1], layer: 1, view: 'mol', mol: views.phenol, form: 'acid', inset: true, glass: LIQUID.clear, pairs: true });
  say('What about the bottom oxygen? It has spare pairs too, but instead of grabbing an H<sup>+</sup> it grabs the centre carbon and closes the ring. So acids and bases change structures by moving H<sup>+</sup> from one spare pair to another, and bonds shift to match.');
  controls([act('Why would that change colour?', 'question', () => peel(2, 'But why would a new structure have a new colour? First: why does anything have colour?', l3a))]);
}

// ═════ Side quest: how atoms join ═════
const SQ = 'Side quest: how atoms join';
function joinStep(view, k0, max, intro, done, nextFn) {
  return async function stepFn() {
    const v = views[view];
    await stage({ title: SQ, layer: 1, view: 'mol', mol: v, form: 'k' + k0, pairs: true });
    say(intro);
    let k = k0, rings = [];
    const ask = () => {
      const free = Object.keys(v.def.atoms).filter(id => id.startsWith('H') && +id.slice(1) >= k);
      rings = free.map(id => stageAct({ label: 'Join this hydrogen', cls: 'round', pad: 4, rect: () => atomsRect([id], 20), onTap: () => join() }));
      startPick(free, () => join());
    };
    const join = async () => {
      if (busy) return; busy = true; endPick(); controls([]); rings.forEach(r => r.remove()); rings = [];
      k++; await v.morph('k' + k, 1.1); busy = false;
      if (k >= max) { say(done); controls([next('Next', nextFn)]); }
      else { say('Its one electron and one of the central atom’s hands make a shared pair: a bond. Join another.'); ask(); }
    };
    ask();
  };
}
const sq1 = async () => {
  await stage({ title: SQ, layer: 1, view: 'mol', mol: views.jw, form: 'k0', pairs: true, halos: ['X'] });
  say('An oxygen atom has six outer electrons. Four sit in pairs. Two are on their own: those are oxygen’s hands for sharing.');
  controls([next('Next', sq2)]);
};
const sq2 = joinStep('jw', 0, 2, 'A hydrogen atom has just one electron. Tap a hydrogen to join it to the oxygen.',
  'Water! Two bonds, and oxygen keeps two spare pairs. Spare pairs are what grab H<sup>+</sup> later.', () => sq3());
const sq3 = joinStep('ja', 0, 3, 'Nitrogen has five outer electrons: one pair and three hands. Build ammonia.',
  'Ammonia: three bonds and one spare pair, its free hand.', () => sq4());
const sq4 = joinStep('jm', 0, 4, 'Carbon has four outer electrons and no pairs: four hands. Build methane.',
  'Methane: four bonds and no spare pairs. Carbon usually makes four bonds. Remember that: it matters for colour later.', () => sqEnd());
async function sqEnd() {
  await stage({ title: SQ, layer: 1, view: 'mol', mol: views.jm, form: 'k4', pairs: true });
  say('Atoms join by sharing pairs of electrons. Chemists call these covalent bonds. Sometimes one atom takes the electrons completely instead. Then both atoms become charged ions that cling together: an ionic bond, like in table salt. Now, back to acids and bases.');
  controls([next('Acids and bases up close', l2i)]);
}

// ═════ Layer 3: why does anything have colour? ═════
async function l3a() {
  await stage({ title: LAYERS[2], layer: 2, view: 'bench', beam: true, glass: LIQUID.clear, meter: { absorb: null, tappable: true } });
  const tried = { liquid: false, solid: false };
  let current = null, last = null;
  setLightMode('liquid', null);
  say('White light holds every colour. Tap a colour on the spectrum for this liquid to absorb. That colour gets taken out of the light.');
  const modeButtons = () => controls([
    { label: 'Liquid', icon: 'flask', pressed: lightMode === 'liquid', onClick: () => { setLightMode('liquid', current); update(); } },
    { label: 'Solid', icon: 'mol', pressed: lightMode === 'solid', onClick: () => { setLightMode('solid', current); update(); } },
    ...(tried.liquid && tried.solid ? [next('Next', l3b)] : [])
  ]);
  const update = () => {
    if (last !== null) {
      tried[lightMode] = true;
      const i = sectorIndex(last), seen = WHEEL[complementIndex(i)];
      let t = lightMode === 'liquid'
        ? `The liquid absorbs ${WHEEL[i].key}, so ${WHEEL[i].key} is missing from the light. The rest passes through, so it looks ${seen.key}.`
        : `The solid absorbs ${WHEEL[i].key}. The rest bounces back to your eye, so it looks ${seen.key}.`;
      if (!(tried.liquid && tried.solid)) t += lightMode === 'liquid' ? ' Now try the solid.' : ' Now try the liquid.';
      say(t);
    }
    modeButtons();
  };
  modeButtons();
  spectrumHandler = nm => {
    nm = clamp(nm, 381, 699); last = nm; meter.absorb = nm; drawMeter();
    current = WHEEL[complementIndex(sectorIndex(nm))].hex; setLightMode(lightMode, current); update();
  };
  spectrumHandler.uv = () => {
    meter.absorb = 'uv'; drawMeter(); current = 'glass'; setLightMode(lightMode, 'glass'); tried[lightMode] = true;
    say(lightMode === 'liquid'
      ? 'Absorbing only ultraviolet takes away nothing we can see, so every colour passes through: the liquid looks clear, like water.'
      : 'This solid absorbs only ultraviolet and is the same all the way through, so visible light passes straight through it: it’s see-through, like glass. Sugar and snow absorb only ultraviolet too, but they’re made of tiny crystals that bounce light around, so they look white.');
    modeButtons();
  };
}
let spectrumHandler = null;
$('#spectrum').addEventListener('pointerdown', e => {
  if (!meter.tappable || !spectrumHandler) return;
  const r = e.currentTarget.getBoundingClientRect(), fx = (e.clientX - r.left) / r.width;
  const nm = NM0 + (fx * 600 - 10) / 580 * (NM1 - NM0);
  if (nm < 380) { if (spectrumHandler.uv) spectrumHandler.uv(); else say('That part is ultraviolet. Our eyes can’t see it, so taking it out changes nothing we can see.'); return; }
  spectrumHandler(nm);
});
$('#spectrum').addEventListener('keydown', e => {
  if (!meter.tappable || !spectrumHandler) return;
  if (e.key === 'ArrowRight' || e.key === 'ArrowLeft') { e.preventDefault(); const cur = typeof meter.absorb === 'number' ? meter.absorb : 400; spectrumHandler(clamp(cur + (e.key === 'ArrowRight' ? 25 : -25), 381, 699)); }
});
async function l3b() {
  await stage({ title: LAYERS[2], layer: 2, view: 'bench', beam: true, meter: { absorb: 'all' } });
  setLightMode('solid', null); coverSolid(true);
  say('This solid absorbs every colour of visible light. What colour will it look?');
  choiceGroup(shuffle([{ label: 'Black', value: 'black' }, { label: 'White', value: 'white' }, { label: 'Clear', value: 'clear' }]), val => {
    coverSolid(false); setLightMode('solid', '#141414');
    say((val === 'black' ? 'Yes: black. ' : 'It’s black. ') + 'No light bounces back to your eye.');
    controls([next('Now a white solid', l3b2)]);
  });
}
async function l3b2() {
  await stage({ title: LAYERS[2], layer: 2, view: 'bench', beam: true, meter: { absorb: null } });
  setLightMode('solid', '#fdfcfa');
  say('This solid absorbs no visible colour, so every colour bounces back: it looks white. A liquid that absorbs no visible colour lets every colour through: it looks clear. Clear liquids like water often do absorb ultraviolet, but we can’t see that.');
  controls([next('Next', l3c)]);
}
async function packetScene(o) {
  if (!packets.on) {
    await stage({ title: LAYERS[2], layer: 2, view: 'bench' });
    hideExtras(); activeMol = null; for (const v of Object.values(views)) v.group.visible = false;
    setInset(false); setBottles({}); setSolution('');
  }
  Object.assign(packets, { on: true, draggable: false, photons: [], heat: [], jump: 0, electron: true, onCatch: null, liquid: null }, o);
  resetMix(); packets.arrived = 0; packets.caught.clear();
  $('#packets').hidden = false; $('#packets').tabIndex = packets.draggable ? 0 : -1; showPalette(false);
  setLevel(o.level ?? 3); showMeter({ absorb: packets.electron ? PACKETS[packets.level] : null, wheel: !!packets.electron });
}
async function l3c() {
  await packetScene({ electron: false });
  say('Why does something absorb one colour and not another? Light travels in tiny packets. The stick on each packet shows its energy: violet carries the most, red the least. Tap Rainbow to send one of each.');
  showPalette(true);
  packets.onParade = async run => {
    packets.onParade = null; say('One packet of each colour, from ultraviolet to red. Watch them pass through the clear liquid…');
    await run;
    say('Nothing caught them, so every colour reaches the screen and they mix together into white light. The liquid looks clear.');
    controls([next('Next', l3d)]);
  };
}
async function l3d() {
  await packetScene({ electron: true, level: 3 });
  say('Now an electron sits in the liquid. Its energy jump, the blue arrow, fits a green packet exactly. Tap Rainbow and watch.');
  showPalette(true);
  packets.onParade = async run => {
    packets.onParade = null; say('Watch the green packet…');
    await run;
    say('The electron caught the green packet and jumped up. A moment later it dropped back, giving the energy away as a little heat. The other colours mixed on the screen: without green, they make pinky-purple.');
    controls([next('Next', l3e)]);
  };
}
async function l3e() {
  await packetScene({ electron: true, level: 2, draggable: true });
  showPalette(true);
  say('Your turn: let’s see how the size of the jump decides the colour. Drag the yellow step, or use the arrows next to it (it moves in fixed steps; the dot on each step shows the colour it fits). Send single packets or the whole rainbow with the buttons under the flashlight. Catch two different colours and see what the liquid turns into.');
  let done = false;
  for (const d of [-1, 1]) stageAct({ kind: 'button', chip: '', icon: d < 0 ? 'up' : 'down', label: d < 0 ? 'Bigger jump' : 'Smaller jump',
    when: () => d < 0 ? packets.level > 0 : packets.level < PACKETS.length - 1, onTap: () => setLevel(packets.level + d),
    rect: () => { const L = packetLayout(), r = pc.getBoundingClientRect(), half = L.narrow ? 48 : 70; return { x: r.left + L.ex + half + 36, y: r.top + L.y0 - gapE() * L.k + d * 26 }; } });
  const btns = () => controls(done ? [next('Next', l3f)] : []);
  btns();
  packets.onCatch = nm => {
    const vis = [...packets.caught].filter(c => c !== 'uv');
    say(nm < 380 ? 'Caught an ultraviolet packet. We can’t see ultraviolet, so the light still looks the same to us.' : `Caught ${WHEEL[sectorIndex(nm)].key}! That colour goes missing. Send the rainbow to see what the rest mix into.`);
    if (vis.length >= 2 && !done) { done = true; btns(); }
  };
}
async function l3f() {
  await packetScene({ electron: true, level: 0 });
  say('In water, the jump is huge. Only ultraviolet packets fit, so every colour we can see passes straight through: water looks clear.');
  showPalette(true); controls([next('Next', l3g)]);
}
async function l3g() {
  await packetScene({ electron: true, level: 3 });
  say('Here the jump fits green. If the jump gets smaller, which packets will it catch?');
  choiceGroup(shuffle([{ label: 'Toward red', icon: 'arrow', value: 'red' }, { label: 'Toward violet', icon: 'back', value: 'violet' }]), val => {
    setLevel(5);
    say((val === 'red' ? 'Right: ' : 'Toward red: ') + 'a smaller jump matches lower-energy packets. So what decides how big the jump is?');
    controls([next('Find out', l3h)]);
  });
}
async function l3h() {
  const v = views.chain; let n = 1; chartSeen.clear(); chartSeen.add(1);
  await stage({ title: LAYERS[2], layer: 2, view: 'mol', mol: v, form: 'n1', keepGone: true, highways: true, inset: true, glass: LIQUID.clear, meter: { absorb: CHAIN_NM[1] } });
  v.hiddenAtoms.clear(); stringViz.show(true); $('#chart').hidden = false; drawChart(1); fitChain(1, .8);
  say('Electrons on a highway behave like a guitar string. A longer string plays a lower note, and the electron makes a smaller jump.');
  let reached = false, predicted = false;
  let tools = null;
  const builder = () => {
    tools = tools || [[1, 'plus', 'Add double bond', 'Add', () => n < 11], [-1, 'minus', 'Remove one double bond', 'Remove', () => n > 1]].map(([d, icon, label, chip, when]) =>
      stageAct({ kind: 'button', icon, label, chip, when, onTap: () => step(d), rect: () => { const r = atomsRect(['E0'], 0); return r && { x: r.x + 84, y: r.y + d * -28 }; } }));
    renderControls([...(reached ? [next('Colours all around us', gq, 'leaf'), act('Back to the indicator', 'arrow', () => peel(3, 'Now back to the indicator. How does H⁺ change its highway?', l4a))] : [])]);
  };
  controls([act('Next', 'arrow', () => {
    say('Add double bonds to make the highway longer. Which way will the gap in the spectrum move?');
    choiceGroup(shuffle([{ label: 'Toward red', icon: 'arrow', value: 'red' }, { label: 'Toward ultraviolet', icon: 'back', value: 'uv' }]), val => {
      predicted = true; say((val === 'red' ? 'Let’s test your prediction. ' : 'Let’s see. ') + 'Add a double bond.'); builder();
    }, 'Lock in');
  })]);
  const step = async d => {
    if (busy) return; n = clamp(n + d, 1, 11); busy = true;
    chartSeen.add(n); drawChart(n);
    const nm = CHAIN_NM[n];
    if (n === 1) say('One double bond: it absorbs around 171 nm, deep in the ultraviolet.');
    else if (n < 6) say(`${n} double bonds: still invisible ultraviolet, around ${nm} nm. No colour yet, but the jump is shrinking. Keep going!`);
    else if (n === 6) say(`6 double bonds: around ${nm} nm. Almost at the edge of the colours we can see…`);
    else if (n === 7) say('7 double bonds: the gap just reached violet light! With violet missing, it turns pale yellow.');
    else if (n === 11) say('Eleven double bonds, like lycopene in tomatoes. It absorbs blue light, so it looks orange-red. Real chains can be longer, but each extra double bond moves the colour less and less, because electrons in very long chains don’t spread out perfectly evenly. So the colour almost stops changing.');
    else { const i = sectorIndex(nm); say(`${n} double bonds: the gap moves further, catching ${WHEEL[i].key} light. The colour deepens toward ${WHEEL[complementIndex(i)].key}.`); }
    await Promise.all([v.morph('n' + n, .45), slideAbsorb(nm, .45), fitChain(n, .45)]); mainGlass.set(CHAIN_COL[n] || LIQUID.clear); busy = false;
    if (n >= 9) reached = true;
    builder();
  };
}
function fitChain(n, dur) {
  const L = (2 * n - 1) * 1.25, half = Math.max(L / 2 + 2.2, 4.2);
  const at = () => [[0, 60, clamp(fitDist(half, 3.4), 7, 140)], [0, 60, 0]];
  resize(); lastFit = at; const [p, l] = at();
  return setCamera(p, l, dur);
}

// ═════ Side quest: colours all around us ═════
const S = (body) => `<svg viewBox="0 0 80 80" aria-hidden="true" fill="none" stroke="#141414" stroke-width="3" stroke-linejoin="round" stroke-linecap="round">${body}</svg>`;
const GALLERY = [
  ['carrot', 'Carrot', 470, S('<path d="M28 22 62 70 20 34Z" fill="#ef8a18"/><path d="M28 22c-4-8-2-14 2-16M28 22c-8-4-14-2-17 2M28 22c-2-10 6-12 10-14" stroke="#2fa24a" stroke-width="4"/><path d="M33 36l6-3M41 47l6-3" />'),
    'Carrots hold beta-carotene, a long chain with 11 double bonds in a row. Its long highway absorbs blue light, so carrots look orange.'],
  ['tomato', 'Tomato', 505, S('<circle cx="40" cy="45" r="25" fill="#e0322b"/><path d="M40 20c-5 2-12 1-14-3 5 0 9 1 14 3 5-2 9-3 14-3-2 4-9 5-14 3Z" fill="#2fa24a"/><path d="M28 38c2-4 6-6 10-6" stroke="#fdfcfa"/>'),
    'Tomatoes hold lycopene: 11 double bonds in a row, just like the end of your highway builder. It absorbs blue and green light, so tomatoes look red.'],
  ['leaf', 'Leaf', 'two', S('<path d="M14 66C14 30 36 14 68 12c0 34-18 54-54 54Z" fill="#2fa24a"/><path d="M14 66 52 28" stroke="#1f7a2f"/>'),
    'Leaves hold chlorophyll: a big flat ring with a magnesium atom in the middle. It absorbs red and blue light, leaving green to bounce back.'],
  ['turmeric', 'Turmeric', 425, S('<path d="M14 50h52a26 18 0 0 1-52 0Z" fill="#fdfcfa"/><path d="M18 50c4-10 40-10 44 0Z" fill="#f3b21c"/><path d="M60 46 74 30" stroke-width="5"/>'),
    'Turmeric holds curcumin: two rings joined by a highway. Its jump catches violet and blue light, so it looks bright yellow.'],
  ['blueberry', 'Blueberry', 580, S('<circle cx="30" cy="46" r="16" fill="#3f4fa8"/><circle cx="52" cy="40" r="16" fill="#4d5fc0"/><path d="M48 30l4 4 4-4M26 36l4 4 4-4"/>'),
    'Blueberries hold anthocyanins, the same family as red cabbage. Their highway catches yellow and orange light, so they look blue-purple.'],
  ['copper', 'Blue crystal', 610, S('<path d="M40 10 64 32 52 70H28L16 32Z" fill="#2f8fd6"/><path d="M40 10 34 34 28 70M34 34 64 32M34 34 16 32" stroke="#1f5f9a"/>'),
    'This crystal is copper sulfate. A copper atom surrounded by water molecules has a small jump that catches red and orange light, so it looks blue. No highway needed!'],
  ['rust', 'Rusty nail', 500, S('<path d="M22 14h36v8H22Z" fill="#a8703f"/><path d="M34 22h12l-4 46h-4Z" fill="#b5532a"/><circle cx="38" cy="40" r="3" fill="#7a3416"/><circle cx="42" cy="54" r="2.5" fill="#7a3416"/>'),
    'Rust is iron joined to oxygen. Electrons hopping between iron and oxygen catch blue and green light, so rust looks red-brown.'],
  ['gold', 'Gold ring', 430, S('<ellipse cx="40" cy="44" rx="24" ry="20" stroke="#c99a10" stroke-width="9"/><ellipse cx="40" cy="44" rx="24" ry="20"/><path d="M33 22l7-10 7 10Z" fill="#8bc8fa"/>'),
    'Gold is a metal. Its free electrons bounce most light straight back, which makes it shiny, but they soak up some blue, so the shine looks yellow.'],
  ['butterfly', 'Blue butterfly', null, S('<path d="M40 40C30 20 12 14 10 28s14 20 30 12Zm0 0c10-20 28-26 30-12S56 48 40 40Zm0 0c-8 6-22 14-18 24 4 6 14-4 18-24Zm0 0c8 6 22 14 18 24-4 6-14-4-18-24Z" fill="#2f63d6"/><path d="M40 30v26" stroke-width="4"/>'),
    'Some butterflies have no blue pigment at all! Tiny ridges on their wings are spaced so that blue light reflects strongly. The colour comes from the shape, not a molecule.']
];
async function gq() {
  await stage({ title: 'Side quest: colours all around us', layer: 2, view: 'bench', glass: null, meter: { wheel: true, spectrum: true } });
  glasses[0].g.visible = false;
  const gal = $('#gallery'); gal.innerHTML = ''; gal.hidden = false;
  say('Everything coloured follows the same rule: a small enough jump catches some colours, and we see the rest. Tap an object to find out why it has its colour.');
  for (const [key, label, nm, art, text] of GALLERY) {
    const b = document.createElement('button'); b.type = 'button'; b.setAttribute('aria-pressed', 'false');
    b.innerHTML = art + '<span class="ml-button-label"></span>'; b.querySelector('span').textContent = label;
    b.onclick = () => {
      gal.querySelectorAll('button').forEach(x => x.setAttribute('aria-pressed', String(x === b)));
      say(text); meter.absorb = nm === 'two' ? [660, 430] : nm; meter.seen = nm === 'two' ? 3 : undefined; drawMeter();
    };
    gal.append(b);
  }
  controls([act('Back to the indicator', 'arrow', () => peel(3, 'Now back to the indicator. How does H⁺ change its highway?', l4a))]);
}

// ═════ Layer 4: the indicator's highway ═════
const L4 = (o) => stage({ title: LAYERS[3], layer: 3, view: 'mol', inset: true, ...o });
async function l4a() {
  await L4({ mol: views.phenol, form: 'acid', highways: true, notes: true, glass: LIQUID.clear, meter: { absorb: 'uv' } });
  say('In acid, phenolphthalein’s highway is broken into three short pieces, like three short strings ringing high notes. Short pieces only absorb ultraviolet.');
  controls([next('Next', l4b)]);
}
async function l4b() {
  const v = views.phenol;
  await L4({ mol: v, form: 'acid', highways: true, notes: true, glass: LIQUID.clear, meter: { absorb: 'uv' } });
  say('Here’s the rule. Every atom on a highway needs a spare lane: a double bond, or a spare pair it can share. A carbon with four single bonds has no spare lane. It’s a roadblock. Tap the roadblock.');
  tapQuestion(v, {
    candidates: Object.keys(v.def.atoms), correct: ['Cc'],
    wrong: id => v.def.atoms[id].el === 'C' ? 'That carbon has a double bond, so it has a spare lane. Find the carbon where all three glowing pieces stop.' : 'Look for a carbon with four single bonds, where all three glowing pieces stop.',
    hint: { ids: ['Cc'], text: 'Find the carbon where all three glowing pieces stop. It’s circled now.' },
    right: 'Yes! Count its sticks: four single bonds, no spare lane. Electrons can’t pass through it.', onSolved: () => go(l4c)
  });
}
async function l4c() {
  const v = views.phenol;
  await L4({ mol: v, form: 'acid', highways: true, notes: true, glass: LIQUID.clear, meter: { absorb: 'uv' } });
  say('A base takes H<sup>+</sup> from O–H groups. Tap the two hydrogen atoms it will take.');
  const got = new Set();
  controls([{ label: 'Hint', icon: 'hint', onClick: () => { v.setHalos(['OA', 'OB']); say('Look at the two oxygens at the ends of the side rings. Which hydrogens are on them?'); } }]);
  startPick(Object.keys(v.def.atoms).filter(id => v.def.atoms[id].el === 'H'), id => {
    if (id === 'HA' || id === 'HB') {
      got.add(id); v.setHalos([...got], '#7dff9b');
      if (got.size === 2) { endPick(); say('Both found. Those two H<sup>+</sup> are what the base will take.'); controls([next('Next', l4d)]); }
      else say('Good, that one is on an oxygen. Find the other one.');
    } else { say('That hydrogen is held by a carbon. A base takes H<sup>+</sup> from oxygen.'); }
  });
}
async function l4d() {
  await L4({ mol: views.phenol, form: 'acid', highways: true, notes: true, glass: LIQUID.clear, meter: { absorb: 'uv' }, halos: ['Cc'] });
  say('When the base takes them, the roadblock disappears. Which way will the gap in the spectrum move?');
  choiceGroup(shuffle([{ label: 'Toward red', icon: 'arrow', value: 'red' }, { label: 'Toward ultraviolet', icon: 'back', value: 'uv' }]), val => {
    say(val === 'red' ? 'Good prediction: a longer highway, a smaller jump. Watch it all at once, or step by step?' : 'Let’s test it. Watch it all at once, or step by step?');
    controls([next('Step by step', l4s1, 'arrow'), next('Watch it all', l4all, 'replay')]);
  }, 'Lock in');
}
const PATH_PUSH = ['OB', 'B3', 'B2', 'B1', 'B0'];
async function l4s1() {
  const v = views.phenol;
  await L4({ mol: v, form: 'acid', highways: true, pairs: true, glass: LIQUID.clear, meter: { absorb: 'uv' }, bottles: { base: () => run() } });
  say('Step 1 of 3. Tap the base bottle.');
  const run = async () => {
    controls([]); say('The base takes both H<sup>+</sup>. Each oxygen keeps the electrons from its O–H bond…');
    await takeH(v, ['HA', 'HB']); await v.morph('diphenolate', .9); go(l4s1b);
  };
}
async function l4s1b() {
  await L4({ mol: views.phenol, form: 'diphenolate', highways: true, pairs: true, glass: LIQUID.clear, meter: { absorb: 'uv' }, halos: ['OA', 'OB'] });
  say('…so each one now has an extra spare pair and a minus charge. The roadblock is still there, so it’s still clear.');
  controls([next('Next step', l4s2)]);
}
async function l4s2() {
  const v = views.phenol;
  await L4({ mol: v, form: 'diphenolate', highways: true, pairs: true, glass: LIQUID.clear, meter: { absorb: 'uv' } });
  say('Step 2 of 3. The new spare pair on the right oxygen pushes into its ring. Watch the double bonds shuffle along, like dominoes.');
  controls([]);
  await flowPair(v, PATH_PUSH, 2.2); await v.morph('pushA', 1.2);
  say('The push ends at the ring’s top carbon, right next to the roadblock. It now holds a spare pair.');
  v.setHalos(['B0', 'Cc']);
  controls([next('Next step', l4s3)]);
}
async function l4s3() {
  const v = views.phenol;
  await L4({ mol: v, form: 'pushA', highways: true, pairs: true, glass: LIQUID.clear, meter: { absorb: 'uv' } });
  say('Step 3 of 3. That pair makes a double bond to the roadblock carbon. A carbon can only make four bonds, so it lets go of the ring oxygen, which keeps those electrons.');
  controls([]);
  await flowPair(v, ['B0', 'Cc'], 1.1); await flowPair(v, ['Cc', 'Ol'], 1);
  await Promise.all([v.morph('base', 2.4), sleep(.6).then(() => slideAbsorb(552, 2)), sleep(1.4).then(() => fadeGlass(LIQUID.pink, 1))]);
  say('The ring is open and the roadblock carbon has gone flat. Look at the highway now.');
  controls([next('Next', l4done)]);
}
async function l4all() {
  const v = views.phenol;
  await L4({ mol: v, form: 'acid', highways: true, notes: true, glass: LIQUID.clear, meter: { absorb: 'uv' }, bottles: { base: () => run() } });
  say('Tap the base bottle and watch the whole change.');
  const run = async () => {
    controls([]); say('The base takes both H<sup>+</sup>…');
    await takeH(v, ['HA', 'HB']); await v.morph('diphenolate', .8);
    say('…a spare pair pushes through the ring…'); await v.morph('pushA', 1);
    say('…the roadblock carbon goes flat and the ring opens.');
    await Promise.all([v.morph('base', 2.4), sleep(.6).then(() => slideAbsorb(552, 2)), sleep(1.4).then(() => fadeGlass(LIQUID.pink, 1))]);
    go(l4done);
  };
}
async function l4done() {
  await L4({ mol: views.phenol, form: 'base', hide: ['HA', 'HB'], highways: true, notes: true, glass: LIQUID.pink, meter: { absorb: 552 } });
  say('The roadblock carbon now has a double bond, a spare lane, so one long highway runs across two rings. A long highway rings a low note: a smaller jump that catches green. Pink! The bottom oxygen keeps its minus charge: in a base there are almost no spare H<sup>+</sup> around for it to grab.');
  controls([next('Watch it step by step', l4s1, 'replay'), next('Next indicator', l4m1)]);
}
async function l4m1() {
  await L4({ mol: views.methyl, form: 'base', highways: true, slosh: true, glass: LIQUID.orange, meter: { absorb: 465 } });
  say('Methyl orange’s highway runs through two rings and a bridge of two nitrogens: about eight double bonds’ worth. The nitrogen on the left also pushes extra electrons in, which shrinks the jump a little more. So it already catches blue light and looks orange. But there’s a catch: the electrons can only slosh halfway along.');
  controls([next('Next', l4m2)]);
}
async function l4m2() {
  const v = views.methyl;
  await L4({ mol: v, form: 'base', highways: true, slosh: true, glass: LIQUID.orange, meter: { absorb: 465 }, halos: ['Nb'] });
  say('An H<sup>+</sup> from an acid will land on the circled nitrogen and pull electrons from the other end. Which way will the gap in the spectrum move?');
  choiceGroup(shuffle([{ label: 'Toward red', icon: 'arrow', value: 'red' }, { label: 'Toward violet', icon: 'back', value: 'violet' }]), val => {
    v.setHalos([]); setBottles({ acid: () => run() });
    say((val === 'red' ? 'Good prediction. ' : 'Let’s test it. ') + 'Tap the acid bottle.');
    const run = async () => {
      controls([]); say('One end pushes, and now the other end pulls…');
      await giveH(v, ['HN'], 'acid');
      await Promise.all([v.morph('acid', 2.6), sleep(.6).then(() => slideAbsorb(505, 2)), sleep(1.4).then(() => fadeGlass(LIQUID.red, 1))]);
      go(l4m3);
    };
  }, 'Lock in');
}
async function l4m3() {
  await L4({ mol: views.methyl, form: 'acid', highways: true, slosh: true, glass: LIQUID.red, meter: { absorb: 505 } });
  say('…so electrons slosh all the way along. The jump shrinks, it catches blue-green light, and the glass looks red.');
  controls([next('Red cabbage’s many colours', cab0, 'leaf')]);
}

// ═════ Independent check: no hints, first answers count ═════
const ITEMS = ['landsOn', 'solid', 'breaks', 'clear', 'whichH', 'colour', 'length'];
const ITEM_GAP = {
  landsOn: 'finding where an H<sup>+</sup> lands', solid: 'how solids show colour', breaks: 'finding a highway’s roadblock',
  clear: 'linking short highways to a clear liquid', whichH: 'spotting which H<sup>+</sup> a base removes', colour: 'using complementary colours', length: 'comparing highway lengths'
};
const LAYER_OF = { landsOn: l2g, solid: l3a, breaks: l4b, clear: l4a, whichH: l4c, colour: l3a, length: l3h };
function record(item, ok) { if (!(item in evidence.items)) evidence.items[item] = ok; checkDots(); }
function checkDots() { setDots(ITEMS.length, ITEMS.map((k, i) => evidence.items[k] === true ? i : -1).filter(i => i >= 0), ITEMS.map((k, i) => evidence.items[k] === false ? i : -1).filter(i => i >= 0)); }
function selectable(v, candidates, max, onChange) {
  const sel = [];
  startPick(candidates, id => {
    const i = sel.indexOf(id);
    if (i >= 0) sel.splice(i, 1); else { sel.push(id); if (sel.length > max) sel.shift(); }
    v.setHalos(sel, '#b99cff'); onChange(sel);
  });
  return sel;
}
const CK = o => stage({ title: 'Final check', ...o });
async function c1() {
  const v = views.mamine;
  await CK({ view: 'mol', mol: v, form: 'only', pairs: true }); checkDots();
  say('On your own now, no hints. Fishy smells come from molecules like this one, methylamine. Lemon juice helps by giving them H<sup>+</sup>. Tap the atom where lemon’s H<sup>+</sup> will land.');
  controls([{ label: 'Check', icon: 'check', primary: true, disabled: true, id: 'commit', onClick: () => done() }]);
  const sel = selectable(v, Object.keys(v.def.atoms), 1, s => { $('#commit').disabled = s.length !== 1; });
  const done = () => {
    endPick(); const ok = sel[0] === 'N'; record('landsOn', ok);
    v.setHalos(['N'], ok ? '#7dff9b' : '#fdae1c');
    say((ok ? 'Right: the nitrogen’s spare pair grabs it. ' : 'It lands on the nitrogen, where the spare pair is. ') + 'Now the molecule carries a charge, so it stays dissolved in the lemon juice instead of drifting up your nose as a smell.');
    controls([next('Next', c2)]);
  };
}
async function c2() {
  await CK({ view: 'bench', beam: true, meter: { absorb: 'all', wheel: false } }); checkDots();
  setLightMode('solid', null); coverSolid(true);
  say('A solid absorbs every colour of visible light. What colour will it look?');
  choiceGroup(shuffle([{ label: 'Black', swatch: '#141414', value: 'black' }, { label: 'White', swatch: '#fdfcfa', value: 'white' }, { label: 'Clear', swatch: 'transparent', value: 'clear' }]), val => {
    const ok = val === 'black'; record('solid', ok);
    coverSolid(false); setLightMode('solid', '#141414');
    say(ok ? 'Right: no light bounces back, so it looks black.' : 'It looks black: no light bounces back to your eye.');
    controls([next('Next', c3)]);
  });
}
async function c3() {
  const v = views.thymol;
  await CK({ view: 'bench', glass: null }); checkDots(); glasses[0].cloth.visible = true;
  say('A new indicator: thymolphthalein. Zooming in…'); controls([]);
  resetMol(v, 'acid'); await zoomDive(v, { highways: false });
  say('Its highways are hidden. Tap thymolphthalein’s roadblock: the atom that breaks its electron highway.');
  controls([{ label: 'Check', icon: 'check', primary: true, disabled: true, id: 'commit', onClick: () => done() }]);
  const sel = selectable(v, Object.keys(v.def.atoms), 1, s => { $('#commit').disabled = s.length !== 1; });
  const done = () => {
    endPick(); const ok = sel[0] === 'Cc'; record('breaks', ok);
    v.setHalos(['Cc'], ok ? '#7dff9b' : '#fdae1c');
    tween(.8, t => v.highwayShown = t); v.notes = true;
    say(ok ? 'Right. Four single bonds: that roadblock cuts the highway into three short pieces.' : 'It’s the centre carbon. Its four single bonds cut the highway into three short pieces.');
    controls([next('Next', c4)]);
  };
}
async function c4() {
  await CK({ view: 'mol', mol: views.thymol, form: 'acid', highways: true, notes: true }); checkDots();
  say('So in acid, will thymolphthalein look coloured or clear?');
  choiceGroup(shuffle([{ label: 'Coloured', icon: 'star', value: 'coloured' }, { label: 'Clear', icon: 'acid', value: 'clear' }]), val => {
    const ok = val === 'clear'; record('clear', ok);
    centreGlass(LIQUID.clear); setInset(true); showMeter({ absorb: 'uv', wheel: false });
    say(ok ? 'Right. Short pieces only absorb ultraviolet, so no visible colour goes missing.' : 'It’s clear. Short pieces only absorb ultraviolet, which we can’t see.');
    controls([next('Next', c5)]);
  });
}
async function c5() {
  const v = views.thymol;
  await CK({ view: 'mol', mol: v, form: 'acid', highways: true }); checkDots();
  say('Now a base arrives. Tap the two hydrogen atoms it will take.');
  controls([{ label: 'Check', icon: 'check', primary: true, disabled: true, id: 'commit', onClick: () => done() }]);
  const sel = selectable(v, Object.keys(v.def.atoms).filter(id => v.def.atoms[id].el === 'H'), 2, s => { $('#commit').disabled = s.length !== 2; });
  const done = async () => {
    endPick(); const ok = sel.includes('HA') && sel.includes('HB'); record('whichH', ok);
    v.setHalos(['HA', 'HB'], ok ? '#7dff9b' : '#fdae1c');
    say(ok ? 'Right: the two on oxygen. Watch the base take them.' : 'It takes the two hydrogens on oxygen, not the ones on carbon. Watch.');
    controls([]); await sleep(1.2); v.setHalos([]);
    await baseTakes(v, ['HA', 'HB']); await v.morph('diphenolate', .6); await v.morph('pushA', .8); await v.morph('base', 2);
    say('The roadblock went flat and the highway joined up across two rings.');
    controls([next('Next', c6)]);
  };
}
async function c6() {
  await CK({ view: 'mol', mol: views.thymol, form: 'base', hide: ['HA', 'HB'], highways: true, meter: { absorb: 595, wheel: false } }); checkDots();
  say('Its new, longer highway absorbs orange light, around 595 nm. What colour will the glass turn?');
  const opts = shuffle([['Blue', 4, 'blue'], ['Orange', 1, 'orange'], ['Yellow', 2, 'yellow'], ['Red', 0, 'red']].map(([label, i, value]) => ({ label, swatch: WHEEL[i].hex, value })));
  choiceGroup(opts, val => {
    const ok = val === 'blue'; record('colour', ok);
    showMeter({ absorb: 595, wheel: true }); centreGlass(LIQUID.blue); setInset(true);
    say(ok ? 'Right. Orange goes missing, so the light left over looks blue.' : 'It turns blue. Orange goes missing, and blue is opposite orange on the wheel.');
    controls([next('Next', c7)]);
  });
}
async function c7() {
  const v = views.poly;
  await CK({ view: 'mol', mol: v, form: 'only' }); checkDots();
  say('Last one. Which molecule’s highway absorbs light nearer the red end? Tap a molecule.');
  let chosen = null;
  controls([{ label: 'Check', icon: 'check', primary: true, disabled: true, id: 'commit', onClick: () => done() }]);
  startPick(Object.keys(v.def.atoms), id => { chosen = id.startsWith('P') ? 'big' : 'small'; v.setHalos(v.def.groups[chosen], '#b99cff'); $('#commit').disabled = false; });
  const done = () => {
    endPick(); const ok = chosen === 'small'; record('length', ok);
    v.setHalos([]); tween(.8, t => v.highwayShown = t);
    say(ok ? 'Right. The smaller molecule has the longer highway, and length is what matters, not size.' : 'It’s the smaller molecule. Its highway is twice as long, even though the other molecule has more atoms.');
    controls([next('See result', cResult)]);
  };
}
async function cResult() {
  progress.checked = true;
  await CK({ view: 'bench', glass: LIQUID.blue }); checkDots();
  const missed = ITEMS.filter(k => evidence.items[k] !== true);
  if (!missed.length) say('Strong evidence from today: you explained every layer, from H<sup>+</sup> to highways to colour, on your first try.');
  else say(`Needs more practice: ${missed.map(k => ITEM_GAP[k]).join('; ')}. Revisit that layer, then try explaining it out loud.`);
  controls([...(missed[0] ? [{ label: 'Revisit that layer', icon: 'back', onClick: () => go(LAYER_OF[missed[0]]) }] : []), next('Red cabbage', cab0, 'leaf')]);
}

// ═════ Capstone: red cabbage, one molecule with many forms ═════
const CAB = [
  ['red', '#c81d4a', 520, 'Acidic: the molecule holds extra H<sup>+</sup> and its middle ring carries a plus charge. Its highway absorbs green, so it looks red.'],
  ['purple', '#7a3fa0', 565, 'Neutral: one O–H has lost its H<sup>+</sup>, and that oxygen now has a double bond. The highway absorbs yellow, so it looks purple.'],
  ['blue', '#3f5fc8', 600, 'Slightly basic: a second H<sup>+</sup> has gone, so another oxygen joins the highway. The jump shrinks again: it absorbs orange, so it looks blue.'],
  ['blue', '#2f9a7a', 600, 'More basic: some molecules start turning into the next form while others stay blue. Blue and yellow together look green.'],
  ['yellow', '#d8c22a', 410, 'Very basic: the middle ring breaks open. The highway changes shape and its jump grows: it absorbs violet, so it looks yellow.']
];
const cabSeen = new Set();
function cabStep(i, from = null) {
  return async function () {
    const [form, col, nm, text] = CAB[i], v = views.cyan, f = from ?? i;
    await stage({ title: 'Red cabbage', layer: 3, view: 'mol', mol: v, form: CAB[f][0], highways: true, inset: true, glass: CAB[f][1], meter: { absorb: CAB[f][2] }, showBottles: true });
    if (from !== null && from !== i) {
      const bottle = i > from ? camBottles.base : camBottles.acid;
      say(i > from ? 'Adding base: H<sup>+</sup> is pulled away…' : 'Adding acid: H<sup>+</sup> arrives…');
      await Promise.all([tipBottle(bottle), form !== CAB[f][0] ? v.morph(form, 2) : sleep(.5), slideAbsorb(nm, 1.6), fadeGlass(col, 1.2)]);
    }
    cabSeen.add(i);
    const handlers = { ...(i > 0 ? { acid: () => go(cabStep(i - 1, i)) } : {}), ...(i < CAB.length - 1 ? { base: () => go(cabStep(i + 1, i)) } : {}) };
    setBottles(handlers, true);
    say(from === null ? 'Red cabbage juice is a natural indicator. Its colour comes from anthocyanin molecules. Here is the core of one in neutral juice: it absorbs yellow, so it looks purple. Tap a bottle to add acid or base and watch it change.' : text);
    controls([
      ...(cabSeen.size === CAB.length ? [act('Finish', 'check', () => peel(3, 'You peeled the whole onion!', theEnd, 'See what you learned'))] : [])
    ]);
  };
}
const cab0 = () => { cabSeen.clear(); return cabStep(1)(); };
async function theEnd() {
  await stage({ title: 'The whole onion', layer: 3, view: 'bench', glass: LIQUID.pink, solution: '' });
  glasses[1].g.visible = glasses[2].g.visible = true; glasses[1].set('#7a3fa0'); glasses[2].set(LIQUID.blue);
  glasses[1].g.position.x = -2.7; glasses[2].g.position.x = 2.7;
  say('That’s the whole story. Acids give away H<sup>+</sup> and bases grab it with spare pairs. Moving H<sup>+</sup> reshapes a molecule’s electron highway. The highway sets the size of the energy jump, and the jump decides which colour goes missing. What’s left is the colour you see.');
  controls([act('Start again', 'replay', () => showCover())]);
}

// ───────────────────────── boot ─────────────────────────
let opening;
$('#restart').addEventListener('click', () => showCover());
document.fonts.load('600 64px "Baloo 2"').then(boot, boot);
function boot() {
  views.phenol = new MolView(phthalein(false));
  views.thymol = new MolView(phthalein(true));
  views.methyl = new MolView(methylOrange());
  views.poly = new MolView(polyenes()); views.poly.setForm('only');
  views.chain = new MolView(chainDef()); views.chain.setForm('n1'); stringViz = new StringViz(views.chain);
  views.hcl = new MolView(hclWater()); views.amm = new MolView(hydroniumAmmonia()); views.acetic = new MolView(aceticAmmonia());
  views.fizz = new MolView(fizz()); views.mamine = new MolView(methylamine());
  views.jw = new MolView(joinWater()); views.ja = new MolView(joinAmmonia()); views.jm = new MolView(joinMethane());
  for (const v of [views.jw, views.ja, views.jm]) v.zoom = .72;
  views.cyan = new MolView(cyanidin());
  addLabels(views.phenol, [{ text: 'Phenolphthalein' }]); addLabels(views.thymol, [{ text: 'Thymolphthalein' }]);
  addLabels(views.methyl, [{ text: 'Methyl orange' }]); addLabels(views.mamine, [{ text: 'Methylamine' }]);
  addLabels(views.cyan, [{ text: 'Red cabbage colour molecule' }]); addLabels(views.chain, [{ text: 'A chain of double bonds' }]);
  addLabels(views.hcl, [{ atoms: ['Cl', 'H1'], text: { apart: 'Hydrogen chloride', near: 'Hydrogen chloride' } }, { atoms: ['Cl'], text: { after: 'Chloride ion', separated: 'Chloride ion' } },
    { atoms: ['Ow', 'Hw1', 'Hw2'], text: { apart: 'Water', near: 'Water', after: 'Hydronium', separated: 'Hydronium' } }]);
  addLabels(views.amm, [{ atoms: ['Ow', 'Ha', 'Hb'], text: { apart: 'Hydronium', near: 'Hydronium', after: 'Water', separated: 'Water' } },
    { atoms: ['N', 'Hn1', 'Hn2', 'Hn3'], text: { apart: 'Ammonia', near: 'Ammonia', after: 'Ammonium', separated: 'Ammonium' } }]);
  addLabels(views.acetic, [{ atoms: ['Cm', 'Ck', 'Od', 'Oh'], text: { before: 'Acetic acid (vinegar)', after: 'Acetate', afterA: 'Acetate', afterB: 'Acetate' } },
    { atoms: ['N', 'Hn1', 'Hn2', 'Hn3'], text: { before: 'Ammonia', after: 'Ammonium', afterA: 'Ammonium', afterB: 'Ammonium' } }]);
  addLabels(views.fizz, [{ atoms: ['C', 'O1', 'O2', 'O3'], text: { bicarb: 'Hydrogen carbonate (baking soda)', carbonic: 'Carbonic acid' } },
    { atoms: ['C', 'O1', 'O2'], text: { split: 'Carbon dioxide' } }, { atoms: ['O3', 'H3', 'H2'], text: { split: 'Water' } }]);
  addLabels(views.jw, [{ atoms: ['X'], text: { k0: 'An oxygen atom', k2: 'Water' } }]);
  addLabels(views.ja, [{ atoms: ['X'], text: { k0: 'A nitrogen atom', k3: 'Ammonia' } }]);
  addLabels(views.jm, [{ atoms: ['X'], text: { k0: 'A carbon atom', k4: 'Methane' } }]);
  coverMol = new MolView(phthalein(false)); coverMol.setForm('base');
  coverMol.hiddenAtoms.add('HA'); coverMol.hiddenAtoms.add('HB');
  bench.add(coverMol.group); coverMol.group.scale.setScalar(.32); coverMol.group.position.set(3.1, 5.6, .6);
  views.cover = coverMol;
  setBottles({});
  opening = createOpening({ question: 'Why do indicators change colour?', dark: true, onStart: startLesson, focusTarget: '#choices button, #controls button' });
  buildStory(); renderStepper(); sizeSheet();
  resize(); requestAnimationFrame(frame);
  showCover();
  // development-only hooks for browser validation (inactive unless the URL ends in #dev)
  if (location.hash === '#dev') window.__dev = {
    go: name => go(eval(name)), jump: n => jumpTo(n), quest: id => enterQuest(id), story, saved, hist, evidence: () => evidence, packets, setLevel,
    atomXY: id => activeMol ? project(activeMol.atomWorld(id)).slice(0, 2).map(v => Math.round(v)) : null,
    ev: code => eval(code),
    // validation: visit every screen and audit it; poll __dev.report() until done
    auditAll: async (wait = 1600) => {
      const res = window.__res = []; window.__done = false;
      for (const [f, m] of SCREEN.entries()) {
        try { crossing = true; go(f); } catch (e) { res.push([f.name, 'ERR ' + e.message]); continue; }
        await new Promise(r => setTimeout(r, wait));
        const a = window.__dev.audit(); if (a.length) res.push([f.name || '(end)', m.step || m.quest, a.map(x => x.name + ':' + JSON.stringify(x.r || x.h) + (x.vis ? ' in ' + JSON.stringify(x.vis) : '') + (x.over ? ' OVER' : ''))]);
      }
      window.__done = true;
    },
    report: () => JSON.stringify([window.__done, window.__res]),
    // validation: what on this screen falls outside the visible scene area or under the panel
    audit: () => {
      const vr = visRect(), out = [], W = innerWidth, H = innerHeight;
      const box = new THREE.Box3(), v = new THREE.Vector3();
      const scr = o => {
        box.makeEmpty(); o.updateWorldMatrix(true, true); o.traverseVisible(c => { if (c.isMesh && !c.isSprite && c.geometry) { c.geometry.computeBoundingBox(); box.union(c.geometry.boundingBox.clone().applyMatrix4(c.matrixWorld)); } }); if (box.isEmpty()) return null;
        let x0 = 1e9, y0 = 1e9, x1 = -1e9, y1 = -1e9;
        for (let i = 0; i < 8; i++) { v.set(i & 1 ? box.max.x : box.min.x, i & 2 ? box.max.y : box.min.y, i & 4 ? box.max.z : box.min.z); const [x, y] = project(v); x0 = Math.min(x0, x); y0 = Math.min(y0, y); x1 = Math.max(x1, x); y1 = Math.max(y1, y); }
        return [x0, y0, x1, y1].map(Math.round);
      };
      const check = (name, r, tol = 4) => { if (!r) return; const bad = r[0] < vr.x - tol || r[1] < vr.y - tol || r[2] > vr.x + vr.w + tol || r[3] > vr.y + vr.h + tol; if (bad) out.push({ name, r, vis: [vr.x, vr.y, vr.x + vr.w, vr.y + vr.h].map(Math.round) }); };
      const shown = o => { for (let p = o; p; p = p.parent) if (!p.visible) return false; return true; };
      if (activeMol) {
        let x0 = 1e9, y0 = 1e9, x1 = -1e9, y1 = -1e9;
        for (const id of Object.keys(activeMol.atomObj)) { if (activeMol.hiddenAtoms.has(id) || activeMol.atomObj[id].vis < .5) continue; const [x, y] = project(activeMol.atomWorld(id)); x0 = Math.min(x0, x); y0 = Math.min(y0, y); x1 = Math.max(x1, x); y1 = Math.max(y1, y); }
        check('molecule', [x0 - 15, y0 - 15, x1 + 15, y1 + 15].map(Math.round));
        for (const l of activeMol.labels || []) if (l.sp.visible) { const [x, y] = project(l.sp.getWorldPosition(new THREE.Vector3())); check('chip ' + l.shown, [x - 60, y - 14, x + 60, y + 14].map(Math.round)); }
        for (const k of ['acid', 'base']) if (shown(camBottles[k])) { const r = scr(camBottles[k].userData.body), f = visRect(true); if (r && (r[0] < -2 || r[2] > innerWidth + 2 || r[3] > f.y + f.h + 30)) out.push({ name: 'camBottle ' + k, r }); }
      } else {
        glasses.forEach((g, i) => { if (shown(g.g)) check('glass' + i, scr(g.g)); });
        for (const k of ['acid', 'base']) if (shown(benchBottles[k])) check('bottle ' + k, scr(benchBottles[k].userData.body));
        shelfGroup.children.forEach((m, i) => { if (i && shown(m)) check('shelf prop ' + i, scr(m)); });
        if (shown(lamp)) check('lamp', scr(lamp)); if (shown(screen)) check('screen', scr(screen));
        if (shown(solid)) check('solid', scr(solid)); if (shown(eye)) check('eye', scr(eye));
      }
      const ex = $('#explain').getBoundingClientRect();
      for (const sel of ['#phbar', '#meter', '#inset', '#inset-label', '#chart', '#palette', '#gallery', '#sort', '#legend', '#zoom', '#questbar']) {
        const el = $(sel); if (!el || el.hidden || getComputedStyle(el).display === 'none') continue;
        const r = el.getBoundingClientRect(); if (!r.width) continue;
        const over = !NARROW() ? r.right > ex.left + 2 && r.left < ex.right && r.bottom > ex.top && r.top < ex.bottom : r.bottom > ex.top + 2 && r.top < ex.bottom;
        if (over || r.left < -1 || r.top < -1 || r.right > W + 1 || r.bottom > H + 1) out.push({ name: sel, r: [r.left, r.top, r.right, r.bottom].map(Math.round), over });
      }
      const ctl = $('#explain'); if (ctl.scrollHeight > ctl.clientHeight + 2) out.push({ name: 'panel scrolls', h: [ctl.scrollHeight, ctl.clientHeight] });
      return out;
    },
    still: () => { if (activeMol) { activeMol.idle = false; activeMol.tRotX = activeMol.tRotY = 0; } }
  };
}
})();
