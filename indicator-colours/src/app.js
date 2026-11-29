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
const joinWater = () => joinDef('O', [[.6, .8, 0], [.6, -.8, 0]], [[-1, .55, .25], [-1, -.55, .25]]);
const joinAmmonia = () => joinDef('N', [[.25, 1, .15], [1, -.15, .2], [.25, -1, .15]], [[-1, 0, .2]]);
const joinMethane = () => joinDef('C', [[0, 1, .15], [1, 0, .15], [0, -1, .15], [-1, 0, .15]], []);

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
  renderer = new THREE.WebGLRenderer({ antialias: true });
} catch (e) { $('#fail').hidden = false; return; }
renderer.setPixelRatio(Math.min(devicePixelRatio, 1.5));
canvasHost.append(renderer.domElement);
const scene = new THREE.Scene();
const PAPER = new THREE.Color('#f4efe4'), NAVY = new THREE.Color('#0b1a2e');
scene.background = PAPER.clone();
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
{
  const wall = new THREE.Mesh(new THREE.PlaneGeometry(60, 30), toon('#efe5d2')); wall.position.set(0, 6, -4); bench.add(wall);
  const top = outline(new THREE.Mesh(new THREE.BoxGeometry(16, .5, 6), toon('#c98d52')), 1.01); top.position.set(0, -.25, -.4); bench.add(top);
  const front = new THREE.Mesh(new THREE.BoxGeometry(40, 14, .2), toon('#a8703f')); front.position.set(0, -7.4, 2.5); bench.add(front);
  // shelf + bottles
  const shelf = outline(new THREE.Mesh(new THREE.BoxGeometry(9, .22, 1.1), toon('#b77c45')), 1.02); shelf.position.set(-1.4, 3.6, -3.3); bench.add(shelf);
  const bottle = (x, body, cap, h = 1.3) => {
    const g = new THREE.Group();
    const b = outline(new THREE.Mesh(new THREE.CylinderGeometry(.42, .42, h, 28), toon(body)), 1.07); b.position.y = h / 2; g.add(b);
    const n = outline(new THREE.Mesh(new THREE.CylinderGeometry(.2, .32, .35, 20), toon(body)), 1.1); n.position.y = h + .17; g.add(n);
    const c = outline(new THREE.Mesh(new THREE.CylinderGeometry(.24, .24, .28, 20), toon(cap)), 1.1); c.position.y = h + .45; g.add(c);
    const l = new THREE.Mesh(new THREE.CylinderGeometry(.43, .43, h * .4, 28, 1, true), toon('#fdfcfa')); l.position.y = h * .5; g.add(l);
    g.position.set(x, 3.71, -3.3); bench.add(g); return g;
  };
  bottle(-5, '#7a4a2a', '#e0322b'); bottle(-3.8, '#d9e6ea', '#2f63d6', 1.1); bottle(-2.6, '#8fbfa8', '#f3cf1c', .9);
  const flask = outline(new THREE.Mesh(new THREE.ConeGeometry(.55, 1.1, 28), toon('#cfe9f2')), 1.07); flask.position.set(.4, 4.27, -3.3); bench.add(flask);
  // red cabbage
  const cab = new THREE.Group();
  const core = outline(new THREE.Mesh(new THREE.SphereGeometry(.75, 32, 20), toon('#7d3f98')), 1.05); cab.add(core);
  for (let i = 0; i < 5; i++) {
    const leaf = outline(new THREE.Mesh(new THREE.SphereGeometry(.62, 24, 14, 0, Math.PI), toon(i % 2 ? '#9a56b4' : '#6d3487')), 1.05);
    leaf.rotation.set(.3, i * 1.25, .5); leaf.position.set(Math.cos(i * 1.25) * .3, -.1, Math.sin(i * 1.25) * .3); cab.add(leaf);
  }
  cab.position.set(5.6, .7, -1.6); bench.add(cab);
  const half = outline(new THREE.Mesh(new THREE.CylinderGeometry(.6, .6, .18, 32), toon('#e9d7ee')), 1.06); half.position.set(6.3, .1, -.4); half.rotation.z = .1; bench.add(half);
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
const beamOutMat = new THREE.MeshBasicMaterial({ color: 0xffffff, transparent: true, opacity: .8, depthWrite: false });
const beamOut = new THREE.Mesh(new THREE.CylinderGeometry(.2, .2, 1, 20), beamOutMat); beamOut.rotation.z = Math.PI / 2; bench.add(beamOut);
const screen = new THREE.Group(); bench.add(screen);
{
  const card = outline(new THREE.Mesh(new THREE.BoxGeometry(.14, 2.3, 2.0), toon('#fdfcfa')), 1.04); card.position.y = 1.15; screen.add(card);
  const foot = outline(new THREE.Mesh(new THREE.BoxGeometry(.7, .14, 1.4), toon('#3d4450')), 1.06); foot.position.y = .07; screen.add(foot);
  screen.position.set(4.3, 0, 0); screen.rotation.y = -.55;
}
const spotMat = new THREE.MeshBasicMaterial({ color: 0xffffff });
const spot = new THREE.Mesh(new THREE.CircleGeometry(.42, 32), spotMat); spot.rotation.y = -Math.PI / 2; spot.position.set(-.08, 1.1, 0); screen.add(spot);

function makeGlass(x) {
  const g = new THREE.Group();
  const glassMat = new THREE.MeshToonMaterial({ color: '#e7f6ff', gradientMap: grad, transparent: true, opacity: .28, depthWrite: false });
  const body = new THREE.Mesh(new THREE.CylinderGeometry(1.0, .92, 2.6, 40, 1, true), glassMat); body.position.y = 1.3;
  // cel outline: rim, base ring and the two silhouette edges (a back-face hull would show through the glass)
  const inkLine = new THREE.MeshBasicMaterial({ color: 0x141414 });
  for (const sx of [-1, 1]) { const e = new THREE.Mesh(new THREE.CylinderGeometry(.045, .045, 2.6, 8), inkLine); e.position.set(sx * .965, 1.3, 0); e.rotation.z = sx * -.031; g.add(e); }
  const foot = new THREE.Mesh(new THREE.TorusGeometry(.93, .045, 8, 48), inkLine); foot.rotation.x = Math.PI / 2; foot.position.y = .01; g.add(foot);
  const rim = new THREE.Mesh(new THREE.TorusGeometry(1.02, .05, 8, 48), new THREE.MeshBasicMaterial({ color: 0x141414 })); rim.rotation.x = Math.PI / 2; rim.position.y = 2.6; g.add(rim);
  const bottom = outline(new THREE.Mesh(new THREE.CylinderGeometry(.92, .92, .16, 40), toon('#d6eef8')), 1.04); bottom.position.y = .08; g.add(bottom);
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
      liqMat.opacity = hex === LIQUID.clear ? .45 : .97;
      surfMat.color.copy(col).lerp(new THREE.Color('#ffffff'), .35);
      surfMat.opacity = hex === LIQUID.clear ? .5 : .95;
    }
  };
}
const glasses = [makeGlass(0), makeGlass(-2.7), makeGlass(2.7)];
const mainGlass = glasses[0];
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
  const disc = new THREE.Mesh(new THREE.CircleGeometry(19, 72), new THREE.MeshBasicMaterial({ color: '#10243f' })); disc.position.set(3, 0, -7); molStage.add(disc);
  const ring = new THREE.Mesh(new THREE.TorusGeometry(19, .16, 8, 120), new THREE.MeshBasicMaterial({ color: '#4f7fb0' })); ring.position.set(3, 0, -7); molStage.add(ring);
  // drifting water molecules give the liquid context
  const wMat = toon('#28466e'), hMat = toon('#3a5d8a');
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
function labelTexture(draw, w = 128, h = 128) {
  const c = document.createElement('canvas'); c.width = w; c.height = h;
  const g = c.getContext('2d'); draw(g, w, h);
  const t = new THREE.CanvasTexture(c); t.colorSpace = THREE.SRGBColorSpace; return t;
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
const ringTex = labelTexture((g, w, h) => { g.strokeStyle = '#fff'; g.lineWidth = 5; g.beginPath(); g.arc(w / 2, h / 2, 56, 0, TAU); g.stroke(); });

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
      o.mesh.visible = vis > .02; o.mesh.position.copy(o.pos); o.mesh.scale.setScalar(o.r * Math.max(vis, .02));
      const toCam = camLocal.clone().sub(o.pos).normalize();
      if (o.label) { o.label.visible = vis > .5; o.label.position.copy(o.pos).addScaledVector(toCam, o.r + .02); }
      const cf = this.def.forms[this.from].charges[id], ct = this.def.forms[this.to].charges[id];
      const cv = t < .5 ? cf : ct;
      const cp = o.pos.clone().addScaledVector(right, o.r + .12).addScaledVector(up, o.r + .1).addScaledVector(toCam, .4);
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
        m.position.copy(c).add(off).addScaledVector(camLocal.clone().sub(c).normalize(), .14);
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
        m.scale.set(r, len * shrink, r);
      };
      const off1 = b.ring ? 0 : -.11 * dbl, off2 = b.ring ? .24 * dbl : .11 * dbl, shrink2 = b.ring ? .62 : 1;
      place(b.s1, off1, .085 * single, 1); place(b.h1, off1, (.085 + .04) * single, 1);
      place(b.s2, off2, .07 * dbl, shrink2); place(b.h2, off2, (.07 + .04) * dbl, shrink2 * .97);
      let ring = 1;
      if (this.notes && !REDUCE) { const sz = (t < .5 ? F.pieceSize[k] : T.pieceSize[k]) || 6; ring = 1 + .32 * Math.sin(this.time * 70 / sz); }
      b.hw.visible = glow > .01; b.hw.quaternion.copy(q); b.hw.position.copy(mid); b.hw.scale.set(.3 * (.4 + .6 * glow) * ring, len * .92, .3 * (.4 + .6 * glow) * ring);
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
    for (const h of this.halos) { h.sprite.position.copy(this.atomObj[h.id].pos).addScaledVector(camLocal.clone().sub(this.atomObj[h.id].pos).normalize(), .5); const s = h.base * (1 + .12 * Math.sin(performance.now() / 260)); h.sprite.scale.setScalar(s); }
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
    g.font = '600 46px "Baloo 2", sans-serif'; const tw = g.measureText(text).width, bw = Math.min(w - 8, tw + 44);
    g.fillStyle = '#fdfcfa'; g.strokeStyle = '#242722'; g.lineWidth = 6; g.beginPath(); g.roundRect((w - bw) / 2, 8, bw, h - 16, 30); g.fill(); g.stroke();
    g.fillStyle = '#141414'; g.textAlign = 'center'; g.textBaseline = 'middle'; g.fillText(text, w / 2, h / 2 + 3);
  }, 640, 92);
}
function addLabels(v, list) {
  v.labels = list.map(l => {
    const sp = new THREE.Sprite(new THREE.SpriteMaterial({ transparent: true, depthTest: false, sizeAttenuation: false })); sp.renderOrder = 8; sp.scale.set(.36, .052, 1); v.group.add(sp);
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
    let x = 0, minY = Infinity; for (const id of ids) { const p = v.atomObj[id].pos; x += p.x; minY = Math.min(minY, p.y); }
    l.sp.position.set(x / ids.length, minY - .9, 1.2);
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
let camFrom = null, camTo = null, camT = 1;
const camState = { pos: new THREE.Vector3(0, 3.2, 12), look: new THREE.Vector3(0, 1.2, 0), offX: 0, offY: 0 };
let theme = 0, themeTarget = 0;
function setCamera(pos, look, dur = 1.4) {
  camFrom = { pos: camState.pos.clone(), look: camState.look.clone() };
  camTo = { pos: new THREE.Vector3(...pos), look: new THREE.Vector3(...look) };
  camT = 0; return tween(dur, t => { camT = ease(t); });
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
  if (camTo) { camState.pos.lerpVectors(camFrom.pos, camTo.pos, camT); camState.look.lerpVectors(camFrom.look, camTo.look, camT); if (camT >= 1) camTo = null; }
  camera.position.copy(camState.pos); camera.lookAt(camState.look);
  theme += (themeTarget - theme) * Math.min(1, dt * 3);
  scene.background.copy(PAPER).lerp(NAVY, theme);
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
  if (!$('#inset').hidden) { insetRenderer.setClearColor(PAPER); scene.background = null; insetRenderer.render(scene, insetCam); scene.background = PAPER.clone().lerp(NAVY, theme); }
  if (packets.on) drawPackets(dt);
  if (stringViz) stringViz.update(dt);
  updateKbdTarget();
}
function resize() {
  const w = innerWidth, h = innerHeight;
  renderer.setSize(w, h, false); camera.aspect = w / h;
  const narrow = w <= 800;
  const ox = narrow ? 0 : -w * camState.offX, oy = narrow ? -h * camState.offYNarrow : -h * camState.offY;
  camera.setViewOffset(w, h, ox, oy || 0, w, h);
  camera.updateProjectionMatrix();
  const r = $('#inset').getBoundingClientRect();
  if (r.width) { insetRenderer.setSize(r.width, r.height); insetCam.aspect = 1; insetCam.updateProjectionMatrix(); }
  document.documentElement.style.setProperty('--controls-h', $('#controls').offsetHeight + 'px');
  drawMeter();
}
camState.offX = .12; camState.offY = 0; camState.offYNarrow = -.02;
addEventListener('resize', resize);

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
  g.lineWidth = 4; g.strokeStyle = '#242722'; g.strokeRect(x0, y0, x1 - x0, y1 - y0);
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
    wg.lineWidth = i === seenIdx ? 7 : 3; wg.strokeStyle = '#242722'; wg.stroke();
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
  arrow: 'M4 12h15m-6-6 6 6-6 6', up: 'M12 20V5m-6 6 6-6 6 6', down: 'M12 4v15m-6-6 6 6 6-6', zoom: 'M10.5 17a6.5 6.5 0 1 0 0-13 6.5 6.5 0 0 0 0 13ZM15.5 15.5 20 20M10.5 7.5v6M7.5 10.5h6',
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
  const limit = innerWidth <= 800 ? 120 : 175, plain = s => s.replace(/<[^>]+>/g, '');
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
function setTitle(t) { $('#title').textContent = t; }
function controls(specs) {
  // while a long explanation still has pages left, keep its buttons until the last page
  if (textPages.pages.length > 1 && textPages.i < textPages.pages.length - 1) { textPages.held = specs; return $('#controls'); }
  return renderControls(specs);
}
function renderControls(specs) {
  const box = $('#controls'); box.innerHTML = '';
  const ex = typeof extraControls === 'function' ? extraControls(specs) : [];
  specs = [...ex.filter(e => e.label === 'Back'), ...specs, ...ex.filter(e => e.label !== 'Back')];
  for (const s of specs) {
    const b = document.createElement('button'); b.type = 'button';
    b.className = 'ml-control' + (s.primary ? ' ml-control--primary' : '') + (s.quiet ? ' ml-control--quietline' : '');
    b.innerHTML = (s.swatch ? `<span class="swatch" style="background:${s.swatch}" aria-hidden="true"></span>` : s.icon ? svg(ICON[s.icon]) : '') + `<span class="ml-button-label"></span>`;
    b.querySelector('.ml-button-label').textContent = s.label;
    if (s.pressed !== undefined) b.setAttribute('aria-pressed', String(!!s.pressed));
    if (s.disabled) b.disabled = true;
    if (s.id) b.id = s.id;
    if (s.small) b.classList.add('ml-control--small');
    b.addEventListener('click', () => { if (!busy || s.always) s.onClick(b); });
    box.append(b);
  }
  requestAnimationFrame(() => document.documentElement.style.setProperty('--controls-h', box.offsetHeight + 'px'));
  return box;
}
function choiceGroup(options, onCommit, checkLabel = 'Check') {
  let chosen = null;
  const specs = options.map(o => ({ ...o, pressed: false, onClick: b => { chosen = o.value; box.querySelectorAll('[aria-pressed]').forEach(x => x.setAttribute('aria-pressed', String(x === b))); box.querySelector('#commit').disabled = false; } }));
  specs.push({ label: checkLabel, icon: 'check', primary: true, disabled: true, id: 'commit', onClick: () => { if (chosen !== null) onCommit(chosen); } });
  const box = controls(specs);
  return box;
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
function benchView({ beam = true, lineup = false } = {}) {
  hideExtras(); activeMol = null; pick = null;
  for (const v of Object.values(views)) v.group.visible = false;
  if (coverMol) coverMol.group.visible = false;
  themeTarget = 0; $('#app').dataset.mlTheme = 'light';
  $('#explain').classList.remove('ml-explanation--right');
  lamp.visible = beam; setBeam(beam, mainGlass.current);
  screen.visible = beam;
  glasses[1].g.visible = glasses[2].g.visible = lineup;
  setInset(false);
  camState.offX = .14; camState.offYNarrow = .15; resize();
  if (camState.pos.y > 30) { camTo = null; camState.pos.set(0, 5.5, 19); camState.look.set(0, 1.25, 0); }
  return setCamera(portraitFit(...BENCH_CAM), BENCH_CAM[1], 1.2);
}
function molView(mol, { highways = true, cut = true, pairs = false, notes = false, slosh = false } = {}) {
  hideExtras();
  for (const v of Object.values(views)) v.group.visible = v === mol;
  activeMol = mol; mol.group.visible = true; mol.highwayShown = highways ? 1 : 0;
  mol.pairsShown = pairs ? 1 : 0; mol.notes = notes; mol.sloshOn = slosh;
  mol.tRotX = mol.tRotY = mol.rotX = mol.rotY = 0; mol.idle = true;
  themeTarget = 1; $('#app').dataset.mlTheme = 'dark';
  camState.offX = .21; camState.offYNarrow = .03; resize();
  const narrow = innerWidth <= 800, aspect = innerWidth / innerHeight;
  const fit = mol.radius / Math.tan(17 * D2R) / Math.min(1, aspect * (narrow ? 1.05 : .78)) * (narrow ? .96 : 1.02) * (mol.radius < 6 ? .8 : 1);
  const fitMin = Math.max(fit, narrow ? 15 : 11.5) * (mol.zoom || 1);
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
world.addEventListener('pointerdown', e => { down = { x: e.clientX, y: e.clientY, rx: activeMol?.tRotX, ry: activeMol?.tRotY, moved: false }; world.setPointerCapture(e.pointerId); });
world.addEventListener('pointermove', e => {
  if (!down) return;
  const dx = e.clientX - down.x, dy = e.clientY - down.y;
  if (!down.moved && Math.hypot(dx, dy) > 7) down.moved = true;
  if (down.moved && activeMol) {
    dragging = true; activeMol.idle = false;
    activeMol.tRotY = clamp(down.ry + dx * .008, -1.4, 1.4); activeMol.tRotX = clamp(down.rx + dy * .006, -.9, .9);
  }
});
world.addEventListener('pointerup', e => {
  if (!down) return; const wasMoved = down.moved; down = null; dragging = false;
  if (wasMoved) return;
  if (typeof bottleTap === 'function' && bottleTap(e.clientX, e.clientY)) return;
  if (activeMol && pick) { const id = nearestAtom(e.clientX, e.clientY); if (id) pick.onPick(id); }
  else if (!activeMol && benchTap) { benchTap(e.clientX, e.clientY); }
});
world.addEventListener('pointercancel', () => { down = null; dragging = false; });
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
  return activeMol.atomObj[id].r / (d * Math.tan(17 * D2R)) * innerHeight / 2;
}
let kbdIndex = -1;
function kbdOrder() {
  return pick.candidates.filter(id => pickWorld(id)).map(id => ({ id, p: project(pickWorld(id)) })).sort((a, b) => a.p[0] - b.p[0] || a.p[1] - b.p[1]).map(o => o.id);
}
world.addEventListener('keydown', e => {
  if (!activeMol) return;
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
  // a cover the same shape as the block, so nothing changes shape when it is lifted
  const cloth = outline(new THREE.Mesh(new THREE.BoxGeometry(1.9, 1.9, 1.9), toon('#6b5ca5')), 1.03);
  cloth.position.y = .95; cloth.rotation.y = .5; cloth.visible = false; solid.add(cloth); solid.userData.cloth = cloth;
  const knob = outline(new THREE.Mesh(new THREE.SphereGeometry(.2, 16, 10), toon('#f3cf1c')), 1.12); knob.position.y = 1.1; cloth.add(knob);
}
solid.visible = false;
function coverSolid(on) { solid.userData.cloth.visible = on; solid.userData.block.visible = !on; }
const eye = new THREE.Group(); bench.add(eye);
{
  const ball = outline(new THREE.Mesh(new THREE.SphereGeometry(.55, 32, 20), toon('#fdfcfa')), 1.06); eye.add(ball);
  const iris = new THREE.Mesh(new THREE.CircleGeometry(.28, 32), new THREE.MeshBasicMaterial({ color: '#3f7fe0' })); iris.position.z = .551; eye.add(iris);
  const pupil = new THREE.Mesh(new THREE.CircleGeometry(.14, 24), new THREE.MeshBasicMaterial({ color: '#141414' })); pupil.position.z = .553; eye.add(pupil);
  const glint = new THREE.Mesh(new THREE.CircleGeometry(.05, 12), new THREE.MeshBasicMaterial({ color: '#ffffff' })); glint.position.set(.08, .08, .556); eye.add(glint);
  eye.position.set(-2.5, 3.4, 1.4); eye.lookAt(new THREE.Vector3(.2, 2.6, 14));
}
eye.visible = false;
const bounceMat = new THREE.MeshBasicMaterial({ color: 0xffffff, transparent: true, opacity: .85, depthWrite: false });
const bounce = new THREE.Mesh(new THREE.CylinderGeometry(.16, .16, 1, 16), bounceMat); bench.add(bounce); bounce.visible = false;
{
  const a = new THREE.Vector3(-.8, 1.2, .2), b = eye.position.clone(), d = b.clone().sub(a);
  bounce.position.copy(a).add(b).multiplyScalar(.5); bounce.scale.y = d.length() - .6;
  bounce.quaternion.setFromUnitVectors(new THREE.Vector3(0, 1, 0), d.normalize());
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
    blockMat.color.set(glassy ? '#dff3fb' : c); bounceMat.color.set(c);
    const gx = 0, lx = -4.3; beamIn.scale.y = gx - .9 - lx; beamIn.position.set((lx + gx - .9) / 2, 1.1, 0);
  }
}
function hideExtras() {
  solid.visible = eye.visible = bounce.visible = false; coverSolid(false);
  packets.on = false; $('#packets').hidden = true; $('#chart').hidden = true; $('#palette').hidden = true; $('#gallery').hidden = true;
  if (stringViz) stringViz.show(false);
  for (const b of bubbles) molStage.remove(b.m); bubbles.length = 0;
}
const bubbles = [];
const bubbleTex = labelTexture((g, w, h) => { g.strokeStyle = '#cfefff'; g.lineWidth = 8; g.beginPath(); g.arc(w / 2, h / 2, 46, 0, TAU); g.stroke(); g.fillStyle = 'rgba(207,239,255,.18)'; g.fill(); });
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
    g.fillStyle = '#fdfcfa'; g.strokeStyle = accent; g.lineWidth = 8; g.beginPath(); g.roundRect(8, 8, w - 16, h - 16, 18); g.fill(); g.stroke();
    g.fillStyle = '#141414'; g.textAlign = 'center'; g.textBaseline = 'middle';
    g.font = '600 52px "Baloo 2", sans-serif'; g.fillText(name, w / 2, h * .36);
    g.font = '600 40px "Baloo 2", sans-serif'; g.fillText(ion, w / 2 - 8, h * .72); g.font = '700 30px "Baloo 2", sans-serif'; g.fillText(sign, w / 2 + (ion.length > 1 ? 30 : 18), h * .62);
  }, 200, 160);
}
const tapMeTex = labelTexture((g, w, h) => { g.strokeStyle = '#ffd84a'; g.lineWidth = 10; g.setLineDash([16, 10]); g.beginPath(); g.arc(w / 2, h / 2, 54, 0, TAU); g.stroke(); });
function makeBottle(kind) {
  const g = new THREE.Group(), acid = kind === 'acid';
  const body = outline(new THREE.Mesh(new THREE.CylinderGeometry(.48, .52, 1.25, 28), toon('#e9f4f7', { transparent: true, opacity: .55 })), 1.06); body.position.y = .62; g.add(body);
  const liq = new THREE.Mesh(new THREE.CylinderGeometry(.44, .48, .8, 28), toon('#f4fbfd', { transparent: true, opacity: .75 })); liq.position.y = .45; g.add(liq);
  const shoulder = outline(new THREE.Mesh(new THREE.CylinderGeometry(.2, .48, .32, 28), toon('#e9f4f7', { transparent: true, opacity: .55 })), 1.08); shoulder.position.y = 1.41; g.add(shoulder);
  const bulb = outline(new THREE.Mesh(new THREE.SphereGeometry(.25, 20, 14), toon(acid ? '#e0322b' : '#2f63d6')), 1.1); bulb.position.y = 1.78; bulb.scale.y = 1.3; g.add(bulb);
  const lab = new THREE.Sprite(new THREE.SpriteMaterial({ map: bottleLabel(acid ? 'Acid' : 'Base', acid ? 'H' : 'OH', acid ? '+' : '−', acid ? '#e0322b' : '#2f63d6') })); lab.scale.set(.95, .76, 1); lab.position.set(0, .66, .56); lab.renderOrder = 4; g.add(lab);
  const halo = new THREE.Sprite(new THREE.SpriteMaterial({ map: tapMeTex, transparent: true, depthTest: false })); halo.scale.setScalar(2.6); halo.position.y = .9; halo.renderOrder = 9; g.add(halo);
  g.userData = { kind, halo, body };
  return g;
}
const benchBottles = { acid: makeBottle('acid'), base: makeBottle('base') };
benchBottles.acid.position.set(-2.35, 0, 1.1); benchBottles.base.position.set(2.35, 0, 1.1);
bench.add(benchBottles.acid, benchBottles.base);
scene.add(camera);
const camBottles = { acid: makeBottle('acid'), base: makeBottle('base') };
camera.add(camBottles.acid, camBottles.base);
const bottleState = { acid: null, base: null };
function placeCamBottles() {
  // bottom-left, below the explanation, clear of the molecule
  const narrow = innerWidth <= 800, a = innerWidth / innerHeight, half = 8 * Math.tan(17 * D2R), y = narrow ? -half * .55 : -half * .62, sc = narrow ? .3 : .36;
  const x0 = narrow ? -half * a * .72 : -half * a * .86;
  camBottles.acid.position.set(x0, y, -8); camBottles.base.position.set(x0 + (narrow ? .55 : .85), y, -8);
  for (const b of Object.values(camBottles)) { b.scale.setScalar(sc); b.rotation.set(0, 0, 0); }
}
function setBottles(handlers, show) {
  handlers = handlers || {};
  bottleState.acid = handlers.acid || null; bottleState.base = handlers.base || null;
  const mol = !!activeMol, present = show ?? !!(bottleState.acid || bottleState.base);
  for (const k of ['acid', 'base']) {
    const on = !!bottleState[k];
    // both bottles stay on the bench together; only the one you can use glows
    benchBottles[k].visible = !mol && present; camBottles[k].visible = mol && present;
    benchBottles[k].userData.halo.visible = camBottles[k].userData.halo.visible = on;
  }
  placeCamBottles();
}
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
function nudgeBottle(b, kind) {
  const r0 = b.rotation.z; tween(.5, t => { b.rotation.z = r0 + Math.sin(t * TAU * 2) * .12 * (1 - t); });
  const el = $('#instruction'), keep = el.innerHTML, other = kind === 'acid' ? 'base' : 'acid';
  showText(`Adding more ${kind} won’t change anything right now. Try the ${other} bottle.`);
  setTimeout(() => { if (el.textContent.startsWith('Adding more')) showText(keep); }, 3200);
}
function bottleMouth(b) { return b.localToWorld(new THREE.Vector3(0, 2.0, 0)); }
async function tipBottle(b, onPour) {
  const home = b.position.clone(), r0 = b.rotation.z, dir = b.userData.kind === 'acid' ? -1 : 1, isBench = b.parent === bench;
  b.userData.halo.visible = false;
  // bench: place the bottle so its mouth ends right above the middle of the glass
  const ang = dir * (isBench ? 1.9 : 2.7), mouth = new THREE.Vector3(-Math.sin(ang) * 2.0, Math.cos(ang) * 2.0, 0);
  const lift = isBench ? new THREE.Vector3(mainGlass.g.position.x, 3.05, .1).sub(mouth).sub(home) : new THREE.Vector3(0, 1.1, 0);
  await tween(.55, t => { const k = ease(t); b.position.copy(home).addScaledVector(lift, k); b.rotation.z = r0 + ang * k; });
  if (onPour) await onPour(); else await sleep(.3);
  await tween(.45, t => { const k = ease(t); b.position.copy(home).addScaledVector(lift, 1 - k); b.rotation.z = r0 + ang * (1 - k); });
}
const dropMat = { acid: new THREE.MeshBasicMaterial({ color: '#cfeefa' }), base: new THREE.MeshBasicMaterial({ color: '#cfeefa' }) };
async function addToGlass(kind, toHex) {
  busy = true;
  const b = benchBottles[kind];
  await tipBottle(b, async () => {
    const m0 = bottleMouth(b), drops = [];
    for (let i = 0; i < 3; i++) { const d = new THREE.Mesh(sphGeo, dropMat[kind]); d.scale.setScalar(.12); d.position.copy(m0); scene.add(d); drops.push(d); }
    await tween(.7, t => drops.forEach((d, i) => { const k = clamp(t * 1.6 - i * .25, 0, 1); d.position.set(m0.x, lerp(m0.y, 1.85, k * k), m0.z); d.visible = k > 0 && k < 1; }));
    drops.forEach(d => scene.remove(d));
  });
  await fadeGlass(toHex, 1);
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
  const W = pc.clientWidth, H = pc.clientHeight, narrow = W <= 800;
  const k = narrow ? H * .085 : H * .1;
  return { W, H, k, narrow, sx: narrow ? 44 : W * .38, ex: narrow ? W * .46 : W * .56, y0: narrow ? H * .62 : H * .66, gx: narrow ? W * .72 : W * .74, scx: narrow ? W * .92 : W * .9 };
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
    rb.setAttribute('aria-label', 'Send the whole rainbow'); rb.onclick = () => parade(); p.append(rb);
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

// ───────────────────────── onion, peel and layer map ─────────────────────────
const LAYERS = ['The colour change', 'Acids and bases', 'Why things have colour', 'The indicator’s highway'];
const ONION = ['#f2dce8', '#e6b7cf', '#d48cb3', '#b9638f'];
function onionSVG(layer, size) {
  const R = [200, 150, 100, 50], c = size / 2, s = size / 440;
  return R.map((r, i) => {
    const peeled = layer < 3 && i < layer, current = layer < 3 ? i === layer : true;
    const stroke = current && layer < 3 ? '#ffd84a' : '#242722';
    return `<circle cx="${c}" cy="${c}" r="${r * s}" fill="${peeled ? 'none' : ONION[i]}" stroke="${peeled ? '#b9b0a3' : stroke}" stroke-width="${(current && layer < 3 ? 10 : 4) * Math.max(s, .5)}" ${peeled ? 'stroke-dasharray="10 10"' : ''}/>`;
  }).join('') + (layer === 3 ? `<path d="M${c - 22 * s} ${c} l${16 * s} ${16 * s} l${30 * s} -${32 * s}" fill="none" stroke="#fdfcfa" stroke-width="${9 * s}" stroke-linecap="round" stroke-linejoin="round"/>` : '');
}
function setOnion(layer) { $('#dots').innerHTML = `<svg width="30" height="30" viewBox="0 0 30 30" aria-hidden="true">${onionSVG(layer, 30)}</svg>`; }
function peel(layer, question, onGo, label) {
  const el = $('#peel'), stage = $('.ml-stage');
  el.querySelector('#peel-question').textContent = question;
  el.querySelector('.ml-button-label').textContent = label || (layer === 3 ? 'Back to the indicator' : 'Dig deeper');
  el.querySelector('#peel-onion').innerHTML = onionSVG(layer, 440);
  for (const ch of stage.children) if (ch !== el) ch.inert = true;
  el.hidden = false; el.classList.remove('peel-in'); void el.offsetWidth; el.classList.add('peel-in');
  el.querySelector('#peel-go').focus({ preventScroll: true });
  el.querySelector('#peel-go').onclick = () => { closePeel(); go(onGo); };
}
function closePeel() { $('#peel').hidden = true; for (const ch of $('.ml-stage').children) ch.inert = false; }
const MAP = () => [
  [LAYERS[0], 'flask', () => l1a()], [LAYERS[1], 'acid', l2a], ['Side quest: how atoms join', 'mol', sq1], [LAYERS[2], 'star', l3a],
  ['Side quest: colours all around us', 'leaf', gq], [LAYERS[3], 'mol', l4a], ['Final check', 'question', c1], ['Red cabbage', 'leaf', cab0]
];
$('#map-btn').addEventListener('click', () => {
  const list = $('#map-list'); list.innerHTML = '';
  for (const [label, icon, fn] of MAP()) {
    const b = document.createElement('button'); b.type = 'button'; b.className = 'ml-control';
    b.innerHTML = svg(ICON[icon]) + '<span class="ml-button-label"></span>'; b.querySelector('span').textContent = label;
    b.onclick = () => { $('#map').hidden = true; closePeel(); go(fn); }; list.append(b);
  }
  $('#map').hidden = false; list.querySelector('button').focus();
});
$('#map-close').onclick = () => { $('#map').hidden = true; $('#map-btn').focus(); };
$('#map').addEventListener('keydown', e => { if (e.key === 'Escape') $('#map-close').click(); });

// ───────────────────────── molecule key (refresher) ─────────────────────────
const atomDot = (fill, letter, dark) => `<svg viewBox="0 0 58 30"><circle cx="15" cy="15" r="12" fill="${fill}" stroke="#141414" stroke-width="2.5"/>${letter ? `<text x="15" y="20" text-anchor="middle" font-family="Baloo 2" font-weight="600" font-size="13" fill="${dark ? '#141414' : '#fdfcfa'}">${letter}</text>` : ''}</svg>`;
$('#legend').innerHTML = `<button type="button" class="legend-close" aria-label="Close key"><svg viewBox="0 0 24 24" aria-hidden="true"><path d="m6 6 12 12M6 18 18 6"/></svg></button><ul>
 <li>${atomDot('#4a5262')}Carbon atom (grey)</li>
 <li>${atomDot('#f4f1ea', '', true)}Hydrogen atom (white)</li>
 <li><svg viewBox="0 0 58 30"><circle cx="12" cy="15" r="10" fill="#e5483f" stroke="#141414" stroke-width="2.5"/><text x="12" y="19.5" text-anchor="middle" font-family="Baloo 2" font-weight="600" font-size="12" fill="#fdfcfa">O</text><circle cx="40" cy="15" r="10" fill="#3f7fe0" stroke="#141414" stroke-width="2.5"/><text x="40" y="19.5" text-anchor="middle" font-family="Baloo 2" font-weight="600" font-size="12" fill="#fdfcfa">N</text></svg><span>Other atoms carry their letter</span></li>
 <li><svg viewBox="0 0 58 30"><rect x="4" y="13" width="50" height="5" rx="2" fill="#ddd6c6" stroke="#141414" stroke-width="2"/></svg><span>Bond: one shared pair of electrons</span></li>
 <li><svg viewBox="0 0 58 30"><rect x="4" y="8" width="50" height="5" rx="2" fill="#ddd6c6" stroke="#141414" stroke-width="2"/><rect x="4" y="18" width="50" height="5" rx="2" fill="#ddd6c6" stroke="#141414" stroke-width="2"/></svg><span>Double bond: two shared pairs</span></li>
 <li><svg viewBox="0 0 58 30"><circle cx="22" cy="15" r="5" fill="#ffd84a" stroke="#141414" stroke-width="2"/><circle cx="36" cy="15" r="5" fill="#ffd84a" stroke="#141414" stroke-width="2"/></svg><span>Yellow dots: electrons</span></li>
 <li><svg viewBox="0 0 58 30"><rect x="4" y="10" width="50" height="11" rx="5" fill="#35dcff" opacity=".8"/></svg><span>Glow: electron highway</span></li>
 <li><svg viewBox="0 0 58 30"><circle cx="15" cy="15" r="10" fill="#fdfcfa" stroke="#141414" stroke-width="2.5"/><path d="M10 15h10M15 10v10" stroke="#141414" stroke-width="3"/><circle cx="42" cy="15" r="10" fill="#fdfcfa" stroke="#141414" stroke-width="2.5"/><path d="M37 15h10" stroke="#141414" stroke-width="3"/></svg><span>Plus or minus: an electric charge</span></li>
</ul>`;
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
  for (const v of Object.values(views)) { v.setHalos([]); v.override = {}; }
  for (const b of [...Object.values(benchBottles), ...Object.values(camBottles)]) b.rotation.z = 0;
  benchBottles.acid.position.set(-2.35, 0, 1.1); benchBottles.base.position.set(2.35, 0, 1.1); placeCamBottles();
  $('#zoomwipe').hidden = true; spectrumHandler = null; benchTap = null; packets.onCatch = null;
}
function go(fn) { hist.push(fn); cancelAll(); say(''); renderControls([]); return fn(); }
function back() { if (hist.length < 2) return; hist.pop(); cancelAll(); closePeel(); say(''); renderControls([]); hist[hist.length - 1](); }
function extraControls() {
  if (noExtras) return [];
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
  if (o.layer !== undefined) setOnion(o.layer);
  if (o.view === 'bench') {
    hideExtras(); centreGlass(o.glass === undefined ? LIQUID.clear : o.glass);
    const cam = benchView({ beam: !!o.beam });
    showMeter(o.meter || { wheel: false, spectrum: false }); setBottles(o.bottles, o.showBottles);
    await cam;
  } else if (o.view === 'mol') {
    const v = o.mol; resetMol(v, o.form);
    if (o.keepGone) v.hiddenAtoms.clear();
    for (const id of o.hide || []) v.hiddenAtoms.add(id);
    if (o.glass !== undefined) centreGlass(o.glass);
    if (activeMol === v && !o.recam) { hideExtras(); molOptions(v, o); }
    else await molView(v, { highways: !!o.highways, pairs: !!o.pairs, notes: !!o.notes, slosh: !!o.slosh });
    setInset(!!o.inset); showMeter(o.meter || { wheel: false, spectrum: false }); setBottles(o.bottles, o.showBottles);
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
  if (solutionName) { glassLabel.material.map = labelTexture((g, w, h) => { g.fillStyle = '#fdfcfa'; g.strokeStyle = '#242722'; g.lineWidth = 6; g.beginPath(); g.roundRect(4, 4, w - 8, h - 8, 26); g.fill(); g.stroke(); g.fillStyle = '#141414'; g.font = '600 40px "Baloo 2", sans-serif'; g.textAlign = 'center'; g.textBaseline = 'middle'; g.fillText(solutionName, w / 2, h / 2 + 3); }, 512, 136); glassLabel.material.needsUpdate = true; }
  glassLabel.visible = !!solutionName && !activeMol;
  positionInsetLabel();
}
function positionInsetLabel() {
  const chip = $('#inset-label'); if (chip.hidden) return; const r = $('#inset').getBoundingClientRect();
  chip.style.left = (r.left + r.width / 2) + 'px'; chip.style.top = (r.bottom + 8) + 'px';
}
// the water made when a base takes an H⁺ drifts off and becomes part of the surrounding water
function joinSolution(worldPos) {
  const p = molStage.worldToLocal(worldPos.clone()), w = new THREE.Group(), wMat = toon('#28466e'), hMat = toon('#3a5d8a');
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
  glasses[0].g.position.x = 0; glasses[0].set(colour);
}
function fadeGlass(toHex, dur = 1.2) {
  const from = new THREE.Color(mainGlass.current || LIQUID.clear), to = new THREE.Color(toHex), c = new THREE.Color();
  return tween(dur, t => { c.copy(from).lerp(to, ease(t)); mainGlass.set('#' + c.getHexString()); }).then(() => mainGlass.set(toHex));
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
  busy = false; cancelAll(); hist.length = 0; closePeel(); hideExtras();
  for (const v of Object.values(views)) v.group.visible = false;
  activeMol = null; themeTarget = 0; $('#app').dataset.mlTheme = 'light';
  glasses[0].set(LIQUID.pink); glasses[1].set(LIQUID.orange); glasses[2].set(LIQUID.red);
  glasses.forEach(g => { g.cloth.visible = false; g.g.visible = true; });
  glasses[0].g.position.x = 0; glasses[1].g.position.x = -2.7; glasses[2].g.position.x = 2.7;
  lamp.visible = true; screen.visible = false; setBeam(true, LIQUID.pink); beamOut.visible = spot.visible = false;
  setInset(false); controls([]); say(''); setTitle(''); showMeter({ wheel: false, spectrum: false }); setBottles({});
  coverMol.group.visible = true;
  camState.offX = .2; resize();
  { const look = innerWidth <= 800 ? [.6, 2.6, 0] : [.6, 2.3, 0]; camState.pos.set(...portraitFit([.6, 4.4, 17.5], look)); camState.look.set(...look); camTo = null; }
  opening.show(true);
}
function startLesson() {
  evidence = { items: {} }; progress.checked = false; chartSeen.clear(); seenKey = false;
  coverMol.group.visible = false; hist.length = 0;
  go(l1a);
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
  say('On the left is acetic acid, the acid in vinegar. On the right is ammonia. Both have spare pairs and both have hydrogens. Vinegar’s H<sup>+</sup> sits on an oxygen. Who will end up holding it?');
  choiceGroup(shuffle([{ label: 'Vinegar keeps it', icon: 'acid', value: 'keep' }, { label: 'Ammonia takes it', icon: 'base', value: 'take' }]), async val => {
    controls([]); say(val === 'take' ? 'Good thinking. Watch.' : 'Let’s see. Watch.');
    await v.morph('after', 2.2); go(l2j);
  });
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
  controls([next('Next', l2k)]);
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
  controls([act('Add acid', 'acid', pour)]);
}
async function l2l() {
  const v = views.fizz;
  await stage({ title: LAYERS[1], layer: 1, view: 'mol', mol: v, form: 'carbonic' });
  say('Carbonic acid is wobbly: one carbon trying to hold three oxygens, two of them carrying hydrogens. The same atoms are much more stable as two separate molecules: carbon dioxide, held together by two strong double bonds, and water.');
  controls([act('Watch it fall apart', 'arrow', async () => {
    controls([]); say('So it splits…');
    await v.morph('split', 2.6); spawnBubbles();
    say('…into carbon dioxide and water. Carbon dioxide is a gas, so it bubbles out. That’s the fizz when baking soda meets vinegar!');
    controls([next('Next', l2m)]);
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
    let k = k0;
    const ask = () => {
      const free = Object.keys(v.def.atoms).filter(id => id.startsWith('H') && +id.slice(1) >= k);
      controls([act('Join a hydrogen', 'arrow', () => join())]);
      startPick(free, () => join());
    };
    const join = async () => {
      if (busy) return; busy = true; endPick(); controls([]);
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
const sq2 = joinStep('jw', 0, 2, 'A hydrogen atom has just one electron. Tap a hydrogen, or the button, to join it to the oxygen.',
  'Water! Two bonds, and oxygen keeps two spare pairs. Spare pairs are what grab H<sup>+</sup> later.', () => sq3());
const sq3 = joinStep('ja', 0, 3, 'Nitrogen has five outer electrons: one pair and three hands. Build ammonia.',
  'Ammonia: three bonds and one spare pair, its free hand.', () => sq4());
const sq4 = joinStep('jm', 0, 4, 'Carbon has four outer electrons and no pairs: four hands. Build methane.',
  'Methane: four bonds and no spare pairs. Carbon usually makes four bonds. Remember that: it matters for colour later.', () => sqEnd());
async function sqEnd() {
  await stage({ title: SQ, layer: 1, view: 'mol', mol: views.jm, form: 'k4', pairs: true });
  say('Atoms join by sharing pairs of electrons. Chemists call these covalent bonds. Sometimes one atom takes the electrons completely instead. Then both atoms become charged ions that cling together: an ionic bond, like in table salt. Now, back to acids and bases.');
  controls([next('Back to acids and bases', l2a)]);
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
  choiceGroup(shuffle([{ label: 'Black', swatch: '#141414', value: 'black' }, { label: 'White', swatch: '#fdfcfa', value: 'white' }, { label: 'Clear', swatch: 'transparent', value: 'clear' }]), val => {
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
    themeTarget = 1; $('#app').dataset.mlTheme = 'dark'; setInset(false); setBottles({}); setSolution('');
  }
  Object.assign(packets, { on: true, draggable: false, photons: [], heat: [], jump: 0, electron: true, onCatch: null, liquid: null }, o);
  resetMix(); packets.arrived = 0; packets.caught.clear();
  $('#packets').hidden = false; $('#packets').tabIndex = packets.draggable ? 0 : -1; showPalette(false);
  setLevel(o.level ?? 3); showMeter({ absorb: packets.electron ? PACKETS[packets.level] : null, wheel: !!packets.electron });
}
async function l3c() {
  await packetScene({ electron: false });
  say('Why does something absorb one colour and not another? Light travels in tiny packets. The stick on each packet shows its energy: violet carries the most, red the least.');
  controls([act('Send the rainbow', 'replay', async () => {
    controls([]); say('One packet of each colour, from ultraviolet to red. Watch them pass through the clear liquid…');
    await parade();
    say('Nothing caught them, so every colour reaches the screen and they mix together into white light. The liquid looks clear.');
    controls([next('Next', l3d)]);
  })]);
}
async function l3d() {
  await packetScene({ electron: true, level: 3 });
  say('Now an electron sits in the liquid. Its energy jump, the blue arrow, fits a green packet exactly. Send the rainbow and watch.');
  controls([act('Send the rainbow', 'replay', async () => {
    controls([]); say('Watch the green packet…');
    await parade();
    say('The electron caught the green packet and jumped up. A moment later it dropped back, giving the energy away as a little heat. The other colours mixed on the screen: without green, they make pinky-purple.');
    controls([next('Next', l3e)]);
  })]);
}
async function l3e() {
  await packetScene({ electron: true, level: 2, draggable: true });
  showPalette(true);
  say('Your turn: let’s see how the size of the jump decides the colour. Drag the yellow step (it moves in fixed steps; the dot on each step shows the colour it fits). Send single packets or the whole rainbow with the buttons under the flashlight. Catch two different colours and see what the liquid turns into.');
  let done = false;
  const btns = () => controls([
    { label: 'Bigger jump', icon: 'up', onClick: () => setLevel(packets.level - 1) },
    { label: 'Smaller jump', icon: 'down', onClick: () => setLevel(packets.level + 1) },
    ...(done ? [next('Next', l3f)] : [])
  ]);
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
  controls([act('Send the rainbow', 'replay', () => parade()), next('Next', l3g)]);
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
  const builder = () => controls([
    { label: 'Remove one', icon: 'back', disabled: n <= 1, onClick: () => step(-1) },
    { label: 'Add double bond', icon: 'arrow', disabled: n >= 11, primary: !reached, onClick: () => step(1) },
    ...(reached ? [next('Colours all around us', gq, 'leaf'), act('Back to the indicator', 'arrow', () => peel(3, 'Now back to the indicator. How does H⁺ change its highway?', l4a))] : [])
  ]);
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
  const L = (2 * n - 1) * 1.25, aspect = innerWidth / innerHeight, narrow = innerWidth <= 800;
  const half = Math.max(L / 2 + 2.2, 4.2);
  const dist = clamp(half / (Math.tan(17 * D2R) * Math.min(aspect, 1.7) * (narrow ? .9 : .62)), 7, narrow ? 120 : 48);
  return setCamera([0, 60, dist], [0, 60, 0], dur);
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
  controls([act('Add base', 'base', run)]);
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
  controls([act('Add base', 'base', run)]);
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
    controls([act('Add acid', 'acid', run)]);
  }, 'Lock in');
}
async function l4m3() {
  await L4({ mol: views.methyl, form: 'acid', highways: true, slosh: true, glass: LIQUID.red, meter: { absorb: 505 } });
  say('…so electrons slosh all the way along. The jump shrinks, it catches blue-green light, and the glass looks red.');
  controls([act('Final check', 'question', () => peel(3, 'Final check: seven questions, no hints. Your first answers are what count.', c1, 'Start'))]);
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
    say(from === null ? 'Red cabbage juice is a natural indicator. Its colour comes from anthocyanin molecules. Here is the core of one in neutral juice: it absorbs yellow, so it looks purple. Add acid or base and watch it change.' : text);
    controls([
      ...(i > 0 ? [{ label: 'Add acid', icon: 'acid', onClick: handlers.acid }] : []),
      ...(i < CAB.length - 1 ? [{ label: 'Add base', icon: 'base', onClick: handlers.base }] : []),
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
  controls([{ label: 'Revisit a layer', icon: 'mol', onClick: () => $('#map-btn').click() }, act('Start again', 'replay', () => showCover())]);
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
  addLabels(views.cyan, [{ text: 'Anthocyanin (from red cabbage)' }]); addLabels(views.chain, [{ text: 'A chain of double bonds' }]);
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
  opening = createOpening({ question: 'Why do indicators change colour?', onStart: startLesson, focusTarget: '#controls button' });
  resize(); requestAnimationFrame(frame);
  showCover();
  // development-only hooks for browser validation (inactive unless the URL ends in #dev)
  if (location.hash === '#dev') window.__dev = {
    go: name => go(eval(name)), hist, evidence: () => evidence, packets, setLevel,
    atomXY: id => activeMol ? project(activeMol.atomWorld(id)).slice(0, 2).map(v => Math.round(v)) : null,
    still: () => { if (activeMol) { activeMol.idle = false; activeMol.tRotX = activeMol.tRotY = 0; } }
  };
}
})();
