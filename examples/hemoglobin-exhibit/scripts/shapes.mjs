/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Measures the page's numbers, app/shapes.json: hemoglobin with oxygen (PDB 2DN1) and without (2DN2), and how one is laid
// on the other: by one half of the molecule, an α and a β chain, so that it is seen where the other half goes.
// node scripts/shapes.mjs

import { writeFile } from 'node:fs/promises';
import { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';
import { MinimizeRmsd } from '@molstar/core/math/linear-algebra/3d/minimize-rmsd';

const add = (a, b) => a.map((x, i) => x + b[i]);
const sub = (a, b) => a.map((x, i) => x - b[i]);
const dot = (a, b) => a.reduce((n, x, i) => n + x * b[i], 0);
const scale = (a, by) => a.map((x) => x * by);
const unit = (a) => scale(a, 1 / Math.hypot(...a));
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const far = (a, b) => Math.hypot(...sub(a, b));
const middle = (points) => scale(points.reduce(add), 1 / points.length);

/** The atoms of the whole molecule: chains A, B and their pair C, D, which 2DN1 has by symmetry. */
async function molecule(entry) {
  const response = await fetch(`https://files.rcsb.org/download/${entry}.cif`);
  if (!response.ok) throw new Error(`${entry}: the server answered ${response.status}`);
  const columns = [];
  const atoms = [];
  const cif = await response.text();
  for (const line of cif.split('\n')) {
    if (line.startsWith('_atom_site.')) columns.push(line.trim().split('.')[1]);
    else if (/^(?:ATOM|HETATM)/.test(line)) {
      const cells = line.trim().match(/"[^"]*"|\S+/g);
      const a = Object.fromEntries(columns.map((c, i) => [c, cells[i]?.replaceAll('"', '')]));
      if (a.label_alt_id !== '.' && a.label_alt_id !== 'A') continue;
      atoms.push({
        chain: a.auth_asym_id,
        n: Number(a.auth_seq_id),
        residue: a.auth_comp_id,
        name: a.auth_atom_id,
        at: [a.Cartn_x, a.Cartn_y, a.Cartn_z].map(Number),
      });
    }
  }
  if (atoms.some((a) => a.chain === 'C')) return atoms;
  // (the second operator of the assembly: its name, `y,x,-z`, then three rows of a rotation, each with its shift)
  const said = /^2\s+'crystal symmetry operation'\s+\S+\s+\S+\s+([-\d.\s]+)/m.exec(cif)[1];
  const n = said.trim().split(/\s+/).map(Number);
  const pair = ([x, y, z]) => [0, 4, 8].map((i) => n[i] * x + n[i + 1] * y + n[i + 2] * z + n[i + 3]);
  return [...atoms, ...atoms.map((a) => ({ ...a, chain: { A: 'C', B: 'D' }[a.chain], at: pair(a.at) }))];
}

const without = await molecule('2DN2');
const carrying = await molecule('2DN1');
const find = (all, chain, n, name) => all.find((a) => a.chain === chain && a.n === n && a.name === name)?.at;
const heme = (all, chain, name) => all.find((a) => a.chain === chain && a.residue === 'HEM' && a.name === name).at;

/** The transform that lays `a` on `b` by the Cα atoms of the chains, `[in a, in b]`. */
function fit(a, b, chains) {
  const points = { a: [], b: [] };
  for (const [ca, cb] of chains)
    for (const { n, name, chain, at } of a)
      if (chain === ca && name === 'CA' && find(b, cb, n, 'CA')) {
        points.a.push(at);
        points.b.push(find(b, cb, n, 'CA'));
      }
  const of = (p) => ({ x: p.map((q) => q[0]), y: p.map((q) => q[1]), z: p.map((q) => q[2]) });
  // (`b` of the fit is what moves)
  return MinimizeRmsd.compute({ a: of(points.b), b: of(points.a) });
}
const moved = ([x, y, z], m) => [0, 1, 2].map((i) => m[i] * x + m[i + 4] * y + m[i + 8] * z + m[i + 12]);

const half = fit(carrying, without, [
  ['A', 'A'],
  ['B', 'B'],
]);
const laid = carrying.map((a) => ({ ...a, at: moved(a.at, half.bTransform) }));
const other = fit(laid, without, [
  ['C', 'C'],
  ['D', 'D'],
]).bTransform;
const turn = (Math.acos((other[0] + other[5] + other[10] - 1) / 2) * 180) / Math.PI;

const irons = (all) => [heme(all, 'B', 'FE'), heme(all, 'D', 'FE')];
const tips = (all) => [find(all, 'B', 143, 'CA'), find(all, 'D', 143, 'CA')];

/** The ring of one β chain's heme: its middle, and the way up from it, to the histidine that holds the iron. */
function ringOf(all) {
  const ring = all.filter(
    (a) => a.chain === 'B' && a.residue === 'HEM' && /^(?:N[A-D]|C[1-4][A-D]|CH[A-D])$/.test(a.name),
  );
  const center = middle(ring.map((a) => a.at));
  // (the plane by its nitrogens' two diagonals)
  const across = (p, q) => sub(heme(all, 'B', p), heme(all, 'B', q));
  const normal = unit(cross(across('NA', 'NC'), across('NB', 'ND')));
  const up = scale(normal, Math.sign(dot(sub(find(all, 'B', 92, 'NE2'), center), normal)));
  return { center, up, side: unit(across('NA', 'NC')) };
}

function numbers(all) {
  const { center, up } = ringOf(all);
  return {
    irons: Number(far(...irons(all)).toFixed(1)),
    // between the ends of the two β chains, across the middle
    gap: Number(far(...tips(all)).toFixed(1)),
    // how far the iron is out of the ring's plane
    iron: Number(dot(sub(irons(all)[0], center), up).toFixed(2)),
  };
}

// Where each view is seen from: one place for both shapes, so that only the molecule changes. The whole and the gap along
// the axis that turns one half into the other, the irons of the β chains side by side; the ring from its edge.
const ca = (chain) => middle(without.filter((a) => a.chain === chain && a.name === 'CA').map((a) => a.at));
const axis = unit(sub(middle([ca('B'), ca('D')]), middle([ca('A'), ca('C')])));
const level = unit(sub(irons(without)[1], irons(without)[0]));
const ring = ringOf(without);
const camera = (target, from, up, height) => {
  const short = (v) => v.map((x) => Number(x.toFixed(3)));
  return { target: short(target), from: short(from), up: short(up), height };
};

const shapes = {
  turn: Math.round(turn),
  carrying: { ...numbers(laid), matrix: [...half.bTransform].map((x) => Number(x.toFixed(5))) },
  without: numbers(without),
  views: {
    whole: camera(middle(['A', 'B', 'C', 'D'].map(ca)), axis, unit(cross(axis, level)), 74),
    iron: camera(add(ring.center, scale(ring.up, 1.5)), ring.side, ring.up, 15),
    gap: camera(middle(tips(without)), axis, unit(cross(axis, level)), 38),
  },
};
if (!Mat4.isRotationAndTranslation(half.bTransform)) throw new Error('The fit is no rotation');
await writeFile(new URL('../app/shapes.json', import.meta.url), `${JSON.stringify(shapes, undefined, 2)}\n`);
console.log(shapes, `the half fits to ${half.rmsd.toFixed(2)} Å`);
