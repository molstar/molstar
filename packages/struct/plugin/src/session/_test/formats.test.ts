/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */
// @vitest-environment node

import { readFileSync } from 'node:fs';
import { StateTransform, StateTransformer } from '@molstar/core/state';
import type { PluginContext } from '@molstar/engine/context';
import { PluginStateObject } from '@molstar/engine/state/objects';
import { afterAll, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import type { LoadResult } from '../../load/types.js';
import { clearScene, type SceneTestPlugin, sceneTestPlugin } from '../../models/_test/scene-fixture.js';
import { DefaultStructPluginSpec } from '../../spec-default.js';
import { testSecurityDefaults } from '../../security/policy.js';
import type { StructFeature } from '../../spec.js';
import { ccp4Map, cellPackCif, densityServerCif, framesSimularium, picksStar, recordingAssets } from '../../testing.js';
import type { SavedFile, SessionOpenReport } from '../index.js';

// Every format the default composition reads, saved and opened again in another plugin (plugin › Session › Data): the
// same tree, nothing a placeholder. A format added to the composition without a file here fails the first test.

const example = (name: string) =>
  new Uint8Array(readFileSync(new URL(`../../../../../../data/examples/${name}`, import.meta.url)));

const Pdb = [
  ...[0, 1, 2].map(
    (i) =>
      `ATOM  ${String(i + 1).padStart(5)}  CA  ALA A${String(i + 1).padStart(4)}    ${(i * 3.8).toFixed(3).padStart(8)}   0.000   0.000  1.00 10.00           C  `,
  ),
  'END',
].join('\n');
/** PDBQT and PQR: the charge and the type or the radius in their own columns. */
const Pdbqt = Pdb.replace(/ {11}C {2}$/gm, '    +0.100 C ');
const Pqr = [0, 1, 2]
  .map(
    (i) =>
      `ATOM  ${String(i + 1).padStart(5)}  CA  ALA A${String(i + 1).padStart(4)}    ${(i * 3.8).toFixed(3).padStart(8)}   0.000   0.000  0.100 1.7000`,
  )
  .join('\n');
const Mol = `m
  x

  2  1  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.2000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  2  0  0  0  0
M  END
`;
const LammpsData = `LAMMPS data file

2 atoms
1 atom types
1 bonds

-5.0 5.0 xlo xhi
-5.0 5.0 ylo yhi
-5.0 5.0 zlo zhi

Masses

1 15.9994

Atoms # full

1 1 1 -0.834 0.0 0.0 0.0
2 1 1 0.417 0.9572 0.0 0.0

Bonds

1 1 1 2
`;
const LammpsDump = `ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
2
ITEM: BOX BOUNDS pp pp pp
-5.0 5.0
-5.0 5.0
-5.0 5.0
ITEM: ATOMS id mol type x y z
1 1 1 0.0 0.0 0.0
2 1 1 1.0 0.0 0.0
`;
const Psf = `PSF

       1 !NTITLE
* TWO ATOMS

       2 !NATOM
       1 A    1    ALA  CA     22   0.700000E-01   12.0110           0
       2 A    1    ALA  C      20   0.510000       12.0110           0

       1 !NBOND: bonds
       1       2
`;
const Top = `[ moleculetype ]
ION 1

[ atoms ]
1 NA 1 NA NA 1 1.0 22.99

[ system ]
An ion

[ molecules ]
ION 1
`;
const Dx = `object 1 class gridpositions counts 2 2 2
origin -1.0 -2.0 0.5
delta 0.5 0 0
delta 0 0.25 0
delta 0 0 2.0
object 2 class gridconnections counts 2 2 2
object 3 class array type double rank 0 items 8 data follows
1.0 2.0 -3.5
4.0e-1 5 6
7 8
attribute "dep" string "positions"
`;
const Cube = `A test
 Density
    2   -1.000000   -2.000000    0.500000
    2    0.500000    0.000000    0.000000
    2    0.000000    0.500000    0.000000
    3    0.000000    0.000000    0.500000
    8    8.000000    0.000000    0.000000    0.221665
    1    1.000000    0.000000    1.430901   -0.886658
 1.00000E-01 -2.0E+00 3.5
  4.0 5.0 6.0
 7.0 8.0
 9.0 10.0 11.0  1.2e-3
`;
const Tbl = [100, 40]
  .map((x, i) => `${i + 1} 1 1 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 7 0 1 0 ${x} 50 60 0 0 0 0 0 0 0 0 0 6.5`)
  .join('\n');
const Ndjson = [1, 40].map((x) => JSON.stringify({ type: 'point', location: { x, y: 2, z: 3 } })).join('\n');
/** Big-endian 32-bit words, each an integer or (as `{ f }`) a float. */
function words(...values: (number | { f: number })[]): Uint8Array {
  const out = new DataView(new ArrayBuffer(values.length * 4));
  values.forEach((v, i) => (typeof v === 'number' ? out.setInt32(i * 4, v) : out.setFloat32(i * 4, v.f)));
  return new Uint8Array(out.buffer);
}
const Box = [1, 0, 0, 0, 1, 0, 0, 0, 1].map((f) => ({ f }));
const Atoms = [0, 0, 0, 1, 0, 0].map((f) => ({ f }));
/** Gromacs's frames of two atoms: an XTC's (nine atoms or fewer are not compressed), a TRR's. */
const Xtc = () => words(1995, 2, 0, { f: 0 }, ...Box, 2, ...Atoms);
const Trr = () => words(1993, 13, 4, 0, 0, 0, 36, 0, 0, 0, 0, 24, 0, 0, 2, 0, 0, { f: 0 }, { f: 0 }, ...Box, ...Atoms);
/** A DSN6 map of one 8³ brick, its values a ramp. */
function dsn6(): Uint8Array {
  const out = new Uint8Array(1024);
  const header = new DataView(out.buffer);
  [0, 0, 0, 8, 8, 8, 8, 8, 8, 800, 800, 800, 9000, 9000, 9000, 100, 0, 100, 100].forEach((v, i) =>
    header.setInt16(i * 2, v),
  );
  for (let i = 0; i < 512; i++) out[512 + i] = i % 256;
  return out;
}
/** An EM motive list: 20 rows a particle, floats. */
function em(): Uint8Array {
  const out = new Uint8Array(512 + 2 * 20 * 4);
  const view = new DataView(out.buffer);
  out.set([6, 0, 0, 5]);
  [20, 2, 1].forEach((d, i) => view.setInt32(4 + i * 4, d, true));
  for (let i = 0; i < 2; i++) for (let k = 7; k < 10; k++) view.setFloat32(512 + (i * 20 + k) * 4, 10 + 30 * i, true);
  return out;
}

/** A small file of each format: `reader` where it draws nothing alone, so its reader is run as a trajectory's load does. */
interface Fixture {
  readonly data: string | Uint8Array | (() => Promise<Uint8Array> | Uint8Array);
  readonly reader?: boolean;
  /** Runs in the quick lane: one of each family. */
  readonly quick?: boolean;
}
const Fixtures: Readonly<Record<string, Fixture>> = {
  mmcif: { data: () => example('ins1.cif') },
  cifCore: { data: () => example('867861-core.cif') },
  pdb: { data: Pdb, quick: true },
  pdbqt: { data: Pdbqt },
  pqr: { data: Pqr },
  gro: { data: () => example('test.gro') },
  xyz: { data: '2\nwater\nO 0 0 0\nH 0 0.76 -0.47\n' },
  lammps_data: { data: LammpsData },
  lammps_traj_data: { data: LammpsDump },
  mol: { data: Mol },
  sdf: { data: `${Mol}$$$$\n` },
  mol2: { data: () => example('adrenalin.mol2') },
  psf: { data: Psf, reader: true, quick: true },
  prmtop: { data: () => example('trajectory/protein.parm7'), reader: true },
  top: { data: Top, reader: true },
  dcd: { data: () => example('trajectory/protein.dcd'), reader: true },
  xtc: { data: Xtc, reader: true, quick: true },
  trr: { data: Trr, reader: true },
  nctraj: { data: () => example('trajectory/protein.nc'), reader: true },
  lammpstrj: { data: LammpsDump, reader: true },
  xsc: { data: '0 40 0 0 0 40 0 0 0 40 5 -3 2\n', reader: true },
  ccp4: { data: () => ccp4Map('map', { n: 6 }).bytes, quick: true },
  dsn6: { data: dsn6 },
  cube: { data: Cube },
  dx: { data: Dx },
  dscif: { data: () => densityServerCif({ n: 6 }) },
  relion_star_particles: { data: picksStar(2), quick: true },
  dynamo_tbl_particles: { data: Tbl },
  cryoet_ndjson_particles: { data: Ndjson },
  artiatomi_em_particles: { data: em },
  mmcif_particles: { data: cellPackCif() },
  simularium_particles: { data: new TextEncoder().encode(framesSimularium(2, 2)) },
  particle_pack: {
    data: async () => {
      const { writeParticlePack } = await import('@molstar/model/formats/particles/pack');
      const { createParticleListFromCryoEtDataPortalNdjson } = await import('@molstar/model/formats/particles/ndjson');
      const { parseCryoEtDataPortalNdjson } = await import('@molstar/io/reader/cryoet/ndjson');
      const parsed = await parseCryoEtDataPortalNdjson(Ndjson).run();
      if (parsed.isError) throw new Error(parsed.message);
      return writeParticlePack(createParticleListFromCryoEtDataPortalNdjson(parsed.result, { pixelSize: 1 }));
    },
  },
};

/** What the links read now. */
let served: string | Uint8Array | undefined;
const plugin = () =>
  sceneTestPlugin({
    features: DefaultStructPluginSpec().features as StructFeature[],
    config: { security: { test: testSecurityDefaults({ hosts: ['files.test'] }) } },
    assets: recordingAssets(() => served),
  });

let a: SceneTestPlugin;
let b: SceneTestPlugin;
beforeAll(async () => {
  [a, b] = [await plugin(), await plugin()];
});
afterAll(async () => {
  await a.dispose();
  await b.dispose();
});
beforeEach(async () => {
  for (const p of [a, b]) {
    await p.run('session.clear', { confirm: true });
    await clearScene(p.engine);
  }
});

/** The raw data loaded, as it is now: what a session saves. */
function rawBytes(engine: PluginContext): Uint8Array[] {
  const out: Uint8Array[] = [];
  for (const { obj } of engine.state.data.cells.values()) {
    const data: unknown = obj?.data;
    if (data instanceof Uint8Array) out.push(data.slice());
  }
  return out;
}

/** The tree's cells in order: each its transformer, its parent's, its status. */
function treeOf(engine: PluginContext): string[] {
  const { tree, cells } = engine.state.data;
  const out: string[] = [];
  const visit = (ref: string, depth: number) => {
    if (ref !== StateTransform.RootRef) {
      const cell = cells.get(ref)!;
      out.push(`${' '.repeat(depth)}${cell.transform.transformer.id} ${cell.status}`);
    }
    for (const c of tree.children.get(ref)?.values() ?? []) visit(c, depth + 1);
  };
  visit(StateTransform.RootRef, -1);
  return out;
}

it('has a file of every format the default composition reads', () => {
  expect(Object.keys(Fixtures).sort()).toEqual(a.engine.dataFormats.options.map(([name]) => name).sort());
});

/** Its bytes, then in a new plugin: the tree of `a` as it is, with nothing lost and nothing said. */
async function savedAndOpened(form: 'archive' | 'tree'): Promise<void> {
  const saved = treeOf(a.engine);
  expect(saved.length).toBeGreaterThan(1);
  expect(saved.filter((c) => !c.endsWith(' ok'))).toEqual([]);
  const file = (await a.run<SavedFile>('session.save', { form })).data!;
  expect(file.issues).toEqual([]);
  const report = (await b.run<SessionOpenReport>('session.open', { file: { name: file.name, bytes: file.bytes } }))
    .data!;
  expect(report.issues).toEqual([]);
  expect(report.placeholders).toBe(0);
  expect(treeOf(b.engine)).toEqual(saved);
}

describe('a session of each format opens as it was saved', () => {
  for (const [format, { data: made, reader, quick }] of Object.entries(Fixtures)) {
    const tags = quick ? [] : ['medium'];
    const read = async () => (typeof made === 'function' ? await made() : made);
    it(`${format}, its data in the file`, { tags }, async () => {
      const data = await read();
      // a reader that turned the bytes around in place would save them turned
      const bytes = typeof data === 'string' ? undefined : data.slice();
      if (reader) {
        const cell = await a.engine.builders.data.rawData({ data: data as Uint8Array<ArrayBuffer>, label: format });
        await a.engine.dataFormats.get(format)!.parse(a.engine, cell);
      } else await a.run<LoadResult>('data.load-data', { data, format });
      if (bytes) expect(rawBytes(a.engine)).toEqual([bytes]);
      await savedAndOpened('archive');
      if (bytes) expect(rawBytes(b.engine)).toEqual([bytes]);
    });
    it(`${format}, by its link`, { tags }, async () => {
      const data = await read();
      const url = `https://files.test/${format}`;
      served = data;
      const isBinary = typeof data !== 'string';
      if (reader) {
        const cell = await a.engine.builders.data.download({ url, isBinary });
        await a.engine.dataFormats.get(format)!.parse(a.engine, cell);
      } else await a.run<LoadResult>('data.load-url', { url, format, binary: isBinary });
      await savedAndOpened('tree');
    });
  }
});

it('a cell nothing lists for sessions is said by the save: it would open as a placeholder', async () => {
  const Unlisted = StateTransformer.builderFactory('test-session')({
    name: 'unlisted',
    from: PluginStateObject.Root,
    to: PluginStateObject.Data.String,
  })({ apply: () => new PluginStateObject.Data.String('x') });
  await a.engine.build().toRoot().apply(Unlisted).commit();
  const file = (await a.run<SavedFile>('session.save', { form: 'tree' })).data!;
  expect(file.issues).toMatchObject([{ code: 'struct.session.unlisted-kind', severity: 'warning' }]);
  expect(file.issues[0].message).toContain('test-session:unlisted');
});
