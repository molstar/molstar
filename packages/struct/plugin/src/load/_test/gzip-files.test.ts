/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */
// @vitest-environment node

// Gzipped files open as those read by an address do; a file that is not its format says why (plugin › Loading › Opening files).

import { readFileSync } from 'node:fs';
import { gzipSync } from 'node:zlib';
import { afterEach, expect, it } from 'vitest';
import { type SceneTestPlugin, sceneTestPlugin } from '../../models/_test/scene-fixture.js';
import { DefaultStructPluginSpec } from '../../spec-default.js';
import type { StructFeature } from '../../spec.js';
import { picksStar } from '../../testing.js';
import type { LoadFilesResult } from '../types.js';

const gz = (name: string, data: string | Uint8Array) => ({ name, bytes: new Uint8Array(gzipSync(data)) });
const atom = (i: number, name: string, x: number) =>
  `ATOM  ${String(i).padStart(5)}  ${name.padEnd(3)} ALA A   1    ${x.toFixed(3).padStart(8)}   0.000   0.000  1.00 10.00           C  `;
const Pdb = `${atom(1, 'CA', 0)}\n${atom(2, 'CB', 1.5)}\nEND\n`;
const cif = () => readFileSync(new URL('../../../../../../data/examples/1crn.cif', import.meta.url));

let p: SceneTestPlugin | undefined;
afterEach(async () => {
  await p?.dispose();
  p = undefined;
});
const make = async (dataFileBytes?: number) => {
  p = await sceneTestPlugin({
    features: DefaultStructPluginSpec().features as StructFeature[],
    ...(dataFileBytes ? { config: { security: { bounds: { dataFileBytes } } } } : {}),
  });
  return p;
};
const open = (q: SceneTestPlugin, ...files: { name: string; bytes: Uint8Array }[]) =>
  q.plugin.commands.run('data.load-files' as never, { files } as never) as Promise<{
    ok: boolean;
    value?: LoadFilesResult;
    message?: string;
    detail?: { code?: string };
  }>;

it('a gzipped PDB, mmCIF and STAR file open as their own', async () => {
  const q = await make();
  const r = await open(q, gz('a.pdb.gz', Pdb), gz('1crn.cif.gz', cif()), gz('picks.star.gz', picksStar(2)));
  expect(r).toMatchObject({ ok: true, value: { issues: [] } });
  expect(r.value!.opened.map((o) => o.as)).toEqual(['data', 'data', 'data']);
  expect(q.models.scene.roots.value.map((n) => n.kind).sort()).toEqual(['particles', 'structure', 'structure']);
});

it('one that inflates past the bound is refused', async () => {
  const q = await make(100_000);
  expect(await open(q, gz('a.pdb.gz', `${Pdb}${' '.repeat(200_000)}`))).toMatchObject({
    ok: false,
    detail: { code: 'struct.security.bound-exceeded' },
  });
});

it('a STAR text that is no particle list says so, never a node’s id', async () => {
  const q = await make();
  const r = await open(q, { name: 'bad.star', bytes: new TextEncoder().encode('hello, not a star file') });
  expect(r).toMatchObject({ ok: false, detail: { code: 'struct.data.unreadable' } });
  expect(r.message).not.toMatch(/find node/i);
});
