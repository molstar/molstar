/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, expect, it } from 'vitest';
import { type SceneTestPlugin, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import { DefaultStructPluginSpec } from '../../../spec-default.js';
import type { StructFeature } from '../../../spec.js';
import type { SavedFile, SessionOpenReport } from '../../../session/index.js';

// A MolViewSpec scene's own cells in a session (plugin › Session › Data): the runtime makes them, and is a chunk.

let a: SceneTestPlugin;
let b: SceneTestPlugin;
const make = () => sceneTestPlugin({ features: DefaultStructPluginSpec().features as StructFeature[] });
beforeAll(async () => {
  [a, b] = [await make(), await make()];
});
afterAll(async () => {
  await a.dispose();
  await b.dispose();
});

const Document = JSON.stringify({
  metadata: { version: '1', timestamp: '2026-01-01T00:00:00Z' },
  root: {
    kind: 'root',
    children: [
      {
        kind: 'primitives',
        params: { color: 'red' },
        children: [{ kind: 'primitive', params: { kind: 'tube', start: [0, 0, 0], end: [5, 0, 0], radius: 1 } }],
      },
    ],
  },
});
const cells = (p: SceneTestPlugin) =>
  [...p.engine.state.data.cells.values()].map((c) => `${c.transform.transformer.id} ${c.status}`);

it("a scene of primitives opens in a plugin that has not loaded MolViewSpec's runtime", async () => {
  await a.run('data.load-mvs', { data: Document });
  expect(cells(a).some((c) => c.startsWith('mvs.'))).toBe(true);
  const file = (await a.run<SavedFile>('session.save', { form: 'archive' })).data!;
  expect(file.issues).toEqual([]);
  const report = (await b.run<SessionOpenReport>('session.open', { file: { name: file.name, bytes: file.bytes } }))
    .data!;
  expect(report).toMatchObject({ placeholders: 0, issues: [] });
  expect(cells(b)).toEqual(cells(a));
});
