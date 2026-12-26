/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, expect, it } from 'vitest';
import type { StructPluginInternals } from '../../../plugin.js';
import { ccp4Map, testStructPlugin } from '../../../testing.js';
import { Volume } from '../index.js';

// A volume's picture that cannot be drawn is no change (plugin › Reporting › Errors: a failed cell fails the run).

let p: StructPluginInternals;
afterEach(() => p?.dispose());

it('a direct volume with no canvas: refused, and what was there stays', async () => {
  p = (await testStructPlugin({ features: [Volume] } as never)) as StructPluginInternals;
  const map = await p.api.data.loadVolume({ file: ccp4Map('blob.ccp4') });
  if (!map.ok) throw new Error(map.message);
  const { ref } = map.value!.made.find((m) => m.kind === 'volume-representation')!;
  const cell = () => p.host.engine.state.data.cells.get(ref)!;
  const steps = p.models.history.steps.value.length;
  const run = (id: string, args: object) => p.commands.run(id as never, args as never);
  const set = await run('volume.set-representation', { ref, type: 'direct-volume' });
  expect(set).toMatchObject({ ok: false });
  expect(set.message).toMatch(/needs a canvas/);
  const volume = map.value!.made.find((m) => m.kind === 'volume')!.ref;
  const added = await run('volume.add-representation', { volume, type: 'direct-volume' });
  expect(added).toMatchObject({ ok: false });
  expect(added.message).toMatch(/needs a canvas/);
  expect((cell().transform.params as { type: { name: string } }).type.name).toBe('isosurface');
  expect(cell().status).toBe('ok');
  expect(p.models.history.steps.value).toHaveLength(steps);
});
