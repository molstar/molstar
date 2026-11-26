/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import type { StructPlugin } from '../../../plugin.js';
import { DefaultStructPluginSpec } from '../../../spec-default.js';
import { testStructPlugin } from '../../../testing.js';

// `structure.apply-hierarchy` (plugin › Scene › Switches): v5's Source panel's hierarchy preset on a loaded structure,
// its trajectory's models made again by the preset, one undo step.

const cif = readFileSync(new URL('../../../../../../../data/examples/1cbs_updated.cif', import.meta.url), 'utf8');

let p: StructPlugin;
beforeAll(async () => {
  p = await testStructPlugin({ features: DefaultStructPluginSpec().features, replace: true });
});
afterAll(() => p.dispose());

const structures = () => p.models.scene.roots.value.filter((n) => n.kind === 'structure').map((n) => n.id);
const run = (id: string, args: object) =>
  (p.commands as unknown as { run(id: string, a: object): Promise<{ ok: boolean; value?: any; detail?: any }> }).run(
    id,
    args,
  );

describe('structure.apply-hierarchy', () => {
  it("re-applies a hierarchy preset to the structure's trajectory, one step; undo brings the structure back", async () => {
    await p.commands.run('session.clear', { confirm: true });
    await p.settle();
    const loaded = await p.api.data.loadData({ data: cif, format: 'mmcif' });
    if (!loaded.ok) throw new Error(loaded.message);
    await p.settle();
    const [first] = structures();
    const steps = p.models.history.steps.value.length;
    const r = await run('structure.apply-hierarchy', { structure: first, preset: 'preset-trajectory-unitcell' });
    await p.settle();
    if (!r.ok) throw new Error(JSON.stringify(r));
    expect(r.value.structures).toHaveLength(1);
    expect(structures()).toEqual(r.value.structures);
    expect(structures()).not.toContain(first);
    // the plugin's representation preset over what it made, in the same step
    expect(p.models.scene.children(structures()[0], 'components').value.length).toBeGreaterThan(0);
    expect(p.models.history.steps.value).toHaveLength(steps + 1);
    await p.commands.run('history.undo');
    await p.settle();
    expect(structures()).toEqual([first]);
  });

  it('a preset the engine lacks is refused, naming those there are', async () => {
    // independent of the order the tests run in
    if (!structures().length) {
      const loaded = await p.api.data.loadData({ data: cif, format: 'mmcif' });
      if (!loaded.ok) throw new Error(loaded.message);
      await p.settle();
    }
    const [s] = structures();
    const r = await run('structure.apply-hierarchy', { structure: s, preset: 'nowhere' });
    expect(r.ok).toBe(false);
    expect(r.detail).toMatchObject({ code: 'struct.structure.no-hierarchy' });
  });
});
