/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { openStoryOnLoad } from '../views/story/story-card-view.js';

// EC-58 in Node (viewer › Story): after a load that brought a story (a MolViewSpec with two snapshots), the Story card
// opens on its own; the person's own adds never open it, nor a load that leaves the list as it was, nor a story of one
// undescribed step.

let plugin: StructPlugin;
let opened = 0;
let stop: () => void;
beforeAll(async () => {
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    fixtures: ['1cbs_full.bcif'],
  });
  stop = openStoryOnLoad(plugin, () => opened++);
});
afterAll(async () => {
  stop();
  await plugin.dispose();
});

const Metadata = { version: '1', timestamp: '2026-01-01T00:00:00Z' };
const tree = {
  kind: 'root',
  children: [
    {
      kind: 'download',
      params: { url: 'fixture:1cbs_full.bcif' },
      children: [
        { kind: 'parse', params: { format: 'bcif' }, children: [{ kind: 'structure', params: { type: 'model' } }] },
      ],
    },
  ],
};
const mvs = (keys: readonly string[]) =>
  JSON.stringify(
    keys.length === 1
      ? { metadata: Metadata, root: tree }
      : {
          kind: 'multiple',
          metadata: Metadata,
          snapshots: keys.map((key) => ({ root: tree, metadata: { key, title: key.toUpperCase() } })),
        },
  );

describe('the Story card opens on its own after a story loads (EC-58)', () => {
  it("never on the person's own adds", async () => {
    await plugin.commands.run('snapshot.add', { title: 'One' });
    await plugin.commands.run('snapshot.add', { title: 'Two' });
    await plugin.settle();
    expect(opened).toBe(0);
  });

  it('a MolViewSpec story of two steps opens it', async () => {
    const r = await plugin.api.data.loadMvs({ data: mvs(['a', 'b']) });
    expect(r.ok ? 'ok' : r.message).toBe('ok');
    await plugin.settle();
    expect(plugin.models.snapshots.steps.value.map((s) => s.key)).toEqual(['a', 'b']);
    expect(opened).toBe(1);
  });

  it('a single undescribed view does not; nor a load that leaves the list', async () => {
    const r = await plugin.api.data.loadMvs({ data: mvs(['only']) });
    expect(r.ok).toBe(true);
    await plugin.settle();
    expect(plugin.models.snapshots.steps.value.length < 2 || plugin.models.snapshots.steps.value[0].key === 'a').toBe(
      true,
    );
    expect(opened).toBe(1);
    await plugin.api.data.loadEntry({ source: 'pdb', ids: ['1cbs'] }).catch(() => undefined);
    await plugin.settle();
    expect(opened).toBe(1);
  });
});
