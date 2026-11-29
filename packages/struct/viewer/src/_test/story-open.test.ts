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
/** Another document's tree (a cartoon over the polymer): steps of its own, never the first story's. */
const cartoon = {
  kind: 'root',
  children: [
    {
      kind: 'download',
      params: { url: 'fixture:1cbs_full.bcif' },
      children: [
        {
          kind: 'parse',
          params: { format: 'bcif' },
          children: [
            {
              kind: 'structure',
              params: { type: 'model' },
              children: [
                {
                  kind: 'component',
                  params: { selector: 'polymer' },
                  children: [{ kind: 'representation', params: { type: 'cartoon' } }],
                },
              ],
            },
          ],
        },
      ],
    },
  ],
};
/** A story of these steps, undescribed; none: a single view (no snapshots). */
const mvs = (keys?: readonly string[], root: object = tree) =>
  JSON.stringify(
    keys
      ? {
          kind: 'multiple',
          metadata: Metadata,
          snapshots: keys.map((key) => ({ root, metadata: { key, title: key.toUpperCase() } })),
        }
      : { metadata: Metadata, root },
  );

// each test builds on the story list the ones before it left: in file order whatever the shuffle
describe('the Story card opens on its own after a story loads (EC-58)', { shuffle: false }, () => {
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

  it('a story of one undescribed step does not, nor a single view (one undescribed step)', async () => {
    const r = await plugin.api.data.loadMvs({ data: mvs(['only'], cartoon) });
    expect(r.ok).toBe(true);
    await plugin.settle();
    expect(plugin.models.snapshots.steps.value.map((s) => [s.key, s.description])).toEqual([['only', '']]);
    expect(opened).toBe(1);
    expect((await plugin.api.data.loadMvs({ data: mvs() })).ok).toBe(true);
    await plugin.settle();
    // a single view is one undescribed step of its own
    expect(plugin.models.snapshots.steps.value.map((s) => [s.key, s.description])).toEqual([['step-1', '']]);
    expect(opened).toBe(1);
  });

  it('a list changed outside a load (an undo, a host), then a load that leaves it: no card', async () => {
    // the list changed by no snapshot.* run, as an undo or a host's own write does
    plugin.models.snapshots.add({ title: 'Undone back', description: 'A story' });
    plugin.models.snapshots.add({ title: 'Two' });
    const r = await plugin.api.data.loadUrl({ url: 'fixture:1cbs_full.bcif', copy: true });
    expect(r.ok ? 'ok' : r.message).toBe('ok');
    await plugin.settle();
    expect(opened).toBe(1);
  });
});
