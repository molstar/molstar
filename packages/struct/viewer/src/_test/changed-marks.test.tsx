/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin } from '@molstar/struct-plugin';
import { flush } from '@molstar/ui/dom';
import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import { defaultPlugin, microtasks, mountViewer } from './fixture.js';
import { failedCell } from './state-tree-fixture.js';

// The views changed out of sight (viewer › Layout, Changed marks): the Log under History on a warning or an error,
// Snapshots on a snapshot added from elsewhere, the State tree on a failed cell; never a view that shows.

let plugin: StructPlugin;
let m: Awaited<ReturnType<typeof mountViewer>> | undefined;
beforeAll(async () => {
  plugin = await defaultPlugin();
});
afterAll(async () => {
  await plugin?.dispose();
});
afterEach(async () => {
  await m?.close();
  m = undefined;
  await plugin.commands.run('session.clear', { confirm: true });
  await plugin.settle();
});

const open = async () => {
  m = await mountViewer(plugin);
  await microtasks();
  return m;
};
const changed = () => [...m!.viewer.shell.changedViews.changed.value].sort();
const show = async (view: string) => {
  await m!.viewer.run('view.open', { view });
  await microtasks();
  flush();
};
const warn = () => {
  plugin.models.log.write({ text: 'Skipped 3 residues', kind: 'warning', source: 'data', code: 'struct.test.skip' });
  plugin.models.log.flush();
};

describe('changed views', () => {
  it('what is there when the viewer starts is no change', async () => {
    warn();
    await open();
    expect(changed()).toEqual([]);
  });

  it('a warning or an error in the log marks History; info does not; showing it clears the mark', async () => {
    await open();
    plugin.models.log.write({ text: 'Loaded', kind: 'info' });
    plugin.models.log.flush();
    await microtasks();
    expect(changed()).toEqual([]);
    warn();
    await microtasks();
    expect(changed()).toEqual(['core.tab.history']);
    await show('core.tab.history');
    expect(changed()).toEqual([]);
  });

  it('a problem written while History shows is not marked', async () => {
    await open();
    await show('core.tab.history');
    warn();
    plugin.models.log.write({ text: 'Failed', kind: 'error', source: 'data' });
    plugin.models.log.flush();
    await microtasks();
    expect(changed()).toEqual([]);
  });

  it('a snapshot added from elsewhere marks Snapshots; one added while it shows does not', async () => {
    await open();
    await plugin.commands.run('snapshot.add', { title: 'From a command' });
    await microtasks();
    expect(changed()).toEqual(['core.tab.snapshots']);
    await show('core.tab.snapshots');
    expect(changed()).toEqual([]);
    await plugin.commands.run('snapshot.add', { title: 'In the view' });
    await microtasks();
    expect(changed()).toEqual([]);
  });

  it('a cell that fails marks the State tree; one that failed before the viewer did not', async () => {
    await failedCell(plugin);
    await open();
    expect(changed()).toEqual([]);
    await failedCell(plugin);
    await microtasks();
    // its failure is an error in the log too
    expect(changed()).toEqual(['core.tab.history', 'core.tab.state-tree']);
  });
});
