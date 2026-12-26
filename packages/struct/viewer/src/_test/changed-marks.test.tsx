/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin } from '@molstar/struct-plugin';
import { State } from '@molstar/core/reactive';
import { flush } from '@molstar/ui/dom';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { followChangedViews } from '../changed-marks.js';
import { defaultPlugin, load1cbs, microtasks, mountViewer } from './fixture.js';
import { broken, failedCell } from './state-tree-fixture.js';

// The views changed out of sight (viewer › Layout, Changed marks): the Log under History on a warning or an error,
// Snapshots on a snapshot added from elsewhere, Scene (and the state tree's button in it) on a failed cell; never a view that shows.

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

  it('a cell that fails marks Scene and its state tree’s button; one that failed before the viewer did not', async () => {
    await failedCell(plugin);
    await open();
    expect(changed()).toEqual([]);
    await failedCell(plugin);
    await microtasks();
    // its failure is an error in the log too
    expect(changed()).toEqual(['core.tab.history', 'core.tab.scene']);
    // Scene shown: its own mark goes, the button's stays until the state tree shows
    await show('core.tab.scene');
    const toggle = () => m!.el.querySelector('[data-state-tree-toggle]')!;
    expect(changed()).toEqual(['core.tab.history']);
    expect(toggle().getAttribute('data-changed')).toBe('');
    expect(toggle().getAttribute('aria-label')).toMatch(/^State tree.+/);
    await m!.viewer.run('view.state-tree');
    await microtasks();
    flush();
    expect(toggle().hasAttribute('data-changed')).toBe(false);
    expect(toggle().getAttribute('aria-label')).toBe('State tree');
    await failedCell(plugin);
    await microtasks();
    expect(m!.viewer.stateTree.changed.value).toBe(false);
  });

  it('a step the history restores is not from elsewhere; one added the moment it is done is', () => {
    const steps = new State<readonly { id: string }[]>([]);
    const history = { restoring: false };
    const fake = {
      models: { log: { entries: new State([]) }, snapshots: { steps }, history },
    } as unknown as StructPlugin;
    const marked: string[] = [];
    const stop = followChangedViews(fake, { markChanged: (ref) => void marked.push(ref) }, () => true);
    // an undo, a redo or a rolled-back run restoring: the engine's list follows it at once, inside the restore
    history.restoring = true;
    steps.set([{ id: 'restored' }]);
    history.restoring = false;
    expect(marked).toEqual([]);
    // nothing is held after it: an add from elsewhere is told at once, with no settle between
    steps.set([{ id: 'restored' }, { id: 'added' }]);
    expect(marked).toEqual(['core.tab.snapshots']);
    stop();
  });

  it('two writes told as one (a batch) still tell a cell that failed in the first', () => {
    const revision = new State({ revision: 1, changed: [] as string[], removed: [] as string[] });
    let failed: string[] = [];
    const fake = {
      models: {
        log: { entries: new State([]) },
        stateTree: { revision, failedAmong: () => failed },
      },
    } as unknown as StructPlugin;
    const marked: string[] = [];
    const stop = followChangedViews(fake, { markChanged: (ref) => void marked.push(ref) }, () => true, {
      there: true,
      failing: () => {},
    });
    // the first write failed `a`; the batch tells only the second, whose changed list lacks it
    failed = ['a'];
    revision.set({ revision: 3, changed: ['b'], removed: [] });
    expect(marked).toEqual(['core.tab.scene']);
    stop();
  });

  it('the state tree’s button is marked while a cell that failed since is failed still', async () => {
    await open();
    await show('core.tab.scene');
    const { changed: marked } = m!.viewer.stateTree;
    const one = await failedCell(plugin);
    const two = await failedCell(plugin);
    await microtasks();
    expect(marked.value).toBe(true);
    await plugin.commands.run('state.remove', { ref: one } as never);
    await microtasks();
    expect(marked.value).toBe(true);
    broken.fail = false;
    await plugin.commands.run('state.update', { ref: two, params: {}, force: true } as never);
    await microtasks();
    broken.fail = true;
    expect(marked.value).toBe(false);
  });

  it('the State tree derives no node list while it is not shown, and a failure is still told', async () => {
    await open();
    const nodes = vi.spyOn(plugin.models.stateTree, 'nodes', 'get');
    await load1cbs(plugin);
    await failedCell(plugin);
    await microtasks();
    expect(changed()).toContain('core.tab.scene');
    expect(nodes).not.toHaveBeenCalled();
  });

  it('stopping the follower stops the marks', async () => {
    const marked: string[] = [];
    const stop = followChangedViews(plugin, { markChanged: (ref) => void marked.push(ref) }, () => true);
    warn();
    await microtasks();
    expect(marked).toEqual(['core.tab.history']);
    stop();
    warn();
    plugin.models.log.write({ text: 'Failed', kind: 'error', source: 'data' });
    plugin.models.log.flush();
    await plugin.commands.run('snapshot.add', { title: 'After' });
    await failedCell(plugin);
    await microtasks();
    expect(marked).toEqual(['core.tab.history']);
  });

  it('closing the viewer stops its marks', async () => {
    await open();
    const shell = m!.viewer.shell;
    const mark = vi.spyOn(shell, 'markChanged');
    await m!.close();
    m = undefined;
    warn();
    await plugin.commands.run('snapshot.add', { title: 'After close' });
    await failedCell(plugin);
    await microtasks();
    // none of the three followers is left listening: the log, the snapshots, the state tree
    expect(mark).not.toHaveBeenCalled();
  });
});
