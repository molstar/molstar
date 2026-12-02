/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import { EmptyLoci } from '@molstar/model/model/loci';
import type { InteractivityManager } from '@molstar/plugin/state/manager/interactivity';
import type { GestureLink } from '../../../behaviors/types.js';
import type { StructPluginInternals } from '../../../plugin.js';
import { DefaultStructPluginSpec } from '../../../spec-default.js';
import { testStructPlugin } from '../../../testing.js';
import { standInFonts, structOn } from '../../mvs/_test/stories.js';

// `snapshots.behavior.click-links` (plugin › Events › Bindings): a click on a visual that links, as MotM 1's "Start
// story" label (`snapshot_key: 'intro'`), shows its step; the bindings' focus never also takes it; one the behavior
// does not take (a modifier, the Select mode, the behavior off) is the plain click it is. Quick: two steps of the
// plugin's own; medium: the stories.

const NoModifiers = { shift: false, alt: false, control: false, meta: false };

/** The representation drawn with the props `snapshotKey: key`. */
function linking(q: StructPluginInternals, key: string) {
  for (const cell of q.host.engine.state.data.cells.values()) {
    const repr = (cell.obj?.data as { repr?: { props?: { snapshotKey?: string } } } | undefined)?.repr;
    if (repr?.props?.snapshotKey === key) return repr;
  }
  throw new Error(`no representation links to ${key}`);
}

/** The engine's click on `repr` (nothing of a structure picked: a label's shape; the engine's primary button). */
const clickOn = (repr: unknown, modifiers = NoModifiers) =>
  ({
    current: { loci: EmptyLoci, repr },
    button: 1,
    buttons: 1,
    modifiers,
  }) as unknown as InteractivityManager.ClickEvent;

/** A canvas click on a visual that links, with nothing of a structure picked. */
const linkClick = (q: StructPluginInternals, link: GestureLink, modifiers = NoModifiers) =>
  q.input.gesture({ surface: 'canvas', gesture: 'click', link, modifiers });

/** The default spec, no story: two steps of its own, the first shown. */
async function twoSteps() {
  q = (await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
  })) as StructPluginInternals;
  await q.commands.run('snapshot.add', { title: 'One' });
  await q.commands.run('snapshot.add', { title: 'Two' });
  await q.commands.run('snapshot.apply', { key: 'one' });
  await q.settle();
  return q;
}

/** The commands the next gestures run, by id. */
function heard(q: StructPluginInternals) {
  const ids: string[] = [];
  q.registry.listen('command', (e) => ids.push((e as { id: string }).id));
  return ids;
}

let restoreFonts: () => void;
beforeAll(() => {
  restoreFonts = standInFonts();
});
afterAll(() => restoreFonts());

let q: StructPluginInternals | undefined;
afterEach(async () => {
  await q?.dispose();
  q = undefined;
});

describe('a click on a visual that links', () => {
  it('shows its step; nothing focuses, nothing conflicts', async () => {
    const p = await twoSteps();
    const ids = heard(p);
    linkClick(p, { snapshotKey: 'two' });
    await p.settle();
    expect(p.models.snapshots.current.value).toBe('two');
    expect(ids).toEqual(['snapshot.follow-link']);
    expect(p.issues.value.map((i) => i.code)).not.toContain('struct.behavior.conflict');
  });

  it('one it does not take is a plain click: Select mode clears, a modifier extends, the behavior off is a click', async () => {
    const p = await twoSteps();
    const ids = heard(p);
    await p.commands.run('selection.set-mode', { mode: 'select' });
    linkClick(p, { snapshotKey: 'two' });
    await p.commands.run('selection.set-mode', { mode: 'interact' });
    linkClick(p, { snapshotKey: 'two' }, { ...NoModifiers, shift: true });
    await p.commands.run('behavior.set-enabled', { id: 'snapshots.behavior.click-links', on: false });
    linkClick(p, { snapshotKey: 'two' });
    await p.settle();
    expect(p.models.snapshots.current.value).toBe('one');
    // the gestures' own: a click on nothing in Select mode clears; shift extends (on nothing: no run); off: nothing
    expect(ids.filter((id) => !id.startsWith('selection.set-mode') && !id.startsWith('behavior.'))).toEqual([
      'selection.clear',
    ]);
  });

  it("a visual's link commands run as `link`; one that fails is said", async () => {
    const p = await twoSteps();
    const origins: string[] = [];
    p.registry.listen('command', (e) => {
      const c = e as { id: string; origin: string };
      if (c.id === 'snapshot.apply') origins.push(c.origin);
    });
    linkClick(p, { commands: { 'apply-snapshot': 'two' } });
    await p.settle();
    expect(p.models.snapshots.current.value).toBe('two');
    expect(origins).toEqual(['link']);
    linkClick(p, { commands: { cmd: 'snapshot.apply', key: 'nope' } });
    await p.settle();
    expect(p.issues.value.map((i) => i.code)).toContain('struct.snapshot.link-failed');
  });

  it("MotM 1's “Start story”, the engine's click on its label, shows its step", { tags: ['medium'] }, async () => {
    q = await structOn('motm1');
    const first = q.models.snapshots.current.value;
    const ids = heard(q);
    q.input.click(clickOn(linking(q, 'intro')));
    await q.settle();
    expect(first).not.toBe('intro');
    expect(q.models.snapshots.current.value).toBe('intro');
    expect(ids).toContain('snapshot.follow-link');
    expect(ids).not.toContain('focus.set');
  });

  it('Audio’s “Click to Play” label: the step its link commands name', { tags: ['medium'] }, async () => {
    q = await structOn('audio-example');
    q.input.click(clickOn({ props: { markdownCommands: { 'apply-snapshot': 'interlude' } } }));
    await q.settle();
    expect(q.models.snapshots.current.value).toBe('interlude');
  });
});
