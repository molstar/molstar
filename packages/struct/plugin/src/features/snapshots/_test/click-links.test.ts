/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import { EmptyLoci } from '@molstar/model/model/loci';
import type { InteractivityManager } from '@molstar/plugin/state/manager/interactivity';
import type { StructPluginInternals } from '../../../plugin.js';
import { standInFonts, structOn } from '../../mvs/_test/stories.js';

// `snapshots.behavior.click-links` (plugin › Events › Bindings): a click on a visual that links, as MotM 1's "Start
// story" label (`snapshot_key: 'intro'`), shows its step; the bindings' focus never also takes it.

const NoModifiers = { shift: false, alt: false, control: false, meta: false };

/** The representation drawn with the props `snapshotKey: key`. */
function linking(q: StructPluginInternals, key: string) {
  for (const cell of q.host.engine.state.data.cells.values()) {
    const repr = (cell.obj?.data as { repr?: { props?: { snapshotKey?: string } } } | undefined)?.repr;
    if (repr?.props?.snapshotKey === key) return repr;
  }
  throw new Error(`no representation links to ${key}`);
}

/** The engine's click on `repr` (nothing of a structure picked: a label's shape). */
const clickOn = (repr: unknown, modifiers = NoModifiers) =>
  ({
    current: { loci: EmptyLoci, repr },
    button: 1,
    buttons: 1,
    modifiers,
  }) as unknown as InteractivityManager.ClickEvent;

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

describe('a click on a label that links', () => {
  it("MotM 1's “Start story” shows its step; nothing focuses", { tags: ['medium'] }, async () => {
    q = await structOn('motm1');
    const first = q.models.snapshots.current.value;
    const commands: string[] = [];
    q.registry.listen('command', (e) => commands.push((e as { id: string }).id));
    q.input.click(clickOn(linking(q, 'intro')));
    await q.settle();
    expect(first).not.toBe('intro');
    expect(q.models.snapshots.current.value).toBe('intro');
    expect(commands).toContain('snapshot.apply');
    expect(commands).not.toContain('focus.set');
    expect(q.issues.value.map((i) => i.code)).not.toContain('struct.behavior.conflict');
  });

  it('runs nothing with a modifier, in the Select mode, or with the behavior off', async () => {
    q = await structOn('audio-example');
    const first = q.models.snapshots.current.value;
    const label = { props: { snapshotKey: 'interlude' } };
    q.input.click(clickOn(label, { ...NoModifiers, shift: true }));
    await q.commands.run('selection.set-mode', { mode: 'select' });
    q.input.click(clickOn(label));
    await q.commands.run('selection.set-mode', { mode: 'interact' });
    await q.commands.run('behavior.set-enabled', { id: 'snapshots.behavior.click-links', on: false });
    q.input.click(clickOn(label));
    await q.settle();
    expect(q.models.snapshots.current.value).toBe(first);
  });

  it("a visual's link commands run as `link`: an `apply-snapshot` shows that step", async () => {
    q = await structOn('audio-example');
    const origins: string[] = [];
    q.registry.listen('command', (e) => {
      const c = e as { id: string; origin: string };
      if (c.id === 'snapshot.apply') origins.push(c.origin);
    });
    // the story's own “Click to Play” label: its step, and audio (no player yet: refused, said)
    q.input.click(clickOn({ props: { markdownCommands: { 'apply-snapshot': 'interlude' } } }));
    await q.settle();
    expect(q.models.snapshots.current.value).toBe('interlude');
    expect(origins).toEqual(['link']);
    // one that fails is said, the others still run
    q.input.click(clickOn({ props: { markdownCommands: { cmd: 'snapshot.apply', key: 'nope' } } }));
    await q.settle();
    expect(q.issues.value.map((i) => i.code)).toContain('struct.snapshot.link-failed');
  });
});
