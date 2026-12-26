/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ModifiersKeys } from '@molstar/core/util/input/input-observer';
import { Vec2 } from '@molstar/core/math/linear-algebra';
import { EmptyLoci } from '@molstar/model/model/loci';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import type { StructCommand } from '../../commands/types.js';
import type { ClickEvent } from '../types.js';
import { testStructPlugin } from '../../testing.js';
import type { StructFeature } from '../../spec.js';
import {
  atomLoci,
  click,
  type PointerTestPlugin,
  pointerTestPlugin,
} from '../../features/hover/_test/pointer-fixture.js';
import { bindingFor, canonicalBinding, DefaultBindings } from '../bindings.js';

// `core.behavior.pointer-bindings` (plugin › Events › Bindings): a click runs its binding's command with its target,
// then `plugin.events.click` says what ran; the engine's own click behaviors are not composed. Each test clicks atoms
// of its own (two clicks on one residue within the double-click time are a double click, whatever the test).
const inspected: unknown[] = [];
const inspect: StructCommand<{ target: unknown }> = {
  id: 'host.inspect',
  title: 'Inspect',
  category: 'Host',
  effect: 'view',
  params: () => ({ target: PD.Value<unknown>(undefined) }),
  async run({ target }) {
    inspected.push(target);
    return { changed: true };
  },
};
const HostFeature: StructFeature = { id: 'host-tools', title: 'Host tools', commands: () => [inspect] };

let p: PointerTestPlugin;
const clicks: ClickEvent[] = [];
beforeAll(async () => {
  p = await pointerTestPlugin({ features: [HostFeature] });
  p.plugin.on('click', (e) => clicks.push(e));
});
afterAll(() => p.dispose());
afterEach(async () => {
  clicks.length = 0;
  inspected.length = 0;
  await p.plugin.behaviors.reset('core.behavior.pointer-bindings');
  await p.plugin.behaviors.update('core.behavior.pointer-bindings', { table: DefaultBindings });
  await p.run('selection.set-mode', { mode: 'interact' }).catch(() => undefined);
  await p.run('selection.clear').catch(() => undefined);
  await p.run('focus.clear').catch(() => undefined);
  vi.useRealTimers();
});

const focused = () => p.models.focus.current.value;
const selectedAtoms = () => p.models.selection.summary.value.count.atoms;

describe('pointer bindings', () => {
  it('a click in Interact focuses, in Select toggles', async () => {
    click(p.engine, atomLoci(p.structure, 30));
    await p.settle();
    expect(clicks.at(-1)).toMatchObject({ surface: 'canvas', count: 1, command: 'focus.toggle' });
    expect(clicks.at(-1)!.target?.structures).toEqual([p.structureRef]);
    expect(focused()).toBeDefined();
    expect(selectedAtoms()).toBe(0);

    await p.run('selection.set-mode', { mode: 'select' });
    click(p.engine, atomLoci(p.structure, 200));
    await p.settle();
    expect(clicks.at(-1)).toMatchObject({ command: 'selection.toggle' });
    // a residue, the select level
    expect(p.models.selection.summary.value.count.residues).toBe(1);
    expect(selectedAtoms()).toBeGreaterThan(1);
  });

  it('turning Select off keeps the selection; the next click focuses (EC-77)', async () => {
    await p.run('selection.set-mode', { mode: 'select' });
    click(p.engine, atomLoci(p.structure, 200));
    await p.settle();
    const kept = p.models.selection.summary.value.count.atoms;
    expect(kept).toBeGreaterThan(1);
    expect(focused()).toBeUndefined();
    await p.run('selection.set-mode', { mode: 'interact' });
    expect(p.models.selection.summary.value.count.atoms).toBe(kept);
    click(p.engine, atomLoci(p.structure, 400));
    await p.settle();
    expect(clicks.at(-1)).toMatchObject({ command: 'focus.toggle' });
    expect(focused()).toBeDefined();
    expect(p.models.selection.summary.value.count.atoms).toBe(kept);
  });

  it('Shift+click extends and Cmd/Ctrl+click toggles, in both modes; a click on nothing clears in Select', async () => {
    click(p.engine, atomLoci(p.structure, 300), { control: true });
    await p.settle();
    expect(clicks.at(-1)?.command).toBe('selection.toggle');
    expect(p.models.selection.summary.value.count.residues).toBe(1);
    click(p.engine, atomLoci(p.structure, 380), { shift: true });
    await p.settle();
    expect(clicks.at(-1)?.command).toBe('selection.extend');
    expect(p.models.selection.summary.value.count.residues).toBeGreaterThan(2);
    await p.run('selection.set-mode', { mode: 'select' });
    click(p.engine, undefined);
    await p.settle();
    expect(clicks.at(-1)).toMatchObject({ command: 'selection.clear', target: undefined });
    expect(selectedAtoms()).toBe(0);
  });

  it("Select mode is v5's: a click adds, a click on a selected part removes it, Shift toggles a range, nothing clears", async () => {
    // v5's `representation-select-loci`: click → toggle, Shift+click → toggle-extend, click on nothing → deselect all
    await p.run('selection.set-mode', { mode: 'select' });
    const residues = () => p.models.selection.summary.value.count.residues;
    const at = async (atom: number, mods?: { shift?: boolean }) => {
      click(p.engine, atomLoci(p.structure, atom), mods);
      await p.settle();
      return clicks.at(-1)?.command;
    };
    // three residues far apart (no two within a double click: each a first click)
    expect(await at(40)).toBe('selection.toggle');
    expect(await at(240)).toBe('selection.toggle');
    expect(await at(440)).toBe('selection.toggle');
    expect(residues()).toBe(3);
    // the second again: removed, the others kept
    await at(242);
    expect(residues()).toBe(2);
    const two = p.models.selection.summary.value.count.atoms;
    // Shift: from the last pick (the one removed) to a later residue, added as a range
    expect(await at(600, { shift: true })).toBe('selection.extend');
    const range = residues();
    expect(range).toBeGreaterThan(3);
    // Shift on the range's end again: the span (the end alone, the last pick) removed
    await at(602, { shift: true });
    expect(residues()).toBe(range - 1);
    expect(p.models.selection.summary.value.count.atoms).toBeGreaterThan(two);
    // a click on nothing clears
    click(p.engine, undefined);
    await p.settle();
    expect(clicks.at(-1)?.command).toBe('selection.clear');
    expect(residues()).toBe(0);
  });

  it('a gesture bound to `null` does nothing', async () => {
    await p.plugin.behaviors.update('core.behavior.pointer-bindings', { table: { 'canvas.click@interact': null } });
    click(p.engine, atomLoci(p.structure, 500));
    await p.settle();
    expect(clicks.at(-1)).toMatchObject({ surface: 'canvas', command: undefined });
    expect(focused()).toBeUndefined();
  });

  it('a gesture bound to a host’s command runs it, with the gesture’s target', async () => {
    await p.plugin.behaviors.update('core.behavior.pointer-bindings', {
      table: { 'scene.click': 'host.inspect', 'canvas.click+alt+ctrl@interact': 'host.inspect' },
    });
    const target = { structures: [p.structureRef], select: { address: 'A:5' } };
    p.plugin.input.gesture({ surface: 'scene', gesture: 'click', target });
    click(p.engine, atomLoci(p.structure, 560), { alt: true, control: true });
    await p.settle();
    expect(clicks.map((c) => c.command)).toEqual(['host.inspect', 'host.inspect']);
    expect(inspected[0]).toEqual(target);
    expect(inspected[1]).toMatchObject({ structures: [p.structureRef] });
  });

  it('the engine’s own click behaviors are off: not composed, and a click acts once, through the bindings', async () => {
    const own = p.plugin.host.behaviors.map((b) => b.id);
    for (const id of ['representation-select-loci', 'camera-focus-loci', 'representation-highlight-loci'])
      expect(own.some((x) => x.includes(id))).toBe(false);
    const cells = [...p.engine.state.behaviors.cells.values()].map((c) => c.transform.transformer.id);
    expect(cells.some((id) => /select-loci|focus-loci/.test(id))).toBe(false);
    // the engine's selection follows the model only: a Select-mode click selects one residue, once
    await p.run('selection.set-mode', { mode: 'select' });
    const runs: string[] = [];
    const off = p.plugin.on('command', (e) => runs.push(e.id));
    // an atom no other test clicked: never a double click's second
    click(p.engine, atomLoci(p.structure, 400));
    await p.settle();
    off();
    expect(runs).toEqual(['selection.toggle']);
    expect(p.models.selection.summary.value.count.residues).toBe(1);
  });

  it('a drag past the slop is no click; within it, a click (4 px with a mouse, 10 on touch)', async () => {
    const target = { structures: [p.structureRef], select: { address: 'A:5' } };
    const press = (dx: number, pointer: 'mouse' | 'touch' = 'mouse') =>
      p.plugin.input.gesture({
        surface: 'scene',
        gesture: 'click',
        target,
        down: [100, 100],
        page: [100 + dx, 100],
        pointer,
      });
    expect(press(6)).toEqual({ click: false });
    expect(press(6, 'touch').click).toBe(true);
    expect(press(12, 'touch')).toEqual({ click: false });
    expect(press(2).click).toBe(true);
    expect(clicks.length).toBe(2);
  });

  it('a double click is two clicks, each run at once, then the double’s binding', async () => {
    const loci = atomLoci(p.structure, 640);
    await p.run('selection.set-mode', { mode: 'select' });
    click(p.engine, loci);
    click(p.engine, loci);
    await p.settle();
    expect(clicks.map((c) => [c.count, c.command])).toEqual([
      [1, 'selection.toggle'],
      [2, 'selection.toggle'],
    ]);
    expect(focused()).toBeDefined();
    // v5's: the two clicks toggle in and out, so a double click focuses and leaves the selection as it was
    expect(selectedAtoms()).toBe(0);
  });

  it('a second click at the place of the first is its double, whatever is there by then; a moment later it is not', async () => {
    const at = (l: ReturnType<typeof atomLoci> | undefined, x: number, time: number, touch?: true) =>
      p.engine.behaviors.interaction.click.next({
        current: { loci: l ?? EmptyLoci },
        buttons: 1,
        button: 1,
        modifiers: ModifiersKeys.None,
        page: Vec2.create(x, 50),
        time,
        ...(touch ? { touch } : {}),
      } as never);
    await p.run('selection.set-mode', { mode: 'interact' });
    let time = performance.now();
    const run = async (gap: number, dx: number, touch?: true) => {
      p.plugin.input.forget();
      await p.run('focus.clear');
      time += 10_000;
      at(atomLoci(p.structure, 640), 50, time, touch);
      await p.settle();
      // the first click moved the camera: nothing is there now
      at(undefined, 50 + dx, time + gap, touch);
      await p.settle();
      return !!focused();
    };
    expect(await run(120, 0)).toBe(true);
    expect(await run(450, 3)).toBe(true);
    expect(await run(200, 20, true)).toBe(true);
    // a deliberate end: elsewhere at once, or in the same place after the double click's time
    expect(await run(120, 20)).toBe(false);
    expect(await run(520, 0)).toBe(false);
  });

  it('EC-390: a default binding whose command is not composed is skipped silently; a host’s is said once', async () => {
    const q = await testStructPlugin();
    try {
      expect(q.issues.value.filter((i) => i.code === 'struct.binding.missing-command')).toEqual([]);
      await q.behaviors.update('core.behavior.pointer-bindings', { table: { 'scene.click': 'host.absent' } });
      const issues = q.issues.value.filter((i) => i.code === 'struct.binding.missing-command');
      expect(issues).toHaveLength(1);
      expect(issues[0]).toMatchObject({ severity: 'info', code: 'struct.binding.missing-command' });
      expect(issues[0].message).toContain('scene.click → host.absent');
      expect(issues[0].message).not.toContain('focus.set');
    } finally {
      await q.dispose();
    }
  });

  it('a binding to a missing command runs nothing: a less specific key never takes over', async () => {
    // `pae.click+mod` (a key no other test uses: the table merges by entry) over `*.click+mod`
    await p.plugin.behaviors.update('core.behavior.pointer-bindings', { table: { 'pae.click+mod': 'host.absent' } });
    const target = { structures: [p.structureRef], select: { address: 'A:7' } };
    const mod = { shift: false, alt: false, control: true, meta: false };
    p.plugin.input.gesture({ surface: 'pae', gesture: 'click', target, modifiers: mod });
    await p.settle();
    expect(clicks.at(-1)).toMatchObject({ surface: 'pae', command: undefined });
    expect(selectedAtoms()).toBe(0);
  });

  it('keys are canonical: modifiers in one order, ctrl and cmd as mod; the surface’s over `*`, the mode’s over none', () => {
    expect(canonicalBinding('canvas.click+shift+ctrl@select')).toBe('canvas.click+mod+shift@select');
    expect(canonicalBinding('*.click+cmd')).toBe('*.click+mod');
    expect(canonicalBinding('nonsense')).toBeUndefined();
    const table = new Map<string, string | null>([
      ['*.click+mod', 'a'],
      ['scene.click+mod', 'b'],
      ['scene.click+mod@select', 'c'],
    ]);
    const g = (surface: string) => ({
      surface,
      gesture: 'click' as const,
      target: {},
      modifiers: { shift: false, alt: false, control: false, meta: true },
    });
    expect(bindingFor(table, g('canvas'), 'interact')).toBe('a');
    expect(bindingFor(table, g('scene'), 'interact')).toBe('b');
    expect(bindingFor(table, g('scene'), 'select')).toBe('c');
  });
});
