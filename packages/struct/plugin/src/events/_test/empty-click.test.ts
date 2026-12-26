/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import { standInCanvasHost } from '../../features/canvas/_test/stand-in.js';
import {
  atomLoci,
  click,
  type PointerTestPlugin,
  pointerTestPlugin,
} from '../../features/hover/_test/pointer-fixture.js';
import type { ClickEvent } from '../types.js';

// A click on nothing (plugin › Events › Bindings), as v5's: never an error. Interact resets the camera; Select clears
// the selection (Cmd/Ctrl resets there); a double click on nothing resets the camera in both modes.
let p: PointerTestPlugin;
let standIn: ReturnType<typeof standInCanvasHost>;
const clicks: ClickEvent[] = [];
const errors: string[] = [];
beforeAll(async () => {
  p = await pointerTestPlugin();
  standIn = standInCanvasHost();
  await p.plugin.attachCanvas(standIn.host);
  p.plugin.on('click', (e) => clicks.push(e));
  p.plugin.events.log.subscribe((e) => {
    if (e.level === 'error') errors.push(e.text);
  });
});
afterAll(() => p.dispose());
afterEach(async () => {
  await p.run('selection.set-mode', { mode: 'interact' });
  await p.run('selection.clear').catch(() => undefined);
  // past the double-click time: the next test's first click is a first
  p.plugin.input.forget();
  clicks.length = 0;
  errors.length = 0;
  standIn.moves.length = 0;
});

const commands = () => clicks.map((c) => c.command);

describe('a click on nothing', () => {
  it('in Interact resets the camera', async () => {
    click(p.engine, undefined);
    await p.settle();
    expect(commands()).toEqual(['camera.reset']);
    expect(standIn.moves).toHaveLength(1);
    expect(errors).toEqual([]);
  });

  it('says it is made in passing; a click on something and the same command by a key are not', async () => {
    const seen: [string, boolean][] = [];
    const sub = p.plugin.events.command.subscribe((e) => seen.push([e.id, !!e.passing]));
    click(p.engine, undefined);
    await p.settle();
    p.plugin.input.forget();
    await p.run('camera.reset');
    click(p.engine, atomLoci(p.structure, 100));
    await p.settle();
    sub.unsubscribe();
    expect(seen.filter(([id]) => /camera.reset|focus/.test(id))).toEqual([
      ['camera.reset', true],
      ['camera.reset', false],
      ['focus.toggle', false],
    ]);
    await p.run('focus.clear');
  });

  it('in Select clears the selection; with Cmd/Ctrl resets the camera', async () => {
    await p.run('selection.set-mode', { mode: 'select' });
    click(p.engine, atomLoci(p.structure, 100));
    await p.settle();
    expect(p.models.selection.summary.value.count.atoms).toBeGreaterThan(0);
    p.plugin.input.forget();
    click(p.engine, undefined);
    await p.settle();
    expect(commands().at(-1)).toBe('selection.clear');
    expect(p.models.selection.summary.value.count.atoms).toBe(0);
    expect(standIn.moves).toHaveLength(0);
    p.plugin.input.forget();
    click(p.engine, undefined, { control: true });
    await p.settle();
    expect(commands().at(-1)).toBe('camera.reset');
    expect(standIn.moves).toHaveLength(1);
    expect(errors).toEqual([]);
  });

  for (const mode of ['interact', 'select'] as const) {
    it(`a right click on nothing in ${mode} changes nothing: it is the canvas menu's`, async () => {
      await p.run('selection.set-mode', { mode });
      await p.run('selection.set', { target: 'A:5' });
      const atoms = p.models.selection.summary.value.count.atoms;
      p.engine.behaviors.interaction.click.next({
        current: { loci: { kind: 'empty-loci' } },
        buttons: 2,
        button: 2,
        modifiers: { shift: false, alt: false, control: false, meta: false },
      });
      await p.settle();
      expect(clicks).toEqual([]);
      expect(standIn.moves).toHaveLength(0);
      expect(p.models.selection.summary.value.count.atoms).toBe(atoms);
    });

    it(`a double click on nothing resets the camera in ${mode}`, async () => {
      await p.run('selection.set-mode', { mode });
      const ran: string[] = [];
      const sub = p.plugin.events.command.subscribe((e) => ran.push(e.id));
      click(p.engine, undefined);
      click(p.engine, undefined);
      await p.settle();
      // the second click runs only the double's binding, and not the first click's command again: Interact one
      // reset; Select one clear, then one reset
      expect(clicks.at(-1)?.count).toBe(2);
      sub.unsubscribe();
      expect(ran).toEqual(mode === 'interact' ? ['camera.reset'] : ['selection.clear', 'camera.reset']);
      expect(standIn.moves).toHaveLength(1);
      expect(errors).toEqual([]);
    });
  }
});
