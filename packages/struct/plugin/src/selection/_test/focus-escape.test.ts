/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { clearFontAtlasCache, setCanvasModule } from '@molstar/graphics/geo/geometry/text/font-atlas';
import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import { fakeFont } from './font.js';
import {
  atomLoci,
  click,
  type PointerTestPlugin,
  pointerTestPlugin,
} from '../../features/hover/_test/pointer-fixture.js';
import { Keys } from '../../features/keys/index.js';
import { Measurement } from '../../features/measurement/index.js';
import { Tools } from '../../features/tools/index.js';

// Escape's last rung (plugin › Focus › Escape): `focus.escape`, the keymap's Escape in every scope (the canvas's
// through the bridge, a focused viewer's as `global`), after a tool: the focus first, the selection on the next press,
// then nothing.

let p: PointerTestPlugin;
beforeAll(async () => {
  fakeFont();
  p = await pointerTestPlugin({ features: [Tools, Measurement, Keys] });
});
afterAll(async () => {
  await p.dispose();
  setCanvasModule(undefined);
  clearFontAtlasCache();
});
afterEach(async () => {
  await p.run('tool.clear');
  await p.run('selection.set-mode', { mode: 'interact' });
  await p.run('selection.clear');
  await p.run('focus.clear');
  await p.settle();
});

const none = { shift: false, alt: false, control: false, meta: false };
const escape = async (scope = 'canvas') => {
  const command = p.plugin.input.keyInput('escape', none, scope);
  await p.settle();
  return command;
};

describe('focus.escape', () => {
  it('clears the focus, else the selection, one a press; with nothing, changes nothing', async () => {
    await p.run('selection.set', { target: 'ligand' });
    await p.run('focus.set', { target: 'A:5' });
    const r1 = await p.run('focus.escape');
    expect(r1).toMatchObject({ changed: true, message: 'Focus cleared' });
    expect(p.models.focus.current.value).toBeUndefined();
    expect(p.engine.managers.structure.focus.current).toBeUndefined();
    expect(p.models.selection.summary.value.count.atoms).toBeGreaterThan(0);
    const r2 = await p.run('focus.escape');
    expect(r2).toMatchObject({ changed: true, message: 'Selection cleared' });
    expect(p.models.selection.summary.value.count.atoms).toBe(0);
    expect((await p.run('focus.escape')).changed).toBe(false);
  });

  it('is the default Escape on the canvas and in the viewer: the focus, then the selection', async () => {
    click(p.engine, atomLoci(p.structure, 40));
    await p.settle();
    expect(p.models.focus.current.value).toBeDefined();
    await p.run('selection.set', { target: 'ligand' });
    expect(await escape()).toBe('focus.escape');
    expect(p.models.focus.current.value).toBeUndefined();
    expect(p.models.selection.summary.value.count.atoms).toBeGreaterThan(0);
    expect(await escape('global')).toBe('focus.escape');
    expect(p.models.selection.summary.value.count.atoms).toBe(0);
  });

  it('a tool takes Escape first: the focus and the selection stay until the next press', async () => {
    await p.run('focus.set', { target: 'A:5' });
    await p.run('tool.set', { tool: 'measure' });
    expect(await escape()).toBe('tool.escape');
    expect(p.models.tool.value).toBeUndefined();
    expect(p.models.focus.current.value).toBeDefined();
    expect(await escape()).toBe('focus.escape');
    expect(p.models.focus.current.value).toBeUndefined();
  });

  it('Help lists it: Escape, global', () => {
    const b = p.models.keys.keymap.value.bindings.find((x) => x.command === 'focus.escape');
    expect(b).toMatchObject({ keys: ['escape'], scope: 'global', layer: 'default' });
  });
});
