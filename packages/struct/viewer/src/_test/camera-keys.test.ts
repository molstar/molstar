// @vitest-environment jsdom
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// No key does two things (plugin › Canvas › Camera, Keys): the camera's own keys against every key of Struct*'s
// commands, on the canvas and everywhere.

import { Binding } from '@molstar/core/util/binding';
import { ModifiersKeys } from '@molstar/core/util/input/input-observer';
import type { StructPlugin } from '@molstar/struct-plugin';
import { afterAll, beforeAll, expect, it } from 'vitest';
import { defaultPlugin } from './fixture.js';

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
});
afterAll(() => plugin.dispose());

/** A chord as the canvas's key input gives it, in each way it can be pressed. */
function pressed(chord: string) {
  const parts = chord.split('+');
  const key = parts.pop()!;
  const code = /^[a-z]$/.test(key)
    ? `Key${key.toUpperCase()}`
    : key.replace(
        /^(arrow|page)?(.)(.*)$/,
        (_, p, a, b) => `${p ? p[0].toUpperCase() + p.slice(1) : ''}${a.toUpperCase()}${b}`,
      );
  const has = (m: string) => parts.includes(m);
  const mods = has('mod') ? [{ control: true }, { meta: true }] : [{}];
  return mods.map((m) => ({
    key,
    code: key === ' ' || key === 'space' ? 'Space' : code,
    modifiers: ModifiersKeys.create({ shift: has('shift'), alt: has('alt'), ...m }),
  }));
}

it('none of the camera’s keys is a command’s', () => {
  const keyed = plugin.models.keys.keymap.value.bindings;
  expect(keyed.length).toBeGreaterThan(8);
  const twice: string[] = [];
  for (const b of keyed)
    for (const chord of b.keys)
      for (const p of pressed(chord))
        for (const [name, binding] of Object.entries(plugin.config.camera.bindings))
          if (Binding.matchKey(binding, p.code, p.modifiers, p.key)) twice.push(`${chord}: ${b.command}, ${name}`);
  expect(twice).toEqual([]);
});

it('up and down are Page Up and Page Down; the engine’s others stay', () => {
  const { bindings } = plugin.config.camera;
  const plain = ModifiersKeys.create();
  const on = (b: Binding, code: string) => Binding.matchKey(b, code, plain, '');
  expect([on(bindings.keyMoveUp, 'PageUp'), on(bindings.keyMoveDown, 'PageDown')]).toEqual([true, true]);
  expect([on(bindings.keyMoveUp, 'KeyR'), on(bindings.keyMoveDown, 'KeyF')]).toEqual([false, false]);
  expect([on(bindings.keyMoveForward, 'KeyW'), on(bindings.keyRollLeft, 'KeyQ')]).toEqual([true, true]);
});
