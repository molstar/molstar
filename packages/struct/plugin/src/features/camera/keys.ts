/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The camera's keys (plugin › Canvas › Camera, Keys): the engine's trackball bindings (v5's), but for what a command of
// the plugin has a key for. Up and down are Page Up and Page Down, R and F being Reset's and Frame's; a letter moves the
// camera alone or with Shift (which boosts it), never with Ctrl, Alt or ⌘ (⌘S saves).

import { Binding } from '@molstar/core/util/binding';
import { ModifiersKeys } from '@molstar/core/util/input/input-observer';
import { DefaultTrackballBindings } from '@molstar/graphics/canvas3d/controls/trackball';

export type CameraBindings = typeof DefaultTrackballBindings;

const Letter = /^(Key[A-Z]|Page(Up|Down))$/;
const Shift = ModifiersKeys.create({ shift: true });

/** `binding` on `code` in place of its letter's, and only unmodified or with Shift. */
function plain(binding: Binding, code?: string): Binding {
  const triggers = binding.triggers.flatMap((t) => {
    const key = t.code && Letter.test(t.code) ? (code ?? t.code) : undefined;
    return key ? [Binding.TriggerKey(key as never, ModifiersKeys.None), Binding.TriggerKey(key as never, Shift)] : [t];
  });
  return { ...binding, triggers };
}

export function DefaultCameraBindings(): CameraBindings {
  const b = DefaultTrackballBindings;
  return {
    ...b,
    keyMoveForward: plain(b.keyMoveForward),
    keyMoveBack: plain(b.keyMoveBack),
    keyMoveLeft: plain(b.keyMoveLeft),
    keyMoveRight: plain(b.keyMoveRight),
    keyMoveUp: plain(b.keyMoveUp, 'PageUp'),
    keyMoveDown: plain(b.keyMoveDown, 'PageDown'),
    keyRollLeft: plain(b.keyRollLeft),
    keyRollRight: plain(b.keyRollRight),
  };
}
