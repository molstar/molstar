/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type ModifierState, modifiersOf } from '@molstar/seq-viewer/bindings';
import type { KeyState } from './input-types.js';

function platformIsMac(): boolean {
  return typeof navigator !== 'undefined' && /Mac|iPhone|iPad/.test(navigator.platform ?? '');
}

/** The modifiers the input reads: the platform's and the Space key, in one reused record. */
export class ModifierKeys {
  /** Cmd is `mod` on macOS, Ctrl elsewhere. */
  mac = platformIsMac();
  space = false;
  /** Space was held while a drag began: its release is no tap (no toggle). */
  spaceUsed = false;
  readonly record: ModifierState = {};

  of(e: KeyState): ModifierState {
    return modifiersOf(e, this.mac, this.space, this.record);
  }
}
