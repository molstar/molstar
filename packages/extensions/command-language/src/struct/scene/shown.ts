/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { CheckpointLevel, Target } from '@molstar/struct-plugin';
import type { ScriptSession } from '../../language/env.js';
import type { Dialect } from '../../language/ir.js';
import type { ScriptOutput } from '../../language/script.js';
import type { Aim, GivenAims } from '../aims.js';
import type { ScriptFile } from '../stub.js';
import type { View } from '../views.js';

// What of a page's script the scene has (_spec §12).

/** What a command said, by the place of its command in the text: the text above it may be spaced otherwise later. */
export interface Said extends Pick<ScriptOutput, 'kind' | 'text' | 'source'> {
  readonly unit: number;
  readonly hint?: string;
}

/** What of a text the scene has. */
export interface Shown {
  readonly language: Dialect;
  /** Its commands, as the language splits them. */
  readonly units: readonly string[];
  readonly files: readonly ScriptFile[];
  readonly words: unknown;
  /** Its variables and handles as they are after them. */
  readonly session: ScriptSession;
  readonly said: readonly Said[];
  /** What its commands left selected. */
  readonly selection?: Target;
  /** Where its loads and camera commands put the camera. */
  readonly aims: readonly Aim[];
  /** The history's newest step as it was begun anew: what a person did later is lost with the next anew. */
  readonly since: number;
}

/** The page's script: a checkpoint level, so an undo and a failed run say what the scene then has. */
export class ShownModel {
  value: Shown | undefined;
  #revision = 0;
  /** Where the last load of the script shown ended, by its mark's name: its commands up to there. */
  loaded: { readonly mark: string; readonly units: readonly string[] } | undefined;
  /** The camera as the page had it before any script. */
  camera: View | undefined;
  /** What the canvas was given last: no part of a checkpoint, as the camera is none (an undo leaves both). */
  given: GivenAims | undefined;

  set(value: Shown | undefined) {
    this.value = value;
    this.#revision++;
  }

  readonly level: CheckpointLevel = {
    id: 'command-language.shown',
    revision: () => this.#revision,
    checkpoint: () => this.value,
    restore: (saved) => {
      if (saved !== this.value) this.set(saved as Shown | undefined);
    },
    reset: () => this.set(undefined),
  };
}
