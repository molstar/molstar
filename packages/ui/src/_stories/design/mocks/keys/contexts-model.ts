/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { CommandManager } from '../../../../commands/manager.js';
import { chordMatches, KeyPlatform } from '../../../../commands/keys.js';
import type { CommandDefinition, KeyChord } from '../../../../commands/types.js';

// The mock of the keys draft's K1 (contexts): a wrapper resolving a key by the active contexts before the manager's
// own keys. A context is a name the story turns on and off; among the commands on one key the last context entered
// comes first, then the global ones; one that cannot run is refused (the key taken, "blocked"), or, marked `yields`,
// lets the next run. Crude on purpose: the built layer replaces it.

export interface ContextKey {
  readonly id: string;
  readonly title: string;
  readonly chord: KeyChord;
  /** Undefined: a global command. */
  readonly context?: string;
  readonly yields?: boolean;
  /** Why it cannot run now, if it cannot. */
  readonly when?: () => string | undefined;
}

export type KeyOutcome =
  | { kind: 'ran'; command: ContextKey; yielded: readonly ContextKey[] }
  | { kind: 'blocked'; command: ContextKey; reason: string }
  | { kind: 'manager' }
  | { kind: 'none' };

export const ContextTitles: Readonly<Record<string, string>> = { recording: 'Recording', editing: 'Editing' };
export const ContextCaptions: Readonly<Record<string, string>> = {
  recording: 'On while a take is being made',
  editing: 'On while an item is open for changes',
};

export const Space: KeyChord = { key: ' ' };
export const Left: KeyChord = { key: 'ArrowLeft' };
export const Right: KeyChord = { key: 'ArrowRight' };

export function keyName(chord: KeyChord): string {
  return chord.key === ' ' ? 'Space' : chord.key.replace('Arrow', '');
}

export class ContextKeys {
  /** The active contexts, the last entered first. */
  readonly active = new State<readonly string[]>([]);
  /** What the keys check (the story's switches). */
  readonly hasTake = new State(false);
  readonly hasItem = new State(false);
  /** One line per key: the command it ran (newest first). */
  readonly log = new State<readonly string[]>([]);
  readonly manager = new CommandManager<object>({
    context: new State<object>({}).asReadonly,
    formats: { get: () => undefined },
  });
  readonly keys: readonly ContextKey[];
  readonly ran: string[] = [];
  #counts = new Map<string, number>();

  constructor() {
    const take = () => (this.hasTake.value ? undefined : 'Nothing is recorded yet');
    const item = () => (this.hasItem.value ? undefined : 'No item is picked');
    this.keys = [
      { id: 'play', title: 'Play', chord: Space },
      { id: 'previous', title: 'Previous item', chord: Left },
      { id: 'next', title: 'Next item', chord: Right },
      { id: 'rec.mark', title: 'Mark the take', chord: Space, context: 'recording' },
      { id: 'rec.back', title: 'Skip back in the take', chord: Left, context: 'recording', yields: true, when: take },
      { id: 'rec.forward', title: 'Skip forward in the take', chord: Right, context: 'recording', when: take },
      { id: 'edit.toggle', title: 'Toggle the item', chord: Space, context: 'editing' },
      { id: 'edit.nudge', title: 'Nudge the item right', chord: Right, context: 'editing', when: item },
    ];
    const defs: CommandDefinition<object>[] = this.keys.map((k) => ({
      id: k.id,
      title: k.title,
      category: k.context ? ContextTitles[k.context]! : 'Playback',
      when: () => k.when?.() ?? true,
      run: () => ({}),
    }));
    // A key no context has: the manager's own, after the contexts.
    defs.push({
      id: 'log.clear',
      title: 'Clear the log',
      category: 'App',
      shortcut: { key: 'l' },
      run: () => {
        this.log.set([]);
        return {};
      },
    });
    this.manager.register(defs);
  }

  /** Turns a context on; the returned undo leaves it (a context entered twice is active once, until its last undo). */
  enter(id: string): () => void {
    this.#counts.set(id, (this.#counts.get(id) ?? 0) + 1);
    if (!this.active.value.includes(id)) this.active.set([id, ...this.active.value]);
    let left = false;
    return () => {
      if (left) return;
      left = true;
      const n = (this.#counts.get(id) ?? 1) - 1;
      this.#counts.set(id, n);
      if (n <= 0) this.active.set(this.active.value.filter((c) => c !== id));
    };
  }

  /** The candidates on one key, in the order they are tried: the contexts last entered first, then global. */
  candidates(e: KeyboardEvent): ContextKey[] {
    const order = [...this.active.value, undefined];
    const mac = KeyPlatform.mac;
    return order.flatMap((c) => this.keys.filter((k) => k.context === c && chordMatches(k.chord, e, mac)));
  }

  /** Resolves a keydown (K1): the first that can run takes it; one that cannot yields or is refused. */
  handleKey(e: KeyboardEvent): KeyOutcome {
    if (e.defaultPrevented || e.repeat) return { kind: 'none' };
    const yielded: ContextKey[] = [];
    for (const k of this.candidates(e)) {
      const why = k.when?.();
      if (why && k.yields) {
        yielded.push(k);
        continue;
      }
      e.preventDefault();
      if (why) {
        this.#say(e, `blocked: ${why} (${this.#where(k)})`);
        return { kind: 'blocked', command: k, reason: why };
      }
      this.ran.push(k.id);
      this.manager.open(k.id);
      this.#say(
        e,
        `${k.title} (${this.#where(k)}${yielded.length ? `; ${yielded.map((y) => y.title).join(', ')} yielded` : ''})`,
      );
      return { kind: 'ran', command: k, yielded };
    }
    if (this.manager.handleKey(e, KeyPlatform.mac)) {
      e.preventDefault();
      return { kind: 'manager' };
    }
    return { kind: 'none' };
  }

  #where(k: ContextKey): string {
    return k.context ? `in ${ContextTitles[k.context]}` : 'global';
  }

  #say(e: KeyboardEvent, line: string): void {
    this.log.set([`${e.key === ' ' ? 'Space' : e.key.replace('Arrow', '')}: ${line}`, ...this.log.value].slice(0, 12));
  }
}
