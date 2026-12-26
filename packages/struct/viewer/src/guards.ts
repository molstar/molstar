/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The one guard of a host's and an extension's callbacks (viewer › Places, Failures): what throws is said in the log,
// by the entry's id, and gives what stands without it; the viewer goes on.

import { isState, type ReadonlyState } from '@molstar/core/reactive';
import { Derived, graphNode } from '@molstar/core/reactive/state';
import type { StructPlugin } from '@molstar/struct-plugin';

/** What each plugin was told of its places' failures: once an entry, a callback and a message (a press: each time). */
const Said = new WeakMap<StructPlugin, Set<string>>();

/** What an entry goes without when a callback of it throws, and the code it is said under. */
function failure(id: string, what: string): readonly [code: string, text: string] {
  switch (what) {
    case 'when':
    case 'visible':
    case 'shown':
      return ['struct.place.when-threw', `The place entry "${id}" is left out: its \`${what}\` failed`];
    case 'view':
      return ['struct.place.view-threw', `The place entry "${id}" draws nothing: its view failed`];
    case 'args':
      return ['struct.place.args-threw', `The place entry "${id}" ran nothing: its arguments failed`];
    case 'run':
      return ['struct.place.run-threw', `A press of "${id}" failed`];
    default:
      return ['struct.place.view-threw', `The place entry "${id}" is drawn without its \`${what}\`: it failed`];
  }
}

/** Says that the callback `what` of the entry `id` threw `e`: a warning in the log, the error itself in the console. */
export function warnThrew(plugin: StructPlugin, id: string, what: string, e: unknown): void {
  let said = Said.get(plugin);
  if (!said) Said.set(plugin, (said = new Set()));
  const message = e instanceof Error ? e.message : String(e);
  const key = `${what}:${id}:${message}`;
  if (what !== 'run' && said.has(key)) return;
  said.add(key);
  const [code, text] = failure(id, what);
  plugin.models.log.write({ text: `${text}: ${message}`, kind: 'warning', code, source: id });
  // where it was thrown is the console's to show: the log has words
  console.error(`Struct*: ${text}`, e);
}

/** A viewer gone: the next on its plugin says its own. */
export const forgetThrown = (plugin: StructPlugin) => void Said.delete(plugin);

/** What the callback `what` of the entry `id` gives; `without` when it throws, now or, a state, as it is read. */
export function asked<T>(plugin: StructPlugin, id: string, what: string, ask: () => T, without: T): T {
  try {
    const answer = ask();
    if (!isState(answer)) return answer;
    const instead = isState(without) ? without.value : without;
    return safe(plugin, id, what, answer, instead) as T;
  } catch (e) {
    warnThrew(plugin, id, what, e);
    return without;
  }
}

/** The state `source` with `instead` for what it throws. A node of the graph: hot only while it is followed. */
class SafeState extends Derived<unknown> {
  constructor(
    source: ReadonlyState<unknown>,
    private readonly instead: (e: unknown) => unknown,
  ) {
    super([graphNode(source) ?? source], Object.is);
  }
  protected override _updateStamps(): boolean {
    return true;
  }
  protected override _compute(): unknown {
    try {
      return this._sources[0].value;
    } catch (e) {
      return this.instead(e);
    }
  }
}

/** One a plugin, a state, an entry and a callback: who follows what it is given knows it again. */
const Safe = new WeakMap<StructPlugin, WeakMap<object, Map<string, SafeState>>>();

function safe(plugin: StructPlugin, id: string, what: string, source: ReadonlyState<unknown>, instead: unknown) {
  if (source instanceof SafeState) return source;
  let ours = Safe.get(plugin);
  if (!ours) Safe.set(plugin, (ours = new WeakMap()));
  let of = ours.get(source);
  if (!of) ours.set(source, (of = new Map()));
  let state = of.get(`${what}:${id}`);
  if (!state) {
    state = new SafeState(source, (e) => {
      warnThrew(plugin, id, what, e);
      return instead;
    });
    of.set(`${what}:${id}`, state);
  }
  return state;
}

/** Whether something is there: said once, followed, or asked with what it is about. */
export type When<On = void> = boolean | ReadonlyState<boolean> | ((on: On) => boolean | ReadonlyState<boolean>);

/** What a `when` says of `on` now: a boolean, or a state that never throws. One that throws, or says nothing: false. */
export function whenOf<On>(plugin: StructPlugin, id: string, when: When<On>, on: On): boolean | ReadonlyState<boolean> {
  const answer = asked<unknown>(plugin, id, 'when', () => (typeof when === 'function' ? when(on) : when), false);
  return isState(answer) ? (answer as ReadonlyState<boolean>) : !!answer;
}

/** Whether an entry's `when` holds now; a state it gives is told to `watch`. */
export function holds<On>(
  plugin: StructPlugin,
  id: string,
  when: When<On>,
  on: On,
  watch?: (state: ReadonlyState<unknown>) => void,
): boolean {
  const answer = whenOf(plugin, id, when, on);
  if (typeof answer === 'boolean') return answer;
  watch?.(answer);
  return !!answer.value;
}

/** A press of an entry's own: what it throws, at once or in a promise, is said and goes no further. */
export function pressed(plugin: StructPlugin, id: string, run: () => unknown): void {
  const threw = (e: unknown) => warnThrew(plugin, id, 'run', e);
  try {
    const r = run() as { then?: unknown } | undefined;
    if (typeof r?.then === 'function') void Promise.resolve(r).catch(threw);
  } catch (e) {
    threw(e);
  }
}
