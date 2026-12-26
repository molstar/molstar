/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import type { StructPlugin } from '@molstar/struct-plugin';
import { beforeEach, expect, it, vi } from 'vitest';
import { asked, forgetThrown, holds, warnThrew, whenOf } from '../guards.js';

// What a host's callback throws (viewer › Places, Failures): said in the log, the error itself in the console.

const written: { text: string; source: string }[] = [];
const pluginOf = () => ({ models: { log: { write: (e: never) => written.push(e) } } }) as unknown as StructPlugin;
let error: ReturnType<typeof vi.spyOn>;
beforeEach(() => {
  written.length = 0;
  error = vi.spyOn(console, 'error').mockImplementation(() => {});
});

it('said once an entry, a callback and a message; a press each time; the error with its stack in the console', () => {
  const plugin = pluginOf();
  const e = new Error('a');
  for (const [id, what, err] of [
    ['x', 'when', e],
    ['x', 'when', new Error('a')],
    ['x', 'when', new Error('b')],
    ['x', 'view', e],
    ['y', 'when', e],
    ['x', 'run', e],
    ['x', 'run', e],
  ] as const)
    warnThrew(plugin, id, what, err);
  expect(written).toHaveLength(6);
  expect(error.mock.calls[0][1]).toBe(e);
  forgetThrown(plugin);
  warnThrew(plugin, 'x', 'when', e);
  expect(written).toHaveLength(7);
});

it('a `when` is said once, a state or asked; a state that throws is false, and heard again once it does not', () => {
  const [plugin, other] = [pluginOf(), pluginOf()];
  const bad = new State(true);
  const source = derive([bad], (b) => {
    if (b) throw new Error('state');
    return true;
  });
  expect(holds(plugin, 'x', false, undefined)).toBe(false);
  expect(holds(plugin, 'x', (on: number) => on > 1, 2)).toBe(true);
  expect(holds(plugin, 'x', (() => undefined) as never, undefined)).toBe(false);
  const watched: unknown[] = [];
  expect(
    holds(
      plugin,
      'x',
      () => source,
      undefined,
      (s) => watched.push(s),
    ),
  ).toBe(false);
  const safe = whenOf(plugin, 'x', source, undefined);
  expect(watched).toEqual([safe]);
  // another viewer's is its own: it says it in its own log
  expect(whenOf(other, 'x', source, undefined)).not.toBe(safe);
  const heard: boolean[] = [];
  const sub = (safe as State<boolean>).subscribe((v) => heard.push(v));
  bad.set(false);
  bad.set(true);
  expect(heard.at(-1)).toBe(false);
  expect(heard).toContain(true);
  sub.unsubscribe();
  expect(written).toHaveLength(1);
  expect(asked(plugin, 'z', 'label', () => 'L', '')).toBe('L');
});
