/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The quick allocation tier (`test:perf`) of key contexts (commands §6.1–6.2): a keydown with two contexts active, its
// key on commands in both and globally, resolved through the per-key index (the active contexts read once) to a
// refused plain key, allocates nothing warm.

import { quickCase } from '@molstar/test-harness/quick';
import { State } from '@molstar/core/reactive';
import { expect, it } from 'vitest';
import { CommandManager } from '../manager.js';
import type { CommandDefinition } from '../types.js';
import type { KeyChord } from '../../keys/keys.js';

let told = 0;

function manager() {
  const m = new CommandManager<object>({
    context: new State<object>({}).asReadonly,
    formats: { get: () => undefined },
  });
  const cmd = (id: string, shortcut: KeyChord, extra: Partial<CommandDefinition<object>> = {}) => ({
    id,
    title: id,
    category: 'Test',
    shortcut,
    run: () => ({}),
    ...extra,
  });
  const none = () => 'Nothing to do';
  const defs: CommandDefinition<object>[] = [];
  for (let i = 0; i < 20; i++) defs.push(cmd(`other.${i}`, { key: String.fromCharCode(97 + i) }));
  defs.push(
    cmd('next', { key: 'ArrowRight' }, { when: none }),
    cmd('rec.forward', { key: 'ArrowRight' }, { context: 'recording', when: none }),
    cmd('edit.nudge', { key: 'ArrowRight' }, { context: 'editing', yields: true, when: none }),
    cmd('rec.back', { key: 'ArrowLeft' }, { context: 'recording', yields: true, when: none }),
    cmd('previous', { key: 'ArrowLeft' }, { when: none }),
    cmd('idle.left', { key: 'ArrowLeft' }, { context: 'idle' }),
  );
  m.register(defs);
  m.contexts.enter('recording');
  m.contexts.enter('editing');
  return m;
}

const cases: Record<string, () => (i: number) => void> = {
  /** Editing's yields, recording's refuses: the key left (a plain key). */
  refusedInContext() {
    const m = manager();
    const e = { key: 'ArrowRight' };
    return () => {
      if (!m.handleKey(e, false)) told++;
    };
  },
  /** Recording's yields to the global one, which refuses too; an inactive context's command skipped. */
  yieldsToGlobal() {
    const m = manager();
    const e = { key: 'ArrowLeft' };
    return () => {
      if (!m.handleKey(e, false)) told++;
    };
  },
};

for (const [name, make] of Object.entries(cases)) {
  it(name, ({ task }) => {
    quickCase(task, `contexts: ${name}`, make());
    expect(told).toBeGreaterThan(0);
  });
}
