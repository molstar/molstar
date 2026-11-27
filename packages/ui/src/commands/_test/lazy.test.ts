/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { State } from '@molstar/core/reactive';
import { CommandManager } from '../manager.js';
import type { CommandDefinition, CommandFormats } from '../types.js';

// Lazy commands (commands §4, `registerLazy`): made by the first read after a change, or in a microtask while the
// menu wants them; a change alone makes nothing.

const formats: CommandFormats<object> = { get: () => undefined };
const cmd = (id: string): CommandDefinition<object> => ({ id, title: id, category: 'Test', run: () => ({}) });

function setup() {
  const manager = new CommandManager<object>({ context: new State({}).asReadonly, formats });
  let ids = ['a'];
  const make = vi.fn(() => ({ commands: ids.map(cmd), groups: [] }));
  const lazy = manager.registerLazy({ make });
  return { manager, make, lazy, setIds: (next: string[]) => (ids = next) };
}

describe('lazy commands', () => {
  it('are made by the first read, once per change, and not by a change alone', () => {
    const { manager, make, lazy, setIds } = setup();
    expect(make).not.toHaveBeenCalled();
    expect(manager.get('a')?.id).toBe('a');
    manager.query('');
    manager.children(undefined);
    expect(make).toHaveBeenCalledTimes(1);

    for (let i = 0; i < 10; i++) lazy.stale();
    setIds(['b']);
    expect(make).toHaveBeenCalledTimes(1);
    expect(manager.get('b')?.id).toBe('b');
    expect(manager.get('a')).toBeUndefined();
    expect(make).toHaveBeenCalledTimes(2);
  });

  it('an unbound key makes nothing; a key a layer binds makes them first, and runs its command', () => {
    const { manager, make } = setup();
    manager.handleKey({ key: 'x' });
    expect(make).not.toHaveBeenCalled();
    manager.keymap.setApp({ a: { key: 'j' } });
    expect(manager.handleKey({ key: 'j' })).toBe(true);
    expect(make).toHaveBeenCalledTimes(1);
  });

  it('a get of another registered command makes nothing; of an unknown or a lazy id, it does', () => {
    const { manager, make, lazy } = setup();
    const drop = manager.register([cmd('other')]);
    expect(manager.get('other')?.id).toBe('other');
    expect(make).not.toHaveBeenCalled();
    manager.get('a');
    expect(make).toHaveBeenCalledTimes(1);
    lazy.stale();
    manager.get('other');
    expect(make).toHaveBeenCalledTimes(1);
    manager.get('a');
    expect(make).toHaveBeenCalledTimes(2);
    drop();
  });

  it('a make that throws is logged, not thrown to the read', () => {
    const manager = new CommandManager<object>({ context: new State({}).asReadonly, formats });
    const error = vi.spyOn(console, 'error').mockImplementation(() => {});
    const drop = manager.register([cmd('a')]);
    // Its id is taken: register throws inside the make.
    manager.registerLazy({ make: () => ({ commands: [cmd('a')], groups: [] }) });
    expect(() => manager.query('')).not.toThrow();
    expect(error).toHaveBeenCalledTimes(1);
    error.mockRestore();
    drop();
  });

  it('while wanted, are made at once and in a microtask after each change, not by reads', async () => {
    const { manager, make, lazy, setIds } = setup();
    const release = manager.want();
    expect(make).toHaveBeenCalledTimes(1);
    expect(manager.commands.value.map((c) => c.id)).toEqual(['a']);
    setIds(['b']);
    lazy.stale();
    manager.query('');
    expect(make).toHaveBeenCalledTimes(1);
    await Promise.resolve();
    expect(make).toHaveBeenCalledTimes(2);
    expect(manager.commands.value.map((c) => c.id)).toEqual(['b']);
    release();
    lazy.stale();
    await Promise.resolve();
    expect(make).toHaveBeenCalledTimes(2);
  });

  it('a make that says nothing changed keeps what was made; dispose takes them away', () => {
    const { manager, lazy } = setup();
    const a = manager.get('a');
    const kept = manager.registerLazy({ make: () => undefined });
    lazy.stale();
    expect(manager.get('a')).not.toBe(a);
    lazy.dispose();
    expect(manager.get('a')).toBeUndefined();
    kept.dispose();
  });

  it("one make's swaps are one change: a contribution made later reads the commands made before it", () => {
    const manager = new CommandManager<object>({ context: new State({}).asReadonly, formats });
    manager.registerLazy({ make: () => ({ commands: [cmd('a'), cmd('b')], groups: [] }) });
    const seen: number[] = [];
    manager.registerLazy({
      make: () => {
        seen.push(manager.commands.value.length);
        return { commands: [cmd('c')], groups: [] };
      },
    });
    let changes = 0;
    const stop = manager.commands.listen(() => changes++);
    const release = manager.want();
    expect([changes, seen]).toEqual([1, [2]]);
    release();
    stop();
  });
});

describe('a group’s commands by their order (commands §2.3)', () => {
  it('lower first, registration order otherwise: a lazy source’s rows can lead', () => {
    const manager = new CommandManager<object>({ context: new State({}).asReadonly, formats });
    manager.registerGroups([{ id: 'g', title: 'G' }]);
    manager.register([
      { ...cmd('advanced'), group: 'g' },
      { ...cmd('other'), group: 'g' },
    ]);
    manager.registerLazy({ make: () => ({ commands: [{ ...cmd('quick'), group: 'g', order: -1 }], groups: [] }) });
    expect(manager.children('g').commands.map((m) => m.command.id)).toEqual(['quick', 'advanced', 'other']);
  });
});
