/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { createRoot } from '../../../dom/index.js';
import { KeyPlatform } from '../../../keys/keys.js';
import {
  type Action,
  type ActionNow,
  type ActionReader,
  type ActionSource,
  actionKeys,
  actionNow,
  actionTip,
  readAction,
} from '../action.js';

// The one shape for what runs and its reader (action §1–§3), with a source of the test's own.

const mac = KeyPlatform.mac;
afterEach(() => {
  KeyPlatform.mac = mac;
});

const tick = () => new Promise((r) => setTimeout(r));

const read = (action: Action, source?: ActionSource) => {
  let reader!: ActionReader;
  const dispose = createRoot((d) => {
    reader = readAction(action, source);
    return d;
  });
  return { reader, dispose };
};

/** A source of one command, `known`. */
function source(first: ActionNow | undefined) {
  const now = new State<ActionNow | undefined>(first);
  let followed = 0;
  const of = (a: { command: string }) => (a.command === 'known' ? now.value : undefined);
  const s: ActionSource = {
    resolve: of,
    follow: (a, fn) => {
      followed++;
      fn(of(a));
      const off = now.subscribe(() => fn(of(a)));
      return () => {
        followed--;
        off.unsubscribe();
      };
    },
  };
  return { s, now, followed: () => followed };
}

describe('an own action', () => {
  it('of plain values follows nothing; its press runs it at what was pressed', () => {
    const run = vi.fn();
    const { reader } = read({ label: 'Reset', icon: 'refresh-cw', run });
    expect(reader.sources).toEqual([]);
    expect(reader.now()).toMatchObject({ label: 'Reset', icon: 'refresh-cw' });
    const at = document.createElement('button');
    reader.press(at);
    expect(run).toHaveBeenCalledWith(at);
  });

  it('follows its states; with a reason a press does nothing', () => {
    const reason = new State<string | undefined>('Nothing is picked');
    const on = new State(false);
    const run = vi.fn();
    const { reader } = read({ label: 'Spin', reason, on, run });
    expect(reader.sources).toHaveLength(2);
    expect(reader.now()).toMatchObject({ reason: 'Nothing is picked', on: false });
    reader.press();
    expect(run).not.toHaveBeenCalled();
    reason.set(undefined);
    on.set(true);
    expect(reader.now()).toMatchObject({ on: true });
    expect(reader.now()?.reason).toBeUndefined();
    reader.press();
    expect(run).toHaveBeenCalledTimes(1);
  });
});

describe('an action that names a command', () => {
  it('is what its source says, followed until its scope ends; a press asks the source anew', () => {
    const run = vi.fn();
    const { s, now, followed } = source({ label: 'Undo', reason: 'Nothing to undo', run });
    const { reader, dispose } = read({ command: 'known' }, s);
    expect(reader.now()?.reason).toBe('Nothing to undo');
    // what it showed may be behind: the source decides (action §3)
    reader.press();
    expect(run).toHaveBeenCalledTimes(1);
    now.set({ label: 'Undo move', run });
    expect(reader.now()?.label).toBe('Undo move');
    now.set(undefined);
    expect(reader.now()).toBeUndefined();
    dispose();
    expect(followed()).toBe(0);
  });

  it('nobody registered reads as none, and is said once', async () => {
    const warn = vi.spyOn(console, 'warn').mockImplementation(() => {});
    const { s } = source(undefined);
    const a = read({ command: 'nobody.one' }, s);
    const b = read({ command: 'nobody.one' }, s);
    const c = read({ command: 'nobody.two' });
    expect([a, b, c].map((x) => x.reader.now())).toEqual([undefined, undefined, undefined]);
    await tick();
    expect(warn.mock.calls.map(([t]) => t)).toEqual([
      expect.stringContaining('"nobody.one"'),
      expect.stringContaining('no source'),
    ]);
    expect(actionNow({ command: 'nobody.one' }, s)).toBeUndefined();
  });

  it('made a moment later (a lazy one) is not said to be missing', async () => {
    const warn = vi.spyOn(console, 'warn').mockImplementation(() => {});
    const { s, now } = source(undefined);
    const { reader } = read({ command: 'known' }, s);
    now.set({ label: 'Late' });
    await tick();
    expect(reader.now()?.label).toBe('Late');
    expect(warn).not.toHaveBeenCalled();
  });
});

describe('its key and its tip', () => {
  it('written once, a chord or alone: shown and in ARIA’s syntax for the platform', () => {
    const keys = (k: ActionNow['keys']) => actionKeys({ label: 'x', keys: k });
    KeyPlatform.mac = false;
    expect(keys('mod+E')).toEqual({ shown: 'Ctrl+E', aria: 'Control+E' });
    expect(keys('Alt+↑')).toEqual({ shown: 'Alt+↑', aria: 'Alt+ArrowUp' });
    expect(keys('M')).toEqual({ shown: 'M', aria: 'M' });
    expect(keys('Escape')).toEqual({ shown: 'Esc', aria: 'Escape' });
    expect(keys('F2')).toEqual({ shown: 'F2', aria: 'F2' });
    expect(keys({ key: '+', mod: true })).toEqual({ shown: 'Ctrl++', aria: 'Control+Plus' });
    KeyPlatform.mac = true;
    expect(keys('mod+E')).toEqual({ shown: '⌘E', aria: 'Meta+E' });
    expect(keys(undefined)).toBeUndefined();
  });

  it('the reason, else what it says of itself with its key; the "…" of one that asks is a menu’s', () => {
    KeyPlatform.mac = false;
    expect(actionTip({ label: 'Reset…', keys: 'mod+R' })).toBe('Reset (Ctrl+R)');
    expect(actionTip({ label: 'Reset' }, 'The camera as it was')).toBe('The camera as it was');
    expect(actionTip({ label: 'Reset', keys: 'R', reason: 'Nothing is loaded' })).toBe('Nothing is loaded');
  });
});
