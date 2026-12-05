/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { flush, render } from '../../../../../dom/index.js';
import { ContextKeys } from '../contexts-model.js';
import { ContextsDemo, HelpDemo, LadderDemo } from '../keys-views.js';
import { EscapeLadder } from '../ladder-model.js';

// The keys mocks keep working until they are deleted: contexts (order, yields, refusal), Help, the ladder.

let dispose: (() => void) | undefined;
afterEach(() => {
  dispose?.();
  dispose = undefined;
  document.body.innerHTML = '';
});

const key = (k: string, target: EventTarget = document.body) => {
  const e = new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true });
  target.dispatchEvent(e);
  return e;
};

function mount(view: () => Node) {
  const c = document.createElement('div');
  document.body.append(c);
  dispose = render(view as never, c);
  return c;
}

describe('contexts', () => {
  it('resolves by the last context entered first, then global', () => {
    const k = new ContextKeys();
    const space = () => k.handleKey(new KeyboardEvent('keydown', { key: ' ', cancelable: true }));
    expect((space() as { command: { id: string } }).command.id).toBe('play');
    const leaveRec = k.enter('recording');
    k.enter('editing');
    expect((space() as { command: { id: string } }).command.id).toBe('edit.toggle');
    leaveRec();
    expect((space() as { command: { id: string } }).command.id).toBe('edit.toggle');
    expect(k.active.value).toEqual(['editing']);
  });

  it('refuses a context command that cannot run, and lets a yielding one pass', () => {
    const k = new ContextKeys();
    k.enter('recording');
    const press = (n: string) => k.handleKey(new KeyboardEvent('keydown', { key: n, cancelable: true }));
    // no frames: forward is refused (taken), back yields to the global command
    expect(press('ArrowRight')).toMatchObject({ kind: 'blocked', reason: 'Nothing is recorded yet' });
    const back = press('ArrowLeft');
    expect(back).toMatchObject({ kind: 'ran', command: { id: 'previous' } });
    expect(k.log.value[0]).toContain('yielded');
    k.hasTake.set(true);
    expect(press('ArrowRight')).toMatchObject({ kind: 'ran', command: { id: 'rec.forward' } });
    expect(k.ran).toEqual(['previous', 'rec.forward']);
  });

  it('runs a key no context has through the manager, and the pad logs it', async () => {
    const k = new ContextKeys();
    const c = mount(() => <ContextsDemo keys={k} />);
    const pad = c.querySelector('[aria-label="Key pad"]') as HTMLElement;
    expect(key(' ', pad).defaultPrevented).toBe(true);
    flush();
    expect(c.querySelector('[aria-label="Log"]')?.textContent).toContain('Space: Play (global)');
    // the manager runs a command in a task: the next key waits for it
    await new Promise((r) => setTimeout(r, 10));
    key('l', pad);
    await new Promise((r) => setTimeout(r, 10));
    flush();
    expect(c.querySelector('[aria-label="Log"]')?.textContent).toBe('');
  });
});

describe('help', () => {
  it('lists Space once with each context’s command and the captions', () => {
    const c = mount(() => <HelpDemo keys={new ContextKeys()} />);
    const text = c.textContent ?? '';
    expect(text).toContain('Play · in Recording: Mark the take · in Editing: Toggle the item');
    expect(text.match(/Mark the take/g)).toHaveLength(1);
    expect(text).toContain('On while a take is being made');
  });
});

describe('the Escape ladder', () => {
  const ladder = () =>
    new EscapeLadder([
      { id: 'draft', title: 'Draft' },
      { id: 'tool', title: 'Tool' },
      { id: 'selection', title: 'Selection' },
    ]);

  it('runs the first active rung per Escape and lights it', () => {
    const l = ladder();
    const c = mount(() => <LadderDemo ladder={l} />);
    const root = c.querySelector('[aria-label="Escape ladder"]') as HTMLElement;
    l.rungs[1]!.active.set(true);
    l.rungs[2]!.active.set(true);
    key('Escape', root);
    expect(l.lit.value).toBe('tool');
    flush();
    expect(c.querySelector('[data-rung="tool"]')?.getAttribute('data-lit')).toBe('true');
    key('Escape', root);
    expect(l.lit.value).toBe('selection');
    key('Escape', root);
    expect(l.said.value).toContain('nothing to back out of');
  });

  it('an open menu takes the Escape first; a field with text keeps its own', async () => {
    const l = ladder();
    const c = mount(() => <LadderDemo ladder={l} />);
    const root = c.querySelector('[aria-label="Escape ladder"]') as HTMLElement;
    l.rungs[0]!.active.set(true);
    const menuButton = [...c.querySelectorAll('button')].find((b) => b.textContent === 'Menu')!;
    menuButton.click();
    flush();
    expect(c.querySelector('[role="menu"]')).not.toBeNull();
    key('Escape', root);
    flush();
    expect(c.querySelector('[role="menu"]')).toBeNull();
    expect(l.rungs[0]!.active.value).toBe(true);
    const field = c.querySelector('input') as HTMLInputElement;
    field.value = 'text';
    key('Escape', field);
    expect(field.value).toBe('');
    expect(l.rungs[0]!.active.value).toBe(true);
    key('Escape', field);
    expect(l.lit.value).toBe('draft');
  });
});
