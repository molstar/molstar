/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { KeyPlatform } from '../../../keys/keys.js';
import { flush } from '../../../dom/index.js';
import type { CommandDefinition } from '../../types.js';
import type { CommandMenuAssistant } from '../command-menu.js';
import { manager, mount, tick } from './fixture.js';

// Prefixes, `?` help, the assistant's Ask row, and a menu opened for one command (commands §5.1–5.2, §5.5).

const mac = KeyPlatform.mac;
afterEach(() => {
  KeyPlatform.mac = mac;
  document.body.innerHTML = '';
});

describe('a prefix’s rows', () => {
  it('fills the text from a completion and keeps the menu open; a run closes it', async () => {
    const ran = vi.fn();
    const t = mount({
      manager: manager(),
      prefixes: [
        {
          char: 'say ',
          title: 'Say',
          items: (text) =>
            text.startsWith('hello')
              ? [{ id: 'run', label: `Run: ${text}`, run: () => void ran(text) }]
              : [{ id: 'fill', label: 'hello', run: () => ({ text: 'say hello world' }) }],
        },
      ],
    });
    t.type('say he');
    expect(t.rows()).toEqual(['hello']);
    t.key('Enter');
    expect(t.input().value).toBe('say hello world');
    expect(t.closed()).toBe(0);
    expect(t.rows()).toEqual(['Run: hello world']);
    t.key('Enter');
    expect(ran).toHaveBeenCalledWith('hello world');
    expect(t.closed()).toBe(1);
  });

  it('a row is an action: why it cannot run in place of its detail, and a pick says it; its state a check', () => {
    const run = vi.fn();
    const items = [
      { id: 'a', label: 'Saved view', detail: 'Yesterday', reason: 'Its file is gone', run },
      { id: 'b', label: 'Follow', on: true, run },
    ];
    const t = mount({ manager: manager(), prefixes: [{ char: '#', title: 'Views', items: () => items }] });
    t.type('#');
    const [a, b] = t.options();
    expect([a.getAttribute('aria-disabled'), a.textContent]).toEqual(['true', 'Saved viewIts file is gone']);
    expect(b.getAttribute('aria-checked')).toBe('true');
    a.click();
    expect(run).not.toHaveBeenCalled();
    b.click();
    expect(run).toHaveBeenCalledTimes(1);
  });

  it('`?` lists the prefixes (picking one types it) and the commands with keys', () => {
    KeyPlatform.mac = true;
    const m = manager([
      { id: 'a', title: 'Reset', category: 'View', shortcut: { key: 'r', mod: true }, run: () => ({}) },
      { id: 'b', title: 'Quiet', category: 'View', run: () => ({}) },
    ]);
    const t = mount({ manager: m, prefixes: [{ char: '@', title: 'Scene', items: () => [] }] });
    t.type('?');
    expect(t.rows()).toEqual(['@  Scene', 'Reset⌘R']);
    t.key('Enter');
    expect(t.input().value).toBe('@');
    expect(t.input().placeholder).toBe('Scene');
  });

  it('`?` starts with the app’s help, when it has one: picking it opens the help and closes the menu', () => {
    const help = vi.fn();
    const t = mount({ manager: manager(), help });
    t.type('?');
    expect(t.rows()[0]).toContain('Keyboard and mouse');
    t.key('Enter');
    expect(help).toHaveBeenCalledTimes(1);
    expect(t.closed()).toBe(1);
  });
});

describe('rows from plain text', () => {
  const commands = (): CommandDefinition<object>[] => [
    { id: 'a', title: 'Move', category: 'View', alias: ['go to'], run: () => ({}) },
    { id: 'b', title: 'Remove all', category: 'View', run: () => ({}) },
    { id: 'c', title: 'Turn', category: 'View', params: () => ({ by: PD.Text('') }), alias: 'spin', run: () => ({}) },
  ];
  /** Every text of four letters or more is something to open. */
  const setup = (more: Partial<Parameters<typeof mount>[0]> = {}) => {
    const run = vi.fn();
    const rowsOf = vi.fn((text: string) =>
      text.trim().length > 3 ? [{ id: 'open', label: `Open ${text.trim()}`, run: () => run(text.trim()) }] : [],
    );
    return { run, rowsOf, t: mount({ manager: manager(commands()), rowsOf, ...more }) };
  };

  it('come before a likeness of scattered letters; Enter runs the first and the menu closes', () => {
    const { t, run } = setup();
    t.type('rmal');
    expect(t.rows()).toEqual(['Open rmal', 'Remove allView']);
    t.key('Enter');
    expect(run).toHaveBeenCalledWith('rmal');
    expect(t.closed()).toBe(1);
  });

  it('a command that has the text in its name, or another name of it, stays first', () => {
    const { t } = setup();
    t.type(' move ');
    expect(t.rows().slice(0, 2)).toEqual(['MoveView', 'Open move']);
    t.type('remo');
    expect(t.rows()).toEqual(['Remove allView', 'Open remo']);
    t.type('go to');
    expect(t.rows().slice(0, 2)).toEqual(['MoveView', 'Open go to']);
    // a command's other name with words after it is that command
    t.type('spin fast');
    expect(t.rows()[0]).toContain('Turn');
    expect(t.rows()[1]).toBe('Open spin fast');
  });

  it('are the only rows of a text no command fits: it is matched, so Enter does not ask the assistant', () => {
    const asked = vi.fn();
    const assistant = { ready: () => true, propose: () => undefined, ask: asked, setup: () => {} };
    const { t, run } = setup({ assistant });
    t.type('xyzw');
    expect(t.rows()).toEqual(['Open xyzw']);
    t.key('Enter');
    expect([run.mock.calls.length, asked.mock.calls.length]).toEqual([1, 0]);
  });

  it('a guess is listed, not highlighted: Enter alone does nothing, the arrows go to it', () => {
    const run = vi.fn();
    const asked = vi.fn();
    const assistant = { ready: () => true, propose: () => undefined, ask: asked, setup: () => {} };
    const rowsOf = (text: string) =>
      /^\d+$/.test(text) ? [{ id: 'open', label: `Open ${text}`, isGuess: true as const, run }] : [];
    const t = mount({ manager: manager(commands()), rowsOf, assistant });
    t.type('1000');
    expect(t.rows()).toEqual(['Open 1000']);
    expect(t.container.querySelector('[aria-selected=true]')).toBeNull();
    expect(t.input().getAttribute('aria-activedescendant')).toBeNull();
    t.key('Enter');
    expect([run.mock.calls.length, asked.mock.calls.length, t.closed()]).toEqual([0, 0, 0]);
    t.key('ArrowUp');
    expect(t.container.querySelector('[aria-selected=true]')?.textContent).toBe('Open 1000');
    t.key('Enter');
    expect(run).toHaveBeenCalledTimes(1);
    // another text starts at its own first row again
    t.type('move');
    expect(t.container.querySelector('[aria-selected=true]')?.textContent).toBe('MoveView');
  });

  it('are not asked of nothing typed, a prefix’s text nor a group’s search', () => {
    const { t, rowsOf } = setup({ prefixes: [{ char: '@', title: 'Scene', items: () => [] }] });
    t.type('@remove');
    t.type('?remove');
    t.type('   ');
    expect(rowsOf).not.toHaveBeenCalled();
    const m = manager([{ id: 'g.a', title: 'Remove', category: 'View', group: 'g', run: () => ({}) }]);
    m.registerGroups([{ id: 'g', title: 'Group' }]);
    const inGroup = mount({ manager: m, group: 'g', rowsOf });
    inGroup.type('remo');
    expect(inGroup.rows()).toHaveLength(1);
    expect(rowsOf).not.toHaveBeenCalled();
  });
});

describe('the Ask row', () => {
  function withAssistant(ready = true) {
    const assistant: CommandMenuAssistant & { asked: string[]; setups: number } = {
      asked: [],
      setups: 0,
      ready: () => ready,
      propose: (text) => (text.includes('red') ? { command: 'look.color', tail: 'red' } : undefined),
      ask(text) {
        this.asked.push(text);
      },
      setup() {
        this.setups++;
      },
    };
    const m = manager([
      {
        id: 'look.color',
        title: 'Color',
        category: 'Look',
        alias: 'color',
        params: () => ({ color: PD.Select('blue', PD.arrayToOptions(['red', 'blue'])) }),
        run: () => ({}),
      },
    ]);
    return { m, assistant, t: mount({ manager: m, assistant }) };
  }

  it('↵ asks when nothing matches; a proposal opens its sentence, filled, and says where it came from', async () => {
    const { t, m, assistant } = withAssistant();
    t.type('paint it all red');
    const ask = t.container.querySelector<HTMLElement>('button[data-default]');
    expect(ask?.textContent).toContain('“paint it all red”');
    t.key('Enter');
    flush();
    expect(m.active.value?.state.value.values).toEqual({ color: 'red' });
    expect(t.container.textContent).toContain('Proposed from “paint it all red”');
    expect(assistant.asked).toEqual([]);
    m.close();
    flush();
    t.type('what is this');
    t.key('Enter', { metaKey: true, ctrlKey: true });
    expect(assistant.asked).toEqual(['what is this']);
    expect(t.closed()).toBe(1);
  });

  it('without a model, offers the setup', () => {
    const { t, assistant } = withAssistant(false);
    const row = t.container.querySelector<HTMLElement>('button[data-setup]')!;
    expect(row.textContent).toContain('Set up');
    row.click();
    expect(assistant.setups).toBe(1);
  });
});

describe('a menu opened for one command', () => {
  async function open(direct: boolean) {
    const m = manager([
      {
        id: 'look.show',
        title: 'Show as',
        category: 'Look',
        params: () => ({ type: PD.Text('outline') }),
        run: () => ({}),
      },
    ]);
    m.open('look.show', { values: { type: 'surface' } });
    const t = mount({ manager: m, direct });
    await tick();
    return { m, t };
  }

  it('closes with one Esc, and says so', async () => {
    const { t, m } = await open(true);
    expect(t.container.textContent).toContain('esc close');
    t.key('Escape');
    expect(m.active.value).toBeUndefined();
    expect(t.closed()).toBe(1);
  });

  it('opened from the list, its Esc goes back to the commands', async () => {
    const { t, m } = await open(false);
    expect(t.container.textContent).toContain('esc commands');
    t.key('Escape');
    expect(m.active.value).toBeUndefined();
    expect(t.closed()).toBe(0);
  });
});
