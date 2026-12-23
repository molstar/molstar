/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { Button } from '../../components/button/button.js';
import type { IconRef } from '../../components/icon/icon.js';
import { openContextMenu } from '../../components/context-menu/context-menu.js';
import { Toolbar } from '../../components/toolbar/toolbar.js';
import { flush, render } from '../../dom/index.js';
import { KeyPlatform } from '../../keys/keys.js';
import { mountShell, probeView } from '../../shell/_test/fixture.js';
import { StatusLine } from '../../status/status-line.js';
import { StatusModel } from '../../status/status-model.js';
import { CommandManager } from '../manager.js';

// Each part a person presses, naming one command (action §4): what it says is the command's, always; none registered,
// nothing drawn.

const mac = KeyPlatform.mac;
const undo: (() => void)[] = [];
afterEach(() => {
  for (const f of undo.splice(0)) f();
  KeyPlatform.mac = mac;
  document.body.innerHTML = '';
});

function setup() {
  KeyPlatform.mac = false;
  const context = new State({ busy: false });
  const on = new State(false);
  const run = vi.fn(() => ({}));
  const manager = new CommandManager<{ busy: boolean }>({ context, formats: { get: () => undefined } });
  manager.register([
    {
      id: 'spin',
      title: 'Spin',
      category: 'View',
      icon: 'rotate-3d',
      shortcut: { key: 's', alt: true },
      when: (c) => (c.busy ? 'Busy.' : true),
      on: () => on.asReadonly,
      run,
    },
  ]);
  const told: string[] = [];
  manager.outcomes.subscribe((o) => told.push(o.kind));
  return { manager, context, on, run, told };
}

const host = (draw: () => unknown) => {
  const el = document.createElement('div');
  document.body.append(el);
  undo.push(render(draw as never, el));
  flush();
  return el;
};
const says = (b: Element) => ({
  name: b.getAttribute('aria-label'),
  tip: b.getAttribute('data-tip'),
  keys: b.getAttribute('aria-keyshortcuts'),
  on: b.getAttribute('aria-pressed'),
  off: b.getAttribute('aria-disabled'),
});
const missing = { command: 'gone' };

describe('a part that names a command says it as it is now', () => {
  const parts: Record<string, (manager: CommandManager<any>) => HTMLElement> = {
    'a button': (manager) =>
      host(() => (
        <div>
          <Button action={{ command: 'spin' }} source={manager} />
          <Button action={missing} source={manager} />
        </div>
      )),
    "a toolbar's button": (manager) =>
      host(() => (
        <Toolbar
          source={manager}
          groups={[
            {
              id: 'g',
              label: 'G',
              items: [
                { id: 'a', command: 'spin' },
                { id: 'b', ...missing },
              ],
            },
          ]}
        />
      )),
  };
  for (const [name, mount] of Object.entries(parts))
    it(name, () => {
      const warn = vi.spyOn(console, 'warn').mockImplementation(() => {});
      const { manager, context, on, run, told } = setup();
      const el = mount(manager);
      const shown = [...el.querySelectorAll('button')].filter((b) => !b.hidden);
      expect(shown).toHaveLength(1);
      const [b] = shown;
      expect(says(b)).toEqual({ name: 'Spin', tip: 'Spin (Alt+S)', keys: 'Alt+S', on: 'false', off: null });
      on.set(true);
      manager.keymap.remap('spin', { key: 'x' });
      flush();
      expect(says(b)).toMatchObject({ tip: 'Spin (X)', keys: 'X', on: 'true' });
      b.click();
      expect(run).toHaveBeenCalledTimes(1);
      context.set({ busy: true });
      flush();
      expect(says(b)).toMatchObject({ tip: expect.stringMatching(/Busy\.$/), off: 'true' });
      // pressed all the same (a touch screen has no tip): said, not run
      b.click();
      expect(run).toHaveBeenCalledTimes(1);
      expect(told.at(-1)).toBe('blocked');
      warn.mockRestore();
    });

  it('a menu\u2019s row: a check, its key; one of none registered left out', () => {
    const { manager, on, run } = setup();
    on.set(true);
    const root = host(() => null);
    openContextMenu(
      root,
      { x: 0, y: 0 },
      [
        { id: 'a', command: 'spin' },
        { id: 'b', ...missing },
      ],
      undefined,
      {
        source: manager,
      },
    );
    const rows = [...root.querySelectorAll<HTMLElement>('[role^="menuitem"]')];
    expect(rows.map((r) => [r.getAttribute('role'), r.textContent, r.getAttribute('aria-checked')])).toEqual([
      ['menuitemcheckbox', 'SpinAlt+S', 'true'],
    ]);
    rows[0].click();
    expect(run).toHaveBeenCalledTimes(1);
  });

  it('a status message\u2019s action: a press runs it as the person and the message goes', () => {
    const { manager, run } = setup();
    const status = new StatusModel();
    const el = host(() => <StatusLine status={status} source={manager} />);
    status.post('Placed', 'success', { actions: [{ command: 'spin' }, missing] });
    flush();
    const button = [...el.querySelectorAll('button')].find((b) => b.textContent === 'Spin')!;
    expect(says(button)).toMatchObject({ tip: 'Spin (Alt+S)', keys: 'Alt+S' });
    button.click();
    flush();
    expect(run).toHaveBeenCalledTimes(1);
    expect(status.current.value).toBeUndefined();
  });

  it('a status message\u2019s action of a command nobody registered, or without a source, is not drawn', () => {
    const warn = vi.spyOn(console, 'warn').mockImplementation(() => {});
    const { manager, run } = setup();
    for (const source of [manager, undefined]) {
      const status = new StatusModel();
      const el = host(() => <StatusLine status={status} source={source} />);
      status.post('Placed', 'success', {
        actions: [missing, source ? { command: 'spin' } : missing, { label: 'Own', run }],
      });
      flush();
      const shown = [...el.querySelectorAll('button')].filter((b) => !b.closest('[hidden]') && b.textContent !== '');
      const blank = [...el.querySelectorAll('button')].filter(
        (b) => !b.closest('[hidden]') && !b.textContent && !b.getAttribute('aria-label'),
      );
      expect(shown.map((b) => b.textContent)).toEqual(source ? ['Spin', 'Own'] : ['Own']);
      expect(blank).toEqual([]);
    }
    warn.mockRestore();
  });

  it('a rail\u2019s item: its key under the icon', () => {
    const { manager, run } = setup();
    const m = mountShell([probeView('home', { place: 'head', order: 0 })], { source: manager });
    undo.push(() => m.dispose());
    m.shell.registerRailItems([
      { id: 'spin', command: 'spin' },
      { id: 'none', ...missing },
    ]);
    flush();
    const items = m.qa('nav [data-rail-button]').filter((b) => b.querySelector('[data-key-hint]'));
    expect(items.map((b) => b.getAttribute('aria-label'))).toEqual(['Spin']);
    expect(items[0].querySelector('[data-key-hint]')!.getAttribute('data-key-hint')).toBe('Alt+S');
    // the one nobody registered is not shown
    expect(m.qa('nav [data-rail-section="tools"] [data-rail-button]').map((b) => b.hidden)).toEqual([false, true]);
    items[0].click();
    expect(run).toHaveBeenCalledTimes(1);
  });
});

describe('an icon that comes and goes', () => {
  it('is drawn in its slot, the button and its focus kept', () => {
    const icon = new State<IconRef | undefined>(undefined);
    const el = host(() => <Button action={{ label: 'Eye', icon: icon as State<IconRef>, run: () => {} }} labelled />);
    const b = el.querySelector('button')!;
    const drawn = () => b.querySelectorAll(':scope > :not([hidden]) svg').length;
    b.focus();
    expect(drawn()).toBe(0);
    icon.set('eye');
    flush();
    expect(drawn()).toBe(1);
    icon.set(undefined);
    flush();
    expect(drawn()).toBe(0);
    expect(document.activeElement).toBe(b);
  });
});

describe('a toolbar\u2019s count', () => {
  it('over the button\u2019s corner and in its name; none at 0', () => {
    const count = new State(0);
    const el = host(() => (
      <Toolbar
        groups={[{ id: 'g', label: 'G', items: [{ id: 'a', label: 'Hidden', icon: 'eye-off', count, run: () => {} }] }]}
      />
    ));
    const b = el.querySelector('button')!;
    const pill = b.querySelector<HTMLElement>('.msui-toolbar-count')!;
    expect([pill.hidden, b.getAttribute('aria-label')]).toEqual([true, 'Hidden']);
    count.set(3);
    flush();
    expect([pill.hidden, pill.textContent, b.getAttribute('aria-label')]).toEqual([false, '3', 'Hidden (3)']);
  });
});
