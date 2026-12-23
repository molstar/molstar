/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { Button } from '../../../components/button/button.js';
import { CommandManager } from '../../manager.js';
import type { CommandDefinition } from '../../types.js';
import { manager, mount, tick } from './fixture.js';

// A toggle's row and its button follow what it turns, while they are shown (commands §2.6).

afterEach(() => {
  document.body.innerHTML = '';
});

const toggle = (id: string, on: CommandDefinition<object>['on']): CommandDefinition<object> => ({
  id,
  title: id,
  category: 'View',
  on: on!,
  run: () => ({}),
});

describe('a toggle’s state while it is shown (commands §2.6)', () => {
  it('the check follows it in an open menu, the row staying; closed, nothing follows it', () => {
    const states = Array.from({ length: 60 }, () => new State<boolean | undefined>(false));
    const menu = mount({ manager: manager(states.map((s, i) => toggle(`grid ${i}`, () => s.asReadonly))) });
    menu.type('grid 0');
    const row = menu.options()[0];
    const says = () => [row.getAttribute('aria-checked'), !!row.querySelector('svg')];
    expect(row.getAttribute('aria-checked')).toBe('false');
    states[0].set(true);
    flush();
    expect(menu.options()[0]).toBe(row);
    expect(says()).toEqual(['true', true]);
    states[0].set(undefined);
    flush();
    expect(row.hasAttribute('aria-checked')).toBe(false);
    menu.dispose();
    expect(states.filter((s) => s.observed)).toEqual([]);
  });

  it('a menu not open follows none of them', () => {
    const states = Array.from({ length: 60 }, () => new State<boolean | undefined>(false));
    const m = manager(states.map((s, i) => toggle(`grid ${i}`, () => s.asReadonly)));
    m.query('grid');
    m.catalogue();
    expect(states.filter((s) => s.observed)).toEqual([]);
  });

  it('a button is pressed while it is on, and follows the state its context gives', async () => {
    const a = new State<boolean | undefined>(true);
    const b = new State<boolean | undefined>(false);
    const ctx = new State<{ on: State<boolean | undefined> | boolean }>({ on: a });
    const m = new CommandManager<{ on: State<boolean | undefined> | boolean }>({
      context: ctx.asReadonly,
      formats: { get: () => undefined },
    });
    m.register([
      { id: 'grid', title: 'Grid', category: 'View', on: (c) => c.on, run: () => ({}) },
      { id: 'go', title: 'Go', category: 'View', run: () => ({}) },
    ]);
    const at = document.createElement('div');
    document.body.append(at);
    const dispose = render(
      () => (
        <div>
          <Button action={{ command: 'grid' }} source={m} labelled />
          <Button action={{ command: 'go' }} source={m} labelled />
        </div>
      ),
      at,
    );
    await tick();
    const [grid, go] = [...at.querySelectorAll('button')];
    const pressed = () => (flush(), grid.getAttribute('aria-pressed'));
    expect(pressed()).toBe('true');
    expect(go.hasAttribute('aria-pressed')).toBe(false);
    a.set(false);
    expect(pressed()).toBe('false');
    ctx.set({ on: b });
    b.set(true);
    expect(pressed()).toBe('true');
    expect(a.observed).toBe(false);
    ctx.set({ on: false });
    expect(pressed()).toBe('false');
    dispose();
    expect([a, b].filter((s) => s.observed)).toEqual([]);
  });
});
