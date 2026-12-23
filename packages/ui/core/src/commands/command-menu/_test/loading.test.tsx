// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { afterEach, describe, expect, it } from 'vitest';
import { flush } from '../../../dom/index.js';
import type { CommandDefinition } from '../../types.js';
import { manager, mount, tick } from './fixture.js';

// A row whose part loads first (commands §4.2.1): the menu says so and asks; what the person does next leaves it.

afterEach(() => {
  document.body.innerHTML = '';
});

function setup() {
  let release!: () => void;
  const gate = new Promise<void>((r) => (release = r));
  const stub: CommandDefinition<object> = {
    id: 'stub',
    title: 'Show the envelope',
    category: 'All',
    run: () => ({}),
    load: async () => {
      await gate;
      delete stub.load;
      stub.params = () => ({ size: PD.Numeric(2) });
    },
  };
  const m = manager([
    stub,
    { id: 'no', title: 'Show nothing', category: 'All', when: () => 'Not now.', run: () => ({}) },
    { id: 'in', title: 'Inside', category: 'All', group: 'g', run: () => ({}) },
  ]);
  m.registerGroups([{ id: 'g', title: 'Show group' }]);
  const menu = mount({ manager: m });
  menu.type('show');
  const pick = (title: string) => {
    menu
      .options()
      .find((o) => o.textContent?.includes(title))!
      .click();
    flush();
  };
  pick('envelope');
  expect(menu.container.textContent).toContain('Loading…');
  return { m, menu, pick, release };
}

describe('a pick that loads (commands §4.2.1)', () => {
  it('asks once it is loaded, the menu open', async () => {
    const { m, menu, release } = setup();
    release();
    await tick();
    flush();
    expect(m.active.value?.command.id).toBe('stub');
    expect(menu.closed()).toBe(0);
    menu.dispose();
  });

  const nexts: [string, (s: ReturnType<typeof setup>) => void][] = [
    ['typing', (s) => s.menu.type('sho')],
    ['a row that is refused', (s) => s.pick('nothing')],
    ['a group entered', (s) => s.pick('group')],
    ['closing', (s) => s.menu.dispose()],
  ];
  it.each(nexts)('%s leaves it: nothing opens later', async (_name, next) => {
    const s = setup();
    next(s);
    s.release();
    await tick();
    flush();
    expect(s.m.active.value).toBeUndefined();
    expect(s.menu.container.textContent).not.toContain('Loading…');
    s.menu.dispose();
  });
});
