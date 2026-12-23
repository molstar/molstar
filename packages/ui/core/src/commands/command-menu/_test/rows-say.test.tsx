/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it } from 'vitest';
import type { CommandDefinition } from '../../types.js';
import { flush } from '../../../dom/index.js';
import { manager, mount } from './fixture.js';

// What a row says of a way in (commands §4.3) and of a toggle (§2.6).

afterEach(() => {
  document.body.innerHTML = '';
});

const camera: CommandDefinition<object> = {
  id: 'camera.set',
  title: 'Set the camera…',
  category: 'Camera',
  presets: () => [
    { id: 'side', title: 'Side view', alone: true, values: { from: 'side' } },
    { id: 'top', title: 'from the top', values: { from: 'top' } },
  ],
  run: () => ({}),
};

describe('a preset’s row', () => {
  const title = (t: ReturnType<typeof mount>, words: string) =>
    t
      .options()
      .find((r) => r.textContent!.includes(words))
      ?.querySelector('span:nth-child(2)')?.textContent;

  it('one that stands alone says its own title; another follows its command’s', () => {
    const t = mount({ manager: manager([camera]) });
    t.type('side view');
    expect(title(t, 'Side view')).toBe('Side view');
    t.type('from the top');
    expect(title(t, 'from the top')).toBe('Set the camera from the top');
    // still found by its command's words with its own
    t.type('camera side');
    expect(title(t, 'Side view')).toBe('Side view');
    t.dispose();
  });
});

describe('a toggle’s row', () => {
  it('is checked while on, and follows the context', () => {
    const context = new State<{ on?: boolean }>({ on: true });
    const m = manager([], { context: context.asReadonly });
    m.register([
      { id: 'grid', title: 'Grid', category: 'View', on: (c: { on?: boolean }) => c.on, run: () => ({}) },
      { id: 'reset', title: 'Reset', category: 'View', run: () => ({}) },
      {
        id: 'broken',
        title: 'Broken',
        category: 'View',
        on: () => {
          throw new Error('no');
        },
        run: () => ({}),
      },
    ] as CommandDefinition<object>[]);
    const t = mount({ manager: m });
    const row = (title: string) => t.options().find((r) => r.textContent!.includes(title))!;
    const says = (title: string) => [
      row(title).getAttribute('aria-checked'),
      row(title).querySelectorAll('svg').length,
    ];
    expect(says('Grid')).toEqual(['true', 1]);
    expect(says('Reset')).toEqual([null, 0]);
    expect(says('Broken')).toEqual([null, 0]);
    context.set({ on: false });
    flush();
    expect(says('Grid')).toEqual(['false', 0]);
    t.dispose();
  });
});
