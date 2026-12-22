/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { sampleManager } from '../_stories/sample.js';
import { mount, tick } from './fixture.js';

// What the menu was opened for (commands §5.1, `values`): offered to every command picked in it.

afterEach(() => {
  document.body.innerHTML = '';
});

const row = (t: ReturnType<typeof mount>, title: string) => t.options().find((r) => r.textContent!.includes(title))!;

describe('a menu opened for an item', () => {
  it('a row runs on it, a sentence starts with it, a row that cannot says why; the next menu has none of it', async () => {
    const { manager, log } = sampleManager();
    let t = mount({ manager, group: 'strand', values: { strand: 'B' } });
    expect(row(t, 'Cut the strand').textContent).toContain('Strand B is locked.');
    expect(row(t, 'Cut the strand').getAttribute('aria-disabled')).toBe('true');
    row(t, 'Label the strand').click();
    await tick();
    expect(log.value).toEqual(['Labelled strand B.']);
    t.dispose();

    t = mount({ manager, group: 'strand', values: { strand: 'A' } });
    expect(row(t, 'Cut the strand').getAttribute('aria-disabled')).toBeNull();
    row(t, 'Cut the strand').click();
    expect(manager.active.value!.values()).toMatchObject({ strand: 'A' });
    t.dispose();
    manager.close();

    t = mount({ manager });
    t.type('cut the strand');
    row(t, 'Cut the strand').click();
    expect(manager.active.value!.values().strand ?? '').toBe('');
    t.dispose();
  });
});
