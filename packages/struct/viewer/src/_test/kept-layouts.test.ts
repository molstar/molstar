// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A layout a person kept opens as it did when it was kept (viewer › Layout; ui shell §2, Persistence): the stored values
// and what they opened as are recorded (`kept-layouts.json`), not made by the code under test.

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import type { StructPlugin } from '@molstar/struct-plugin';
import { defaultPlugin, load1cbs } from './fixture.js';
import { Arrangements, asNow, keep, type KeptLayout, open, shown } from './kept-layouts.js';

const recorded = JSON.parse(readFileSync(resolve(import.meta.dirname, 'kept-layouts.json'), 'utf8')) as Record<
  string,
  KeptLayout
>;

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
  await load1cbs(plugin);
});
afterAll(async () => {
  await plugin?.dispose();
});

describe('a kept layout', () => {
  it('every arrangement is recorded', () => {
    expect(Object.keys(recorded)).toEqual(Object.keys(Arrangements));
  });

  it.each(Object.keys(Arrangements))('%s: opens at every width and is kept again as it was', async (name) => {
    const { kept, opened, saved } = recorded[name];
    const now = await open(plugin, kept);
    expect(shown(now.opened)).toEqual(shown(opened));
    expect(now.saved).toEqual(asNow(saved));
    // and what is stored now is kept again as it is (`seq`: the band shown takes the next id each time)
    const again = (await open(plugin, now.saved)).saved as { shell: { seq: number } };
    expect({ shell: { ...again.shell, seq: 0 } }).toEqual({
      shell: { ...(now.saved as typeof again).shell, seq: 0 },
    });
  });

  it.each(Object.keys(Arrangements))('%s: the same acts keep the same value', async (name) => {
    expect(await keep(plugin, name)).toEqual(asNow(recorded[name].kept));
  });
});
