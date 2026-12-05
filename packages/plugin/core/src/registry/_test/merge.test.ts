/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import type { PluginRegistryEntry } from '@molstar/plugin/spec';
import { mergeRegistryEntries } from '../merge.js';

const a = { name: 'a' } as any;
const b = { name: 'b' } as any;
const c = { name: 'c' } as any;

describe('mergeRegistryEntries', () => {
  it('concatenates the lists of the same registry in order', () => {
    const merged = mergeRegistryEntries(
      { structure: { representations: [a] } },
      { structure: { representations: [b], themes: { color: [c] } } },
      { volume: { representations: [c] } },
    );
    expect(merged).toEqual({
      structure: { representations: [a, b], themes: { color: [c] } },
      volume: { representations: [c] },
    });
  });

  it('lists a provider once', () => {
    const merged = mergeRegistryEntries(
      { structure: { representations: [a, b] } },
      { structure: { representations: [b, a, c] } },
    );
    expect(merged.structure!.representations).toEqual([a, b, c]);
  });

  it('merges nested records and leaves the input unchanged', () => {
    const one: PluginRegistryEntry = { structure: { themes: { color: [a] }, presets: { hierarchy: [b] } } };
    const two: PluginRegistryEntry = { structure: { themes: { size: [c] }, presets: { hierarchy: [a] } } };
    const merged = mergeRegistryEntries(one, two);
    expect(merged.structure!.themes).toEqual({ color: [a], size: [c] });
    expect(merged.structure!.presets!.hierarchy).toEqual([b, a]);
    expect(one.structure!.presets!.hierarchy).toEqual([b]);
    expect(two.structure!.themes).toEqual({ size: [c] });
  });

  it('keeps the classes of the passes as they are, the same from every entry; different ones an error', () => {
    class One {
      static programs = [];
    }
    class Two {}
    const merged = mergeRegistryEntries(
      { canvas3d: { passes: { wboit: One } as any } },
      { canvas3d: { passes: { wboit: One, dpoit: Two } as any, effects: [a] } },
    );
    expect((merged.canvas3d!.passes as any).wboit).toBe(One);
    expect((merged.canvas3d!.passes as any).dpoit).toBe(Two);
    expect(merged.canvas3d!.effects).toEqual([a]);
    expect(() =>
      mergeRegistryEntries(
        { canvas3d: { passes: { wboit: One } as any } },
        { canvas3d: { passes: { wboit: Two } as any } },
      ),
    ).toThrow(/canvas3d\.passes\.wboit/);
  });

  it('merges nothing into an empty entry', () => {
    expect(mergeRegistryEntries()).toEqual({});
  });
});
