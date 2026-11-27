/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { QuickStyles } from '../styles.js';
import { paintLook, PresetLooks, thumbnailOf } from '../thumbnails.js';

// The menu rows' pictures (plugin › Presets › Menu): each look painted on the reference structure, recognisable.

const count = (svg: string, re: RegExp) => (svg.match(re) ?? []).length;

describe('painted thumbnails', () => {
  it('each look on the reference structure: a ribbon through its Cαs, balls and sticks, spheres, a surface’s blob', () => {
    const cartoon = paintLook({ parts: [{ part: 'polymer', type: 'cartoon' }] });
    // two chains, each one smooth path through its points
    expect(count(cartoon, /<path /g)).toBe(2);
    expect(count(cartoon, / Q/g)).toBeGreaterThan(60);
    const sticks = paintLook({ parts: [{ part: 'polymer', type: 'ball-and-stick' }] });
    expect(count(sticks, /r="1.15"/g)).toBeGreaterThan(60);
    const spheres = paintLook({ parts: [{ part: 'polymer', type: 'spacefill' }] });
    expect(count(spheres, /r="3.1"/g)).toBeGreaterThan(60);
    const surface = paintLook({ parts: [{ part: 'polymer', type: 'molecular-surface' }] });
    expect(count(surface, /r="5.4"/g)).toBeGreaterThan(60);
    // the hemes by element where the theme is element symbol: iron and oxygen in their own colors
    const ligand = paintLook({ parts: [{ part: 'ligand', type: 'ball-and-stick', color: 'element-symbol' }] });
    expect(ligand).toContain('#e06633');
    expect(ligand).toContain('#ff0d0d');
    // an outline is a silhouette in ink under the colored balls
    const outlined = paintLook({ parts: [{ part: 'all', type: 'spacefill' }], outline: true });
    expect(count(outlined, /fill="#262626"/g)).toBeGreaterThan(60);
  });

  it('the built-in presets and the quick styles: each its own picture, but the empty one', () => {
    const pictures = new Map<string, string>();
    for (const [id, look] of [...Object.entries(PresetLooks), ...QuickStyles.map((s) => [s.id, s.painted] as const)]) {
      const svg = thumbnailOf(look);
      expect(svg.startsWith('data:image/svg+xml,')).toBe(true);
      pictures.set(id, svg);
    }
    // the same look gives the same picture (auto-lod and coarse-surface are both a coarse surface; default is auto's)
    const distinct = new Set(pictures.values());
    expect(distinct.size).toBeGreaterThanOrEqual(pictures.size - 3);
    expect(pictures.get('polymer-cartoon')).not.toBe(pictures.get('molecular-surface'));
    expect(pictures.get('illustrative')).not.toBe(pictures.get('mesoscale'));
  });
});
