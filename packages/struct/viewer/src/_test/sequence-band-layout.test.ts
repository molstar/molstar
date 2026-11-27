/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import type { SeqViewer } from '@molstar/seqx-viewer/headless';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import type { StructPlugin } from '@molstar/struct-plugin';
import { inkForColor } from '@molstar/ui/stage/canvas-ink';
import { BandBrush, inkProperties } from '../views/sequence/band-view.js';
import { defaultPlugin } from './fixture.js';

// The band's layout, ink and brush, headless (viewer › Sequence): the plugin's Seq* viewer laid out as the band draws
// it, the ink's properties, the ruler rail as the band's range brush.

let plugin: StructPlugin;
let viewer: SeqViewer;
let undo: () => void;
beforeAll(async () => {
  plugin = await defaultPlugin();
  const name = '1tup.bcif';
  const bytes = new Uint8Array(readFileSync(resolve(import.meta.dirname, '../../../../../data/examples', name)));
  const r = await plugin.commands.run('data.load-files', { files: [{ name, bytes }] } as never);
  if (!r.ok) throw new Error(r.message);
  await plugin.settle();
  viewer = await plugin.models.sequence.viewer();
  undo = await viewer.extend(BandBrush);
  viewer.resize(1100, 140);
  viewer.draw();
});
afterAll(async () => {
  undo?.();
  await plugin?.dispose();
});

const section = () => viewer.frame!.layout.sections[0];
const range = () => {
  const s = viewer.view.get(section().section.address)!;
  return [s.start, s.end] as const;
};

describe('the band laid out', () => {
  it("1TUP's five chains: one section, one row of a block a chain (copies each), the ruler on top, then residues and secondary structure", () => {
    const sections = viewer.frame!.layout.sections;
    expect(sections).toHaveLength(1);
    const s = section();
    expect(s.section.blocks.map((b) => b.label)).toEqual(['A', 'B', 'C', 'D', 'E']);
    expect(s.tracks.map((t) => t.labelText)).toEqual(['Ruler', 'Residues', 'Secondary structure']);
    // the ruler above the rows it numbers
    const [ruler, residues, ss] = s.tracks;
    expect(ruler.box.y).toBeLessThan(residues.box.y);
    expect(residues.box.y).toBeLessThan(ss.box.y);
    // one row: every block on the same tracks (no line a chain)
    expect(s.tracks).toHaveLength(3);
  });

  it('the ink: the canvas color under the view and its wells, so no card of its own', () => {
    expect(inkProperties(inkForColor('#000000'))).toEqual({ '--msui-bg': '#000000', '--seq-track': '#000000' });
    expect(inkProperties(inkForColor('white'))).toEqual({ '--msui-bg': 'white', '--seq-track': 'white' });
  });
});

describe('the brush (the ruler rail)', () => {
  it('live at the fit; a sweep on it zooms to the region; a double-click fits again', () => {
    viewer.draw();
    const r = section().rail!;
    expect(r.active).toBe(true);
    const y = r.bottom - 2;
    const at = (f: number) => r.x + f * r.width;
    expect(viewer.hit(at(0.5), y)?.navigator).toBe('rail');
    const [s0, e0] = range();
    expect(viewer.input.down(at(0.2), y)).toBe(true);
    viewer.input.move(at(0.4), y);
    viewer.input.up();
    viewer.draw();
    const [s1, e1] = range();
    expect(e1 - s1).toBeLessThan((e0 - s0) * 0.35);
    expect(s1).toBeGreaterThan(s0);
    expect(viewer.input.doubleClick(at(0.9), y)).toBe(true);
    viewer.draw();
    const [s2, e2] = range();
    expect(e2 - s2).toBeGreaterThan((e1 - s1) * 2);
  });

  it('without the band (its extension undone) the rail takes no gesture', async () => {
    undo();
    viewer.draw();
    const r = section().rail;
    expect(r?.active ?? false).toBe(false);
    undo = await viewer.extend(BandBrush);
    viewer.draw();
    expect(section().rail!.active).toBe(true);
  });
});
