/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import type { Node } from '@molstar/core/repr/tree';
import type { SeqViewer } from '@molstar/seq-viewer/headless';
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
  // where the gestures lead, not the way there
  viewer.hostReducedMotion = () => true;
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
    // named as the inspector names them, with no label column in the band: the data from the band's edge
    expect(s.tracks.map((t) => t.track.label)).toEqual(['Ruler', 'Residues', 'Secondary structure']);
    expect(s.tracks.map((t) => t.labelText)).toEqual(['', '', '']);
    expect(s.tracks[1].box.x).toBeLessThan(24);
    // the ruler above the rows it numbers
    const [ruler, residues, ss] = s.tracks;
    expect(ruler.box.y).toBeLessThan(residues.box.y);
    expect(residues.box.y).toBeLessThan(ss.box.y);
    // one row: every block on the same tracks (no line a chain)
    expect(s.tracks).toHaveLength(3);
  });

  it("the ink: the canvas color under the view, its wells @molstar/ui's well on that color, so no card of its own", () => {
    // the well is the surfaces' token read where `--msui-bg` is the canvas's color: that color under the text at the
    // theme's well mix (a dark theme's larger)
    for (const color of ['#000000', 'white'])
      expect(inkProperties(inkForColor(color))).toEqual({
        '--msui-bg': color,
        '--seq-track': 'var(--msui-surface-well)',
      });
  });
});

describe('the band drawn', () => {
  it('the ruler numbers each block by its residues; the secondary structure an item an element', async () => {
    const { svg } = await viewer.renderSvg({ dpr: 1 });
    const texts = [...svg.matchAll(/<text[^>]*>([^<]*)<\/text>/g)].map((m) => m[1]);
    // the protein chains (C, D, E: residues 94 to 312, label_seq_id from 1) each numbered from their start
    for (const n of ['50', '100', '150', '200']) expect(texts.filter((t) => t === n).length).toBe(3);
    // the chains' names over their blocks; no track's name (no label column)
    for (const n of ['A', 'B', 'C', 'D', 'E']) expect(texts).toContain(n);
    for (const n of ['Ruler', 'Residues', 'Secondary structure']) expect(texts).not.toContain(n);
    // every element of the three protein chains' assignments drawn once, a shape in its class's color
    const ranges: Node[] = [];
    const walk = (n: Node) => {
      if (n.kind === 'ranges') ranges.push(n);
      for (const c of n.children ?? []) walk(c);
    };
    walk(viewer.spec.root.value);
    const classes = { helix: 0, strand: 0, turn: 0 };
    for (const n of ranges) {
      const c = (n.params?.rows as { category: { dict: (keyof typeof classes)[]; codes: ArrayLike<number> } }).category;
      for (let i = 0; i < c.codes.length; i++) classes[c.dict[c.codes[i]]]++;
    }
    expect(classes.helix + classes.strand + classes.turn).toBeGreaterThan(30);
    const hex = (c: number) => `#${(c >>> 8).toString(16).padStart(6, '0')}`;
    const fills = (token: 'seq-ss-helix' | 'seq-ss-strand' | 'seq-ss-turn') =>
      svg.split(`fill="${hex(viewer.tokens.colors[token])}"`).length - 1;
    expect([fills('seq-ss-helix'), fills('seq-ss-strand'), fills('seq-ss-turn')]).toEqual([
      classes.helix,
      classes.strand,
      classes.turn,
    ]);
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
