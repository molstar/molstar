/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// An element named by an integer id through the viewer (seq-core's _spec/data.md "Data", Long integers): a link in the
// URL, a mark (a highlight channel), a bookmark, the selection read back as an address, and a row picked in one section
// and met in another that draws the same data.

import type { Node } from '@molstar/core/repr/tree';
import { createSeqSpec } from '@molstar/seq-core/lang';
import { printLink } from '@molstar/seq-core/query';
import { recordDrawLists } from '@molstar/seq-core/render';
import { afterEach, describe, expect, it } from 'vitest';
import { viewerItem } from '../config.js';
import { DefaultSeqViewerSpec } from '../default-spec.js';
import { createSeqViewer, type SeqViewer } from '../viewer.js';
import { type Frames, installFrames } from './frames.js';

const Long = 720575940623626001n;
const Cells = '/data/cells';
const P = '/data/p';

/** Two sections of one protein, each with the cells: a long id at [0, 3), 7 at [5, 9), inline or read from a source. */
function spec(from: 'inline' | 'source'): Node {
  const b = createSeqSpec({ title: 'cells' });
  const p = b.data.sequence('p', { alphabet: 'protein', letters: 'MEEPQSDPSV' });
  const cells =
    from === 'inline'
      ? b.data.ranges('cells', { target: p, rows: { start: [0, 5], end: [3, 9], id: [`${Long}`, '7'] } })
      : b.data.ranges('cells', {
          target: p,
          source: b.data.source('file', {
            format: 'json',
            system: 'p',
            value: [
              { start: 0, end: 3, id: Long },
              { start: 5, end: 9, id: 7 },
            ] as never,
          }),
        });
  if (from === 'inline') b.refs.ref('seven', { to: `${cells}/(item :id 7)` });
  b.views.view('main', (v) => {
    for (const id of ['one', 'two'])
      v.section(id, { of: p }).track('cells', { height: 24 }).layer('l', { type: 'ranges', data: cells });
  });
  return b.build();
}

let frames: Frames | undefined;
let viewer: SeqViewer | undefined;
afterEach(() => {
  viewer?.retire();
  frames?.restore();
  viewer = undefined;
  frames = undefined;
});

async function make(from: 'inline' | 'source'): Promise<SeqViewer> {
  frames = installFrames();
  viewer = createSeqViewer({
    ...DefaultSeqViewerSpec(),
    ui: undefined,
    config: [
      [viewerItem('viewport.maxPxPerPosition'), 1000],
      [viewerItem('navigator.form'), 'none'],
    ],
  });
  await viewer.load(spec(from));
  viewer.resize(600);
  for (let i = 0; i < 4; i++) {
    await viewer.settle();
    frames.flush();
    viewer.draw();
  }
  return viewer;
}

/** A click on a position's item in a section. */
function click(v: SeqViewer, section: number, position: number) {
  const s = v.frame!.layout.sections[section];
  const { box } = s.tracks[0];
  const x = (s.axis!.x(position) + s.axis!.x(position + 1)) / 2;
  const y = box.y + 6;
  v.input.move(x, y, {});
  v.input.down(x, y, {});
  v.input.up();
  v.input.click(x, y, {});
}

const selected = (v: SeqViewer) => v.selection.value.value.elements.keys.map((k) => k.key);
const shown = (v: SeqViewer) => [...(v.selection.value.value.shown.parts.find((x) => x.system === P)?.ranges ?? [])];

/** Each address of the two items, in the forms a link or a saved spec holds. */
const Asked: readonly [string, string, number[]][] = [
  ['7', '7', [5, 9]],
  ['"7"', '7', [5, 9]],
  [`${Long}`, `${Long}`, [0, 3]],
  [`"${Long}"`, `${Long}`, [0, 3]],
];

describe('an element named by an integer id', () => {
  it('is selected by a link, by either form of its address, and again by the address read back', async () => {
    const v = await make('inline');
    for (const [id, key, range] of Asked) {
      const link = printLink({ actions: [{ action: 'select', address: `${Cells}/(item :id ${id})` }] });
      expect(
        v.runLink(link)?.outcomes.map((o) => o.done),
        id,
      ).toEqual([true]);
      expect(selected(v)).toEqual([key]);
      expect(shown(v)).toEqual(range);
      const back = v.addresses.selectionAddress()!;
      v.selection.clear();
      expect(v.addresses.select(back).done).toBe(true);
      expect(selected(v)).toEqual([key]);
      v.selection.clear();
    }
  });

  it('is marked by a highlight channel, and named by a bookmark', async () => {
    const v = await make('inline');
    for (const [id, key] of Asked) {
      const mark = printLink({
        actions: [{ action: 'highlight', address: `${Cells}/(item :id ${id})` }],
        channel: 'paper',
      });
      v.runLink(mark);
      expect(v.highlight.get('paper')?.elements.keys, id).toEqual([{ owner: Cells, key }]);
      frames!.flush();
      expect(recordDrawLists(v.frame!.lists, ['highlight'])).toContain('rect');
      v.highlight.clear('paper');
    }
    expect(v.addresses.select('/refs/seven').done).toBe(true);
    expect(selected(v)).toEqual(['7']);
  });

  it.each(['inline', 'source'] as const)('picked in one section is the one picked in another (%s)', async (from) => {
    const v = await make(from);
    for (const [position, key, range] of [
      [6, '7', [5, 9]],
      [1, `${Long}`, [0, 3]],
    ] as const) {
      click(v, 0, position);
      expect(selected(v)).toEqual([key]);
      expect(shown(v)).toEqual(range);
      // the same element: a click on the only one selected clears it
      click(v, 1, position);
      expect(selected(v)).toEqual([]);
    }
  });
});
