/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A viewer over another's document (_spec/composition.md "Composition", Over another viewer): one spec, one store, one
// selection; a view, a hover, a cursor and frames of its own; whichever ends first, the other stands and nothing is left.

import { derive, State } from '@molstar/core/reactive';
import { SeqCoreConfig } from '@molstar/seq-core/context';
import { EmptyKeys, location } from '@molstar/seq-core/query';
import { resolveViewNode } from '@molstar/seq-core/view';
import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import { viewerItem } from '../config.js';
import { DefaultSeqViewerSpec } from '../default-spec.js';
import { createLenses } from '../lens.js';
import { createSeqViewer, type SeqViewer } from '../viewer.js';
import { Gene, Protein, proteinOnGene, ProteinSection } from './fixture.js';
import { type Frames, installFrames } from './frames.js';

let frames: Frames;
let open: SeqViewer[] = [];

beforeEach(() => {
  frames = installFrames();
});
afterEach(() => {
  for (const v of open) v.retire();
  open = [];
  frames.restore();
});

const Over = '/views/main/over';

async function pair() {
  const first = createSeqViewer({ ...DefaultSeqViewerSpec(), ui: undefined });
  await first.load(proteinOnGene());
  first.resize(400);
  await first.settle();
  const shown = new State(true);
  const node = {
    kind: 'view',
    id: 'over',
    params: { layout: 'tracks' },
    children: [
      {
        kind: 'section',
        id: 's',
        params: { of: Protein },
        children: [
          { kind: 'track', id: 'l', params: {}, children: [{ kind: 'layer', id: 'l', params: { type: 'letters' } }] },
        ],
      },
    ],
  };
  const second = createSeqViewer({
    behaviors: DefaultSeqViewerSpec().behaviors,
    config: [
      [viewerItem('cursor.wrap' as never), true] as never,
      [SeqCoreConfig.render, { labelWidth: 0, labelGap: 0 }],
    ].slice(1) as never,
    over: {
      viewer: first,
      view: derive([first.view.model, shown], (m, on) =>
        on ? resolveViewNode(m, node, Over, first.context.kinds) : undefined,
      ),
    },
  });
  second.resize(200);
  await second.settle();
  frames.flush();
  open = [first, second];
  return { first, second, shown };
}

const residues = (a: number, b: number) => {
  const loc = location({ parts: [{ system: Protein, ranges: [a, b] }] });
  return { elements: EmptyKeys, location: loc, shown: loc };
};

describe('a viewer over another', () => {
  it('shows a view of its own of the first’s spec, with its own size and settings', async () => {
    const { first, second } = await pair();
    expect(second.spec).toBe(first.spec);
    expect(second.store).toBe(first.store);
    expect(second.view.resolved.value!.address).toBe(Over);
    expect(second.frame!.layout.width).toBe(200);
    expect(first.frame!.layout.width).toBe(400);
    expect(second.context.renderConfig.labelWidth).toBe(0);
    expect(first.context.renderConfig.labelWidth).not.toBe(0);
    await expect(second.load(proteinOnGene())).rejects.toThrow();
  });

  it('one selection and one set of highlights; a hover, a cursor and a window of its own', async () => {
    const { first, second } = await pair();
    second.selection.set(residues(1, 3));
    expect([...first.selection.value.value.shown.parts[0].ranges]).toEqual([1, 3]);
    first.highlight.set('host', residues(0, 1));
    second.draw();
    expect(second.emphasis.highlights).toHaveLength(1);
    first.selection.setCursor({ section: ProteinSection, system: Protein, position: 1 } as never);
    expect(second.selection.cursor.value).toBeUndefined();
    second.hover.set({ system: Protein, position: 2 } as never, {});
    expect(first.hover.active).toBe(false);
    second.view.setRange(`${Over}/s`, 0, 2);
    expect(first.view.isFitted(ProteinSection)).toBe(true);
  });

  it('follows an edit of the spec, and rewrites nothing of the first’s', async () => {
    const { first, second } = await pair();
    first.selection.set(residues(1, 3));
    await first.load(proteinOnGene({ title: 'again', twin: true }));
    frames.flush();
    expect(second.view.model.value).toBe(first.view.model.value);
    expect(second.draw()).toBeDefined();
    expect(second.view.resolved.value!.sections[0].axis.system).toBe(Protein);
  });

  it('drawn in turn with the first, a hover in one lays neither out again', async () => {
    const { first, second } = await pair();
    const owner = {};
    first.draw();
    second.draw();
    for (let i = 0; i < 4; i++) {
      first.hover.set({ system: Protein, position: i, section: ProteinSection } as never, owner);
      second.hover.set({ system: Protein, position: i } as never, owner);
      expect(first.draw()!.rebuilt).toBe(false);
      expect(second.draw()!.rebuilt).toBe(false);
    }
  });

  it('shows nothing where its view is none, and again', async () => {
    const { second, shown } = await pair();
    shown.set(false);
    expect(second.draw()).toBeUndefined();
    shown.set(true);
    expect(second.draw()).toBeDefined();
  });

  it('retired first, it leaves the first whole', async () => {
    const { first, second } = await pair();
    second.retire();
    first.selection.set(residues(0, 2));
    first.schedule();
    frames.flush();
    expect(first.retired).toBe(false);
    expect(first.draw()).toBeDefined();
    expect(first.store.store.coverage).toBeDefined();
    first.retire();
    expect([frames.callbacks, frames.timers.live]).toEqual([0, 0]);
  });

  it('ends with the first, and nothing is left of either', async () => {
    const { first, second } = await pair();
    second.schedule();
    first.retire();
    expect(second.retired).toBe(true);
    expect([frames.callbacks, frames.timers.live]).toEqual([0, 0]);
  });

  it('lenses end with it too: the follower, the pins, their timers', async () => {
    const { first } = await pair();
    const lenses = createLenses(first);
    lenses.follower.value.show({ section: ProteinSection, system: Protein, position: 1 });
    const { viewer } = lenses.follower.value;
    first.hover.set(
      { section: '/views/main/gene', system: Gene, position: 3 } as never,
      first.behaviors.get('hover').owner,
    );
    first.retire();
    expect(viewer.retired).toBe(true);
    expect([frames.callbacks, frames.timers.live]).toEqual([0, 0]);
  });
});
