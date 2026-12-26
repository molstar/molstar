/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `viewer.update` (_spec/models.md "SpecModel", Whole roots): a new version of the spec shown. No DOM.

import { createSeqSpec } from '@molstar/seq-core/lang';
import { location, rangesLocation } from '@molstar/seq-core/query';
import { afterEach, expect, it } from 'vitest';
import { DefaultSeqViewerSpec } from '../default-spec.js';
import type { SeqHistoryPort } from '../ports/history.js';
import { type UiHistory, uiHistory } from '../ui-history.js';
import { createSeqViewer, type SeqViewer } from '../viewer.js';
import { installFrames } from './frames.js';

const P = '/data/p';
const Section = '/views/main/prot';
function spec({ repeats = 20, other = true, title = 'x' } = {}) {
  const b = createSeqSpec({ title });
  const p = b.data.sequence('p', { alphabet: 'protein', letters: 'ACDEFGHIKLMNPQRSTVWY'.repeat(repeats) });
  for (const id of other ? ['main', 'other'] : ['main'])
    b.views.view(id, (v) => void v.section('prot', { of: p }).track('letters').layer('l', { type: 'letters' }));
  return b.build();
}

let frames: ReturnType<typeof installFrames> | undefined;
let v: SeqViewer | undefined;
afterEach(() => {
  v?.retire();
  frames?.restore();
  v = frames = undefined;
});
async function make(history?: SeqHistoryPort) {
  frames = installFrames();
  v = createSeqViewer({ ...DefaultSeqViewerSpec(), ui: undefined, ...(history ? { history } : {}) });
  await v.load(spec());
  return v;
}

it('what is past a shorter sequence’s end leaves the hover, an extent keeps the rest', async () => {
  const q = await make();
  const owner = {};
  q.hover.set({ section: Section, system: P, position: 150 }, owner);
  await q.update(spec({ title: 'y' }));
  expect(q.hover.current.position).toBe(150);
  await q.update(spec({ repeats: 6 }));
  expect(q.hover.active).toBe(false);
  q.hover.setLocation(rangesLocation(P, [90, 110]), owner);
  await q.update(spec({ repeats: 5 }));
  expect(q.hover.location()).toEqual(location({ parts: [{ system: P, ranges: [90, 100] }] }));
  await q.update(spec({ repeats: 4 }));
  expect(q.hover.active).toBe(false);
});

it('a shown view the new root lacks is said, and no longer once a root has it again', async () => {
  const q = await make();
  const missing = () => q.behaviorIssues.value.filter((i) => i.code === 'seq.viewer.view.missing').length;
  q.view.show('/views/other');
  await q.update(spec({ other: false }));
  expect(missing()).toBe(1);
  await q.update(spec({ other: false, title: 'y' }));
  expect(missing()).toBe(1);
  await q.update(spec());
  expect(missing()).toBe(0);
  expect(q.view.resolved.value?.address).toBe('/views/other');
});

it('the steps before it stay listed, and their undo is refused with why', async () => {
  let h!: UiHistory;
  const q = await make((participant) => (h = uiHistory()(participant) as UiHistory));
  await q.spec.patch('Title', { ops: [{ op: 'set', at: [], key: 'title', value: 'mine' }] });
  await q.update(spec({ title: 'host' }));
  expect(h.stack.steps.value).toHaveLength(1);
  expect(await h.stack.undo()).toMatchObject({ ok: false, code: 'unsafe' });
  expect(q.spec.root.value.params?.title).toBe('host');
});
