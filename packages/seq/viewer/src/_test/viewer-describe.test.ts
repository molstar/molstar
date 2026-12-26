/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, expect, it } from 'vitest';
import { DefaultSeqViewerSpec } from '../default-spec.js';
import { createSeqViewer, type SeqViewer } from '../viewer.js';
import { proteinOnGene } from './fixture.js';
import { type Frames, installFrames } from './frames.js';

// What `viewer.describe({ can })` prints to run (viewer › Commands › Describing): each line as it stands.

let frames: Frames | undefined;
let viewer: SeqViewer | undefined;
afterEach(() => {
  viewer?.retire();
  frames?.restore();
  viewer = frames = undefined;
});

const make = async (spec?: ReturnType<typeof proteinOnGene>) => {
  frames = installFrames();
  viewer = createSeqViewer({ ...DefaultSeqViewerSpec(), ui: undefined });
  if (spec) await viewer.load(spec);
  viewer.resize(600);
  await viewer.settle();
  frames.flush();
  return viewer;
};

it('a line to run is whole, and of what is shown', async () => {
  const v = await make(proteinOnGene());
  const seen: string[] = [];
  const wrong: string[] = [];
  const when: string[] = [];
  for (const { id } of v.commands) {
    const text = await v.describe({ can: id });
    const line = /^ {2}Run: (.*)$/m.exec(text)?.[1];
    const not = /^ {2}Not now: (.*)$/m.exec(text)?.[1];
    if (not) when.push(`${id}: ${not}`);
    if (!line) continue;
    expect(not).toBeUndefined();
    seen.push(id);
    try {
      // biome-ignore lint/nursery/noImpliedEval: a line of the text, run as it is written
      const run = new Function('viewer', `return (async () => ${line})()`)(v);
      // (a move of the view ends with a frame; what asks the reader waits for one that is not there)
      let r: string | undefined;
      const told = run.then((o: typeof r) => (r = o));
      for (let i = 0; i < 5; i++) {
        frames!.flush();
        await Promise.race([told, new Promise((done) => setTimeout(done))]);
      }
      told.catch(() => {});
      if (/^No\b|names no|not /i.test(String(r ?? ''))) wrong.push(`${line}: ${r}`);
    } catch (e) {
      wrong.push(`${line}: THREW ${e}`);
    }
  }
  expect(wrong).toEqual([]);
  expect(when).toContain('rows.pin: No rows there');
  expect(seen).toEqual(expect.arrayContaining(['address.focus', 'track.hide', 'layer.color', 'view.fit']));
});

it('with nothing shown no line names a section', async () => {
  const v = await make();
  for (const { id } of v.commands) expect(await v.describe({ can: id })).not.toMatch(/Run: .*(?:\/views\/|…)/);
});
