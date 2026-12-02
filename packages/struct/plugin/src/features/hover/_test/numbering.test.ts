/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { load1cbs, sceneFeatures, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import { QueryLanguages } from '../../../selection/languages.js';
import { hemeCif } from '../../../testing-cifs.js';
import { Focus } from '../../focus/index.js';
import { Selection } from '../../selection/index.js';
import { Hover } from '../index.js';

// EC-327: a hover label over a residue whose author and label numbering differ (the heme's methionine: label 1, author
// 23; chain label B, author A) shows the person's numbering (`config.targets.numbering`) and the other beside it, named
// (plugin › Interaction › Labels).

async function labelsFor(numbering: 'auth' | 'label', target: string) {
  const p = await sceneTestPlugin({
    features: [...sceneFeatures(), QueryLanguages, Selection, Focus, Hover],
    config: { targets: { numbering } },
  });
  await load1cbs(p.engine, 'heme', hemeCif());
  await p.settle();
  await p.run('hover.set', { target });
  const lines = p.models.hover.current.value!.lines.map((l) => l.text);
  await p.dispose();
  return lines;
}

describe('EC-327: the hover label with differing numbering', () => {
  it('author numbering (the default): the author’s first, the label’s beside it', async () => {
    const lines = await labelsFor('auth', 'A:23');
    expect(lines[0]).toBe('<b>MET 23</b> <small>label 1</small>');
    expect(lines[1]).toMatch(/^Chain <b>A<\/b>/);
  });

  it('label numbering: the label’s first, the author’s beside it', async () => {
    const lines = await labelsFor('label', 'label:A:1');
    expect(lines[0]).toBe('<b>MET 1</b> <small>auth 23</small>');
    expect(lines[1]).toMatch(/^Chain <b>A<\/b>/);
  });

  it('a chain whose names differ says both', async () => {
    const lines = await labelsFor('auth', 'A:508');
    expect(lines.find((l) => l.startsWith('Chain'))).toMatch(/^Chain <b>A<\/b> <small>label B<\/small>/);
    const label = await labelsFor('label', 'label:B');
    expect(label.find((l) => l.startsWith('Chain'))).toMatch(/^Chain <b>B<\/b> <small>auth A<\/small>/);
  });
});
