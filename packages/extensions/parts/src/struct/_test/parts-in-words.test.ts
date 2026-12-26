/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import { setImportWords } from '@molstar/struct-plugin';
import * as api from '../index.js';
import { type Part, show, structure } from '../parts.js';
import { PartExamples } from '../parts-in-words.js';
import { Parts } from '../parts-only.js';
import { Page, textCanvas } from './page.js';

describe('a part as it is told', () => {
  let page: Page;
  textCanvas(beforeAll, afterAll);
  beforeAll(async () => {
    page = await Page.open();
  });
  afterAll(() => page.close());

  // biome-ignore lint/nursery/noImpliedEval: a line of the text, run as it is written
  const of = (code: string): any => new Function(...Object.keys(api), `return ${code}`)(...Object.values(api));

  for (const [name, [code]] of Object.entries(PartExamples))
    for (const line of code)
      it(line.slice(0, 80), async () => {
        if (name === 'toMVS') {
          // (of a view)
          expect(line).toBe('await toMVS(view)');
          return;
        }
        const part = name === 'definePart' ? of(line)('putty') : of(line);
        const crn = (...inside: Part[]) => structure({ url: 'https://files.test/crn.cif' }, ...inside);
        const shown: Part[] = !['distance', 'angle', 'dihedral', 'translate', 'rotate', 'transform'].includes(name)
          ? name === 'structure'
            ? [part]
            : name === 'superpose'
              ? [structure('1cbs'), crn(part)]
              : [structure('1cbs', show('cartoon'), part)]
          : [crn(show('cartoon'), part)];
        const { ok, issues } = await page.show(...shown);
        // (two proteins that are nothing alike: a hint says so)
        expect([ok, issues.filter((i) => !i.isHint)]).toEqual([true, []]);
      }, 60_000);
});

describe('the parts in what there is', () => {
  afterEach(() => setImportWords());

  it('are the calls of the entry, each with where its types are', async () => {
    const [area] = await Parts.areas!();
    const names = area.entries.map((e) => e.name);
    for (const part of ['structure', 'show', 'color', 'focus', 'superpose', 'words', 'definePart'])
      expect(names).toContain(part);
    // (nothing of this package's own inside)
    for (const own of ['Parts', 'refuse', 'isOfParts', 'notAPart']) expect(names).not.toContain(own);
    // each with how it is written
    expect(Object.keys(PartExamples).sort()).toEqual(names);
    expect(area.entries.find((e) => e.name === 'focus')!.about).toBe("focus('ligand')");
    expect(area.entries[0].more![0]).toContain('@molstar/parts-extension');
    setImportWords(undefined, 'https://cdn.test/molstar-view.d.ts');
    expect((await Parts.areas!())[0].entries[0].more![0]).toContain('https://cdn.test/molstar-view.d.ts');
  });
});
