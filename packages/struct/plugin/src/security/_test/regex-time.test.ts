/**
 * Copyright (c) 2026 Mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// (plugin › Security › Bounds) a document's patterns end soon, whatever they are and whatever texts it puts together.

import { CIF } from '@molstar/io/reader/cif';
import { trajectoryFromMmCIF } from '@molstar/model/formats/structure/mmcif';
import { QueryContext, Structure, StructureSelection } from '@molstar/model/model/structure';
import { compile } from '@molstar/model/script/runtime/query/compiler';
import { MolScriptBuilder as MS } from '@molstar/struct-query-language/language/builder';
import { trustPatterns } from '@molstar/struct-query-language/language/regex';
import { transpiler as vmd } from '@molstar/struct-query-language/transpilers/vmd/parser';
import { bestOf, isBounded, itWithin } from '@molstar/test-harness/timing';
import { beforeAll, describe, expect, it } from 'vitest';
import { cif1cbs } from '../../engine/_test/fixture.js';

const Name = 'CELLULAR RETINOIC ACID BINDING PROTEIN TYPE II';
async function structureOf(name = Name) {
  const parsed = await CIF.parse(cif1cbs().replace(Name, name)).run();
  if (parsed.isError) throw new Error(parsed.message);
  return Structure.ofModel((await trajectoryFromMmCIF(parsed.result.blocks[0]).run()).representative);
}
let structure: Structure;
beforeAll(async () => {
  structure = await structureOf();
});

const Description = MS.ammp('entityDescription');
/** As a document has it: no call of its is code's. */
const written = (e: unknown) => JSON.parse(JSON.stringify(e));
const atomsWith = (test: any) => MS.struct.generator.atomGroups({ 'atom-test': test });
const match = (pattern: any, text: any = Description) =>
  atomsWith(MS.core.str.match([typeof pattern === 'string' ? MS.re(pattern) : pattern, text]));
const count = (e: any, of = structure) =>
  StructureSelection.unionStructure(compile<StructureSelection>(e)(new QueryContext(of))).elementCount;
const ended = (e: any, of?: Structure) => {
  try {
    return count(written(e), of);
  } catch (error) {
    return (error as Error).message;
  }
};
const perAtom = (text: string) => MS.core.str.concat([text, MS.core.type.str([MS.ammp('id')])]);
const TooMuch = /^The query asks and compares too much/;

/** What came past the readers of patterns before (the review's cases): on the texts that made them last. */
const Endless: readonly (readonly [string, any, RegExp | number])[] = [
  ['an X that is no hex', match('^(\\X41|X41)+$', `${'X41'.repeat(30)}!`), 0],
  ['in a class', match('^([\\X41]|4)+$', `${'4'.repeat(90)}!`), 0],
  ['a long count', match(`^(a{${'0'.repeat(45)}1,})+$`, `${'a'.repeat(90)}!`), 0],
  ['a count without end', match(`^(?:a{1,${'9'.repeat(45)}})+$`, `${'a'.repeat(90)}!`), /larger than 2000 states/],
  ['repeats in one another', match('^(a+)+$', `${'a'.repeat(5000)}!`), 0],
  ['a literal too long', match('x.*y', 'x'.repeat(100_001)), /is too long for a pattern/],
  ['a long literal', match('x.*y', 'x'.repeat(100_000)), 0],
  ['another text for each atom', match('x.*y', perAtom('x'.repeat(9000))), TooMuch],
  ['alternatives apart', match('^.*(abc|bca|cab).*(abc|bca|cab).*(abc|bca|cab)!', perAtom('abc'.repeat(500))), TooMuch],
  ['another pattern for each atom', match(MS.core.type.regex([perAtom('(x|y)*'.repeat(80))]), Description), TooMuch],
  ['a pattern read for each atom', match(MS.core.type.regex([perAtom('[ab]'.repeat(300))]), Description), TooMuch],
  [
    'many constant ones, long',
    atomsWith(
      MS.core.logic.or(
        Array.from({ length: 200 }, (_, i) => MS.core.str.match([MS.re(`${'ab'.repeat(900)}${i}`), 'x'])),
      ),
    ),
    TooMuch,
  ],
  ['a pattern of a million letters', match('ab'.repeat(500_000)), /1000000 letters, 4000 at most/],
  // (looked up in one set)
  [
    'long texts compared',
    atomsWith(
      MS.core.logic.or(
        Array.from({ length: 200 }, (_, i) => MS.core.rel.eq([perAtom('x'.repeat(5000)), `${'x'.repeat(5000)}${i}`])),
      ),
    ),
    199,
  ],
  ['texts put together alone', atomsWith(MS.core.rel.eq([perAtom('x'.repeat(200_000)), 'x'])), TooMuch],
  [
    'many patterns',
    atomsWith(
      MS.core.logic.or(
        Array.from({ length: 60 }, (_, i) => MS.core.str.match([MS.re(`x.*x.*${i}y`), perAtom('x'.repeat(100))])),
      ),
    ),
    TooMuch,
  ],
]; // prettier-ignore

describe('what a document has, in time', () => {
  itWithin('each of the cases that lasted', (within) => {
    for (const [name, query, is] of Endless) {
      const e = written(query);
      let said: unknown;
      bestOf(within, 600, () => (said = ended(e)));
      if (typeof is === 'number') expect(said, name).toBe(is);
      else expect(`${said}`, name).toMatch(is);
    }
  });

  itWithin('long names, asked of every atom', async (within) => {
    const letters = isBounded(within) ? 20_000 : 2000;
    const of = await structureOf(
      'ATP synthase subunit '
        .repeat(letters / 20)
        .slice(0, letters)
        .trim(),
    );
    for (const s of ['ATP.*synthase.*alpha', '\\w+-', 'x.*y', '^(\\w+ ?)+!$'])
      bestOf(within, 250, () => expect(ended(match(s), of), s).toBe(0));
  });

  it("VMD's quotes, whatever they drop", () => {
    const read = (text: string) => written(vmd(text));
    expect(ended(read("name =~ '(C+)\\+'"))).toBeGreaterThanOrEqual(0);
    expect(() => vmd('structure "(((E?){30}){30}){30}"')).toThrow('larger than');
  });
});

describe('ordinary ones', () => {
  it.each([
    '.*ACID.*BINDING.*',
    '.*(ACID|beta).*(PROTEIN|subunit).*',
    '^.*CELL.*ACID.*TYPE.*$',
    '^(\\w+ ?)+$',
    '(C[0-9]?)+',
    '^[A-Z]*\\d*[A-Z ]*$',
    '\\bACID\\b',
    '.*A.*C.*I.*D.*',
  ])('%s', (s) => expect(count(written(match(s)))).toBe(count(match(s)))); // prettier-ignore

  it("code's own keep all JavaScript has; a copy does not, unless the page answers for it", () => {
    const own = match('^(?!HOH$).', MS.ammp('label_comp_id'));
    expect(count(own)).toBe(1113);
    expect(ended(own)).toContain("a look ahead, '(?='");
    expect(count(trustPatterns(written(own)))).toBe(1113);
    // nor is it bound to the work of a document's
    const long = match('[^x]q|[^x]p|[^x]r', perAtom('x'.repeat(5000)));
    expect(count(long)).toBe(0);
    expect(ended(long)).toMatch(TooMuch);
  });
});
