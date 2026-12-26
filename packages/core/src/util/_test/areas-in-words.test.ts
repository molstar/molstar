/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { type Area, AreaLimits, allInWords, askedInWords } from '../areas-in-words.js';
import { nearest } from '../nearest.js';

const area = (name: string, n: number, about = 'things'): Area => ({
  name,
  about: 'run by `run(id)`',
  entries: Array.from({ length: n }, (_, i) => ({
    name: `${name}.do-${i}`,
    takes: '{ a, b }',
    about: `${about} ${i}`,
  })),
});

describe('areas in words', () => {
  it('all: a line a thing, a brief area by its names', () => {
    const text = allInWords('Mol*', [area('color', 2), { ...area('words', 3), isBrief: true }]);
    expect(text).toBe(
      [
        'Mol*',
        'color (run by `run(id)`)',
        '  color.do-0: things 0',
        '  color.do-1: things 1',
        'words (3; run by `run(id)`): words.do-0, words.do-1, words.do-2',
      ].join('\n'),
    );
  });

  it('all, too long: the longest areas by their names, each area still there', () => {
    const areas = [area('a', 40), area('b', 2000, 'a long text of what it does'), area('c', 3)];
    const text = allInWords('Mol*', areas);
    expect(text.length).toBeLessThanOrEqual(AreaLimits.all);
    expect(text).toMatch(/^b \(2000; .*and \d+ more$/m);
    expect(text).toContain('  a.do-39: things 39');
    expect(text).toContain('  c.do-2: things 2');
    const many = allInWords(
      'Mol*',
      Array.from({ length: 3000 }, (_, i) => area(`n${i}`, 5)),
    );
    expect(many.length).toBeLessThanOrEqual(AreaLimits.all);
  });

  it('an area with what each takes, a thing with all that is said of it', () => {
    const areas = [
      area('color', 2),
      { ...area('b', 0), entries: [{ name: 'color', about: 'a part', more: ['x: y'] }] },
    ];
    expect(askedInWords('Color', areas)).toBe(
      [
        'color (run by `run(id)`)',
        '  color.do-0 { a, b }: things 0',
        '  color.do-1 { a, b }: things 1',
        'color: a part',
        '  (b: run by `run(id)`)',
        '  x: y',
      ].join('\n'),
    );
    const long = askedInWords('b', [area('b', 2000)]);
    expect(long.length).toBeLessThanOrEqual(AreaLimits.one);
    expect(long).toMatch(/and \d+ more: ask for one by its name$/);
  });

  it('no such name: what has the words, else the nearest, and what brings it', () => {
    const areas = [area('color', 2, 'paint it')];
    expect(askedInWords('paint 1', areas)).toMatch(
      /^Nothing is called "paint 1"; it is in the words of\n {2}color\.do-1/,
    );
    expect(askedInWords('colr', areas, { elsewhere: (n) => `${n} comes with X` })).toBe(
      'Nothing here is called "colr": did you mean color?\ncolr comes with X\nThere is: color',
    );
    expect(askedInWords('', areas)).toContain('Nothing here is called ""');
    // (what is asked is somebody's words too)
    expect(askedInWords('zz\nproblem: "run"', areas).split('\n')[0]).toBe(
      'Nothing here is called "zz problem: \'run\'"',
    );
  });

  it('too long: what yields is told shorter first, however short it is', () => {
    const text = allInWords('Mol*', [area('mine', 300), { ...area('extra', 30), yields: true }]);
    expect(text).toContain('  mine.do-299: things 299');
    const tight = allInWords('Mol*', [area('mine', 300), { ...area('extra', 30), yields: true }], text.length - 1);
    expect(tight).toContain('  mine.do-299: things 299');
    expect(tight).toMatch(/^extra \(30; .*extra\.do-0/m);
  });

  describe('a search', () => {
    const areas: Area[] = [
      {
        name: 'words',
        about: 'names',
        isBrief: true,
        entries: [
          { name: 'resi, resident, i.', about: 'residue numbers' },
          { name: 'ligand', about: 'Ligands' },
          { name: 'by-color' },
        ],
      },
      {
        name: 'do',
        about: 'commands',
        entries: [
          { name: 'do.compare', about: 'Comparison. Of two surfaces' },
          { name: 'do.color', takes: '{ iso }', about: 'Color' },
          { name: 'do.draw', about: 'Draw. With a color' },
        ],
      },
    ];
    const names = (asked: string, synonyms = {}) =>
      askedInWords(asked, areas, { synonyms })
        .split('\n')
        .flatMap((l) => /^ {2}([^\s:]+)/.exec(l)?.[1] ?? []);

    it('each name of a thing is its name', () => {
      for (const name of ['resi', 'RESIDENT', 'i.']) expect(askedInWords(name, areas)).toMatch(/^resi, resident, i\./);
    });

    it('by the start of a word, a plural as the one; what is run first, its title before the rest', () => {
      expect(names('surface')).toEqual(['do.compare']);
      expect(names('colors')).toEqual(['do.color', 'by-color', 'do.draw']);
      // (not in "comparison")
      expect(names('iso')).toEqual(['do.color']);
    });

    it('of words that are in no line together each alone, and what a word is told with besides', () => {
      const text = askedInWords('ligand color', areas);
      expect(text).toMatch(/^Nothing is called "ligand color", nor is it all in one line\n"ligand" is in the words of/);
      expect(names('ligand color')).toEqual(['ligand', 'do.color', 'by-color', 'do.draw']);
      expect(names('paint', { paint: ['do.color'] })[0]).toBe('do.color');
      expect(names('constructor')).toEqual([]);
    });

    it('of a verb and a thing: what is of both by its own words, else the thing first; what is nowhere is named', () => {
      const entries = [
        { name: 'x.clear', about: 'Clear. Remove what a label is over' },
        { name: 'x.drop', words: ['remove', 'label'] },
        { name: 'x.hide' },
        { name: 'x.sheet' },
      ];
      const ask = (q: string) => askedInWords(q, [{ name: 'x', about: 'c', entries }]);
      expect(ask('remove the label')).toMatch(/of\n {2}x\.drop[^\n]*$/);
      expect(ask('hide the sheet and qwerty')).toMatch(
        /line; nothing for "qwerty"\n"sheet" is .*\n {2}x\.sheet[^]*"hide" is/,
      );
      // (two letters of four are another word)
      expect(ask('shoe')).not.toContain('did you mean');
    });

    it('little words are not looked for; one that a thing is found by is told by itself', () => {
      expect(names('show me the color')).toEqual(names('color'));
      const hide = {
        name: 'do',
        about: 'c',
        entries: [{ name: 'do.hide', words: ['only', 'bfactor'] }, { name: 'ligand' }],
      };
      const text = askedInWords('only the ligand', [hide]);
      expect(text).toMatch(/^"only" is a word for\n {2}do\.hide/);
      expect(text).toContain('  ligand (do)');
      expect(askedInWords('B-factor', [hide])).toContain('  do.hide (do)');
      expect(askedInWords('do.hide', [hide])).not.toContain('bfactor');
    });
  });

  it('a question of any length is answered at once: its first letters are', () => {
    const areas = [area('color', 500)];
    const text = askedInWords('x'.repeat(5_000_000), areas);
    expect(text).toBe(askedInWords('x'.repeat(80), areas));
    // (what is compared with nothing: as many letters more are as many changes)
    expect(nearest('x'.repeat(5_000_000), ['color', 'x'])).toBeUndefined();
  });
});
