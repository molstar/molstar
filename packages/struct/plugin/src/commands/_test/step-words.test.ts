/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { colorWords, inSentence, nodeWords, StepWords, targetWords } from '../step-words.js';

// A step's words (plugin › History, Step labels): the sentences and their parts; the commands' steps are in
// `features/look/_test/step-labels.test.ts`.

const scene = new Map<string, { label?: string; kind?: string }>([
  ['s1', { label: '1cbs', kind: 'structure' }],
  ['c1', { label: 'Polymer', kind: 'component' }],
  ['c2', { kind: 'component' }],
]);
const node = nodeWords({ get: (r) => scene.get(r) });

describe('the words', () => {
  it('a title inside a sentence in the forms’ casing: capitalized words lowered, initialisms in capitals', () => {
    expect(inSentence('Secondary Structure')).toBe('secondary structure');
    expect(inSentence('Chain Id')).toBe('chain ID');
    expect(inSentence('pLDDT Confidence')).toBe('pLDDT confidence');
    expect(inSentence('Ball & Stick')).toBe('ball & stick');
    expect(inSentence('Uncertainty/Disorder')).toBe('uncertainty/disorder');
  });

  it('a target: its text, a node it names by its label or kind (never its ref), else its address’s words', () => {
    expect(targetWords('chain A', node)).toBe('chain A');
    expect(targetWords('', node)).toBe('all');
    expect(targetWords(undefined, node)).toBe('all');
    expect(targetWords('@s1', node)).toBe('1cbs');
    expect(targetWords('@s1: chain A', node)).toBe('chain A of 1cbs');
    expect(targetWords('@c2', node)).toBe('a component');
    expect(targetWords('@gone', node)).toBe('a node');
    expect(targetWords({ select: { all: true } }, node)).toBe('all');
    expect(targetWords({ select: { keyword: 'ligand' } }, node)).toBe('ligand');
    expect(targetWords({ select: { address: 'A:12-40' } }, node)).toBe('A:12-40');
    expect(targetWords({ select: { live: 'selection' } }, node)).toBe('the selection');
    expect(targetWords({ select: { node: 'c1' } }, node)).toBe('Polymer');
    expect(targetWords({ select: { node: 'c2' } }, node)).toBe('a component');
    expect(targetWords({ select: { expression: 'x' } }, node)).toBe('the query');
    expect(targetWords({ select: { combine: 'union', of: [{ all: true }] } }, node)).toBe('the combined selection');
    // two of one name as their rows are named
    const one = { id: 's1', label: '1cbs' };
    const two = nodeWords({ get: () => one, roots: { value: [one, { ...one, id: 's2' }] as never } });
    expect([targetWords('@s1', two), targetWords('@s2', two)]).toEqual(['1cbs', '1cbs (2)']);
    // a script's compiled selection reads as the person wrote it
    expect(targetWords({ select: { expression: 'x' }, label: 'resn REA' }, node)).toBe('resn REA');
    expect(targetWords({ select: { node: 'c2' }, label: 'chain A' }, node)).toBe('chain A');
    // a color by its name when it has one, else as hex
    expect(colorWords('red')).toBe('red');
    expect(colorWords('#ff0000')).toBe('red');
    expect(colorWords(0xff0000)).toBe('red');
    expect(colorWords('#123457')).toBe('#123457');
    expect(colorWords(0x123457)).toBe('#123457');
  });

  it('the sentences: no article before a kind, a clear reads as clearing', () => {
    expect(StepWords.colorBy('all', 'Secondary Structure')).toBe('Color all by secondary structure');
    expect(StepWords.preset('Atomic Detail')).toBe('Preset: Atomic Detail');
    // a load's preset over everything is the preset's own step
    expect(StepWords.preset('Automatic', 'all')).toBe('Preset: Automatic');
    for (const kind of ['transparency', 'emissive', 'substance', 'clipping', 'wiggle'])
      expect(StepWords.layer(kind, 'water')).toBe(`Add ${kind} layer to water`);
    expect(StepWords.clear('color', 'the selection')).toBe('Clear color on the selection');
  });
});
