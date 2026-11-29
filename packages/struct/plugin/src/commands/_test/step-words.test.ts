/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { colorWords, inSentence, StepWords, targetWords } from '../step-words.js';

// A step's words (plugin › History, Step labels): the sentences and their parts; the commands' steps are in
// `features/look/_test/step-labels.test.ts`.

describe('the words', () => {
  it('a title inside a sentence: capitalized words lowered, acronyms and mixed case kept', () => {
    expect(inSentence('Secondary Structure')).toBe('secondary structure');
    expect(inSentence('Chain Id')).toBe('chain id');
    expect(inSentence('pLDDT Confidence')).toBe('pLDDT confidence');
    expect(inSentence('Ball & Stick')).toBe('ball & stick');
    expect(inSentence('Uncertainty/Disorder')).toBe('uncertainty/disorder');
  });

  it('a target: its text, else its address’s words, a node by its label', () => {
    expect(targetWords('chain A')).toBe('chain A');
    expect(targetWords('')).toBe('all');
    expect(targetWords(undefined)).toBe('all');
    expect(targetWords({ select: { all: true } })).toBe('all');
    expect(targetWords({ select: { keyword: 'ligand' } })).toBe('ligand');
    expect(targetWords({ select: { address: 'A:12-40' } })).toBe('A:12-40');
    expect(targetWords({ select: { live: 'selection' } })).toBe('the selection');
    expect(targetWords({ select: { node: 'c1' } }, (r) => (r === 'c1' ? 'Polymer' : undefined))).toBe('Polymer');
    expect(colorWords('red')).toBe('red');
    expect(colorWords(0xff0000)).toBe('#ff0000');
    expect(StepWords.colorBy('all', 'Secondary Structure')).toBe('Color all by secondary structure');
    expect(StepWords.preset('Atomic Detail')).toBe('Preset: Atomic Detail');
  });
});
