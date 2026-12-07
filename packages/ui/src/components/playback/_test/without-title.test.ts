/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { headingRepeatsTitle, withoutTitle } from '../stepper-model.js';

// A step's description without a first heading that only repeats its title (the card's bar shows the title).

describe('a description without its repeated title', () => {
  it('drops a first heading that is the title, whatever its level and emphasis', () => {
    expect(withoutTitle('# The Birth of a Rogue Engine\n\nBut in BCR-ABL…', 'The Birth of a Rogue Engine')).toBe(
      'But in BCR-ABL…',
    );
    expect(withoutTitle('## **Overview**\nText', 'overview')).toBe('Text');
  });

  it('drops a heading the title only adds a part counter or more words to', () => {
    const md = '\n### Fuel Intake and Unstoppable Signaling\n\nTo function, every engine needs fuel.';
    expect(withoutTitle(md, 'Fuel Intake and Unstoppable Signaling [1/2]')).toBe(
      'To function, every engine needs fuel.',
    );
    expect(withoutTitle(md, 'Fuel Intake and Unstoppable Signaling (2/2)')).toBe(
      'To function, every engine needs fuel.',
    );
    expect(withoutTitle('# The End\nBye', 'The End.')).toBe('Bye');
    expect(withoutTitle('# Overview\nText', 'Overview of the active site')).toBe('Text');
  });

  it('keeps a heading that says more, and text with no heading', () => {
    const md = '# The Structural Story of BCR-ABL: A Engine Out of Control\n\nText';
    expect(withoutTitle(md, 'A Engine Out of Control')).toBe(md);
    expect(withoutTitle('Just text', 'Just text')).toBe('Just text');
    // The words must be whole: "Arg" is not "Arginine Beads".
    const tbp = '### Arginine Beads\nText';
    expect(withoutTitle(tbp, 'TBP: Arginine [2/5]')).toBe(tbp);
    const conserved = '### TATA-Binding Fiber Is Highly Conserved in Eukaryotes\nText';
    expect(withoutTitle(conserved, 'TBP: Highly Conserved in Eukaryotes [1/2]')).toBe(conserved);
  });
});

describe('a heading that repeats the title (the card drops its title, keeps the heading)', () => {
  it('trimmed, case and whitespace aside, either one a prefix of the other', () => {
    expect(headingRepeatsTitle('#  Fuel   intake \n\nText', 'fuel intake')).toBe(true);
    expect(headingRepeatsTitle('## Fuel Intake', 'Fuel Intake [1/2]')).toBe(true);
    expect(headingRepeatsTitle('# The Birth of a Rogue Engine, in four acts', 'The birth of a rogue engine')).toBe(
      true,
    );
    expect(headingRepeatsTitle('# Something else', 'Fuel Intake')).toBe(false);
    expect(headingRepeatsTitle('No heading', 'No heading')).toBe(false);
    expect(headingRepeatsTitle('# Title', '')).toBe(false);
    expect(headingRepeatsTitle(undefined, 'Title')).toBe(false);
  });
});
