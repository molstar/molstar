/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { askedInWords } from '../areas-in-words.js';
import { type CommandInfo, commandAreas, type CommandWords } from '../commands-in-words.js';

const Paint: CommandInfo = {
  id: 'wall.paint',
  title: 'Paint',
  reason: 'No wall at https://user:secret@example.org',
  arguments: [
    { name: 'wall', label: 'Wall', kind: 'text', format: 'wall' },
    { name: 'color', label: 'Color', kind: 'value', note: 'Any value the command knows: its description says which.' },
    { name: 'by', label: 'By', kind: 'select', required: true, options: [{ value: "o'hara" }, { value: 'me' }] },
    { name: 'note', label: 'Note', kind: 'text', optional: true, note: 'Starts empty: its description says.' },
    { name: 'coats', label: 'Coats', kind: 'number', value: 2, min: 1, max: 3 },
  ],
};
const told = (words: CommandWords = {}) => askedInWords('wall.paint', commandAreas([Paint], words));

describe('a command in words', () => {
  it('its arguments: choices in quotes that hold, a range, a default, what is required, why not now', () => {
    const text = told({ clean: (t) => t.replace(/https?:\S+/, '…') });
    expect(text).toContain("by: 'o\\'hara' | 'me': By; required");
    expect(text).toContain('coats: number 1 to 3: Coats; default 2');
    expect(text).toContain('Not now: No wall at …');
    expect(text).not.toContain('secret');
  });

  it('what a value may be, a run that is whole or not there, a line on a format; never where else to look', () => {
    const text = told({
      run: 'app.run',
      notes: { wall: "wall: 'north'" },
      values: { color: 'any', 'wall.paint.color': "'red'" },
      runs: () => ({ args: "{ wall: 'north', color: 'red' }" }),
    });
    expect(text).toContain("Run: await app.run('wall.paint', { wall: 'north', color: 'red' })");
    expect(text).toContain("color: Color; 'red'");
    expect(text).toContain("wall: 'north'");
    expect(text).not.toContain('description says');
    expect(told({ run: 'app.run' })).not.toContain('Run:');
    expect(told({ run: 'app.run', runs: () => ({ first: 'build a wall' }) })).toMatch(/^ {2}First: build a wall$/m);
    const bare = commandAreas([{ ...Paint, arguments: Paint.arguments.slice(3) }], { run: 'app.run' });
    expect(askedInWords('wall.paint', bare)).toMatch(/^ {2}Run: await app\.run\('wall\.paint'\)$/m);
  });

  it('one made for a value of another is told there', () => {
    const [area] = commandAreas([Paint, { id: 'wall.paint.red', title: 'Red', arguments: [] }]);
    expect(area.entries.map((e) => e.name)).toEqual(['wall.paint']);
  });
});
