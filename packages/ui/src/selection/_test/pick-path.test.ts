/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A pick along a path (selection §2): the steps from the root and the one it lands on; widen and narrow move along it
// with no second click; with no pick they set the level the next pick lands on. Node, no DOM.

import { describe, expect, it, vi } from 'vitest';
import { PickPath, type PickStep } from '../pick-path.js';

type Level = 'drive' | 'folder' | 'file' | 'line';
const Levels: readonly Level[] = ['drive', 'folder', 'file', 'line'];
const path: readonly PickStep<Level>[] = [
  { level: 'drive', id: 'd', label: 'Drive' },
  { level: 'folder', id: 'd/docs', label: 'docs' },
  { level: 'file', id: 'd/docs/notes.txt', label: 'notes.txt' },
  { level: 'line', id: 'd/docs/notes.txt:4', label: 'Line 4' },
];

describe('PickPath', () => {
  it('lands on the level set, the finest by default', () => {
    const p = new PickPath({ levels: Levels });
    expect(p.level).toBe('line');
    expect(p.at).toBe(-1);
    expect(p.step).toBeUndefined();
    p.pick(path);
    expect(p.at).toBe(3);
    expect(p.step?.id).toBe('d/docs/notes.txt:4');
    const q = new PickPath({ levels: Levels, level: 'file' });
    q.pick(path);
    expect(q.step?.id).toBe('d/docs/notes.txt');
  });

  it('widen and narrow move along the path with no second click; the ends refuse', () => {
    const p = new PickPath({ levels: Levels, level: 'file' });
    p.pick(path);
    expect(p.wider()).toBe('folder');
    expect(p.narrower()).toBe('line');
    expect(p.widen()).toBe(true);
    expect(p.step?.label).toBe('docs');
    expect(p.level).toBe('folder');
    expect(p.widen()).toBe(true);
    expect(p.step?.label).toBe('Drive');
    expect(p.canWiden()).toBe(false);
    expect(p.wider()).toBeUndefined();
    expect(p.widen()).toBe(false);
    expect(p.at).toBe(0);
    for (let i = 0; i < 3; i++) expect(p.narrow()).toBe(true);
    expect(p.step?.label).toBe('Line 4');
    expect(p.canNarrow()).toBe(false);
    expect(p.narrow()).toBe(false);
    expect(p.at).toBe(3);
  });

  it('the level moved along a path is where the next pick lands', () => {
    const p = new PickPath({ levels: Levels });
    p.pick(path);
    p.widen();
    p.widen();
    const other: PickStep<Level>[] = [
      { level: 'drive', id: 'e', label: 'Other' },
      { level: 'folder', id: 'e/src', label: 'src' },
      { level: 'file', id: 'e/src/a.ts', label: 'a.ts' },
    ];
    p.pick(other);
    expect(p.step?.id).toBe('e/src');
  });

  it('with no pick, widen and narrow set the level the next pick lands on; the levels’ ends refuse', () => {
    const p = new PickPath({ levels: Levels });
    expect(p.canNarrow()).toBe(false);
    expect(p.narrow()).toBe(false);
    expect(p.wider()).toBe('file');
    expect(p.widen()).toBe(true);
    expect(p.widen()).toBe(true);
    expect(p.level).toBe('folder');
    expect(p.at).toBe(-1);
    p.pick(path);
    expect(p.step?.label).toBe('docs');
    p.clear();
    expect(p.step).toBeUndefined();
    expect(p.level).toBe('folder');
    p.widen();
    expect(p.widen()).toBe(false);
    expect(p.level).toBe('drive');
  });

  it('a path shorter than the level lands on its deepest step above it; an explicit step wins', () => {
    const p = new PickPath({ levels: Levels });
    p.pick(path.slice(0, 2));
    expect(p.step?.label).toBe('docs');
    p.pick(path, { at: 1 });
    expect(p.step?.label).toBe('docs');
    expect(p.level).toBe('folder');
  });

  it('auto: a level by the app’s measure, then widen and narrow from it', () => {
    const auto = vi.fn((size: number): Level => (size > 100 ? 'folder' : size > 10 ? 'file' : 'line'));
    const p = new PickPath({ levels: Levels, auto });
    p.pick(path, { metric: 50 });
    expect(auto).toHaveBeenCalledWith(50);
    expect(p.step?.label).toBe('notes.txt');
    p.widen();
    expect(p.step?.label).toBe('docs');
    p.pick(path, { metric: 500 });
    expect(p.step?.label).toBe('docs');
    // no measure: the level as left
    p.narrow();
    p.pick(path);
    expect(p.step?.label).toBe('notes.txt');
    // no auto: a measure changes nothing
    const q = new PickPath({ levels: Levels, level: 'file' });
    q.pick(path, { metric: 500 });
    expect(q.step?.label).toBe('notes.txt');
  });

  it('refuses a level not in the levels; an auto() level outside them keeps the current level', () => {
    expect(() => new PickPath({ levels: Levels, level: 'page' as Level })).toThrow(/level/);
    const p = new PickPath({ levels: Levels, level: 'file', auto: () => 'page' as Level });
    p.pick(path, { metric: 1 });
    expect(p.step?.label).toBe('notes.txt');
    expect(p.level).toBe('file');
  });

  it('an explicit step: an integer clamped into the path; a non-integer refused, the pick unchanged', () => {
    const p = new PickPath({ levels: Levels });
    p.pick(path, { at: 9 });
    expect(p.at).toBe(3);
    p.pick(path, { at: -2 });
    expect(p.at).toBe(0);
    expect(() => p.pick(path, { at: Number.NaN })).toThrow(/at/);
    expect(() => p.pick(path, { at: 1.5 })).toThrow(/at/);
    expect(p.at).toBe(0);
  });

  it('tells its value on each move, and never writes a selection (it holds none)', () => {
    const p = new PickPath({ levels: Levels });
    const seen: number[] = [];
    const stop = p.value.listen((v) => seen.push(v.at));
    p.pick(path);
    p.widen();
    p.widen();
    p.narrow();
    expect(p.widen()).toBe(true);
    expect(seen).toEqual([3, 2, 1, 2, 1]);
    p.widen();
    p.widen(); // at the root: refused, nothing told
    expect(seen).toEqual([3, 2, 1, 2, 1, 0]);
    stop();
    expect(Object.keys(p)).not.toContain('selection');
  });
});
