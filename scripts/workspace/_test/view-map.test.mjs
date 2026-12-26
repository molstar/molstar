/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { mapProblems } from '../../view-map.mjs';

const problems = (row, given = {}) =>
  mapProblems({
    readme: `## What to use for what\n\n| You need | Use | It is | No need |\n| --- | --- | --- | --- |\n${row}\n\n## Next\n`,
    exports: ['show', 'spin'],
    types: 'show(options: { opacity?: number }): void; clip(): void',
    commands: new Map([['camera.reset'], ['tool.set', 'Tools']]),
    packages: ['molstar', '@molstar/io'],
    isPath: (p, name) => p === '@molstar/io' && (!name || name === 'read'),
    left: { spin: 'x', 'tool.*': 'x', 'camera.*': 'x', '@molstar/io': 'x' },
    ...given,
  });

describe('the map of needs', () => {
  it('has only names that are there', () => {
    expect(problems('| a | `show({ opacity })`, `.clip()` | here | |')).toEqual([]);
    expect(problems('| a | `show({ opacty })` | here | |').join()).toContain('show takes no opacty');
    for (const none of ['draw()', '.cut()', 'camera.rest', '@molstar/none', 'Reader'])
      expect(problems(`| a | \`show()\`, \`${none}\` | here | |`).join()).toContain('there is no');
    expect(
      problems('| a | `show()`, `read` | `@molstar/io` | |', { left: { spin: 'x', 'tool.*': 'x', 'camera.*': 'x' } }),
    ).toEqual([]);
    expect(
      problems('| a | `tool.set`, `show()` | here | |', { left: { spin: 'x', 'camera.*': 'x', '@molstar/io': 'x' } }),
    ).toEqual(['"a": tool.set needs Tools, which its "It is" does not say']);
  });

  it('knows whose an option or a method is', () => {
    const types = `/** opacity: a word in a comment */
export declare function show(options: Look, ...parts: Part[]): void;
export declare function spin(options: { speed: number }): void;
type Part = { opacity: number };
interface Look { size?: number }
export interface View { update(): void }
declare function mount(): View;`;
    expect(problems('| a | `show({ size })`, `view.update()` | here | |', { types })).toEqual([]);
    expect(problems('| a | `show({ speed })` | here | |', { types }).join()).toContain('show takes no speed');
    expect(problems('| a | `show({ opacity })` | here | |', { types }).join()).toContain('show takes no opacity');
    expect(problems('| a | `show()`, `view.mount()` | here | |', { types }).join()).toContain(
      'there is no view.mount()',
    );
  });

  it('takes an element of a package of the row: its tag, its attributes, closed', () => {
    const given = {
      tagOf: (p, tag) => (p === '@molstar/io' && tag === 'io-file' ? ['src', 'theme'] : undefined),
      left: { spin: 'x', 'tool.*': 'x', 'camera.*': 'x' },
    };
    const row = (tag, where = '`@molstar/io`') => problems(`| a | \`show()\`, \`${tag}\` | ${where} | |`, given).join();
    expect(row('<io-file src="a.b"></io-file>')).toBe('');
    expect(row('<io-file scr="a.b"></io-file>')).toContain('<io-file> takes no scr');
    expect(row('<io-file src="a.b" />')).toContain('is not closed');
    expect(row('<io-none></io-none>')).toContain('there is no <io-none> in @molstar/io');
    expect(row('<io-file></io-file>', 'here')).toContain('there is no <io-file> in a package that the row names');
  });

  it('a new command of an area left off is told', () => {
    const known = { camera: 'reset', tool: 'set' };
    expect(problems('| a | `show()` | here | |', { known })).toEqual([]);
    const commands = new Map([['camera.fresh'], ['tool.set', 'Tools']]);
    expect(problems('| a | `show()` | here | |', { known, commands })).toEqual([
      expect.stringMatching(/^camera: fresh: new/),
      expect.stringMatching(/^camera: reset: in `Known`, and gone/),
    ]);
  });

  it('has all there is, but what is left off by name', () => {
    expect(problems('| a | `spin()` | here | |').join()).toMatch(
      /show is not on the map.*spin is left off the map, and is on it/,
    );
    const left = { spin: 'x', 'tool.*': 'x', 'camera.*': 'x', '@molstar/io': 'x', 'gone.*': 'x' };
    expect(problems('| a | `show()` | here | |', { left })).toEqual(['gone.* is left off the map, and there is none']);
    expect(problems('')).toEqual(['the README has no map']);
  });
});
