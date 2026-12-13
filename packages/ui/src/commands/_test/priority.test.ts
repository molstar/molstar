/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CommandManager } from '../manager.js';
import type { CommandDefinition } from '../types.js';

// A command's priority and aliases (commands §4.3): suggested first while browsing, by the context; equal search matches
// by priority; an alias found by a search, below the title.

interface Ctx {
  loaded: number;
}

function setup(defs: CommandDefinition<Ctx>[]) {
  const ctx = new State<Ctx>({ loaded: 0 });
  const m = new CommandManager<Ctx>({ context: ctx.asReadonly, formats: { get: () => undefined } });
  m.register(defs);
  return { m, ctx };
}

const cmd = (id: string, title: string, more: Partial<CommandDefinition<Ctx>> = {}): CommandDefinition<Ctx> => ({
  id,
  title,
  category: 'Data',
  run: () => ({}),
  ...more,
});

const whileEmpty = (p: number) => (c: Ctx) => (c.loaded ? 0 : p);

describe('a command’s priority', () => {
  it('suggests those above 0 now, highest first; the rest not again; by the context', () => {
    const { m, ctx } = setup([
      cmd('undo', 'Undo', { category: 'History' }),
      cmd('files', 'Open files', { priority: whileEmpty(30) }),
      cmd('entry', 'Download sample', { priority: whileEmpty(40) }),
      cmd('fixed', 'Always', { priority: () => 1 }),
    ]);
    let q = m.query('');
    expect(q.suggested.map((x) => x.command.id)).toEqual(['entry', 'files', 'fixed']);
    expect(q.matches.map((x) => x.command.id)).toEqual(['undo']);
    ctx.set({ loaded: 1 });
    q = m.query('');
    expect(q.suggested.map((x) => x.command.id)).toEqual(['fixed']);
    expect(q.matches.map((x) => x.command.id)).toEqual(['undo', 'files', 'entry']);
  });

  it('a throw, a non-number or none is 0', () => {
    const { m } = setup([
      cmd('a', 'A', {
        priority: () => {
          throw new Error('x');
        },
      }),
      cmd('b', 'B', { priority: () => Number.NaN }),
      cmd('c', 'C', { priority: () => undefined }),
    ]);
    expect(m.query('').suggested).toEqual([]);
    expect(m.priority(m.get('a')!)).toBe(0);
  });

  it('ranks equal search matches by it, before category and title', () => {
    const { m, ctx } = setup([
      cmd('a', 'Download field', { category: 'A' }),
      cmd('b', 'Download sample', { category: 'B', priority: whileEmpty(40) }),
    ]);
    expect(m.query('download').matches.map((x) => x.command.id)).toEqual(['b', 'a']);
    ctx.set({ loaded: 1 });
    expect(m.query('download').matches.map((x) => x.command.id)).toEqual(['a', 'b']);
  });
});

describe('aliases', () => {
  it('a search finds a command by an alias, below a title that matches as well', () => {
    const { m } = setup([
      cmd('map', 'Fetch the Map', { category: 'Quality' }),
      cmd('entry', 'Download sample', {
        alias: ['fetch', 'load', 'open'],
        params: () => ({ ids: PD.Text('') }),
      }),
      cmd('files', 'Open files'),
    ]);
    expect(m.query('fetch').matches.map((x) => x.command.id)).toEqual(['map', 'entry']);
    expect(m.query('load').matches.map((x) => x.command.id)).toEqual(['entry']);
    expect(m.query('open').matches.map((x) => x.command.id)).toEqual(['files', 'entry']);
    // an alias and words: that command, the words its tail
    const q = m.query('fetch s-101');
    expect(q.direct?.command.id).toBe('entry');
    expect(q.direct?.tail).toBe('s-101');
  });
});

describe('an alias with words (commands §4.3)', () => {
  const titled = (id: string, title: string, alias?: string[], params = true) =>
    cmd(id, title, { ...(alias ? { alias } : {}), ...(params ? { params: () => ({ x: PD.Text('') }) } : {}) });
  const { m } = setup([
    titled('entry', 'Download sample', ['fetch', 'load', 'open', 'download']),
    titled('field', 'Download field', ['map']),
    titled('map.fetch', 'Fetch the Map', ['map']),
    titled('map.show', 'Open the Map plot', ['map', 'confidence']),
    titled('map.strips', 'Map confidence strips'),
    titled('console', 'Open the command console'),
    titled('mvs', 'Load MultiViewSpec'),
    titled('export', 'Export', ['export', 'screenshot']),
    cmd('grab', 'Take a picture', { alias: ['snap'] }),
  ]);
  const first = (text: string) => {
    const q = m.query(text);
    return { direct: q.direct?.command.id, top: q.matches[0]?.command.id };
  };

  it('yields to another command the whole text names: the list, that one first', () => {
    expect(first('fetch map')).toEqual({ direct: undefined, top: 'map.fetch' });
    expect(first('open console')).toEqual({ direct: undefined, top: 'console' });
    expect(first('load mvs')).toEqual({ direct: undefined, top: 'mvs' });
    expect(first('load field')).toEqual({ direct: undefined, top: 'field' });
    expect(first('map strips')).toEqual({ direct: undefined, top: 'map.strips' });
    expect(first('confidence strips')).toEqual({ direct: undefined, top: 'map.strips' });
  });

  it('takes the words when they name nothing else', () => {
    const q = m.query('download s-102');
    expect(q.direct?.command.id).toBe('entry');
    expect(q.direct?.tail).toBe('s-102');
    expect(m.query('fetch s-101').direct?.command.id).toBe('entry');
  });

  it('a search finds a command by an alias in no title', () => {
    expect(m.query('snap').matches.map((x) => x.command.id)).toEqual(['grab']);
  });
});
