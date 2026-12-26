/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { DocumentUpdates, type Turn, type Wishes } from '../updates.js';

// The place of each update among those of its document (plugin › Loading › MolViewSpec › One queue a name).

const setup = () => {
  const updates = new DocumentUpdates();
  const call = (wishes: Wishes = {}, document = 'main') => updates.call(document, wishes);
  const read = (t: Turn, camera = '', files: string[] = []) => {
    t.ready({ camera, files: new Set(files) });
    return t;
  };
  return { updates, call, read };
};

describe('the updates of a document', () => {
  it('one that is read stands for those before it, whichever was read first; not for another document’s', () => {
    const { call, read } = setup();
    const [a, b, c, other] = [call(), call(), call(), call({}, 'other')];
    read(b, '', ['x']);
    expect(a.newer?.files).toEqual(new Set(['x']));
    expect([b.newer, c.newer, other.newer]).toEqual([undefined, undefined, undefined]);
    read(a);
    expect([!!a.newer, !!b.newer]).toEqual([true, false]);
  });

  it('applied, it overtakes them; ended otherwise, nothing of it is left', () => {
    const { call, read, updates } = setup();
    const [a, b, c] = [call(), read(call()), read(call({ retry: true }))];
    c.end(false);
    expect([a.isOvertaken, !!a.newer, b.newer, b.wishes]).toEqual([false, true, undefined, {}]);
    b.end(true);
    expect([a.isOvertaken, a.newer]).toEqual([true, undefined]);
    a.end(false);
    expect([updates.isBusy('main'), call().isOvertaken]).toEqual([false, false]);
  });

  it('it asks for the `retry` of those before it, and for their `camera` when it is the same one', () => {
    const { call, read } = setup();
    const own = (wishes: Wishes, camera: string, ...before: [Wishes, string][]) => {
      const { call, read } = setup();
      for (const [w, c] of before) read(call(w), c);
      return read(call(wishes), camera).wishes;
    };
    expect(own({}, 'x', [{ retry: true, camera: 'keep' }, 'x'])).toEqual({ retry: true, camera: 'keep' });
    expect(own({}, 'y', [{ retry: true, camera: 'keep' }, 'x'])).toEqual({ retry: true });
    expect(own({ camera: 'keep' }, 'x', [{ camera: 'apply' }, 'x'])).toEqual({ camera: 'keep' });
    expect(own({}, 'x', [{ camera: 'apply' }, 'x'], [{ camera: 'keep' }, 'x'])).toEqual({ camera: 'apply' });
    expect(own({}, 'x', [{ camera: 'apply' }, 'x'], [{}, 'y'])).toEqual({});
    // one not read yet: its `retry` alone
    call({ retry: true, camera: 'apply' });
    expect(read(call(), 'x').wishes).toEqual({ retry: true });
  });

  it('what waits hears of the others, and of its own stop', async () => {
    const { call, read } = setup();
    const a = read(call());
    const b = call();
    const heard: string[] = [];
    const stop = new AbortController();
    const first = a.change(stop.signal).then(() => heard.push('read'));
    read(b);
    await first;
    const second = a.change(stop.signal).then(() => heard.push('stop'));
    stop.abort();
    await second;
    expect(heard).toEqual(['read', 'stop']);
  });
});
