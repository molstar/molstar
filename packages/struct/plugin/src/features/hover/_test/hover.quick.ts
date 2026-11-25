/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The hover path's allocation (plugin › Performance): the plugin's part, from the engine's hover event on (the pointer
// input, the comparison at the hover level, the hover state written in place, the channel told), allocates nothing a
// move with no listener, and one object (the event) with one. 1CBS, a pointer path of 200 moves onto new residues made
// before the walk; the 3D mark is written once a frame (a microtask, after the walk: the engine's work). The whole path
// through the engine's subject is measured beside it and kept in the baseline: the engine's rxjs `next` and the
// bridge's one rxjs delivery are the engine's until it moves off rxjs (plugin › Engine bridge). By hand, never in CI:
// `pnpm -C packages/struct/plugin test:perf` (`--reporter=verbose` prints the bytes a step).

import { quickCase } from '@molstar/test-harness/quick';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { hover, hoverEvents, type PointerTestPlugin, pointerTestPlugin } from './pointer-fixture.js';

const Moves = 200;
let p: PointerTestPlugin;
let path: ReturnType<typeof hoverEvents>;
beforeAll(async () => {
  p = await pointerTestPlugin();
  // a residue apart (9 atoms): every move is onto a new target
  path = hoverEvents(p.structure, Moves, 9);
});
afterAll(() => p.dispose());

/** The plugin's part: what the bridge's subscription calls with the engine's event. */
const step = (i: number) => p.plugin.input.hover(path[i % Moves]);

describe('the hover path', () => {
  it('a move onto a new residue allocates nothing with no listener', ({ task }) => {
    let changes = 0;
    const off = p.models.hover.current.listen(() => changes++);
    const { r } = quickCase(task, 'struct-plugin hover, no listener', step);
    off();
    // every move was a change (real work: the state written and told), and none made an object
    expect(changes).toBeGreaterThan(Moves);
    expect(r.bytesPerStep).toBeLessThan(1);
  });

  it('one object a move with one listener: the event (its target and label made only when read)', ({ task }) => {
    let n = 0;
    const off = p.plugin.on('hover', () => {
      n++;
    });
    const { r } = quickCase(task, 'struct-plugin hover, one listener', step);
    off();
    expect(n).toBeGreaterThan(Moves);
    // one object: its fields and V8's header, nothing beside it
    expect(r.bytesPerStep).toBeGreaterThan(40);
    expect(r.bytesPerStep).toBeLessThan(128);
  });

  it('through the engine’s subject: the engine’s rxjs `next` and the bridge’s delivery beside the plugin’s nothing', ({
    task,
  }) => {
    quickCase(task, 'struct-plugin hover, through the engine', (i) => hover(p.engine, path[i % Moves]));
  });
});
