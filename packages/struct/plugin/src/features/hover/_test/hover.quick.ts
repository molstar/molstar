/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The hover path's allocation (plugin › Performance), a move each step onto a new residue (1CBS, a pointer path of 200
// moves made before the walk), each with its 3D write (the marks writer's flush, run in the step: in use it runs a
// microtask later). The plugin's part, from the engine's hover event on (the pointer input, the comparison at the hover
// level, the state written in place, the channel told, the flush's choice), with the engine's highlight calls stubbed:
// with no listener only the microtask the coalesced write is scheduled in (V8's, 32 B: one a change, in use one a
// frame), with one listener the event besides. Beside it, kept in the baseline: the same with the engine's highlight
// (the level's atoms, its marks through the bridge's provider to an attached canvas: the engine's work), and the whole
// path through the engine's rxjs subject. By hand,
// never in CI:
// `pnpm -C packages/struct/plugin test:perf` (`--reporter=verbose` prints the bytes a step).

import type { Unit } from '@molstar/model/model/structure/structure/unit';
import { quickCase } from '@molstar/test-harness/quick';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import type { HighlightModel } from '../../../models/highlight.js';
import { standInCanvasHost } from '../../canvas/_test/stand-in.js';
import { atomLoci, hover, hoverEvents, type PointerTestPlugin, pointerTestPlugin } from './pointer-fixture.js';

const Moves = 200;
let p: PointerTestPlugin;
let path: ReturnType<typeof hoverEvents>;
let flush: () => void;
let marked = 0;
beforeAll(async () => {
  p = await pointerTestPlugin();
  // a canvas attached: the engine's marks reach it through the bridge's mark provider (its `mark` counts, keeps nothing)
  const standIn = standInCanvasHost();
  (standIn.canvas3d as { mark: () => void }).mark = () => {
    marked++;
  };
  await p.plugin.attachCanvas(standIn.host);
  // a residue apart (9 atoms): every move is onto a new target
  path = hoverEvents(p.structure, Moves, 9);
  flush = (p.models.highlight as HighlightModel).writer!.flush;
});
afterAll(() => p.dispose());

/** The plugin's part: what the bridge's subscription calls with the engine's event, then the 3D write. */
const step = (i: number) => {
  p.plugin.input.hover(path[i % Moves]);
  flush();
};

/** The engine's highlight calls as no-ops while `fn` runs. */
function engineStubbed<T>(fn: () => T): T {
  const h = p.engine.managers.interactivity.lociHighlights;
  const { highlight, clearHighlights } = h;
  h.highlight = () => {};
  h.clearHighlights = () => {};
  try {
    return fn();
  } finally {
    h.highlight = highlight;
    h.clearHighlights = clearHighlights;
  }
}

describe('the hover path', () => {
  it('a move onto a new residue, with its flush, allocates only its microtask with no listener (the engine stubbed)', ({
    task,
  }) => {
    let changes = 0;
    const off = p.models.hover.current.listen(() => changes++);
    const { r } = engineStubbed(() => quickCase(task, 'struct-plugin hover, no listener', step));
    off();
    // every move was a change (real work: the state written and told, the flush chose and wrote); what a move makes
    // is the microtask its write is coalesced in (`queueMicrotask`: 32 B), nothing of the plugin's
    expect(changes).toBeGreaterThan(Moves);
    expect(r.bytesPerStep).toBeLessThan(34);
  });

  it('one object a move with one listener: the event (its target and label made only when read)', ({ task }) => {
    let n = 0;
    const off = p.plugin.on('hover', () => {
      n++;
    });
    const { r } = engineStubbed(() => quickCase(task, 'struct-plugin hover, one listener', step));
    off();
    expect(n).toBeGreaterThan(Moves);
    // the microtask and one event object (its fields and V8's header)
    expect(r.bytesPerStep).toBeGreaterThan(72);
    expect(r.bytesPerStep).toBeLessThan(170);
  });

  it('with the engine’s highlight: the level’s atoms and the engine’s marks beside the plugin’s nothing', ({
    task,
  }) => {
    marked = 0;
    const { r } = quickCase(task, 'struct-plugin hover, with the engine highlight', step);
    // the provider measured: every move's highlight reached the canvas
    expect(marked).toBeGreaterThan(Moves);
    // a bound beside the baseline, kept by `--update`: a label provider of the engine's labels every highlight, +4,250 B
    // a move (the Interactions part, registered by the focus surroundings with nothing focused)
    expect(r.bytesPerStep).toBeLessThan(1_100);
  });

  it('through the engine’s subject: its rxjs `next` and the bridge’s delivery, the flush with the engine', ({
    task,
  }) => {
    const { r } = quickCase(task, 'struct-plugin hover, through the engine', (i) => {
      hover(p.engine, path[i % Moves]);
      flush();
    });
    // as above: the baseline's bound, kept by `--update`
    expect(r.bytesPerStep).toBeLessThan(1_400);
  });

  it('after a focus and its clear: the engine’s highlight with nothing of the surroundings left registered', async ({
    task,
  }) => {
    // the focus's surroundings are registered while a focus exists: their Interactions part's label provider had the
    // engine label every highlight (+4,250 B a move) once a focus had been cleared
    await p.plugin.commands.run('focus.set', { target: 'ligand' });
    await p.settle();
    await p.plugin.commands.run('focus.clear');
    await p.settle();
    expect(p.engine.managers.lociLabels.providers).toEqual([]);
    const { r } = quickCase(task, 'struct-plugin hover, after a focus cleared', step);
    // as above: the baseline's bound, kept by `--update`
    expect(r.bytesPerStep).toBeLessThan(1_100);
  });

  it('with a focus: the engine’s highlight beside the surroundings’ Interactions part, nothing labelled', async ({
    task,
  }) => {
    // the focus's surroundings register the Interactions part, its label provider in the engine's label manager: the
    // manager labels a highlight only for an observer of its event (none here: the plugin reads the providers when a
    // label is read), so a move costs what it does without a focus
    await p.plugin.commands.run('focus.set', { target: 'ligand' });
    await p.settle();
    expect(p.engine.managers.lociLabels.providers.length).toBe(1);
    try {
      const { r } = quickCase(task, 'struct-plugin hover, with a focus', step);
      // as above: the baseline's bound, kept by `--update`
      expect(r.bytesPerStep).toBeLessThan(1_100);
    } finally {
      await p.plugin.commands.run('focus.clear');
      await p.settle();
    }
  });
  it('with Shift held and a last pick: a move on the same residue is the plain hover’s cost; onto a new one, bounded', async ({
    task,
  }) => {
    await p.run('selection.set', { target: 'A:5' });
    const shifted = path.map((e) => ({ ...e, modifiers: { ...e.modifiers, shift: true } }));
    // the atoms of one residue (the hover level's: the same pick, nothing told, nothing written)
    const unit = p.structure.units[0] as Unit.Atomic;
    const first = unit.residueIndex[unit.elements[0]];
    let n = 0;
    while (unit.residueIndex[unit.elements[n]] === first) n++;
    const one = Array.from({ length: Moves }, (_, i) => ({
      ...shifted[0],
      current: { loci: atomLoci(p.structure, i % n) },
    }));
    p.plugin.input.hover(one[0]);
    flush();
    const same = quickCase(task, 'struct-plugin hover, Shift held, same residue', (i) => {
      p.plugin.input.hover(one[i % Moves]);
      flush();
    });
    marked = 0;
    const onto = quickCase(task, 'struct-plugin hover, Shift held, a new residue', (i) => {
      p.plugin.input.hover(shifted[i % Moves]);
      flush();
    });
    // the engine's share: the same moves with its highlight calls stubbed
    const plugin = engineStubbed(() =>
      quickCase(task, 'struct-plugin hover, Shift held, a new residue (engine stubbed)', (i) => {
        p.plugin.input.hover(shifted[i % Moves]);
        flush();
      }),
    );
    p.plugin.input.hover({ ...path[0] });
    flush();
    await p.run('selection.clear');
    expect(marked).toBeGreaterThan(Moves);
    // a move within the residue: no span made, no highlight written (the plain hover's no-listener cost)
    expect(same.r.bytesPerStep).toBeLessThan(40);
    // onto a new residue: the span (from A:5, a range: its ends whole residues, no copy) and the engine's write of it,
    // ~3.6 kB measured (2026-12-01), most of it the hover's atoms at its level made for the span
    expect(onto.r.bytesPerStep).toBeLessThan(4_500);
    expect(plugin.r.bytesPerStep).toBeLessThan(onto.r.bytesPerStep);
  });
});
