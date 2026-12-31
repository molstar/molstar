/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructureElement } from '@molstar/model/model/structure/structure/element';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { manualClock } from '../../../engine/ports.js';
import { clearScene, load1cbs } from '../../../models/_test/scene-fixture.js';
import type { StructFeature } from '../../../spec.js';
import { atomLoci, click, hover, hoverEvents, type PointerTestPlugin, pointerTestPlugin } from './pointer-fixture.js';

// The hover and the highlights follow the scene (plugin › Interaction): what names a structure that left is cleared,
// a scene change redraws the 3D highlight; the pointer input takes one hover sink.
const made: PointerTestPlugin[] = [];
afterEach(async () => {
  for (const p of made.splice(0)) await p.dispose();
});
// the label budget is timed on the clock port: a manual clock's frame time, so a loaded machine drops no line
const labelClock = () => manualClock({ now: 'frame' });
async function make(config?: Parameters<typeof pointerTestPlugin>[0]) {
  const p = await pointerTestPlugin(config);
  made.push(p);
  return p;
}

describe('a structure that leaves', () => {
  it('under a resting pointer: the hover, the channels and the marks naming it are cleared', async () => {
    const p = await make();
    const target = { structures: [p.structureRef], select: { address: 'A:10' } };
    hover(p.engine, hoverEvents(p.structure, 1)[0]);
    await p.run('hover.set', { target, surface: 'sequence' });
    await p.run('highlight.set', { channel: 'search', target });
    await p.run('highlight.mark', { owner: 'pae', target });
    await p.settle();
    const h = p.engine.managers.interactivity.lociHighlights;
    const cleared = vi.spyOn(h, 'clearHighlights');
    await clearScene(p.engine);
    await p.settle();
    expect(p.models.hover.current.value).toBeUndefined();
    expect(p.models.hover.on('canvas', 'main').value).toBeUndefined();
    expect(p.models.hover.on('sequence').value).toBeUndefined();
    expect(p.models.highlight.channels.value.size).toBe(0);
    expect(p.models.highlight.marks.value.size).toBe(0);
    // the 3D highlight cleared too
    expect(cleared).toHaveBeenCalledWith();
  });

  it('a click after it is never a double click across the removal', async () => {
    const p = await make();
    const seen: number[] = [];
    p.plugin.on('click', (e) => seen.push(e.count));
    const loci = atomLoci(p.structure, 30);
    click(p.engine, loci);
    await clearScene(p.engine);
    click(p.engine, loci);
    expect(seen).toEqual([1, 1]);
  });

  it('an undo, then a redo, of a scene change redraws a mark', async () => {
    const p = await make();
    await p.run('highlight.mark', {
      owner: 'pae',
      target: { structures: [p.structureRef], select: { address: 'A:1-10' } },
    });
    await p.settle();
    const draw = vi.spyOn(p.engine.managers.interactivity.lociHighlights, 'markTone');
    const cartoon = [...p.engine.state.data.cells.values()].find((c) => c.obj?.type.name === 'Structure 3D')?.transform
      .ref;
    expect(cartoon).toBeDefined();
    await p.run('scene.set-visibility', { node: cartoon, visible: false });
    const afterChange = draw.mock.calls.length;
    expect(afterChange).toBeGreaterThan(0);
    await p.run('history.undo');
    const afterUndo = draw.mock.calls.length;
    expect(afterUndo).toBeGreaterThan(afterChange);
    await p.run('history.redo');
    expect(draw.mock.calls.length).toBeGreaterThan(afterUndo);
    expect(p.models.highlight.marks.value.get('pae')).toHaveLength(1);
  });
});

describe('a given hover', () => {
  it('lights its atoms in every structure it reads in, as a channel does', async () => {
    const p = await make();
    await load1cbs(p.engine);
    await p.settle();
    // read at the call: the writer gives the engine one object, written in place
    const drawn = new Set<unknown>();
    vi.spyOn(p.engine.managers.interactivity.lociHighlights, 'highlight').mockImplementation((l) => {
      drawn.add((l.loci as StructureElement.Loci).structure);
    });
    const lit = async (run: () => Promise<unknown>) => {
      drawn.clear();
      await run();
      await p.settle();
      return drawn.size;
    };
    expect(await lit(() => p.run('hover.set', { target: 'A:10' }))).toBe(2);
    await p.run('hover.clear');
    expect(await lit(() => p.run('highlight.set', { channel: 'link', target: 'A:10' }))).toBe(2);
  });
});

describe('the pointer input', () => {
  it('takes one hover sink: a second is refused and said; the hover feature’s disposal removes only its own', async () => {
    const p = await make();
    const reg = p.plugin.input.registerHover({ hover: () => {}, labelOf: () => '' }, 'other');
    expect(reg).toBeUndefined();
    expect(p.plugin.issues.value.map((i) => i.code)).toContain('struct.pointer.hover-taken');
    // the hover feature's sink still has the canvas's hover
    hover(p.engine, hoverEvents(p.structure, 1)[0]);
    expect(p.models.hover.current.value).toBeDefined();
  });

  it('`wait`: a click waits for a second on the clock port, and settle waits for it', async () => {
    const p = await make({ config: { events: { doubleClick: 'wait' } } });
    const seen: string[] = [];
    p.plugin.on('click', (e) => seen.push(`${e.count} ${e.command}`));
    const target = { structures: [p.structureRef], select: { address: 'A:5' } };
    p.plugin.input.gesture({ surface: 'sequence', gesture: 'click', target });
    p.plugin.input.gesture({ surface: 'sequence', gesture: 'click', target, count: 2 });
    expect(seen).toEqual(['2 focus.set']);
    p.plugin.input.gesture({ surface: 'sequence', gesture: 'click', target });
    expect(seen).toEqual(['2 focus.set']);
    await p.settle();
    expect(seen).toEqual(['2 focus.set', '1 selection.toggle']);
  });
});

describe('labels', () => {
  it('one set of lines a hover: the state and the event share it (the budget counts hovers, not reads)', async () => {
    let calls = 0;
    const counting: StructFeature = {
      id: 'counting',
      title: 'Counting',
      labels: [{ id: 'ext:test.count', line: () => (calls++, { text: 'counted' }) }],
    };
    const p = await make({ features: [counting], clock: labelClock() });
    let read = '';
    const off = p.plugin.on('hover', (e) => {
      read = e.label;
    });
    hover(p.engine, hoverEvents(p.structure, 1)[0]);
    expect(read).toContain('counted');
    expect(p.models.hover.current.value?.label).toBe(read);
    expect(calls).toBe(1);
    off();
  });

  it('the engine’s labels are text: its own markup dropped, a name with markup shown as written', async () => {
    const p = await make({ clock: labelClock() });
    p.engine.managers.lociLabels.addProvider({ label: () => '<b>Site</b> <small>of</small> <i>x</i>' });
    await p.run('hover.set', { target: 'A:10' });
    const line = p.models.hover.current.value!.lines.find((l) => l.text.includes('Site'));
    expect(line).toEqual({ text: 'Site of <i>x</i>' });
  });
});
