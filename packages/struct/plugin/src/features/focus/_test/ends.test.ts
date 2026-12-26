/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A focus's end (plugin › Focus › Its end): Escape, its button, a click on nothing or on what is focused; the camera
// goes back to where it was before the first focus of a row, unless a person moved it since.

import { Vec3 } from '@molstar/core/math/linear-algebra';
import type { StructureElement } from '@molstar/model/model/structure/structure/element';
import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { Snapshots } from '../../snapshots/index.js';
import { standInCanvasHost } from '../../canvas/_test/stand-in.js';
import { atomLoci, click, type PointerTestPlugin, pointerTestPlugin } from '../../hover/_test/pointer-fixture.js';

let p: PointerTestPlugin;
let canvas: ReturnType<typeof standInCanvasHost>;
beforeAll(async () => {
  p = await pointerTestPlugin({ features: [Snapshots] });
  canvas = standInCanvasHost(undefined, { deferredReset: true });
  await p.plugin.attachCanvas(canvas.host);
});
afterAll(() => p.dispose());

let time = 0;
/** Frames until the camera rests. */
const rest = async () => {
  await p.settle();
  for (let i = 0; i < 40; i++) canvas.canvas3d.tick((time += 16) as never);
  await p.settle();
};
const place = () => {
  const s = canvas.canvas3d.camera.getSnapshot();
  return [...s.position, ...s.target].map((x) => Math.round(x * 1e3) / 1e3);
};
/** A spin's frame: the controls write the camera in place. */
const turn = async () => {
  Vec3.set(canvas.canvas3d.camera.position, 30, 40, 50);
  await rest();
};
/** A person's drag. */
const drag = async () => {
  canvas.canvas3d.camera.placed();
  await turn();
};
const clickOn = async (l?: StructureElement.Loci) => {
  p.plugin.input.forget();
  click(p.engine, l);
  await rest();
};
const focused = () => p.models.focus.current.value?.label;
const history = () => p.models.camera.history().value.length;

let start: number[];
let steps: number;
beforeEach(async () => {
  await p.run('camera.reset');
  await rest();
  start = place();
  steps = history();
});
afterEach(async () => {
  await p.run('focus.clear');
  await rest();
});

describe('a focus’s end', () => {
  const ends: [string, () => Promise<unknown>][] = [
    ['its button (`focus.clear`)', () => p.run('focus.clear')],
    ['Escape', () => p.run('focus.escape')],
    ['a click on nothing', () => clickOn()],
    ['a click on what is focused', () => clickOn(atomLoci(p.structure, 41))],
  ];
  for (const [name, end] of ends)
    it(`${name}: the camera goes back, its move off the history`, async () => {
      await clickOn(atomLoci(p.structure, 40));
      expect(focused()).toBeDefined();
      expect(place()).not.toEqual(start);
      // the focus's move is one to step back from
      expect(history()).toBe(steps + 1);
      await end();
      await rest();
      expect(focused()).toBeUndefined();
      expect(p.engine.managers.structure.focus.current).toBeUndefined();
      expect(place()).toEqual(start);
      expect(history()).toBe(steps);
    });

  it('two focuses, then an end: back to before the first', async () => {
    await clickOn(atomLoci(p.structure, 40));
    await clickOn(atomLoci(p.structure, 400));
    expect(history()).toBe(steps + 2);
    await clickOn();
    expect(place()).toEqual(start);
    expect(history()).toBe(steps);
  });

  it('ended before its first frame: the camera never leaves', async () => {
    await p.run('focus.set', { target: 'A:5' });
    await p.run('focus.clear');
    await rest();
    expect(place()).toEqual(start);
  });

  it('a person’s own camera move since: it stays there; the next click on nothing resets', async () => {
    await clickOn(atomLoci(p.structure, 40));
    await drag();
    const there = place();
    await clickOn();
    expect(focused()).toBeUndefined();
    expect(place()).toEqual(there);
    await clickOn();
    expect(place()).not.toEqual(there);
  });

  it('a spin since does not count: the camera goes back', async () => {
    await clickOn(atomLoci(p.structure, 40));
    await turn();
    await clickOn(atomLoci(p.structure, 400));
    await turn();
    await clickOn();
    expect(place()).toEqual(start);
    expect(history()).toBe(steps);
  });

  const camera = { position: [10, 90, 5], target: [0, 0, 0] };
  const others: [string, () => unknown][] = [
    ['an app’s camera command', () => p.run('camera.set', { camera })],
    ['an app’s Reset', () => p.run('camera.reset')],
    // what a load that frames, a MolViewSpec's or a session's camera come to
    ['the engine', () => p.engine.managers.camera.setSnapshot({ position: Vec3.create(10, 90, 5), target: Vec3() })],
  ];
  for (const [name, other] of others)
    it(`put elsewhere by ${name} since: it stays there`, async () => {
      await clickOn(atomLoci(p.structure, 40));
      await other();
      await rest();
      const there = place();
      await clickOn();
      expect(focused()).toBeUndefined();
      expect(place()).toEqual(there);
    });

  it('a step of a story ends the focus and says where the camera is', async () => {
    await p.run('snapshot.add', { title: 'one' });
    await clickOn(atomLoci(p.structure, 40));
    await p.run('snapshot.apply', { key: 'one' });
    await rest();
    expect(focused()).toBeUndefined();
    expect(p.engine.managers.structure.focus.current).toBeUndefined();
    expect(place()).toEqual(start);
    // nothing left to go back to
    await drag();
    const there = place();
    await p.run('focus.clear');
    await rest();
    expect(place()).toEqual(there);
    await p.run('snapshot.clear', { confirm: true });
  });

  it('moved between two focuses: back to where the person left it', async () => {
    await clickOn(atomLoci(p.structure, 40));
    await drag();
    const there = place();
    await clickOn(atomLoci(p.structure, 400));
    await clickOn();
    expect(place()).toEqual(there);
  });

  it('a focus that did not frame leaves the camera, and its end too', async () => {
    await p.run('focus.set', { target: 'A:5', frame: false });
    await rest();
    expect(place()).toEqual(start);
    await p.run('focus.clear');
    await rest();
    expect(place()).toEqual(start);
    expect(history()).toBe(steps);
  });

  it('Focus again brings it back, and its end returns again', async () => {
    await clickOn(atomLoci(p.structure, 40));
    const label = focused();
    const near = place();
    await clickOn();
    await p.run('focus.again');
    await rest();
    expect(focused()).toBe(label);
    expect(place()).toEqual(near);
    await p.run('focus.clear');
    await rest();
    expect(place()).toEqual(start);
  });
});

describe('a double click', () => {
  const twice = async (l: StructureElement.Loci) => {
    p.plugin.input.forget();
    const ran: string[] = [];
    const sub = p.plugin.events.command.subscribe((e) => ran.push(e.id));
    click(p.engine, l);
    click(p.engine, l);
    await rest();
    sub.unsubscribe();
    return ran;
  };

  it('focuses once: its second click ends nothing', async () => {
    const ran = await twice(atomLoci(p.structure, 40));
    expect(ran).toEqual(['focus.toggle', 'focus.set']);
    expect(focused()).toBeDefined();
    expect(history()).toBe(steps + 1);
  });

  it('on what is focused it stays focused', async () => {
    await clickOn(atomLoci(p.structure, 40));
    const near = place();
    await twice(atomLoci(p.structure, 40));
    expect(focused()).toBeDefined();
    expect(place()).toEqual(near);
    await clickOn();
    expect(place()).toEqual(start);
  });
});

describe('a failed step', () => {
  it('gives the focus back when its structure went and came back', async () => {
    await clickOn(atomLoci(p.structure, 40));
    const label = focused();
    await p.plugin.commands
      .group('Remove, then fail', async ({ run }) => {
        const r = await run('structure.remove', { structure: p.structureRef });
        if (!r.ok) throw new Error(`not removed: ${r.message}`);
        expect(p.models.focus.current.value).toBeUndefined();
        throw new Error('no');
      })
      .catch((e: unknown) => e);
    await rest();
    expect(focused()).toBe(label);
    // the structure came back with the camera left where the focus had it: its end still returns
    expect(place()).not.toEqual(start);
    await clickOn();
    expect(place()).toEqual(start);
  });
});

describe('a focus a switch ended', () => {
  it('leaves nothing for a later focus to go back to', async () => {
    await p.run('focus.set', { target: 'A:40' });
    await rest();
    const near = place();
    expect(near).not.toEqual(start);
    await p.run('structure.set-assembly', { structure: p.structureRef, assembly: 'model' });
    await rest();
    expect(focused()).toBeUndefined();
    expect(place()).toEqual(near);
    // the next row begins where the camera is, not before the lost focus
    await p.run('focus.set', { target: 'A:5' });
    await rest();
    await p.run('focus.clear');
    await rest();
    expect(place()).toEqual(near);
  });
});

describe('a session opened during a focus', () => {
  it('its camera is set: the view it was saved at, not the focus’s', async () => {
    const saved = await p.run('session.save', {});
    await p.run('focus.set', { target: 'A:40' });
    await rest();
    expect(place()).not.toEqual(start);
    await p.run('session.open', { file: (saved.data ?? saved) as never });
    await rest();
    expect(focused()).toBeUndefined();
    expect(place()).toEqual(start);
  });

  it('its camera is set over a move asked on the way (the focus framed again as its structure is changed in place)', async () => {
    const saved = await p.run('session.save', {});
    // what the engine's focus asks for once the structure under it is another: resolved at the next frame
    const { center, radius } = canvas.canvas3d.boundingSphereVisible;
    const sub = p.engine.state.data.events.changed.subscribe(() => {
      sub.unsubscribe();
      p.engine.managers.camera.focusSphere({
        center: Vec3.add(Vec3(), center, Vec3.unitX),
        radius: radius / 3,
      } as never);
      asked = true;
    });
    let asked = false;
    await p.run('session.open', { file: (saved.data ?? saved) as never });
    expect(asked).toBe(true);
    await rest();
    expect(place()).toEqual(start);
  });

  it('saved while the camera is on its way: the view it comes to', async () => {
    await p.run('focus.set', { target: 'A:40' });
    canvas.canvas3d.tick((time += 16) as never);
    canvas.canvas3d.tick((time += 16) as never);
    expect(canvas.canvas3d.camera.transition.inTransition).toBe(true);
    const saved = await p.run('session.save', {});
    await rest();
    const near = place();
    await p.run('focus.clear');
    await rest();
    expect(place()).toEqual(start);
    await p.run('session.open', { file: (saved.data ?? saved) as never });
    await rest();
    expect(place()).toEqual(near);
  });
});
