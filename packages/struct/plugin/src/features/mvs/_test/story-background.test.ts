/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import type { StructPluginInternals } from '../../../plugin.js';
import { DefaultStructPluginSpec } from '../../../spec-default.js';
import { testStructPlugin } from '../../../testing.js';
import { standInCanvasHost } from '../../canvas/_test/stand-in.js';

// A story's background over the theme's, as in the viewer (plugin › Canvas › The shown background).

const [White, Black, Red, Blue] = [0xffffff, 0x000000, 0xff0000, 0x0000ff];

let q: StructPluginInternals | undefined;
afterEach(async () => {
  await q?.dispose();
  q = undefined;
});

/** A story: a step for each background, `undefined` for one that names none. */
const story = (...backgrounds: (string | undefined)[]) =>
  JSON.stringify({
    kind: 'multiple',
    metadata: { version: '1', timestamp: '2026-01-01T00:00:00Z' },
    snapshots: backgrounds.map((color, i) => ({
      metadata: { key: `s${i}`, title: `Step ${i}`, linger_duration_ms: 1000 },
      root: {
        kind: 'root',
        children: color ? [{ kind: 'canvas', params: { background_color: color } }] : [],
      },
    })),
  });

async function following({ attach = true } = {}) {
  const p = (q = (await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
  })) as StructPluginInternals);
  const standIn = standInCanvasHost();
  const view = async () => {
    await p.attachCanvas(standIn.host);
    await p.settle();
  };
  if (attach) await view();
  await p.behaviors.setEnabled('look.behavior.background-follows-ui', true);
  await p.settle();
  const run = async (id: string, args: object = {}) => {
    const r = await p.commands.run(id as never, args as never, { origin: 'person' });
    if (!r.ok) throw new Error(r.message);
    await p.settle();
    return r.value as unknown;
  };
  return {
    p,
    view,
    run,
    drawn: () => Number(standIn.props.renderer.backgroundColor),
    load: (...backgrounds: (string | undefined)[]) => run('data.load-mvs', { data: story(...backgrounds) }),
    theme: async (t: 'light' | 'dark') => {
      p.models.settings.setUiTheme(t);
      await p.settle();
    },
    step: async (i: number) => {
      const { snapshot } = p.host.engine.managers;
      await p.host.engine.state.setSnapshot(snapshot.state.entries.get(i)!.snapshot);
      await p.settle();
    },
  };
}

describe('the background of a story, where the theme’s is shown', () => {
  it('is its step’s, whatever its color, in both themes; the theme’s where a step names none', async () => {
    const { load, step, theme, drawn } = await following();
    await load('red', 'blue', undefined, 'white', 'black', undefined);
    for (const [t, own] of [
      ['light', White],
      ['dark', Black],
    ] as const) {
      await theme(t);
      for (const [i, color] of [Red, Blue, own, White, Black, own].entries()) {
        await step(i);
        expect(drawn(), `${t}, step ${i}`).toBe(color);
      }
    }
  });

  it('goes with an Undo of the load and comes with its Redo, and stays as the theme changes', async () => {
    const { load, run, theme, drawn } = await following();
    await load('red');
    await theme('dark');
    expect(drawn()).toBe(Red);
    await run('history.undo');
    expect(drawn()).toBe(Black);
    await run('history.redo');
    expect(drawn()).toBe(Red);
  });

  it('gives way to a person’s own, and theirs to the next step’s', async () => {
    const { load, step, run, drawn } = await following();
    await load('red', undefined);
    await run('canvas.set', { look: { background: { color: Blue } } });
    expect(drawn()).toBe(Blue);
    await step(1);
    expect(drawn()).toBe(White);
  });

  it('is under a reader’s own, and there once that is taken back', async () => {
    const { load, step, run, drawn } = await following();
    await load('red', 'blue', undefined);
    await run('canvas.set-shown-look', { background: 0x123456 });
    for (const [i, color] of [Red, Blue, White].entries()) {
      await step(i);
      expect(drawn(), `step ${i}, the reader's`).toBe(0x123456);
      await run('canvas.set-shown-look', { background: null });
      expect(drawn(), `step ${i}`).toBe(color);
      await run('canvas.set-shown-look', { background: 0x123456 });
    }
  });

  it('is drawn by a canvas that comes after the load', async () => {
    const { load, view, drawn, p } = await following({ attach: false });
    await load('red');
    expect(p.models.canvas.backgroundSet().value).toBe(true);
    await view();
    expect(drawn()).toBe(Red);
  });

  it('is saved with the session, each step’s, and shown as it was once opened, a reader’s own look not in it', async () => {
    const { load, step, run, drawn, theme, p } = await following();
    await load('red', undefined, 'black');
    await run('canvas.set-shown-look', { background: 0x123456, effects: { outline: true } });
    const { bytes } = (await run('session.save', { form: 'tree' })) as { bytes: Uint8Array };
    await run('canvas.set-shown-look', { background: null, effects: null });
    await run('history.undo');
    expect(drawn()).toBe(White);
    await run('session.open', { data: bytes });
    // (saved again from the opened one, the same)
    for (const _ of ['opened', 'opened again']) {
      expect(drawn()).toBe(Red);
      for (const [t, own] of [
        ['light', White],
        ['dark', Black],
      ] as const) {
        await theme(t);
        for (const [i, color] of [Red, own, Black].entries()) {
          await step(i);
          expect(drawn(), `${t}, step ${i}`).toBe(color);
          expect(p.models.canvas.look().value.outline.on).toBe(false);
        }
      }
      await theme('light');
      await step(0);
      const again = (await run('session.save', { form: 'tree' })) as { bytes: Uint8Array };
      await run('session.open', { data: again.bytes });
    }
  });

  it('keeps the effects a step’s canvas says too', async () => {
    const { run, step, p } = await following();
    const doc = JSON.parse(story('red', undefined));
    doc.snapshots[0].root.children[0].custom = {
      molstar_postprocessing: { enable_outline: true, outline_params: { width: 0.006 } },
    };
    await run('data.load-mvs', { data: JSON.stringify(doc) });
    const outline = () => p.models.canvas.look().value.outline;
    const was = outline();
    expect(was.on).toBe(true);
    const { bytes } = (await run('session.save', { form: 'tree' })) as { bytes: Uint8Array };
    await run('session.open', { data: bytes });
    await step(1);
    expect(outline().on).toBe(false);
    await step(0);
    expect(outline()).toEqual(was);
  });

  it('stays the shown step’s as a change made on another is undone and redone, loaded or opened', async () => {
    const { load, step, run, drawn, p } = await following();
    await load('red', 'blue');
    const { bytes } = (await run('session.save', { form: 'tree' })) as { bytes: Uint8Array };
    for (const opened of [false, true]) {
      if (opened) await run('session.open', { data: bytes });
      const outline = () => p.models.canvas.look().value.outline.on;
      expect(drawn()).toBe(Red);
      await run('canvas.set', { look: { outline: { on: true } } });
      await step(1);
      expect(drawn()).toBe(Blue);
      await run('history.undo');
      expect([drawn(), outline()]).toEqual([Blue, false]);
      await run('history.redo');
      expect(drawn()).toBe(Blue);
      // a change on the step shown goes back whole
      await run('canvas.set', { look: { background: { color: 0x123456 } } });
      await run('history.undo');
      expect(drawn()).toBe(Blue);
    }
    // the open undone: the look before it, whatever step was shown
    await step(0);
    while (p.models.history.steps.value.length > 2) await run('history.undo');
    await run('history.undo');
    expect(p.models.canvas.look().value.background.own).toBe(true);
    await run('history.undo');
    expect(drawn()).toBe(White);
  });

  it('goes back with a step of the story that a change itself showed', async () => {
    const { load, run, drawn, p } = await following();
    await load('red', 'blue');
    const r = await p.commands.group('Shown and lined', async (scope) => {
      await scope.run('snapshot.apply', { key: 's1' });
      await scope.run('canvas.set', { look: { outline: { on: true } } });
    });
    expect(r.ok).toBe(true);
    await p.settle();
    expect(drawn()).toBe(Blue);
    await run('history.undo');
    expect(drawn()).toBe(Red);
  });
});
