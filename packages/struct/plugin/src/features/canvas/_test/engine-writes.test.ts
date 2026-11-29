/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { Color } from '@molstar/core/util/color';
import type { StructPluginInternals } from '../../../plugin.js';
import { testStructPlugin } from '../../../testing.js';
import { standInCanvasHost } from './stand-in.js';

// The look model follows the engine's own writes of the view's props (plugin › Canvas › Look and device): a snapshot
// step's canvas becomes the look; a background shown over the look stays drawn over it.

let q: StructPluginInternals | undefined;
afterEach(async () => {
  await q?.dispose();
  q = undefined;
});

async function attached(config?: Parameters<typeof testStructPlugin>[0]) {
  q = (await testStructPlugin(config)) as StructPluginInternals;
  const standIn = standInCanvasHost();
  await q.attachCanvas(standIn.host);
  await q.settle();
  return standIn;
}

/** The engine writing the view's background itself, as a snapshot step's canvas does. */
const engineBackground = (p: StructPluginInternals, color: number) =>
  p.host.engine.setCanvas3DProps({
    renderer: { ...p.host.engine.canvas3d!.props.renderer, backgroundColor: Color(color) },
  });

describe('the engine writes the view', () => {
  it("a step's background becomes the look's", async () => {
    const standIn = await attached();
    engineBackground(q!, 0xffffff);
    await q!.settle();
    expect(q!.models.canvas.look().value.background.color).toBe(0xffffff);
    expect(standIn.props.renderer.backgroundColor).toBe(0xffffff);
  });

  it('a shown background stays drawn over a step that writes the look’s own color', async () => {
    const standIn = await attached();
    await q!.commands.run('canvas.set-shown-background', { color: 0xffffff });
    await q!.settle();
    expect(standIn.props.renderer.backgroundColor).toBe(0xffffff);
    // the document's black, the look's own already: the look is unchanged, the view shows the shown one again
    engineBackground(q!, 0x000000);
    await q!.settle();
    expect(q!.models.canvas.look().value.background.color).toBe(0x000000);
    expect(standIn.props.renderer.backgroundColor).toBe(0xffffff);
    // another color is the look's now; the shown one is still drawn
    engineBackground(q!, 0x336699);
    await q!.settle();
    expect(q!.models.canvas.look().value.background.color).toBe(0x336699);
    expect(standIn.props.renderer.backgroundColor).toBe(0xffffff);
  });

  it("a mark's two tones are the look's (`marking.markPrimaryColor`, `markSecondaryColor`), written to the renderer", async () => {
    const standIn = await attached();
    // the defaults: the engine's fuchsia and brown
    expect(standIn.props.renderer.markPrimaryColor).toBe(0xc026d3);
    expect(standIn.props.renderer.markSecondaryColor).toBe(0x8d6e63);
    const told: unknown[] = [];
    const off = q!.models.canvas.markTones().listen((t) => told.push(t));
    // a change in the look reaches the renderer and the tones' readers (the plot, the band), once
    await q!.commands.run('canvas.set', {
      look: { marking: { markPrimaryColor: '#22aa44', markSecondaryColor: 0x3366ff } },
    });
    await q!.settle();
    expect(standIn.props.renderer.markPrimaryColor).toBe(0x22aa44);
    expect(standIn.props.renderer.markSecondaryColor).toBe(0x3366ff);
    expect(told).toEqual([{ primary: 0x22aa44, secondary: 0x3366ff }]);
    // another look change keeps them (told nothing), a shown background too
    await q!.commands.run('canvas.set', { look: { fog: { on: false } } });
    await q!.commands.run('canvas.set-shown-background', { color: 0xffffff });
    await q!.settle();
    expect(standIn.props.renderer.markPrimaryColor).toBe(0x22aa44);
    expect(told).toHaveLength(1);
    // a host's defaults (`config.canvas.lookDefaults`), the one place a host sets them
    off();
    await q!.dispose();
    const other = await attached({
      config: { canvas: { lookDefaults: { marking: { markPrimaryColor: 0x112233 } } } } as never,
    });
    expect(other.props.renderer.markPrimaryColor).toBe(0x112233);
    expect(other.props.renderer.markSecondaryColor).toBe(0x8d6e63);
  });
});
