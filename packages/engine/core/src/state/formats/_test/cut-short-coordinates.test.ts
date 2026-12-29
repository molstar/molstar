/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { PluginStateObject as SO } from '@molstar/engine/state/objects';
import { CoordinatesFromTrr } from '../coordinates/trr.js';
import { CoordinatesFromXtc } from '../coordinates/xtc.js';

// A trajectory whose last frame is cut short: what is whole opens, and the log says what was left out

/** An XTC frame of one atom, its coordinates as plain floats */
function xtcFrame() {
  const dv = new DataView(new ArrayBuffer(68));
  dv.setInt32(0, 1995);
  dv.setInt32(4, 1);
  dv.setInt32(52, 1);
  dv.setFloat32(56, 0.5);
  return new Uint8Array(dv.buffer);
}

/** A TRR record of one atom's position in single precision, without a box */
function trrRecord() {
  const dv = new DataView(new ArrayBuffer(24 + 52 + 8 + 12));
  dv.setInt32(0, 1993);
  dv.setInt32(4, 13);
  dv.setInt32(8, 12);
  dv.setInt32(24 + 28, 12);
  dv.setInt32(24 + 40, 1);
  dv.setFloat32(24 + 52 + 8, 0.5);
  return new Uint8Array(dv.buffer);
}

function twice(frame: Uint8Array, cut: number) {
  const bytes = new Uint8Array(frame.length * 2);
  bytes.set(frame);
  bytes.set(frame, frame.length);
  return bytes.slice(0, bytes.length - cut);
}

describe.each([
  ['XTC', CoordinatesFromXtc, xtcFrame()],
  ['TRR', CoordinatesFromTrr, trrRecord()],
] as const)('%s cut short', (_, transformer, frame) => {
  async function open(bytes: Uint8Array<ArrayBuffer>) {
    const warn = vi.fn();
    const a = new SO.Data.Binary(bytes, { label: 'run' });
    const task = transformer.definition.apply({ a, params: {}, cache: {} } as any, { log: { warn } });
    const coordinates = await (task as any).run();
    return { frames: coordinates.data.frames, warn };
  }

  it('opens without its last frame, with a warning in the log', async () => {
    const { frames, warn } = await open(twice(frame, 4));
    expect(frames.length).toBe(1);
    expect(frames[0].x[0]).toBe(5);
    expect(warn).toHaveBeenCalledTimes(1);
    expect(warn.mock.calls[0][0]).toMatch(/^run: The file ends inside /);
  });

  it('says nothing for a whole one', async () => {
    const { frames, warn } = await open(twice(frame, 0));
    expect(frames.length).toBe(2);
    expect(warn).not.toHaveBeenCalled();
  });
});
