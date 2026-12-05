/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import type { PluginContext } from '@molstar/plugin/context';
import { ParseCif } from '@molstar/plugin/state/formats/cif';
import { EngineBridge } from '../bridge.js';
import { type CodedError, codedError } from '../errors.js';
import { composeEngineSpec, createEngine } from '../spec.js';
import { MinimalParts } from './fixture.js';

let engine: PluginContext;
beforeAll(async () => {
  engine = await createEngine(composeEngineSpec(MinimalParts).spec);
});
afterAll(() => engine.dispose());

describe('engine errors at the bridge', () => {
  it('wraps what the engine throws with a code, the engine message as detail', async () => {
    const bridge = new EngineBridge(engine);
    const error: CodedError = await bridge
      .run('struct.load.parse-failed', () => Promise.reject(new Error('unexpected token')), 'Could not read the file')
      .catch((e) => e);
    expect(error).toMatchObject({
      code: 'struct.load.parse-failed',
      message: 'Could not read the file',
      detail: 'unexpected token',
    });
    expect((error as Error).cause).toBeInstanceOf(Error);
    // a coded error passes through, wrapped once
    const coded = codedError('struct.view.unsupported', 'one view');
    expect(await bridge.run('struct.other', () => Promise.reject(coded)).catch((e) => e)).toBe(coded);
    expect(await bridge.run('struct.other', () => 42)).toBe(42);
    bridge.dispose();
  });

  it('reports error log lines and failed cells as coded errors', async () => {
    const bridge = new EngineBridge(engine);
    const errors: CodedError[] = [];
    bridge.errors.subscribe((e) => errors.push(e));
    engine.log.error('the GPU is gone');
    expect(errors[0]).toMatchObject({ code: 'struct.engine.error', detail: 'the GPU is gone' });

    errors.length = 0;
    // an update that keeps its failed cell (not reverted)
    const data = await engine.builders.data.rawData({ data: 'not a cif file', label: 'bad' });
    await engine
      .build()
      .to(data)
      .apply(ParseCif)
      .commit()
      .catch(() => {});
    expect(errors).toContainEqual(
      expect.objectContaining({ code: 'struct.engine.cell-failed', detail: expect.stringMatching(/Unexpected token/) }),
    );
    bridge.dispose();
  });
});
