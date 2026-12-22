/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { printJson } from '@molstar/core/repr/codecs/json';
import type { Node } from '@molstar/core/repr/tree';
import { Asset } from '@molstar/core/util/assets';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import type { SceneTestPlugin } from '../../models/_test/scene-fixture.js';
import { sessionCodecs } from '../codecs.js';
import { readSession } from '../io.js';
import { kindOfTransformer } from '../language.js';
import { SessionReader } from '../read.js';
import { builtInTransformers } from '../transformers.js';
import { SessionConfigDefaults } from '../types.js';
import { cellNode, SessionWriter } from '../write.js';
import { sessionTestPlugin } from './fixture.js';

// Save then open over every built-in transformer's params (plugin › Session › Data): each written as a node, encoded
// as JSON, decoded and read back equal by value. Functions are no values (a value reference's `getValue` is bound
// again by the engine); assets come back as assets.
let p: SceneTestPlugin;
beforeAll(async () => {
  p = await sessionTestPlugin();
});
afterAll(() => p.dispose());

/** A value as data: functions and absent values left out, as the session does. */
function plain(v: unknown): unknown {
  if (typeof v === 'function' || v === undefined) return undefined;
  if (v === null || typeof v !== 'object') return v;
  if (ArrayBuffer.isView(v)) return Array.from(v as unknown as ArrayLike<number>);
  if (Array.isArray(v)) return v.map((x) => plain(x) ?? null);
  const out: Record<string, unknown> = {};
  for (const [k, x] of Object.entries(v)) {
    if (k === 'id' && ('url' in v || 'name' in v)) continue; // an asset's id is the engine's, made again on open
    const y = plain(x);
    if (y !== undefined) out[k] = y;
  }
  return out;
}

function defaultsOf(t: ReturnType<typeof builtInTransformers>[number], engine: unknown): object | undefined {
  try {
    return t.createDefaultParams(undefined as never, engine) as object;
  } catch {
    const d = t.definition.params;
    try {
      return PD.getDefaultValues(
        typeof d === 'function' ? (d as (a: unknown, c: unknown) => PD.Params)(undefined, engine) : (d ?? {}),
      );
    } catch {
      return undefined;
    }
  }
}

function roundTrip(transformer: string, params: unknown): unknown {
  const w = new SessionWriter(SessionConfigDefaults().session);
  const node = cellNode({ ref: 'cell-1', parent: 'root', transformer, params }, w)!;
  const assets: Node = {
    kind: 'assets',
    children: [...w.assets.values()].map((a) => ({ kind: 'asset', id: a.id, params: a.params })),
  };
  const held = new Map([...w.assets.values()].filter((a) => a.bytes).map((a) => [a.id, a.bytes!]));
  const decoded = sessionCodecs.json.decode(sessionCodecs.json.encode(node)).node!;
  return new SessionReader(assets, held).params(decoded).params;
}

describe('save then open over every built-in transformer', () => {
  it("every built-in transformer's default params read back equal by value", () => {
    const failed: string[] = [];
    let checked = 0;
    for (const t of builtInTransformers()) {
      expect(kindOfTransformer(t.id)).toBeDefined();
      const params = defaultsOf(t, p.engine);
      if (!params) continue;
      checked++;
      const back = roundTrip(t.id, params);
      if (JSON.stringify(plain(back)) !== JSON.stringify(plain(params))) failed.push(t.id);
    }
    expect(failed).toEqual([]);
    expect(checked).toBeGreaterThan(40);
  });

  it('the params that are not JSON: raw data as an asset, a value reference as { ref }, an asset as itself', () => {
    expect(roundTrip('ms-plugin.raw-data', { data: 'data_1cbs', label: 'x' })).toEqual({
      data: 'data_1cbs',
      label: 'x',
    });
    const bytes = new Uint8Array([1, 2, 3]);
    expect(roundTrip('ms-plugin.raw-data', { data: bytes })).toEqual({ data: bytes });
    const ref = { ref: '-=x=-', getValue: () => 1 };
    expect(
      roundTrip('ms-plugin.structure-representation-3d', { colorTheme: { name: 'x', params: { structure: ref } } }),
    ).toEqual({
      colorTheme: { name: 'x', params: { structure: { ref: '-=x=-' } } },
    });
    const url = roundTrip('ms-plugin.download', { url: Asset.Url('https://example.org/a.cif'), isBinary: false }) as {
      url: Asset.Url;
    };
    expect(url.url).toMatchObject({ kind: 'url', url: 'https://example.org/a.cif' });
    // a record key `kind` or one starting with `_` is escaped, and back
    expect(roundTrip('ms-plugin.create-group', { label: 'a', x: { kind: 'k', _y: 1 } })).toEqual({
      label: 'a',
      x: { kind: 'k', _y: 1 },
    });
  });

  it('an input not saved (`unsavedInputs: placeholder`): its asset indexed, not held; a function dropped once', () => {
    const w = new SessionWriter({ ...SessionConfigDefaults().session, unsavedInputs: 'placeholder' });
    cellNode({ ref: 'a', parent: 'r', transformer: 'ms-plugin.import-string', params: { data: 'x' } }, w);
    cellNode({ ref: 'b', parent: 'r', transformer: 'ms-plugin.create-group', params: { label: 'a', f: () => 1 } }, w);
    return w.done().then(() => {
      expect([...w.assets.values()][0].params).toMatchObject({ source: 'file', held: false });
      const codes = w.issues.map((i) => i.code);
      expect(codes).toContain('struct.session.param-dropped');
      expect(codes).toContain('struct.session.unsaved-input');
      expect(codes.length).toBe(2);
    });
  });

  it('a whole number past 2^53 stays a number, saved by us or written as digits; a bigint is dropped, said', async () => {
    const w = new SessionWriter(SessionConfigDefaults().session);
    const params = { label: 'a', big: 1e20, list: [2 ** 60], id: 720575940623626001n };
    const cell = cellNode({ ref: 'b', parent: 'r', transformer: 'ms-plugin.create-group', params }, w)!;
    expect(w.issues.map((i) => i.code)).toEqual(['struct.session.param-dropped']);
    const text = printJson({ kind: 'session', children: [cell] });
    expect(text).toContain('1e+20');
    // the same file as a writer without the tag would give it
    const digits = text.replace('{"$number":"1e+20"}', '100000000000000000000');
    expect(digits).not.toBe(text);
    for (const file of [text, digits]) {
      const read = await readSession(new TextEncoder().encode(file), p.plugin.config);
      const back = 'root' in read ? read.root.children![0] : undefined;
      expect(back).toEqual(cell);
      expect(JSON.stringify(back)).toContain('100000000000000000000');
    }
  });
});
