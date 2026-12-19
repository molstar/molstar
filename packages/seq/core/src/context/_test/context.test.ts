/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Task } from '@molstar/core/task';
import type { AssetManager } from '@molstar/core/util/assets';
import { SizeLimitExceeded } from '@molstar/core/util/assets';
import { type FormatRuntime, SeqRuntime } from '@molstar/seq-core/data';
import { createSeqSpec } from '@molstar/seq-core/lang';
import { DefaultRenderConfig, LettersType, TextLayout } from '@molstar/seq-core/render';
import { MoleculeLettersType } from '@molstar/seq-core/render/letters-molecule';
import { BuiltInLayerTypes, BuiltInLayouts } from '@molstar/seq-core/render/built-ins';
import { BuiltInNavigatorPictures } from '@molstar/seq-core/render/navigator-picture';
import { describe, expect, it, vi } from 'vitest';
import { composeSeqContext, configItem, SeqCoreConfig } from '../index.js';
import { BuiltInRenderRegistry, createSeqContext } from '../default.js';

const noSignal = new AbortController().signal;

function fakeManager(text: string, urls: string[] = []) {
  const dispose = vi.fn();
  const manager = {
    resolve: (asset: { url: string }) => {
      urls.push(asset.url);
      return Task.create('read', async () => ({ data: text, dispose: () => {} }));
    },
    dispose,
  } as unknown as AssetManager;
  return { manager, dispose };
}

function tinySpec() {
  const b = createSeqSpec({ title: 'tiny' });
  const p = b.data.sequence('p', { alphabet: 'protein', letters: 'MEEPQSDP' });
  b.views.view('main', (v) => {
    v.section('protein', { of: p }).track('letters').layer('letters', { type: 'letters' });
  });
  return b.build();
}

describe('createSeqContext', () => {
  it('renders a spec headless, with the bundled text metrics and no reads', async () => {
    const ctx = createSeqContext();
    const r = await ctx.renderSvg(tinySpec(), { size: { width: 400, height: 60 } });
    expect(r.settled).toBe(true);
    expect(r.issues).toEqual([]);
    expect(r.svg.startsWith('<svg')).toBe(true);
    await expect(ctx.assets.readText('a.seq', noSignal)).rejects.toThrow();
    ctx.retire();
  });

  it('resolves with the registered runtimes and checks a spec', () => {
    const ctx = createSeqContext({ registry: [{ kind: 'format-runtime', runtime: SeqRuntime }] });
    expect(ctx.runtimes).toEqual([SeqRuntime]);
    expect(ctx.check(tinySpec())).toEqual([]);
    const model = ctx.resolve(tinySpec());
    expect(ctx.view(model)?.sections.length).toBe(1);
    expect(ctx.view(model, '/views/none')).toBeUndefined();
  });

  it('the registry takes the same runtime again, and refuses another under one name, listing all', () => {
    const other: FormatRuntime = { ...SeqRuntime };
    const entry = { kind: 'format-runtime', runtime: SeqRuntime } as const;
    expect(createSeqContext({ registry: [entry, entry] }).runtimes.length).toBe(1);
    expect(() => createSeqContext({ registry: [entry, { kind: 'format-runtime', runtime: other }] })).toThrow(/seq/);
  });

  it('config items set the theme, the layout and the resolve bounds', async () => {
    const ctx = createSeqContext({
      config: [
        [SeqCoreConfig.theme, 'dark'],
        [SeqCoreConfig.render, { inset: 20 }],
      ],
    });
    expect(ctx.renderConfig.inset).toBe(20);
    expect(ctx.tokens).not.toBe(createSeqContext().tokens);
    expect(configItem<number>('x').key).toBe('x');
  });

  it('the render item takes nested settings field by field (`RenderConfigOverrides`)', () => {
    // a type test too (`typecheck:test`): a nested partial (`values` without `aggregate`) is the item's value type
    const over: NonNullable<(typeof SeqCoreConfig.render)['type']> = { values: { coarser: 1 }, outline: { hover: 3 } };
    const ctx = createSeqContext({ config: [[SeqCoreConfig.render, over]] });
    expect(ctx.renderConfig.values).toEqual({ ...DefaultRenderConfig.values, coarser: 1 });
    expect(ctx.renderConfig.outline.hover).toBe(3);
    expect(ctx.renderConfig.outline.cursor).toBe(DefaultRenderConfig.outline.cursor);
  });

  it('retire disposes the ports it was told to, and leaves a host’s', () => {
    const owned = fakeManager('');
    const kept = fakeManager('');
    const measure = vi.fn(() => 5);
    const dispose = vi.fn();
    const a = createSeqContext({
      ports: { assets: () => ({ manager: owned.manager }), textMetrics: () => ({ measure, dispose }) },
    });
    const b = createSeqContext({
      ports: {
        assets: () => ({ manager: kept.manager, disposeWithViewer: false }),
        textMetrics: () => ({ measure, dispose, disposeWithViewer: false }),
      },
    });
    a.retire();
    a.retire();
    b.retire();
    expect(owned.dispose).toHaveBeenCalledTimes(1);
    expect(kept.dispose).not.toHaveBeenCalled();
    expect(dispose).toHaveBeenCalledTimes(1);
  });

  it('takes a reader as the assets port (a second adapter), disposed with the context unless the host keeps it', async () => {
    const dispose = vi.fn();
    const reader = { readText: vi.fn(async () => 'text'), readBytes: vi.fn(async () => new Uint8Array()) };
    const a = createSeqContext({ ports: { assets: () => ({ reader, dispose }) } });
    expect(await a.assets.readText('x', noSignal)).toBe('text');
    const b = createSeqContext({ ports: { assets: () => ({ reader, dispose, disposeWithViewer: false }) } });
    a.retire();
    b.retire();
    expect(dispose).toHaveBeenCalledTimes(1);
  });

  it('a factory that throws disposes the ports already made, last first', () => {
    const order: string[] = [];
    const assets = () => ({
      reader: { readText: async () => '', readBytes: async () => new Uint8Array() },
      dispose: () => order.push('assets'),
    });
    const text = () => ({ measure: () => 1, dispose: () => order.push('text') });
    const trackSizing = () => {
      throw new Error('no sizing');
    };
    expect(() => createSeqContext({ ports: { assets, textMetrics: text, trackSizing } })).toThrow('no sizing');
    expect(order).toEqual(['text', 'assets']);
  });

  it('names no structure port: structure syncing is a library over the viewer’s events, not a port', () => {
    // @ts-expect-error: no such port
    createSeqContext({ ports: { structure: () => ({ runtime: {} }) } }).retire();
    expect('structure' in createSeqContext()).toBe(false);
  });

  it('measures text through the port', () => {
    const measure = vi.fn((font: string, text: string) => text.length * 7);
    const ctx = createSeqContext({ ports: { textMetrics: () => ({ measure }) } });
    expect(ctx.text.measure('12px sans', 'abc')).toBe(21);
    expect(measure).toHaveBeenCalledWith('12px sans', 'abc');
  });
});

describe('layer types and layouts in the registry', () => {
  const twoLayouts = () => {
    const b = createSeqSpec({ title: 'two' });
    const p = b.data.sequence('p', { alphabet: 'protein', letters: 'MEEPQSDP' });
    const d = b.data.ranges('d', {
      target: p,
      rows: { start: new Int32Array([1]), end: new Int32Array([5]), id: ['a'], category: ['a'] },
    });
    b.views.view('main', (v) => {
      const s = v.section('protein', { of: p });
      s.track('letters').layer('letters', { type: 'letters' });
      s.track('ranges').layer('r', { type: 'ranges', data: d });
      v.section('text', { of: p, layout: 'text' }).track('letters').layer('letters', { type: 'letters' });
    });
    return b.build();
  };
  const codes = (issues: readonly { code: string }[]) => [...new Set(issues.map((i) => i.code))].sort();

  it('composeSeqContext draws what its registry lists, and says what it does not', async () => {
    const ctx = composeSeqContext({ registry: [{ kind: 'layer-type', type: LettersType }] });
    expect(Object.keys(ctx.types)).toEqual(['letters']);
    expect(ctx.layouts).toEqual({});
    const r = await ctx.renderSvg(twoLayouts(), { size: { width: 400, height: 200 } });
    expect(codes(r.issues)).toEqual(['seq.render.layer.type', 'seq.render.layout']);
    expect(r.lists.passes.data.glyphs.n + r.lists.passes.data.texts.n).toBeGreaterThan(0);
    const none = await composeSeqContext().renderSvg(twoLayouts(), { size: { width: 400, height: 200 } });
    expect(none.lists.passes.data.glyphs.n + none.lists.passes.data.texts.n).toBe(0);
  });

  it('createSeqContext lists the built-ins first: every layer, layout and picture drawn, nothing said', async () => {
    const ctx = createSeqContext();
    // the letters with molecules in the core letters' place (_spec/render-layer-types.md "Render", Layer types: letters)
    expect(ctx.types).toEqual({ ...BuiltInLayerTypes, letters: MoleculeLettersType });
    expect(ctx.layouts).toEqual(BuiltInLayouts);
    expect(ctx.pictures).toEqual(BuiltInNavigatorPictures);
    expect(BuiltInRenderRegistry.length).toBe(
      Object.keys(BuiltInLayerTypes).length +
        Object.keys(BuiltInLayouts).length +
        Object.keys(BuiltInNavigatorPictures).length,
    );
    const r = await ctx.renderSvg(twoLayouts(), { size: { width: 400, height: 200 } });
    expect(r.issues).toEqual([]);
  });

  it('the same type again is counted; another under one name is an error listing all, the context not made', () => {
    const letters = { kind: 'layer-type', type: MoleculeLettersType } as const;
    expect(Object.keys(createSeqContext({ registry: [letters, letters] }).types).length).toBe(
      Object.keys(BuiltInLayerTypes).length,
    );
    const mine = { ...LettersType };
    const text = { ...TextLayout };
    expect(() =>
      createSeqContext({
        registry: [
          { kind: 'layer-type', type: mine },
          { kind: 'layout', layout: text },
        ],
      }),
    ).toThrow(/layer types under one name: letters/);
    expect(() =>
      composeSeqContext({
        registry: [
          { kind: 'layout', layout: TextLayout },
          { kind: 'layout', layout: text },
        ],
      }),
    ).toThrow(/layouts under one name: text/);
    // a host's own type of a built-in's name: the base composition, which lists only it
    expect(composeSeqContext({ registry: [{ kind: 'layer-type', type: mine }] }).types.letters).toBe(mine);
  });
});
