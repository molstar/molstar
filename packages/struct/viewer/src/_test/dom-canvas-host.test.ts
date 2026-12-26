// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { DefaultAssetManager } from '@molstar/core/util/assets';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { Canvas3D, Canvas3DContext } from '@molstar/graphics/canvas3d/canvas3d';
import { DefaultCanvasEffects } from '@molstar/graphics/canvas3d/effects/default';
import { OcclusionProducer } from '@molstar/graphics/canvas3d/effects/occlusion';
import { OutlineProducer } from '@molstar/graphics/canvas3d/effects/outline';
import { DefaultPasses } from '@molstar/graphics/canvas3d/passes/default-passes';
import { PassRegistry, type PassSet } from '@molstar/graphics/canvas3d/passes/pass-set';
import { type CanvasEffect, EffectList } from '@molstar/graphics/canvas3d/effects/effect-list';
import { standInCanvasHost } from '@molstar/struct-plugin/testing-canvas';
import { DefaultStructViewerSpec, type DomCanvasOptions, domCanvasHost } from '../index.js';
import { CanvasCardModel } from '../views/looks/canvas-card-model.js';
import { hostCanvasHost } from '../host.js';
import { defaultPlugin, mountViewer } from './fixture.js';

// The page's canvas host (viewer › Ports › Canvas host): a canvas in its container while attached, its observers and
// listeners removed with it, and nothing left when creating fails half way; what it draws, the built-in effects and
// passes unless a host gives fewer. The graphics context and Canvas3D are stand-ins (jsdom has no WebGL); the
// ResizeObserver and the media query are stubs that count.

const observers: { observed: Element[]; disconnected: boolean; fire(): void }[] = [];
const queries: { listeners: Set<() => void> }[] = [];

function stubPage() {
  vi.stubGlobal(
    'ResizeObserver',
    class {
      readonly rec = { observed: [] as Element[], disconnected: false, fire: () => this.callback([], this) };
      constructor(readonly callback: (entries: unknown[], observer: unknown) => void) {
        observers.push(this.rec);
      }
      observe(el: Element) {
        this.rec.observed.push(el);
      }
      disconnect() {
        this.rec.disconnected = true;
      }
    },
  );
  vi.stubGlobal('matchMedia', () => {
    const q = { listeners: new Set<() => void>() };
    queries.push(q);
    return {
      matches: false,
      addEventListener: (_: string, l: () => void) => q.listeners.add(l),
      removeEventListener: (_: string, l: () => void) => q.listeners.delete(l),
    };
  });
}

function fakeContext() {
  return { pixelScale: 1, syncPixelScale: vi.fn(), dispose: vi.fn() } as unknown as Canvas3DContext & {
    dispose: ReturnType<typeof vi.fn>;
  };
}

afterEach(() => {
  observers.length = 0;
  queries.length = 0;
  document.body.innerHTML = '';
});

describe('domCanvasHost', () => {
  it('attaches a canvas filling its container, observed; disposing removes it, its observer and its listener', async () => {
    stubPage();
    const context = fakeContext();
    const c3d = { dispose: vi.fn(), handleResize: vi.fn(), tick: vi.fn() };
    const create = vi.spyOn(Canvas3DContext, 'create').mockResolvedValue(context);
    vi.spyOn(Canvas3D, 'create').mockReturnValue(c3d as unknown as Canvas3D);
    const container = document.createElement('div');
    document.body.append(container);
    // the device's backend and power preference, v5's caveat switch: what the context is made with
    const host = domCanvasHost(container, {
      backend: 'webgl1',
      powerPreference: 'low-power',
      failIfMajorPerformanceCaveat: true,
    });
    expect(host.kind).toBe('dom');
    const assets = new DefaultAssetManager();
    const made = await host.create({ assets });
    const [, reads, backends, attribs] = create.mock.calls[0];
    // what a background names is read by the plugin's manager, which judges it
    expect(reads).toBe(assets);
    // none given by the host nor by a plugin: both backends, lazy; WebGL asked for is WebGL alone
    expect(backends.map((b) => b.id)).toEqual(['webgl', 'webgl2']);
    expect(attribs).toMatchObject({ powerPreference: 'low-power', failIfMajorPerformanceCaveat: true });
    expect(container.querySelector('canvas')).toBeTruthy();
    expect(observers[0].observed).toEqual([container]);
    expect(queries.at(-1)!.listeners.size).toBe(1);
    made.dispose();
    expect(container.querySelector('canvas')).toBeNull();
    expect(observers[0].disconnected).toBe(true);
    expect(queries.every((q) => q.listeners.size === 0)).toBe(true);
    expect(c3d.dispose).toHaveBeenCalled();
    expect(context.dispose).toHaveBeenCalled();
  });

  it('a container with no position gets one while the canvas is there; one with no size is said, the page’s element named', async () => {
    stubPage();
    vi.spyOn(Canvas3DContext, 'create').mockImplementation(async () => fakeContext());
    vi.spyOn(Canvas3D, 'create').mockReturnValue({ dispose: vi.fn(), handleResize: vi.fn(), tick: vi.fn() } as never);
    const warn = vi.spyOn(console, 'warn').mockImplementation(() => {});
    const laidOut = vi.spyOn(Element.prototype, 'getClientRects').mockReturnValue([{}] as never);
    const box = vi
      .spyOn(Element.prototype, 'getBoundingClientRect')
      .mockReturnValue({ width: 400, height: 0 } as never);
    document.body.innerHTML =
      '<div id="mine" class="view"></div><div id="set" style="position: absolute"></div><div id="host"><div data-struct-viewer><div id="stage"></div></div></div>';
    const at = (id: string) => document.getElementById(id)!;
    const warned: string[] = [];
    const plain = await domCanvasHost(at('mine')).create({ warn: (message) => warned.push(message) });
    expect(at('mine').style.position).toBe('relative');
    expect(warn.mock.calls[0][0]).toContain('<div#mine.view> is 400 × 0 px');
    expect(warn.mock.calls[0][0]).toContain('height: 400px');
    // the same words to the plugin, for its issues
    expect(warned).toEqual([(warn.mock.calls[0][0] as string).replace('Struct*: ', '')]);
    plain.dispose();
    expect(at('mine').style.position).toBe('');
    // two in it for a moment (React's strict mode, a canvas replaced): the first gone, the second keeps its place
    const [first, second] = [await domCanvasHost(at('mine')).create(), await domCanvasHost(at('mine')).create()];
    first.dispose();
    expect(at('mine').style.position).toBe('relative');
    second.dispose();
    expect(at('mine').style.position).toBe('');
    warn.mockClear();
    const own = await domCanvasHost(at('set')).create();
    expect(at('set').style.position).toBe('absolute');
    own.dispose();
    expect(at('set').style.position).toBe('absolute');
    // the viewer's stage: the page's element is what has no height
    (await domCanvasHost(at('stage')).create()).dispose();
    expect(warn.mock.calls.at(-1)?.[0]).toContain('<div#host>');
    // with a size, and hidden: nothing said
    warn.mockClear();
    box.mockReturnValue({ width: 400, height: 300 } as never);
    (await domCanvasHost(at('mine')).create()).dispose();
    box.mockReturnValue({ width: 0, height: 0 } as never);
    laidOut.mockReturnValue([] as never);
    (await domCanvasHost(at('mine')).create()).dispose();
    expect(warn).not.toHaveBeenCalled();
  });

  it("a host's canvas: v5's default refuses a slow (software) context, its option allows it", async () => {
    stubPage();
    const create = vi.spyOn(Canvas3DContext, 'create').mockImplementation(async () => fakeContext());
    vi.spyOn(Canvas3D, 'create').mockReturnValue({ dispose: vi.fn(), handleResize: vi.fn(), tick: vi.fn() } as never);
    const container = document.createElement('div');
    document.body.append(container);
    // a host's canvas: v5's default refuses a slow (software) context, its option allows it
    (await hostCanvasHost({})(container, {}).create()).dispose();
    expect(create.mock.calls[0][3]).toMatchObject({ failIfMajorPerformanceCaveat: true });
    create.mockClear();
    (await hostCanvasHost({ allowMajorPerformanceCaveat: true })(container, {}).create()).dispose();
    expect(create.mock.calls[0][3]).toMatchObject({ failIfMajorPerformanceCaveat: false });
  });

  it('draws with what it is given, else what the plugin’s canvas gives (`create`), else neither effects nor passes', async () => {
    stubPage();
    const create = vi.spyOn(Canvas3DContext, 'create').mockImplementation(async () => fakeContext());
    const made = vi
      .spyOn(Canvas3D, 'create')
      .mockReturnValue({ dispose: vi.fn(), handleResize: vi.fn(), tick: vi.fn() } as never);
    const container = document.createElement('div');
    document.body.append(container);
    (await domCanvasHost(container).create()).dispose();
    expect(create.mock.calls[0][3]?.passes ?? {}).toEqual({});
    expect(made.mock.calls[0][3]?.effects ?? []).toEqual([]);
    // the plugin's: its parts, by its engine's lists
    const [effects, passes] = [new EffectList(), new PassRegistry()];
    (await hostCanvasHost({})(container, {}).create({ effects, passes })).dispose();
    expect(create.mock.calls[1][3]?.passes).toBe(passes);
    expect(made.mock.calls[1][3]?.effects).toBe(effects);
    // the host's own, over them: nothing added
    const own = { effects: [OutlineProducer], passes: {} };
    (await domCanvasHost(container, own).create({ effects, passes })).dispose();
    expect(create.mock.calls[2][3]?.passes).toEqual({});
    expect(made.mock.calls[2][3]?.effects).toEqual([OutlineProducer]);
  });

  it("draws a look's occlusion and outline: the canvas lists them, their values reach it", async () => {
    stubPage();
    // the canvas made is a stand-in composed as the host asks (its effects listed, its context's passes)
    let effects: Iterable<CanvasEffect> | EffectList | undefined;
    let passes: PassSet | PassRegistry | undefined;
    let canvas3d: Canvas3D | undefined;
    vi.spyOn(Canvas3DContext, 'create').mockImplementation(async (_c, _a, _b, attribs) => {
      passes = attribs?.passes as PassSet | PassRegistry;
      const { context } = standInCanvasHost([400, 300], { passes });
      return Object.assign(context, { pixelScale: 1, syncPixelScale: vi.fn() });
    });
    vi.spyOn(Canvas3D, 'create').mockImplementation((_c, _p, _a, options) => {
      effects = options?.effects as Iterable<CanvasEffect> | EffectList;
      const standIn = standInCanvasHost([400, 300], { effects, passes });
      canvas3d = Object.assign(standIn.canvas3d, { handleResize: vi.fn() });
      return canvas3d;
    });
    const container = document.createElement('div');
    document.body.append(container);
    const plugin = await defaultPlugin();
    try {
      await plugin.attachCanvas(domCanvasHost(container));
      await plugin.commands.run('canvas.set', { look: { occlusion: { on: true }, outline: { on: true } } });
      await plugin.settle();
      if (!canvas3d) throw new Error('no canvas made');
      expect(canvas3d.effects.has('occlusion')).toBe(true);
      expect(canvas3d.effects.has('outline')).toBe(true);
      expect(canvas3d.props.postprocessing.occlusion.name).toBe('on');
      expect(canvas3d.props.postprocessing.outline.name).toBe('on');
      expect(plugin.models.canvas.drawn.value?.effects).toEqual(expect.arrayContaining(['occlusion', 'outline']));
      expect(plugin.models.canvas.drawn.value?.passes).toContain('illumination');
    } finally {
      await plugin.dispose();
    }
  });

  it("what the canvas draws is the viewer spec's: an effect it leaves out is not drawn, its Settings row hidden", async () => {
    const plugin = await defaultPlugin();
    const effects = DefaultCanvasEffects.filter((e) => e !== OcclusionProducer);
    let given: DomCanvasOptions | undefined;
    // the page host's options as the viewer gives them: the device's and the spec's effects and passes
    const host = (_el: HTMLElement, o: DomCanvasOptions) => {
      given = o;
      return standInCanvasHost([400, 300], {
        effects: o.effects as Iterable<CanvasEffect>,
        passes: o.passes as PassSet,
      }).host;
    };
    const m = await mountViewer(
      plugin,
      { ...DefaultStructViewerSpec(), canvas: { effects, passes: DefaultPasses } },
      { canvasHost: host },
    );
    const card = new CanvasCardModel(plugin);
    try {
      await plugin.settle();
      expect(given?.effects).toBe(effects);
      expect(given?.passes).toBe(DefaultPasses);
      expect(plugin.models.canvas.drawn.value?.effects).not.toContain('occlusion');
      const parts = card.sections.flatMap((s) => s.forms.map((f) => f.id));
      expect(parts).not.toContain('occlusion');
      expect(parts).toContain('outline');
    } finally {
      card.dispose();
      await m.close();
      await plugin.dispose();
    }
    // the default spec leaves them out: the host composes the full sets (the spec's module loads no effect's code)
    expect(DefaultStructViewerSpec().canvas).toBeUndefined();
  });

  it('a context that cannot be made leaves no canvas', async () => {
    stubPage();
    vi.spyOn(Canvas3DContext, 'create').mockRejectedValue(new Error('no WebGL'));
    const container = document.createElement('div');
    await expect(domCanvasHost(container).create()).rejects.toThrow('no WebGL');
    expect(container.querySelector('canvas')).toBeNull();
    expect(observers).toHaveLength(0);
  });

  it('a Canvas3D that throws after the context is made disposes the context and removes the canvas', async () => {
    stubPage();
    const context = fakeContext();
    vi.spyOn(Canvas3DContext, 'create').mockResolvedValue(context);
    vi.spyOn(Canvas3D, 'create').mockImplementation(() => {
      throw new Error('no extension');
    });
    const container = document.createElement('div');
    await expect(domCanvasHost(container).create()).rejects.toThrow('no extension');
    expect(context.dispose).toHaveBeenCalled();
    expect(container.querySelector('canvas')).toBeNull();
    expect(observers).toHaveLength(0);
    expect(queries).toHaveLength(0);
  });

  it('a resize draws in its own callback; a size the canvas has sets nothing (sizing clears a canvas)', async () => {
    stubPage();
    const context = fakeContext();
    const c3d = { dispose: vi.fn(), handleResize: vi.fn(), tick: vi.fn() };
    vi.spyOn(Canvas3DContext, 'create').mockResolvedValue(context);
    vi.spyOn(Canvas3D, 'create').mockReturnValue(c3d as unknown as Canvas3D);
    const container = document.createElement('div');
    let w = 400;
    let h = 300;
    Object.defineProperty(container, 'offsetWidth', { get: () => Math.round(w) });
    Object.defineProperty(container, 'offsetHeight', { get: () => Math.round(h) });
    container.getBoundingClientRect = () => ({ width: w, height: h }) as DOMRect;
    document.body.append(container);
    const made = await domCanvasHost(container).create();
    const canvas = container.querySelector('canvas')!;
    const widths: number[] = [];
    const width = Object.getOwnPropertyDescriptor(HTMLCanvasElement.prototype, 'width')!;
    Object.defineProperty(canvas, 'width', {
      get: () => width.get!.call(canvas),
      set: (v: number) => {
        widths.push(v);
        width.set!.call(canvas, v);
      },
    });
    // the first size (made at create) draws nothing: the plugin has not said what yet; the same size again touches nothing
    expect(c3d.handleResize).toHaveBeenCalledTimes(1);
    expect(c3d.tick).not.toHaveBeenCalled();
    observers[0].fire();
    observers[0].fire();
    expect(widths).toEqual([]);
    expect(c3d.handleResize).toHaveBeenCalledTimes(1);
    expect(context.syncPixelScale).toHaveBeenCalledTimes(1);
    // a new size: sized and drawn in the callback, once, in that order
    w = 420;
    const order: string[] = [];
    c3d.handleResize.mockImplementation(() => order.push(`resize@${canvas.width}`));
    c3d.tick.mockImplementation(() => order.push('draw'));
    observers[0].fire();
    expect(order).toEqual(['resize@420', 'draw']);
    expect(widths).toEqual([420]);
    // a hidden container (0 × 0): nothing sized or drawn, the last size kept; shown again at the same size: nothing
    const before = c3d.handleResize.mock.calls.length;
    w = 0;
    h = 0;
    observers[0].fire();
    expect(c3d.handleResize.mock.calls.length).toBe(before);
    expect(canvas.width).toBe(420);
    w = 420;
    h = 300;
    observers[0].fire();
    expect(c3d.handleResize.mock.calls.length).toBe(before);
    // a fractional change that moves the device pixels (the integer offset size is the same) is not skipped
    vi.stubGlobal('devicePixelRatio', 2);
    observers[0].fire();
    const atTwo = c3d.handleResize.mock.calls.length;
    expect(atTwo).toBe(before + 1);
    w = 420.3;
    expect(container.offsetWidth).toBe(420);
    observers[0].fire();
    expect(c3d.handleResize.mock.calls.length).toBe(atTwo + 1);
    made.dispose();
  });
});
