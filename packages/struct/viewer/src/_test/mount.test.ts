// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { Subject } from '@molstar/core/reactive';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import type { StructPlugin, StructPluginInternals } from '@molstar/struct-plugin';
import { Measurement, Tools } from '@molstar/struct-plugin/default';
import { toLoci } from '@molstar/struct-plugin/loci';
import { MolViewSpec, mvs } from '@molstar/struct-plugin/mvs';
import { standInCanvasHost } from '@molstar/struct-plugin/testing-canvas';
import * as dom from '../dom-canvas-host.js';
import {
  type CreateMountOptions,
  createMount,
  createMVSBuilder,
  type MountedElement,
  type PickedEvent,
  type PickEvent,
  type View,
} from '../mount.js';

// A scene in a page (viewer › Hosts › A scene in a page): one call, the whole scene again, the page's own clicks, what
// is said and where. The graphics are stand-ins (jsdom has none).

const Cif = readFileSync(resolve(process.cwd(), 'data/examples/1crn.cif'), 'utf8');
const Here = `data:text/plain;base64,${Buffer.from(Cif).toString('base64')}`;
const Said = Symbol.for('molstar.guide-said');

let el: HTMLElement;
let makes: (() => void)[];
let made: number;
const views: View[] = [];
let warn: ReturnType<typeof vi.spyOn>;
beforeEach(() => {
  document.body.innerHTML = '<div id="view"></div>';
  el = document.getElementById('view')!;
  makes = [];
  made = 0;
  delete (globalThis as Record<symbol, unknown>)[Said];
  vi.spyOn(dom.domCanvasHost, 'request').mockImplementation(() => {});
  warn = vi.spyOn(console, 'warn').mockImplementation(() => {});
});
afterEach(async () => {
  for (const v of views.splice(0)) await v.dispose();
  vi.unstubAllGlobals();
});

const mountIt = createMount([MolViewSpec], {
  canvasHost: () => {
    const { host } = standInCanvasHost();
    return { ...host, create: async (o?: never) => (made++, makes.shift()?.(), host.create(o)) };
  },
});
const mount: typeof mountIt = (...args) => {
  const v = mountIt(...args);
  views.push(v);
  return v;
};

/** A structure from `url`, its cartoon in `color`. */
function scene(color = 'orange', url = Here) {
  const b = createMVSBuilder();
  const s = b.download({ url }).parse({ format: 'mmcif' }).modelStructure();
  s.component({ selector: 'polymer' })
    .representation({ type: 'cartoon' })
    .color({ color: color as never });
  return b;
}
const pluginOf = async (v: View) => (await v.plugin) as StructPlugin & StructPluginInternals;
const roots = (p: StructPlugin) => p.models.scene.roots.value.map((n) => n.id);

/** A click or a hover of a residue's CA, as the canvas's; none: of nothing. */
async function pick(p: StructPluginInternals, gesture: 'click' | 'hover', residue?: number, modifiers = {}) {
  const loci =
    residue === undefined
      ? { kind: 'empty-loci' }
      : toLoci(p, p.targets.resolve(p.targets.place({ residue, atom: 'CA' }))).get(roots(p)[0]);
  const none = { shift: false, alt: false, control: false, meta: false };
  p.host.engine.behaviors.interaction[gesture].next({
    current: { loci },
    buttons: 0,
    button: 0,
    modifiers: { ...none, ...modifiers },
  } as never);
  await p.settle();
}

describe('mount', () => {
  it('shows a scene, writes the next one over it, leaves nothing', async () => {
    const v = mount('#view', scene());
    expect(await v.ready).toEqual({ ok: true, issues: [] });
    const p = await pluginOf(v);
    const [structure] = roots(p);
    expect(await v.describe()).toMatch(/^structure: .*\n( {2}.*\n?)+$/);
    // the same scene built again is no change, whenever it was built
    const steps = p.models.history.steps.value.length;
    expect(await v.update(scene())).toEqual({ ok: true, issues: [] });
    expect(p.models.history.steps.value.length).toBe(steps);
    expect(await v.update(scene('blue'))).toEqual({ ok: true, issues: [] });
    expect(roots(p)).toEqual([structure]);
    // what the page says is no step
    await v.update(scene('green'));
    expect(p.models.history.steps.value).toEqual([]);
    expect(await p.commands.run('history.undo')).toMatchObject({ ok: false, message: 'Nothing to undo' });
    expect(roots(p)).toEqual([structure]);
    expect(el.querySelector('canvas')?.getAttribute('role') ?? 'img').toBe('img');
    await Promise.all([v.dispose(), v.dispose()]);
    expect(el.childElementCount).toBe(0);
    expect((el as MountedElement).molstar).toBeUndefined();
    expect(warn).not.toHaveBeenCalled();
    expect(await v.update(scene())).toMatchObject({ ok: false, issues: [{ code: 'struct.mount.disposed' }] });
  }, 30_000);

  it('the first picture is seen whole: its canvas is hidden until the scene is shown, and the loading line ends with it', async () => {
    let answer = () => {};
    const waits = new Promise<void>((r) => (answer = r));
    const fetchIt = vi.fn(async () => {
      await waits;
      return new Response(Cif);
    });
    vi.stubGlobal('fetch', fetchIt);
    makes.push(() => el.append(document.createElement('canvas')));
    const v = mount(el, scene('red', 'https://files.example/1crn.cif'), { readAs: 'host' });
    await vi.waitFor(() => expect(el.querySelector('[role=status]')?.textContent).toBe('Loading…'), 10_000);
    const canvas = await vi.waitFor(() => {
      const c = el.querySelector('canvas');
      if (c?.style.opacity !== '0') throw new Error('Not hidden');
      return c;
    }, 10_000);
    answer();
    await v.ready;
    expect(canvas.style.opacity).toBe('');
    expect(el.querySelector('[role=status]')).toBeNull();
    // the next scene goes on over it
    await v.update(scene('blue'));
    expect(canvas.style.opacity).toBe('');
  }, 30_000);

  it('a scene that does not end is seen as far as it is', async () => {
    const slow = {
      ...MolViewSpec,
      open: (host: Parameters<typeof MolViewSpec.open>[0]) => {
        const all = MolViewSpec.open(host);
        const show: typeof all.show = async (...said) => (await all.show(...said), new Promise(() => {}));
        return { show };
      },
    };
    const mountSlow = createMount([slow], {
      canvasHost: () => {
        const { host } = standInCanvasHost();
        return { ...host, create: async () => (el.append(document.createElement('canvas')), host.create()) };
      },
    });
    const v = mountSlow(el, scene('red'));
    views.push(v);
    const p = await pluginOf(v);
    const opacity = () => el.querySelector('canvas')!.style.opacity;
    await vi.waitFor(() => expect(opacity()).toBe('0'), 10_000);
    await vi.waitFor(() => expect(roots(p)).toHaveLength(1), 10_000);
    expect(opacity()).toBe('0');
    await vi.waitFor(() => expect(opacity()).toBe(''), 10_000);
    expect(el.querySelector('[role=status]')?.textContent).toBe('Loading…');
  }, 30_000);

  /** An element of a size, as a page's (jsdom lays nothing out): a frame is waited for in no other. */
  const giveSize = () => {
    for (const k of ['clientWidth', 'clientHeight']) Object.defineProperty(el, k, { value: 400, configurable: true });
  };

  it('`ready` comes with the first frame of the scene, not with the last of an image refined over many', async () => {
    giveSize();
    const didDraw = new Subject<number>();
    let isDone = false;
    const refines = createMount([MolViewSpec], {
      canvasHost: () => {
        const { host, canvas3d } = standInCanvasHost();
        Object.defineProperty(canvas3d, 'isIdle', { get: () => isDone });
        Object.assign(canvas3d, { didDraw });
        return host;
      },
    });
    const frames = setInterval(() => didDraw.next(0), 50);
    const v = refines(el, scene('red'));
    views.push(v);
    const p = await pluginOf(v);
    await vi.waitFor(() => expect(roots(p)).toHaveLength(1), 10_000);
    const start = performance.now();
    await v.ready;
    clearInterval(frames);
    isDone = true;
    // (3 s is the limit)
    expect(performance.now() - start).toBeLessThan(2500);
  }, 30_000);

  /** Mounts with a canvas that says it has work until `state.isIdle`, and never tells of a frame. */
  const waitsFor = (state: { isIdle: boolean }) =>
    createMount([MolViewSpec], {
      canvasHost: () => {
        const { host, canvas3d } = standInCanvasHost();
        Object.defineProperty(canvas3d, 'isIdle', { get: () => state.isIdle });
        Object.assign(canvas3d, { didDraw: new Subject<number>() });
        return { ...host, create: async () => (el.append(document.createElement('canvas')), host.create()) };
      },
    });

  it('a canvas that goes idle has drawn the scene: no other frame is waited for', async () => {
    giveSize();
    const state = { isIdle: false };
    const v = waitsFor(state)(el, scene('red'));
    views.push(v);
    const p = await pluginOf(v);
    await vi.waitFor(() => expect(roots(p)).toHaveLength(1), 10_000);
    await new Promise((r) => setTimeout(r, 200));
    state.isIdle = true;
    const start = performance.now();
    await v.ready;
    expect(performance.now() - start).toBeLessThan(1000);
  }, 30_000);

  it('a view disposed while it waits for its frame shows nothing of the next one in the element', async () => {
    giveSize();
    const v = waitsFor({ isIdle: false })(el, scene('red'));
    const p = await pluginOf(v);
    await vi.waitFor(() => expect(roots(p)).toHaveLength(1), 10_000);
    const update = v.update(scene('red'));
    await new Promise((r) => setTimeout(r, 200));
    await v.dispose();
    el.replaceChildren();
    const next = el.appendChild(document.createElement('canvas'));
    next.style.opacity = '0';
    const start = performance.now();
    expect(await update).toMatchObject({ ok: false, issues: [{ code: 'struct.mount.disposed' }] });
    expect(performance.now() - start).toBeLessThan(1000);
    expect(next.style.opacity).toBe('0');
  }, 30_000);

  it('an undo takes back what a person did, never what the page said since; a redo likewise', async () => {
    const v = mount(el, scene('red'));
    await v.ready;
    const p = (await v.plugin)!;
    const person = (id: string, args: object = {}) =>
      (p.commands.run as (id: string, args: object, options: object) => Promise<{ ok: boolean }>)(id, args, {
        origin: 'person',
      });
    const colors = () =>
      JSON.stringify(
        [...(p as StructPluginInternals).host.engine.state.data.cells.values()]
          .filter((c) => c.transform.transformer.id.endsWith('structure-representation-3d'))
          .map((c) => c.transform.params),
      );
    const has = async (label: string) => (await v.describe()).includes(label);
    await v.update(scene('blue'));
    expect(await person('component.add', { target: { select: { address: 'A:5' } }, label: 'MINE' })).toMatchObject({
      ok: true,
    });
    await v.update(scene('green'));
    const said = colors();
    expect(await has('MINE')).toBe(true);
    await person('history.undo');
    await expect.poll(async () => [await has('MINE'), colors()]).toEqual([false, said]);
    // across the page's update too
    await person('history.redo');
    await expect.poll(async () => [await has('MINE'), colors()]).toEqual([true, said]);
    await person('history.undo');
    await expect.poll(async () => [await has('MINE'), colors()]).toEqual([false, said]);
    // nothing of a person's is left to take back: what the page says stands
    await person('history.undo');
    await expect.poll(colors).toBe(said);
    // with no update after it, a redo brings it back
    await person('component.add', { target: { select: { address: 'A:6' } }, label: 'AGAIN' });
    await person('history.undo');
    await expect.poll(() => has('AGAIN')).toBe(false);
    await expect.poll(() => p.models.history.canRedo.value).toBe(true);
    await person('history.redo');
    await expect.poll(() => has('AGAIN')).toBe(true);
    expect(colors()).toBe(said);
    await v.dispose();
  }, 60_000);

  it('draws nothing between an undo and the page’s scene written over it', async () => {
    const v = mount(el, scene('red'));
    await v.ready;
    const p = (await v.plugin)! as StructPluginInternals;
    const holds: Promise<unknown>[] = [];
    const hold = vi.fn((until: Promise<unknown>) => void holds.push(until));
    Object.assign(p.host.engine.canvas3d!, { holdFrames: hold });
    await p.commands.run('component.add', { target: { select: { address: 'A:5' } }, label: 'MINE' } as never, {
      origin: 'person',
    });
    const presses = [p.commands.run('history.undo'), p.commands.run('history.redo'), p.commands.run('history.undo')];
    expect((await Promise.all(presses)).map((r) => r.ok)).toEqual([true, true, true]);
    expect(hold).toHaveBeenCalled();
    await Promise.all(holds);
    expect(await v.describe()).not.toContain('MINE');
    await v.dispose();
  }, 60_000);

  it('a feature by its name, or one that is not there, is refused with what to write', () => {
    expect(() => createMount([MolViewSpec], { features: ['Move'] as never })).toThrow(
      /'Move' is a name.*features: \[Move\].*struct-plugin\/default/,
    );
    expect(() => createMount([MolViewSpec], { features: [undefined] as never })).toThrow(/undefined: is its import/);
  });

  const all = () => import('@molstar/struct-plugin/default');
  it.each([
    ['said', () => [Tools, Measurement]],
    ['in lists', () => [[Tools, [Measurement]]]],
    ['to come, one by one', () => [Promise.resolve(Tools), all().then((f) => f.Measurement)]],
    ['to come, all at once', () => all().then((f) => [f.Tools, f.Measurement])],
  ] as [string, () => CreateMountOptions['features']][])(
    'has the commands of the features a page asks for: %s',
    async (_, features) => {
      const more = createMount([MolViewSpec], {
        features: features(),
        canvasHost: () => standInCanvasHost().host as never,
      });
      const v = more(el, scene());
      views.push(v);
      await v.ready;
      expect((await v.plugin)!.commands.commands.value.some((c) => c.id === 'measurement.add-dihedral')).toBe(true);
    },
    60_000,
  );

  it('the whole module as a feature is refused, at the call or, still to come, by `ready`', async () => {
    const line = /const \{ Tools \} =|import \{ Tools \}/;
    const module = await all();
    expect(() => createMount([MolViewSpec], { features: [module] as never })).toThrow(line);
    expect(() => createMount([MolViewSpec], { features: (() => all()) as never })).toThrow(line);
    const v = createMount([MolViewSpec], {
      features: [all()] as never,
      canvasHost: () => standInCanvasHost().host as never,
    })(el, scene());
    views.push(v);
    const { ok, issues } = await v.ready;
    expect(ok).toBe(false);
    expect(issues[0].message).toMatch(line);
  }, 60_000);

  it('what a mount is made of is checked, with the line to write', () => {
    for (const specs of [MolViewSpec, ['Parts'], undefined, [undefined], []])
      expect(() => createMount(specs as never)).toThrow('createMount([MolViewSpec]');
    expect(() => createMount([MolViewSpec], [Tools] as never)).toThrow('{ features: [');
    expect(() => createMount([MolViewSpec], { feature: [Tools] } as never)).toThrow('features');
  });

  it('describes what a person did since, and what is hidden', async () => {
    const v = mount(el, scene());
    await v.ready;
    const p = (await v.plugin)!;
    const [structure] = roots(p);
    const matrix = [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 9, 0, 0, 1];
    await p.commands.run('structure.transform', { structure, matrix: matrix as never });
    await p.commands.run('contents.set-visibility', { structure, target: 'polymer', visible: false });
    const text = await v.describe();
    expect(text).toMatch(/^structure: .*; moved by a person since/m);
    expect(text).toMatch(/^ {2}hidden: \S/m);
    await v.dispose();
  }, 60_000);

  it('is described in the order it is said, however it came to be', async () => {
    const of = (...types: string[]) => {
      const b = createMVSBuilder();
      const m = b.download({ url: Here }).parse({ format: 'mmcif' }).modelStructure();
      for (const type of types) {
        const [selector, kind] = type.split(':');
        m.component({ selector: selector as never }).representation({ type: kind as never });
      }
      return b;
    };
    const all = ['polymer:cartoon', 'protein:spacefill', 'all:line'];
    const fresh = mount(el, of(...all));
    await fresh.ready;
    const text = await fresh.describe();
    await fresh.dispose();
    const v = mount(el, of(all[2]));
    await v.ready;
    await v.update(of(all[1], all[2]));
    await v.update(of(...all));
    expect(await v.describe()).toBe(text);
    await v.update(of(...[...all].reverse()));
    expect((await v.describe()).split('\n')).not.toEqual(text.split('\n'));
  }, 30_000);

  it('a background a person set stays theirs until the page says another, or says all of it afresh', async () => {
    const on = (color: string) => {
      const b = scene();
      b.canvas({ background_color: color as never });
      return b;
    };
    const v = mount(el, on('white'));
    await v.ready;
    const p = await pluginOf(v);
    const drawn = () => p.host.engine.canvas3d!.props.renderer.backgroundColor;
    const theirs = async () => {
      const look = { background: { color: 0x336699 } };
      await p.commands.run('canvas.set', { look }, { origin: 'person' });
      expect(drawn()).toBe(0x336699);
    };
    await theirs();
    await v.update(on('white'));
    expect(drawn()).toBe(0x336699);
    await v.update(on('black'));
    expect(drawn()).toBe(0);
    await theirs();
    await v.update(createMVSBuilder());
    await v.update(on('black'));
    expect(drawn()).toBe(0);
  }, 30_000);

  it('mounted, disposed and mounted again in one go makes one plugin; of three updates the last wins', async () => {
    const first = mount(el, scene());
    void first.dispose();
    expect(await first.ready).toMatchObject({ ok: false });
    expect(await first.plugin).toBeUndefined();
    const v = mount(el, scene());
    const rest = [v.update(scene('blue')), v.update(scene('red'))];
    expect((await v.ready).ok).toBe(true);
    expect((await Promise.all(rest)).every((r) => r.ok)).toBe(true);
    expect(made).toBe(1);
    const p = await pluginOf(v);
    expect(JSON.stringify(p.host.engine.state.data.getSnapshot())).toContain(`${0xff0000}`);
  }, 30_000);

  it('nothing is made until there is a scene', async () => {
    const v = mount(el);
    await new Promise((r) => setTimeout(r, 10));
    expect(made).toBe(0);
    expect(await v.describe()).toBe('Nothing is shown yet');
    expect((await v.update(scene())).ok).toBe(true);
    expect((await v.ready).ok).toBe(true);
  }, 30_000);

  it('gives an element with no height one, and takes it back', async () => {
    Object.defineProperty(el, 'offsetWidth', { value: 400 });
    const v = mount(el, scene());
    await v.ready;
    expect(el.style.height).toBe('320px');
    await v.dispose();
    expect(el.style.height).toBe('');
  }, 30_000);
});

describe('the element', () => {
  /** As a browser lays it out: `given` the height it has as if it were empty, its padding in it. */
  function laidOut(given: number, padding = 0) {
    let isThere = true;
    Object.defineProperty(el, 'offsetWidth', { get: () => (isThere ? 400 : 0) });
    // (its text, its border)
    Object.defineProperty(el, 'offsetHeight', { get: () => (isThere ? given + 20 : 0) });
    Object.defineProperty(el, 'clientHeight', {
      get: () => (!isThere ? 0 : el.style.height ? 320 : el.style.contain === 'size' ? given : given + 18),
    });
    el.style.padding = `${padding / 2}px 0px`;
    return { show: (v: boolean) => (isThere = v) };
  }

  it('one whose height is only its text, border or padding gets one; one that gives its own keeps it', async () => {
    for (const [given, padding, height] of [
      [0, 0, '320px'],
      [16, 16, '320px'],
      [50, 0, ''],
      [450, 450, ''],
    ] as const) {
      document.body.innerHTML = '<div id="view">Loading the picture…</div>';
      el = document.getElementById('view')!;
      laidOut(given, padding);
      const v = mount(el, scene());
      await v.ready;
      expect([given, el.style.height, el.style.contain]).toEqual([given, height, '']);
      await v.dispose();
      expect(el.style.height).toBe('');
    }
  }, 30_000);

  it('one hidden, or not in the page yet, gets its height as it is there', async () => {
    const seen: (() => void)[] = [];
    vi.stubGlobal(
      'ResizeObserver',
      class {
        constructor(fn: () => void) {
          seen.push(fn);
        }
        observe() {}
        disconnect() {}
      },
    );
    const { show } = laidOut(0);
    show(false);
    const v = mount(el, scene());
    await v.ready;
    expect(el.style.height).toBe('');
    show(true);
    for (const fn of seen) fn();
    expect(el.style.height).toBe('320px');
    await v.dispose();
    expect(el.style.height).toBe('');
  }, 30_000);
});

describe('what is wrong', () => {
  it('a wrong shape throws at once, with what to write', () => {
    const code = (fn: () => unknown) => {
      try {
        fn();
      } catch (e) {
        return `${(e as { code: string }).code}: ${(e as Error).message}`;
      }
      return undefined;
    };
    expect(code(() => mountIt('nowhere', scene()))).toMatch(/^struct\.mount\.no-element: .*"nowhere"/);
    expect(code(() => mountIt(el, { structure: '1cbs' } as never))).toMatch(
      /not-a-scene: \{ structure \}.*createMVSBuilder/,
    );
    expect(code(() => mountIt(el, '1cbs'))).toMatch(/not-a-scene: 1cbs is no scene/);
    expect(code(() => mountIt(el, { readAs: 'host' } as never))).toMatch(
      /not-a-scene: The scene comes before the options/,
    );
    expect(code(() => mountIt(el, scene(), { readas: 'host' } as never))).toMatch(/did you mean 'readAs'/);
    expect((el as MountedElement).molstar).toBeUndefined();
    // what stands in the options' place is never told by its shape: a scene there is no scene, and no options
    const list = /not-a-scene: .*mount\(element, \[a, b\], options\)/;
    expect(code(() => mountIt(el, scene(), scene() as never))).toMatch(list);
    expect(code(() => mountIt(el, scene(), [scene()] as never))).toMatch(list);
    expect(code(() => mountIt(el, [scene(), { readAs: 'host' }] as never))).toMatch(/not-a-scene: \{ readAs \} is no/);
    expect(code(() => mountIt(el, [scene(), scene()]))).toMatch(/not-a-scene: .*one scene/);
    expect(code(() => mountIt(el, {} as never))).toMatch(/not-a-scene: .*is no scene\. Write/);
    // no element: what is there instead
    expect(code(() => mountIt({ current: el } as never, scene()))).toMatch(/no-element: .*ref\.current/);
    expect(code(() => mountIt(null as never, scene()))).toMatch(/no-element: The element is not there yet/);
    expect(code(() => mountIt(document.createElement('canvas'), scene()))).toMatch(/no-element: A <canvas>.*<div>/);
    const v = mount(el);
    const wide = code(() => v.update(scene(), { readAs: 'host' }));
    expect(wide).toMatch(/reads-widened: .*mount\(element, scene, \{ readAs: 'host' \}\)/);
    expect(code(() => v.update(scene(), scene() as never))).toMatch(/not-a-scene: .*view\.update\(\[a, b\], options\)/);
    expect(code(() => v.update(scene(), { readas: 'file' } as never))).toMatch(/did you mean 'readAs'/);
    expect(code(() => mountIt(el, scene()))).toMatch(/taken: .*view\.update/);
    expect(code(() => v.on('select' as never, () => {}))).toMatch(/no-event/);
  });

  it('what fails is a value: said in the element with Retry while nothing is shown, once in the console', async () => {
    const v = mount(el, scene('orange', 'ftp://nowhere/x.cif'));
    const r = await v.ready;
    expect(r).toMatchObject({ ok: false, issues: [{ code: 'struct.mvs.node-failed' }] });
    expect(el.querySelector('[role="alert"]')?.textContent).toContain('ftp:');
    expect(warn).toHaveBeenCalledTimes(1);
    expect(warn.mock.calls[0][0]).toMatch(/^\[molstar\] .*\n.*guide: true/);
    await v.update(scene('blue', 'ftp://nowhere/y.cif'));
    expect(warn).toHaveBeenCalledTimes(1);
    expect((await v.update(scene())).ok).toBe(true);
    expect(el.querySelector('[role="alert"]')).toBeNull();
    // with something shown, what is missing is the page's to say
    const both = scene();
    both.download({ url: 'ftp://nowhere/x.cif' }).parse({ format: 'mmcif' }).modelStructure();
    expect(await v.update(both)).toMatchObject({ ok: false, issues: [{}] });
    expect(el.querySelector('[role="alert"]')).toBeNull();
    expect(await v.describe()).toMatch(/\nproblem: .*ftp:/);
  }, 30_000);

  it('Retry reads again what failed, and its message goes', async () => {
    let isUp = false;
    vi.stubGlobal(
      'fetch',
      vi.fn(async () => (isUp ? new Response(Cif, { status: 200 }) : new Response('', { status: 503 }))),
    );
    const v = mount(el, scene('orange', './my.cif'));
    const r = await v.ready;
    expect(r.ok).toBe(false);
    expect(r.issues[0].hint).toBeUndefined();
    isUp = true;
    el.querySelector<HTMLButtonElement>('[role="alert"] button')!.click();
    const p = await pluginOf(v);
    await vi.waitFor(() => expect(p.models.scene.roots.value[0]?.state).toBe('ok'));
    await vi.waitFor(() => expect(el.querySelector('[role="alert"]')).toBeNull());
  }, 30_000);

  it('`guide` says each problem once, or none; a visitor’s address none', async () => {
    const bad = () => scene('orange', 'ftp://nowhere/x.cif');
    const v = mount(el, bad(), { guide: true });
    await v.ready;
    await v.update(bad());
    await v.update(scene('orange', 'ftp://nowhere/y.cif'));
    expect(warn).toHaveBeenCalledTimes(2);
    await v.dispose();
    for (const options of [{ guide: false }, { origin: 'url' }] as const) {
      const quiet = mount(el, bad(), options);
      expect((await quiet.ready).ok).toBe(false);
      await quiet.dispose();
    }
    expect(warn).toHaveBeenCalledTimes(2);
  }, 30_000);

  it('what stands in for the picture lies over its canvas, so Retry can be pressed', async () => {
    const v = mount(el, scene('orange', 'ftp://nowhere/x.cif'));
    await v.ready;
    const { style } = el.querySelector<HTMLElement>('[role="alert"]')!;
    expect([style.position, style.zIndex]).toEqual(['relative', '1']);
  }, 30_000);

  it('a load that takes long says so once, however many updates wait for it', async () => {
    let answer!: () => void;
    const up = new Promise<void>((r) => (answer = r));
    vi.stubGlobal(
      'fetch',
      vi.fn(async () => (await up, new Response(Cif, { status: 200 }))),
    );
    const v = mount(el, scene('orange', './slow.cif'));
    const all = ['red', 'blue', 'green', 'gold', 'pink'].map((c) => v.update(scene(c, './slow.cif')));
    await vi.waitFor(() => expect(el.querySelector('[role="status"]')).not.toBeNull());
    await new Promise((r) => setTimeout(r, 50));
    expect(el.querySelectorAll('[role="status"]')).toHaveLength(1);
    answer();
    expect((await Promise.all(all)).every((r) => r.ok)).toBe(true);
    expect(el.querySelector('[role="status"]')).toBeNull();
  }, 30_000);

  it('a document that is not valid says what and where, a missing file its address; one line in the console', async () => {
    const error = vi.spyOn(console, 'error').mockImplementation(() => {});
    const bad = {
      root: {
        kind: 'root',
        children: [
          { kind: 'download', params: { url: Here }, children: [{ kind: 'parse', params: { format: 'cif' } }] },
        ],
      },
    };
    const v = mount(el, bad as never);
    const [invalid] = (await v.ready).issues;
    expect(invalid.code).toBe('struct.mvs.invalid');
    expect(invalid.message).toMatch(/download › parse.*'cif'.*'mmcif'/);
    expect(warn).toHaveBeenCalledTimes(1);
    vi.stubGlobal(
      'fetch',
      vi.fn(async () => new Response('', { status: 404 })),
    );
    const { issues } = await v.update(scene('orange', 'https://files.test/nope.cif?key=abc'));
    expect(issues).toHaveLength(1);
    expect(issues[0].message).toMatch(/https:\/\/files\.test\/nope\.cif.*404/);
    expect(issues[0].message).not.toContain('abc');
    expect(warn).toHaveBeenCalledTimes(1);
    expect(error).not.toHaveBeenCalled();
  }, 30_000);

  it('no canvas: an issue, and the scene is there', async () => {
    makes.push(() => {
      throw new Error('WebGL is off');
    });
    const v = mount(el, scene());
    const r = await v.ready;
    expect(r.ok).toBe(false);
    expect(r.issues[0].message).toContain('WebGL is off');
    expect(el.querySelectorAll('[role="alert"]').length).toBe(1);
    expect(roots(await pluginOf(v)).length).toBe(1);
  }, 30_000);

  it('a story is an issue that says how it is shown', async () => {
    const one = scene().getSnapshot({ title: 'one', key: 'one', linger_duration_ms: 1000 });
    const story = { kind: 'multiple' as const, snapshots: [one, one], metadata: scene().getState().metadata };
    const r = await mount(el, story).ready;
    expect(r).toMatchObject({ ok: false, issues: [{ code: 'struct.mvs.document-story' }] });
    expect(r.issues[0].hint).toMatch(/snapshots\[0\].*data\.load-mvs/);
    const [v] = views;
    expect((await v.update({ ...story, snapshots: [one] })).issues[0].message).toContain('of one scene');
    expect((await v.update({ ...story, snapshots: [] })).issues[0].message).toContain(
      'no scene in it. A scene has a `root`',
    );
  }, 30_000);
});

describe('selectors', () => {
  const asked = (selector: unknown, color?: unknown) => {
    const b = createMVSBuilder();
    const s = b.download({ url: Here }).parse({ format: 'mmcif' }).modelStructure();
    s.component({ selector: 'polymer' }).representation({ type: 'cartoon' });
    const r = s.component({ selector: selector as never }).representation({ type: 'ball_and_stick' });
    if (color) r.color({ color: 'red', selector: color as never });
    return b;
  };
  const atoms = async (v: View) =>
    [...(await pluginOf(v)).host.engine.state.data.cells.values()]
      .filter((c) => c.transform.transformer.id.endsWith('structure-component'))
      .map((c) => (c.obj?.data as { elementCount: number } | undefined)?.elementCount);

  it('a field that there is not selects nothing, never everything, and the issue has the right one', async () => {
    const v = mount(el, asked({ chain: 'A', residue: 5, atom: 'CA', structure: '1CRN' }));
    const r = await v.ready;
    expect(r).toMatchObject({ ok: false, issues: [{ code: 'struct.mvs.selector-field' }] });
    expect(r.issues).toHaveLength(1);
    expect(r.issues[0].message).toContain("write { auth_asym_id: 'A', auth_seq_id: 5, label_atom_id: 'CA' }");
    expect(r.issues[0].hint).toContain('e.component');
    expect((await atoms(v)).at(-1)).toBe(0);
    // the known ones beside it do not count alone; of a list the others do
    const near = await v.update(asked([{ auth_seq_id: 5, label_asym_idd: 'A' }, { auth_seq_id: 6 }]));
    expect(near.issues[0].message).toContain("label_asym_id: 'A'");
    expect((await atoms(v)).at(-1)).toBeLessThan(20);
    expect(await v.update(asked({ auth_seq_id: 5, label_atom_id: 'CA' }))).toEqual({ ok: true, issues: [] });
    expect((await atoms(v)).at(-1)).toBe(1);
    // one like none is to take out, a name of the language too
    const extra = await v.update(asked({ auth_asym_id: 'A', constructor: 'x' }));
    expect(extra.issues[0].message).toContain("take out 'constructor': write { auth_asym_id: 'A' }");
    // a color's too: nothing is colored by it
    expect(await v.update(asked({ auth_seq_id: 5 }, { residue: 5 }))).toMatchObject({
      ok: false,
      issues: [{ message: expect.stringContaining('color.selector') }],
    });
  }, 30_000);

  it('one that finds no atom is an issue beside a picture that is as said', async () => {
    const v = mount(el, asked({ auth_asym_id: 'Z' }));
    const r = await v.ready;
    expect(r).toMatchObject({ ok: true, issues: [{ code: 'struct.mvs.selects-nothing' }] });
    expect(r.issues[0].message).toContain("component: { auth_asym_id: 'Z' }");
    const color = await v.update(asked({ auth_seq_id: 5 }, { auth_seq_id: 999 }));
    expect(color.issues).toMatchObject([{ message: expect.stringContaining('color: { auth_seq_id: 999 }') }]);
    // the console's line is still there for a problem
    expect(warn).toHaveBeenCalledTimes(1);
    await v.update(asked({ chain: 'A' }));
    expect(warn).toHaveBeenCalledTimes(2);
    expect(await v.describe()).toContain('problem: component.selector has no');
  }, 30_000);

  it('a story says them too', async () => {
    const v = mount(el, scene());
    await v.ready;
    const data = JSON.stringify(asked({ chain: 'A' }).getState());
    const r = await (await pluginOf(v)).commands.run('data.load-mvs', { data });
    expect(r.ok && r.value!.issues).toMatchObject([{ code: 'struct.mvs.selector-field' }]);
    expect((await atoms(v)).at(-1)).toBe(0);
  }, 30_000);

  it('another program’s word for a format or a picture is refused with the one to write', async () => {
    const v = mount(el);
    const b = createMVSBuilder();
    b.download({ url: Here })
      .parse({ format: 'cif' as never })
      .modelStructure();
    expect((await v.update(b)).issues[0].message).toContain("write 'mmcif'");
    const c = createMVSBuilder();
    const s = c.download({ url: Here }).parse({ format: 'mmcif' }).modelStructure();
    s.component({ selector: 'polymer' }).representation({ type: 'ball-and-stick' as never });
    expect((await v.update(c)).issues[0].message).toContain("write 'ball_and_stick'");
  }, 30_000);
});

describe('in the page', () => {
  const canvasIn = () => {
    const canvas = document.createElement('canvas');
    const seen: string[] = [];
    for (const t of ['wheel', 'touchstart', 'touchmove']) canvas.addEventListener(t, () => seen.push(t));
    el.append(canvas);
    return { canvas, seen };
  };
  const wheel = (init = {}) => new WheelEvent('wheel', { bubbles: true, cancelable: true, deltaY: 10, ...init });
  const touch = (type: string, n: number) =>
    Object.assign(new Event(type, { bubbles: true, cancelable: true }), { touches: Array(n).fill({}) });

  it('the wheel and one finger are the page’s until a press in the picture, and again after one elsewhere', () => {
    mount(el);
    const { canvas, seen } = canvasIn();
    const of = (...es: Event[]) => {
      seen.length = 0;
      for (const e of es) canvas.dispatchEvent(e);
      return seen.join();
    };
    expect(of(wheel(), touch('touchstart', 1), touch('touchmove', 1), touch('touchend', 0))).toBe('');
    expect(of(wheel({ ctrlKey: true }), wheel({ metaKey: true }))).toBe('wheel,wheel');
    expect(of(touch('touchstart', 1), touch('touchstart', 2), touch('touchmove', 2))).toBe('touchstart,touchmove');
    of(touch('touchend', 0));
    canvas.dispatchEvent(new MouseEvent('mousedown', { bubbles: true }));
    // (later: one at once is still the page's glide)
    const later = Object.defineProperty(wheel(), 'timeStamp', { value: wheel().timeStamp + 1000 });
    expect(of(later, touch('touchstart', 1), touch('touchend', 0))).toBe('wheel,touchstart');
    document.body.dispatchEvent(new Event('pointerdown', { bubbles: true }));
    expect(of(wheel())).toBe('');
  });

  it('a glide begun on the page stays its; a drag out and back is still in the picture, one let go outside is not', () => {
    mount(el);
    const { canvas, seen } = canvasIn();
    const at = (ms: number) => Object.defineProperty(wheel(), 'timeStamp', { value: ms });
    const pointer = (type: string, on: EventTarget, buttons = 0) =>
      on.dispatchEvent(
        Object.assign(new Event(type, { bubbles: type !== 'pointerleave' }), { pointerType: 'mouse', buttons }),
      );
    canvas.dispatchEvent(at(1000));
    canvas.dispatchEvent(new MouseEvent('mousedown', { bubbles: true }));
    canvas.dispatchEvent(at(1050));
    canvas.dispatchEvent(at(1150));
    expect(seen).toEqual([]);
    canvas.dispatchEvent(at(1500));
    expect(seen).toEqual(['wheel']);
    pointer('pointerleave', el, 1);
    canvas.dispatchEvent(at(2000));
    expect(seen).toHaveLength(2);
    pointer('pointerup', document.body);
    canvas.dispatchEvent(at(3000));
    expect(seen).toHaveLength(2);
  });

  it('an element with no width is said', async () => {
    vi.spyOn(el, 'getClientRects').mockReturnValue([{}] as never);
    vi.spyOn(el, 'getBoundingClientRect').mockReturnValue({ width: 0, height: 320 } as never);
    const r = await mount(el, scene()).ready;
    expect(r).toMatchObject({ ok: false, issues: [{ code: 'struct.view.nothing-drawn' }] });
    expect(r.issues[0].message).toContain('0 px wide');
    expect(warn.mock.calls.filter(([m]) => String(m).startsWith('[molstar]'))).toEqual([]);
  }, 30_000);

  it('a background that is none is said by `describe` too', async () => {
    const v = mount(el, scene(), { background: 'nocolor' });
    expect((await v.ready).ok).toBe(false);
    expect(await v.describe()).toContain('problem: The background "nocolor" is not a color');
  });

  it('`scroll: picture` leaves them all to it', () => {
    mount(el, undefined, { scroll: 'picture' });
    const { canvas, seen } = canvasIn();
    canvas.dispatchEvent(wheel());
    expect(seen).toEqual(['wheel']);
  });

  it('the canvas has a name and the focus, and its keys turn the picture', async () => {
    const { canvas } = canvasIn();
    const v = mount(el, scene(), { name: ' ' });
    await v.ready;
    expect(canvas.getAttribute('aria-label')).toBe('A molecular structure, in 3D');
    expect(canvas.tabIndex).toBe(0);
    const p = await pluginOf(v);
    const camera = async () =>
      (await p.commands.run('camera.snapshot', {})) as never as { value: { position: number[] } };
    const before = (await camera()).value.position;
    const key = new KeyboardEvent('keydown', { key: 'ArrowLeft', bubbles: true, cancelable: true });
    canvas.dispatchEvent(key);
    expect(key.defaultPrevented).toBe(true);
    await vi.waitFor(async () => expect((await camera()).value.position).not.toEqual(before));
    const after = (await camera()).value.position;
    // two at once are two
    const angle = (a: number[], b: number[]) =>
      Math.acos((a[0] * b[0] + a[1] * b[1] + a[2] * b[2]) / Math.hypot(...a) / Math.hypot(...b));
    const one = angle(before, after);
    for (let i = 0; i < 2; i++) canvas.dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowLeft', bubbles: true }));
    await vi.waitFor(async () => expect(angle(before, (await camera()).value.position)).toBeCloseTo(3 * one, 2));
    expect(Math.hypot(...after)).toBeCloseTo(Math.hypot(...before), 0);
    await v.dispose();
    const { canvas: named } = canvasIn();
    await mount(el, scene(), { name: 'Crambin' }).ready;
    expect((el.querySelector('canvas') ?? named).getAttribute('aria-label')).toBe('Crambin');
  }, 30_000);

  it('moves are cuts where the person asked for less motion', async () => {
    vi.stubGlobal('matchMedia', (q: string) => ({
      matches: q.includes('reduced-motion'),
      addEventListener() {},
      removeEventListener() {},
    }));
    const v = mount(el, scene());
    await v.ready;
    expect((await pluginOf(v)).models.settings.device.value).toMatchObject({ reducedMotion: true });
  }, 30_000);

  it('the background is the page’s as it changes, or the one given', async () => {
    document.body.style.backgroundColor = '#ffffff';
    const v = mount(el, scene());
    await v.ready;
    const shown = async (w: View) => {
      const p = await pluginOf(w);
      return (p.host.engine.canvas3d!.props as never as { renderer: { backgroundColor: number } }).renderer
        .backgroundColor;
    };
    await vi.waitFor(async () => expect(await shown(v)).toBe(0xffffff));
    document.body.style.backgroundColor = '#101418';
    await vi.waitFor(async () => expect(await shown(v)).toBe(0x101418));
    await v.dispose();
    const w = mount(el, scene(), { background: '#223344' });
    await w.ready;
    await vi.waitFor(async () => expect(await shown(w)).toBe(0x223344));
    document.body.style.backgroundColor = '';
  }, 30_000);

  it('what is under a file that failed is failed, not pending', async () => {
    const v = mount(el, scene('orange', 'ftp://nowhere/x.cif'));
    await v.ready;
    const text = await v.describe();
    expect(text).toContain('(failed)');
    expect(text).not.toContain('(pending)');
  }, 30_000);
});

describe('whose reads they are', () => {
  /** What the page's server was asked for. */
  function served(): string[] {
    const asked: string[] = [];
    vi.stubGlobal(
      'fetch',
      vi.fn(async (url: string | URL | Request) => {
        asked.push(String(url instanceof Request ? url.url : url));
        return new Response(Cif, { status: 200 });
      }),
    );
    return asked;
  }

  it('a file beside the page is read; one elsewhere on its server only by `readAs`, and the refusal says so', async () => {
    const asked = served();
    const v = mount(el, scene('orange', './my.cif'));
    expect(await v.ready).toEqual({ ok: true, issues: [] });
    expect(asked).toEqual([new URL('./my.cif', document.baseURI).href]);
    await v.dispose();
    const refused = await mount(el, scene('orange', 'http://localhost:9999/my.cif')).ready;
    expect(refused).toMatchObject({ ok: false, issues: [{ code: 'struct.mvs.node-failed' }] });
    expect(refused.issues[0].message).toContain('localhost:9999/my.cif');
    expect(refused.issues[0].hint).toContain("{ readAs: 'host' }");
    expect(refused.issues[0].hint).not.toContain('outside');
    expect(warn.mock.calls[0][0]).toContain("{ readAs: 'host' }");
    await views.at(-1)!.dispose();
    expect(await mount(el, scene('orange', 'http://localhost:9999/my.cif'), { readAs: 'host' }).ready).toEqual({
      ok: true,
      issues: [],
    });
    expect(asked.length).toBe(2);
  }, 30_000);

  it('a visitor’s address gives no more than an address may', async () => {
    served();
    const v = mount(el, scene('orange', 'http://localhost:9999/my.cif'), { origin: 'url', readAs: 'host' });
    expect(await v.ready).toMatchObject({ ok: false, issues: [{ code: 'struct.command.scope-widened' }] });
  }, 30_000);

  it('a scene that is not the page’s own reads less, and is not handed what the page’s own read', async () => {
    const asked = served();
    const own = 'http://localhost:9999/my.cif';
    const v = mount(el, scene('orange', own), { readAs: 'host' });
    expect((await v.ready).ok).toBe(true);
    // (a list of one is the one)
    const theirs = await v.update([scene('blue', own)], { readAs: 'file' });
    expect(theirs).toMatchObject({ ok: false, issues: [{ code: 'struct.mvs.node-failed' }] });
    expect(theirs.issues[0].message).toContain('localhost:9999/my.cif');
    const p = await pluginOf(v);
    expect(p.models.scene.roots.value.some((n) => n.state === 'ok')).toBe(false);
    // the view is still the page's
    expect(await v.update(scene('red', own))).toEqual({ ok: true, issues: [] });
    // what both may read stays there
    expect((await v.update(scene('red', './my.cif'))).ok).toBe(true);
    const [structure] = roots(p);
    expect((await v.update(scene('blue', './my.cif'), { readAs: 'file' })).ok).toBe(true);
    expect(roots(p)).toEqual([structure]);
    expect(asked.filter((a) => a.endsWith('my.cif') && !a.includes('9999'))).toHaveLength(1);
  }, 30_000);

  it('a document by its address: its files are beside it, or in it', async () => {
    const asked: string[] = [];
    vi.stubGlobal(
      'fetch',
      vi.fn(async (url: string) => {
        asked.push(String(url));
        const isDocument = String(url).endsWith('.mvsj') || String(url).endsWith('/scene');
        return new Response(isDocument ? JSON.stringify(scene().getState()) : Cif, { status: 200 });
      }),
    );
    const v = mount(el, './scene.mvsj');
    expect(await v.ready).toEqual({ ok: true, issues: [] });
    expect((await v.update(mvs({ url: './scene' }))).ok).toBe(true);
    expect(asked.filter((a) => !a.startsWith('data:')).map((a) => a.split('/').pop())).toEqual(['scene.mvsj', 'scene']);
  }, 30_000);
});

describe('the page’s own clicks', () => {
  it('a click is the page’s while it takes it; a place goes out and in; on nothing there is no `at`', async () => {
    const v = mount(el, scene());
    const clicks: PickEvent[] = [];
    const hovers: PickEvent[] = [];
    // before there is a plugin
    const off = v.on('click', (e) => clicks.push(e));
    v.on('hover', (e) => hovers.push(e));
    await v.ready;
    const p = await pluginOf(v);
    const focused = () => (p.models as never as { focus: { current: { value: unknown } } }).focus.current.value;
    await pick(p, 'click', 1);
    expect(clicks).toMatchObject([
      {
        at: { chain: 'A', residue: 1, name: 'THR', atom: 'CA', structure: '1CRN' },
        component: { label_asym_id: 'A', label_seq_id: 1, auth_seq_id: 1, label_comp_id: 'THR', label_atom_id: 'CA' },
        surface: 'picture',
        modifiers: { shift: false },
      },
    ]);
    const [first] = clicks as PickedEvent[];
    expect(first.label).toContain('THR');
    expect(focused()).toBeUndefined();
    await pick(p, 'click', 9, { control: true });
    expect(p.models.selection.summary.value.count.atoms).toBe(0);
    await pick(p, 'click');
    expect(clicks.length).toBe(3);
    expect(clicks[2]).toMatchObject({ at: undefined, component: undefined, label: '', surface: 'picture' });
    // back in, either way it is written
    for (const place of [first.at, first.component])
      expect(p.targets.resolve(p.targets.place(place)).count).toMatchObject({ atoms: 1, residues: 1 });

    await pick(p, 'hover', 1);
    await pick(p, 'hover', 9);
    await pick(p, 'hover');
    await p.commands.run('hover.set', { target: 'A:5' });
    expect(hovers.map(({ at }) => at?.residue)).toEqual([1, 9, undefined]);

    off();
    await vi.waitFor(async () => {
      await pick(p, 'click', 20);
      expect(focused()).toBeDefined();
    });
    expect(clicks.length).toBe(3);
  }, 30_000);

  it('a handler that throws is the page’s to see, and stops no other', async () => {
    const told = vi.fn();
    vi.stubGlobal('reportError', told);
    const v = mount(el, scene());
    const clicks: unknown[] = [];
    v.on('click', () => {
      throw new Error('mine');
    });
    v.on('click', (e) => clicks.push(e));
    await v.ready;
    await pick(await pluginOf(v), 'click', 1);
    expect(clicks).toHaveLength(1);
    expect(told).toHaveBeenCalledWith(expect.objectContaining({ message: 'mine' }));
  }, 30_000);

  it('an entry there twice: a click says which', async () => {
    const both = createMVSBuilder();
    for (let i = 0; i < 2; i++)
      both
        .download({ url: Here, ...(i ? {} : {}) })
        .parse({ format: 'mmcif' })
        .modelStructure({ ref: `s${i}` })
        .component({ selector: 'polymer' })
        .representation({ type: 'cartoon' });
    const v = mount(el, both);
    const clicks: PickEvent[] = [];
    v.on('click', (e) => clicks.push(e));
    await v.ready;
    const p = await pluginOf(v);
    expect(roots(p)).toHaveLength(2);
    const { select } = p.targets.place({ residue: 1, atom: 'CA' });
    const loci = toLoci(p, p.targets.resolve({ structures: [roots(p)[0]], select })).get(roots(p)[0]);
    p.host.engine.behaviors.interaction.click.next({
      current: { loci },
      buttons: 0,
      button: 0,
      modifiers: { shift: false, alt: false, control: false, meta: false },
    } as never);
    await p.settle();
    const { at } = clicks[0] as PickedEvent;
    expect(at.structure).toBe(roots(p)[0]);
    expect(p.targets.resolve(p.targets.place(at)).count.atoms).toBe(1);
  }, 30_000);
});

it("a builder's structures are told apart; a document's text may be a published one, colored as it was made", async () => {
  const firsts = async (say: (b: ReturnType<typeof createMVSBuilder>) => unknown) => {
    const b = createMVSBuilder();
    // (one file read twice is one model, its chains the same)
    const other = `data:text/plain;base64,${Buffer.from(`${Cif}\n`).toString('base64')}`;
    for (const url of [Here, other])
      b.download({ url })
        .parse({ format: 'mmcif' })
        .modelStructure()
        .component({ selector: 'polymer' })
        .representation({ type: 'cartoon' })
        .color({ custom: { molstar_color_theme_name: 'chain-id' } } as never);
    const v = mount(el, say(b) as never);
    expect(await v.ready).toMatchObject({ ok: true });
    const { data } = ((await v.plugin) as StructPluginInternals).host.engine.state;
    const colors = [...data.cells.values()]
      .filter((c) => c.transform.transformer.id.endsWith('structure-representation-3d'))
      .map((c) => {
        const { array } = c.obj!.data.repr.renderObjects[0].values.tColor.ref.value;
        return [...(array.parts?.[0].array ?? array).slice(0, 3)].join();
      });
    await v.dispose();
    return colors;
  };
  const [one, two] = await firsts((b) => b);
  expect(two).not.toBe(one);
  expect(await firsts((b) => b.getState())).toEqual([one, one]);
});
