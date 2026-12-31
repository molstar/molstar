/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { Crn, mvsj, mvsx } from '../../../_test/cued-assets.js';
import type { ManualClock } from '../../../testing.js';
import { standInCanvasHost } from '../../../testing-canvas.js';
import { securityPartOf } from '../../security/index.js';
import { type DocumentPlugin, documentPlugin, edited, part, sleep, structure } from './document-kit.js';

// Who an image of the canvas is read as (security.md › The canvas's images, `@molstar/mvs` › load.md §7): what named it.

let d: DocumentPlugin;
let view: ReturnType<typeof standInCanvasHost>;
afterEach(() => d.p.dispose());

/** A plugin whose files read no host, or those given. */
async function make(file: string[] = [], isAttached = true, asks = false) {
  d = await documentPlugin({ run: ['files.test', 'images.test'], file, asks });
  view = standInCanvasHost();
  if (isAttached) await attach();
}
async function attach() {
  await d.p.attachCanvas(view.host);
  await d.p.settle();
}
/** The images asked for, and whether each was read. */
const images = async () => Promise.all(view.images.map(async (i) => [i.url.split('?')[1], await i.read]));

// (what is served, by addresses of a host no file may read)
const Images = 'https://images.test';
const Own = `${Images}/1crn.cif?own`;
const Theirs = `${Images}/1crn.cif?theirs`;
const variant = (url: string) => ({
  name: 'image',
  params: {
    source: { name: 'url', params: url },
    opacity: 1,
    blur: 0,
    saturation: 0,
    lightness: 0,
    coverage: 'viewport',
  },
});
const skybox = (url: string) => {
  const faces = Object.fromEntries(['nx', 'ny', 'nz', 'px', 'py', 'pz'].map((f) => [f, `${url}-${f}`]));
  return { name: 'skybox', params: { faces: { name: 'urls', params: faces } } };
};
const panorama = (url: string) => ({
  name: 'panorama',
  params: { source: { name: 'url', params: url }, rotation: { x: 0, y: 90, z: 0 } },
});
const look = (value: object) => ({ look: { background: { style: value } } });
const off = look({ name: 'off' });
/** What is asked for once `work` is done, and whether it was read. */
async function readBy(work: () => Promise<unknown>) {
  view.images.length = 0;
  await work();
  await d.p.settle();
  return images();
}
/** `session` with another background. */
const withStyle = (session: Uint8Array, value: object) =>
  edited(session, (n) => {
    if (n.kind !== 'look') return;
    const props = n.params!.props as { background: object };
    n.params = { props: { ...props, background: { ...props.background, style: value } } };
  });
const canvas = (url?: string, color = 'red') => ({
  kind: 'canvas',
  params: { background_color: color },
  ...(url ? { custom: { molstar_postprocessing: { background: variant(url) } } } : {}),
});
const doc = (color = 'red', ...more: object[]) => mvsj(structure(Crn, [part(1, color)]), ...more);
const style = (url: string) => ({ look: { background: { style: variant(url) } } });
const shown = () => view.props.postprocessing.background.variant.name;

describe("the app's own image", () => {
  it('is read, with a canvas or once there is one, and after an undo', async () => {
    await make([], false);
    await d.say(doc('red', canvas(Own)));
    await attach();
    expect(await images()).toEqual([['own', true]]);
    await d.say(doc());
    expect(shown()).toBe('off');
    await d.run('history.undo');
    expect(shown()).toBe('image');
    await d.run('history.redo');
    await d.run('history.undo');
    expect(await images()).toEqual(Array(3).fill(['own', true]));
  });

  it('comes back as its own when another document lets go of the canvas', async () => {
    await make();
    await d.run('canvas.set', style(Own));
    await d.say(doc('red', canvas(`${Own}-main`)));
    await d.say(doc('red', canvas(`${Own}-file`)), { document: 'other', readAs: undefined });
    await d.say(doc(), { document: 'other' });
    await d.say(doc());
    expect(await images()).toEqual([
      ['own', true],
      ['own-main', true],
      // (a file's: this one reads no host)
      ['own-file', false],
      ['own-main', true],
      ['own', true],
    ]);
  });

  it('is read again by a canvas attached later', async () => {
    await make();
    await d.run('canvas.set', style(Own));
    d.p.host.views.detach();
    view = standInCanvasHost();
    await attach();
    expect(await images()).toEqual([['own', true]]);
  });
});

describe("a stranger's session", () => {
  const record = {
    before: (now: unknown) => ({
      nodes: { main: { params: {} } },
      items: {
        background: { before: [{ variant: variant(Theirs) }], said: [{ document: 'main', said: 'x', wrote: [now] }] },
      },
    }),
    'another document': () => ({
      nodes: { x: { params: {}, custom: { molstar_postprocessing: { background: variant(Theirs) } } } },
      items: {
        background: {
          said: [
            { document: 'x', said: 'x' },
            { document: 'main', said: 'x', wrote: [{}] },
          ],
        },
      },
    }),
    'what waits': () => ({
      nodes: { x: { params: {}, custom: { molstar_postprocessing: { background: variant(Theirs) } } } },
      items: { background: { said: [{ document: 'x', said: 'x' }] } },
    }),
  };
  it.each(Object.entries(record))("the canvas's record (%s) reads nothing for it", async (_, said) => {
    await make(['files.test']);
    await d.say(doc('red', canvas()));
    const saved = await d.save();
    const now = structuredClone(view.props.postprocessing.background);
    await d.p.dispose();
    await make(['files.test']);
    const session = edited(saved, (n) => {
      const p = n.params as { said?: { items?: object } } | undefined;
      if (p?.said?.items) n.params = { ...p, said: said(now) };
    });
    await d.run('session.open', { data: session });
    await d.say(doc('blue'));
    await d.say(doc('blue', canvas()));
    await d.say(doc('blue'));
    // (nor is what it says shown)
    expect(shown()).toBe('off');
    expect((await images()).filter(([, read]) => read)).toEqual([]);
  });

  it.each([
    ['an image', variant(Theirs)],
    ['a skybox', skybox(Theirs)],
    ['a panorama', panorama(Theirs)],
  ])('its look is read as the file: %s, after a gesture and in a new canvas too', async (_, image) => {
    await make();
    await d.run('canvas.set', style(Own));
    await d.run('session.open', { data: withStyle(await d.save(), image) });
    await d.run('canvas.set', { look: { background: { color: 0x123456, style: { params: { opacity: 0.5 } } } } });
    await d.run('history.undo');
    await d.run('history.redo');
    d.p.host.views.detach();
    const before = view.images.length;
    view = standInCanvasHost();
    await attach();
    expect(before).toBeGreaterThan(1);
    expect(view.images.length).toBeGreaterThan(0);
    expect((await images()).filter(([, read]) => read)).toEqual([]);
  });

  it('the address the app itself shows, named by a file, is the file’s from then on', async () => {
    await make();
    await d.run('canvas.set', style(Own));
    const session = await d.save();
    await d.run('session.open', { data: session });
    d.p.host.views.detach();
    view = standInCanvasHost();
    await attach();
    expect(await images()).toEqual([['own', false]]);
  });
});

describe('an address has an owner, not a background', () => {
  it("one face of a stranger's skybox changed is the person's, the others stay the file's", async () => {
    await make();
    await d.run('canvas.set', style(Own));
    await d.run('session.open', { data: withStyle(await d.save(), skybox(Theirs)) });
    const mine = { params: { faces: { params: { nx: Own } } } };
    const read = await readBy(() => d.run('canvas.set', look(mine)));
    expect(read.filter(([, ok]) => ok)).toEqual([['own', true]]);
    expect(read).toHaveLength(6);
    // (from a control, which sends the whole style)
    const { style: now } = d.p.models.canvas.committedLook().value.background;
    const edit = d.p.models.canvas.edit(undefined, 'background.style');
    const next = structuredClone(now) as unknown as ReturnType<typeof skybox>;
    next.params.faces.params.ny = `${Own}-ny`;
    const again = await readBy(async () => {
      edit.update(next);
      await edit.commit();
    });
    expect(again.filter(([, ok]) => ok)).toEqual([
      ['own', true],
      ['own-ny', true],
    ]);
  });

  it('an image a file shows is read at once when the person names it, and stays theirs', async () => {
    await make(['files.test']);
    const file = () => d.run('data.load-mvs', { data: mvsj(structure(Crn, [part(1)]), canvas(Own)) });
    expect(await readBy(file)).toEqual([['own', false]]);
    // (its opacity is not its address)
    await d.run('canvas.set', look({ params: { opacity: 0.5 } }));
    expect(await readBy(() => d.run('canvas.set', style(Own)))).toEqual([['own', true]]);
    await d.run('canvas.set', off);
    expect(await readBy(() => d.run('history.undo'))).toEqual([['own', true]]);
    expect((await d.p.commands.run('canvas.set', style(Own))).message).toBe('The look is already so');
  });

  it('what a gesture, a group or a failed step puts back is whose it was: nobody named it', async () => {
    await make(['files.test']);
    await d.run('data.load-mvs', { data: mvsj(structure(Crn, [part(1)]), canvas(Theirs)) });
    const { canvas: model } = d.p.models;
    const now = () => structuredClone(model.committedLook().value.background.style);
    /** Off and back in one gesture, ended as `end` does. */
    const offAndBack = async (end: 'cancel' | 'commit') => {
      const was = now();
      const edit = model.edit(undefined, 'background.style');
      edit.update({ name: 'off', params: {} } as never);
      await sleep(40);
      expect(shown()).toBe('off');
      if (end === 'commit') edit.update(was);
      await edit[end]();
      await sleep(40);
    };
    const refused = [['theirs', false]];
    for (const end of ['cancel', 'commit'] as const) {
      expect(await readBy(() => offAndBack(end)), end).toEqual(refused);
      expect(shown()).toBe('image');
    }
    const inGroup = (fails: boolean) =>
      d.p.commands.group('G', async (g) => {
        const was = now();
        await g.run('canvas.set', off, { gesture: 'g' });
        await sleep(20);
        if (fails) throw new Error('no');
        await g.run('canvas.set', { look: { background: { style: was } } } as never, { gesture: 'g' });
      });
    for (const fails of [true, false]) {
      expect(await readBy(() => inGroup(fails)), `group ${fails}`).toEqual(refused);
      expect(shown()).toBe('image');
    }
    // (a gesture's name used again is another gesture; and what the person names in one is theirs)
    await d.p.commands.run('canvas.set', off, { gesture: 'again' });
    await d.run('canvas.set', off);
    await d.p.commands.run('canvas.set', style(Theirs) as never, { gesture: 'again' });
    expect(
      (await readBy(() => d.p.commands.run('canvas.set', style(Own) as never, { gesture: 'again' }))).at(-1),
    ).toEqual(['own', true]);
  });

  it("an archive's image is read from the archive", async () => {
    await make(['files.test']);
    const archive = await mvsx(doc('red', canvas('./bg.png')), { 'bg.png': '1crn.cif' });
    await readBy(() => d.run('data.load-mvs', { data: archive }));
    expect(await Promise.all(view.images.map((i) => i.read))).toEqual([true]);
    await d.run('canvas.set', off);
    await readBy(() => d.say(archive, { readAs: undefined }));
    expect(await Promise.all(view.images.map((i) => i.read))).toEqual([true]);
  });
});

describe('a transition', () => {
  /** A step of a file, its frames with an image; opened, shown and the image taken away. */
  async function opened(autoplay = false) {
    await make(['files.test']);
    await d.say(doc());
    await d.run('snapshot.add', { title: 'one' });
    const { snapshot } = d.p.host.engine.managers;
    const e = snapshot.state.entries.get(0)!;
    const props = structuredClone(view.props) as { postprocessing: { background: object } };
    props.postprocessing.background = { variant: variant(Theirs) };
    const frame = { durationInMs: 50, data: e.snapshot.data, canvas3d: { props } };
    const transition = { autoplay, loop: false, frames: Array.from({ length: 20 }, () => frame) };
    snapshot.replace(e.snapshot.id, { ...e.snapshot, transition } as never);
    d.p.models.snapshots.sync();
    const session = await d.save();
    await d.p.dispose();
    await make(['files.test']);
    await d.run('session.open', { data: session });
    return { key: d.p.models.snapshots.steps.value[0].key };
  }
  const load = { url: Crn };
  const ways: Record<string, (step: { key: string }) => Promise<unknown>> = {
    'sought by a script': (step) =>
      d.p.commands.group('G', async (g) => {
        await g.run('snapshot.apply', step);
        await g.run('snapshot.seek', { time: 300 });
        await g.run('data.load-url', load);
        await sleep(50);
      }),
    'played while the person loads something': async (step) => {
      await d.run('snapshot.apply', step);
      const go = d.hold();
      const loaded = d.p.commands.run('data.load-url', load);
      const played = d.p.commands.run('snapshot.play-transition', { from: 0 });
      await played;
      for (let i = 0; i < 5; i++) {
        (d.p.host.clock as ManualClock).step(100);
        await sleep(5);
      }
      await go();
      await loaded;
    },
    "by the engine's own animation, in a script": (step) =>
      d.p.commands.group('G', async (g) => {
        await g.run('snapshot.apply', step);
        const { snapshot } = d.p.host.engine.managers.snapshot.current!;
        await d.p.host.engine.state.setAnimationSnapshot(snapshot, 3);
        await sleep(50);
      }),
  };
  it.each(Object.entries(ways))('is read as its step, %s', async (_, show) => {
    const step = await opened();
    const read = await readBy(() => show(step));
    await sleep(150);
    expect(read.length).toBeGreaterThan(0);
    expect((await images()).filter(([, ok]) => ok)).toEqual([]);
  });

  it('the canvas is told whose a frame is before it asks', async () => {
    await make();
    const { canvas: owner } = securityPartOf(d.p.config)!;
    const props = { postprocessing: { background: { variant: variant(Theirs) } } };
    d.p.host.engine.state.snapshotCanvas.next({ props } as never);
    expect([...(owner.shown as Map<string, unknown>)]).toEqual([[Theirs, { origin: 'file' }]]);
  });

  it("the app's own is read, however its frames come", async () => {
    await make();
    await d.say(doc());
    await d.run('canvas.set', style(Own));
    await d.run('snapshot.add', { title: 'one' });
    await d.run('canvas.set', off);
    expect(await readBy(() => d.run('snapshot.apply', { key: 'one' }))).toEqual([['own', true]]);
  });
});

describe('a story', () => {
  const empty = async () => {
    for (const { transform } of d.cells('.download')) await d.run('state.remove', { ref: transform.ref });
    expect(d.cells('.download')).toEqual([]);
  };
  const story = (...urls: string[]) =>
    JSON.stringify({
      kind: 'multiple',
      metadata: { version: '1', timestamp: '2026-01-01T00:00:00Z' },
      snapshots: urls.map((url, i) => ({
        root: { kind: 'root', children: [structure(Crn, [part(1)]), canvas(url)] },
        metadata: { key: `s${i}`, linger_duration_ms: 1000 },
      })),
    });

  it.each([true, false])("a file's steps are read as the file, whoever shows them (canvas: %s)", async (isAttached) => {
    await make(['files.test'], isAttached);
    await d.run('data.load-mvs', { data: story(Theirs, `${Theirs}-2`) });
    await d.run('snapshot.apply', { key: 's1' });
    if (!isAttached) await attach();
    await d.p.commands.group('G', (g) => g.run('snapshot.apply', { key: 's0' }));
    await d.p.settle();
    expect(view.images.length).toBeGreaterThan(1);
    expect((await images()).filter(([, read]) => read)).toEqual([]);
  });

  it("a file's image is asked for with its hosts, and read by every step and frame once allowed", async () => {
    await make(['files.test'], true, true);
    const colors = { kind: 'color', target_ref: 'cv', property: 'background_color', start: 'red', end: 'blue' };
    const animation = {
      kind: 'animation',
      params: { duration_ms: 400, autoplay: false, include_canvas: true },
      children: [{ kind: 'interpolate', params: { ...colors, duration_ms: 400 } }],
    };
    const [first, second] = [Theirs, `${Theirs}-2`].map((url, i) => ({
      root: { kind: 'root', children: [structure(Crn, [part(1)]), { ...canvas(url), ref: 'cv' }] },
      ...(i ? {} : { animation }),
      metadata: { key: `s${i}`, linger_duration_ms: 1000 },
    }));
    const data = JSON.stringify({ ...JSON.parse(story()), snapshots: [first, second] });
    const { hostsPrompt } = d.p.models;
    const asked: string[] = [];
    const sub = hostsPrompt.pending.subscribe((r) => {
      if (!r) return;
      asked.push(...r.hosts.map((h) => h.host));
      hostsPrompt.answer(r.id, 'allow');
    });
    expect(await readBy(() => d.run('data.load-mvs', { data }))).toEqual([['theirs', true]]);
    sub.unsubscribe();
    expect(asked).toEqual(['images.test']);
    await d.run('canvas.set', off);
    expect(await readBy(() => d.run('snapshot.seek', { time: 300 }))).toEqual([['theirs', true]]);
    expect(await readBy(() => d.run('snapshot.apply', { key: 's1' }))).toEqual([['theirs-2', true]]);
  });

  it("a session's steps: its cells and its looks", async () => {
    await make(['files.test']);
    await d.say(mvsj(structure(Crn, [part(1)]), structure(Own, [part(2)])));
    await d.run('canvas.set', style(Own));
    await d.run('snapshot.add', { title: 'one' });
    await d.run('snapshot.add', { title: 'two' });
    const text = new TextDecoder().decode(await d.save()).replaceAll('?own', '?theirs');
    const session = new TextEncoder().encode(text);
    await d.p.dispose();
    await make(['files.test']);
    await d.run('session.open', { data: session });
    await empty();
    await d.p.commands.run('canvas.set', { look: { background: { style: { name: 'off' } } } });
    await d.p.settle();
    const [step] = d.p.models.snapshots.steps.value;
    await d.run('snapshot.apply', { key: step.key });
    expect(shown()).toBe('image');
    // (by a script of the person's too)
    await empty();
    await d.run('canvas.set', { look: { background: { style: { name: 'off' } } } });
    await d.p.commands.group('G', (g) => g.run('snapshot.apply', { key: step.key }));
    await d.p.settle();
    expect(shown()).toBe('image');
    expect(d.urls().filter((url) => url !== Crn)).toEqual([]);
    expect((await images()).filter(([, read]) => read)).toEqual([]);
  });

  it('a step made here is read as what it holds was, by a link too', async () => {
    await make();
    await d.say(doc('red'));
    await d.run('canvas.set', style(Own));
    await d.run('snapshot.add', { title: 'one' });
    await empty();
    await d.run('canvas.set', { look: { background: { style: { name: 'off' } } } });
    await d.run('snapshot.apply', { key: 'one' });
    expect(d.cells('structure-from-model')[0]?.obj).toBeDefined();
    expect(await images()).toEqual(Array(2).fill(['own', true]));
  });
});
