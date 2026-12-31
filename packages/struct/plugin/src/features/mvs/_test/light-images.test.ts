/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { Crn, mvsj } from '../../../_test/cued-assets.js';
import { standInCanvasHost } from '../../../testing-canvas.js';
import { type DocumentPlugin, documentPlugin, edited, part, structure } from './document-kit.js';

// Who an image that lights the scene is read as (security.md › The canvas's images): what named it, as a background's.

let d: DocumentPlugin;
let view: ReturnType<typeof standInCanvasHost>;
afterEach(() => d.p.dispose());

/** A plugin whose files read no host, or those given. */
async function make(file: string[] = []) {
  d = await documentPlugin({ run: ['files.test', 'images.test'], file });
  await attach(false);
}
/** A canvas, the one before gone. */
async function attach(isAnother = true) {
  if (isAnother) d.p.host.views.detach();
  view = standInCanvasHost();
  await d.p.attachCanvas(view.host);
  await d.p.settle();
}
/** The images asked for once `work` is done, and whether each was read. */
async function readBy(work: () => Promise<unknown>) {
  view.images.length = 0;
  await (work === attach ? attach() : work());
  await d.p.settle();
  return Promise.all(view.images.map(async (i) => [i.url.split('?')[1], await i.read]));
}

// (what is served, by addresses of a host no file may read)
const Own = 'https://images.test/1crn.cif?own';
const Theirs = 'https://images.test/1crn.cif?theirs';
const image = (url: string) => ({ name: 'image', params: { source: { name: 'url', params: url } } });
const light = (environment: object) => ({ look: { lighting: { params: { environment } } } });
const background = (url: string) => ({ look: { background: { style: image(url) } } });
const set = (look: object) => d.run('canvas.set', look);
const lit = () => view.props.renderer.environment;
const now = () => d.p.models.canvas.committedLook().value.lighting.params.environment as ReturnType<typeof image>;
/** `session` lit by another environment. */
const withLight = (session: Uint8Array, environment: object) =>
  edited(session, (n) => {
    if (n.kind !== 'look') return;
    const props = n.params!.props as { lighting: { params: object } };
    const lighting = { ...props.lighting, params: { ...props.lighting.params, environment } };
    n.params = { props: { ...props, lighting } };
  });

describe('an image that lights the scene', () => {
  it('is read as the person who named it: at once, by a canvas attached later, after an undo', async () => {
    await make();
    expect(await readBy(() => set(light(image(Own))))).toEqual([['own', true]]);
    expect(await readBy(attach)).toEqual([['own', true]]);
    await set(light({ name: 'off' }));
    expect(await readBy(() => d.run('history.undo'))).toEqual([['own', true]]);
    // (another item of it is not its address)
    expect(await readBy(() => set(light({ params: { saturation: 0.5 } })))).toEqual([]);
    expect(await readBy(attach)).toEqual([['own', true]]);
  });

  it("is the file's in a session it opens, the address the person had shown too", async () => {
    await make();
    await set(light(image(Own)));
    const session = await d.save();
    await d.run('session.open', { data: withLight(session, image(Theirs)) });
    expect(now().params.source.params).toBe(Theirs);
    expect(await readBy(attach)).toEqual([['theirs', false]]);
    await d.run('session.open', { data: session });
    expect(await readBy(attach)).toEqual([['own', false]]);
    // named by the person, it is theirs and read again at once
    expect(await readBy(() => set(light(image(Own))))).toEqual([['own', true]]);
    expect((await d.p.commands.run('canvas.set', light(image(Own)) as never)).message).toBe('The look is already so');
    expect(await readBy(attach)).toEqual([['own', true]]);
  });

  it('is no matter of the background, nor the other way round', async () => {
    await make();
    await set(light(image(Own)));
    const session = await d.save();
    await d.run('session.open', { data: withLight(session, image(Theirs)) });
    expect(await readBy(() => set(background(Own)))).toEqual([['own', true]]);
    expect(await readBy(attach)).toEqual([
      ['own', true],
      ['theirs', false],
    ]);
    // of an address both name: whoever may read it names it still
    await set(background(Theirs));
    expect(await readBy(attach)).toEqual([
      ['theirs', true],
      ['theirs', true],
    ]);
  });

  it('what a gesture puts back is whose it was', async () => {
    await make();
    await set(light(image(Own)));
    await d.run('session.open', { data: withLight(await d.save(), image(Theirs)) });
    const was = structuredClone(now());
    const edit = d.p.models.canvas.edit(undefined, 'lighting.params.environment');
    edit.update({ name: 'off', params: {} } as never);
    await d.p.settle();
    edit.update(was as never);
    await edit.commit();
    await d.p.settle();
    expect(lit().name).toBe('image');
    expect(await readBy(attach)).toEqual([['theirs', false]]);
  });

  it("a step made here keeps the person's, one of a file the file's", async () => {
    await make(['files.test']);
    await d.say(mvsj(structure(Crn, [part(1)])));
    await set(light(image(Own)));
    await d.run('snapshot.add', { title: 'one' });
    await set(light({ name: 'off' }));
    expect(await readBy(() => d.run('snapshot.apply', { key: 'one' }))).toEqual([['own', true]]);
    const session = new TextEncoder().encode(new TextDecoder().decode(await d.save()).replaceAll('?own', '?theirs'));
    await d.p.dispose();
    await make(['files.test']);
    await d.run('session.open', { data: session });
    await set(light({ name: 'off' }));
    const [step] = d.p.models.snapshots.steps.value;
    expect(await readBy(() => d.run('snapshot.apply', { key: step.key }))).toEqual([['theirs', false]]);
  });

  it("stays the person's under a story a file brings, which says nothing of it", async () => {
    await make(['files.test']);
    await set(light(image(Own)));
    const story = {
      kind: 'multiple',
      metadata: { version: '1', timestamp: '2026-01-01T00:00:00Z' },
      snapshots: ['a', 'b'].map((key) => ({
        root: { kind: 'root', children: [structure(Crn, [part(1)])] },
        metadata: { key, linger_duration_ms: 1000 },
      })),
    };
    await d.run('data.load-mvs', { data: JSON.stringify(story) });
    await d.run('snapshot.apply', { key: 'b' });
    expect(lit().name).toBe('image');
    expect(await readBy(attach)).toEqual([['own', true]]);
  });
});

describe('an address that somebody else named before', () => {
  const canvas = (url: string) => ({
    kind: 'canvas',
    params: { background_color: 'red' },
    custom: { molstar_postprocessing: { background: background(url).look.background.style } },
  });

  it("is read for the app that writes it as the background, a file's light beside it not", async () => {
    await make(['files.test']);
    await d.run('session.open', { data: withLight(await d.save(), image(Own)) });
    const doc = () => mvsj(structure(Crn, [part(1)]), canvas(Own));
    expect(await readBy(() => d.say(doc()))).toEqual([['own', true]]);
  });

  it("is the file's after a session that it opens, in a story's step too", async () => {
    await make(['files.test']);
    await set(light(image(Own)));
    // the same light: the canvas keeps the object that it has, the person's
    await d.run('session.open', { data: await d.save() });
    const snapshots = ['a', 'b'].map((key) => ({
      root: { kind: 'root', children: [structure(Crn, [part(1)])] },
      metadata: { key, linger_duration_ms: 1000 },
    }));
    const metadata = { version: '1', timestamp: '2026-01-01T00:00:00Z' };
    await d.run('data.load-mvs', { data: JSON.stringify({ kind: 'multiple', metadata, snapshots }) });
    await d.run('snapshot.apply', { key: 'b' });
    expect(await readBy(attach)).toEqual([['own', false]]);
  });
});

describe('another environment', () => {
  it('starts from its own defaults, with no address of the one before', async () => {
    await make();
    await set(light(image(Own)));
    await set(light({ name: 'studio' }));
    const { source: _, ...params } = lit().params as Record<string, unknown>;
    expect(_).toBeUndefined();
    expect(params).toMatchObject({ fixedTo: 'camera', saturation: 1, reflections: true });
    expect(await readBy(() => set(light(image(Own))))).toEqual([['own', true]]);
    expect(lit().params).toMatchObject({ fixedTo: 'scene', saturation: 0 });
  });
});
