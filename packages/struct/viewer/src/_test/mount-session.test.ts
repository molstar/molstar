// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import * as buffer from 'node:buffer';
import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import type { SavedFile, StructPlugin } from '@molstar/struct-plugin';
import { MolViewSpec } from '@molstar/struct-plugin/mvs';
import { SavedSession } from '@molstar/struct-plugin/session-scene';
import type {} from '@molstar/struct-plugin/default';
import { standInCanvasHost } from '@molstar/struct-plugin/testing-canvas';
import * as dom from '../dom-canvas-host.js';
import { createMount, createMVSBuilder, type View } from '../mount.js';

// A session saved from the viewer as a page's scene (plugin › Loading › A scene in a page). The graphics are stand-ins.

const Cif = readFileSync(resolve(process.cwd(), 'data/examples/1crn.cif'), 'utf8');
const mount = createMount([MolViewSpec, SavedSession], { canvasHost: () => standInCanvasHost().host });
const views: View[] = [];
beforeEach(() => {
  // (jsdom's have no streams)
  vi.stubGlobal('Blob', buffer.Blob);
  vi.stubGlobal('File', buffer.File);
  document.body.innerHTML = '<div id="a"></div><div id="b"></div>';
  vi.spyOn(dom.domCanvasHost, 'request').mockImplementation(() => {});
  vi.spyOn(console, 'warn').mockImplementation(() => {});
});
afterEach(async () => {
  for (const v of views.splice(0)) await v.dispose();
  vi.unstubAllGlobals();
});
const kept = (v: View) => (views.push(v), v);

/** A story of two steps, as the viewer saves it. */
async function saved(form: 'archive' | 'tree', url = `data:text/plain;base64,${Buffer.from(Cif).toString('base64')}`) {
  const story = (color: string) => {
    const b = createMVSBuilder();
    const s = b.download({ url }).parse({ format: 'mmcif' }).modelStructure();
    s.component({ selector: 'polymer' })
      .representation({ type: 'cartoon' })
      .color({ color: color as never });
    return b.getState();
  };
  const v = kept(mount('a', { session: '{"kind":"session","params":{"version":"0.0"}}' }));
  await v.ready;
  const plugin = (await v.plugin) as StructPlugin;
  const document = {
    kind: 'multiple',
    metadata: { version: '1', timestamp: '', title: 'Two colors' },
    snapshots: ['red', 'blue'].map((color) => ({
      ...story(color),
      metadata: { key: color, title: color, linger_duration_ms: 1000 },
    })),
  };
  const loaded = await plugin.commands.run('data.load-mvs', { data: JSON.stringify(document) }, { origin: 'host' });
  if (!loaded.ok) throw new Error(loaded.message);
  const r = await plugin.commands.run('session.save', { form });
  if (!r.ok) throw new Error(r.message);
  return r.value as SavedFile;
}

describe('a session in a page', () => {
  it('is shown from its bytes: its steps by command, its story named; the same one again is no work', async () => {
    const file = await saved('archive');
    const v = kept(mount('b', { session: file.bytes }));
    expect(await v.ready).toMatchObject({ ok: true });
    const plugin = (await v.plugin) as StructPlugin;
    const { snapshots, scene } = plugin.models;
    expect(snapshots.steps.value.map((s) => s.key)).toEqual(['red', 'blue']);
    expect(snapshots.title.value).toBe('Two colors');
    expect(snapshots.current.value).toBe('red');
    expect((await plugin.commands.run('snapshot.next')).ok).toBe(true);
    expect(snapshots.current.value).toBe('blue');
    const shown = scene.roots.value;
    expect((await v.update({ session: file.bytes })).ok).toBe(true);
    expect(scene.roots.value).toBe(shown);
    expect(snapshots.current.value).toBe('blue');
    expect(await v.describe()).toContain('structure');
  }, 30_000);

  it('from its address, by its ending; one that is not there is an issue that says so', async () => {
    const file = await saved('tree');
    const real = fetch;
    vi.stubGlobal('fetch', async (from: string | URL | Request) => {
      const url = from instanceof Request ? from.url : String(from);
      if (url.startsWith('data:')) return real(from);
      return url.includes('/there')
        ? new Response(file.bytes as Uint8Array<ArrayBuffer>)
        : new Response('', { status: 404 });
    });
    const v = kept(mount('b', 'https://example.org/there.molsj'));
    expect(await v.ready).toMatchObject({ ok: true });
    const gone = await v.update('https://example.org/gone.molsj');
    expect(gone.ok).toBe(false);
    expect(gone.issues[0].message).toMatch(/404|gone/);
  }, 30_000);
});
