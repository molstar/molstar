// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A session and a layout a person kept with the build before the viewer and a page's panels had one host open as they did
// then (viewer › Hosts › One host): both, and what they opened as, are recorded from that build (`master-session.json`).

import { readFileSync } from 'node:fs';
import { Blob as NodeBlob } from 'node:buffer';
import { resolve } from 'node:path';
import type { StructPlugin } from '@molstar/struct-plugin';
import { expect, it, vi } from 'vitest';
import { defaultPlugin, mountViewer } from './fixture.js';
import { type KeptLayout, open, shown } from './kept-layouts.js';

const recorded = JSON.parse(readFileSync(resolve(import.meta.dirname, 'master-session.json'), 'utf8')) as KeptLayout & {
  /** Its archive, in base64. */
  readonly session: string;
  readonly scene: unknown;
};

/** What a scene is: its cells, what is loaded, the story. */
const sceneOf = (plugin: StructPlugin) => ({
  cells: [...plugin.host.engine.state.data.cells.values()].map((c) => [
    c.transform.transformer.id,
    c.status,
    c.obj?.label ?? null,
    c.state.isHidden ?? false,
  ]),
  roots: plugin.models.scene.roots.value.map((r) => r.label),
  steps: plugin.models.snapshots.steps.value.map((s) => [s.key, s.title, s.description]),
});

it('a session and a layout the build before kept open as they did in it', async () => {
  // jsdom's cannot be read as a stream
  vi.stubGlobal('Blob', NodeBlob);
  const plugin = await defaultPlugin();
  const { opened } = await open(plugin, recorded.kept);
  expect(shown(opened)).toEqual(shown(recorded.opened));
  const { close } = await mountViewer(plugin);
  const bytes = new Uint8Array(Buffer.from(recorded.session, 'base64'));
  const r = await plugin.commands.run('session.open', { data: bytes }, { origin: 'person' });
  expect(r.ok ? 'ok' : r.message).toBe('ok');
  await plugin.settle();
  expect(sceneOf(plugin)).toEqual(recorded.scene);
  await close();
  await plugin.dispose();
});
