/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readdirSync, readFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { manualClock } from '@molstar/struct-plugin/testing';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { type ExtensionEntry, ExtensionEntries, type ExtensionKey } from '../src/_stories/support/extension-entries.js';
import { createRealPlugin, type RealPlugin } from '../src/_stories/support/real-plugin.js';

// The headless twin of `Viewer/Extensions/*`: the stories compose their extension from `ExtensionEntries` (the app's
// composition), so a story cannot lose its extension silently. Each entry's plugin part composes (its commands known
// before the part loads, its id listed), its viewer part declares the places its stories open, and every entry has its
// stories (a file under `src/_stories/viewer` with the entry's title that names it).

const here = dirname(fileURLToPath(import.meta.url));
const stories = join(here, '..', 'src', '_stories', 'viewer');
const entries = Object.entries(ExtensionEntries) as [ExtensionKey, ExtensionEntry][];

/** The plugin the app composes with every entry's plugin part (one plugin for the file; Model Archive's two entries share one). */
let all: RealPlugin;
let bare: RealPlugin;
beforeAll(async () => {
  const parts = [...new Map(entries.map(([, e]) => [e.id, e.plugin])).values()];
  all = await createRealPlugin({
    clock: manualClock(),
    spec: (base) => ({ ...base, extensions: [...(base.extensions ?? []), ...parts] }),
  });
  bare = await createRealPlugin({ clock: manualClock() });
});
afterAll(async () => {
  await all?.dispose();
  await bare?.dispose();
});

describe('the extensions of the stories', () => {
  it.each(entries)('%s: its plugin part is composed, its commands known before it loads', (_key, entry) => {
    expect(all.plugin.extensions.list.value.map((e) => e.id)).toContain(entry.id);
    for (const id of entry.commands ?? []) expect(all.surface.commands.has(id), id).toBe(true);
  });

  it('a plugin without the extension does not know what the stories need (the check is not vacuous)', () => {
    for (const [, entry] of entries) {
      expect(bare.plugin.extensions.list.value.map((e) => e.id)).not.toContain(entry.id);
      for (const id of entry.commands ?? []) expect(bare.surface.commands.has(id), id).toBe(false);
    }
  });

  it.each(entries.filter(([, e]) => e.viewer))(
    '%s: its viewer part declares the places its stories open',
    (_key, entry) => {
      const viewer = entry.viewer as unknown as {
        id: string;
        places?: readonly { place: string }[];
        stub?: { places?: readonly { place: string }[] };
      };
      expect(viewer.id).toBe(entry.id);
      const places = (viewer.stub?.places ?? viewer.places ?? []).map((p) => p.place);
      for (const place of entry.places ?? []) expect(places, place).toContain(place);
    },
  );

  it.each(entries)('%s: has its stories under Viewer/Extensions', (_key, entry) => {
    const title = `title: 'Viewer/Extensions/${entry.name}'`;
    const file = readdirSync(stories)
      .filter((f) => f.endsWith('.stories.tsx'))
      .find((f) => readFileSync(join(stories, f), 'utf8').includes(title));
    expect(file, title).toBeDefined();
  });
});
