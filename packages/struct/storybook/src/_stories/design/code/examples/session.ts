/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The the session design's code mocks: save and open, a headless v5 translation, an extension's translator, snapshots.
// Imports are the package's; `../api/index.js` holds only what it lacks (the viewer, `loci`, stock formats).

import {
  type StructPluginSpec,
  createStructPlugin,
  type StructExtension,
  type StructPlugin,
} from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { type SessionKind, type V5Translator } from '@molstar/struct-plugin/session/types';
import { type LinkCommand } from '@molstar/struct-plugin/features/snapshots/index';
import { sessionCodecs, translateV5 } from '@molstar/struct-plugin/session/io';

declare const text: string;
declare const composition: { v5Translators: readonly V5Translator[] };
declare const MembraneOrientationKind: SessionKind;

export async function exampleSession(plugin: StructPlugin) {
  // Save: a command; the archive is the default when anything is held.
  const saved = await plugin.commands.run('session.save', {
    form: 'archive',
    include: ['data', 'scene', 'behaviors', 'sequences', 'selections', 'camera'],
  });
  // → { ok: true, value: { name: '1cbs.molsx', bytes: Uint8Array, issues: [] } }

  // Open: any source; the report says what could not be made.
  if (!saved.ok || !saved.value) return;
  const report = await plugin.commands.run('session.open', { file: saved.value });
  // → { ok: true, value: { opened: true, cells: 42, placeholders: 0, issues: [...] } }

  // Headless translation, e.g. in a converter script.
  const { session, issues } = translateV5(JSON.parse(text), { translators: composition.v5Translators });
  const json = sessionCodecs.json.encode(session);

  // Snapshots: a step is a patch over the levels it includes.
  await plugin.commands.run('snapshot.add', { title: 'Binding site', include: ['data', 'camera'] });
  await plugin.commands.run('snapshot.apply', { key: 'binding-site' }); // viewing: no undo step
  const steps = plugin.models.snapshots.steps.value; // read-only, reactive
  return { report, issues, json, steps };
}

export async function exampleSnapshotLinks(plugin: StructPlugin) {
  // A step's on-load links come back, read through the link table; the host runs each as origin `link`.
  const shown = await plugin.commands.run('snapshot.next');
  const onLoad: readonly LinkCommand[] = shown.ok ? (shown.value?.onLoad ?? []) : [];
  for (const c of onLoad) await plugin.commands.run(c.id, c.args as never, { origin: 'link' });

  // @ts-expect-error `onLoad` is the commands themselves, not their ids.
  const ids: readonly string[] = shown.ok ? (shown.value?.onLoad ?? []) : [];
  return ids;
}

// A private archive keeps a URL asset's request headers; by default they never travel in a shared file.
export function privateArchiveSpec(): StructPluginSpec {
  return { ...DefaultStructPluginSpec(), config: { session: { keepRequestHeaders: true } } };
}

export async function badConfig() {
  return createStructPlugin({
    ...DefaultStructPluginSpec(),
    // @ts-expect-error `keepRequestHeaders` is on or off.
    config: { session: { keepRequestHeaders: 'yes' } },
  });
}

// An extension registers its translator with its kinds.
export const AnvilExtension: StructExtension = {
  id: 'anvil',
  title: 'Membrane orientation',
  session: {
    kinds: [MembraneOrientationKind],
    translate: [
      {
        v5: 'ms-plugin.membrane-orientation-3d',
        to: (cell, ctx) => ctx.node('anvil:membrane-orientation', cell.params),
      },
    ],
  },
};
