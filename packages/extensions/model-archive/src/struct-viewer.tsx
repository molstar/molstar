/** @jsxImportSource @molstar/ui/dom */
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Model Archive's Struct* viewer part (the package's `_spec`, Viewer part; viewer › Places): lazy. The stub holds the
// places' ids, labels and `when`s (a structure that may have a PAE, read from its model's plain fields: no extension
// code); the stage pane's view, the Scene other row's line and body are chunks loaded with the plugin part.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { LazyStructViewerExtension, StructViewer } from '@molstar/struct-viewer';
import { chunkView } from '@molstar/struct-viewer/places';
import { viewOpen } from '@molstar/ui/shell/layout';
import { PaeGlyph } from './struct/glyph.js';
import { ModelArchiveId, PaeCommandIds, PaePlaceIds } from './struct/types.js';

export { PaeGlyph, PaePlaceIds };

/**
 * Whether a structure may have a PAE, coarse (no extension code): an AlphaFold DB id in its entry id, label or file
 * header, or a ModelCIF listing a pairwise metric or associated files. The loaded part's `applies` is exact.
 */
export function mayHavePae(plugin: StructPlugin, structure: string): boolean {
  const m = plugin.models.scene.structureData(structure)?.model as
    | { entryId: string; label: string; sourceData: { data?: { frame?: { header?: string; categories?: object } } } }
    | undefined;
  const f = m?.sourceData.data?.frame;
  return (
    !!m &&
    (/AF-[A-Z0-9-]+-F\d/i.test(`${m.entryId} ${m.label} ${f?.header}`) ||
      /ma_qa_metric_local_pairwise|ma_entry_associated_files/.test(Object.keys(f?.categories ?? {}).join()))
  );
}

/** One state a key and plugin (or viewer): a view asking again follows the same state. */
const Kept = new WeakMap<object, Map<string, ReadonlyState<boolean>>>();
const kept = (o: object, key: string, make: () => ReadonlyState<boolean>) => {
  let m = Kept.get(o);
  if (!m) Kept.set(o, (m = new Map()));
  let s = m.get(key);
  if (!s) m.set(key, (s = make()));
  return s;
};

/**
 * The row's `when`, the stub's and the loaded row's alike: what is cheaply known (`mayHavePae`) decides whether the row
 * is offered; what only the loaded part knows is the row's `unavailable` (ui tree spec §4).
 */
export const paeWhen = (on: { plugin: StructPlugin; structure: string }) =>
  kept(on.plugin, on.structure, () =>
    derive(on.plugin.models.scene.node(on.structure), () => mayHavePae(on.plugin, on.structure)),
  );

/** Some structure in the scene may have a PAE: the pane is available, its toolbar button shown (before a fetch). */
export const anyPae = (p: StructPlugin) =>
  kept(p, '', () => derive(p.models.scene.roots, (r) => r.some((n) => n.kind === 'structure' && mayHavePae(p, n.id))));
/**
 * The pane is open and on screen (the toolbar button's pressed): a docked pane covered by another panel of its group
 * (Settings) is open on the rail but not shown, and the button brings it back instead of closing it.
 */
const pressed = (v: StructViewer) =>
  kept(v, '', () =>
    derive(
      [v.panes, v.shell.layout],
      (l, layout) => l.includes(PaePlaceIds.pane) && viewOpen(layout, PaePlaceIds.pane),
    ),
  );
const label = 'Predicted aligned error';
const icon = PaeGlyph;

/** Model Archive's viewer part, lazy: compose it in the viewer spec's `extensions` (its plugin part is `ModelArchive`). */
export const ModelArchiveViews: LazyStructViewerExtension = {
  id: ModelArchiveId,
  stub: {
    places: [
      {
        place: 'scene-other-row',
        id: PaePlaceIds.row,
        label: 'PAE',
        icon,
        when: paeWhen,
      },
      {
        place: 'stage-pane',
        id: PaePlaceIds.pane,
        label,
        icon,
        when: (v) => anyPae(v.plugin),
        view: chunkView(() => import('./struct/pane.js').then((m) => m.PaePaneView), 'The PAE plot'),
      },
      {
        place: 'canvas-toolbar',
        id: PaePlaceIds.toolbar,
        label,
        icon,
        group: ModelArchiveId,
        command: PaeCommandIds.show,
        // opens the pane, pressed while it is open, and closes it
        run: (v) =>
          void (pressed(v).value ? v.run('view.close', { pane: PaePlaceIds.pane }) : v.run(PaeCommandIds.show)),
        pressed,
        visible: (v) => anyPae(v.plugin),
      },
      {
        place: 'atom-menu',
        id: PaePlaceIds.atomMenu,
        label: 'Show in PAE',
        icon,
        command: PaeCommandIds.show,
        args: (on) => ({ target: on.target }),
        when: ({ plugin: p, target: t }) =>
          !!p &&
          (typeof t === 'object' && Array.isArray(t.structures)
            ? t.structures.some((r) => mayHavePae(p, r))
            : anyPae(p).value),
      },
    ],
  },
  load: () => import('./struct/viewer.js').then((m) => m.ModelArchiveViewsLoaded),
};
