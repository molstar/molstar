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
import type { LazyStructViewerExtension, SceneOtherRowOn, StructViewer } from '@molstar/struct-viewer';
import { chunkView } from '@molstar/struct-viewer/places';
import { ModelArchiveId, PaeCommandIds, PaePlaceIds } from './struct/types.js';

export { PaePlaceIds };

/** An AlphaFold DB id (`AF-P69905-F1`). */
const AfdbId = /AF-[A-Z0-9]+(?:-\d+)?-F\d+/i;

type Frame = { readonly header?: string; readonly categories?: Readonly<Record<string, unknown>> };
type PlainModel = {
  readonly entryId?: string;
  readonly label?: string;
  readonly sourceData?: { readonly data?: { readonly frame?: Frame } };
};

/**
 * Whether a structure may have a PAE, coarse (no extension code): an AlphaFold DB id in its entry id, label or file
 * header, or a ModelCIF listing a pairwise metric or associated files. The loaded part's `applies` is exact.
 */
export function mayHavePae(plugin: StructPlugin, structure: string): boolean {
  const s = plugin.models.scene.structureData(structure) as { readonly model?: PlainModel } | undefined;
  const m = s?.model;
  if (!m) return false;
  const frame = m.sourceData?.data?.frame;
  if ([m.entryId, m.label, frame?.header].some((t) => !!t && AfdbId.test(t))) return true;
  const c = frame?.categories;
  return !!c && ('ma_qa_metric_local_pairwise' in c || 'ma_entry_associated_files' in c);
}

const Coarse = new WeakMap<object, Map<string, ReadonlyState<boolean>>>();

/** The stub row's `when`: one state a plugin and structure, asked again as its node changes (a load, a replace). */
export function coarseWhen(on: SceneOtherRowOn): ReadonlyState<boolean> {
  let byRef = Coarse.get(on.plugin);
  if (!byRef) Coarse.set(on.plugin, (byRef = new Map()));
  let s = byRef.get(on.structure);
  if (!s)
    byRef.set(
      on.structure,
      (s = derive(on.plugin.models.scene.node(on.structure), () => mayHavePae(on.plugin, on.structure))),
    );
  return s;
}

const Any = new WeakMap<object, ReadonlyState<boolean>>();

/** Some structure in the scene may have a PAE: the pane is available and its toolbar button shown (before a fetch). */
export function anyPae(plugin: StructPlugin): ReadonlyState<boolean> {
  let s = Any.get(plugin);
  if (!s)
    Any.set(
      plugin,
      (s = derive(plugin.models.scene.roots, (roots) =>
        roots.some((n) => n.kind === 'structure' && mayHavePae(plugin, n.id)),
      )),
    );
  return s;
}

const Pressed = new WeakMap<object, ReadonlyState<boolean>>();
const pressed = (viewer: StructViewer) => {
  let s = Pressed.get(viewer);
  if (!s) Pressed.set(viewer, (s = derive(viewer.panes, (l) => l.includes(PaePlaceIds.pane))));
  return s;
};

const label = 'Predicted aligned error';

/** Model Archive's viewer part, lazy: compose it in the viewer spec's `extensions` (its plugin part is `ModelArchive`). */
export const ModelArchiveViews: LazyStructViewerExtension = {
  id: ModelArchiveId,
  stub: {
    places: [
      { place: 'scene-other-row', id: PaePlaceIds.row, label: 'PAE', icon: 'layout-grid', when: coarseWhen },
      {
        place: 'stage-pane',
        id: PaePlaceIds.pane,
        label,
        icon: 'layout-grid',
        when: (v) => anyPae(v.plugin),
        view: chunkView(() => import('./struct/pane.js').then((m) => m.PaePaneView), 'The PAE plot'),
      },
      {
        place: 'canvas-toolbar',
        id: PaePlaceIds.toolbar,
        label,
        icon: 'panel-right',
        group: 'model-archive',
        command: PaeCommandIds.show,
        // the button opens the pane, pressed while it is open, and closes it
        run: (v) =>
          void (pressed(v).value ? v.run('view.close', { pane: PaePlaceIds.pane }) : v.run(PaeCommandIds.show)),
        pressed,
        visible: (v) => anyPae(v.plugin),
      },
      {
        place: 'atom-menu',
        id: PaePlaceIds.atomMenu,
        label: 'Show in PAE',
        icon: 'layout-grid',
        command: PaeCommandIds.show,
        args: (on) => (on.target !== undefined ? { target: on.target } : {}),
        when: (on) => {
          const p = on.plugin;
          const s = typeof on.target === 'object' ? on.target.structures : undefined;
          if (!p) return false;
          return Array.isArray(s) ? s.some((r) => mayHavePae(p, r)) : anyPae(p).value;
        },
      },
    ],
  },
  load: () => import('./struct/viewer.js').then((m) => m.ModelArchiveViewsLoaded),
};
