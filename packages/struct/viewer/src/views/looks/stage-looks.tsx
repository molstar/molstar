/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The looks over the canvas (viewer › Looks): the legends of the themes in use in the stage's top-right column (the
// stage's `topRight`, under the hover label's `top-right` place: one stacked column, never overlapping), each on a
// neutral raised surface (the same in both UI themes), at most `viewerSpec.legends.max`; and while a preset's row rests
// in the menu, its chip ("Preview: <title>") first. Shown while `legendsShown` (the person's `view.legends`); a legend
// folds to its title (the ui Legend's own), its fold kept per theme. Only a legend's title takes the pointer.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { Legend } from '@molstar/ui/components/legend/legend';
import { For, Show } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { PresetPreview, ThemeLegend } from '@molstar/struct-plugin/default';
import { legendView } from './looks-model.js';
import { legendsShown, type StructViewerLegendsSpec } from './legends-shown.js';
import { legendFold } from './theme-help.js';
import { framePiece } from '../../frame.js';
import type { StructViewer } from '../../viewer.js';

interface LookMenuModels {
  readonly lookMenu?: {
    readonly legends: ReadonlyState<readonly ThemeLegend[]>;
    readonly ownLegends: ReadonlyState<readonly ThemeLegend[]>;
    readonly preview: ReadonlyState<PresetPreview | undefined>;
  };
}

/**
 * The corner's legends as the legend draws them: the first `max`, each titled by its theme; while they are off, the ones
 * shown by themselves (`representation.set-legend`).
 */
export function cornerLegends(plugin: StructPlugin, spec: StructViewerLegendsSpec = {}) {
  const looks = (plugin.models as unknown as LookMenuModels).lookMenu;
  if (!looks) return undefined;
  const max = spec.max ?? 3;
  return derive(
    [looks.legends, looks.ownLegends, legendsShown(plugin, spec)],
    (list, own, all) =>
      (all ? list : own)
        .map((l) => ({ id: l.id, theme: l.theme, title: l.label, ...legendView(l.legend) }))
        // a legend with no entries is never drawn (an empty card says nothing)
        .filter((l) => l.items.length > 0 || l.ramps.length > 0)
        .slice(0, max),
    // the same legends again (the engine's data changed, not the colors): nothing is drawn again
    (a, b) => JSON.stringify(a) === JSON.stringify(b),
  );
}

/**
 * Whether the stage's top right is in use (viewer › Stage): legends show there, or the hover label is placed
 * there. A floating pane opens elsewhere then.
 */
export function topRightOccupied(plugin: StructPlugin, spec: StructViewerLegendsSpec = {}, hoverTopRight = false) {
  const legends = cornerLegends(plugin, spec);
  return (): boolean => hoverTopRight || (legends?.value.length ?? 0) > 0;
}

/** A legend as the corner shows it. */
export type CornerLegend = NonNullable<ReturnType<typeof cornerLegends>>['value'][number];

export function StageLooks(props: { plugin: StructPlugin; spec?: StructViewerLegendsSpec; viewer?: StructViewer }) {
  const { plugin, viewer } = props;
  const looks = (plugin.models as unknown as LookMenuModels).lookMenu;
  if (!looks) return null;
  const id = 'core.frame.legends';
  const legends = viewer?.places.pieces.out(id) ? undefined : cornerLegends(plugin, props.spec);
  const preview = derive(looks.preview, (p) =>
    p ? (p.skipped ? `${p.title}: ${p.skipped}` : `Preview: ${p.title}`) : undefined,
  );
  const own = (list: NonNullable<typeof legends>) => (
    <For each={list} by={(l) => l.id}>
      {(l) => (
        <div data-struct-legend={l.id}>
          <Legend title={l.title} items={l.items} ramps={l.ramps} folded={legendFold(plugin, l.theme)} />
        </div>
      )}
    </For>
  );
  return (
    <div data-struct-looks="">
      <Show when={preview}>{(text) => <div data-struct-preview-chip="">{text}</div>}</Show>
      {!legends ? null : viewer ? framePiece(viewer, id, legends, () => own(legends)) : own(legends)}
    </div>
  );
}
