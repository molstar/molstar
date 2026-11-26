/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The looks over the canvas (viewer › Looks): the legends of the themes in use in the stage's top-right column (the
// stage's `topRight`, under the hover label's `top-right` place: one stacked column, never overlapping), each on a
// neutral raised surface (the same in both UI themes), at most `viewerSpec.legends.max`; and while a preset's row rests
// in the menu, its chip ("Preview: <title>") first. Nothing takes the pointer.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { Legend } from '@molstar/ui/components/legend/legend';
import { For, Show } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { PresetPreview, ThemeLegend } from '@molstar/struct-plugin/default';
import { legendView } from './looks-model.js';

/** `viewerSpec.legends`: whether the corner shows the legends (default on), and how many at most (3). */
export interface StructViewerLegendsSpec {
  readonly show?: boolean;
  readonly max?: number;
}

interface LookMenuModels {
  readonly lookMenu?: {
    readonly legends: ReadonlyState<readonly ThemeLegend[]>;
    readonly preview: ReadonlyState<PresetPreview | undefined>;
  };
}

/** The corner's legends as the legend draws them: the first `max`, each titled by its theme. */
export function cornerLegends(plugin: StructPlugin, spec: StructViewerLegendsSpec = {}) {
  const looks = (plugin.models as unknown as LookMenuModels).lookMenu;
  if (!looks || spec.show === false) return undefined;
  const max = spec.max ?? 3;
  return derive(looks.legends, (list) =>
    list.slice(0, max).map((l) => ({ id: l.id, title: l.label, ...legendView(l.legend) })),
  );
}

/**
 * Whether the stage's top right is in use (viewer › Over the canvas): legends show there, or the hover label is placed
 * there. A floating pane opens elsewhere then.
 */
export function topRightOccupied(plugin: StructPlugin, spec: StructViewerLegendsSpec = {}, hoverTopRight = false) {
  const looks = (plugin.models as unknown as LookMenuModels).lookMenu;
  const shown = !!looks && spec.show !== false && (spec.max ?? 3) > 0;
  return (): boolean => hoverTopRight || (shown && looks!.legends.value.length > 0);
}

export function StageLooks(props: { plugin: StructPlugin; spec?: StructViewerLegendsSpec }) {
  const looks = (props.plugin.models as unknown as LookMenuModels).lookMenu;
  if (!looks) return null;
  const legends = cornerLegends(props.plugin, props.spec);
  const preview = derive(looks.preview, (p) =>
    p ? (p.skipped ? `${p.title}: ${p.skipped}` : `Preview: ${p.title}`) : undefined,
  );
  return (
    <div data-struct-looks="">
      <Show when={preview}>{(text) => <div data-struct-preview-chip="">{text}</div>}</Show>
      {legends ? (
        <For each={legends} by={(l) => l.id}>
          {(l) => (
            <div data-struct-legend={l.id}>
              <Legend title={l.title} items={l.items} ramps={l.ramps} />
            </div>
          )}
        </For>
      ) : null}
    </div>
  );
}
