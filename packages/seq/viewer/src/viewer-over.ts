/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ReadonlyState } from '@molstar/core/reactive';
import { configValue, SeqCoreConfig, type SeqConfigItem, type SeqContext } from '@molstar/seq-core/context';
import type { Want, Wanter } from '@molstar/seq-core/data';
import type { RenderConfig } from '@molstar/seq-core/render';
import type { ResolvedView } from '@molstar/seq-core/view';
import type { ViewerConfig } from './config.js';
import type { SeqViewer } from './viewer.js';

// A viewer over another's document (_spec/composition.md "Composition", Over another viewer): what it borrows of the
// first, with its own settings over the first's.

/** What a viewer stands over (`SeqViewerSpec.over`). */
export interface SeqViewerOver {
  /** The viewer whose document, data, selection and highlights this one shows; it ends with it. */
  readonly viewer: SeqViewer;
  /**
   * The view it shows, resolved over the first's model (`viewer.view.model`) at an address no view of the spec has:
   * derived from the first's (`viewer.view.resolved`), so the two change together. Undefined: nothing is shown.
   */
  readonly view: ReadonlyState<ResolvedView | undefined>;
  /**
   * A layer's key in this view as the first's view says it: a value has one color in both, by the first's held domains
   * (`RendererOptions.domains`). Absent: the same key.
   */
  viewKey?(key: string): string;
  /**
   * What its hover lights: the `item` pointed at (the default, as any viewer), or the `position` alone (an item is mostly
   * longer than a lens's window: its outline would be a frame round the whole picture). Its `HoverModel` keeps the item.
   */
  readonly lights?: 'item' | 'position';
  /**
   * Asks the store for what a layout wants (none: nothing is shown); absent: at once, each layout's. `now`: whoever waits
   * for the picture (`settle`) cannot wait for a pointer's rest.
   */
  ask?(wanter: Wanter, wants: readonly Want[], now: boolean): void;
}

type Pairs = readonly (readonly [SeqConfigItem<any>, unknown])[] | undefined;

const isRecord = (v: unknown): v is Record<string, unknown> => !!v && typeof v === 'object' && !Array.isArray(v);

/** `base` with `over`'s fields, a record's items merged (as `viewerConfig` and `renderConfig` do over the defaults). */
function merged<T extends object>(base: T, over: object): T {
  const out = { ...base } as Record<string, unknown>;
  for (const [k, v] of Object.entries(over)) out[k] = isRecord(v) && isRecord(out[k]) ? merged(out[k], v) : v;
  return out as T;
}

/**
 * The first's context as it stands, an extension registered late included, drawn with `config`'s render settings over
 * its own; `retire` leaves it.
 */
export function borrowedContext(of: SeqContext, config: Pairs): SeqContext {
  const over = configValue(config, SeqCoreConfig.render);
  let base: RenderConfig | undefined;
  let own: RenderConfig | undefined;
  return Object.create(of, {
    renderConfig: {
      get: () => {
        if (base !== of.renderConfig) {
          base = of.renderConfig;
          // a width given and no column rule: that width, fixed (as `renderConfig`)
          const fixed = over?.labelWidth !== undefined && over.labelColumn === undefined;
          own = over ? merged(base, fixed ? { ...over, labelColumn: { measure: false } } : over) : base;
        }
        return own!;
      },
    },
    // the corners are the first's too
    _round: { value: () => undefined },
    retire: { value: () => undefined },
  }) as SeqContext;
}

/** The first's settings with `config`'s viewer items over them. */
export function borrowedConfig(of: ViewerConfig, config: Pairs): ViewerConfig {
  const over: Record<string, Record<string, unknown>> = {};
  for (const [item, value] of config ?? []) {
    const dot = item.key.indexOf('.');
    const group = item.key.slice(0, dot);
    if (dot > 0 && Object.hasOwn(of, group)) (over[group] ??= {})[item.key.slice(dot + 1)] = value;
  }
  return merged(of, over);
}
