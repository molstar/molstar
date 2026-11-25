/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `hover` feature (plugin › Interaction): `plugin.models.hover` (one hover target from every surface) and
// `plugin.models.highlight` (channels and marks), the label-line registry with the core's lines, the `hover.*` and
// `highlight.*` commands (transient: never a step), and the one 3D highlight written once a frame however many
// changes came (coalesced; `settle` waits for it). The canvas's hover reaches it through the pointer input.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PluginContext } from '@molstar/plugin/context';
import type { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand } from '../../commands/types.js';
import type { PendingWork, SettleSource } from '../../engine/settle.js';
import type { InteractionSurface } from '../../events/types.js';
import { HighlightModel, type StructHighlightModel } from '../../models/highlight.js';
import { HoverModel, type StructHoverModel } from '../../models/hover.js';
import { LabelRegistry } from '../../models/hover-labels.js';
import { optional, Unchanged } from '../../models/scene-edit.js';
import type { StructTargetReader } from '../../selection/reader.js';
import type { Target, TargetInput } from '../../selection/types.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import { CoreLabels, engineLabels } from './labels.js';

declare module '../../commands/types.js' {
  interface StructModels {
    /** What is hovered, per surface and view (plugin › Interaction). */
    readonly hover: StructHoverModel;
    /** Lit targets by channel, marks by owner (plugin › Interaction › Channels). */
    readonly highlight: StructHighlightModel;
  }
}

declare module '../../commands/table.js' {
  interface StructCommandTable {
    /** A surface without a canvas pointer (a row, the band, a plot's crosshair) or a host sets the hover. */
    'hover.set': Cmd<{ target: TargetInput | null; surface?: string }>;
    /** A surface's hover, or every surface's. */
    'hover.clear': Cmd<{ surface?: string }>;
    'highlight.set': Cmd<{ channel: string; target: TargetInput }>;
    /** A channel, or every commanded channel. */
    'highlight.clear': Cmd<{ channel?: string }>;
    /** A plot's box: one owner, two tones. */
    'highlight.mark': Cmd<{ owner: string; target: TargetInput; tone?: 'primary' | 'secondary'; dim?: boolean }>;
    /** Closing a pane clears its owner's marks. */
    'highlight.unmark': Cmd<{ owner: string; target?: TargetInput }>;
  }
}

/** Internal: the hover model with its writes (the commands', the pointer's). */
interface Models {
  readonly hover: HoverModel;
  readonly highlight: HighlightModel;
}

const read = (targets: StructTargetReader, input: TargetInput): Target =>
  typeof input === 'string' ? targets.read(input) : input;

function hoverCommands(ctx: StructFeatureContext): StructCommand[] {
  const m = () => ctx.models as unknown as Models;
  const target = () => PD.Value<TargetInput>('selection');
  const base = { category: 'Highlight', effect: 'transient', safe: true, record: false } as const;
  const changed = (yes: boolean, message: string) => (yes ? { changed: true, message } : Unchanged(message));
  return [
    {
      ...base,
      id: 'hover.set',
      title: 'Hover',
      params: () => ({ target: PD.Value<TargetInput | null>(null), surface: optional(PD.Text('command')) }),
      run: async (a: { target: TargetInput | null; surface?: string }) => {
        const t = a.target === null ? undefined : read(ctx.targets as StructTargetReader, a.target);
        return changed(m().hover.set(a.surface ?? 'command', t), t ? 'Hovered' : 'Hover left');
      },
    },
    {
      ...base,
      id: 'hover.clear',
      title: 'Clear the hover',
      params: () => ({ surface: optional(PD.Text('command')) }),
      run: async (a: { surface?: string }) => changed(m().hover.clear(a.surface), 'Hover left'),
    },
    {
      ...base,
      id: 'highlight.set',
      title: 'Highlight',
      params: () => ({ channel: PD.Text('preview'), target: target() }),
      run: async (a: { channel: string; target: TargetInput }) =>
        changed(
          m().highlight.set(a.channel, read(ctx.targets as StructTargetReader, a.target)),
          `Highlighted (${a.channel})`,
        ),
    },
    {
      ...base,
      id: 'highlight.clear',
      title: 'Clear a highlight',
      params: () => ({ channel: optional(PD.Text('preview')) }),
      run: async (a: { channel?: string }) => changed(m().highlight.clear(a.channel), 'Highlight cleared'),
    },
    {
      ...base,
      id: 'highlight.mark',
      title: 'Mark',
      params: () => ({
        owner: PD.Text('host'),
        target: target(),
        tone: optional(PD.Select<'primary' | 'secondary'>('primary', PD.arrayToOptions(['primary', 'secondary']))),
        dim: optional(PD.Boolean(false)),
      }),
      run: async (a: { owner: string; target: TargetInput; tone?: 'primary' | 'secondary'; dim?: boolean }) =>
        changed(
          m().highlight.mark(a.owner, read(ctx.targets as StructTargetReader, a.target), a.tone, a.dim),
          'Marked',
        ),
    },
    {
      ...base,
      id: 'highlight.unmark',
      title: 'Unmark',
      params: () => ({ owner: PD.Text('host'), target: optional(target()) }),
      run: async (a: { owner: string; target?: TargetInput }) =>
        changed(
          m().highlight.unmark(
            a.owner,
            a.target === undefined ? undefined : read(ctx.targets as StructTargetReader, a.target),
          ),
          'Unmarked',
        ),
    },
  ] as StructCommand[];
}

/**
 * The one 3D highlight (plugin › Interaction › Channels): the channel of the highest priority, its atoms written to
 * the engine's highlight mark once a frame (a microtask) however many changes came, only when what wins changed.
 */
export function highlightMarks(
  engine: PluginContext,
  models: Models,
  targets: StructTargetReader,
  priorityOf: (channel: string) => number,
  settle: { add(source: SettleSource): () => void },
): () => void {
  let scheduled = false;
  let disposed = false;
  let written = '';
  const listeners = new Set<() => void>();
  const lociOf = (t: Target): StructureElement.Loci[] => {
    try {
      return [...targets.resolveLoci(t).loci.values()];
    } catch {
      return [];
    }
  };
  const flush = () => {
    scheduled = false;
    if (disposed) return;
    const { hover, highlight } = models;
    // what wins: the hover (its version), a commanded channel or a mark (by their version)
    let best: { key: string; loci: () => StructureElement.Loci[] } | undefined;
    let top = -Infinity;
    if (hover.current.value) {
      top = priorityOf('hover');
      best = { key: `hover|${hover.version}`, loci: () => [hover.loci()].filter((l) => !!l) };
    }
    for (const [channel, t] of highlight.own) {
      const p = priorityOf(channel);
      if (p > top) [top, best] = [p, { key: `${channel}|${highlight.version}`, loci: () => lociOf(t) }];
    }
    const marks = priorityOf('marks');
    if (marks > top)
      for (const [owner, list] of highlight.marks.value)
        if (list.length) {
          [top, best] = [
            marks,
            { key: `marks.${owner}|${highlight.version}`, loci: () => list.flatMap((x) => lociOf(x.target)) },
          ];
          break;
        }
    const key = best?.key ?? '';
    if (key !== written) {
      written = key;
      const h = engine.managers.interactivity?.lociHighlights;
      if (h) {
        h.clearHighlights(true);
        for (const loci of best?.loci() ?? []) h.highlight({ loci }, false);
        if (!best) h.clearHighlights();
      }
    }
    for (const fn of listeners) fn();
  };
  const schedule = () => {
    if (scheduled) return;
    scheduled = true;
    queueMicrotask(flush);
    for (const fn of listeners) fn();
  };
  const offs = [models.highlight.channels.listen(schedule), models.highlight.marks.listen(schedule)];
  const offSettle = settle.add({
    collect(out: PendingWork[]) {
      if (scheduled) out.push({ kind: 'derived', label: 'highlight: marks' });
    },
    onChange(fn) {
      listeners.add(fn);
      return () => listeners.delete(fn);
    },
  });
  return () => {
    disposed = true;
    for (const off of offs) off();
    offSettle();
  };
}

export const Hover: StructFeature = {
  id: 'hover',
  title: 'Hover and highlight',
  labels: CoreLabels,
  models(ctx) {
    const config = ctx.config.interaction;
    const labels = new LabelRegistry([...ctx.labels, engineLabels(ctx.engine)], config.labels, (issue) =>
      ctx.report(issue),
    );
    const hover = new HoverModel({
      engine: ctx.engine,
      targets: ctx.targets as StructTargetReader,
      labels,
      events: ctx.input,
      granularity: () => config.granularity.hover,
      numbering: ctx.config.targets.numbering,
      viewId: ctx.config.views.defaultId,
    });
    const highlight = new HighlightModel(hover);
    hover.onChange = () => highlight.hoverChanged();
    return { hover, highlight };
  },
  commands: hoverCommands,
  init(ctx) {
    const models = ctx.models as unknown as Models;
    const input = ctx.input;
    input.hoverSink = (e) => models.hover.fromEngine(e);
    input.labelOf = (target: Target | undefined, surface: InteractionSurface) =>
      target ? models.hover.labelOf(target, surface) : '';
    const channels = ctx.config.interaction.channels;
    const off = highlightMarks(
      ctx.engine,
      models,
      ctx.targets as StructTargetReader,
      (c) => channels[c]?.priority ?? 0,
      ctx.settle,
    );
    return () => {
      off();
      input.hoverSink = undefined;
      input.labelOf = undefined;
      models.hover.dispose();
    };
  },
};
