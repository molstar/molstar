/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The structure side of the sequence link (plugin › Sequence, Link): Seq*'s hover, selection, focus and channels as
// the plugin's commands and models, for one linked structure.

import { Color } from '@molstar/core/util/color';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Location, StructureSide } from '@molstar/seq-viewer/headless';
import type { Ref } from '../../models/scene-types.js';
import { bundleTarget } from '../../selection/pick.js';
import type { StructFeatureContext } from '../../spec.js';
import type { HoverModel } from '../../models/hover.js';
import type { StructHighlightModel } from '../../models/highlight.js';
import type { CanvasModel } from '../canvas/model.js';
import { engineLook, markTonesOf } from '../canvas/look.js';
import { type LinkTable, lociOfTarget, targetOfLoci } from './describe.js';
import type { SequenceSyncLimits } from './config.js';

const soleName = (names: ReadonlySet<string | undefined>) => (names.size === 1 ? [...names][0] : undefined);

const MarkLabels = { primary: 'Marked (primary)', secondary: 'Marked (secondary)' } as const;

/** Seq*'s highlight channels the marks are lit on, by tone (in the look's tones, `CanvasModel.markTones`). */
export const MarkChannels = { primary: 'struct-mark-primary', secondary: 'struct-mark-secondary' } as const;

/**
 * The structure side of the link (plugin › Sequence, Link): Seq*'s hover, selection and focus as the plugin's
 * commands (`hover.set` from the `sequence` surface, `selection.set`, `focus.set`), the plugin's models' changes as
 * Seq*'s targets; what the side itself sent never comes back.
 */
export function structureSide(
  ctx: StructFeatureContext,
  ref: Ref,
  table: LinkTable,
  limits?: { hover: SequenceSyncLimits; select: SequenceSyncLimits },
): StructureSide {
  const run: typeof ctx.commands.run = (...a) => ctx.commands.run(...a);
  const hasHover = 'hover' in ctx.models;
  const loci = (t: Location, gate?: 'hover' | 'select') => lociOfTarget(table, t, gate && limits?.[gate]);
  const person = { origin: 'person' as const };
  return {
    highlight: (t) => {
      if (!hasHover) return;
      const l = t && loci(t, 'hover');
      if (l) void run('hover.set', { target: bundleTarget(ref, l), surface: 'sequence' }, person);
      else void run('hover.clear', { surface: 'sequence' }, person);
    },
    pick: (t, m, count) => {
      // the band's click (plugin › Sequence, Link): a gesture of the `sequence` surface with its atoms, so the
      // pointer input makes them a target at the selection's level and the bindings decide it as they decide the
      // canvas's (plugin › Events › Bindings: a click toggles, Shift extends, Cmd/Ctrl toggles; a double click's
      // second, its count 2, `sequence.dblclick`)
      const l = loci(t, 'select');
      if (!l) return;
      const modifiers = { shift: m.shift, control: m.mod, meta: false, alt: m.alt };
      ctx.input.gesture({ surface: 'sequence', gesture: 'click', loci: l, modifiers, count });
    },
    select: (t) => {
      // what Seq* selects itself (a drag, a key): the band's part of the selection; a click is `pick`'s
      const l = t && loci(t, 'select');
      if (l) void run('selection.set', { target: bundleTarget(ref, l) }, person);
      // a click on nothing clears the selection of any kind (plugin › Selection › A selection of any kind)
      else if (!ctx.models.selection.isEmpty) void run('selection.clear', {}, person);
    },
    focus: (t) => {
      const l = loci(t);
      if (l) void run('focus.set', { target: bundleTarget(ref, l) }, person);
    },
    onHover: (fn) => {
      if (!hasHover) return () => {};
      const hover = ctx.models.hover as HoverModel;
      const off = hover.current.listen((h) => {
        // the band's own hover is never sent back
        if (h?.surface === 'sequence') return;
        const l = h ? hover.loci() : undefined;
        fn(l && l.structure === table.structure ? targetOfLoci(table, l) : null);
      });
      return off;
    },
    onSelect: (fn) => {
      const off = ctx.models.selection.parts.listen((parts) => {
        const l = (parts as ReadonlyMap<Ref, StructureElement.Loci>).get(ref);
        // what Seq* sent, back from the plugin, is the link's to drop (its echoes by value)
        fn(l ? targetOfLoci(table, l) : null);
      });
      return off;
    },
    // the marks (a PAE box's ranges) lit in their tones, on Seq*'s channels `MarkChannels`; the primary where both
    ...('highlight' in ctx.models
      ? {
          onChannel: (
            fn: (
              channel: string,
              target: ReturnType<typeof targetOfLoci> | null,
              look?: { color?: string; label?: string },
            ) => void,
          ) => {
            const marks = (ctx.models.highlight as StructHighlightModel).marks;
            // the look's tones (the canvas's, plugin › Canvas › Look and device), else the engine's defaults
            const tones = (ctx.models as { canvas?: CanvasModel }).canvas?.markTones();
            const defaults = tones ? undefined : markTonesOf(engineLook());
            const send = () => {
              const map = marks.value;
              const colors = tones?.value ?? defaults!;
              const by: { primary?: StructureElement.Loci; secondary?: StructureElement.Loci } = {};
              // a tone's names: the owners' (a mark's `name`); one name, shared by all its marks, labels it, else the generic
              const names: { primary: Set<string | undefined>; secondary: Set<string | undefined> } = {
                primary: new Set(),
                secondary: new Set(),
              };
              for (const list of map.values())
                for (const m of list) {
                  let l: StructureElement.Loci | undefined;
                  try {
                    l = ctx.targets.resolveLoci(m.target).loci.get(ref);
                  } catch {
                    continue;
                  }
                  if (!l || StructureElement.Loci.isEmpty(l)) continue;
                  names[m.tone].add(m.name);
                  const had = by[m.tone];
                  by[m.tone] = had ? StructureElement.Loci.union(had, l) : l;
                }
              if (by.primary && by.secondary) by.secondary = StructureElement.Loci.subtract(by.secondary, by.primary);
              for (const tone of ['primary', 'secondary'] as const) {
                const l = by[tone];
                const t = l && !StructureElement.Loci.isEmpty(l) ? targetOfLoci(table, l) : null;
                fn(MarkChannels[tone], t, {
                  color: Color.toHexStyle(Color(colors[tone])),
                  label: soleName(names[tone]) ?? MarkLabels[tone],
                });
              }
            };
            send();
            const offs = [marks.listen(send), tones?.listen(send)];
            return () => {
              for (const off of offs) off?.();
            };
          },
        }
      : {}),
    onFocus: (fn) => {
      const off = ctx.models.focus.current.listen((f) => {
        if (!f || !ctx.models.focus.structures.value.includes(ref)) return;
        try {
          const l = ctx.targets.resolveLoci(f.target).loci.get(ref);
          const t = l && targetOfLoci(table, l);
          if (t) fn(t);
        } catch {
          // a focus that resolves to nothing here: nothing to show
        }
      });
      return off;
    },
  };
}
