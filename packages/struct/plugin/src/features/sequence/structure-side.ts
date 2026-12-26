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
import { moveLoci } from '../../selection/places.js';
import { sameStructure } from '../../selection/identity.js';
import { bundleTarget } from '../../selection/pick.js';
import type { Target } from '../../selection/types.js';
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

/** Seq*'s highlight channel what is focused is marked on, in the theme's accent. */
export const FocusChannel = 'struct-focus';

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
  /** A description of the structure, whose selection is the plugin's; a loaded SeqViewSpec keeps its own until told. */
  described = false,
): StructureSide & { readonly selects: () => boolean } {
  const run: typeof ctx.commands.run = (...a) => ctx.commands.run(...a);
  const hasHover = 'hover' in ctx.models;
  let selects = false;
  /** Tells the band that nothing is selected. */
  let emptied: (() => void) | undefined;
  const loci = (t: Location, gate?: 'hover' | 'select') => lociOfTarget(table, t, gate && limits?.[gate]);
  const person = { origin: 'person' as const };
  return {
    // the last the plugin told the band: something selected
    selects: () => selects,
    highlight: (t) => {
      if (!hasHover) return;
      const l = t && loci(t, 'hover');
      if (l) void run('hover.set', { target: bundleTarget(ref, l), surface: 'sequence' }, person);
      else void run('hover.clear', { surface: 'sequence' }, person);
    },
    pick: (t, m, count) => {
      if (!t) {
        // a click on nothing: the bindings' too (`sequence.click-empty`): the focus ends, else the selection
        const focused = !!(ctx.models as { focus?: { current: { value: unknown } } }).focus?.current.value;
        const modifiers = { shift: m.shift, control: m.mod, meta: false, alt: m.alt };
        ctx.input.gesture({ surface: 'sequence', gesture: 'click', modifiers, count: 1 });
        // what only the band had selected (residues with no atoms) goes too
        if (!focused && ctx.models.selection.isEmpty) emptied?.();
        return;
      }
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
      let l = t && loci(t, 'select');
      if (l) {
        // a selection told as its link ends over a switch: the same residues of the structure there now, none of
        // another entry's
        const now = ctx.models.scene.structureData(ref);
        l = now && moveLoci(l, now);
        if (!l) return;
      }
      if (l && !StructureElement.Loci.isEmpty(l)) void run('selection.set', { target: bundleTarget(ref, l) }, person);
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
      const { channels } = ctx.models.highlight;
      let held: Target | undefined;
      const tell = () => {
        const h = hover.current.value;
        // the band's own hover is never sent back
        if (h?.surface === 'sequence') return;
        const l = h ? hover.loci() : undefined;
        fn(l && l.structure === table.structure ? targetOfLoci(table, l) : null);
      };
      // what an open menu is about stays lit here too, over any hover, until it closes (viewer › Selection › Menus)
      const menu = () => {
        const now = channels.value.get('menu');
        if (now === held) return;
        held = now;
        if (!now) {
          // the menu's light goes; what is hovered now comes back (the band's own hover is its own)
          fn(null);
          return tell();
        }
        let l: StructureElement.Loci | undefined;
        try {
          l = ctx.targets.resolveLoci(now).loci.get(ref);
        } catch {
          // it names what is no longer there: nothing of it here
        }
        fn(l && !StructureElement.Loci.isEmpty(l) ? targetOfLoci(table, l) : null);
      };
      const offs = [
        hover.current.listen(() => {
          if (!held) tell();
        }),
        channels.listen(menu),
      ];
      // a link made while something is hovered shows it, as it shows the selection
      menu();
      if (!held && hover.current.value) tell();
      return () => {
        for (const off of offs) off();
      };
    },
    onSelect: (fn) => {
      const { parts } = ctx.models.selection;
      const tell = (all: unknown) => {
        const l = (all as ReadonlyMap<Ref, StructureElement.Loci>).get(ref);
        selects = !!l;
        // what Seq* sent, back from the plugin, is the link's to drop (its echoes by value)
        fn(l ? targetOfLoci(table, l) : null);
      };
      emptied = () => fn(null);
      // a link made again shows what is selected now
      if (described || parts.value.has(ref)) tell(parts.value);
      return parts.listen(tell);
    },
    // the marks (a PAE box's ranges) lit in their tones, on Seq*'s channels `MarkChannels`; the primary where both; what
    // is focused on `FocusChannel`
    onChannel: (fn) => {
      const offs = [focusChannel(ctx, ref, table, fn)];
      if ('highlight' in ctx.models) offs.push(markChannels(ctx, ref, table, fn));
      return () => {
        for (const off of offs) off();
      };
    },
    onFocus: (fn) => {
      const model = ctx.models.focus;
      // what was focused last: a focus that went with this structure (removed, another entry in its place) is lost, never
      // cleared; one a switch ended (an assembly) is cleared: the band is of the same structure still
      let was = model.state;
      const tell = () => {
        const f = model.state;
        const i = !f && was ? was.structures.indexOf(ref) : -1;
        const now = i < 0 ? undefined : ctx.models.scene.structureData(ref);
        const lost = i >= 0 && !(now && sameStructure(was!.versions[i], now));
        was = f;
        // cleared, or moved off this structure (plugin › Sequence, Link)
        if (!f?.structures.includes(ref)) return fn(null, lost);
        let t: ReturnType<typeof targetOfLoci> | undefined;
        try {
          const l = ctx.targets.resolveLoci(f.target).loci.get(ref);
          t = l && targetOfLoci(table, l);
        } catch {
          // a focus that resolves to nothing here: nothing to show
        }
        Told.add(f);
        fn(t ?? null);
      };
      const off = model.current.listen(tell);
      // a band that turned to the structure for its focus goes to it as it links, one linked again stays where it is; a
      // focus that ended while no link stood (a switch) gives its zoom back
      if (!was?.structures.includes(ref)) fn(null);
      else if (!Told.has(was)) tell();
      return off;
    },
  };
}

/** The foci a band has gone to. */
const Told = new WeakSet<object>();

/** The band left where the focus had it: the next link goes to it again. */
export function untellFocus(ctx: StructFeatureContext): void {
  const f = ctx.models.focus.state;
  if (f) Told.delete(f);
}

type ChannelFn = Parameters<NonNullable<StructureSide['onChannel']>>[0];

/** What is focused in this structure, marked in the band until it ends (plugin › Sequence, Link). */
function focusChannel(ctx: StructFeatureContext, ref: Ref, table: LinkTable, fn: ChannelFn): () => void {
  const { focus } = ctx.models as Partial<typeof ctx.models>;
  if (!focus) return () => {};
  const send = () => {
    const f = focus.current.value;
    let l: StructureElement.Loci | undefined;
    try {
      l = f && focus.structures.value.includes(ref) ? ctx.targets.resolveLoci(f.target).loci.get(ref) : undefined;
    } catch {
      // it selects nothing here
    }
    const t = l && !StructureElement.Loci.isEmpty(l) ? targetOfLoci(table, l) : null;
    fn(FocusChannel, t, { color: 'token:msui-accent', label: 'Focused' });
  };
  if (focus.current.value) send();
  return focus.current.listen(send);
}

/** The marks' two channels. */
function markChannels(ctx: StructFeatureContext, ref: Ref, table: LinkTable, fn: ChannelFn): () => void {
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
}
