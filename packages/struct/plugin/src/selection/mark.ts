/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The selection's mark kept readable when the look asks for it (`marking.adaptive`, off by default: plugin ›
// Selection › Marks): the colors the selected atoms are drawn in (their representations' color themes under the
// overpaint layers) sampled, the look's selection color kept when it stands out from them, else the first of a few
// alternatives that does; an outline only (no tint) where the person colored what is selected, so their color reads
// under the mark. Drawn over the look (`models.canvas.shownMark`): never saved, no undo step, the look keeps its own.

import type { ReadonlyState } from '@molstar/core/reactive';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { SortedArray } from '@molstar/core/data/int/sorted-array';
import { Color } from '@molstar/core/util/color';
import { Hcl } from '@molstar/core/util/color/spaces/hcl';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import type { PluginContext } from '@molstar/plugin/context';
import type { PendingWork, SettleSource } from '../engine/settle.js';
import type { CanvasModel, ShownMark } from '../features/canvas/model.js';
import type { CanvasLook } from '../features/canvas/look.js';
import { EngineObjectTypes } from '../models/scene-kinds.js';
import type { Ref } from './types.js';

/** What the selected atoms are drawn in: sampled colors, and whether the person colored every sample (overpaint). */
export interface DrawnColors {
  readonly colors: readonly Color[];
  readonly painted: boolean;
}

/**
 * The mark's colors after the look's, in order: amber, sky blue, orange red, violet. Why these: saturated, apart from
 * each other and from the highlight's pink, so one of them stands out from any two colors a part is drawn in.
 */
export const MarkAlternatives: readonly Color[] = [Color(0xffc400), Color(0x00b4ff), Color(0xff4d00), Color(0x9b30ff)];

/**
 * The hue gap (degrees, CIE LCh) under which the mark's tint does not read on a color: a tint at the look's strength
 * moves a color toward its own hue, so a mark of a near hue (green on teal, the walk's "green on green") is lost
 * whatever the lightness, while any hue reads on a grey.
 */
export const MarkHueGap = 60;
/** Below this chroma a color is a grey: every mark's hue reads on it. */
const Grey = 20;

const ha = Hcl();
const hb = Hcl();

/** The smallest hue gap from `c` to any of `colors` (180 with none, or only greys). */
export function nearest(c: Color, colors: readonly Color[]): number {
  Hcl.fromColor(ha, c);
  let min = 180;
  for (const x of colors) {
    Hcl.fromColor(hb, x);
    if (!(hb[1] >= Grey)) continue;
    const d = Math.abs(ha[0] - hb[0]) % 360;
    min = Math.min(min, d > 180 ? 360 - d : d);
  }
  return min;
}

/** The look's color when it stands out from `colors`, else the first alternative that does, else the most apart. */
export function contrastingMark(preferred: Color, colors: readonly Color[]): Color {
  let best = preferred;
  let bestD = nearest(preferred, colors);
  if (bestD >= MarkHueGap) return preferred;
  for (const c of MarkAlternatives) {
    const d = nearest(c, colors);
    if (d >= MarkHueGap) return c;
    if (d > bestD) {
      best = c;
      bestD = d;
    }
  }
  return best;
}

/**
 * The mark drawn over the look's (plugin › Selection › Marks), none when the look's reads: its tint and edge in a
 * color that stands out from what is drawn; no tint where the person colored the selection (an outline only).
 */
export function resolveMark(drawn: DrawnColors, marking: CanvasLook['marking']): ShownMark | undefined {
  const look = Color(marking.selectColor);
  const color = drawn.colors.length ? contrastingMark(look, drawn.colors) : look;
  const strength = drawn.painted ? 0 : marking.selectStrength;
  if (color === look && strength === marking.selectStrength) return undefined;
  const edge = marking.params?.selectEdgeColor;
  return {
    selectColor: color,
    selectEdgeColor: color === look && typeof edge === 'number' ? edge : Color.darken(color, 1),
    selectStrength: strength,
  };
}

type Repr = {
  theme: { color: { color(l: StructureElement.Location, secondary: boolean): Color } };
  state: {
    visible: boolean;
    overpaint: { layers: readonly { loci: unknown; color: Color; clear: boolean }[] };
  };
};

/** The visible structure representations under a scene structure's cell, with the structure each draws. */
function representationsOf(engine: PluginContext, ref: Ref): { repr: Repr; structure: Structure }[] {
  const { tree, cells } = engine.state.data;
  const out: { repr: Repr; structure: Structure }[] = [];
  const stack = [ref];
  while (stack.length) {
    const r = stack.pop()!;
    const cell = cells.get(r);
    if (cell?.state.isHidden) continue;
    const data = cell?.obj?.data as { repr?: Repr; sourceData?: Structure } | undefined;
    if (cell?.obj?.type.name === EngineObjectTypes.structureRepresentation && data?.repr && data.sourceData) {
      if (data.repr.state.visible) out.push({ repr: data.repr, structure: data.sourceData });
    }
    tree.children.get(r)?.forEach((c) => {
      stack.push(c);
    });
  }
  return out;
}

/** Whether `loci` (a layer's, on its own structure) holds the element of unit `id`. */
function holds(loci: unknown, id: number, element: number): boolean {
  if (!StructureElement.Loci.is(loci as never)) return false;
  for (const e of (loci as StructureElement.Loci).elements) {
    if (e.unit.id !== id) continue;
    const i = SortedArray.indexOf(e.unit.elements, element as never);
    return i >= 0 && OrderedSet.has(e.indices, i as never);
  }
  return false;
}

/**
 * The colors the selected atoms are drawn in: up to `max` atoms spread over the selection, each in every visible
 * representation drawing it, its theme's color under its overpaint layers (the last layer holding it wins, a clear
 * one gives the theme's back). `painted`: every sample is colored by a layer.
 */
export function drawnColors(
  engine: PluginContext,
  parts: ReadonlyMap<Ref, StructureElement.Loci>,
  max = 24,
): DrawnColors {
  const colors: Color[] = [];
  let samples = 0;
  let painted = 0;
  const location = StructureElement.Location.create();
  for (const [ref, loci] of parts) {
    const reprs = representationsOf(engine, ref);
    if (!reprs.length) continue;
    const size = StructureElement.Loci.size(loci);
    const stride = Math.max(1, Math.floor(size / max));
    let at = 0;
    for (const e of loci.elements) {
      const n = OrderedSet.size(e.indices);
      // the next sample in this group, by the running atom count
      for (let i = (stride - (at % stride)) % stride; i < n; i += stride) {
        const element = e.unit.elements[OrderedSet.getAt(e.indices, i)];
        StructureElement.Location.set(location, loci.structure, e.unit, element);
        for (const { repr, structure } of reprs) {
          const unit = structure.unitMap.get(e.unit.id);
          if (!unit || SortedArray.indexOf(unit.elements, element) < 0) continue;
          let c = repr.theme.color.color(location, false);
          let byLayer = false;
          for (const layer of repr.state.overpaint.layers) {
            if (!holds(layer.loci, e.unit.id, element)) continue;
            byLayer = !layer.clear;
            if (byLayer) c = layer.color;
            else c = repr.theme.color.color(location, false);
          }
          samples++;
          if (byLayer) painted++;
          if (!colors.includes(c)) colors.push(c);
        }
      }
      at += n;
    }
  }
  return { colors, painted: samples > 0 && painted === samples };
}

/**
 * Trigger: the selection's atoms, an engine update (a color, a representation) or the look. Effect: the mark shown
 * over the look's (`models.canvas.shownMark`) resolved from what the selection is drawn in, once a microtask however
 * many changes came, written only when it changed; settle waits for it (plugin › Selection › Marks).
 */
export function selectionMarkContrast(
  engine: PluginContext,
  selection: { readonly parts: ReadonlyState<ReadonlyMap<Ref, StructureElement.Loci>> },
  canvas: CanvasModel,
  engineData: ReadonlyState<unknown>,
  settle: { add(source: SettleSource): () => void },
): () => void {
  let scheduled = false;
  let disposed = false;
  const listeners = new Set<() => void>();
  const flush = () => {
    scheduled = false;
    if (disposed) return;
    const parts = selection.parts.value;
    const marking = canvas.committedLook().value.marking;
    // off (the default), the look's colors as set (a runtime adaptation is an option the person turns on); on, adapted to what is drawn
    const next = parts.size && marking.adaptive ? resolveMark(drawnColors(engine, parts), marking) : undefined;
    const now = canvas.shownMark.value;
    if (
      next?.selectColor !== now?.selectColor ||
      next?.selectStrength !== now?.selectStrength ||
      next?.selectEdgeColor !== now?.selectEdgeColor
    ) {
      canvas.shownMark.set(next);
    }
    for (const fn of listeners) fn();
  };
  const schedule = () => {
    if (scheduled) return;
    scheduled = true;
    queueMicrotask(flush);
    for (const fn of listeners) fn();
  };
  const offs = [
    selection.parts.listen(schedule),
    engineData.listen(schedule),
    canvas.committedLook().listen(schedule),
    settle.add({
      collect(out: PendingWork[]) {
        if (scheduled) out.push({ kind: 'derived', label: 'selection: the mark’s contrast' });
      },
      onChange(fn) {
        listeners.add(fn);
        return () => listeners.delete(fn);
      },
    }),
  ];
  // the selection there when it starts (its chunk loaded at the first selection)
  schedule();
  return () => {
    disposed = true;
    for (const off of offs) off();
    canvas.shownMark.set(undefined);
  };
}
