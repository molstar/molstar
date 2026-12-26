/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A measurement as `measurement.list` reads it (plugin › Measurements, Read): its kind, value, points (each named and a
// target), whether it is shown, and its own options (v5's per-measurement params: the label's text, colors, line
// width, text size, the unit), which `measurement.set-options { ref }` edits.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { angleLabel, dihedralLabel, distanceLabel } from '@molstar/model/model/label';
import type { Loci } from '@molstar/model/model/loci';
import type { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { PluginContext } from '@molstar/engine/context';
import { printPartName } from '../../selection/names.js';
import type { Numbering } from '../../selection/words.js';
import { bundleTarget, structureRef } from '../../selection/pick.js';
import type { Ref, Target } from '../../selection/types.js';
import { isMeasured, madeOnAnother, measuredPoints } from './made-on.js';
import type { MeasureKind } from './tool.js';

/** A measurement's point: the structure it is in, its name ("CA · ARG 111 [108 sequence] · A"), its exact atoms. */
export interface MeasurePoint {
  readonly structure: Ref;
  readonly name: string;
  readonly target: Target;
}

/** A measurement's own options (v5's per-measurement params), each the engine's param of that name. */
export interface MeasureStyle {
  /** The label's text in place of the value (v5's "Text"); empty: the value. */
  readonly customText?: string;
  readonly textColor?: number;
  readonly textSize?: number;
  /** A distance's unit ("Å"). */
  readonly unitLabel?: string;
  /** A distance's line color. */
  readonly linesColor?: number;
  /** An angle's, a dihedral's, an orientation's, a plane's color. */
  readonly color?: number;
  readonly linesSize?: number;
  /** An orientation's, a plane's size. */
  readonly scaleFactor?: number;
}

/** The options each kind has, in the order a form shows them (plugin › Measurements, Read). */
export const MeasureStyleKeys: Readonly<Record<MeasureKind, readonly (keyof MeasureStyle)[]>> = {
  distance: ['customText', 'unitLabel', 'textColor', 'textSize', 'linesColor', 'linesSize'],
  angle: ['customText', 'textColor', 'textSize', 'color', 'linesSize'],
  dihedral: ['customText', 'textColor', 'textSize', 'color', 'linesSize'],
  label: ['customText', 'textColor', 'textSize'],
  orientation: ['color', 'scaleFactor'],
  plane: ['color', 'scaleFactor'],
};

/** Words for the options a form shows (the engine's names are its own). */
const StyleLabels: Readonly<Record<keyof MeasureStyle, string>> = {
  customText: 'Label',
  textColor: 'Text color',
  textSize: 'Text size',
  unitLabel: 'Unit',
  linesColor: 'Line color',
  color: 'Color',
  linesSize: 'Line width',
  scaleFactor: 'Size',
};

/** A measurement as read: what a view lists and edits. */
export interface MeasurementInfo {
  readonly ref: Ref;
  readonly label: string;
  readonly kind: MeasureKind | 'measurement';
  /** "3.42 Å", "109.47°"; none for a label, an orientation, a plane. */
  readonly value?: string;
  /** None while `madeOn`. */
  readonly points: readonly MeasurePoint[];
  /** The entry it was made on ('1CBS') while its atoms are not all in its structure's place: it measures nothing there. */
  readonly madeOn?: string;
  /** With `madeOn`: "made on 1CBS", or in the same entry what of it is not there ("ALA 12 · A is not in the structure"). */
  readonly why?: string;
  readonly visible: boolean;
  /** Its options as they are now and their definitions (the engine's, relabelled), in `MeasureStyleKeys`' order. */
  readonly style: { readonly values: MeasureStyle; readonly params: PD.Params };
}

export const kindOf = (transformerId: string) =>
  /structure-selections-(\w+)-3d$/.exec(transformerId)?.[1] as MeasureKind | undefined;

/** A measurement node read (its cell, its atoms' selection cell above it). */
export function readMeasurement(engine: PluginContext, ref: Ref, label: string, numbering: Numbering): MeasurementInfo {
  const cell = engine.state.data.cells.get(ref);
  const kind = kindOf(cell?.transform.transformer.id ?? '') ?? 'measurement';
  const parent = cell && engine.state.data.cells.get(cell.transform.parent);
  const nowhere = isMeasured(parent) ? madeOnAnother(engine, parent, numbering) : undefined;
  const entries = (isMeasured(parent) && measuredPoints(engine, parent)) || [];
  const points = entries.map((e): MeasurePoint => {
    const structure = structureRef(engine, e.loci.structure) ?? e.structureRef;
    return { structure, name: printPartName(e.loci, numbering), target: bundleTarget(structure, e.loci) };
  });
  const params = (cell?.transform.params ?? {}) as Record<string, unknown>;
  const definition = (cell?.params?.definition ?? {}) as PD.Params;
  const keys = kind === 'measurement' ? [] : MeasureStyleKeys[kind];
  const values: Record<string, unknown> = {};
  const defs: PD.Params = {};
  for (const k of keys) {
    if (!definition[k]) continue;
    values[k] = params[k] ?? definition[k].defaultValue;
    // the curated few, all shown (none behind a form's Advanced)
    defs[k] = { ...definition[k], label: StyleLabels[k], isEssential: true } as PD.Any;
  }
  return {
    ref,
    label,
    kind,
    value: valueOf(kind, entries, params),
    points,
    ...nowhere,
    visible: !cell?.state.isHidden,
    style: { values: values as MeasureStyle, params: defs },
  };
}

function valueOf(
  kind: MeasureKind | 'measurement',
  entries: readonly { loci: StructureElement.Loci }[],
  params: Record<string, unknown>,
): string | undefined {
  const loci = entries.map((e) => e.loci) as Loci[];
  if (kind === 'distance' && loci.length === 2) {
    const unitLabel = (params.unitLabel as string | undefined) ?? 'Å';
    return distanceLabel({ loci: loci as [Loci, Loci] }, { measureOnly: true, unitLabel });
  }
  if (kind === 'angle' && loci.length === 3)
    return angleLabel({ loci: loci as [Loci, Loci, Loci] }, { measureOnly: true });
  if (kind === 'dihedral' && loci.length === 4) {
    return dihedralLabel({ loci: loci as [Loci, Loci, Loci, Loci] }, { measureOnly: true });
  }
  return undefined;
}
