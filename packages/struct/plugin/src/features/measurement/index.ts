/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `measurement` feature (plugin › Measurements): a measurement addresses its atoms by bundle and structure (exact
// atoms, never a query), made by the engine's measurement manager as scene nodes in their own group. Without points
// it measures from the selection's additions, in the order added (F-MEAS-1): a range has no order the person chose.

import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { StructureMeasurementParams } from '@molstar/engine/state/manager/structure/measurement';
import { checkArgs } from '@molstar/ui/commands/validate';
import { paramFields } from '@molstar/ui/forms/param-fields';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand } from '../../commands/types.js';
import {
  Changed,
  cellOf,
  nodeOf,
  optional,
  removeCell,
  setCellVisible,
  Unchanged,
  updateCellParams,
} from '../../models/scene-edit.js';
import { codedError } from '../../reporting/errors.js';
import { stableKey } from '../../selection/reader.js';
import type { HighlightModel } from '../../models/highlight.js';
import type { Ref, Target, TargetInput } from '../../selection/types.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import { isEmptyResolution, notFound, targetRefusal } from '../selection/index.js';
import { followMeasured, isMeasured, madeOnTags, measuredPoints, pickedAs } from './made-on.js';
import {
  byAtoms,
  type MeasureKind,
  MeasureKinds,
  MeasureNeeds,
  MeasureToolModel,
  measureToolCommands,
  MeasureToolMode,
  ToolKeys,
} from './tool.js';

import { kindOf, type MeasureStyle, MeasureStyleKeys, type MeasurementInfo, readMeasurement } from './read.js';

export type { MeasureKind, MeasureTool } from './tool.js';
export type { MeasurePoint, MeasureStyle, MeasurementInfo } from './read.js';
export { MeasureStyleKeys } from './read.js';

type Kind = MeasureKind;

declare module '../../commands/table.js' {
  interface StructCommandTable {
    'measurement.add-distance': Cmd<{ a?: TargetInput; b?: TargetInput }, { ref: Ref }>;
    'measurement.add-angle': Cmd<{ a?: TargetInput; b?: TargetInput; c?: TargetInput }, { ref: Ref }>;
    'measurement.add-dihedral': Cmd<
      { a?: TargetInput; b?: TargetInput; c?: TargetInput; d?: TargetInput },
      { ref: Ref }
    >;
    'measurement.add-label': Cmd<{ target?: TargetInput }, { ref: Ref }>;
    'measurement.add-orientation': Cmd<{ target?: TargetInput }, { ref: Ref }>;
    'measurement.add-plane': Cmd<{ target?: TargetInput }, { ref: Ref }>;
    'measurement.set-visibility': Cmd<{ ref: Ref; visible: boolean }>;
    'measurement.remove': Cmd<{ ref: Ref }>;
    /** Each measurement: its kind, value, points, whether shown, its own options (plugin › Measurements, Read). */
    'measurement.list': Cmd<Record<never, never>, readonly MeasurementInfo[]>;
    /**
     * Without `ref`, every measurement's (the manager's `distanceUnitLabel`, `textColor`); with `ref`, that one's own
     * options (its kind's `MeasureStyleKeys`).
     */
    'measurement.set-options': Cmd<
      | { ref?: undefined; values: { distanceUnitLabel?: string; textColor?: number } }
      | { ref: Ref; values: MeasureStyle }
    >;
    /** One entry for every `add-*`: a kind and its targets in order (a point each, or the one target), else the selection's. */
    'measurement.add': Cmd<{ kind: MeasureKind; targets?: readonly TargetInput[] }, { ref: Ref }>;
    /** The measure tool: a kind, a first pick; a new start ends the one in progress. */
    'measurement.start': Cmd<{ kind: MeasureKind; from?: TargetInput }>;
    /** The measure tool on at its last kind (M; plugin › Tools › Tool mode). */
    'measurement.tool': Cmd<Record<never, never>>;
    /** One pick for the tool in progress (a view's `scene.pick`, a host's); the last one makes the measurement. */
    'measurement.pick': Cmd<{ target: TargetInput }>;
    /** Ends the tool in progress, its picks dropped (the viewer's Escape ladder). */
    'measurement.cancel': Cmd<Record<never, never>>;
  }
}

const Points: Record<'distance' | 'angle' | 'dihedral', readonly ('a' | 'b' | 'c' | 'd')[]> = {
  distance: ['a', 'b'],
  angle: ['a', 'b', 'c'],
  dihedral: ['a', 'b', 'c', 'd'],
};

export function measurementCommands(ctx: StructFeatureContext): StructCommand[] {
  const { engine, targets, config } = ctx;
  const manager = () => engine.managers.structure.measurement;

  const needs = (kind: string, n: number) =>
    codedError(
      'struct.measurement.needs-atoms',
      `A ${kind} needs ${n} atom${n === 1 ? '' : 's'}`,
      undefined,
      undefined,
      {
        kind,
        n,
      },
    );

  /**
   * One point a target names (in one structure): an atom, or a part (a residue, a chain) the measurement takes at its
   * center, as the engine's measurement manager does for any loci.
   */
  const atom = (input: TargetInput): StructureElement.Loci => {
    const r = targets.resolveLoci(input, { single: true });
    if (isEmptyResolution(r)) notFound(targets, r);
    return [...r.loci.values()].find((l) => !StructureElement.Loci.isEmpty(l))!;
  };

  /** The points given, else the last atoms added to the selection, in order (F-MEAS-1). */
  const points = (
    kind: 'distance' | 'angle' | 'dihedral',
    args: Partial<Record<'a' | 'b' | 'c' | 'd', TargetInput>>,
  ) => {
    const names = Points[kind];
    const n = names.length;
    if (names.some((k) => args[k] !== undefined)) {
      return names.map((k) => {
        if (args[k] === undefined) throw needs(kind, n);
        return atom(args[k]!);
      });
    }
    const added = ctx.models.selection?.additionLoci() ?? [];
    const last = added.slice(-n).map((a) => a.loci);
    if (last.length === n) return last;
    if (config.selection.measureFrom === 'additions-or-range' && kind === 'distance') {
      // a range's first and last atoms
      const parts = ctx.models.selection ? [...ctx.models.selection.parts.value.values()] : [];
      if (parts.length === 1 && StructureElement.Loci.size(parts[0]) >= 2) {
        const l = parts[0];
        const first = StructureElement.Loci.firstElement(l);
        const lastElement = l.elements[l.elements.length - 1];
        const end = StructureElement.Loci(l.structure, [
          { unit: lastElement.unit, indices: lastIndex(lastElement.indices) },
        ]);
        return [first, end];
      }
    }
    throw needs(kind, n);
  };

  /** The whole target (default the selection) in one structure. */
  const whole = (input: TargetInput | undefined) => {
    const r = targets.resolveLoci(input ?? 'selection', { single: true });
    if (isEmptyResolution(r)) notFound(targets, r);
    return [...r.loci.values()].filter((l) => !StructureElement.Loci.isEmpty(l));
  };

  /** An existing measurement of this kind over these atoms (the same does not duplicate, F-MEAS-2). */
  const existing = (kind: Kind, locis: readonly StructureElement.Loci[]): Ref | undefined => {
    const key = stableKey(locis.map((l) => StructureElement.Bundle.fromLoci(l)));
    const state = engine.state.data;
    for (const cell of state.cells.values()) {
      const points = isMeasured(cell) && measuredPoints(engine, cell);
      if (!points || stableKey(points.map((p) => StructureElement.Bundle.fromLoci(p.loci))) !== key) continue;
      for (const child of state.tree.children.get(cell.transform.ref)?.values() ?? []) {
        if (kindOf(state.cells.get(child)?.transform.transformer.id ?? '') === kind) return child;
      }
    }
    return undefined;
  };

  const added = async (
    kind: Kind,
    locis: readonly StructureElement.Loci[],
    make: () => Promise<{ representation: { ref: string } } | undefined>,
  ) => {
    const was = existing(kind, locis);
    if (was) return { ...Unchanged(`The ${kind} is already measured`), data: { ref: was } };
    const r = await make();
    // the engine's manager reports nothing when its update fails (a label with no font in Node): said here
    const cell = r && engine.state.data.cells.get(r.representation.ref);
    if (!cell || cell.status !== 'ok') {
      const reason = cell?.errorText ?? 'the engine made no measurement';
      throw codedError('struct.measurement.failed', `The ${kind} could not be made: ${reason}`, reason);
    }
    const atoms = engine.state.data.cells.get(cell.transform.parent)!;
    pickedAs(atoms, locis);
    await engine.build().to(atoms.transform.ref).tag(madeOnTags(engine, atoms)).commit();
    return { ...Changed(`Added a ${kind}`), data: { ref: r.representation.ref } };
  };

  const pointParams = (names: readonly string[]) => () =>
    Object.fromEntries(names.map((k) => [k, optional(PD.Value<TargetInput>(''))]));
  const pointFields = (names: readonly string[]) => Object.fromEntries(names.map((k) => [k, { format: 'target' }]));
  const pointCheck = (names: readonly string[]) => (args: Record<string, unknown>) => {
    for (const k of names) {
      const refusal = targetRefusal(targets, args[k] as TargetInput | undefined, { single: true, field: k });
      if (refusal) return refusal;
    }
    return undefined;
  };

  const distance: StructCommand<{ a?: TargetInput; b?: TargetInput }, { ref: Ref }> = {
    id: 'measurement.add-distance',
    nothing: 'nothing was measured',
    needs: ['loaded-structure'],
    title: 'Measure distance',
    category: 'Measurement',
    effect: 'commit',
    reshapesScene: true,
    params: pointParams(Points.distance),
    fields: pointFields(Points.distance),
    check: pointCheck(Points.distance),
    async run(args) {
      const [a, b] = points('distance', args);
      return added('distance', [a, b], () => manager().addDistance(a, b));
    },
  };

  const angle: StructCommand<{ a?: TargetInput; b?: TargetInput; c?: TargetInput }, { ref: Ref }> = {
    id: 'measurement.add-angle',
    nothing: 'nothing was measured',
    needs: ['loaded-structure'],
    title: 'Measure angle',
    category: 'Measurement',
    effect: 'commit',
    reshapesScene: true,
    params: pointParams(Points.angle),
    fields: pointFields(Points.angle),
    check: pointCheck(Points.angle),
    async run(args) {
      const [a, b, c] = points('angle', args);
      return added('angle', [a, b, c], () => manager().addAngle(a, b, c));
    },
  };

  const dihedral: StructCommand<{ a?: TargetInput; b?: TargetInput; c?: TargetInput; d?: TargetInput }, { ref: Ref }> =
    {
      id: 'measurement.add-dihedral',
      nothing: 'nothing was measured',
      needs: ['loaded-structure'],
      title: 'Measure dihedral',
      category: 'Measurement',
      effect: 'commit',
      reshapesScene: true,
      params: pointParams(Points.dihedral),
      fields: pointFields(Points.dihedral),
      check: pointCheck(Points.dihedral),
      async run(args) {
        const [a, b, c, d] = points('dihedral', args);
        return added('dihedral', [a, b, c, d], () => manager().addDihedral(a, b, c, d));
      },
    };

  const wholeCommand = (
    kind: 'label' | 'orientation' | 'plane',
    title: string,
    make: (locis: StructureElement.Loci[]) => Promise<{ representation: { ref: string } } | undefined>,
  ): StructCommand<{ target?: TargetInput }, { ref: Ref }> => ({
    id: `measurement.add-${kind}`,
    title,
    category: 'Measurement',
    effect: 'commit',
    reshapesScene: true,
    params: () => ({ target: optional(PD.Value<TargetInput>('selection')) }),
    check: (args) => targetRefusal(targets, (args.target as TargetInput | undefined) ?? 'selection', { single: true }),
    async run(args) {
      const locis = whole(args.target);
      return added(kind, locis, () => make(locis));
    },
  });

  const label = wholeCommand('label', 'Add label', (l) => manager().addLabel(l[0]));
  const orientation = wholeCommand('orientation', 'Add orientation', (l) => manager().addOrientation(l));
  const plane = wholeCommand('plane', 'Add plane', (l) => manager().addPlane(l));

  const measurementNode = (ref: Ref) => nodeOf(ctx.models.scene, ref, ['measurement'], 'measurement');

  const setVisibility: StructCommand<{ ref: Ref; visible: boolean }> = {
    id: 'measurement.set-visibility',
    title: 'Set measurement visibility',
    category: 'Measurement',
    effect: config.scene.visibilityUndoable ? 'commit' : 'view',
    params: () => ({ ref: PD.Text(''), visible: PD.Boolean(true) }),
    async run(args) {
      const node = measurementNode(args.ref);
      if (!setCellVisible(engine, args.ref, args.visible)) {
        return Unchanged(`'${node.label}' is already ${args.visible ? 'shown' : 'hidden'}`);
      }
      return Changed(`${args.visible ? 'Shown' : 'Hidden'} '${node.label}'`);
    },
  };

  const remove: StructCommand<{ ref: Ref }> = {
    id: 'measurement.remove',
    title: 'Remove measurement',
    category: 'Measurement',
    effect: 'commit',
    reshapesScene: true,
    params: () => ({ ref: PD.Text('') }),
    async run(args) {
      const node = measurementNode(args.ref);
      // its atoms' selection cell goes with it
      const parent = cellOf(engine, args.ref).transform.parent;
      const owner = isMeasured(engine.state.data.cells.get(parent));
      await removeCell(engine, owner ? parent : args.ref);
      return Changed(`Removed '${node.label}'`);
    },
  };

  const list: StructCommand<object, readonly MeasurementInfo[]> = {
    id: 'measurement.list',
    title: 'List measurements',
    category: 'Measurement',
    effect: 'read',
    safe: true,
    async run() {
      const data = ctx.models.scene.roots.value
        .filter((n) => n.kind === 'measurement')
        .map((n) => readMeasurement(engine, n.id, n.label, ctx.config.targets.numbering));
      return { data, message: `${data.length} measurement${data.length === 1 ? '' : 's'}` };
    },
  };

  /** One measurement's own options merged into its params (one engine update; the keys checked before). */
  const setOwn = async (ref: Ref, values: MeasureStyle) => {
    const node = measurementNode(ref);
    const now = cellOf(engine, ref).transform.params as Record<string, unknown>;
    const next = { ...now, ...values };
    if (!(await updateCellParams(engine, ref, next))) return Unchanged(`'${node.label}' already has these options`);
    return Changed(`Set the options of '${node.label}'`);
  };
  /** The options a call may set: with `ref` its kind's (`MeasureStyleKeys`), else the manager's two. */
  /** The options a call may set and their definitions: with `ref` its kind's (the engine's), else the manager's two. */
  const optionParams = (ref: Ref | undefined): { what: string; params: PD.Params } => {
    if (!ref) return { what: 'Every measurement', params: StructureMeasurementParams };
    const cell = engine.state.data.cells.get(ref);
    const kind = kindOf(cell?.transform.transformer.id ?? '');
    const definition = (cell?.params?.definition ?? {}) as PD.Params;
    const keys = kind ? MeasureStyleKeys[kind] : [];
    return {
      what: `A ${kind ?? 'measurement'}`,
      params: Object.fromEntries(keys.filter((k) => definition[k]).map((k) => [k, definition[k]])),
    };
  };

  const setOptions: StructCommand<
    { ref?: undefined; values: { distanceUnitLabel?: string; textColor?: number } } | { ref: Ref; values: MeasureStyle }
  > = {
    id: 'measurement.set-options',
    title: 'Measurement options',
    category: 'Measurement',
    effect: 'commit',
    // a slider's drag (a gesture's runs) is one step
    coalesce: 'measurement.set-options',
    params: () => ({ ref: optional(PD.Text('')), values: PD.Value<MeasureStyle & { distanceUnitLabel?: string }>({}) }),
    check(args) {
      const { what, params } = optionParams((args.ref as Ref | undefined) || undefined);
      const values = (args.values as object | undefined) ?? {};
      const wrong = Object.keys(values).filter((k) => !(k in params));
      if (wrong.length) {
        return {
          message: `${what} has no option ${wrong.map((k) => `'${k}'`).join(', ')}`,
          code: 'struct.measurement.no-option',
          field: 'values',
        };
      }
      // each value as its definition takes it (a number in its range, a color, text)
      const problem = checkArgs(paramFields(params), values, 'values.');
      return problem
        ? { message: problem.message, code: 'struct.measurement.bad-value', field: problem.field }
        : undefined;
    },
    async run(args) {
      if (args.ref) return setOwn(args.ref, args.values as MeasureStyle);
      const now = manager().state.options;
      const next = { ...now, ...args.values } as typeof now;
      if (next.distanceUnitLabel === now.distanceUnitLabel && next.textColor === now.textColor) {
        return Unchanged('The options are already these');
      }
      await manager().setOptions(next);
      return Changed('Measurement options set');
    },
  };

  const byKind: Record<MeasureKind, StructCommand<never, { ref: Ref }>> = {
    distance,
    angle,
    dihedral,
    label,
    orientation,
    plane,
  } as never;

  const add: StructCommand<{ kind: MeasureKind; targets?: readonly TargetInput[] }, { ref: Ref }> = {
    id: 'measurement.add',
    nothing: 'nothing was measured',
    needs: ['loaded-structure'],
    title: 'Add measurement',
    category: 'Measurement',
    effect: 'commit',
    reshapesScene: true,
    params: () => ({
      kind: PD.Select<MeasureKind>('distance', PD.arrayToOptions([...MeasureKinds])),
      targets: optional(PD.Value<readonly TargetInput[]>([])),
    }),
    check(args) {
      const t = args.targets as readonly TargetInput[] | undefined;
      const kind = args.kind as MeasureKind;
      if (t === undefined) return undefined;
      // too few or too many: said before anything resolves
      if (t.length !== MeasureNeeds[kind]) {
        const n = MeasureNeeds[kind];
        return {
          message: byAtoms(kind) ? `A ${kind} needs ${n} atoms, ${t.length} given` : `A ${kind} takes one target`,
          code: 'struct.measurement.needs-atoms',
          field: 'targets',
        };
      }
      for (const input of t) {
        const refusal = targetRefusal(targets, input, { single: true, field: 'targets' });
        if (refusal) return refusal;
      }
      return undefined;
    },
    run(args, c, signal, options) {
      const t = args.targets;
      const named = byAtoms(args.kind)
        ? Object.fromEntries((t ?? []).map((x, i) => [Points.dihedral[i], x]))
        : t
          ? { target: t[0] }
          : {};
      return (byKind[args.kind] as unknown as StructCommand<object, { ref: Ref }>).run(named, c, signal, options);
    },
  };

  return [distance, angle, dihedral, label, orientation, plane, setVisibility, remove, list, setOptions, add];
}

function lastIndex<T extends number>(set: OrderedSet<T>): OrderedSet<T> {
  return OrderedSet.ofSingleton(OrderedSet.max(set));
}

/** The highlight model's writes the tool uses (the hover feature's, when composed). */
type PickMarks = Pick<HighlightModel, 'mark' | 'unmark'>;

/** A mark's owner by its pick: one a pick, as an owner has one mark a tone. */
const pickOwner = (i: number) => `measure:${i + 1}`;

/** The tool's picks marked in the order made; the ones no longer among them unmarked. */
function markPicks(highlight: PickMarks, picks: readonly Target[]) {
  const most = Math.max(...Object.values(MeasureNeeds));
  for (let i = 0; i < most; i++) {
    if (picks[i]) highlight.mark(pickOwner(i), picks[i]);
    else highlight.unmark(pickOwner(i));
  }
}

const Tools = new WeakMap<object, MeasureToolModel>();

export const Measurement: StructFeature = {
  id: 'measurement',
  title: 'Measurements',
  depends: ['selection', 'tools'],
  models(ctx) {
    const tool = new MeasureToolModel();
    Tools.set(ctx.config, tool);
    return { measureTool: tool.state.asReadonly };
  },
  commands: (ctx) => [...measurementCommands(ctx), ...measureToolCommands(ctx, Tools.get(ctx.config)!)],
  behaviors: [ToolKeys],
  tools: [MeasureToolMode],
  init(ctx) {
    const tool = Tools.get(ctx.config)!;
    // a pick of a structure gone is dropped: the tool waits for another (a target removed mid-pick)
    const offOther = followMeasured(ctx.engine, ctx.engineData, ctx.engineRepresentations);
    const off = ctx.engineData.listen(() => tool.drop((ref) => !!ctx.models.scene.structureData(ref)));
    // the picks so far marked, on the canvas and in the band, until the measurement is made or left
    const { highlight } = ctx.models as unknown as { highlight?: PickMarks };
    const offMarks = highlight && tool.state.listen((t) => markPicks(highlight, t?.picks ?? []));
    return () => {
      offMarks?.();
      off();
      offOther();
      Tools.delete(ctx.config);
    };
  },
};
