/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `selection` feature (plugin › Selection): `plugin.models.selection`, its operations as `view` commands (never an
// undo step) and the named selections as `commit` ones, kept in the session's `selections` level.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { CommandRefusal } from '@molstar/ui/commands/types';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand, StructCommandReturn } from '../../commands/types.js';
import { optional, Unchanged } from '../../models/scene-edit.js';
import { codedError, isCodedError } from '../../reporting/errors.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import {
  applyGranularity,
  countLabel,
  type NamedSelection,
  type SelectionOp,
  StructSelectionModel,
} from '../../selection/model.js';
import { SelectionGenerated, selectionGenerated } from '../../commands/menu-selection.js';
import { currentFollowsSelection, selectionFollowsStructures, selectionMarks } from '../../selection/reactions.js';
import type { CanvasModel } from '../canvas/model.js';
import type { LociResolution, StructTargetReader } from '../../selection/reader.js';
import type { Granularity, Ref, Target, TargetInput } from '../../selection/types.js';

declare module '../../commands/types.js' {
  interface StructModels {
    /** The live selection (plugin › Selection). */
    readonly selection: StructSelectionModel;
  }
}

type Picked = { count: number; target: Target };

declare module '../../commands/table.js' {
  interface StructCommandTable {
    'selection.set': Cmd<
      { target: TargetInput; op?: 'set' | 'add' | 'remove' | 'intersect'; granularity?: Granularity },
      Picked
    >;
    'selection.add': Cmd<{ target: TargetInput; granularity?: Granularity }, Picked>;
    'selection.remove': Cmd<{ target: TargetInput; granularity?: Granularity }, Picked>;
    /** Cmd/Ctrl+click: removed when all selected, else added. */
    'selection.toggle': Cmd<{ target: TargetInput; granularity?: Granularity }, Picked>;
    /** Shift+click: the span from the last pick along the structure's order (the target alone with none), removed when all selected, else added. */
    'selection.extend': Cmd<{ target: TargetInput; granularity?: Granularity }, Picked>;
    'selection.all': Cmd<Record<never, never>, { count: number }>;
    'selection.clear': Cmd<Record<never, never>>;
    /** An addition to another place in the order (the measure points'); the selection is unchanged. */
    'selection.move-addition': Cmd<{ index: number; to: number }>;
    /** A picked part out of the picks only: the selection is unchanged. */
    'selection.remove-addition': Cmd<{ index: number }>;
    'selection.previous': Cmd<Record<never, never>, { count: number }>;
    /** An entry of the selection history; Restore is `0`. */
    'selection.restore': Cmd<{ index: number }, { count: number }>;
    'selection.invert': Cmd<Record<never, never>, { count: number }>;
    'selection.around': Cmd<{ radius?: number; wholeResidues?: boolean }, { count: number }>;
    'selection.expand': Cmd<{ by?: Granularity }, { count: number }>;
    'selection.set-mode': Cmd<{ mode: 'interact' | 'select' }>;
    'selection.set-granularity': Cmd<{ gesture?: 'select'; level: Granularity }>;
    /** An existing name is replaced (undoable). */
    'selection.save-named': Cmd<{ name: string; target?: TargetInput }, { name: string }>;
    'selection.apply-named': Cmd<{ name: string }, { count: number }>;
    'selection.remove-named': Cmd<{ name: string }>;
  }
}

const Levels: readonly Granularity[] = [
  'element',
  'residue',
  'secondary-structure',
  'chain',
  'entity',
  'model',
  'structure',
  'operator',
  'element-instances',
  'residue-instances',
  'chain-instances',
];

/** What a target field's read or resolution refuses with, on its field (EC-5; `struct.target.ambiguous`). */
const FieldCodes = new Set([
  'struct.target.unreadable',
  'struct.target.invalid-query',
  'struct.target.unknown-language',
  'struct.target.unknown-keyword',
  'struct.target.ambiguous',
  'struct.selection.empty',
  'struct.focus.none',
]);

/**
 * A target param's `check`: read and resolved (cached), a read or ambiguity problem refused on its field, so a
 * broken query is explained before the run and never run.
 */
export function targetRefusal(
  targets: StructTargetReader,
  input: TargetInput | undefined,
  options?: { single?: boolean; field?: string },
): CommandRefusal | undefined {
  if (input === undefined) return undefined;
  try {
    targets.resolveLoci(input, options);
    return undefined;
  } catch (e) {
    if (!isCodedError(e) || !FieldCodes.has(e.code)) return undefined;
    return { message: e.message, code: e.code, field: options?.field ?? 'target', ...(e.data ? { data: e.data } : {}) };
  }
}

/** A resolution that selects nothing: `not-found`, naming what was searched (F-SEL-4). */
export function notFound(targets: StructTargetReader, r: LociResolution): never {
  const text = targets.print(r.target);
  throw codedError(
    'struct.target.not-found',
    `${text ? `'${text}'` : 'The target'} selects nothing in ${r.loci.size === 1 ? 'the structure' : `${r.loci.size} structures`}`,
    undefined,
    undefined,
    { structures: [...r.loci.keys()] },
  );
}

export function isEmptyResolution(r: LociResolution) {
  for (const l of r.loci.values()) if (!StructureElement.Loci.isEmpty(l)) return false;
  return true;
}

export function selectionCommands(ctx: StructFeatureContext): StructCommand[] {
  const model = () => ctx.models.selection;
  const targets = ctx.targets;
  const targetParam = () => PD.Value<TargetInput>('selection');
  const granularityParam = () => optional(PD.Select<Granularity>('residue', PD.arrayToOptions(Levels)));
  const check = (args: { target?: TargetInput }) => targetRefusal(targets, args.target);

  const op = (
    id: string,
    title: string,
    kind: SelectionOp,
  ): StructCommand<{ target: TargetInput; granularity?: Granularity }, Picked> => ({
    id,
    title,
    category: 'Selection',
    effect: 'view',
    safe: true,
    params: () => ({ target: targetParam(), granularity: granularityParam() }),
    check,
    async run(args) {
      return pick(kind, args.target, args.granularity);
    },
  });

  const pick = (kind: SelectionOp, input: TargetInput, g?: Granularity): StructCommandReturn<Picked> => {
    const r = targets.resolveLoci(input);
    if (isEmptyResolution(r)) notFound(targets, r);
    // the model's own count and identity: a toggle costs its residue's units, never the selection's atoms
    const { atoms, changed } = model().apply(kind, r, g);
    const data = { count: atoms, target: r.target };
    return { changed, message: `${atoms} atom${atoms === 1 ? '' : 's'} selected`, data };
  };

  const set: StructCommand<
    { target: TargetInput; op?: 'set' | 'add' | 'remove' | 'intersect'; granularity?: Granularity },
    Picked
  > = {
    id: 'selection.set',
    needs: ['loaded-structure'],
    title: 'Select',
    category: 'Selection',
    // in the Select group: its shared mode is this `op` (commands › Menu)
    group: 'select',
    effect: 'view',
    safe: true,
    params: () => ({
      target: targetParam(),
      op: optional(PD.Select('set', PD.arrayToOptions(['set', 'add', 'remove', 'intersect'] as const))),
      granularity: granularityParam(),
    }),
    check,
    async run(args) {
      return pick(args.op ?? 'set', args.target, args.granularity);
    },
  };

  const counted = (count: number, changed: boolean, message: string): StructCommandReturn<{ count: number }> => ({
    changed,
    message,
    data: { count },
  });

  const all: StructCommand<object, { count: number }> = {
    id: 'selection.all',
    needs: ['loaded-structure'],
    title: 'Select all',
    category: 'Selection',
    effect: 'view',
    safe: true,
    async run() {
      const { atoms, changed } = model().apply('set', targets.resolveLoci({ select: { all: true } }), 'element');
      return counted(atoms, changed, 'Selected everything');
    },
  };

  const clear: StructCommand = {
    id: 'selection.clear',
    title: 'Clear selection',
    category: 'Selection',
    effect: 'view',
    safe: true,
    async run() {
      if (!model().clear()) return Unchanged('Nothing is selected');
      return { changed: true, message: 'Selection cleared' };
    },
  };

  const moveAddition: StructCommand<{ index: number; to: number }> = {
    id: 'selection.move-addition',
    title: 'Move a picked part',
    category: 'Selection',
    effect: 'view',
    safe: true,
    params: () => ({ index: PD.Numeric(0, { min: 0, step: 1 }), to: PD.Numeric(0, { min: 0, step: 1 }) }),
    async run(args) {
      const was = model().additions.value;
      if (!model().moveAddition(args.index, args.to)) {
        throw codedError(
          'struct.selection.no-addition',
          Number.isFinite(args.to)
            ? `No picked part ${args.index + 1} (${was.length} picked)`
            : `Cannot move picked part ${args.index + 1} to ${args.to}`,
        );
      }
      return model().additions.value.every((a, i) => a === was[i])
        ? Unchanged('The order is as it was')
        : { changed: true, message: 'Moved a picked part' };
    },
  };

  const removeAddition: StructCommand<{ index: number }> = {
    id: 'selection.remove-addition',
    title: 'Remove a picked part',
    category: 'Selection',
    effect: 'view',
    safe: true,
    params: () => ({ index: PD.Numeric(0, { min: 0, step: 1 }) }),
    async run(args) {
      const n = model().additions.value.length;
      if (!model().removeAddition(args.index)) {
        throw codedError('struct.selection.no-addition', `No picked part ${args.index + 1} (${n} picked)`);
      }
      return { changed: true, message: 'Removed a picked part' };
    },
  };

  const restoreRun = (index: number) => {
    const count = model().restore(index);
    return counted(count, true, `Restored ${countLabel(model().summary.value.count)}`);
  };
  const noHistory = () =>
    model().previous.value.length
      ? true
      : ({ message: 'No earlier selection', code: 'struct.selection.no-history' } as const);

  const previous: StructCommand<object, { count: number }> = {
    id: 'selection.previous',
    title: 'Previous selection',
    category: 'Selection',
    effect: 'view',
    safe: true,
    when: noHistory,
    async run() {
      return restoreRun(0);
    },
  };

  const restore: StructCommand<{ index: number }, { count: number }> = {
    id: 'selection.restore',
    title: 'Restore selection',
    category: 'Selection',
    effect: 'view',
    safe: true,
    params: () => ({ index: PD.Numeric(0, { min: 0, step: 1 }) }),
    // nothing at the index: `invalid` on it, before the run
    check: (args) =>
      model().previous.value[args.index as number]
        ? undefined
        : { message: 'No earlier selection', code: 'struct.selection.no-history', field: 'index' },
    async run(args) {
      return restoreRun(args.index);
    },
  };

  /** Each structure in scope with the selection's atoms there (none where nothing is). */
  const inScope = () => targets.resolveLoci({ select: { selection: true } }).loci;

  const invert: StructCommand<object, { count: number }> = {
    id: 'selection.invert',
    needs: ['loaded-structure'],
    title: 'Invert selection',
    category: 'Selection',
    effect: 'view',
    safe: true,
    async run() {
      const next = new Map<Ref, StructureElement.Loci>();
      for (const [ref, loci] of inScope()) {
        next.set(ref, StructureElement.Loci.subtract(StructureElement.Loci.all(loci.structure), loci));
      }
      const count = model().replace(next);
      return counted(count, true, `Inverted: ${countLabel(model().summary.value.count)}`);
    },
  };

  const needsSelection = () =>
    model().isEmpty ? ({ message: 'Select something first', code: 'struct.selection.empty' } as const) : true;

  const around: StructCommand<{ radius?: number; wholeResidues?: boolean }, { count: number }> = {
    id: 'selection.around',
    needs: ['loaded-structure'],
    title: 'Select around',
    category: 'Selection',
    effect: 'view',
    safe: true,
    when: needsSelection,
    params: () => ({
      radius: optional(PD.Numeric(ctx.config.selection.aroundRadius, { min: 0, max: 100, step: 0.5 })),
      wholeResidues: optional(PD.Boolean(true)),
    }),
    async run(args) {
      const radius = args.radius ?? ctx.config.selection.aroundRadius;
      const next = new Map<Ref, StructureElement.Loci>();
      for (const [ref, loci] of model().parts.value) {
        const out = StructureElement.Loci.extendToRadius(loci, radius);
        next.set(ref, args.wholeResidues === false ? out : StructureElement.Loci.extendToWholeResidues(out));
      }
      const count = model().replace(next);
      return counted(count, true, `Selected within ${radius} Å`);
    },
  };

  const expand: StructCommand<{ by?: Granularity }, { count: number }> = {
    id: 'selection.expand',
    needs: ['loaded-structure'],
    title: 'Expand selection',
    category: 'Selection',
    effect: 'view',
    safe: true,
    when: needsSelection,
    params: () => ({ by: granularityParam() }),
    async run(args) {
      const by = args.by ?? 'residue';
      const before = model().parts.value;
      const next = new Map<Ref, StructureElement.Loci>();
      for (const [ref, loci] of before) next.set(ref, applyGranularity(loci, by));
      if (sameParts(before, next))
        return { ...Unchanged(`Already whole ${by}s`), data: { count: model().summary.value.count.atoms } };
      const count = model().replace(next);
      return counted(count, true, `Expanded to whole ${by}s`);
    },
  };

  const setMode: StructCommand<{ mode: 'interact' | 'select' }> = {
    id: 'selection.set-mode',
    title: 'Set click mode',
    category: 'Selection',
    effect: 'view',
    safe: true,
    params: () => ({ mode: PD.Select('interact', PD.arrayToOptions(['interact', 'select'] as const)) }),
    async run(args) {
      if (!model().setMode(args.mode)) return Unchanged(`Already in ${args.mode} mode`);
      return { changed: true, message: args.mode === 'select' ? 'Select mode' : 'Interact mode' };
    },
  };

  const setGranularity: StructCommand<{ gesture?: 'select'; level: Granularity }> = {
    id: 'selection.set-granularity',
    title: 'Set picking level',
    category: 'Selection',
    effect: 'view',
    safe: true,
    params: () => ({
      gesture: optional(PD.Select('select', PD.arrayToOptions(['select'] as const))),
      level: PD.Select<Granularity>('residue', PD.arrayToOptions(Levels)),
    }),
    async run(args) {
      // choosing a level turns Select on (F-SEL-2)
      const level = model().setGranularity(args.level);
      const mode = model().setMode('select');
      if (!level && !mode) return Unchanged(`Already picking by ${args.level}`);
      return { changed: true, message: `Picking by ${args.level}` };
    },
  };

  const saveNamed: StructCommand<{ name: string; target?: TargetInput }, { name: string }> = {
    id: 'selection.save-named',
    needs: ['loaded-structure'],
    title: 'Save selection as…',
    category: 'Selection',
    effect: 'commit',
    params: () => ({ name: PD.Text(''), target: optional(PD.Value<TargetInput>('selection')) }),
    check: (args) => {
      if (args.target === undefined && model().isEmpty) {
        return { message: 'Select something first', code: 'struct.selection.empty', field: 'target' };
      }
      return targetRefusal(targets, args.target as TargetInput | undefined);
    },
    async run(args) {
      const name = args.name.trim();
      if (!name) throw codedError('struct.target.unreadable', 'A named selection needs a name');
      // the live parts read now: a named selection never stores a live reference (EC-279)
      const target = targets.snapshot(targets.readInput(args.target ?? 'selection'));
      const list = model().named.value;
      let saved = name;
      if (ctx.config.selection.saveNamed.onExisting === 'suffix') {
        for (let i = 2; list.some((n) => n.name === saved); i++) saved = `${name} (${i})`;
      }
      const at = list.findIndex((n) => n.name === saved);
      if (at >= 0 && targets.key(list[at].target) === targets.key(target)) {
        return { ...Unchanged(`'${saved}' is already this selection`), data: { name: saved } };
      }
      const entry: NamedSelection = { name: saved, target };
      model().setNamed(at >= 0 ? list.map((n, i) => (i === at ? entry : n)) : [...list, entry]);
      return { changed: true, undoable: true, message: `Saved '${saved}'`, data: { name: saved } };
    },
  };

  const named = (name: string) => {
    const t = model().namedTarget(name);
    if (!t)
      throw codedError('struct.selection.no-named', `No named selection '${name}'`, undefined, undefined, { name });
    return t;
  };

  const applyNamed: StructCommand<{ name: string }, { count: number }> = {
    id: 'selection.apply-named',
    needs: ['loaded-structure'],
    title: 'Select named',
    category: 'Selection',
    effect: 'view',
    safe: true,
    params: () => ({ name: PD.Text('') }),
    async run(args) {
      const t = named(args.name);
      const r = targets.resolveLoci(t);
      // kept, not removed, when it selects nothing now (EC-271)
      if (isEmptyResolution(r)) {
        throw codedError('struct.target.not-found', `'${args.name}' selects nothing here`, undefined, undefined, {
          name: args.name,
          target: t,
        });
      }
      const { atoms, changed } = model().apply('set', r, 'element');
      return counted(atoms, changed, `Selected '${args.name}'`);
    },
  };

  const removeNamed: StructCommand<{ name: string }> = {
    id: 'selection.remove-named',
    title: 'Remove named selection',
    category: 'Selection',
    effect: 'commit',
    params: () => ({ name: PD.Text('') }),
    async run(args) {
      named(args.name);
      model().setNamed(model().named.value.filter((n) => n.name !== args.name));
      return { changed: true, undoable: true, message: `Removed '${args.name}'` };
    },
  };

  return [
    set,
    op('selection.add', 'Add to selection', 'add'),
    op('selection.remove', 'Remove from selection', 'remove'),
    op('selection.toggle', 'Toggle in selection', 'toggle'),
    op('selection.extend', 'Extend selection', 'extend'),
    all,
    clear,
    moveAddition,
    removeAddition,
    previous,
    restore,
    invert,
    around,
    expand,
    setMode,
    setGranularity,
    saveNamed,
    applyNamed,
    removeNamed,
  ];
}

function sameParts(a: ReadonlyMap<Ref, StructureElement.Loci>, b: ReadonlyMap<Ref, StructureElement.Loci>) {
  if (a === b) return true;
  if (a.size !== b.size) return false;
  for (const [ref, l] of a) {
    const m = b.get(ref);
    if (!m || (m !== l && !StructureElement.Loci.areEqual(l, m))) return false;
  }
  return true;
}

export const Selection: StructFeature = {
  id: 'selection',
  title: 'Selection',
  depends: ['scene'],
  models(ctx) {
    const selection = new StructSelectionModel({
      config: ctx.config,
      targets: ctx.targets,
      structure: (ref) => ctx.models.scene.structureData(ref),
      maxRanges: () => ctx.config.component.fromSelection.maxRanges,
    });
    return { selection };
  },
  commands: selectionCommands,
  generated: SelectionGenerated,
  init(ctx) {
    const selection = ctx.models.selection;
    const canvas = (ctx.models as { canvas?: CanvasModel }).canvas;
    const offs = [
      ctx.targets.connect({
        selectionLoci: (ref) => selection.lociOf(ref),
        selectionTarget: () => selection.asTarget(),
        named: (name) => selection.namedTarget(name),
      }),
      ctx.checkpoint.add({
        id: 'selections',
        revision: () => selection.namedRevision,
        checkpoint: () => selection.named.value,
        restore: (saved) => selection.setNamed(saved as readonly NamedSelection[]),
      }),
      selectionFollowsStructures(selection, ctx.engineData),
      selectionMarks(ctx.engine, selection, ctx.settle, ctx.engineRepresentations, ctx.views),
      // the mark kept readable on what the selection is drawn in (plugin › Selection › Marks); a composition without
      // the canvas draws no mark
      canvas ? lazyMarkContrast(ctx, canvas) : () => {},
      currentFollowsSelection(ctx.models.scene, { selection: selection.structures }),
      // the generated `selection.set.<kind>.<id>`, made again on the next read after the data or the current change
      generatedFollowsScene(ctx),
    ];
    return () => {
      for (const off of offs.reverse()) off();
    };
  },
};

/**
 * The mark's reaction (plugin › Selection › Marks), a chunk of its own loaded at the first selection: a session that
 * never selects never loads it; settle waits for the load.
 */
export function lazyMarkContrast(
  ctx: StructFeatureContext,
  canvas: CanvasModel,
  load: () => Promise<typeof import('../../selection/mark.js')> = () => import('../../selection/mark.js'),
): () => void {
  const selection = ctx.models.selection;
  let off: (() => void) | undefined;
  let loading = false;
  let disposed = false;
  const changed = new Set<() => void>();
  const offSettle = ctx.settle.add({
    collect: (out) => {
      if (loading) out.push({ kind: 'lazy', label: 'selection: the mark’s contrast' });
    },
    onChange: (fn) => {
      changed.add(fn);
      return () => changed.delete(fn);
    },
  });
  const offFirst = selection.parts.listen((parts) => {
    if (loading || off || parts.size === 0) return;
    loading = true;
    for (const fn of changed) fn();
    void load()
      .then((m) => {
        offFirst();
        if (!disposed) off = m.selectionMarkContrast(ctx.engine, selection, canvas, ctx.engineData, ctx.settle);
      })
      // a chunk that failed to load (offline, a deploy in between): still listening, the next selection tries again
      .catch(() => {})
      .finally(() => {
        loading = false;
        for (const fn of changed) fn();
      });
  });
  return () => {
    disposed = true;
    offFirst();
    off?.();
    offSettle();
  };
}

/** The selection's generated commands, stale when the engine's data or the current structures change. */
function generatedFollowsScene(ctx: StructFeatureContext): () => void {
  const lazy = ctx.generated.register(selectionGenerated(ctx));
  const offs = [ctx.engineData.listen(() => lazy.stale()), ctx.models.scene.current.listen(() => lazy.stale())];
  return () => {
    for (const off of offs) off();
    lazy.dispose();
  };
}
