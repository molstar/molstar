/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `selection` feature (plugin › Selection): `plugin.models.selection`, its operations as `view` commands (never an
// undo step) and the named selections as `commit` ones, kept in the session's `selections` level.

import { derive } from '@molstar/core/reactive';
import { memoize1 } from '@molstar/core/util/memoize';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Loci } from '@molstar/model/model/loci';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { KindAdapter } from '../../selection/kinds.js';
import type { CommandRefusal } from '@molstar/ui/commands/types';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand, StructCommandReturn } from '../../commands/types.js';
import { optional, Unchanged } from '../../models/scene-edit.js';
import { codedError, isCodedError } from '../../reporting/errors.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import {
  applyGranularity,
  KindLevels,
  loadKinds,
  type NamedSelection,
  type NodeSelected,
  type SelectionOp,
  StructSelectionModel,
} from '../../selection/model.js';
import { LevelWords } from '../../selection/kind-words.js';
import { byNumbers } from '../../selection/numbers-read.js';
import { clickRuns } from '../../events/bindings.js';
import { sceneDisplayLabels } from '../../models/scene-labels.js';
import { nodeData, nodeOfPick } from '../../selection/node-parts.js';
import { SelectionGenerated, selectionGenerated } from '../../commands/menu-selection.js';
import { currentFollowsSelection, selectionFollowsStructures, selectionMarks } from '../../selection/reactions.js';
import type { CanvasModel } from '../canvas/model.js';
import type { LociResolution, StructTargetReader } from '../../selection/reader.js';
import { findNamed, fromSaved, type SavedNamed, toSaved } from '../../selection/named.js';
import type {
  Granularity,
  NodeKind,
  NodeLevel,
  NodePart,
  Ref,
  SelectionKind,
  Target,
  TargetInput,
} from '../../selection/types.js';

declare module '../../commands/types.js' {
  interface StructModels {
    /** The live selection (plugin › Selection). */
    readonly selection: StructSelectionModel;
  }
}

/** What a selection op picked: the atoms now selected and the target; for a node part, its count there and the part. */
type Picked = { count: number; target?: Target; part?: NodePart };
/** A target (atoms) or a node's part (a volume's, a shape's, a list's), exactly one; the level of its kind. */
type PickArgs = ({ target: TargetInput; part?: never } | { part: NodePart; target?: never }) & {
  granularity?: Granularity;
  level?: NodeLevel;
};

declare module '../../commands/table.js' {
  interface StructCommandTable {
    /** `target`: atoms; `part`: a volume's, a shape's or a list's part (plugin › Selection › A selection of any kind). */
    'selection.set': Cmd<PickArgs & { op?: 'set' | 'add' | 'remove' | 'intersect' }, Picked>;
    'selection.add': Cmd<PickArgs, Picked>;
    'selection.remove': Cmd<PickArgs, Picked>;
    /** Cmd/Ctrl+click: removed when all selected, else added. */
    'selection.toggle': Cmd<PickArgs, Picked>;
    /** Shift+click: the span from the last pick along the structure's order (the target alone with none), removed when all selected, else added. */
    'selection.extend': Cmd<PickArgs, Picked>;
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
    /** What a click on the canvas does; the other mode when none is given (its key's). */
    'selection.set-mode': Cmd<{ mode?: 'interact' | 'select' }>;
    /** A kind's level (default structures'): one kept per kind. */
    'selection.set-granularity': Cmd<{ gesture?: 'select'; kind?: SelectionKind; level: Granularity | NodeLevel }>;
    /** An existing name is replaced (undoable), or as `onExisting` says (default `config.selection.saveNamed`'s). */
    'selection.save-named': Cmd<
      { name: string; target?: TargetInput; onExisting?: 'replace' | 'suffix' },
      { name: string }
    >;
    'selection.apply-named': Cmd<{ name: string }, { count: number }>;
    'selection.remove-named': Cmd<{ name: string }>;
  }
}

const Kinds: readonly SelectionKind[] = ['structure', 'volume', 'shape', 'particles'];
const NodeLevels: readonly NodeLevel[] = [...KindLevels.volume, ...KindLevels.shape, ...KindLevels.particles];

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
  'struct.target.invalid-place',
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
    // a word nothing has: how to add it, where the message named a near one instead
    const add = (e.data as { add?: string } | undefined)?.add;
    return {
      message: e.message,
      code: e.code,
      ...(add ? { hint: add } : {}),
      field: options?.field ?? 'target',
      ...(e.data ? { data: e.data } : {}),
    };
  }
}

/** A resolution that selects nothing: `not-found`, naming what was searched (F-SEL-4). */
export function notFound(targets: StructTargetReader, r: LociResolution): never {
  const text = targets.print(r.target);
  throw codedError(
    'struct.target.not-found',
    `${text ? `'${text}'` : 'The target'} selects nothing in ${r.loci.size === 1 ? 'the structure' : `${r.loci.size} structures`}${byNumbers(targets.numbersRead(r))}`,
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
  const targetParam = () => optional(PD.Value<TargetInput>('selection'));
  const granularityParam = () => optional(PD.Select<Granularity>('residue', PD.arrayToOptions(Levels)));
  const partParams = () => ({
    part: optional(PD.Value<NodePart>({ node: '' })),
    level: optional(PD.Select<NodeLevel>('cell', PD.arrayToOptions(NodeLevels))),
  });
  /** The kind of a node that holds parts (a volume, a shape, a list), else none. */
  const kindOf = (ref: Ref): NodeKind | undefined => {
    const k = ctx.models.scene.get(ref)?.kind;
    return k === 'volume' || k === 'shape' || k === 'particles' ? k : undefined;
  };
  const check = (args: { target?: TargetInput; part?: NodePart; level?: NodeLevel }): CommandRefusal | undefined => {
    if ((args.target === undefined) === (args.part === undefined)) {
      return {
        message: 'Give a target (atoms) or a part (of a volume, a shape or a list)',
        code: 'struct.target.unreadable',
        field: 'target',
      };
    }
    if (args.part) {
      const kind = kindOf(args.part.node);
      if (!kind) {
        return {
          message: `'${args.part.node}' is no volume, shape or particle list`,
          code: 'struct.scene.not-found',
          field: 'part',
        };
      }
      if (args.level && !KindLevels[kind].includes(args.level)) {
        return {
          message: `A ${kind} has no level '${args.level}'`,
          code: 'struct.selection.bad-level',
          field: 'level',
        };
      }
      return undefined;
    }
    return targetRefusal(targets, args.target);
  };

  const op = (id: string, title: string, kind: SelectionOp): StructCommand<PickArgs, Picked> => ({
    id,
    title,
    category: 'Selection',
    effect: 'view',
    safe: true,
    params: () => ({ target: targetParam(), granularity: granularityParam(), ...partParams() }),
    check,
    async run(args) {
      if (args.part) return pickPart(kind, args.part, args.level);
      // what its keywords read attached first (`helix`, `sheet`: the secondary structure)
      await targets.prepare(args.target!);
      return pick(kind, args.target!, args.granularity);
    },
  });

  /** A node's part at its kind's level (the model's, else `level`), with the kinds' chunk. */
  const pickPart = async (
    kind: SelectionOp,
    part: NodePart,
    level?: NodeLevel,
  ): Promise<StructCommandReturn<Picked>> => {
    const k = kindOf(part.node)!;
    const kinds = (await loadKinds()).KindAdapters;
    const data = nodeData(ctx.engine, part.node, k);
    const loci = data === undefined ? undefined : kinds[k].fromInput(part, data, level ?? model().levels.value[k]);
    if (!loci || kinds[k].isEmpty(loci)) {
      throw codedError('struct.target.not-found', `The part selects nothing in '${part.node}'`);
    }
    const { changed } = model().applyNode(kind, part.node, loci, kinds, k);
    const now = model().nodes.value.get(part.node);
    return { changed, message: now ? `${now.words} selected` : 'Deselected', data: { count: now?.count ?? 0, part } };
  };

  const pick = (kind: SelectionOp, input: TargetInput, g?: Granularity): StructCommandReturn<Picked> => {
    const r = targets.resolveLoci(input);
    if (isEmptyResolution(r)) notFound(targets, r);
    // the model's own count and identity: a toggle costs its residue's units, never the selection's atoms
    const { atoms, changed } = model().apply(kind, r, g);
    const data = { count: atoms, target: r.target };
    const by = byNumbers(targets.numbersRead(r));
    return { changed, message: `${atoms} atom${atoms === 1 ? '' : 's'} selected${by}`, data };
  };

  const set: StructCommand<PickArgs & { op?: 'set' | 'add' | 'remove' | 'intersect' }, Picked> = {
    id: 'selection.set',
    needs: ['loaded'],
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
      ...partParams(),
    }),
    check,
    async run(args) {
      const op = args.op ?? 'set';
      if (args.part) return pickPart(op, args.part, args.level);
      // what its keywords read attached first (`helix`, `sheet`: the secondary structure)
      await targets.prepare(args.target!);
      return pick(op, args.target!, args.granularity);
    },
  };

  const counted = (count: number, changed: boolean, message: string): StructCommandReturn<{ count: number }> => ({
    changed,
    message,
    data: { count },
  });

  const all: StructCommand<object, { count: number }> = {
    id: 'selection.all',
    needs: ['loaded'],
    title: 'Select all',
    category: 'Selection',
    effect: 'view',
    safe: true,
    async run() {
      // within the kinds selected (plugin › Selection › A selection of any kind): each node's whole part, and the
      // structures' atoms when they hold some or nothing is selected (as before)
      const nodes = model().nodes.value;
      if (nodes.size) {
        const next = await wholeNodes(nodes);
        // one write, one history entry (atoms and nodes together)
        const atoms = model().hasAtoms ? nonEmpty(targets.resolveLoci({ select: { all: true } }).loci) : new Map();
        const count = model().replace(atoms, next);
        return counted(count, true, 'Selected everything of the kinds selected');
      }
      const { atoms, changed } = model().apply('set', targets.resolveLoci({ select: { all: true } }), 'element');
      return counted(atoms, changed, 'Selected everything');
    },
  };

  const clear: StructCommand = {
    id: 'selection.clear',
    title: 'Clear selection',
    category: 'Selection',
    // a dashed outline crossed out: a close stays `x` (plugin › Selection)
    icon: 'square-dashed-x',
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
    return counted(count, true, `Restored ${model().summary.value.label}`);
  };

  /** Each node's whole part (Select all), or what it lacks (Invert), with the kinds' chunk (kinds › nodesBy). */
  const nodesBy = async (
    nodes: ReadonlyMap<Ref, NodeSelected>,
    f: (whole: Loci, n: NodeSelected, k: KindAdapter) => Loci,
  ) => ({ out: (await loadKinds()).nodesBy(nodes, (ref, kind) => nodeData(ctx.engine, ref, kind), f) });
  const wholeNodes = async (nodes: ReadonlyMap<Ref, NodeSelected>) => (await nodesBy(nodes, (whole) => whole)).out;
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

  /** The structures holding atoms of a resolution. */
  const nonEmpty = (loci: ReadonlyMap<Ref, StructureElement.Loci>) =>
    new Map([...loci].filter(([, l]) => !StructureElement.Loci.isEmpty(l)));

  /** Each structure in scope with the selection's atoms there (none where nothing is). */
  const inScope = () => targets.resolveLoci({ select: { selection: true } }).loci;
  const invertedAtoms = () => {
    const next = new Map<Ref, StructureElement.Loci>();
    for (const [ref, loci] of inScope()) {
      next.set(ref, StructureElement.Loci.subtract(StructureElement.Loci.all(loci.structure), loci));
    }
    return next;
  };

  const invert: StructCommand<object, { count: number }> = {
    id: 'selection.invert',
    needs: ['loaded'],
    title: 'Invert selection',
    category: 'Selection',
    effect: 'view',
    safe: true,
    async run() {
      // within the kinds selected (plugin › Selection › A selection of any kind): a node's part inverted on its node,
      // the atoms in every structure in scope when atoms are selected or nothing is
      const nodes = model().nodes.value;
      if (nodes.size) {
        const parts = model().hasAtoms ? invertedAtoms() : new Map<Ref, StructureElement.Loci>();
        const { out } = await nodesBy(nodes, (whole, n, k) => k.subtract(whole, n.loci));
        // one write, one history entry (atoms and nodes together)
        const count = model().replace(parts, out);
        return counted(count, true, `Inverted: ${model().summary.value.label}`);
      }
      const count = model().replace(invertedAtoms());
      return counted(count, true, `Inverted: ${model().summary.value.label}`);
    },
  };

  /** Something of any kind selected: Expand to and Around read every part (plugin › Selection › A selection of any kind). */
  const needsAny = () =>
    model().isEmpty ? ({ message: 'Select something first', code: 'struct.selection.empty' } as const) : true;

  const around: StructCommand<{ radius?: number; wholeResidues?: boolean }, { count: number }> = {
    id: 'selection.around',
    needs: ['loaded-structure'],
    title: 'Select around',
    category: 'Selection',
    effect: 'view',
    safe: true,
    when: needsAny,
    params: () => ({
      radius: optional(PD.Numeric(ctx.config.selection.aroundRadius, { min: 0, max: 100, step: 0.5 })),
      wholeResidues: optional(PD.Boolean(true)),
    }),
    async run(args) {
      const radius = args.radius ?? ctx.config.selection.aroundRadius;
      const next = new Map<Ref, StructureElement.Loci>();
      const whole = (l: StructureElement.Loci) =>
        args.wholeResidues === false ? l : StructureElement.Loci.extendToWholeResidues(l);
      for (const [ref, loci] of model().parts.value)
        next.set(ref, whole(StructureElement.Loci.extendToRadius(loci, radius)));
      // a node's part: the atoms of every structure in scope within `radius` of its bounding sphere; the part kept
      // the part's search a chunk of its own (`around.ts`): a session that never runs Around from a part never loads it
      const nodes = model().nodes.value;
      const { atomsNear, spheresOf } = nodes.size ? await import('../../selection/around.js') : ({} as never);
      const spheres = nodes.size ? spheresOf(nodes.values()) : [];
      if (spheres.length) {
        for (const [ref, all] of targets.resolveLoci({ select: { all: true } }).loci) {
          const near = atomsNear(all.structure, spheres, radius);
          if (StructureElement.Loci.isEmpty(near)) continue;
          const had = next.get(ref);
          next.set(ref, had ? StructureElement.Loci.union(had, whole(near)) : whole(near));
        }
      }
      const count = model().replace(next);
      return counted(count, true, `Selected within ${radius} Å`);
    },
  };

  const expand: StructCommand<{ by?: Granularity }, { count: number }> = {
    id: 'selection.expand',
    needs: ['loaded'],
    title: 'Expand selection',
    category: 'Selection',
    effect: 'view',
    safe: true,
    when: needsAny,
    params: () => ({ by: granularityParam() }),
    // a level of atoms over other kinds only: refused with why (a node's whole is Structure's)
    check: (args) =>
      model().hasAtoms || (args.by ?? 'residue') === 'structure'
        ? undefined
        : {
            message: `No ${LevelWords[(args.by as Granularity | undefined) ?? 'residue'][1]} in ${model().summary.value.others}: Structure makes each whole`,
            code: 'struct.selection.bad-level',
            field: 'by',
          },
    async run(args) {
      const by = args.by ?? 'residue';
      const before = model().parts.value;
      const next = new Map<Ref, StructureElement.Loci>();
      for (const [ref, loci] of before) next.set(ref, applyGranularity(loci, by));
      // Structure: a node's part its whole node (a whole volume, shape, list); the other levels are atoms'
      const nodes = by === 'structure' && model().nodes.value.size ? await wholeNodes(model().nodes.value) : undefined;
      const sameNodes = !nodes || [...nodes].every(([ref, n]) => model().nodes.value.get(ref)?.words === n.words);
      if (sameParts(before, next) && sameNodes)
        return {
          ...Unchanged(`Already whole ${LevelWords[by][1]}`),
          data: { count: model().summary.value.count.atoms },
        };
      const count = model().replace(next, nodes);
      return counted(count, true, `Expanded to whole ${LevelWords[by][1]}`);
    },
  };

  // which mode, which level is on now: what a choice of them shows (ui's commands §2.6), a state each, made once
  const inMode = memoize1((mode: string) => derive(model().mode, (m) => m === mode));
  const atLevel = memoize1((at: string) => {
    const [kind, level] = at.split(' ');
    return derive(model().levels, (l) => l[kind as SelectionKind] === level);
  });

  const setMode: StructCommand<{ mode?: 'interact' | 'select' }> = {
    id: 'selection.set-mode',
    title: 'Set click mode',
    category: 'Selection',
    effect: 'view',
    safe: true,
    shortcut: { key: 'v' },
    scope: 'canvas',
    params: () => ({ mode: optional(PD.Select('interact', PD.arrayToOptions(['interact', 'select'] as const))) }),
    on: (_c, given) => (typeof given?.mode === 'string' ? inMode(given.mode) : undefined),
    async run(args) {
      const mode = args.mode ?? (model().mode.value === 'select' ? 'interact' : 'select');
      if (!model().setMode(mode)) return Unchanged(`Already in ${mode} mode`);
      return {
        changed: true,
        // what a click does there, where it is what the mode is for (a page's bindings, a plugin with no focus)
        message:
          mode === 'select'
            ? `Select mode${clickRuns(ctx, mode) === 'selection.toggle' ? ': a click adds or removes' : ''}`
            : `Interact mode${/^focus\.(set|toggle)$/.test(clickRuns(ctx, mode) ?? '') ? ': a click focuses' : ''}`,
      };
    },
  };

  const setGranularity: StructCommand<{ gesture?: 'select'; kind?: SelectionKind; level: Granularity | NodeLevel }> = {
    id: 'selection.set-granularity',
    title: 'Set picking level',
    category: 'Selection',
    effect: 'view',
    safe: true,
    params: () => ({
      gesture: optional(PD.Select('select', PD.arrayToOptions(['select'] as const))),
      kind: optional(PD.Select<SelectionKind>('structure', PD.arrayToOptions(Kinds))),
      level: PD.Select<Granularity | NodeLevel>('residue', PD.arrayToOptions([...Levels, ...NodeLevels])),
    }),
    on: (_c, given) =>
      typeof given?.level === 'string' ? atLevel(`${given.kind ?? 'structure'} ${given.level}`) : undefined,
    // one level kept per kind: a level of another kind is refused on its field
    check: (args) => {
      const kind = (args.kind as SelectionKind | undefined) ?? 'structure';
      const ok =
        kind === 'structure'
          ? Levels.includes(args.level as Granularity)
          : KindLevels[kind].includes(args.level as NodeLevel);
      return ok
        ? undefined
        : { message: `A ${kind} has no level '${args.level}'`, code: 'struct.selection.bad-level', field: 'level' };
    },
    async run(args) {
      // choosing a level turns Select on (F-SEL-2)
      const level = model().setLevel(args.kind ?? 'structure', args.level);
      const mode = model().setMode('select');
      // the level's words (the level menu's), never its id
      const words = args.level in LevelWords ? LevelWords[args.level as Granularity][0] : args.level.replace('-', ' ');
      if (!level && !mode) return Unchanged(`Already picking by ${words}`);
      return { changed: true, message: `Picking by ${words}` };
    },
  };

  type OnExisting = 'replace' | 'suffix';
  const saveNamed: StructCommand<{ name: string; target?: TargetInput; onExisting?: OnExisting }, { name: string }> = {
    id: 'selection.save-named',
    needs: ['loaded-structure'],
    title: 'Save selection as…',
    category: 'Selection',
    effect: 'commit',
    params: () => ({
      name: PD.Text(''),
      target: optional(PD.Value<TargetInput>('selection')),
      onExisting: optional(
        PD.Select<OnExisting>(ctx.config.selection.saveNamed.onExisting, [
          ['replace', 'Replace'],
          ['suffix', 'Keep both'],
        ]),
      ),
    }),
    check: (args) => {
      const word = targets.word(args.name as string);
      if (word) {
        const message = `'${(args.name as string).trim()}' is a word that '${word.owner}' adds: ${word.word.about}. Take another name`;
        return { message, code: 'struct.compose.duplicate-word', field: 'name' };
      }
      if (args.target === undefined && !model().hasAtoms) {
        // a named selection is atoms: over other kinds only it says so
        const message = model().noAtoms() ?? 'Select something first';
        return { message, code: 'struct.selection.empty', field: 'target' };
      }
      return targetRefusal(targets, args.target as TargetInput | undefined);
    },
    async run(args) {
      const name = args.name.trim();
      if (!name) throw codedError('struct.target.unreadable', 'A named selection needs a name');
      // the live parts read now: a named selection never stores a live reference (EC-279)
      const read = targets.readInput(args.target ?? 'selection');
      const r = targets.resolveLoci(read);
      // the atoms it is now, in the structures there are: one loaded later is not in it. Nothing now is kept as it was
      // written, for these structures (EC-271)
      const target = model().fixed(r) ?? targets.snapshot({ ...read, structures: [...r.loci.keys()] });
      const list = model().named.value;
      let saved = name;
      if ((args.onExisting ?? ctx.config.selection.saveNamed.onExisting) === 'suffix') {
        for (let i = 2; findNamed(list, saved); i++) saved = `${name} (${i})`;
      }
      // languages read a name in any case: two that differ in it alone would be one of them, hidden
      const same = findNamed(list, saved);
      const at = same ? list.indexOf(same) : -1;
      if (same?.name === saved && targets.key(list[at].target) === targets.key(target)) {
        return { ...Unchanged(`'${saved}' is already this selection`), data: { name: saved } };
      }
      const entry: NamedSelection = { name: saved, target };
      model().setNamed(at >= 0 ? list.map((n, i) => (i === at ? entry : n)) : [...list, entry]);
      const { atoms } = targets.resolve(target).count;
      const message = `Saved '${saved}' as ${atoms === 1 ? 'this atom' : `these ${atoms.toLocaleString('en-US')} atoms`}`;
      return { changed: true, undoable: true, message, data: { name: saved } };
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
      // in the case it was saved in, else any, as it is read
      const list = model().named.value;
      const saved = findNamed(list, args.name)!.name;
      model().setNamed(list.filter((n) => n.name !== saved));
      return { changed: true, undoable: true, message: `Removed '${saved}'` };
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
      madeAgain: ctx.models.scene.madeAgain,
      maxSteps: ctx.config.history.limit,
      nodeData: (ref, kind) => (ctx.models.scene.get(ref) ? nodeData(ctx.engine, ref, kind) : undefined),
      nodeOfPick: (loci) => nodeOfPick(ctx.engine, loci, (ref, kind) => ctx.models.scene.get(ref)?.kind === kind),
      // several structures selected: each named in the words as the scene tells them apart ("1CBS", "1CBS (2)")
      name: (ref) =>
        sceneDisplayLabels(ctx.models.scene.roots.value).get(ref) ?? ctx.models.scene.get(ref)?.label ?? ref,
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
        // a structure reader on a selection of other kinds only says what it reads (plugin › Selection, Consumers)
        selectionNoAtoms: () => selection.noAtoms(),
        named: (name, exact) => selection.namedTarget(name, exact),
      }),
      ctx.checkpoint.add({
        id: 'selections',
        revision: () => selection.namedRevision,
        checkpoint: () => selection.named.value,
        restore: (saved) => selection.setNamed(saved as readonly NamedSelection[]),
        hold: () => selection.hold(),
        session: {
          kind: 'selections',
          item: 'named-selection',
          param: 'selection',
          include: 'selections',
          items: (saved) =>
            (saved as readonly NamedSelection[]).map((n, i) => ({ id: `named-${i + 1}`, value: toSaved(n) })),
          value: (items) => items.map((i) => fromSaved(i.value as SavedNamed)),
          absent: () => [],
        },
      }),
      ctx.checkpoint.add({
        id: 'selecting-steps',
        revision: () => 0,
        checkpoint: () => selection.steps,
        restore: (saved) => selection.setSteps(saved as typeof selection.steps),
        reset: () => {
          selection.steps = [];
        },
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
