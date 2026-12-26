/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `focus` feature (plugin › Focus): what is looked at closely, transient (never saved, never undone), with a short
// history for "Focus again". `focus.set` writes the engine's focus (its surroundings drawn by
// `focus.behavior.surroundings`, plugin › Focus › Surroundings) and frames
// the camera when asked; `focus.keep` makes the focus a component, so a session keeps it. A focus whose structure
// changes is cleared by the model; one ended by a person or a host takes the camera back to before it (`focus.leave`, a
// click on nothing; `focus.toggle`, a click on what is focused); `focus.behavior.on-switch` (off) focuses it again after a switch. `focus.escape`,
// Escape's last rung: the focus cleared, else the selection.

import { State, derive, type ReadonlyState } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Loci } from '@molstar/model/model/loci';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand } from '../../commands/types.js';
import { optional, Unchanged } from '../../models/scene-edit.js';
import { codedError } from '../../reporting/errors.js';
import { sceneDisplayLabels } from '../../models/scene-labels.js';
import type { BehaviorParams, StructBehavior } from '../../behaviors/types.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import { sameStructure, type StructureTrace, traceOf } from '../../selection/identity.js';
import { shortName } from '../../selection/names.js';
import { moveTarget, nameTarget } from '../../selection/places.js';
import type { Numbering } from '../../selection/words.js';
import { byNumbers } from '../../selection/numbers-read.js';
import { countsOf } from '../../selection/reader.js';
import { currentFollowsSelection, focusFollowsStructures } from '../../selection/reactions.js';
import type { Address, Ref, Target, TargetInput } from '../../selection/types.js';
import { ensureComponents } from '../component/index.js';
import { type FocusEntry, focusEntries } from './entries.js';
import { FocusCleared } from './words.js';
import { cameraMoves, CameraWayBack } from '../camera/moves.js';
import { FocusLoadedAlready } from './loaded-already.js';
import { FocusSurroundings, followSurroundings } from './surroundings.js';
import { isEmptyResolution, notFound, targetRefusal } from '../selection/index.js';

/** v5's surroundings radius (its focus representation's `expandRadius`). */
export const FocusRadius = { min: 1, max: 10, step: 1 } as const;

export interface FocusOptions {
  /** The surroundings' radius (Å). */
  readonly surroundings: number;
  readonly showInteractions: boolean;
  readonly frame: boolean;
}

export interface FocusState {
  readonly target: Target;
  /** What is focused in words, as v5's focus named it (`REA 200 | A`): never the target's keyword. */
  readonly label: string;
  readonly options: FocusOptions;
  /** The structure it is in, the first of `structures` (the current rule's `focused`). */
  readonly structure: Ref;
  /** Every structure it is in (EC-72: a target across several focuses in each), `structure` first. */
  readonly structures: readonly Ref[];
  /** Each structure's version focused, as `structures` (a switch makes another). */
  readonly versions: readonly Structure[];
}

/** `plugin.models.focus`: transient. */
export class StructFocusModel {
  readonly #current = new State<FocusState | undefined>(undefined);
  readonly #history = new State<readonly Target[]>([]);
  /** Every recent focus with what its structures were, newest first: `history` has those on them still. */
  #recent: readonly Recent[] = [];
  readonly current: ReadonlyState<{ target: Target; options: FocusOptions; label: string } | undefined> =
    this.#current.asReadonly;
  /**
   * Recent foci, newest first, bounded by `config.focus.history.limit`; one whose structure's ref holds another entry is
   * out until its own is back.
   */
  readonly history: ReadonlyState<readonly Target[]> = this.#history.asReadonly;
  readonly structure: ReadonlyState<Ref | undefined> = derive(this.#current, (c) => c?.structure);
  /** Every structure focused (none: nothing is). */
  readonly structures: ReadonlyState<readonly Ref[]> = derive(this.#current, (c) => c?.structures ?? NoRefs);
  /**
   * A focus the model cleared because its structure changed (a switch), until the next set or clear: a new object each
   * time, so a reader tells this clearing from an earlier one.
   */
  lost: { readonly target: Target; readonly was: Target } | undefined;
  /**
   * A story's step ends the focus before it shows (plugin › Focus › Its end), the feature's; `camera`: the step puts the
   * camera itself.
   */
  leave?: (camera: boolean) => void | Promise<void>;
  /** The focus the model cleared itself (its structure gone or changed), until the next set or clear: `holdFocus`'s. */
  taken: Target | undefined;

  constructor(
    private readonly limit: () => number,
    private readonly data: (ref: Ref) => Structure | undefined,
  ) {}

  set(state: FocusState, key: (t: Target) => string) {
    const k = key(state.target);
    const rest = this.#recent.filter((r) => key(r.target) !== k || !this.#history.value.includes(r.at));
    this.lost = this.taken = undefined;
    this.#current.set(state);
    const on = state.versions.map((s) => traceOf(s));
    nameTarget(state.target, this.data);
    this.#recent = [{ target: state.target, at: state.target, on, refs: state.structures }, ...rest].slice(
      0,
      Math.max(0, this.limit()),
    );
    this.follow();
  }

  /** What `history` offers for the structures there now (one gone keeps its foci: an undo brings it back). */
  follow() {
    const now: Target[] = [];
    for (const r of this.#recent) {
      const there = r.refs.every((ref, i) => {
        const s = this.data(ref);
        return !s || r.on[i].is(s);
      });
      // its exact atoms where they are now, from those first focused: what a structure between lacked is back
      if (!there) continue;
      if (moveTarget(r.at, this.data) !== r.at) {
        const at = moveTarget(r.target, this.data);
        if (!at) continue;
        r.at = at;
      }
      now.push(r.at);
    }
    const was = this.#history.value;
    if (now.length !== was.length || now.some((t, i) => t !== was[i])) this.#history.set(now);
  }

  /** Recent foci forgotten (a cleared session). */
  forget() {
    this.#recent = [];
    if (this.#history.value.length) this.#history.set([]);
  }

  /** `itself`: the model's own clearing, `lost` what a switch leaves to focus again. */
  clear(itself?: { readonly lost?: StructFocusModel['lost'] }): boolean {
    this.lost = itself?.lost;
    this.taken = itself ? this.#current.value?.target : undefined;
    if (!this.#current.value) return false;
    this.#current.set(undefined);
    return true;
  }

  get state(): FocusState | undefined {
    return this.#current.value;
  }
}

const NoRefs: readonly Ref[] = [];

const WaysBack = new WeakMap<object, CameraWayBack>();

/** The camera's way back from the focus (plugin › Focus › Its end). */
function wayBack(ctx: StructFeatureContext): CameraWayBack {
  let w = WaysBack.get(ctx.config);
  if (!w) WaysBack.set(ctx.config, (w = new CameraWayBack(ctx, ctx.config.views.defaultId)));
  return w;
}

/** v5's framing of a focus, eased as every command's move. */
function frameLoci(ctx: StructFeatureContext, loci: Loci | Loci[]) {
  const moves = cameraMoves(ctx);
  ctx.engine.managers.camera.focusLoci(loci, { durationMs: moves.duration(), ...moves.ease() });
}

/**
 * The focus ended, whatever by: the camera goes back with it, unless what ended it puts it somewhere itself (`stays`).
 */
function endFocus(ctx: StructFeatureContext, stays = false): boolean {
  if (!ctx.models.focus.clear()) return false;
  ctx.engine.managers.structure.focus.clear();
  if (stays) wayBack(ctx).drop();
  else wayBack(ctx).back();
  return true;
}

/** A recent focus: what was focused, on what its structures were (`on`), and that `at` its atoms in them now. */
interface Recent {
  readonly target: Target;
  at: Target;
  readonly on: readonly StructureTrace[];
  readonly refs: readonly Ref[];
}

declare module '../../commands/types.js' {
  interface StructModels {
    /** What is looked at closely (plugin › Focus). */
    readonly focus: StructFocusModel;
  }
}

type FocusArgs = { target: TargetInput } & Partial<FocusOptions> & { radius?: number; add?: boolean };

const hasNode = (a: Address): boolean =>
  'node' in a || ('combine' in a && a.of.some(hasNode)) || ('around' in a && hasNode(a.around));

/** A structure's focus entries (plugin › Focus › Entries). */
export interface FocusEntries {
  readonly structure: Ref;
  readonly entries: readonly FocusEntry[];
}

declare module '../../commands/table.js' {
  interface StructCommandTable {
    'focus.set': Cmd<FocusArgs>;
    'focus.clear': Cmd<Record<never, never>>;
    /** A click on nothing (plugin › Focus › Its end): the focus ended, or, with none, the camera reset. */
    'focus.leave': Cmd<Record<never, never>>;
    /** A click on something: focused, or the focus ended when it is what is focused. */
    'focus.toggle': Cmd<{ target: TargetInput }>;
    /** Escape's last rung (plugin › Focus › Escape): the focus cleared, else the selection; one a press. */
    'focus.escape': Cmd<Record<never, never>>;
    'focus.again': Cmd<{ index?: number }>;
    'focus.history': Cmd<Record<never, never>, readonly Target[]>;
    /** What can be focused, per structure (v5's focus menu): computed on the call, once per structure version. */
    'focus.entries': Cmd<{ structures?: readonly Ref[] }, readonly FocusEntries[]>;
    /** "Keep this view": the focus made a component. */
    'focus.keep': Cmd<{ label?: string }, { ref: Ref }>;
  }
}

export function focusCommands(ctx: StructFeatureContext): StructCommand[] {
  const { engine, targets, config } = ctx;
  const model = () => ctx.models.focus;

  /** Focuses `input`: in each structure it selects atoms in (EC-72), drawn, framed together. */
  const focus = (input: TargetInput, args: Partial<FocusOptions> & { radius?: number; add?: boolean }) => {
    const target = withFocus(targets.readInput(input), args.add);
    const live = 'selection' in target.select || ('live' in target.select && target.select.live === 'selection');
    // the live selection's parts of other kinds (a volume's cells, a shape's groups): framed with it, no surroundings
    // (those are atoms'); none of its atoms: they are framed alone (plugin › Selection › A selection of any kind)
    const nodes = live ? [...ctx.models.selection.nodes.value.values()].map((n) => n.loci) : [];
    if (nodes.length && !ctx.models.selection.hasAtoms) {
      const c = engine.canvas3d;
      if ((args.frame ?? config.focus.frame) && c)
        cameraMoves(ctx).move(config.views.defaultId, c, () => frameLoci(ctx, nodes));
      return { changed: true, message: `Framed ${ctx.models.selection.summary.value.label}` };
    }
    const r = targets.resolveLoci(target);
    if (isEmptyResolution(r)) notFound(targets, r);
    const hits = [...r.loci].filter(([, l]) => !StructureElement.Loci.isEmpty(l));
    const structures = hits.map(([ref]) => ref);
    const all = hits.map(([, l]) => l);
    const [structure, loci] = hits[0];
    const options: FocusOptions = {
      surroundings: args.surroundings ?? args.radius ?? config.focus.radius,
      showInteractions: args.showInteractions ?? true,
      frame: args.frame ?? config.focus.frame,
    };
    // what is focused is stored, never the live selection nor a node's ref (focus again, and what reads the focus, read
    // what was focused: a rebuilt component's ref is gone)
    const stored = live
      ? targets.snapshot({ structures, select: target.select })
      : hasNode(target.select)
        ? targets.snapshot(target)
        : target;
    const now = model().state;
    const same = !!now && sameRefs(now.structures, structures) && targets.key(now.target) === targets.key(stored);
    if (same && sameOptions(now!.options, options)) return Unchanged('Already focused');
    // a refocus of what is focused with other options (its radius, its drawing) leaves the camera where the person put
    // it, unless it turns framing on (plugin › Focus)
    const frame = options.frame && (!same || !now!.options.frame);
    // structures named as Scene names them: two of one name told apart (EC-32)
    const names = hits.length > 1 ? sceneDisplayLabels(ctx.models.scene.roots.value) : undefined;
    const label = focusLabel(
      all,
      (ref) => names?.get(ref) ?? ctx.models.scene.get(ref)?.label ?? ref,
      structures,
      config.targets.numbering,
    );
    model().set({ target: stored, label, options, structure, structures, versions: all.map((l) => l.structure) }, (t) =>
      targets.key(t),
    );
    focusEngine(engine, all, label);
    if (frame) wayBack(ctx).move(() => frameLoci(ctx, nodes.length || all.length > 1 ? [...all, ...nodes] : loci));
    const where = hits.length > 1 ? ` in ${hits.length} structures` : '';
    return { changed: true, message: `Focused${where}${byNumbers(targets.numbersRead(r))}` };
  };

  /** `add`: the target joined to what is focused, when it is in the focused structures (v5's shift-click); else alone. */
  const withFocus = (target: Target, add: boolean | undefined): Target => {
    const now = model().state;
    if (!add || !now) return target;
    const part = targets.snapshot(target);
    const r = targets.resolveLoci(part);
    if (isEmptyResolution(r) || ![...r.loci.keys()].every((s) => now.structures.includes(s))) return target;
    return { structures: now.structures, select: { combine: 'union', of: [now.target.select, part.select] } };
  };

  const end = () => endFocus(ctx);

  /** Whether `input` selects the very atoms focused, in each structure. */
  const isFocused = (input: TargetInput): boolean => {
    const now = model().state;
    if (!now) return false;
    const its = targets.resolveLoci({ structures: now.structures, select: now.target.select }).loci;
    const asked = [...targets.resolveLoci(targets.readInput(input)).loci].filter(
      ([, l]) => !StructureElement.Loci.isEmpty(l),
    );
    return (
      asked.length === now.structures.length &&
      asked.every(([ref, l]) => {
        const x = its.get(ref);
        return !!x && StructureElement.Loci.areEqual(x, l);
      })
    );
  };

  const set: StructCommand<FocusArgs> = {
    id: 'focus.set',
    nothing: 'nothing was focused',
    needs: ['loaded-structure'],
    title: 'Focus',
    category: 'Focus',
    effect: 'view',
    safe: true,
    params: () => ({
      target: PD.Value<TargetInput>('selection'),
      // v5's focus representation's: the radius 1–10 Å by 1, the interactions among its components
      surroundings: optional(PD.Numeric(config.focus.radius, FocusRadius)),
      radius: optional(PD.Numeric(config.focus.radius, FocusRadius)),
      showInteractions: optional(PD.Boolean(true)),
      frame: optional(PD.Boolean(config.focus.frame)),
      add: optional(PD.Boolean(false, { description: 'Join what is focused (in the same structures)' })),
    }),
    check: (args) => targetRefusal(targets, args.target as TargetInput),
    usesCanvas: (args) => args.frame ?? config.focus.frame,
    async run(args) {
      await ctx.targets.prepare(args.target);
      return focus(args.target, args);
    },
  };

  const clear: StructCommand = {
    id: 'focus.clear',
    title: 'Clear focus',
    category: 'Focus',
    effect: 'view',
    safe: true,
    async run() {
      return end() ? { changed: true, message: FocusCleared } : Unchanged('Nothing is focused');
    },
  };

  // a click on nothing (plugin › Focus › Its end): the focus ends, the camera back where it was before it; with none,
  // the camera is reset
  const leave: StructCommand = {
    id: 'focus.leave',
    title: 'Clear focus, else reset the camera',
    category: 'Focus',
    effect: 'view',
    safe: true,
    async run(_args, _ctx, signal) {
      if (end()) return { changed: true, message: FocusCleared };
      if (!ctx.commands.get('camera.reset') || !engine.canvas3d) return Unchanged('Nothing is focused');
      const r = await ctx.commands.run('camera.reset', {}, { signal });
      if (!r.ok) throw codedError(r.code, r.message);
      return r.result.changed === false
        ? Unchanged(r.message ?? 'The camera is already there')
        : { changed: true, message: r.message };
    },
  };

  // a click on something: focused, or, on what is focused, the focus ended (v5's toggle: the same atoms)
  const toggle: StructCommand<{ target: TargetInput }> = {
    id: 'focus.toggle',
    needs: ['loaded-structure'],
    title: 'Focus, or clear the focus on what is focused',
    category: 'Focus',
    effect: 'view',
    safe: true,
    params: () => ({ target: PD.Value<TargetInput>('selection') }),
    check: (args) => targetRefusal(targets, args.target as TargetInput),
    usesCanvas: () => config.focus.frame,
    async run(args) {
      await ctx.targets.prepare(args.target);
      if (isFocused(args.target) && end()) return { changed: true, message: FocusCleared };
      return focus(args.target, {});
    },
  };

  // Escape's last rung (plugin › Focus › Escape): one thing a press, the focus first (what a click made, the more
  // transient), then the selection (what the person built); nothing to clear changes nothing and says nothing
  const escape: StructCommand = {
    id: 'focus.escape',
    title: 'Clear focus, else the selection',
    category: 'Focus',
    effect: 'view',
    safe: true,
    alias: ['escape', 'unfocus', 'deselect'],
    async run() {
      if (end()) return { changed: true, message: FocusCleared };
      if (ctx.models.selection.clear()) return { changed: true, message: 'Selection cleared' };
      return Unchanged('Nothing is focused or selected');
    },
  };

  const again: StructCommand<{ index?: number }> = {
    id: 'focus.again',
    title: 'Focus again',
    category: 'Focus',
    effect: 'view',
    safe: true,
    when: () => (model().history.value.length ? true : { message: 'Nothing was focused', code: 'struct.focus.none' }),
    params: () => ({ index: optional(PD.Numeric(0, { min: 0, step: 1 })) }),
    usesCanvas: () => config.focus.frame,
    async run(args) {
      const t = model().history.value[args.index ?? 0];
      if (!t) throw codedError('struct.focus.none', 'Nothing was focused');
      return focus(t, {});
    },
  };

  const history: StructCommand<object, readonly Target[]> = {
    id: 'focus.history',
    title: 'Focus history',
    category: 'Focus',
    effect: 'read',
    safe: true,
    async run() {
      const data = model().history.value;
      return { data, message: `${data.length} recent` };
    },
  };

  const keep: StructCommand<{ label?: string }, { ref: Ref }> = {
    id: 'focus.keep',
    needs: ['loaded-structure'],
    title: 'Keep this view',
    category: 'Focus',
    effect: 'commit',
    reshapesScene: true,
    when: () => (model().state ? true : { message: 'Nothing is focused', code: 'struct.focus.none' }),
    params: () => ({ label: optional(PD.Text('Focus')) }),
    async run(args) {
      const s = model().state;
      if (!s) throw codedError('struct.focus.none', 'Nothing is focused');
      const target: Target = {
        structures: s.structures,
        select: { around: s.target.select, radius: s.options.surroundings, wholeResidues: true },
      };
      const { refs, added } = await ensureComponents(ctx, target, { label: args.label ?? 'Focus' });
      const data = { ref: refs[0] };
      if (!added.length) return { ...Unchanged('The focus is already kept'), data };
      return { changed: true, undoable: true, message: 'Kept the focus as a component', data };
    },
  };

  const entries: StructCommand<{ structures?: readonly Ref[] }, readonly FocusEntries[]> = {
    id: 'focus.entries',
    title: 'What can be focused',
    category: 'Focus',
    effect: 'read',
    safe: true,
    params: () => ({ structures: optional(PD.Value<readonly Ref[]>([])) }),
    async run(args) {
      const scene = ctx.models.scene;
      const data: FocusEntries[] = [];
      for (const ref of scene.resolveStructures(args.structures?.length ? args.structures : undefined).refs) {
        const s = scene.structureData(ref);
        if (s) data.push({ structure: ref, entries: focusEntries(s, ref) });
      }
      const n = data.reduce((a, d) => a + d.entries.length, 0);
      return { data, message: `${n} to focus` };
    },
  };

  return [set, toggle, clear, leave, escape, again, history, keep, entries];
}

function sameRefs(a: readonly Ref[], b: readonly Ref[]) {
  return a.length === b.length && a.every((r, i) => r === b[i]);
}

/**
 * The focus named as every part is ("REA 200 · Chain A"); in several structures, each structure's (up to three, as
 * the selection's summary: `viewerSpec.selection.summary.namedStructures`) and "and N more structures".
 */
function focusLabel(
  loci: readonly StructureElement.Loci[],
  structureLabel: (ref: Ref) => string,
  refs: readonly Ref[],
  numbering: Numbering,
): string {
  const one = (l: StructureElement.Loci) => shortName(l, countsOf(l), numbering);
  if (loci.length === 1) return one(loci[0]);
  const named = loci.slice(0, 3).map((l, i) => `${structureLabel(refs[i])}: ${one(l)}`);
  const rest = loci.length - named.length;
  return rest > 0 ? `${named.join('; ')} and ${rest} more structures` : named.join('; ');
}

function sameOptions(a: FocusOptions, b: FocusOptions) {
  return a.surroundings === b.surroundings && a.showInteractions === b.showInteractions && a.frame === b.frame;
}

/**
 * The focus's check on an engine update (the model keeping itself true, never a behavior): its structure gone or
 * changed (a switch) clears it, its history entry kept (EC-276); a switch keeps its target as `lost`, what
 * `focus.behavior.on-switch` focuses again.
 */
export function focusStillThere(ctx: StructFeatureContext): () => void {
  return () => {
    ctx.models.focus.follow();
    const s = ctx.models.focus.state;
    if (!s) return;
    const data = s.structures.map((ref) => ctx.models.scene.structureData(ref));
    if (data.every((d, i) => d === s.versions[i])) return;
    // one gone, or another entry in its place, clears the focus with nothing to focus again; a switch keeps its target
    const same = data.every((d, i) => d && sameStructure(s.versions[i], d));
    const target = same ? moveTarget(s.target, (ref) => ctx.models.scene.structureData(ref)) : undefined;
    ctx.models.focus.clear({ lost: target && { target, was: s.target } });
    // nothing to go back from: the camera stays where it is
    wayBack(ctx).drop();
    ctx.engine.managers.structure.focus.clear();
  };
}

/**
 * The engine's focus follows the model's (plugin › Focus): cleared by other than this feature (a snapshot applied, a
 * MolViewSpec loaded: each writes its own tree, the drawing's cells not in it) while the structures are as they were,
 * it is set again, which draws it again. After the clearing has reached every listener: set within it, those after this
 * one would hear the clearing last.
 */
function engineFollowsFocus(ctx: StructFeatureContext): () => void {
  const { engine, models } = ctx;
  const manager = engine.managers.structure.focus;
  let disposed = false;
  const again = () => {
    const s = models.focus.state;
    if (disposed || !s || manager.current) return;
    if (!s.structures.every((ref, i) => models.scene.structureData(ref) === s.versions[i])) return;
    const { loci } = ctx.targets.resolveLoci({ structures: s.structures, select: s.target.select });
    const all = s.structures.flatMap((ref) => loci.get(ref) ?? []);
    if (all.length === s.structures.length) focusEngine(engine, all, s.label);
  };
  const sub = manager.behaviors.current.subscribe((entry) => {
    if (!entry && models.focus.state)
      void engine.pendingWork.track('focus', 'focus kept', Promise.resolve().then(again));
  });
  return () => {
    disposed = true;
    sub.unsubscribe();
  };
}

/** The engine's focus on each structure's part, the first the entry's own. */
function focusEngine(engine: StructFeatureContext['engine'], all: readonly StructureElement.Loci[], label: string) {
  engine.managers.structure.focus.set({ loci: all[0], label, ...(all.length > 1 ? { more: all.slice(1) } : {}) });
}

/**
 * The focus before a gesture that makes its structure again; the returned function focuses it again if that cleared it
 * (the camera left alone), unless something else is focused since.
 */
function holdFocus(ctx: StructFeatureContext): () => void {
  const { focus } = ctx.models;
  const was = focus.state;
  const home = wayBack(ctx).held;
  return () => {
    if (!was || focus.state || focus.taken !== was.target) return;
    const data = (ref: Ref) => ctx.models.scene.structureData(ref);
    // the same structures there again, whether they changed or went meanwhile
    if (!was.structures.every((ref, i) => data(ref) && sameStructure(was.versions[i], data(ref)!))) return;
    const target = focus.lost?.target ?? moveTarget(was.target, data);
    if (!target) return;
    const { loci } = ctx.targets.resolveLoci({ structures: was.structures, select: target.select });
    const all = was.structures.flatMap((ref) => loci.get(ref) ?? []);
    if (all.length !== was.structures.length) return;
    focus.set({ ...was, target, versions: all.map((l) => l.structure) }, (t) => ctx.targets.key(t));
    focusEngine(ctx.engine, all, was.label);
    wayBack(ctx).hold(home);
  };
}

/** The commands that switch what a structure shows: a focus on it is cleared, and focused again when this is on. */
const Switches = new Set(['structure.set-assembly', 'structure.set-model', 'structure.set-symmetry']);

declare module '../../behaviors/types.js' {
  interface StructBehaviorTable {
    /** Off: after an assembly, model or symmetry switch (or its undo, redo), `focus.set` with the cleared target. */
    'focus.behavior.on-switch': Record<never, never>;
  }
}

/** `focus.behavior.on-switch`: a switch that cleared the focus (its undo and redo too) focuses its target again. */
export const FocusOnSwitch: StructBehavior<BehaviorParams<'focus.behavior.on-switch'>> = {
  id: 'focus.behavior.on-switch',
  label: 'Focus again after a switch',
  description: 'After an assembly, model or symmetry switch clears the focus, focus its target in the new one',
  params: {},
  enabled: false,
  triggers: [{ event: 'command' }, { event: 'history' }],
  register(ctx) {
    // only a clearing this move made: one from before (an earlier switch, one while it was off) is not refocused by an
    // unrelated undo
    let handled = ctx.models.focus.lost;
    const again = () => {
      const lost = ctx.models.focus.lost;
      if (!lost || lost === handled || ctx.models.focus.state) return;
      handled = lost;
      void ctx.run('focus.set', { target: lost.target });
    };
    ctx.event('command', (e) => {
      if (Switches.has(e.id) && e.result.ok && e.result.result.changed !== false) again();
    });
    ctx.event('history', (e) => e.kind !== 'committed' && again());
    return { update: () => {}, unregister: () => {} };
  },
};

export const Focus: StructFeature = {
  id: 'focus',
  title: 'Focus',
  depends: ['selection'],
  models: (ctx) => ({
    focus: new StructFocusModel(
      () => ctx.config.focus.history.limit,
      (ref) => ctx.models.scene.structureData(ref),
    ),
  }),
  commands: focusCommands,
  behaviors: [FocusOnSwitch, FocusLoadedAlready, FocusSurroundings],
  init(ctx) {
    const focus = ctx.models.focus;
    const offs = [
      ctx.targets.connect({
        focusTarget: () => focus.state && { structures: focus.state.structures, select: focus.state.target.select },
      }),
      focusFollowsStructures(ctx.engineData, focusStillThere(ctx)),
      engineFollowsFocus(ctx),
      currentFollowsSelection(ctx.models.scene, { focused: focus.structure }),
    ];
    // a cleared session forgets the recent foci: one written as an expression has no structure ref and would match atoms
    // of the next session's structures. Neither undone nor saved: the level only resets
    offs.push(
      ctx.checkpoint.add({
        id: 'focus-history',
        revision: () => 0,
        checkpoint: () => null,
        restore: () => {},
        reset: () => {
          focus.forget();
          wayBack(ctx).drop();
        },
        hold: () => holdFocus(ctx),
      }),
    );
    const surroundings = followSurroundings(ctx);
    // its drawing gone before the step's tree is made: the live behaviors are kept in it
    focus.leave = (camera) => (endFocus(ctx, camera) ? surroundings.settled() : undefined);
    // the drawing undone first, awaited: the engine is still there (plugin › Lifecycle)
    return async () => {
      await surroundings.dispose();
      for (const off of offs.reverse()) off();
    };
  },
};
