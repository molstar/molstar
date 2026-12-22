/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `focus` feature (plugin › Focus): what is looked at closely, transient (never saved, never undone), with a short
// history for "Focus again". `focus.set` writes the engine's focus (its surroundings drawn by
// `focus.behavior.surroundings`, plugin › Focus › Surroundings) and frames
// the camera when asked; `focus.keep` makes the focus a component, so a session keeps it. A focus whose structure
// changes is cleared by the model; `focus.behavior.on-switch` (off) focuses it again after a switch. `focus.escape`,
// Escape's last rung: the focus cleared, else the selection.

import { State, derive, type ReadonlyState } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { lociLabel } from '@molstar/model/model/label';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand } from '../../commands/types.js';
import { optional, Unchanged } from '../../models/scene-edit.js';
import { codedError } from '../../reporting/errors.js';
import { sceneDisplayLabels } from '../../models/scene-labels.js';
import type { BehaviorParams, StructBehavior } from '../../behaviors/types.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import { currentFollowsSelection, focusFollowsStructures } from '../../selection/reactions.js';
import type { Address, Ref, Target, TargetInput } from '../../selection/types.js';
import { ensureComponents } from '../component/index.js';
import { type FocusEntry, focusEntries } from './entries.js';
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
  readonly versions: readonly object[];
}

/** `plugin.models.focus`: transient. */
export class StructFocusModel {
  readonly #current = new State<FocusState | undefined>(undefined);
  readonly #history = new State<readonly Target[]>([]);
  readonly current: ReadonlyState<{ target: Target; options: FocusOptions; label: string } | undefined> =
    this.#current.asReadonly;
  /** Recent foci, newest first, bounded by `config.focus.history.limit`. */
  readonly history: ReadonlyState<readonly Target[]> = this.#history.asReadonly;
  readonly structure: ReadonlyState<Ref | undefined> = derive(this.#current, (c) => c?.structure);
  /** Every structure focused (none: nothing is). */
  readonly structures: ReadonlyState<readonly Ref[]> = derive(this.#current, (c) => c?.structures ?? NoRefs);
  /**
   * A focus the model cleared because its structure changed (a switch), until the next set or clear: a new object each
   * time, so a reader tells this clearing from an earlier one.
   */
  lost: { readonly target: Target } | undefined;

  constructor(private readonly limit: () => number) {}

  set(state: FocusState, key: (t: Target) => string) {
    const k = key(state.target);
    const rest = this.#history.value.filter((t) => key(t) !== k);
    this.lost = undefined;
    this.#current.set(state);
    this.#history.set([state.target, ...rest].slice(0, Math.max(0, this.limit())));
  }

  /** Recent foci forgotten (a cleared session). */
  forget() {
    if (this.#history.value.length) this.#history.set([]);
  }

  clear(lost?: Target): boolean {
    this.lost = lost ? { target: lost } : undefined;
    if (!this.#current.value) return false;
    this.#current.set(undefined);
    return true;
  }

  get state(): FocusState | undefined {
    return this.#current.value;
  }
}

const NoRefs: readonly Ref[] = [];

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
      if ((args.frame ?? config.focus.frame) && engine.canvas3d) engine.managers.camera.focusLoci(nodes);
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
    const label = focusLabel(all, (ref) => names?.get(ref) ?? ctx.models.scene.get(ref)?.label ?? ref, structures);
    model().set({ target: stored, label, options, structure, structures, versions: all.map((l) => l.structure) }, (t) =>
      targets.key(t),
    );
    engine.managers.structure.focus.set({ loci, label, ...(all.length > 1 ? { more: all.slice(1) } : {}) });
    if (frame && engine.canvas3d)
      engine.managers.camera.focusLoci(nodes.length || all.length > 1 ? [...all, ...nodes] : loci);
    const where = hits.length > 1 ? ` in ${hits.length} structures` : '';
    return { changed: true, message: `Focused${where}` };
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

  const set: StructCommand<FocusArgs> = {
    id: 'focus.set',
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
    async run(args) {
      await ctx.targets.prepare(args.target);
      return focus(args.target, args);
    },
  };

  const clear: StructCommand = {
    id: 'focus.clear',
    title: 'Unfocus',
    category: 'Focus',
    effect: 'view',
    safe: true,
    async run() {
      if (!model().clear()) return Unchanged('Nothing is focused');
      engine.managers.structure.focus.clear();
      return { changed: true, message: 'Unfocused' };
    },
  };

  // Escape's last rung (plugin › Focus › Escape): one thing a press, the focus first (what a click made, the more
  // transient), then the selection (what the person built); nothing to clear changes nothing and says nothing
  const escape: StructCommand = {
    id: 'focus.escape',
    title: 'Clear the focus, else the selection',
    category: 'Focus',
    effect: 'view',
    safe: true,
    alias: ['escape', 'unfocus', 'deselect'],
    async run() {
      if (model().clear()) {
        engine.managers.structure.focus.clear();
        return { changed: true, message: 'Unfocused' };
      }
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

  return [set, clear, escape, again, history, keep, entries];
}

function sameRefs(a: readonly Ref[], b: readonly Ref[]) {
  return a.length === b.length && a.every((r, i) => r === b[i]);
}

/**
 * The focus named as v5's focus named it (`REA 200 | A`); in several structures, each structure's (up to three, as
 * the selection's summary: `viewerSpec.selection.summary.namedStructures`) and "and N more structures".
 */
function focusLabel(
  loci: readonly StructureElement.Loci[],
  structureLabel: (ref: Ref) => string,
  refs: readonly Ref[],
): string {
  const one = (l: StructureElement.Loci) => lociLabel(l, { reverse: true, hidePrefix: true, htmlStyling: false });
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
    const s = ctx.models.focus.state;
    if (!s) return;
    const data = s.structures.map((ref) => ctx.models.scene.structureData(ref));
    if (data.every((d, i) => d === s.versions[i])) return;
    // one gone clears the focus with nothing to focus again; all there but one switched keeps its target
    ctx.models.focus.clear(data.every((d) => d) ? s.target : undefined);
    ctx.engine.managers.structure.focus.clear();
  };
}

/**
 * The focus before a gesture that makes its structure again; the returned function focuses it again if that cleared it
 * (the camera left alone), unless something else is focused since.
 */
function holdFocus(ctx: StructFeatureContext): () => void {
  const { focus } = ctx.models;
  const was = focus.state;
  return () => {
    if (!was || focus.state || focus.lost?.target !== was.target) return;
    const { loci } = ctx.targets.resolveLoci({ structures: was.structures, select: was.target.select });
    const all = was.structures.flatMap((ref) => loci.get(ref) ?? []);
    if (all.length !== was.structures.length) return;
    focus.set({ ...was, versions: all.map((l) => l.structure) }, (t) => ctx.targets.key(t));
    ctx.engine.managers.structure.focus.set({
      loci: all[0],
      label: was.label,
      ...(all.length > 1 ? { more: all.slice(1) } : {}),
    });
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
  models: (ctx) => ({ focus: new StructFocusModel(() => ctx.config.focus.history.limit) }),
  commands: focusCommands,
  behaviors: [FocusOnSwitch, FocusSurroundings],
  init(ctx) {
    const focus = ctx.models.focus;
    const offs = [
      ctx.targets.connect({
        focusTarget: () => focus.state && { structures: focus.state.structures, select: focus.state.target.select },
      }),
      focusFollowsStructures(ctx.engineData, focusStillThere(ctx)),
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
        reset: () => focus.forget(),
        hold: () => holdFocus(ctx),
      }),
    );
    const surroundings = followSurroundings(ctx);
    // the drawing undone first, awaited: the engine is still there (plugin › Lifecycle)
    return async () => {
      await surroundings();
      for (const off of offs.reverse()) off();
    };
  },
};
