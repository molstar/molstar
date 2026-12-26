/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The loads asked for and not landed (plugin › Loading › A load under way): their order, what waits for them, and what
// a person is told of each. DOM-free.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import { structuresThatCame } from '../models/scene-current.js';
import type { StructSceneModel } from '../models/scene.js';
import { loadNames, nameKey } from '../load/subject.js';
import { codeMessage } from '../reporting/codes.js';
import { codedError } from '../reporting/errors.js';
import type { StructTargetReader } from '../selection/reader.js';
import type { Address, TargetInput } from '../selection/types.js';
import { conventionFields } from './adapter.js';
import type { StructCommand, StructRunOptions } from './types.js';
import { redactText } from '../security/text.js';

/** A load on its way, or one that failed and is not dismissed. */
export interface PendingLoad {
  readonly id: number;
  readonly command: string;
  /** What it brings: "1TQN". */
  readonly label: string;
  /**
   * Its files are read; it is read and waits for its turn (`after` lands first); it is being built; it was stopped and
   * what it did is taken back; it failed, `message` why.
   */
  readonly state: 'reading' | 'waiting' | 'building' | 'stopping' | 'failed';
  readonly after?: string;
  readonly message?: string;
}

/** `plugin.models.loads`. */
export interface LoadsModel {
  /** In the order they were asked for. */
  readonly state: ReadonlyState<readonly PendingLoad[]>;
  /** Stops one on its way: no step, nothing of it stays. */
  cancel(id: number): void;
  /** One that failed is asked for again, by the rights it had. */
  retry(id: number): void;
  /** One that failed is no longer told. */
  dismiss(id: number): void;
  /** The one Undo stops: the last asked for, while it is read and nothing was done since. */
  readonly undoes: PendingLoad | undefined;
  /**
   * Of the scene's top nodes, those shown beside the loads: what one is building is not there until it is over (its row
   * is the place of it). Undefined while what was there goes too (a session file): what is shown stays as it is.
   */
  shown<N extends { readonly id: string }>(roots: readonly N[]): readonly N[] | undefined;
}

/** How many that failed are told: a page that asks in a loop fills no list. */
const MaxFailed = 8;

/** One load from its call to its end. */
export interface LoadEntry {
  readonly id: number;
  readonly label: string;
  /** What it can be named by before it is there (`loadNames`). */
  readonly brings: ReadonlySet<string>;
  readonly origin: string;
  readonly pressed: boolean;
  /** Resolves once it is over: whether it landed. */
  readonly over: Promise<boolean>;
  readonly isOver: boolean;
  set(state: 'reading' | 'waiting' | 'building' | 'stopping', after?: string): void;
  /** Its run can be stopped so. */
  stops(cancel: () => void): void;
  /** `message`: why it failed; none for one that was stopped. */
  end(landed: boolean, message?: string): void;
}

interface Entry extends LoadEntry {
  view: PendingLoad;
  /** The latest step when it was asked for. */
  readonly step: number | undefined;
  readonly command: string;
  readonly args: object;
  readonly options: StructRunOptions;
  isOver: boolean;
  cancel?: () => void;
  /** The scene's top nodes when its building began. */
  had?: ReadonlySet<string>;
  /** Stopped before its run could be. */
  isStopped?: true;
}

export interface LoadsOptions {
  /** The latest step's id. */
  step(): number | undefined;
  /** The scene's top nodes. */
  roots(): readonly { readonly id: string }[];
  run(command: string, args: object, options: StructRunOptions): void;
}

export class Loads implements LoadsModel {
  readonly #options: LoadsOptions;
  readonly #state = new State<readonly PendingLoad[]>([]);
  /** On their way, in the order asked for. */
  #entries: Entry[] = [];
  #failed: Entry[] = [];
  #serial = 0;

  constructor(options: LoadsOptions) {
    this.#options = options;
  }

  get state(): ReadonlyState<readonly PendingLoad[]> {
    return this.#state.asReadonly;
  }

  /** Those on their way, the first asked for first. */
  get pending(): readonly LoadEntry[] {
    return this.#entries;
  }
  get isAny(): boolean {
    return this.#entries.length > 0;
  }

  add(def: StructCommand, args: object, label: string, options: StructRunOptions, pressed: boolean): LoadEntry {
    let over!: (landed: boolean) => void;
    const id = ++this.#serial;
    label = redactText(label);
    const entry: Entry = {
      id,
      label,
      brings: loadNames(args),
      command: def.id,
      args,
      options,
      pressed,
      origin: options.scope?.origin ?? 'person',
      step: this.#options.step(),
      over: new Promise<boolean>((r) => {
        over = r;
      }),
      isOver: false,
      view: { id, command: def.id, label, state: 'reading' },
      set: (state, after) => {
        if (
          entry.isOver ||
          entry.view.state === 'stopping' ||
          (entry.view.state === state && entry.view.after === after)
        )
          return;
        if (state === 'building') entry.had ??= new Set(this.#options.roots().map((n) => n.id));
        entry.view = { id, command: def.id, label, state, ...(after === undefined ? {} : { after }) };
        this.#publish();
      },
      stops: (cancel) => {
        entry.cancel = cancel;
        if (entry.isStopped) cancel();
      },
      end: (landed, message) => {
        if (entry.isOver) return;
        entry.isOver = true;
        this.#entries = this.#entries.filter((e) => e !== entry);
        // what failed before and is there now is no news
        if (landed) this.#failed = this.#failed.filter((e) => e.command !== def.id || e.label !== label);
        else if (message !== undefined) {
          entry.view = { id, command: def.id, label, state: 'failed', message };
          this.#failed = [...this.#failed, entry].slice(-MaxFailed);
        }
        this.#publish();
        over(landed);
      },
    };
    this.#entries = [...this.#entries, entry];
    this.#publish();
    return entry;
  }

  #publish() {
    this.#state.set([...this.#failed, ...this.#entries].sort((a, b) => a.id - b.id).map((e) => e.view));
  }

  cancel(id: number): void {
    const e = this.#entries.find((x) => x.id === id);
    if (e) this.#stop(e);
  }

  #stop(e: Entry) {
    if (e.cancel) e.cancel();
    else e.isStopped = true;
  }

  retry(id: number): void {
    const e = this.#failed.find((f) => f.id === id);
    if (!e) return;
    this.dismiss(id);
    const { origin, scope, pressed } = e.options;
    this.#options.run(e.command, e.args, { ...(origin ? { origin } : {}), ...(scope ? { scope } : {}), pressed });
  }

  dismiss(id: number): void {
    const left = this.#failed.filter((e) => e.id !== id);
    if (left.length === this.#failed.length) return;
    this.#failed = left;
    this.#publish();
  }

  shown<N extends { readonly id: string }>(roots: readonly N[]): readonly N[] | undefined {
    const building = this.#entries.filter((e) => e.had);
    if (!building.length) return roots;
    const now = new Set(roots.map((n) => n.id));
    if (building.some((e) => [...e.had!].some((id) => !now.has(id)))) return undefined;
    return roots.filter((n) => building.every((e) => e.had!.has(n.id)));
  }

  /** The scene is another: those asked for up to now are not wanted, nor what failed. */
  replaced(asked: number): void {
    this.#failed = this.#failed.filter((e) => e.id > asked);
    for (const e of this.#entries.filter((x) => x.id <= asked)) this.#stop(e);
    this.#publish();
  }
  /** The last asked for, ever. */
  get last(): number {
    return this.#serial;
  }

  /** What Undo stops: the last asked for, while it is read and nothing was done since (plugin › Loading). */
  get undoes(): PendingLoad | undefined {
    const e = this.#entries.at(-1);
    const isRead = e?.view.state === 'reading' || e?.view.state === 'waiting';
    return e && isRead && e.step === this.#options.step() ? e.view : undefined;
  }

  dispose(): void {
    for (const e of this.#entries) this.#stop(e);
  }
}

/** What a run waits for before it can run: `byName`, as it names what they bring, whatever is there. */
export interface Waits {
  readonly loads: readonly LoadEntry[];
  readonly byName: boolean;
}

/** What a run waits for before it can run (plugin › Loading › A load under way): of `pending`, in turn. */
export function waitsFor(
  run: {
    readonly def: StructCommand;
    readonly given: object;
    readonly pressed: boolean;
    readonly isBehavior: boolean;
    readonly origin: string;
  },
  pending: readonly LoadEntry[],
  scene: SceneNames,
): Waits {
  const none: Waits = { loads: [], byName: false };
  if (!pending.length || run.isBehavior) return none;
  const asked = pending.filter((e) => e.pressed === run.pressed && e.origin === run.origin);
  const given = run.given as Record<string, unknown>;
  // a `structure` by a name nothing there has: what brings it, or nothing does (refused at once)
  const named = Object.entries(conventionFields(run.def) ?? {})
    .flatMap(([k, f]) => (f?.format === 'structure' && typeof given[k] === 'string' ? [given[k] as string] : []))
    .filter((n) => n.trim() && !scene.isThere(n))
    .map(nameKey);
  if (named.length) return { loads: asked.filter((e) => named.some((n) => e.brings.has(n))), byName: true };
  // (a load's own order is all else it waits for)
  if (run.def.loads) return none;
  const text = run.def.actsOn?.(given as never);
  if (text !== undefined)
    return run.pressed
      ? { loads: bringsTarget(text, asked, scene.model), byName: true }
      : { loads: asked, byName: false };
  const needs = !!run.def.needs?.includes('loaded-structure');
  const isAll = !run.pressed && (needs || given.target !== undefined) && !namesStructure(given, scene);
  const loads = isAll ? asked : bringsTarget(given.target, asked, scene.model);
  if (loads.length || !needs || !scene.model || structuresThatCame(scene.model).length)
    return { loads, byName: !isAll };
  return { loads: pending, byName: false };
}

/**
 * Waits for `loads`; answers the first that did not land and has no other in its place: two of one name, one stopped and
 * one landed, and what names it goes to the one there. `until`: the wait, which may be stopped.
 */
export async function firstMissed(
  loads: readonly LoadEntry[],
  until: (over: Promise<boolean>) => Promise<boolean>,
): Promise<LoadEntry | undefined> {
  for (const e of loads) {
    if (await until(e.over)) continue;
    const same = loads.filter((o) => o !== e && [...e.brings].some((n) => o.brings.has(n)));
    let isThere = false;
    for (const o of same) isThere = (await until(o.over)) || isThere;
    if (!isThere) return e;
  }
  return undefined;
}

/** What the scene has by name. */
export interface SceneNames {
  readonly model: StructSceneModel | undefined;
  readonly targets: StructTargetReader | undefined;
  /** Whether a `structure` value is one there. */
  isThere(name: string): boolean;
}

/** Those of `loads` a target names (`/1cbs//A`); a word of a few letters is a chain's or a residue's. */
function bringsTarget(target: unknown, loads: readonly LoadEntry[], model: StructSceneModel | undefined) {
  if (!loads.length || target === undefined) return [];
  const there = new Set(model ? idsThere(model) : []);
  const words = textsIn(target)
    .flatMap((t) => t.match(/[\w-]{4,}/g) ?? [])
    .map(nameKey)
    .filter((w) => !there.has(w));
  return loads.filter((e) => words.some((w) => e.brings.has(w)));
}

/** The texts a plain value holds, a few levels deep. */
function textsIn(v: unknown, depth = 6): string[] {
  if (typeof v === 'string') return [v];
  if (!v || typeof v !== 'object' || !depth) return [];
  if (Array.isArray(v)) return v.slice(0, 64).flatMap((x) => textsIn(x, depth - 1));
  return Object.getPrototypeOf(v) === Object.prototype ? Object.values(v).flatMap((x) => textsIn(x, depth - 1)) : [];
}

/** The entries' names of the structures there. */
const idsThere = (model: StructSceneModel) =>
  structuresThatCame(model)
    .flatMap((ref) => [model.get(ref)?.label, model.structureData(ref)?.models[0]?.entryId])
    .flatMap((s) => (s ? [nameKey(s)] : []));

/** The refusal of a run that waited for a load that did not land. */
export function missed(load: LoadEntry, nothing = 'nothing was changed'): Error {
  const code = 'struct.load.missed';
  return codedError(code, codeMessage(code, { label: load.label, nothing }), undefined, undefined, {
    load: load.label,
  });
}

/** Whether a run's arguments, as given, name a structure that is there: what loads meanwhile is not meant. */
function namesStructure(args: object, { model, targets }: SceneNames): boolean {
  if (!model) return false;
  const { target, structure, ...rest } = args as Record<string, unknown>;
  const labels = () => structuresThatCame(model).map((ref) => model.get(ref)?.label.toLowerCase());
  const isThere = (v: unknown) =>
    typeof v === 'string' && !!v && (!!model.get(v) || labels().includes(v.trim().toLowerCase()));
  if (isThere(structure)) return true;
  if (
    Object.values(rest).some((v) => (Array.isArray(v) ? v : [v]).some((x) => typeof x === 'string' && !!model.get(x)))
  )
    return true;
  return target !== undefined && !!targets && targetNames(target as TargetInput, model, targets);
}

function targetNames(input: TargetInput, model: StructSceneModel, targets: StructTargetReader): boolean {
  const open = structuresThatCame(model);
  // an entry's id anywhere in a text (`/1cbs//A`, `1cbs and chain A`)
  const ids = new Set(idsThere(model));
  const names = (text: string) => (text.match(/[\w-]+/g) ?? []).some((w) => ids.has(nameKey(w)));
  const inAddress = (a: Address): boolean => {
    if ('node' in a) return !!model.get(a.node);
    if ('per' in a || 'bundle' in a) return true;
    if ('combine' in a) return a.of.some(inAddress);
    if ('around' in a) return inAddress(a.around);
    if ('expression' in a) return names(JSON.stringify(a.expression) ?? '');
    return 'query' in a && names(a.query);
  };
  try {
    const t = targets.readInput(input);
    // numbers (ChimeraX's `#1`) read as the structures that have them, or as all when none has
    if (targets.readsNumbers(t.select)) return hasNumber(t.select, open, targets);
    if (Array.isArray(t.structures)) return t.structures.some((ref) => !!model.get(ref));
    return inAddress(t.select);
  } catch {
    // it reads as nothing yet: a name of what loads
    return false;
  }
}

function hasNumber(a: Address, open: readonly string[], targets: StructTargetReader): boolean {
  if (!('query' in a)) return true;
  return open.some((ref) => {
    const e = targets.compileQuery(a.query, a.language, ref) as { head?: { name?: string } };
    return !e.head?.name?.endsWith('.empty');
  });
}
