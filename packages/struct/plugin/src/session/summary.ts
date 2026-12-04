/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The session's summary (plugin › Session, Summary): what is loaded as data, from the scene's roots and their facts,
// absent while nothing is. Home's session line reads it (viewer › Home), as a host's own panel would. Lazy: the scene's
// facts are counted on first read (plugin › Scene › Facts and lazy groups), so it follows the scene only while read.

import { Listened, listen, type ReadonlyState, State } from '@molstar/core/reactive';
import type { SceneModel } from '../models/scene-types.js';

/** `plugin.models.session.summary`: the current session, as data and as one line. */
export interface SessionSummary {
  /** The one structure's label, else "N structures"; with none, the one root's label, else "N items". */
  readonly title: string;
  readonly structures: number;
  /** The structures' atoms; `undefined` while one's count is pending. */
  readonly atoms: number | undefined;
  readonly volumes: number;
  /** Roots that are not structures (volumes among them). */
  readonly others: number;
  /** The line: "1CBS · 1,213 atoms", "2 structures · 4,523 atoms · 1 more"; the atoms left out while pending. */
  readonly text: string;
}

/**
 * The summary as a state that follows the scene only while something listens: a read of `value` with no listener
 * counts once (it asks for the facts, as a reader does); nothing is counted while nobody reads it. `subscribe` replays
 * the current value as a `State`'s does.
 */
export class LazySessionSummary extends Listened<SessionSummary | undefined> {
  #following: ReturnType<typeof followSummary> | undefined;
  #off: (() => void) | undefined;
  #disposed = false;

  constructor(private readonly scene: SceneModel) {
    super();
  }

  get value(): SessionSummary | undefined {
    if (this.#following) return this.#following.summary.value;
    if (this.#disposed || !this.scene.roots.value.length) return undefined;
    const once = followSummary(this.scene);
    const v = once.summary.value;
    once.stop();
    return v;
  }

  /** As a state's: the current value at once, then each change (`listen` tells changes only). */
  override subscribe(
    observer?: Parameters<Listened<SessionSummary | undefined>['subscribe']>[0],
  ): ReturnType<Listened<SessionSummary | undefined>['subscribe']> {
    const sub = super.subscribe(observer);
    if (!sub.closed) (sub as unknown as { next(v: SessionSummary | undefined): void }).next(this.value);
    return sub;
  }

  protected override onFirst(): void {
    if (this.#disposed) return;
    const f = followSummary(this.scene);
    this.#following = f;
    this.#off = f.summary.listen((v) => this.emit(v));
  }

  protected override onLast(): void {
    this.#off?.();
    this.#following?.stop();
    this.#off = undefined;
    this.#following = undefined;
  }

  /** Stops following, whoever listens (the feature's disposal). */
  dispose(): void {
    this.#disposed = true;
    this.onLast();
  }
}

/** The summary of `scene`, followed until `stop`. */
export function followSummary(scene: SceneModel): {
  readonly summary: ReadonlyState<SessionSummary | undefined>;
  stop(): void;
} {
  const state = new State<SessionSummary | undefined>(undefined);
  let factStops: (() => void)[] = [];
  const refresh = () => {
    for (const stop of factStops) stop();
    factStops = [];
    const roots = scene.roots.value;
    const structures = roots.filter((r) => r.kind === 'structure');
    const compute = () => state.set(summarize(scene, roots, structures));
    for (const s of structures) factStops.push(listen(scene.facts(s.id), compute));
    compute();
  };
  const stopRoots = listen(scene.roots, refresh);
  refresh();
  return {
    summary: state.asReadonly,
    stop() {
      stopRoots();
      for (const stop of factStops) stop();
      factStops = [];
    },
  };
}

function summarize(
  scene: SceneModel,
  roots: SceneModel['roots']['value'],
  structures: SceneModel['roots']['value'],
): SessionSummary | undefined {
  if (!roots.length) return undefined;
  let atoms: number | undefined = 0;
  for (const s of structures) {
    const f = scene.facts(s.id).value;
    if (f === 'pending') atoms = undefined;
    else if (atoms !== undefined) atoms += f.atoms;
  }
  const others = roots.length - structures.length;
  const title =
    structures.length === 1
      ? structures[0].label
      : structures.length > 1
        ? `${structures.length} structures`
        : roots.length === 1
          ? roots[0].label
          : `${roots.length} items`;
  const parts = [title];
  if (structures.length && atoms !== undefined) parts.push(`${atoms.toLocaleString('en-US')} atoms`);
  if (structures.length && others) parts.push(`${others} more`);
  return {
    title,
    structures: structures.length,
    atoms,
    volumes: roots.filter((r) => r.kind === 'volume').length,
    others,
    text: parts.join(' · '),
  };
}
