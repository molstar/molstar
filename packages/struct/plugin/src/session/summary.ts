/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The session's summary (plugin › Session, Summary): what is loaded as data, from the scene's roots and their facts,
// absent while nothing is. Home's session line reads it (viewer › Home), as a host's own panel would.

import { listen, type ReadonlyState, State } from '@molstar/core/reactive';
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
