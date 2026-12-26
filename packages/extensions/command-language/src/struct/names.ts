/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ScriptWords } from '../language/words.js';
import { type ReadonlyState, State } from '@molstar/core/reactive';
import { type Structure, Unit } from '@molstar/model/model/structure';
import type { Expression } from '@molstar/struct-query-language/language/expression';
import type { CheckpointLevel, Ref } from '@molstar/struct-plugin';
import type { StructSceneModel } from '@molstar/struct-plugin/extension';
import { DefaultVmdRep, type ObjectInfo, type ScriptEnv } from '../language/env.js';
import type { RepType, VmdRep } from '../language/ir.js';

// What the commands' names mean on Struct* (_spec §11.1): object names and VMD molecule ids by structure ref,
// VMD's top molecule and rep defaults, and the components the console made for PyMOL's types.
// The extension's model (`plugin.models.ext['command-language'].names`), kept for the plugin's life: an extension has
// no checkpoint level (plugin › Extensions), so Undo leaves it; a ref Undo took away is passed over, and comes back
// with its cell.

export interface ScriptNames {
  /** Object name and molecule id by structure ref. */
  readonly objects: Readonly<Record<Ref, { readonly name: string; readonly molecule: number }>>;
  readonly nextMolecule: number;
  /** VMD's top molecule, by structure ref. */
  readonly top?: Ref;
  readonly repDefaults: VmdRep;
  /** The components the console made for PyMOL's representations: component ref to its type. */
  readonly display: Readonly<Record<Ref, RepType>>;
  /** What a structure's atoms are drawn as when `show atoms` draws them (ChimeraX's `style`), where not sticks. */
  readonly styles: Readonly<Record<Ref, readonly AtomStyle[]>>;
  /** The name whose atoms are selected, PyMOL's enabled one, and what was selected then: another by now is a person's. */
  readonly enabled?: { readonly name: string; readonly atoms: SelectedAtoms };
}

/** What is selected, by structure: each the same object until it changes. */
export type SelectedAtoms = ReadonlyMap<Ref, unknown>;

/** Atoms and their style; a later one wins. */
export interface AtomStyle {
  readonly style: RepType;
  readonly atoms: Expression;
}

export const EmptyNames: ScriptNames = {
  objects: {},
  nextMolecule: 0,
  repDefaults: DefaultVmdRep,
  display: {},
  styles: {},
};

/**
 * What the commands named (_spec §11.1): a checkpoint level (`command-language.names`), so a step's Undo and a failed
 * run put the names, VMD's rep defaults and the display back with the scene.
 */
export class NamesModel {
  readonly #state = new State<ScriptNames>(EmptyNames);
  #revision = 0;

  get state(): ReadonlyState<ScriptNames> {
    return this.#state;
  }

  get value(): ScriptNames {
    return this.#state.value;
  }

  update(patch: Partial<ScriptNames>): void {
    this.#set({ ...this.#state.value, ...patch });
  }

  #set(next: ScriptNames): void {
    if (next === this.#state.value) return;
    this.#revision++;
    this.#state.set(next);
  }

  /** The level the plugin's checkpoint saves and restores (its values are immutable: saved as they are). */
  readonly level: CheckpointLevel = {
    id: 'command-language.names',
    revision: () => this.#revision,
    checkpoint: () => this.#state.value,
    restore: (saved) => this.#set(saved as ScriptNames),
    reset: () => this.#set(EmptyNames),
  };
}

/** A loaded structure as an object: its ref, name, molecule id and the structure's data. */
export interface StructObject extends ObjectInfo {
  readonly ref: Ref;
}

const sanitize = (s: string) => s.replace(/[^A-Za-z0-9_]/g, '_').replace(/^_+|_+$/g, '') || 'obj';

/** The loaded structures, in the scene's order, with their data (the engine's, read now). */
export function loadedStructures(scene: StructSceneModel): { ref: Ref; label: string; data: Structure }[] {
  const out: { ref: Ref; label: string; data: Structure }[] = [];
  for (const n of scene.roots.value) {
    if (n.kind !== 'structure') continue;
    const data = scene.structureData(n.id);
    if (data) out.push({ ref: n.id, label: n.label, data });
  }
  return out;
}

/**
 * Each loaded structure as an object: the name and molecule id the model gives it, else one made now (its label, in
 * the scene's order; ids after the model's). The same for a preview and a run while the scene stays the same.
 */
export function objectsOf(scene: StructSceneModel, names: ScriptNames): StructObject[] {
  const out: StructObject[] = [];
  const taken = new Set<string>();
  let next = names.nextMolecule;
  const list = loadedStructures(scene);
  for (const s of list) {
    const known = names.objects[s.ref];
    if (known) taken.add(known.name.toLowerCase());
  }
  for (const s of list) {
    const known = names.objects[s.ref];
    const number = scene.numberOf(s.ref);
    const more = { ...(number === undefined ? {} : { number }), ...contentsOf(s.data) };
    if (known) {
      out.push({ ref: s.ref, name: known.name, molecule: known.molecule, ...more });
      continue;
    }
    const base = sanitize(s.label.toLowerCase());
    let name = base;
    for (let i = 2; taken.has(name.toLowerCase()); i++) name = `${base}_${i}`;
    taken.add(name.toLowerCase());
    out.push({ ref: s.ref, name, molecule: next++, ...more });
  }
  return out;
}

/** An object's structure. */
export const refOf = (scene: StructSceneModel, names: ScriptNames, object: string): Ref | undefined =>
  objectsOf(scene, names).find((o) => o.name.toLowerCase() === object.toLowerCase())?.ref;

/** For completion: the structure's author chains and its ligands' residue names (a bounded walk). */
function contentsOf(data: Structure): { chains: string[]; ligands: string[] } {
  const chains = new Set<string>();
  const ligands = new Set<string>();
  for (const unit of data.units) {
    if (!Unit.isAtomic(unit)) continue;
    const { chains: ch, atoms, chainAtomSegments } = unit.model.atomicHierarchy;
    const first = unit.elements[0];
    chains.add(ch.auth_asym_id.value(chainAtomSegments.index[first]));
    if (chains.size > 64) break;
    const entities = unit.model.entities;
    const e = entities.getEntityIndex(ch.label_entity_id.value(chainAtomSegments.index[first]));
    if (entities.data.type.value(e) === 'non-polymer' && ligands.size < 64)
      ligands.add(atoms.label_comp_id.value(first));
  }
  return { chains: [...chains].sort(), ligands: [...ligands].sort() };
}

/** What names mean now (`ScriptHost.env`). */
export function envOf(
  scene: StructSceneModel,
  names: ScriptNames,
  files: readonly string[] = [],
  words?: ScriptWords,
): ScriptEnv & { readonly objects: readonly StructObject[] } {
  const objects = objectsOf(scene, names);
  const top = names.top ? objects.find((o) => o.ref === names.top)?.name : undefined;
  return {
    objects,
    // the viewer's saved names (plugin › Selection › Named), whoever saved them
    names: words?.names(objects) ?? new Map(),
    ...(top ? { top } : {}),
    repDefaults: names.repDefaults,
    nextMolecule: Math.max(names.nextMolecule, ...objects.map((o) => o.molecule + 1)),
    files,
    ...(words ? { words } : {}),
  };
}

/** Names every loaded structure (an object name and a molecule id), so the names last once used. */
export function keepObjects(scene: StructSceneModel, model: NamesModel): void {
  const s = model.value;
  const known = { ...s.objects };
  let changed = false;
  for (const o of objectsOf(scene, s)) {
    if (known[o.ref]) continue;
    known[o.ref] = { name: o.name, molecule: o.molecule };
    changed = true;
  }
  if (!changed) return;
  model.update({
    objects: known,
    nextMolecule: Math.max(s.nextMolecule, ...Object.values(known).map((x) => x.molecule + 1)),
  });
}
