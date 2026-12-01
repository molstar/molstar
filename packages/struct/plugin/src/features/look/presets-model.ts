/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The presets registry (plugin › Presets): the composed presets by kind (pure, wrapped, the automatic choice), the
// saved ones (the person's, in the `presets` store; the app's, `config.presets.saved`), per structure what applies and
// what was applied, and a pure preset's build (a dry run's result, with no engine).

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { Node } from '@molstar/core/repr/tree';
import type { LookConfig, SavedPresetData } from '../../models/look-config.js';
import { LookFactsCache, structureFacts } from '../../models/look-facts.js';
import { type AppliedPreset, appliedFromTags } from '../../models/looks.js';
import type { StructSceneModel } from '../../models/scene.js';
import type { Ref } from '../../models/scene-types.js';
import { codedError } from '../../reporting/errors.js';
import { component, type PresetResult, presetValues, repr, type StructPreset, type StructureFacts } from './presets.js';

export interface PresetInfo {
  readonly id: string;
  readonly kind: 'hierarchy' | 'representation';
  readonly title: string;
  readonly description?: string;
  readonly group?: string;
  readonly icon?: string;
  readonly thumbnail?: string;
  readonly wrapped: boolean;
  readonly adds: boolean;
  /** An extension's hierarchy preset's command (plugin › Loading › Hierarchy): the loads' Hierarchy choice lists it. */
  readonly command?: string;
  /** A saved preset: the person's (storage) or the app's. */
  readonly saved?: 'person' | 'app';
}

/** The engine's hierarchy presets (rows of the structure menu, applied by a load). */
export const HierarchyPresetIds = [
  'default',
  'all-models',
  'unit-cell',
  'supercell',
  'crystal-contacts',
  'crystal-symmetry',
] as const;

/** What `auto` applies when its choice is not composed. */
const AutoFallback = 'polymer-cartoon';

/** A data preset as a `StructPreset`: its `build` instantiates the kept components (plugin › Presets › Saved). */
export function dataPreset(data: SavedPresetData, saved: 'person' | 'app'): StructPreset & { saved: 'person' | 'app' } {
  return {
    id: data.id,
    kind: 'representation',
    title: data.title,
    description: data.description ?? describeSaved(data),
    group: 'Saved',
    saved,
    params: () => ({}),
    build: () => ({
      nodes: data.components.map((c) =>
        component(
          c.query,
          c.label,
          c.representations.map((r) =>
            repr(r.type, { ...(r.color ? { color: r.color } : {}), ...(r.params ? { typeParams: r.params } : {}) }),
          ),
        ),
      ),
    }),
  };
}

/** What a saved look keeps, as written: "Polymer as cartoon by chain-id · Ligand as ball-and-stick". */
export function describeSaved(data: SavedPresetData): string {
  return data.components
    .map(
      (c) =>
        `${c.label} as ${c.representations.map((r) => `${r.type}${r.color ? ` by ${r.color}` : ''}`).join(' and ') || 'nothing'}`,
    )
    .join(' · ');
}

function infoOf(p: StructPreset & { saved?: 'person' | 'app' }): PresetInfo {
  return {
    id: p.id,
    kind: p.kind,
    title: p.title,
    ...(p.description ? { description: p.description } : {}),
    ...(p.group ? { group: p.group } : {}),
    ...(p.icon ? { icon: p.icon } : {}),
    ...(p.thumbnail ? { thumbnail: p.thumbnail } : {}),
    wrapped: !!p.wrapped,
    adds: !!p.adds,
    ...(p.command ? { command: p.command } : {}),
    ...(p.saved ? { saved: p.saved } : {}),
  };
}

/** `plugin.models.presets`. */
export class StructPresetsModel {
  readonly #composed: ReadonlyMap<string, StructPreset>;
  /** Earlier ids of composed presets (`StructPreset.aliases`). */
  readonly #aliases = new Map<string, StructPreset>();
  readonly #saved = new State<readonly (StructPreset & { saved: 'person' | 'app' })[]>([]);
  readonly #facts = new LookFactsCache();
  readonly catalog: ReadonlyState<readonly PresetInfo[]>;
  readonly saved: ReadonlyState<readonly PresetInfo[]>;

  constructor(
    presets: readonly StructPreset[],
    private readonly scene: StructSceneModel,
    private readonly config: LookConfig,
    private readonly tagsOf: (ref: Ref) => readonly string[] | undefined,
  ) {
    const omit = new Set(config.presets.omit);
    const map = new Map<string, StructPreset>();
    for (const p of presets) if (!omit.has(p.id)) map.set(p.id, p);
    this.#composed = map;
    for (const p of map.values()) for (const a of p.aliases ?? []) if (!map.has(a)) this.#aliases.set(a, p);
    this.catalog = new State<readonly PresetInfo[]>([...map.values()].map(infoOf)).asReadonly;
    this.saved = derive(this.#saved, (list) => list.map(infoOf));
    this.setSaved([]);
  }

  /** The person's saved presets (read from storage) beside the app's. */
  setSaved(person: readonly SavedPresetData[]) {
    this.#saved.set([
      ...this.config.presets.saved.map((d) => dataPreset(d, 'app')),
      ...person.map((d) => dataPreset(d, 'person')),
    ]);
  }

  /** A preset by id: composed, else by an earlier id of a composed one, else saved. */
  get(id: string): StructPreset | undefined {
    return this.#composed.get(id) ?? this.#aliases.get(id) ?? this.#saved.value.find((p) => p.id === id);
  }

  /** A structure's facts, computed once per version of its node. */
  facts(structure: Ref): StructureFacts {
    const node = this.scene.get(structure);
    const data = this.scene.structureData(structure);
    if (!node || node.kind !== 'structure' || !data) {
      throw codedError('struct.scene.not-found', `No structure '${structure}'`);
    }
    // structures no longer in the scene drop their facts
    this.#facts.retain(new Set(this.scene.roots.value.map((n) => n.id)));
    return this.#facts.get(structure, node.version, () =>
      structureFacts(data, this.config.presets.auto.sizeThresholds),
    );
  }

  /** The structure's `appliedPreset`. */
  applied(structure: Ref): ReadonlyState<AppliedPreset | undefined> {
    return derive(this.scene.node(structure), () => appliedFromTags(this.tagsOf(structure)));
  }

  /** True, or the reason it does not apply (listed greyed with it). */
  appliesNow(structure: Ref, id: string): true | string {
    const preset = this.get(id);
    if (!preset) return `No preset '${id}'`;
    if (preset.kind === 'hierarchy') return 'A hierarchy preset applies when a structure is loaded';
    const r = preset.applies?.(this.facts(structure)) ?? true;
    return r === true ? true : r === false ? `'${preset.title}' does not apply` : r;
  }

  /** True, or why the menu greys it: `appliesNow`, then its `offered` (plugin › Presets). */
  offeredNow(structure: Ref, id: string): true | string {
    const applies = this.appliesNow(structure, id);
    if (applies !== true) return applies;
    const preset = this.get(id)!;
    const r = preset.offered?.(this.facts(structure)) ?? true;
    return r === true ? true : r === false ? `'${preset.title}' is not for this structure` : r;
  }

  applies(structure: Ref, id: string): ReadonlyState<true | string> {
    return derive(this.scene.node(structure), () => this.appliesNow(structure, id));
  }

  /**
   * What a pure preset builds for a structure (no engine): a rule preset (`auto`) builds its choice; a wrapped one
   * has nothing to build (`struct.preset.wrapped`).
   */
  build(structure: Ref, id: string, params?: object): PresetResult {
    return this.resolve(structure, id, params).result ?? this.wrapped(id);
  }

  /** The preset that applies (a rule's choice), its values and, for a pure one, its result. */
  resolve(
    structure: Ref,
    id: string,
    params?: object,
  ): { preset: StructPreset; values: object; result?: PresetResult; chosen?: string } {
    const first = this.get(id);
    if (!first) throw codedError('struct.preset.unknown', `No preset '${id}'`);
    const facts = this.facts(structure);
    let preset = first;
    let values: object = presetValues(first, facts, params);
    let chosen: string | undefined;
    if (first.choose) {
      const c = first.choose(facts, values as never);
      // a choice not composed (the minimal spec has no surfaces) falls back to the cartoon
      const next = this.get(c.id) ?? this.get(AutoFallback);
      if (!next) throw codedError('struct.preset.unknown', `No preset '${c.id}' (chosen by '${id}')`);
      chosen = next.id;
      preset = next;
      values = presetValues(next, facts, c.params);
    }
    const result = preset.build ? preset.build(facts, values as never) : undefined;
    return { preset, values, ...(result ? { result } : {}), ...(chosen ? { chosen } : {}) };
  }

  private wrapped(id: string): never {
    throw codedError('struct.preset.wrapped', `'${id}' is an engine preset: it applies for real, with no preview`);
  }
}

/** The component nodes of a result, in order. */
export function resultComponents(result: PresetResult): readonly Node[] {
  return result.nodes.filter((n) => n.kind === 'component');
}
