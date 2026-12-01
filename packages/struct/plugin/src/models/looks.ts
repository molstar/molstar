/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The looks' document state (plugin › Themes › Layers, plugin › Presets › Apply): style layers and the applied preset
// are kept on the structure's cell (the plugin's own tags), so the engine's tree stays the one truth an undo, a
// checkpoint and a session restore; the scene's palette is a level of its own (plugin › Themes › Palette).

import { InternalTagPrefix } from './scene.js';
import type { PaletteValue } from './look-config.js';
import type { Ref } from './scene-types.js';
import type { Target } from '../features/component/target.js';

/** The style layer kinds (no size layers: the engine has none); `wiggle` is v5's per-group wiggle. */
export const StyleLayerKinds = ['color', 'transparency', 'emissive', 'substance', 'clipping', 'wiggle'] as const;
export type StyleLayerKind = (typeof StyleLayerKinds)[number];

/** A layer as kept: its local id, kind, target (a query, never atoms), value, and the component it is scoped to. */
export interface StoredLayer {
  readonly id: string;
  readonly kind: StyleLayerKind;
  readonly target: Target;
  /** A color (`0xrrggbb`), an amount (0–1), a material, clipping groups, a wiggle amplitude (0–1), or `'clear'`. */
  readonly value: unknown;
  readonly scope?: Ref;
  /** The representation types it is on (v5's "representations"); none: every type. */
  readonly types?: readonly string[];
  /**
   * `hide`: a layer `representation.hide` or `.show` wrote (a full transparency, or its `clear`), never a person's
   * transparency of the same value, which hide and show leave alone (plugin › Scene › Commands, Hide and show).
   */
  readonly role?: 'hide';
}

/** A layer as the model shows it: its ref (`<structure>/looks/<id>`) and whether its target matches anything. */
export interface StyleLayer extends StoredLayer {
  readonly ref: Ref;
  readonly structure: Ref;
  readonly matches: 'some' | 'nothing';
  /**
   * Where it is, in words the target field reads ("A:10-17", "A:1.CA A:5.CA"): its atoms here printed as an address of
   * a few ranges, else their count ("120 atoms"); "nothing" when it matches nothing. Made when read.
   */
  readonly where: string;
}

const LayersTag = `${InternalTagPrefix}layers:`;
const AppliedTag = `${InternalTagPrefix}applied-preset:`;

/** The public tag of every node a preset made (`preset:<id>`), and the hash of its params beside it. */
export const PresetTagPrefix = 'preset:';
export const PresetParamsTagPrefix = 'preset-params:';

function readTag<T>(tags: readonly string[] | undefined, prefix: string): T | undefined {
  const tag = tags?.find((t) => t.startsWith(prefix));
  if (!tag) return undefined;
  try {
    return JSON.parse(tag.slice(prefix.length)) as T;
  } catch {
    return undefined;
  }
}

export function layersFromTags(tags: readonly string[] | undefined): readonly StoredLayer[] {
  return readTag<StoredLayer[]>(tags, LayersTag) ?? [];
}

/** The tag that keeps `layers`, or none when empty. */
export function layersTag(layers: readonly StoredLayer[]): string | undefined {
  return layers.length ? `${LayersTag}${JSON.stringify(layers)}` : undefined;
}

export function isLayersTag(tag: string) {
  return tag.startsWith(LayersTag);
}

/** What was applied: the preset and its params as passed; a rule's (`auto`) choice beside. */
export interface AppliedPreset {
  readonly id: string;
  readonly params: unknown;
  readonly chosen?: string;
}

export function appliedFromTags(tags: readonly string[] | undefined): AppliedPreset | undefined {
  return readTag<AppliedPreset>(tags, AppliedTag);
}

export function appliedTag(applied: AppliedPreset): string {
  return `${AppliedTag}${JSON.stringify(applied)}`;
}

export function isAppliedTag(tag: string) {
  return tag.startsWith(AppliedTag);
}

/** The preset that made a node, from its tags. */
export function presetOf(tags: readonly string[] | undefined): string | undefined {
  return tags?.find((t) => t.startsWith(PresetTagPrefix))?.slice(PresetTagPrefix.length);
}

/** The layer ref's parts: `<structure>/looks/<id>`. */
export function layerRef(structure: Ref, id: string): Ref {
  return `${structure}/looks/${id}`;
}

export function parseLayerRef(ref: Ref): { structure: Ref; id: string } | undefined {
  const i = ref.lastIndexOf('/looks/');
  if (i <= 0) return undefined;
  return { structure: ref.slice(0, i), id: ref.slice(i + '/looks/'.length) };
}

/** The scene's palette: the `looks` level of a checkpoint and of a session's scene. */
export interface PaletteLevelState {
  readonly palette: PaletteValue;
}
