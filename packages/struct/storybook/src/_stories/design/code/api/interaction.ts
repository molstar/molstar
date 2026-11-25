/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// One hover target from every surface, highlight channels and marks, the label-line registry. Follows the draft
// the interaction design (with the events design's states and the selection design's channel table).

import type { ReadonlyState } from '@molstar/core/reactive';
import type { Ref, ResolvedTarget, Target } from './target.js';

/** A surface: 'canvas', 'scene', 'sequence', 'selection', 'command', or an extension's by its id ('pae'). */
export type InteractionSurface = 'canvas' | 'scene' | 'sequence' | 'selection' | 'command' | (string & {});

/** A particle under the pointer: not a `Target`, a particle is no atoms of a structure (the scene-model design). */
export interface ParticleHover {
  list: Ref;
  /** Its index in the shown frame; a nested particle by its path (top particle, index in the template). */
  particle: number | readonly number[];
  /** The shown frame of a list with frames. */
  frame?: number;
}

export interface HoverState {
  surface: InteractionSurface;
  viewId?: string;
  /** Atoms of structures; absent when a particle is hovered. */
  target?: Target;
  particle?: ParticleHover;
  label: string;
}

/** `plugin.models.hover`: the current hover per surface and view, and the merged `current`. */
export interface HoverModel {
  readonly current: ReadonlyState<HoverState | undefined>;
  on(surface: InteractionSurface, viewId?: string): ReadonlyState<HoverState | undefined>;
}

/** 'hover', 'link', 'preview', 'search', 'measurement', or `marks.<owner>`. */
export type HighlightChannel =
  | 'hover'
  | 'link'
  | 'preview'
  | 'search'
  | 'measurement'
  | `marks.${string}`
  | (string & {});

/** `plugin.models.highlight`: the channels' targets (one 3D mark in v6) and the marks per owner. */
export interface HighlightModel {
  readonly channels: ReadonlyState<ReadonlyMap<HighlightChannel, Target>>;
  readonly marks: ReadonlyState<
    ReadonlyMap<string, readonly { target: Target; tone: 'primary' | 'secondary'; dim: boolean }[]>
  >;
}

/** Plain text, never markup; parts a view lays out as a table. */
export interface LabelLine {
  text: string;
  /**
   * What `text` is: `text` (the default) shown as it is; `html` inline markup through @molstar/ui's allowlist parser
   * (never `innerHTML`; the provider escapes the data it puts in); `markdown` several lines through `Markdown`, links
   * inert. A host may narrow the formats (`config.interaction.labels.formats`).
   */
  format?: 'text' | 'html' | 'markdown';
  parts?: readonly { label: string; value: string }[];
  tone?: 'normal' | 'muted' | 'warning';
}

export interface LabelContext {
  /** The numbering a person reads (`config.targets.numbering`). */
  numbering: 'auth' | 'label';
  /** The surface the hover came from. */
  surface: InteractionSurface;
}

/** A hover label line (`StructFeature.labels`): the 3D label and Seq*'s card read the same registry. */
export interface LabelProvider {
  /** 'core.residue', 'ext:pdbe.validation'. */
  id: string;
  /** Higher first; per id `config.interaction.labels.priority`. */
  priority?: number;
  /** Lines of one group merge ("2 issues"). */
  group?: string;
  line(target: ResolvedTarget, ctx: LabelContext): LabelLine | undefined;
  /** A line for a hovered particle (the core's `core.particle`; an extension's own). */
  particleLine?(particle: ParticleHover, ctx: LabelContext): LabelLine | undefined;
}
