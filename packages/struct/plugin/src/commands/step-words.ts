/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A step's words (plugin › History, Step labels): what was done to what, "Color all by secondary structure", made by the
// command that knows both (its run's `label`); the one module for them (reporting › Language).

import type { Address, TargetInput } from '../selection/types.js';

/**
 * A title's words as they read inside a sentence: a capitalized word lowered ("Secondary Structure" → "secondary
 * structure"), an acronym or a mixed-case word kept ("pLDDT Confidence" → "pLDDT confidence", "3-10 Helix" →
 * "3-10 helix").
 */
export function inSentence(title: string): string {
  return title.replace(/\b[A-Z][a-z]+\b/g, (w) => w.toLowerCase());
}

/**
 * A target as a step says it: its text as typed ("all", "chain A", "ligand"); else its address's words (a keyword, an
 * address or a query as written, a node by its label, "the selection" for picked atoms or the live selection).
 */
export function targetWords(target: TargetInput | undefined, nodeLabel?: (ref: string) => string | undefined): string {
  if (typeof target === 'string') return target.trim() || 'all';
  return target ? addressWords(target.select, nodeLabel) : 'all';
}

function addressWords(a: Address, nodeLabel?: (ref: string) => string | undefined): string {
  if ('all' in a) return 'all';
  if ('keyword' in a) return a.keyword;
  if ('address' in a) return a.address;
  if ('query' in a) return a.query;
  if ('node' in a) return nodeLabel?.(a.node) ?? a.node;
  if ('live' in a) return a.live === 'focus' ? 'the focus' : 'the selection';
  if ('around' in a) return `around ${addressWords(a.around, nodeLabel)}`;
  return 'the selection';
}

/** A scene's node labels, for `targetWords` (a node target said by its label). */
export const nodeLabel =
  (scene: { get(ref: string): { readonly label?: string } | undefined }) =>
  (ref: string): string | undefined =>
    scene.get(ref)?.label;

/** A color as a step says it: as given ("red", "#ff0000"), a number as hex. */
export function colorWords(color: unknown): string {
  if (typeof color === 'string') return color;
  if (typeof color === 'number') return `#${color.toString(16).padStart(6, '0')}`;
  return 'a color';
}

/** The steps' sentences: each names what was done and to what. */
export const StepWords = {
  /** `representation.color-by`: "Color all by secondary structure". */
  colorBy: (target: string, theme: string) => `Color ${target} by ${inSentence(theme)}`,
  /** `representation.set`: "Show ligand as ball & stick". */
  showAs: (target: string, type: string) => `Show ${target} as ${inSentence(type)}`,
  /** `representation.color`: "Color chain A #ff0000" (the color as given). */
  color: (target: string, color: string) => `Color ${target} ${color}`,
  /** `representation.add-layer`: "Add a transparency layer to ligand". */
  layer: (kind: string, target: string) => `Add a ${kind} layer to ${target}`,
  /** `structure.apply-preset` with a target: "Apply atomic detail to chain A"; without, the preset's own step. */
  preset: (preset: string, target?: string) =>
    target ? `Apply ${inSentence(preset)} to ${target}` : `Preset: ${preset}`,
} as const;
