/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A step's words (plugin › History, Step labels): what was done to what, "Color all by secondary structure", made by the
// command that knows both (its run's `label`); the one module for them (reporting › Language).

import { colorWords as nameOrHex } from '@molstar/core/util/color/names';
import { nameToLabel } from '@molstar/ui/text/labels';

export { type NodeWords, nodeWords, targetWords } from './target-words.js';

/**
 * A title's words as they read inside a sentence, in the forms' casing (ui's `nameToLabel`): a capitalized word lower
 * case unless the forms write it in capitals ("Chain Id" → "chain ID", "Secondary Structure" → "secondary
 * structure"); any other word as written ("pLDDT", "3-10", "&").
 */
export function inSentence(title: string): string {
  return title.replace(/\b[A-Z][a-z]+\b/g, (w) => {
    const l = nameToLabel(w.toLowerCase());
    return l === l.toUpperCase() ? l : l.toLowerCase();
  });
}

/** A color as a step says it (core's `colorWords`), from `#ff0000` or `0xff0000` too. */
export function colorWords(color: unknown): string {
  const hex = typeof color === 'string' && /^#[0-9a-f]{6}$/i.test(color) ? Number.parseInt(color.slice(1), 16) : color;
  if (typeof hex !== 'number') return typeof color === 'string' ? color : 'a color';
  return nameOrHex(hex);
}

/** The steps' sentences: each names what was done and to what. No article before a kind: it reads for every kind. */
export const StepWords = {
  /** `representation.color-by`: "Color all by secondary structure". */
  colorBy: (target: string, theme: string) => `Color ${target} by ${inSentence(theme)}`,
  /** `representation.set`: "Show ligand as ball & stick". */
  showAs: (target: string, type: string) => `Show ${target} as ${inSentence(type)}`,
  /** `representation.color`: "Color chain A #ff0000" (the color as given). */
  color: (target: string, color: string) => `Color ${target} ${color}`,
  /** `representation.add-layer`: "Add transparency layer to water", "Add emissive layer to ligand". */
  layer: (kind: string, target: string) => `Add ${kind} layer to ${target}`,
  /** A layer's value cleared (`'clear'`): "Clear transparency on the selection", "Clear color on ligand". */
  clear: (kind: string, target: string) => `Clear ${kind} on ${target}`,
  /** `structure.apply-preset` with a target: "Apply atomic detail to 1cbs"; without, the preset's own step. */
  preset: (preset: string, target?: string) =>
    target && target !== 'all' ? `Apply ${inSentence(preset)} to ${target}` : `Preset: ${preset}`,
} as const;
