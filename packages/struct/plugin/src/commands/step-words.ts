/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A step's words (plugin › History, Step labels): what was done to what, "Color all by secondary structure", made by the
// command that knows both (its run's `label`); the one module for them (reporting › Language).

import { ColorNames } from '@molstar/core/util/color/names';
import { nameToLabel } from '@molstar/ui/forms/labels';
import type { Address, TargetInput } from '../selection/types.js';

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

/** A scene node as a step says it: its label, else its kind ("a component"); never its ref. */
export type NodeWords = (ref: string) => string;

/** A scene's nodes in words (`NodeWords`); an unknown ref is "a node". */
export const nodeWords =
  (scene: { get(ref: string): { readonly label?: string; readonly kind?: string } | undefined }): NodeWords =>
  (ref) => {
    const n = scene.get(ref);
    if (n?.label) return n.label;
    return n?.kind ? `a ${n.kind}` : 'a node';
  };

/** A target's text naming a node (`@ref`, `@ref: chain A`): the node said by `node`, the rest after it. */
const NodeText = /^@([^\s:]+)(?:\s*:\s*(.+))?$/;

/**
 * A target as a step says it: its text as typed ("all", "chain A", "ligand"), a node it names by its words
 * ("1cbs", "chain A of 1cbs"); else its address's words (a keyword, an address or a query as written, a node by its
 * words, "the query" for a compiled one, "the combined selection", "the picked atoms", "the selection").
 */
export function targetWords(target: TargetInput | undefined, node: NodeWords): string {
  if (typeof target === 'string') {
    const t = target.trim();
    const at = NodeText.exec(t);
    if (at) return at[2] ? `${at[2]} of ${node(at[1])}` : node(at[1]);
    return t || 'all';
  }
  if (target?.label) return target.label;
  return target ? addressWords(target.select, node) : 'all';
}

function addressWords(a: Address, node: NodeWords): string {
  if ('all' in a) return 'all';
  if ('keyword' in a) return a.keyword;
  if ('address' in a) return a.address;
  if ('query' in a) return a.query;
  if ('node' in a) return node(a.node);
  if ('live' in a) return a.live === 'focus' ? 'the focus' : 'the selection';
  if ('around' in a) return `around ${addressWords(a.around, node)}`;
  if ('expression' in a) return 'the query';
  if ('combine' in a) return 'the combined selection';
  if ('bundle' in a) return 'the picked atoms';
  return 'the selection';
}

/** A color's name by its value (the first name a value has: Mol*'s CSS names), made at the first step that asks. */
let NameOf: Map<number, string> | undefined;

/** A color as a step says it: its name when it has one ("red", from `#ff0000` or `0xff0000` too), else as hex. */
export function colorWords(color: unknown): string {
  const hex = typeof color === 'string' && /^#[0-9a-f]{6}$/i.test(color) ? Number.parseInt(color.slice(1), 16) : color;
  if (typeof hex !== 'number') return typeof color === 'string' ? color : 'a color';
  if (!NameOf) {
    NameOf = new Map();
    for (const [name, value] of Object.entries(ColorNames)) if (!NameOf.has(value)) NameOf.set(value, name);
  }
  return NameOf.get(hex) ?? `#${hex.toString(16).padStart(6, '0')}`;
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
