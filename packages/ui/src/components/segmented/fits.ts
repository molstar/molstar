/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

/** The most named segments a strip takes (styles §5, when a strip fits). */
export const SegmentedMostNamed = 4;
/** The most icon-only segments a strip takes. */
export const SegmentedMostIcons = 6;
/** The longest name a segment takes, in characters: one word. */
export const SegmentedLongestName = 10;

/**
 * Whether options fit a `Segmented` (styles §5, when a strip fits): two to four short names (one word of ten characters
 * at most: "Tracks", "Dihedral"), or two to six icons; they then fit one line at a docked panel's width. Whether the
 * choice is a mode the person flips is the caller's to say: a format, a method or a scheme picked once is a `Select`
 * whatever its options; a boolean is a switch. Why: a strip of long names wrapped and read as broken ("Transparency"
 * left "Material" alone on a second line), and a strip of a choice set once took a panel's height for nothing (the
 * author: "the 'segmented' … select should prolly be used in a more targettted way").
 */
export function segmentedFits(options: readonly { readonly label: string }[], iconOnly = false): boolean {
  const n = options.length;
  if (n < 2) return false;
  if (iconOnly) return n <= SegmentedMostIcons;
  return (
    n <= SegmentedMostNamed &&
    options.every((o) => !/\s/.test(o.label.trim()) && o.label.length <= SegmentedLongestName)
  );
}
