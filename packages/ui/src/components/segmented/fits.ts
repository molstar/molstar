/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

/** The most named segments a strip takes (styles §5, when a strip fits). */
export const SegmentedMostNamed = 4;
/** The most icon-only segments a strip takes. */
export const SegmentedMostIcons = 6;
/**
 * A line of named segments, in characters: their count times the longest name (the segments are one width, the widest
 * one's, styles §5), so four of eight ("Distance") or two of twelve ("Ramachandran") and no more.
 */
export const SegmentedLineChars = 32;

/** A character's width in pixels at the strip's text size (a segment's name: its characters, drawn at the small size). */
export const SegmentedCharPx = 7;
/** A name segment's side padding, in pixels (both sides, with the well's own pad around the line). */
export const SegmentedPadPx = 16;
/** An icon segment's width, in pixels (a square a row high). */
export const SegmentedIconPx = 24;

/** East Asian Wide and Fullwidth ranges (Hangul Jamo, CJK and its punctuation, Hangul, compatibility, fullwidth forms). */
const Wide =
  /[\u1100-\u115f\u2e80-\u303e\u3041-\u33ff\u3400-\u4dbf\u4e00-\u9fff\ua000-\ua4cf\uac00-\ud7a3\uf900-\ufaff\ufe30-\ufe4f\uff00-\uff60\uffe0-\uffe6\u{20000}-\u{3fffd}]/u;
const Emoji = /\p{Extended_Pictographic}|\p{Regional_Indicator}/u;
const graphemes = typeof Intl !== 'undefined' && 'Segmenter' in Intl ? new Intl.Segmenter() : undefined;

/**
 * A name's width in characters as a line of text draws it: a grapheme a character (a combining mark or an emoji's
 * joined parts are not more), a wide one two (CJK, fullwidth forms, emoji). Why not `length`: it counts UTF-16 units,
 * so an emoji was two and "表示" two where it draws four.
 */
export function textWidth(text: string): number {
  const parts = graphemes ? [...graphemes.segment(text)].map((g) => g.segment) : [...text];
  let width = 0;
  for (const g of parts) width += Wide.test(g) || Emoji.test(g) ? 2 : 1;
  return width;
}

/**
 * Whether options fit a `Segmented` (styles §5, when a strip fits): two to four one-word names whose count times the
 * widest (`textWidth`: a wide character two) is 32 at most (Tracks | Text; Distance | Angle | Dihedral | Label), or two
 * to six icons: `iconOnly` (the strip's own flag, as `Segmented`'s) and every option with an `icon`, so the flag alone
 * never passes names off as icons. They then fit one line at a docked panel's width. Whether the choice is a mode the
 * person flips is the caller's to say: a format, a method or a scheme picked once is a `Select` whatever its options; a
 * boolean is a switch. With `width` (the container's, in px: what a host measures where the strip would go) the line of
 * segments must fit it too: a strip is the width of its segments or a `Select`, whatever its names. Why: a strip of long names wrapped and read as broken ("Transparency" left "Material" alone on a
 * second line), and a strip of a choice set once took a panel's height for nothing (the author: "the 'segmented' …
 * select should prolly be used in a more targettted way").
 */
export function segmentedFits(
  options: readonly { readonly label: string; readonly icon?: string }[],
  iconOnly = false,
  width?: number,
): boolean {
  const n = options.length;
  if (n < 2) return false;
  if (iconOnly && options.every((o) => !!o.icon))
    return n <= SegmentedMostIcons && (width === undefined || n * SegmentedIconPx <= width);
  if (n > SegmentedMostNamed || options.some((o) => /\s/.test(o.label.trim()))) return false;
  const widest = Math.max(...options.map((o) => textWidth(o.label.trim())));
  if (n * widest > SegmentedLineChars) return false;
  // The container's width (px) when it is known: the segments are one width, the widest name's, and must fit one line
  // of it, or the choice is a `Select` (the strip itself falls back to one at that width).
  return width === undefined || n * (widest * SegmentedCharPx + SegmentedPadPx) <= width;
}
