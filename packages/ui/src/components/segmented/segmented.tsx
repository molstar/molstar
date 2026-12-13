/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { narrowFallback } from './narrow.js';
import { type SegmentedProps, SegmentedStrip } from './strip.js';

export type { SegmentedOption, SegmentedProps } from './strip.js';

/**
 * A segmented picker (`SegmentedStrip`) that is a `Select` of the same options where its container is narrower than its
 * line of segments (styles §5, a strip in a narrow container): named by the same label, the pick kept; the focus
 * follows it (a segment's to the select's button, and back). Use it where the options are few and seen at once, their
 * icons the way they are told apart; `Choices` for a form's row of labelled choices or of actions; `SegmentedStrip` for
 * a strip that is never narrow (of content width).
 */
export function Segmented<T>(props: SegmentedProps<T>) {
  return <SegmentedStrip {...props} fallback={narrowFallback} />;
}
