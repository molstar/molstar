/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A strip's fallback to a `Select` in a narrow container (styles §5): the measure, the load of the select and the swap.
// Apart from the strip, so a host that draws a strip that is never narrow (a chip's, of content width) does not carry it.

import { derive } from '@molstar/core/reactive';
import { cancelFrameCallback, onCleanup, requestFrameCallback, runInScope, setAttr } from '../../dom/index.js';
import { classes } from './_generated/segmented.module.css.js';
import { selectLoader } from './select-load.js';
import type { StripParts } from './strip.js';

/**
 * Whether a well's one line of segments fits its own width (styles §5, a strip in a narrow container): the well is what
 * the container gives the strip inside its padding (a block's), else its one line's (a row's item, a corner), so a strip
 * of content width always fits. Returns the strip's state now: `true` when its line is past the width, `false` when it
 * fits, nothing when nothing is decided (no width: a hidden strip). The select's module loads when the line comes within
 * a tenth of the width (`failed` is told when that load fails), and the strip is narrow only once it is there. The well
 * keeps its place (hidden), so the width read does not change with the answer.
 */
function narrowWhenNeeded(
  root: HTMLElement,
  well: HTMLElement,
  loaded: () => void,
  failed: () => void,
): boolean | undefined {
  const segments = well.children.length;
  const style = getComputedStyle(well);
  // a column: the measured widest content, a square segment at least (its height)
  const first = well.firstElementChild as HTMLElement | null;
  const column = Math.max(
    Number.parseFloat(well.style.getPropertyValue('--msui-segmented-min')) || 0,
    first?.getBoundingClientRect().height ?? 0,
  );
  const width = well.clientWidth;
  if (!segments || !(column > 0) || !(width > 0)) return undefined;
  const pads = Number.parseFloat(style.paddingInlineStart) + Number.parseFloat(style.paddingInlineEnd);
  const line = segments * column + (pads || 0);
  const is = root.hasAttribute('data-narrow');
  // a toolbar's strip is one line by its role
  const toolbar = root.parentElement?.getAttribute('role') === 'toolbar';
  // a line past the well before the select takes its place (loading, or the swap's frame): clipped to the well, never
  // drawn past its box (styles §5, a strip in a narrow container); the swap takes it off
  setAttr(root, 'data-narrow-pending', !toolbar && !is && width + 1 < line);
  if (toolbar) return false;
  if (!selectLoader.module && width < line * 1.1) selectLoader.load().then(loaded, failed);
  // a hysteresis of a pixel: rounding must not flip it at the edge; until the select is there the strip stays as it is,
  // and the load measures again
  if (!is) return width + 1 < line && !!selectLoader.module;
  return !(width >= line + 1);
}

/**
 * The fallback of a strip (`SegmentedStrip`'s `fallback`): returns what the strip calls after each measure of its
 * columns.
 */
export function narrowFallback<T>(parts: StripParts<T>): (well: HTMLElement) => void {
  const { root, well, buttons, options, value, pick, scope } = parts;
  let measure: (() => void) | undefined;
  // The fallback: a `Select` of the options (by index), made the first time the strip is narrow.
  let fallback: HTMLElement | undefined;
  // The swap changes the observed well's height: made in the next frame, never inside the observer's callback (a loop).
  let swap = 0;
  onCleanup(() => cancelFrameCallback(swap));
  // A measure's answer: a swap in the next frame when it differs from the strip's state, else any swap still waiting
  // (a width that came back before the frame) is dropped.
  const setNarrow = (narrow: boolean | undefined) => {
    if (narrow === undefined) return;
    cancelFrameCallback(swap);
    if (narrow === root.hasAttribute('data-narrow')) return;
    swap = requestFrameCallback(() => {
      if (root.isConnected) apply(narrow);
    });
  };
  const apply = (narrow: boolean) => {
    const loaded = selectLoader.module;
    if (root.hasAttribute('data-narrow') === narrow || (narrow && !loaded)) return;
    const inWell = well.contains(document.activeElement);
    // An open list is the select's too (it floats elsewhere in the document and holds the focus).
    const open = fallback?.querySelector<HTMLElement>('[aria-expanded="true"]');
    const inSelect = !!fallback?.contains(document.activeElement) || !!open;
    if (narrow && loaded && !fallback) {
      const index = derive(value, (v) => String(options.findIndex((o) => Object.is(o.value, v))));
      const reasons: Record<string, string> = {};
      options.forEach((o, i) => {
        if (o.disabled) reasons[String(i)] = typeof o.disabled === 'string' ? o.disabled : '';
      });
      fallback = runInScope(
        scope,
        () =>
          (
            <span class={classes.fallback}>
              <loaded.Select
                options={options.map((o, i) => [String(i), o.label] as const)}
                value={index}
                onChange={(v) => pick(Number(v))}
                disabled={reasons}
                size={parts.size === 'sm' ? 'sm' : 'md'}
                aria-label={parts.label ?? parts.ariaLabel}
              />
            </span>
          ) as HTMLElement,
      );
      root.append(fallback);
    }
    // An open list does not outlive its select's place: closed first.
    if (!narrow && open) open.click();
    setAttr(root, 'data-narrow', narrow);
    if (narrow) setAttr(root, 'data-narrow-pending', false);
    // The hidden part held the focus: it goes to its counterpart (a segment: the select's button; back: the picked one).
    if (narrow && inWell) fallback?.querySelector('button')?.focus();
    else if (!narrow && inSelect)
      (buttons.find((b) => b.getAttribute('aria-checked') === 'true') ?? buttons[0])?.focus();
  };

  // A failed load is tried again once, in the next frame; after that at the next measure (a resize) as any.
  let retried = false;
  const again = () => root.isConnected && measure?.();
  const failed = () => {
    // the last retry failed: no select is coming until the next measure, so the line is not kept clipped (its focus
    // ring cut); the next measure clips it again while it loads
    if (retried) return setAttr(root, 'data-narrow-pending', false);
    retried = true;
    requestFrameCallback(again);
  };
  return (w) => {
    measure = () =>
      setNarrow(
        narrowWhenNeeded(
          root,
          w,
          () => {
            retried = false;
            again();
          },
          failed,
        ),
      );
    measure();
  };
}
