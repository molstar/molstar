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
 * of content width always fits. Past it the strip is narrow: `narrow` says so (the strip falls back to a `Select`).
 * Nothing is decided at no width (a hidden strip). The select's module loads when the line comes within a tenth of the
 * width, and the strip is narrow only once it is there. The well keeps its place (hidden), so the width read does not
 * change with the answer.
 */
function narrowWhenNeeded(root: HTMLElement, well: HTMLElement, narrow: (narrow: boolean) => void, loaded: () => void) {
  const segments = well.children.length;
  const style = getComputedStyle(well);
  // a column: the measured widest content, a square segment at least (its height)
  const first = well.firstElementChild as HTMLElement | null;
  const column = Math.max(
    Number.parseFloat(well.style.getPropertyValue('--msui-segmented-min')) || 0,
    first?.getBoundingClientRect().height ?? 0,
  );
  const width = well.clientWidth;
  if (!segments || !(column > 0) || !(width > 0)) return;
  const pads = Number.parseFloat(style.paddingInlineStart) + Number.parseFloat(style.paddingInlineEnd);
  const line = segments * column + (pads || 0);
  const is = root.hasAttribute('data-narrow');
  // a hysteresis of a pixel: rounding must not flip it at the edge; a toolbar's strip is one line by its role
  if (root.parentElement?.getAttribute('role') === 'toolbar') return narrow(false);
  if (!selectLoader.module && width < line * 1.1) selectLoader.load().then(loaded, () => {});
  if (!is && width + 1 < line) {
    // until the select is there the strip stays as it is; the load measures again
    if (selectLoader.module) narrow(true);
  } else if (is && width >= line + 1) narrow(false);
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
  const setNarrow = (narrow: boolean) => {
    cancelFrameCallback(swap);
    swap = requestFrameCallback(() => {
      if (root.isConnected) apply(narrow);
    });
  };
  const apply = (narrow: boolean) => {
    const loaded = selectLoader.module;
    if (root.hasAttribute('data-narrow') === narrow || (narrow && !loaded)) return;
    const inWell = well.contains(document.activeElement);
    const inSelect = !!fallback?.contains(document.activeElement);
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
    setAttr(root, 'data-narrow', narrow);
    // The hidden part held the focus: it goes to its counterpart (a segment: the select's button; back: the picked one).
    if (narrow && inWell) fallback?.querySelector('button')?.focus();
    else if (!narrow && inSelect)
      (buttons.find((b) => b.getAttribute('aria-checked') === 'true') ?? buttons[0])?.focus();
  };

  return (w) => {
    measure = () => narrowWhenNeeded(root, w, setNarrow, () => root.isConnected && measure?.());
    measure();
  };
}
