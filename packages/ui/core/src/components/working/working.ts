/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A control that works (action §5): marked at once, a spinner after a wait, nothing moved. Every part that takes an
// action draws it with this.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { heard, setAttr, setStyle } from '../../dom/index.js';
import type { ActionReader } from '../action/action.js';
import { lucideLoaderCircle } from '../icon/_generated/lucide/loader-circle.js';
import { Glyph } from '../icon/glyph.js';
import { classes } from './_generated/working.module.css.js';
import { spinnerShown } from './timing.js';

export interface WorkingLook {
  readonly busy: ReadonlyState<boolean>;
  /** Whether the spinner shows, for a part that reads it too; none: made here (`spinnerShown`). */
  readonly shown?: ReadonlyState<boolean>;
  /** How far it is, 0 to 1: the spinner a ring filled so far. */
  readonly progress?: ReadonlyState<number | undefined>;
  /** Its icon's box: the spinner takes the icon's place there. None: it lies over the control's words, at its width. */
  readonly slot?: HTMLElement;
  /** In place of both, for a control that has neither (a slider, a list's button in a form's row): after these words. */
  readonly after?: HTMLElement;
  /** The box is empty now (an icon that comes and goes): over the words. */
  readonly iconless?: ReadonlyState<boolean>;
}

/**
 * Draws `el` working while `busy` (action §5): `aria-busy` in the next frame, which its style answers with, the spinner
 * by `spinnerShown`. The control's inertness (`aria-disabled`) is its own to write.
 */
export function workingLook(el: HTMLElement, look: WorkingLook): void {
  const { busy, progress, slot, after, iconless, shown = spinnerShown(busy) } = look;
  let spinner: HTMLElement | undefined;
  let at: HTMLElement | undefined;
  // written as they change, not by a render: every button of an action has these, and quick work is two attributes
  const mark = () => setAttr(el, 'aria-busy', busy.value ? 'true' : undefined);
  const draw = () => {
    const to = !shown.value ? undefined : (after ?? (slot && !iconless?.value ? slot : el));
    if (to !== at) {
      if (at) setAttr(at, 'data-spinner', undefined);
      spinner?.remove();
      at = to;
    }
    if (!to) return;
    if (!spinner) {
      spinner = document.createElement('span');
      spinner.className = classes.spinner;
      spinner.setAttribute('aria-hidden', 'true');
      spinner.append(Glyph({ glyph: lucideLoaderCircle }));
    }
    if (spinner.parentNode !== to) {
      to.append(spinner);
      setAttr(to, 'data-spinner', to === after ? 'after' : to === slot ? 'slot' : 'over');
    }
    const p = progress?.value;
    setAttr(spinner, 'data-progress', p !== undefined);
    setStyle(spinner, '--msui-progress', p === undefined ? undefined : `${Math.round(p * 100)}%`);
  };
  heard([busy], mark);
  heard([shown, ...(progress ? [progress] : []), ...(iconless ? [iconless] : [])], draw);
  if (busy.value) mark();
}

/** `workingLook` of an action a part reads; none for one that never changes (nothing is made for it). */
export function actionWorking(
  el: HTMLElement,
  reader: ActionReader,
  where: Pick<WorkingLook, 'slot' | 'iconless'> = {},
): void {
  if (!reader.sources.length) return;
  const of = <T>(f: () => T) => derive([...reader.sources], f);
  workingLook(el, {
    busy: of(() => !!reader.now()?.busy),
    progress: of(() => reader.now()?.progress),
    ...where,
  });
}
