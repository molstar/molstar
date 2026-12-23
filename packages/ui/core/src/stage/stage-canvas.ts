/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

/** The canvas boxes of stages, as a selector (stage §2, The canvas's keys): the content of an app's root keys. */
export const StageCanvas = '[data-msui-stage-canvas]';

/**
 * The canvas box of the stage `at` is in (stage §2, The canvas's keys), when it takes the focus: a stage with a
 * `canvasLabel`. Where the focus goes as something over the stage goes with it (a status line's `returnFocus`).
 */
export function stageCanvas(at: Element): HTMLElement | undefined {
  const box = at.closest('[data-msui-stage]')?.querySelector<HTMLElement>(StageCanvas);
  return box && box.tabIndex >= 0 ? box : undefined;
}
