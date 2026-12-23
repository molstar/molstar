/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive } from '@molstar/core/reactive';
import { cardRoom, cardSurface } from '../components/card/floating-card.js';
import { setAttr, Show, watch } from '../dom/index.js';
import { milliseconds } from '../styles/transitions.js';
import { classes } from './_generated/placements.module.css.js';
import { handleMenus } from './handle-menu.js';
import { KeptFrame } from './kept-frame.js';
import { findView, type Side } from './layout.js';
import { paneInputs } from './pane-inputs.js';
import type { PartView } from './part-view.js';
import { overRung, type PlacementMotion } from './placements.js';
import type { ShellModel } from './shell-model.js';
import { CardSize, type OverCard, type RegionSize } from './shell-types.js';
import type { ViewBodies } from './view-bodies.js';

/**
 * The view over the content (shell §2.1, Placements): a card (card §2) over the content's share of the free
 * rectangle (`contentRect`), or of its own size in the part of it clear of the stage's chrome (`placements.card`), over
 * the panes and the shell's chrome, under the windows. Its ✕ places it off.
 */
export function OverHost(props: { shell: ShellModel; bodies: ViewBodies }) {
  const { shell, bodies } = props;
  const box = derive(
    shell.contentRect,
    (c) =>
      `--msui-over-x: ${c.x}px; --msui-over-y: ${c.y}px; --msui-over-w: ${c.width}px; --msui-over-h: ${c.height}px;`,
  );
  // A card's room (shell §2.1, An over view as a card): the content's rectangle clear of the stage's line and bottom
  // row (`contentInsets`' chrome).
  const clear = derive([shell.contentRect, shell.stageChrome], (c, k) => {
    const h = Math.max(0, c.height - k.top - k.bottom);
    return `--msui-over-x: ${c.x}px; --msui-over-y: ${c.y + k.top}px; --msui-over-w: ${c.width}px; --msui-over-h: ${h}px;`;
  });
  return (
    <>
      <Show when={shell.placements.over}>
        {(ref) => {
          const card = cardOf(shell, ref);
          const headed = card?.header !== false;
          return (
            <div
              class={cardRoom}
              data-over-view={ref}
              data-at={card && (card.at ?? 'center')}
              style={card ? clear : box}
              ref={(el: HTMLElement) => paneInputs(shell, el, () => ref)}
            >
              <div
                class={`${cardSurface} ${classes.surface}`}
                style={
                  card
                    ? `--msui-card-w: ${cssSize(card.width ?? CardSize.width)}; --msui-card-h: ${cssSize(card.height ?? CardSize.height)};`
                    : undefined
                }
              >
                <KeptFrame
                  shell={shell}
                  bodies={bodies}
                  ref={ref}
                  placement="stage"
                  head={headed ? 'header' : 'none'}
                  onClose={headed ? () => shell.place(ref, 'off', undefined, { by: 'person' }) : undefined}
                />
              </div>
            </div>
          );
        }}
      </Show>
      {/* in the content's place keeping its chrome (shell §2.1, A replace that keeps the content's chrome): on the
          content's ground in its rectangle clear of the stage's line and bottom row, under the bands */}
      <Show when={shell.placements.inPlace}>
        {(ref) => (
          <div
            class={classes.inPlace}
            data-in-place-view={ref}
            style={clear}
            ref={(el: HTMLElement) => paneInputs(shell, el, () => ref)}
          >
            <KeptFrame
              shell={shell}
              bodies={bodies}
              ref={ref}
              placement="stage"
              head={shell.view(ref)?.canvas ? 'none' : 'header'}
              onClose={() => shell.place(ref, 'off', undefined, { by: 'person' })}
            />
          </div>
        )}
      </Show>
    </>
  );
}

/** The card `ref` is over the content, if its view says one (`placements.card`, shell §2.1). */
function cardOf(shell: ShellModel, ref: string): OverCard | undefined {
  return shell.view(ref)?.placements?.card;
}

const cssSize = (size: RegionSize) => (typeof size === 'number' ? `${size}px` : size);

/**
 * The placed view's motion (shell §2.1, Placements; styles §7.1), followed on the main area: after each placement change
 * (a microtask on, once the panes are drawn), only the placed view moves: to or from `off` a cut, into or out of `over`
 * a fade, between `beside` and `replace` (or `beside` on another side) a slide; under reduced motion a slide is a fade
 * (and the tokens' durations are 0 there: nothing plays). The kind is marked on the view's box
 * (`data-placement-motion`).
 */
export function followPlacements(shell: ShellModel, main: HTMLElement, content: HTMLElement): void {
  // A view over the whole content: the content dimmed under it (`--msui-stage-over-dim`); a card in the middle dims its
  // own room (the stage's line and status row stay as they are).
  watch([shell.placements.over], () => {
    const o = shell.placements.over.value;
    setAttr(content, 'data-dimmed', !!o && !cardOf(shell, o));
  });
  watch([shell.placements.moved], () => {
    const m = shell.placements.moved.value;
    if (!m) return;
    queueMicrotask(() => {
      if (shell.placements.moved.value !== m) return;
      const el =
        m.to.placement === 'over'
          ? byAttr(main, 'data-over-view', m.ref)
          : byAttr(main, 'data-pane', findView(shell.layout.value, m.ref)?.group.id);
      if (!el) return;
      const reduced = typeof matchMedia === 'function' && !!matchMedia('(prefers-reduced-motion: reduce)')?.matches;
      playPlacement(el, m.motion, m.to.side ?? m.from.side, reduced);
    });
  });
}

/** The element under `root` whose `attr` is `value` (a ref may hold any character: no selector built from it). */
function byAttr(root: HTMLElement, attr: string, value: string | undefined): HTMLElement | undefined {
  if (value === undefined) return undefined;
  for (const el of root.querySelectorAll<HTMLElement>(`[${attr}]`)) if (el.getAttribute(attr) === value) return el;
  return undefined;
}

/** Plays a placement's motion on the placed view's box (`followPlacements`); the animation, when one plays. */
export function playPlacement(
  el: HTMLElement,
  motion: PlacementMotion,
  side: Side | undefined,
  reduced: boolean,
): Animation | undefined {
  const kind = motion === 'slide' && reduced ? 'fade' : motion;
  setAttr(el, 'data-placement-motion', kind === 'none' ? false : kind);
  if ((kind !== 'fade' && kind !== 'slide') || typeof el.animate !== 'function') return undefined;
  const style = getComputedStyle(el);
  const duration = milliseconds(style.getPropertyValue('--msui-motion-base'));
  if (!duration) return undefined;
  const easing = style.getPropertyValue('--msui-ease').trim() || 'ease-out';
  const d = 24;
  const [x, y] = side === 'left' ? [-d, 0] : side === 'top' ? [0, -d] : side === 'bottom' ? [0, d] : [d, 0];
  const from: Keyframe = kind === 'fade' ? { opacity: 0 } : { translate: `${x}px ${y}px` };
  return el.animate([from, {}], { duration, easing });
}

/**
 * The placements' part drawn (shell §2.2): the view over the content or in its place, over the bands; a handle's menu of
 * places (shell §2.1, A view's handle); Escape takes a view off the content.
 */
export const placementsView: PartView = {
  content: ({ shell, bodies, main, content }) => {
    followPlacements(shell, main, content);
    return <OverHost shell={shell} bodies={bodies} />;
  },
  over: ({ shell, root }) => {
    handleMenus(shell, root);
    return null;
  },
  escape: overRung,
};
