/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { actionNow, isCommandAction } from '../components/action/action.js';
import { type MenuItem, openMenu } from '../components/context-menu/context-menu.js';
import { CutText } from '../components/cut-text/cut-text.js';
import { Icon } from '../components/icon/icon.js';
import { effect, For, Show } from '../dom/index.js';
import { classes } from './_generated/compact.module.css.js';
import { findView, inRegion, layoutIndex, type ShellLayout, stacked, type ViewRef } from './layout.js';
import { type ShellModel, keyOf, viewIdOf } from './shell-model.js';
import { changedName, changedProps } from './badge.js';
import { drawnItems } from './rail-items.js';
import { focusOnceDrawn, KeptFrame } from './kept-frame.js';
import { isFolded } from './folds.js';
import { isRemovable, shownViews, activeOf } from './view-helpers.js';
import type { PartView } from './part-view.js';
import { ViewBodies } from './view-bodies.js';

// ---------------------------------------------------------------------------------------------------------------------
// Compact

/**
 * Compact (shell §3.7): the main area (its region's panes and top kept where they are) over a bottom sheet; the sheet
 * shows the card, else the view picked last: a window's (a window is a card here) or one docked beside the main area;
 * its bar holds those docked views marked `compactBar` and More (the rest, then the rail's items: no rail draws them here).
 */
export function Compact(props: { shell: ShellModel; bodies: ViewBodies; main: HTMLElement }) {
  const { shell } = props;
  // The groups docked beside the main area: the region's and its top's views stay in the main area (their bodies are
  // the panes').
  const sideGroups = (l: ShellLayout) => {
    const ix = layoutIndex(l);
    return ix.docked.filter((g) => !ix.regionGroups.has(g.id));
  };
  const all = derive([shell.layout, shell.absent, shell.views], (l) =>
    sideGroups(l).flatMap((g) => shownViews(shell, g)),
  );
  // What the sheet shows (besides a card): the view picked last, from the bar, More, a `show`, a window opened or
  // raised. Not an order of kinds: with a window open, a docked view picked from the bar still shows.
  const topWindow = derive(shell.layout, (l) => {
    const top = stacked(l).at(-1);
    return top ? activeOf(shell, top.group) : undefined;
  });
  const openDocked = derive(shell.layout, (l) =>
    sideGroups(l)
      .map((g) => (g.fold ? '' : (activeOf(shell, g) ?? '')))
      .join('|'),
  );
  const picked = new State<ViewRef | undefined>(topWindow.value ?? openDocked.value.split('|').find((r) => r));
  // A window opened or raised, a docked view shown (its group opened, or another of it activated): that is picked.
  effect(topWindow, (ref) => {
    if (ref) picked.set(ref);
  });
  let lastOpen = openDocked.value.split('|');
  effect(openDocked, (key) => {
    const now = key.split('|');
    const changed = now.find((r, i) => r && r !== lastOpen[i]);
    lastOpen = now;
    if (changed) picked.set(changed);
  });
  // A `show` picks its view (shell §3.7), also one that changes no layout (a view already active in an open group);
  // a pane's (in the main area's region or on its top) shows there, so it picks nothing.
  effect(shell.lastShow, (s) => {
    if (!s) return;
    const l = shell.layout.value;
    const place = findView(l, s.ref);
    if (place && (place.window || !inRegion(l, place.group.id))) picked.set(s.ref);
  });
  const shown = derive([shell.layout, shell.card, shell.absent, shell.views, picked], (l, card, _a, _v, ref) => {
    if (card) return { ref: card.ref, kind: 'card' as const };
    if (!ref || !shell.shows(ref)) return undefined;
    const place = findView(l, ref);
    // A pane (in the main area's region or on its top) shows there, not in the sheet.
    if (!place || (!place.window && inRegion(l, place.group.id))) return undefined;
    // A folded group's view (the app's rest, a fold, its column's head folded) leaves the sheet; woken, it is back.
    if (!place.window && isFolded(l, place.group.id)) return undefined;
    return { ref, kind: place.window ? ('window' as const) : ('docked' as const) };
  });
  const key = derive(shown, (s) => (s ? `${s.kind}:${s.ref}` : ''));
  let moreButton!: HTMLElement;
  const tools = drawnItems(shell.railItems, shell.source);
  const bar = derive([all, shell.width, tools, shell.absent], (refs, width, items, absent) => {
    const own = refs.filter((r) => shell.view(r)?.compactBar);
    // as many as have a touch target's width each, shared by their labels; the last of them under More with the rest
    const room = width > 0 ? Math.floor((width - BarPad) / BarButton) : own.length + 1;
    const rest = items.filter((i) => !absent.has(`item:${i.id}`));
    const n =
      own.length + (own.length < refs.length || rest.length ? 1 : 0) <= room ? own.length : Math.max(0, room - 1);
    const buttons = own.slice(0, n);
    return { buttons, more: refs.filter((r) => !buttons.includes(r)), tools: rest };
  });
  const moreMarked = shell.changedViews.anyMarked(derive(bar, (b) => b.more));
  /** The rail's items as rows of More: a press as the rail's, a menu of its own a submenu. */
  const toolRows = () =>
    bar.value.tools.flatMap((item, i): MenuItem[] => {
      const now = actionNow(item, shell.source);
      if (!now) return [];
      const place = { id: `item:${item.id}`, ...(i === 0 && bar.value.more.length ? { separated: true } : {}) };
      return item.menu && !isCommandAction(item) && !now.run
        ? [{ ...now, ...place, items: item.menu }]
        : [{ ...now, ...place, run: () => now.run?.(moreButton) }];
    });
  let root!: HTMLElement;
  const toToggle = focusOnceDrawn(shell.railShown, () =>
    shell.railShown.value ? null : root.closest('[data-msui-shell]')?.querySelector<HTMLElement>('[data-rail-toggle]'),
  );
  return (
    <div class={classes.compact} ref={(el: HTMLElement) => (root = el)}>
      {props.main}
      {/* the controls hidden (the rail, shell §3.7): the sheet and its bar too, the rail's toggle brings them back */}
      <div
        class={classes.sheet}
        data-open={derive(key, (k) => String(!!k))}
        data-tip-edge=""
        hidden={derive(shell.railShown, (r) => !r)}
      >
        <div class={classes.content} hidden={derive(key, (k) => !k)}>
          <Show when={key}>
            {() => {
              const s = shown.value!;
              return (
                <KeptFrame
                  shell={shell}
                  bodies={props.bodies}
                  ref={s.ref}
                  placement="sheet"
                  // hidden with the controls (shell §3.7): its body hidden and paused, out of sight (§3.2, a mark); the
                  // focus in it to the toggle that brings them back, once drawn (dom §7)
                  open={shell.railShown}
                  returnFocus={toToggle}
                  onClose={
                    s.kind === 'card'
                      ? () => shell.close(s.ref, { by: 'person' })
                      : s.kind === 'window' && isRemovable(shell, s.ref)
                        ? () => {
                            picked.set(undefined);
                            shell.close(s.ref, { by: 'person' });
                          }
                        : () => picked.set(undefined)
                  }
                />
              );
            }}
          </Show>
        </div>
        <div class={classes.bar}>
          <div class={classes.tabs} role="tablist" aria-label={shell.labels.compactBar} data-msui-region="">
            <For each={derive(bar, (b) => b.buttons)} by={(r) => r}>
              {(ref) => {
                const def = shell.view(ref)!;
                return (
                  <button
                    type="button"
                    role="tab"
                    class={classes.button}
                    data-ref={ref}
                    // changed out of sight (shell §3.2): the mark on it, read in its name; its text alone otherwise
                    {...changedProps(shell, ref, def.title, true)}
                    aria-selected={derive(shown, (s) => String(s?.kind !== 'card' && s?.ref === ref))}
                    onClick={() => {
                      // The one the sheet shows again: it closes; another (also one picked before its group folded):
                      // it shows.
                      if (shown.value?.ref === ref && shown.value.kind !== 'card') return picked.set(undefined);
                      shell.show(viewIdOf(ref), { key: keyOf(ref), by: 'person', under: 'app' });
                      picked.set(ref);
                    }}
                  >
                    <Icon name={def.icon} />
                    <CutText class={classes.label} text={def.title} part="none" />
                  </button>
                );
              }}
            </For>
          </div>
          <Show when={derive(bar, (b) => b.more.length + b.tools.length > 0)}>
            {() => (
              <button
                type="button"
                class={classes.button}
                {...changedProps(shell, moreMarked, shell.labels.more, true)}
                aria-haspopup="menu"
                ref={(el: HTMLElement) => (moreButton = el)}
                onClick={() => {
                  openMenu(
                    { above: moreButton },
                    [
                      ...bar.value.more.map((ref) => {
                        const def = shell.view(ref)!;
                        return {
                          id: ref,
                          label: changedName(shell, ref, def.title),
                          icon: def.icon,
                          run: () => {
                            shell.show(viewIdOf(ref), { key: keyOf(ref), by: 'person', under: 'app' });
                            picked.set(ref);
                          },
                        };
                      }),
                      ...toolRows(),
                    ],
                    shell.source ? { source: shell.source } : {},
                  );
                }}
              >
                <Icon name="ellipsis" />
                <CutText class={classes.label} text={shell.labels.more} part="none" />
              </button>
            )}
          </Show>
        </div>
      </div>
    </div>
  );
}

/** The bar's width a button (a touch target) and its side padding, both sides (px; `compact.module.css`). */
const BarButton = 44;
const BarPad = 8;

/** The compact part drawn (shell §2.2). */
export const compactView: PartView = {
  compact: ({ shell, bodies, main }) => <Compact shell={shell} bodies={bodies} main={main} />,
};
