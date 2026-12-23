/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, listen, type ReadonlyState, State } from '@molstar/core/reactive';
import { isMenuKey } from '../keys/keys.js';
import {
  actionKeys,
  actionName,
  actionNow,
  type ActionSource,
  isCommandAction,
  readAction,
} from '../components/action/action.js';
import { Button } from '../components/button/button.js';
import { type MenuItem, openMenu } from '../components/context-menu/context-menu.js';
import { Icon, type IconRef } from '../components/icon/icon.js';
import { captionName } from '../components/toolbar/caption-name.js';
import { createRoot, DomHost, For, observeResize, onCleanup, rovingFocus, Show, setAttr, watch } from '../dom/index.js';
import { isRtl } from '../dom/focus.js';
import { classes } from './_generated/rail.module.css.js';
import { classes as shellClasses } from './_generated/shell.module.css.js';
import { allGroups, homeOf, inRegion, railGroup, type GroupNode, type ShellLayout } from './layout.js';
import { fitRail, type RailEntry, railEntries, railHideIcon } from './rail.js';
import { type RailItem, type ShellModel } from './shell-model.js';
import { putBackRows, railMenu } from './view-menu.js';
import { groupNode } from './dock-tree.js';
import { BottomFoldButton, edgeContainer, foldedPart, groupsIn } from './folds-view.js';
import { Badge, badgedLabel, changedName, changedProps } from './badge.js';
import type { PartView } from './part-view.js';
import { shownViews, activeOf, sameEntries, sameGroup, hasShown } from './view-helpers.js';
import { columnFolded, containerFolded, isFolded } from './folds.js';

/**
 * The rail (shell §3.2): the rail group's views as a vertical tab list (head, strip, foot), the app's rail items by group,
 * at the shell's right edge, full height. Its buttons step down with the shell's height; what does not fit goes under
 * More. A press on the open view's button folds the column; a button's context menu (or Shift+F10) hides it, shows a
 * hidden one, resets the layout.
 */
export function Rail(props: { shell: ShellModel; hideable: boolean }) {
  const { shell } = props;
  const t = shell.labels;
  const height = new State(0);
  const railNode = groupNode(shell, railGroup);
  // The rail's buttons, a new list only when they change (not at each layout write: a drag's sizes, a window's move).
  // The column folded into the rail (shell §3.2): its lower groups' views join the rail's buttons, never a strip beside.
  // (folded: its head's fold, or nothing of it open)
  const lower = derive(
    [edgeContainer(shell, 'right'), railNode, shell.absent, shell.views, shell.hiddenViews],
    (c, rail) =>
      containerFolded(c, 'right', (g) => !g.fold && hasShown(shell, g))
        ? groupsIn(c).filter((g) => g.id !== rail?.id)
        : [],
    (a, b) => a.length === b.length && a.every((g, i) => sameGroup(g, b[i])),
  );
  const drawn = drawnItems(shell.railItems, shell.source);
  const entries = derive(
    [railNode, lower, shell.absent, shell.views, drawn, shell.hiddenViews],
    (g, low, absent, _, items) => {
      const views = shownViews(shell, g).map((ref) => ({ ref, def: shell.view(ref)! }));
      const column = low.flatMap((c) =>
        shownViews(shell, c).map((ref) => ({ ref, def: shell.view(ref)!, group: c.id })),
      );
      const tools = items.filter((i) => !absent.has(`item:${i.id}`));
      return railEntries(views, tools, column);
    },
    sameEntries,
  );
  // A view's press: a lower group's view of the folded column unfolds it on that view; else select (shows, or folds).
  const pressView = (v: NonNullable<RailEntry['view']>) =>
    v.group ? shell.unfold(v.group, v.ref, { by: 'person' }) : shell.select(v.ref, { by: 'person' });
  // A button is its entry's id and what it shows (a view's def, an item): a view registered anew under its id (another
  // title or icon) is a new button.
  const versions = new WeakMap<object, number>();
  let version = 0;
  const entryKey = (e: RailEntry) => {
    const o = e.view?.def ?? e.item!;
    let v = versions.get(o);
    if (v === undefined) versions.set(o, (v = ++version));
    return `${e.id}|${v}|${e.view?.group ?? ''}`;
  };
  // The folded bottom group's button in the rail's foot (shell §3.3, `bottomFold: 'rail'`).
  const bottom = derive(foldedPart(shell, 'bottom'), (p) => (shell.folds.bottomFold === 'rail' ? p : undefined));
  // Put back (shell §3.1): every hidden view's row, from the rail's foot (reachable when no frame shows)
  const back = putBackShown(shell);
  const fit = derive(
    [entries, height, bottom, back],
    (e, h, b, pb) => fitRail(e, h, 1 + (b ? 1 : 0) + (pb ? 1 : 0)),
    (a, b) => a.step === b.step && a.hidden.size === b.hidden.size && [...a.hidden].every((id) => b.hidden.has(id)),
  );
  const active = derive([railNode, shell.absent, shell.views, shell.hiddenViews], (g) =>
    g && !g.fold ? activeOf(shell, g) : undefined,
  );
  const rail = (<nav class={classes.rail} aria-label={t.rail} data-msui-region="" />) as HTMLElement;
  // The Hide button's icon points to the rail's side (shell §3.2): the shell's end edge, its direction read once the rail
  // is in the document (a microtask after it is made).
  const rtl = new State(false);
  DomHost.queueMicrotask(() => rtl.set(isRtl(rail)));
  observeResize(rail, () => {
    const h = Math.round(rail.clientHeight);
    if (h !== height.value) height.set(h);
  });
  // One Tab stop (shell §4): the selected view's button (More when it is under More), else the first; it follows the
  // selection
  rovingFocus(rail, {
    items: '[data-rail-button]',
    axis: 'vertical',
    preferred: (all) =>
      all.find((b) => b.getAttribute('aria-selected') === 'true') ??
      (rail.querySelector('[data-rail-button][aria-selected="true"]')
        ? all.find((b) => b.hasAttribute('data-rail-more'))
        : undefined),
    attributes: ['aria-selected'],
    resetOnLeave: true,
  });
  const section = (name: string) => (es: readonly RailEntry[]) => es.filter((e) => e.section === name);
  // A rail item's press: its action, else its menu beside the button (aria-expanded while open).
  const press = (item: RailItem, anchor: HTMLElement) => {
    const now = actionNow(item, shell.source);
    // a command's goes to its source whatever it shows (action §3)
    if (!now || (now.reason && !isCommandAction(item))) return;
    if (now.run) return now.run(anchor);
    if (!item.menu) return;
    openMenu({ beside: anchor }, item.menu(), shell.source ? { source: shell.source } : {});
  };
  // A press leaves no hover shade until the pointer leaves (shell §3.2): a press that folds the column would else keep
  // the hover's step, one from the selected one, and the button read as open under the pointer.
  const pressed = (el: HTMLElement) => el.setAttribute('data-pressed', '');
  const unpressed = (ev: PointerEvent) => (ev.currentTarget as HTMLElement).removeAttribute('data-pressed');
  const button = (e: RailEntry) => {
    if (e.view) {
      const { ref, def } = e.view;
      const el = (
        <button
          type="button"
          role="tab"
          class={shellClasses.railButton}
          data-rail-button=""
          data-ref={ref}
          data-tip-side="left"
          {...changedProps(shell, ref, badgedLabel(t, def.title, def.badge))}
          data-tip={def.title}
          onClick={(ev: MouseEvent) => {
            pressed(ev.currentTarget as HTMLElement);
            pressView(e.view!);
          }}
          onPointerEnter={unpressed}
          onPointerLeave={unpressed}
          onContextMenu={(ev: MouseEvent) => {
            ev.preventDefault();
            openMenu({ x: ev.clientX, y: ev.clientY }, railMenu(shell, ref, isRtl(rail)), {
              from: ev.currentTarget as Element,
            });
          }}
          onKeyDown={(ev: KeyboardEvent) => {
            if (isMenuKey(ev)) {
              ev.preventDefault();
              openMenu({ below: ev.currentTarget as Element }, railMenu(shell, ref, isRtl(rail)));
            }
          }}
        >
          <Icon name={def.icon} />
          <Badge value={def.badge} />
        </button>
      ) as HTMLElement;
      watch([active, fit], () => {
        setAttr(el, 'aria-selected', String(active.value === ref));
        setAttr(el, 'hidden', fit.value.hidden.has(e.id));
      });
      return el;
    }
    const item = e.item!;
    const reader = readAction(item, shell.source);
    const under = (<span class={classes.caption} />) as HTMLElement;
    const el = (
      <button
        type="button"
        class={shellClasses.railButton}
        data-rail-button=""
        data-tip-side="left"
        aria-haspopup={item.menu && !isCommandAction(item) && !item.run ? 'menu' : undefined}
        onClick={(ev: MouseEvent) => press(item, ev.currentTarget as HTMLElement)}
      >
        {under}
      </button>
    ) as HTMLElement;
    let icon: IconRef | undefined;
    let drawn: Element | undefined;
    watch([fit, ...reader.sources], () => {
      const now = reader.now();
      setAttr(el, 'hidden', !now || fit.value.hidden.has(e.id));
      if (!now) return;
      if (now.icon !== icon) {
        drawn?.remove();
        icon = now.icon;
        drawn = icon ? (Icon({ name: icon }) as Element) : undefined;
        if (drawn) el.prepend(drawn);
      }
      // its caption's words in its name; a key its shortcut, drawn as a hint, the name its action's (styles §10)
      const keys = actionKeys(now);
      const caption = item.caption ?? keys?.shown;
      const named = captionName(actionName(now), caption);
      const hint = !!named.keys || (keys !== undefined && item.caption === undefined);
      setAttr(el, 'data-captioned', caption ? '' : undefined);
      setAttr(el, 'aria-label', named.name);
      setAttr(el, 'aria-keyshortcuts', keys?.aria ?? named.keys);
      // the key is under the icon already
      setAttr(el, 'data-tip', now.reason ?? actionName(now));
      setAttr(el, 'aria-disabled', now.reason ? 'true' : undefined);
      setAttr(el, 'aria-description', now.reason);
      setAttr(el, 'aria-pressed', now.on === undefined ? undefined : String(now.on));
      setAttr(under, 'hidden', !caption);
      setAttr(under, 'aria-hidden', hint ? 'true' : undefined);
      setAttr(under, 'data-key-hint', hint ? caption : undefined);
      const words = hint ? '' : (caption ?? '');
      if (under.textContent !== words) under.textContent = words;
    });
    return el;
  };
  const run = (name: string, tablist = false) => {
    const list = derive(entries, section(name), sameEntries);
    // A section whose buttons are all under More draws nothing (no hairline of its own).
    const any = derive([list, fit], (l, f) => l.some((e) => !f.hidden.has(e.id)));
    return (
      <Show when={any}>
        {() => (
          <div
            class={classes.section}
            role={tablist ? 'tablist' : 'group'}
            data-rail-section={name}
            aria-orientation={tablist ? 'vertical' : undefined}
            // Named for people (its views, or tools), not by its internal section (`head`, `group:app`).
            aria-label={tablist ? shell.labels.railViews : shell.labels.railTools}
          >
            <For each={list} by={entryKey}>
              {(e) => button(e)}
            </For>
          </div>
        )}
      </Show>
    );
  };
  const groupsOf = derive(entries, (es) => [
    ...new Set(es.filter((e) => e.section.startsWith('group:')).map((e) => e.section)),
  ]);
  let moreButton!: HTMLElement;
  const overflow = derive([entries, fit], (es, f) => es.filter((e) => f.hidden.has(e.id)));
  const moreMarked = shell.changedViews.anyMarked(
    derive(overflow, (o) => o.flatMap((e) => (e.view ? [e.view.ref] : []))),
  );
  rail.append(
    (
      <>
        {run('head', true)}
        {run('strip', true)}
        {run('column', true)}
        <For each={groupsOf} by={(g) => g}>
          {(g) => run(g)}
        </For>
        <div class={classes.foot}>
          <Show when={bottom}>
            {(p) => (
              <div class={classes.section} data-rail-section="bottom">
                <BottomFoldButton shell={shell} part={p} />
              </div>
            )}
          </Show>
          <Show when={back}>
            {() => (
              <div class={classes.section} data-rail-section="put-back">
                <button
                  type="button"
                  class={shellClasses.railButton}
                  data-rail-button=""
                  data-tip-side="left"
                  aria-label={t.putBackMenu}
                  data-tip={t.putBackMenu}
                  aria-haspopup="menu"
                  onClick={(ev: MouseEvent) => {
                    const anchor = ev.currentTarget as Element;
                    openMenu({ beside: anchor }, putBackRows(shell, shell.layout.value.hidden));
                  }}
                >
                  <Icon name="eye" />
                </button>
              </div>
            )}
          </Show>
          <Show when={derive(overflow, (o) => o.length > 0)}>
            {() => (
              <div class={classes.section}>
                <button
                  type="button"
                  class={shellClasses.railButton}
                  data-rail-button=""
                  data-rail-more=""
                  data-tip-side="left"
                  // a view under it changed out of sight (shell §3.2): its mark on More, read in its name
                  {...changedProps(shell, moreMarked, t.more)}
                  data-tip={t.more}
                  aria-haspopup="menu"
                  ref={(el: HTMLElement) => (moreButton = el)}
                  onClick={() => {
                    openMenu(
                      { beside: moreButton },
                      overflow.value.flatMap((e): MenuItem[] => {
                        const { id, view, item } = e;
                        if (view)
                          return [
                            {
                              id,
                              label: changedName(shell, view.ref, view.def.title),
                              icon: view.def.icon,
                              run: () => pressView(view),
                            },
                          ];
                        const now = actionNow(item!, shell.source);
                        // a menu of its own opens at More in place of this one
                        return now ? [{ ...now, id, run: () => press(item!, moreButton) }] : [];
                      }),
                    );
                  }}
                >
                  <Icon name="ellipsis" />
                </button>
              </div>
            )}
          </Show>
          {run('foot', true)}
          {run('tools')}
          {props.hideable ? (
            <div class={classes.section}>
              <button
                type="button"
                class={shellClasses.railButton}
                data-rail-button=""
                data-tip-side="left"
                aria-label={t.hideViews}
                data-tip={t.hideViews}
                onClick={() => shell.toggleRail(false, { by: 'person' })}
              >
                {derive(rtl, (r) => (
                  <Icon name={railHideIcon(r)} />
                ))}
              </button>
            </div>
          ) : null}
          {run('corner')}
        </div>
      </>
    ) as Node,
  );
  return rail;
}

/**
 * The rail items that draw something, in the current scope: not one whose command nobody registered (action §2). It takes
 * no place in the rail, so a group of them draws no section and More holds none (shell §3.2).
 */
function drawnItems(
  items: ReadonlyState<readonly RailItem[]>,
  source: ActionSource | undefined,
): ReadonlyState<readonly RailItem[]> {
  const out = new State<readonly RailItem[]>([], (a, b) => a.length === b.length && a.every((x, i) => x === b[i]));
  let stop = () => {};
  const read = () => {
    stop();
    createRoot((dispose) => {
      stop = dispose;
      const list = items.value;
      const readers = list.map((i) => (isCommandAction(i) ? readAction(i, source) : undefined));
      const tell = () => out.set(list.filter((_, i) => !readers[i] || !!readers[i]!.now()));
      for (const r of readers) for (const s of r?.sources ?? []) onCleanup(listen(s, tell));
      tell();
    });
  };
  read();
  const off = listen(items, read);
  onCleanup(() => {
    off();
    stop();
  });
  return out.asReadonly;
}

/**
 * Whether the Put back button is needed (shell §3.1, §3.2): a hidden view is to put back (not an on-demand one) and no
 * frame shows whose ⋯ could do it (every frame's ⋯ ends with Put back ›). A frame shows when a group that is open (not
 * folded, its column not folded or gone with the rail) has a view that shows, a canvas alone in a pane (no header) not
 * counted.
 */
function putBackShown(shell: ShellModel): ReadonlyState<boolean> {
  return derive(
    [shell.layout, shell.views, shell.absent],
    (l) => l.hidden.length > 0 && putBackRows(shell, l.hidden).length > 0 && !frameShows(shell, l),
  );
}

function frameShows(shell: ShellModel, l: ShellLayout): boolean {
  const open = (g: GroupNode) => !g.fold && hasShown(shell, g);
  const gone = (g: GroupNode) => {
    const home = homeOf(l, g.id);
    if (home === 'right' && (!l.rail || !railGroup(l))) return true;
    return isFolded(l, g.id) || ((home === 'left' || home === 'right') && columnFolded(l, home, open));
  };
  return allGroups(l).some((g) => {
    if (gone(g)) return false;
    const shown = shownViews(shell, g);
    if (shown.length === 0) return false;
    return !(shown.length === 1 && shell.view(shown[0])?.canvas && inRegion(l, g.id));
  });
}

/**
 * The main area's corner (shell §3.2): Put back where the rail is not drawn (no rail column, or the rail hidden; every
 * hidden view is then still in the pointer's reach), and the rail's toggle. Not in compact (its sheet's bar).
 */
export function MainCorner(props: { shell: ShellModel; railToggle: boolean; icon?: IconRef }) {
  const { shell } = props;
  const back = putBackShown(shell);
  const shown = derive(
    [back, shell.layout, shell.mode, shell.expanded],
    (b, l, m, e) => b && m !== 'compact' && !e && !(railGroup(l) && l.rail),
  );
  return (
    <div class={classes.corner}>
      <Show when={shown}>
        {() => (
          <Button
            variant="ghost"
            icon={<Icon name="eye" />}
            title={shell.labels.putBackMenu}
            aria-haspopup="menu"
            onClick={(ev: MouseEvent) => {
              const anchor = ev.currentTarget as Element;
              openMenu({ below: anchor }, putBackRows(shell, shell.layout.value.hidden));
            }}
          />
        )}
      </Show>
      {props.railToggle ? <RailToggle shell={shell} icon={props.icon} /> : null}
    </div>
  );
}

/**
 * The rail's toggle (the app's mark): in the main area's corner, it shows the rail and the docked column again (compact:
 * the sheet's bar).
 */
export function RailToggle(props: { shell: ShellModel; icon?: IconRef }) {
  const { shell } = props;
  // The app's Home (its view at the rail's head, shell › 1): the mark that brings its rail back; else a panel's.
  const icon = derive(
    shell.views,
    (vs) => props.icon ?? [...vs.values()].find((v) => v.place === 'head')?.icon ?? ('panel-right' as IconRef),
  );
  // compact too: the bar hidden with the rail (v5's hidden controls), this is how they come back
  const shown = derive([shell.railShown, shell.expanded], (r, e) => !r && !e);
  return (
    <Show when={shown}>
      {() => (
        <Button
          variant="ghost"
          icon={derive(icon, (i) => <Icon name={i} />)}
          title={shell.labels.showViews}
          data-rail-toggle=""
          onClick={() => shell.toggleRail(true, { by: 'person' })}
        />
      )}
    </Show>
  );
}

/** The rail's part drawn (shell §2.2): beside the docked tree while there is a rail group, not expanded; the main area's corner. */
export const railView: PartView = {
  beside: ({ shell, bodies }) => (
    <Show
      when={derive(
        [shell.layout, shell.absent, shell.views, shell.expanded],
        (l, _a, _v, e) => !!railGroup(l) && l.rail && !e,
      )}
      reveal="side"
    >
      {() => <Rail shell={shell} hideable={bodies.ui.railToggle} />}
    </Show>
  ),
  main: ({ shell, props }) => (
    <MainCorner shell={shell} railToggle={props.railToggle !== false} icon={props.railToggleIcon} />
  ),
};
