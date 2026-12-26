/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { batch, derive, listen, type ReadonlyState, State } from '@molstar/core/reactive';
import type { GroupShows } from './free-rect.js';
import { findView, layoutIndex, mainNode, selectView, type ShellLayout } from './layout.js';
import type { LayoutWrite } from './shell-moves.js';
import { cornerPanes, followPane, paneNodeIn, regionPanes } from './region-sizes.js';
import {
  type Insets,
  NoInsets,
  type PaneInsets,
  type PanePort,
  type PaneStatus,
  type ShellViewDef,
} from './shell-types.js';

/** What the panes' state reads of the model and does to it (shell §2.1). */
export interface PaneStateHost {
  readonly layout: ReadonlyState<ShellLayout>;
  readonly views: ReadonlyState<ReadonlyMap<string, ShellViewDef>>;
  readonly absent: ReadonlyState<ReadonlySet<string>>;
  readonly hiddenViews: ReadonlyState<readonly string[]>;
  /** Whether a group has a view that shows. */
  readonly groupShows: GroupShows;
  view(id: string): ShellViewDef | undefined;
  /** The app's content's title, when it gave itself none. */
  readonly mainTitle: string;
  /** The model's write of an operation (`LayoutWrite`). */
  readonly write: LayoutWrite;
  float(pane: string): void;
  close(pane: string): void;
}

/**
 * The panes' state (shell §2.1), a collaborator of `ShellModel`: the active, hovered, focused and maximized pane, each
 * pane's status, port, title and insets (one of each a pane, made once, forgotten when the pane's ref leaves).
 */
export class PaneState {
  /**
   * The pane shown alone in the main area (shell §2.1; its id, `content` or a view's ref): a pane of the region (the
   * rest away and paused; a tab switch in it follows) or a window's view (out of its window over the main area, back
   * after); Escape back; undefined: every pane.
   */
  readonly maximizedState = new State<string | undefined>(undefined);
  readonly activeState = new State('content');
  readonly #hovered = new State<string | undefined>(undefined);
  readonly #focused = new State<string | undefined>(undefined);
  readonly #status = new Map<string, ReadonlyState<PaneStatus>>();
  readonly #titles = new State<ReadonlyMap<string, string>>(new Map());
  readonly #paneTitles = new Map<string, ReadonlyState<string>>();
  /** Who set a pane's own title last (the undo takes only its own back), and what it follows (a reactive title). */
  readonly #titleSources = new Map<string, { off?: () => void }>();
  readonly #ports = new Map<string, PanePort>();
  readonly #insets = new Map<string, ReadonlyState<PaneInsets>>();
  /** The widths of the shell's chrome over the main area's bottom corners (`over`), the view's input. */
  readonly #overChrome = new State<PaneInsets>(NoInsets);
  /** The width of what lies in the content's top right corner, the view's input. */
  readonly #topRight = new State(0);
  /** What the bands over the content cover of it (`setBandsOver`): the content's insets read it. */
  #bandsOver: ReadonlyState<Insets> = new State<Insets>({ top: 0, right: 0, bottom: 0, left: 0 });
  /** Several panes show (in the main area's region, none maximized): every pane's `several`. */
  readonly #several: ReadonlyState<boolean>;
  /** The panes in the main area's bottom corners (or the one shown alone): every pane's insets read it. */
  readonly #corners: ReadonlyState<{ readonly left?: string; readonly right?: string }>;
  readonly #host: PaneStateHost;

  constructor(host: PaneStateHost) {
    this.#host = host;
    // Of the panes that show (a group whose views are all flagged off or hidden is none), from the region's tree: a
    // layout write that keeps it (a window's move, the right column's drag) asks nothing again (`normalize` keeps it).
    const region = derive(host.layout, (l) => mainNode(l).root);
    const sources = [region, this.maximizedState, host.absent, host.views, host.hiddenViews] as const;
    this.#several = derive(sources, (root, m) => !m && regionPanes(root, 2, host.groupShows) >= 2);
    this.#corners = derive(
      sources,
      // Alone (maximized, in the region or out of its window): every corner is its.
      (root, maximized) => (maximized ? { left: maximized, right: maximized } : cornerPanes(root, host.groupShows)),
      (a, b) => a.left === b.left && a.right === b.right,
    );
  }

  /**
   * The maximized and the active pane after a layout write (`ShellModel`'s, shell §2.1): they follow what their region
   * group shows (a tab switch); a maximize ends when its pane is no longer one (closed, docked out of the main area,
   * moved between a window and the region, all its views hidden) and when `reveal` lands in the region outside it; the
   * active pane falls back to `content` when its ref is no longer a pane.
   */
  follow(prev: ShellLayout, next: ShellLayout, reveal?: string): void {
    const ix = layoutIndex(next);
    // a pane all of whose views are hidden is no pane (a hidden place, docking L2)
    const pane = (p: string | undefined) => (p !== undefined && next.hidden.includes(p) ? undefined : p);
    const m = this.maximizedState.value;
    if (m !== undefined) {
      const moved = m !== 'content' && !!layoutIndex(prev).views.get(m)?.window !== !!ix.views.get(m)?.window;
      this.maximizedState.set(moved ? undefined : pane(followPane(ix, m, true, reveal)));
    }
    const active = this.activeState.value;
    if (active !== 'content') this.activeState.set(pane(followPane(ix, active, false)) ?? 'content');
  }

  /** What was kept for a pane whose ref left (its port and its states are made again on demand). */
  forget(ref: string): void {
    this.#status.delete(ref);
    this.#ports.delete(ref);
    this.#insets.delete(ref);
    this.#paneTitles.delete(ref);
    this.#titleSources.get(ref)?.off?.();
    this.#titleSources.delete(ref);
    if (this.#titles.value.has(ref)) {
      const next = new Map(this.#titles.value);
      next.delete(ref);
      this.#titles.set(next);
    }
  }

  /**
   * Shows a pane alone (`content` or a view's ref), or every pane (undefined). A view in a region group that shows
   * another becomes the shown one; nothing for what can not show alone (a view docked beside the main area, on the
   * content's top, the content without a region).
   */
  maximize(pane: string | undefined): void {
    if (pane === undefined) return this.maximizedState.set(undefined);
    const l = this.#host.layout.value;
    if (pane === 'content') return this.maximizedState.set(mainNode(l).root ? pane : undefined);
    const place = findView(l, pane);
    if (!place) return;
    if (place.window) return this.maximizedState.set(pane);
    if (!layoutIndex(l).regionNodes.has(place.group.id)) return;
    batch(() => {
      if (place.group.active !== pane) this.#host.write((x) => selectView(x, pane));
      this.maximizedState.set(pane);
    });
  }

  toggleMaximize(pane: string): void {
    this.maximize(this.maximizedState.value === pane ? undefined : pane);
  }

  setActive(pane: string): void {
    if (pane !== this.activeState.value) this.activeState.set(pane);
  }

  /** The pane the pointer is over (`content`, a view's ref), or none: the view's input. */
  setHovered(pane: string | undefined): void {
    if (pane !== this.#hovered.value) this.#hovered.set(pane);
  }

  /** The pane the focus is in, or none: the view's input. */
  setFocused(pane: string | undefined): void {
    if (pane !== this.#focused.value) this.#focused.set(pane);
  }

  /**
   * A pane's status (`content` or a view's ref; shell §2.1): active, hovered, focused, maximized, several panes. One
   * state a pane, told only when a field changes. Hover and focus are the view's inputs (`setPaneHovered`,
   * `setPaneFocused`); headless, they stay off.
   */
  status(pane: string): ReadonlyState<PaneStatus> {
    let st = this.#status.get(pane);
    if (!st) {
      // Whether it is a pane (in the region, in a window): a layout write that moves no pane (a drag's sizes, a
      // window's move) changes no status.
      const isPane = derive(this.#host.layout, (l) => !!paneNodeIn(l, pane) || !!findView(l, pane)?.window);
      st = derive(
        [this.activeState, this.#hovered, this.#focused, this.maximizedState, isPane, this.#several],
        (active, hovered, focused, maximized, is, several): PaneStatus => ({
          active: is && active === pane,
          hovered: is && hovered === pane,
          focused: is && focused === pane,
          maximized: is && maximized === pane,
          several,
        }),
        (a, b) =>
          a.active === b.active &&
          a.hovered === b.hovered &&
          a.focused === b.focused &&
          a.maximized === b.maximized &&
          a.several === b.several,
      );
      this.#status.set(pane, st);
    }
    return st;
  }

  /**
   * A pane's port (`content` or a view's ref; shell §2.1): one a pane, made once. A view gets its own as `ctx.pane`, the
   * app's content as `main`'s `pane`.
   */
  port(pane: string): PanePort {
    let port = this.#ports.get(pane);
    if (!port) {
      port = {
        id: pane,
        status: this.status(pane),
        insets: this.insets(pane),
        setTitle: (title) => this.setTitle(pane, title),
        toggleMaximized: () => this.toggleMaximize(pane),
        float: () => {
          if (pane !== 'content') this.#host.float(pane);
        },
        close: () => {
          if (pane !== 'content') this.#host.close(pane);
        },
      };
      this.#ports.set(pane, port);
    }
    return port;
  }

  /**
   * A pane's own title (the pane's port: `setTitle`): a text, or a state it follows in place (an open file's name, a
   * summary; shell §2.1). The last set wins; the undo takes only its own back.
   */
  setTitle(pane: string, title: string | ReadonlyState<string>): () => void {
    this.#titleSources.get(pane)?.off?.();
    const source: { off?: () => void } = {};
    this.#titleSources.set(pane, source);
    const write = (t: string) => {
      if (this.#titleSources.get(pane) !== source || this.#titles.value.get(pane) === t) return;
      this.#titles.set(new Map(this.#titles.value).set(pane, t));
    };
    if (typeof title === 'string') write(title);
    else {
      source.off = listen(title, () => write(title.value));
      write(title.value);
    }
    return () => {
      source.off?.();
      if (this.#titleSources.get(pane) !== source) return;
      this.#titleSources.delete(pane);
      const next = new Map(this.#titles.value);
      next.delete(pane);
      this.#titles.set(next);
    };
  }

  title(pane: string): ReadonlyState<string> {
    let st = this.#paneTitles.get(pane);
    if (!st) {
      st = derive(
        [this.#titles, this.#host.views],
        (m) => m.get(pane) ?? this.#host.view(pane)?.title ?? this.#host.mainTitle,
      );
      this.#paneTitles.set(pane, st);
    }
    return st;
  }

  /**
   * What of a pane's bottom edge the shell's chrome over the main area covers (shell §2.1): the pane at the main area's
   * bottom left gets the `over` status's width, the one at the bottom right the `over` corner's; a pane shown alone
   * (maximized) both. None in a window.
   */
  insets(pane: string): ReadonlyState<PaneInsets> {
    let st = this.#insets.get(pane);
    if (!st) {
      const bottomOf = (corners: { left?: string; right?: string }, chrome: PaneInsets): PaneInsets =>
        !chrome.bottomLeft && !chrome.bottomRight
          ? NoInsets
          : {
              bottomLeft: corners.left === pane ? chrome.bottomLeft : 0,
              bottomRight: corners.right === pane ? chrome.bottomRight : 0,
            };
      const same = (a: PaneInsets, b: PaneInsets) =>
        a.bottomLeft === b.bottomLeft &&
        a.bottomRight === b.bottomRight &&
        a.topRight === b.topRight &&
        a.top === b.top &&
        a.right === b.right &&
        a.bottom === b.bottom &&
        a.left === b.left;
      // the content's pane: the bands over it too, so what the app keeps clear (a stage's chrome) lies past them
      st =
        pane === 'content'
          ? derive(
              [this.#corners, this.#overChrome, this.#bandsOver, this.#topRight],
              (corners, chrome, o, topRight): PaneInsets => {
                const b = topRight ? { ...bottomOf(corners, chrome), topRight } : bottomOf(corners, chrome);
                return !o.top && !o.right && !o.bottom && !o.left ? b : { ...b, ...o };
              },
              same,
            )
          : derive([this.#corners, this.#overChrome], bottomOf, same);
      this.#insets.set(pane, st);
    }
    return st;
  }

  /** What the bands over the content cover of it (`FreeRect`'s geometry; shell §2.1, Bands). Set once, before a read. */
  setBandsOver(over: ReadonlyState<Insets>): void {
    this.#bandsOver = over;
  }

  /** What the main area's corner covers of the content's top right (px wide; shell §2.1). */
  setCornerChrome(width: number): void {
    this.#topRight.set(width);
  }

  setOverChrome(chrome: PaneInsets): void {
    const c = this.#overChrome.value;
    if (c.bottomLeft !== chrome.bottomLeft || c.bottomRight !== chrome.bottomRight) this.#overChrome.set(chrome);
  }
}
