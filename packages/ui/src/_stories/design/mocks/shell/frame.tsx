/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { Button } from '../../../../components/button/button.js';
import { type ContextMenuItem, openMenuBelow } from '../../../../components/context-menu/context-menu.js';
import { Icon, type IconName } from '../../../../components/icon/icon.js';
import { type Child, For, Show } from '../../../../dom/index.js';

// The shell draft's layout, faked (a mock: crude on purpose, plain DOM). The real ShellView has no `over` layout, no
// fold kinds, no left or bottom home: the mock keeps its own small model of them, one value written by named
// operations, and draws the parts by absolute boxes in the shell's coordinates (the free rectangle computed, never
// measured, as the draft's D1 says).

export type Home = 'left' | 'right' | 'bottom';
export type Docking = 'beside' | 'over';
export type FoldBy = 'person' | 'part';
/** Where the folded bottom group's one button is (`ShellOptions.bottomFold`): the rail's foot, or a handle. */
export type BottomFold = 'rail' | 'handle';

export interface Rect {
  readonly x: number;
  readonly y: number;
  readonly width: number;
  readonly height: number;
}

export interface Size {
  readonly width: number;
  readonly height: number;
}

/** A stand-in view: neutral words only. */
export interface MockViewDef {
  readonly id: string;
  readonly title: string;
  readonly icon: IconName;
  readonly badge?: ReadonlyState<number | string | undefined>;
  readonly body?: () => Child;
  /** The view's own actions, in its header after the title. */
  readonly actions?: readonly { readonly id: string; readonly icon: IconName; readonly title: string }[];
}

export interface GroupValue {
  readonly id: string;
  readonly home: Home;
  /** Under another group in its column: folds to its header. */
  readonly lower: boolean;
  readonly views: readonly string[];
  readonly active?: string;
  readonly fold?: FoldBy;
  readonly size: number;
}

export interface LayoutValue {
  readonly docking: Docking;
  readonly groups: readonly GroupValue[];
  readonly hidden: readonly string[];
}

/** The draft's sizes (D2, D5, Defaults). */
export const Edge = 28;
export const Header = 32;
export const Rail = 36;
export const ColumnSize = 340;
export const BottomSize = 180;
/** The folded bottom group's button (D2, Defaults). */
export const FoldButton = 24;

export function shownViews(layout: LayoutValue, g: GroupValue): readonly string[] {
  return g.views.filter((v) => !layout.hidden.includes(v));
}

/** The first group of a home (its column's top group, or the bottom group). */
export function headOf(layout: LayoutValue, home: Home): GroupValue | undefined {
  return layout.groups.find((g) => g.home === home && !g.lower);
}

/** Folded itself, or under a folded column. */
export function isFolded(layout: LayoutValue, g: GroupValue): boolean {
  return !!g.fold || (g.lower && !!headOf(layout, g.home)?.fold);
}

/** How folded groups show: a column at a side folds to its edge, a lower group and the bottom group to their header. */
export function foldKind(g: GroupValue): 'edge' | 'header' {
  return g.home !== 'bottom' && !g.lower ? 'edge' : 'header';
}

/**
 * What a home takes from the shell's box across its side: 0 when it is not there. Folded (D2, "What a folded group
 * draws"): the right column into the rail (0, the rail is its edge already), the bottom group to one button (0, the
 * main area at full height), the left to its edge.
 */
export function extent(layout: LayoutValue, home: Home, rail = false): number {
  const groups = layout.groups.filter((g) => g.home === home && shownViews(layout, g).length > 0);
  if (!groups.length) return 0;
  const head = headOf(layout, home);
  const folded = head ? !!head.fold && shownViews(layout, head).length > 0 : false;
  if (folded) return home === 'bottom' || (home === 'right' && rail) ? 0 : Edge;
  return head && shownViews(layout, head).length ? head.size : groups[0].size;
}

/** The part of the main area no docked part covers (D1), in the shell's coordinates. */
export function freeRect(layout: LayoutValue, area: Size, rail: boolean): Rect {
  const l = extent(layout, 'left');
  const r = extent(layout, 'right', rail) + (rail ? Rail : 0);
  const b = extent(layout, 'bottom');
  return { x: l, y: 0, width: Math.max(0, area.width - l - r), height: Math.max(0, area.height - b) };
}

export interface MockShellOptions {
  readonly docking?: Docking;
  readonly area?: Size;
  readonly rail?: boolean;
  readonly views: readonly MockViewDef[];
  readonly groups: readonly Omit<GroupValue, 'size'>[];
  readonly sizes?: Partial<Record<Home, number>>;
  readonly bottomFold?: BottomFold;
}

/** The mock's shell model: one layout value, the draft's operations over it, the free rectangle derived. */
export class MockShell {
  readonly layout: State<LayoutValue>;
  readonly area: State<Size>;
  readonly rail: boolean;
  readonly views = new Map<string, MockViewDef>();
  readonly sizes: Record<Home, number>;
  /** Where the folded bottom group's button is; a shell without a rail always shows the handle. */
  readonly bottomFold: State<BottomFold>;
  readonly free: ReadonlyState<Rect>;
  /** Where the content sits: the whole box in `over`, the free rectangle in `beside`. */
  readonly canvasBox: ReadonlyState<Rect>;
  /** How many times `free` changed (the twin checks one change a write). */
  freeWrites = 0;
  private readonly initial: LayoutValue;

  constructor(options: MockShellOptions) {
    this.rail = options.rail ?? true;
    this.sizes = { left: ColumnSize, right: ColumnSize, bottom: BottomSize, ...options.sizes };
    this.bottomFold = new State<BottomFold>(options.bottomFold ?? 'rail');
    for (const v of options.views) this.views.set(v.id, v);
    this.layout = new State<LayoutValue>({
      docking: options.docking ?? 'beside',
      hidden: [],
      groups: options.groups.map((g) => ({ ...g, size: this.sizes[g.home] })),
    });
    this.initial = this.layout.value;
    this.area = new State<Size>(options.area ?? { width: 960, height: 480 });
    const same = (a: Rect, b: Rect) => a.x === b.x && a.y === b.y && a.width === b.width && a.height === b.height;
    this.free = derive([this.layout, this.area], (l, a) => freeRect(l, a, this.rail), same);
    this.free.subscribe(() => this.freeWrites++);
    this.canvasBox = derive(
      [this.layout, this.area, this.free],
      (l, a, f) => (l.docking === 'over' ? { x: 0, y: 0, width: a.width, height: a.height } : f),
      same,
    );
  }

  group(id: string): GroupValue {
    const g = this.layout.value.groups.find((x) => x.id === id);
    if (!g) throw new Error(`no group ${id}`);
    return g;
  }

  groupOf(ref: string): GroupValue | undefined {
    return this.layout.value.groups.find((g) => g.views.includes(ref));
  }

  private write(fn: (l: LayoutValue) => LayoutValue) {
    this.layout.set(fn(this.layout.value));
  }

  private patch(id: string, fn: (g: GroupValue) => GroupValue) {
    this.write((l) => ({ ...l, groups: l.groups.map((g) => (g.id === id ? fn(g) : g)) }));
  }

  setDocking(docking: Docking) {
    this.write((l) => ({ ...l, docking }));
  }

  setArea(size: Size) {
    const a = this.area.value;
    if (a.width !== size.width || a.height !== size.height) this.area.set(size);
  }

  /** By the person, from open only. */
  fold(id: string) {
    this.patch(id, (g) => (g.fold ? g : { ...g, fold: 'person' }));
  }

  /** Unfolds the group (its column too when it is under a folded one), showing `ref` in it. */
  unfold(id: string, ref?: string) {
    const g = this.group(id);
    const head = g.lower ? headOf(this.layout.value, g.home) : undefined;
    if (head?.fold) this.patch(head.id, (h) => ({ ...h, fold: undefined }));
    this.patch(id, (x) => ({ ...x, fold: undefined, active: ref ?? x.active }));
  }

  toggleFold(id: string) {
    if (isFolded(this.layout.value, this.group(id))) this.unfold(id);
    else this.fold(id);
  }

  /** The part had nothing to show. */
  rest(id: string) {
    this.patch(id, (g) => (g.fold ? g : { ...g, fold: 'part' }));
  }

  /** Its content came back: unfolds what the part folded, never the person's fold. */
  wake(id: string) {
    this.patch(id, (g) => (g.fold === 'part' ? { ...g, fold: undefined } : g));
  }

  /** An action needs this view: back if hidden, its group unfolded whoever folded it, active. */
  reveal(ref: string) {
    const g = this.groupOf(ref);
    if (!g) return;
    this.write((l) => ({ ...l, hidden: l.hidden.filter((h) => h !== ref) }));
    this.unfold(g.id, ref);
  }

  /** Remove from layout: hidden, its place kept. */
  remove(ref: string) {
    this.write((l) => {
      const hidden = [...l.hidden, ref];
      const groups = l.groups.map((g) => {
        if (g.active !== ref) return g;
        const rest = g.views.filter((v) => !hidden.includes(v));
        return { ...g, active: rest[0] };
      });
      return { ...l, hidden, groups };
    });
  }

  /** Put back: where it was. */
  putBack(ref: string) {
    this.write((l) => ({
      ...l,
      hidden: l.hidden.filter((h) => h !== ref),
      groups: l.groups.map((g) => (g.views.includes(ref) && !g.active ? { ...g, active: ref } : g)),
    }));
  }

  /**
   * A view registered after mount (D7): joins its home's group at its place, nothing else changes (the active view
   * stays, a folded group stays folded); a home that is not there is made at its side.
   */
  register(def: MockViewDef, home: Home) {
    this.views.set(def.id, def);
    const head = headOf(this.layout.value, home);
    if (!head) {
      this.write((l) => ({
        ...l,
        groups: [
          ...l.groups,
          { id: home, home, lower: false, views: [def.id], active: def.id, size: this.sizes[home] },
        ],
      }));
      return;
    }
    this.patch(head.id, (g) => ({ ...g, views: [...g.views, def.id], active: g.active ?? def.id }));
  }

  /** Reset layout: the layout the shell started with, the docking kept. */
  reset() {
    this.write((l) => ({ ...this.initial, docking: l.docking }));
  }

  select(id: string, ref: string) {
    this.patch(id, (g) => ({ ...g, active: ref }));
  }
}

// ---- The view: the parts drawn by absolute boxes over or beside the content ----

const ink = 'var(--msui-text)';
const surface = 'background: var(--msui-surface); color: var(--msui-text);';

/** The frame's own rules: the slide of a part (200 ms; none under reduced motion). */
export const FrameStyles = `
.mock-part, .mock-box { transition: left 200ms ease, top 200ms ease, width 200ms ease, height 200ms ease; }
.mock-slide { transition: transform 200ms ease; }
@media (prefers-reduced-motion: reduce) { .mock-part, .mock-box, .mock-slide { transition: none; } }
.mock-badge { display: inline-flex; align-items: center; justify-content: center; min-width: 14px; height: 14px; padding: 0 3px; border-radius: 7px; background: var(--msui-accent); color: var(--msui-accent-contrast, #fff); font-size: 10px; line-height: 14px; }
.mock-edge-button { position: relative; }
.mock-edge-button .mock-badge { position: absolute; top: -4px; right: -4px; pointer-events: none; }
`;

const px = (n: number) => `${n}px`;

function Badge(props: { badge?: ReadonlyState<number | string | undefined> }) {
  const badge = props.badge;
  if (!badge) return null;
  return (
    <Show when={derive(badge, (b) => (b === undefined || b === '' || b === 0 ? undefined : String(b)))}>
      {(b) => (
        <span class="mock-badge" data-badge={b}>
          {b}
        </span>
      )}
    </Show>
  );
}

/** A menu under a button, mounted in the frame (inside its theme). */
export function menuFrom(anchor: Element, items: readonly ContextMenuItem[]) {
  const root = (anchor.closest('[data-mock-frame]') ?? anchor.closest('[data-msui-theme]') ?? document.body) as
    | HTMLElement
    | undefined;
  if (root) openMenuBelow(root, anchor, items);
}

function title(shell: MockShell, ref: string) {
  return shell.views.get(ref)?.title ?? ref;
}

/** A group's name in its buttons: its active view's title (else its first's). */
export function groupName(shell: MockShell, g: GroupValue) {
  const views = shownViews(shell.layout.value, g);
  const ref = g.active && views.includes(g.active) ? g.active : views[0];
  return ref ? title(shell, ref) : g.id;
}

/** The fold button's icon: toward the edge a column folds to, down for a group that folds to its header or button. */
function foldIcon(g: GroupValue): IconName {
  return foldKind(g) === 'edge' ? (g.home === 'left' ? 'chevrons-left' : 'chevrons-right') : 'chevron-down';
}

/**
 * A group open: its header in the draft's order (D2, "The header's order": the tabs, the view's own actions, ⋯, then
 * the fold button last, at the header's outer end), its active view's body.
 */
function OpenGroup(props: { shell: MockShell; group: GroupValue }) {
  const { shell } = props;
  const g = props.group;
  const views = shownViews(shell.layout.value, g);
  const active = g.active && views.includes(g.active) ? g.active : views[0];
  const def = active ? shell.views.get(active) : undefined;
  return (
    <div style="display: flex; flex-direction: column; height: 100%; min-height: 0;">
      <div
        data-group-header={g.id}
        role="tablist"
        aria-label={`${g.id} group`}
        style="display: flex; align-items: center; gap: 2px; height: 32px; flex: none; padding: 0 4px; border-bottom: 1px solid var(--msui-line);"
      >
        {views.map((v) => (
          <span class="mock-edge-button" style="display: inline-flex;">
            <Button
              size="sm"
              variant={v === active ? 'default' : 'ghost'}
              pressed={v === active}
              icon={shell.views.get(v)?.icon}
              onClick={() => shell.select(g.id, v)}
            >
              {title(shell, v)}
            </Button>
            <Badge badge={shell.views.get(v)?.badge} />
          </span>
        ))}
        <span style="flex: 1" />
        {(def?.actions ?? []).map((a) => (
          <Button size="sm" variant="ghost" icon={a.icon} title={a.title} />
        ))}
        <Button
          size="sm"
          variant="ghost"
          icon="ellipsis"
          title={`${def?.title ?? ''} menu`}
          onClick={(e) =>
            active &&
            menuFrom(e.currentTarget as Element, [
              { id: 'fold', label: 'Fold', icon: foldIcon(g), run: () => shell.fold(g.id) },
              { id: 'move', label: 'Move…', icon: 'grip-vertical', disabled: 'Not in this mock', run: () => {} },
              { id: 'float', label: 'Float', icon: 'app-window', disabled: 'Not in this mock', run: () => {} },
              {
                id: 'remove',
                label: 'Remove from layout',
                icon: 'eye-off',
                separated: true,
                run: () => shell.remove(active),
              },
              { id: 'reset', label: 'Reset layout', icon: 'rotate-ccw', run: () => shell.reset() },
            ])
          }
        />
        <Button
          size="sm"
          variant="ghost"
          icon={foldIcon(g)}
          title={`Fold ${groupName(shell, g)}`}
          onClick={() => shell.fold(g.id)}
        />
      </div>
      <div style="flex: 1; min-height: 0; overflow: auto; padding: 8px;">
        {def?.body ? def.body() : <span style="color: var(--msui-text-muted)">{def?.title ?? 'Nothing here'}</span>}
      </div>
    </div>
  );
}

/** A column folded to its edge (D2): a 28 px strip of its views' icon buttons, each with its badge. */
function EdgeStrip(props: { shell: MockShell; groups: readonly GroupValue[] }) {
  const { shell } = props;
  const head = props.groups[0];
  const l = shell.layout.value;
  return (
    <div
      data-edge={head.home}
      role="toolbar"
      aria-orientation="vertical"
      aria-label={`${head.home} edge`}
      style="display: flex; flex-direction: column; align-items: center; gap: 4px; height: 100%; padding: 6px 0; cursor: pointer;"
      onClick={(e) => {
        if (e.target === e.currentTarget) shell.unfold(head.id);
      }}
    >
      {props.groups.flatMap((g) =>
        shownViews(l, g).map((v) => (
          <span class="mock-edge-button" style="display: inline-flex;">
            <Button
              size="sm"
              variant="ghost"
              icon={shell.views.get(v)?.icon ?? 'square'}
              title={title(shell, v)}
              onClick={() => shell.unfold(g.id, v)}
            />
            <Badge badge={shell.views.get(v)?.badge} />
          </span>
        )),
      )}
    </div>
  );
}

/** A group folded to its header (D2): its tabs (a tab unfolds on that view) and an unfold button. */
function FoldedHeader(props: { shell: MockShell; group: GroupValue }) {
  const { shell } = props;
  const g = props.group;
  return (
    <div
      data-group-header={g.id}
      data-folded=""
      role="tablist"
      aria-label={`${g.id} group, folded`}
      style="display: flex; align-items: center; gap: 2px; height: 32px; padding: 0 4px; cursor: pointer;"
      onClick={(e) => {
        if (e.target === e.currentTarget) shell.unfold(g.id);
      }}
    >
      {shownViews(shell.layout.value, g).map((v) => (
        <span class="mock-edge-button" style="display: inline-flex;">
          <Button size="sm" variant="ghost" icon={shell.views.get(v)?.icon} onClick={() => shell.unfold(g.id, v)}>
            {title(shell, v)}
          </Button>
          <Badge badge={shell.views.get(v)?.badge} />
        </span>
      ))}
      <span style="flex: 1" />
      <Button
        size="sm"
        variant="ghost"
        icon="chevron-up"
        title={`Unfold ${groupName(shell, g)}`}
        onClick={() => shell.unfold(g.id)}
      />
    </div>
  );
}

/** A home's column or the bottom group: open, folded to its edge, or its groups by their headers. */
function HomePart(props: { shell: MockShell; home: Home }) {
  const { shell, home } = props;
  const groups = derive(shell.layout, (l) => l.groups.filter((g) => g.home === home && shownViews(l, g).length));
  const box = derive([shell.layout, shell.area], (l, a) => {
    const e = extent(l, home, shell.rail);
    const lw = extent(l, 'left');
    const rw = extent(l, 'right', shell.rail) + (shell.rail ? Rail : 0);
    if (home === 'left') return { x: 0, y: 0, width: e, height: a.height };
    if (home === 'right') return { x: a.width - rw, y: 0, width: e, height: a.height };
    return { x: lw, y: a.height - e, width: Math.max(0, a.width - lw - rw), height: e };
  });
  const side = home === 'left' ? 'border-right' : home === 'right' ? 'border-left' : 'border-top';
  return (
    <div
      class="mock-part"
      data-home={home}
      style={{
        position: 'absolute',
        left: derive(box, (b) => px(b.x)),
        top: derive(box, (b) => px(b.y)),
        width: derive(box, (b) => px(b.width)),
        height: derive(box, (b) => px(b.height)),
        overflow: 'hidden',
        zIndex: '2',
        display: derive(box, (b) => (b.width && b.height ? 'block' : 'none')),
      }}
    >
      <div
        style={`${surface} ${side}: 1px solid var(--msui-line); height: 100%; display: flex; flex-direction: column;`}
      >
        <Show when={groups}>
          {(gs) => {
            if (!gs.length) return null;
            const l = shell.layout.value;
            const head = gs[0];
            // The right column folds into the rail, the bottom group to one button: nothing drawn here (D2).
            if (head.home === 'right' && shell.rail && head.fold) return null;
            if (head.home === 'bottom' && head.fold) return null;
            if (foldKind(head) === 'edge' && head.fold) return <EdgeStrip shell={shell} groups={gs} />;
            return gs.map((g, i) => {
              const folded = isFolded(l, g);
              const flex = folded ? '0 0 32px' : i > 0 ? '0 0 45%' : '1 1 0';
              return (
                <div
                  data-group={g.id}
                  data-fold={g.fold ?? ''}
                  style={{ flex, minHeight: '0', borderTop: i > 0 ? '1px solid var(--msui-line)' : '' }}
                >
                  {folded ? <FoldedHeader shell={shell} group={g} /> : <OpenGroup shell={shell} group={g} />}
                </div>
              );
            });
          }}
        </Show>
      </div>
    </div>
  );
}

/** The bottom group when it is folded and has views to show (else undefined). */
function foldedBottom(shell: MockShell): ReadonlyState<GroupValue | undefined> {
  return derive(shell.layout, (l) => {
    const g = headOf(l, 'bottom');
    return g?.fold && shownViews(l, g).length ? g : undefined;
  });
}

/** Where the folded bottom group's button is now: the rail's foot needs a rail. */
function bottomFoldAt(shell: MockShell): ReadonlyState<BottomFold> {
  return derive(shell.bottomFold, (b) => (shell.rail ? b : 'handle'));
}

/**
 * The folded bottom group's one button (D2): the group's icon, the sum of its views' badges, their titles in the tip;
 * a press unfolds it on the view shown last.
 */
function BottomFoldButton(props: { shell: MockShell; group: GroupValue }) {
  const { shell } = props;
  const g = props.group;
  const views = shownViews(shell.layout.value, g);
  const titles = views.map((v) => title(shell, v)).join(' · ');
  const badges = views.flatMap((v) => {
    const b = shell.views.get(v)?.badge;
    return b ? [b] : [];
  });
  const sum = derive(badges, (...values) =>
    values.reduce<number>((n, b) => n + (typeof b === 'number' ? b : b === undefined || b === '' ? 0 : 1), 0),
  );
  return (
    <span class="mock-edge-button" data-bottom-fold="" style="display: inline-flex;">
      <Button
        size="sm"
        variant="ghost"
        icon="panel-bottom"
        title={titles}
        aria-label={derive(sum, (n) => (n ? `${titles}, ${n}` : titles))}
        onClick={() => shell.unfold(g.id)}
      />
      <Badge badge={sum} />
    </span>
  );
}

/** The folded bottom group's handle (`bottomFold: 'handle'`): a small tab at the main area's bottom edge, at the group's start. */
function BottomHandle(props: { shell: MockShell }) {
  const { shell } = props;
  const at = bottomFoldAt(shell);
  const group = derive([foldedBottom(shell), at], (g, a) => (a === 'handle' ? g : undefined));
  const left = derive(shell.layout, (l) => px(extent(l, 'left') + 8));
  return (
    <Show when={group}>
      {(g) => (
        <div
          class="mock-part"
          data-bottom-handle=""
          style={{
            position: 'absolute',
            left,
            bottom: '0',
            height: px(FoldButton + 4),
            padding: '2px 4px 0',
            zIndex: '2',
            display: 'flex',
            alignItems: 'center',
            borderRadius: '8px 8px 0 0',
            background: 'var(--msui-surface-raised)',
            boxShadow: 'inset 0 0 0 1px var(--msui-line), var(--msui-shadow-float)',
          }}
        >
          <BottomFoldButton shell={shell} group={g} />
        </div>
      )}
    </Show>
  );
}

/**
 * The rail at the right edge: the right column's views (its edge when the column is folded: D2, never a second strip),
 * and its menu (Put back rows for the hidden views).
 */
function RailStrip(props: { shell: MockShell }) {
  const { shell } = props;
  const rightViews = derive(
    shell.layout,
    (l) => l.groups.filter((g) => g.home === 'right').flatMap((g) => shownViews(l, g)),
    (a, b) => a.length === b.length && a.every((v, i) => v === b[i]),
  );
  return (
    <div
      class="mock-part"
      data-rail=""
      role="toolbar"
      aria-orientation="vertical"
      aria-label="Rail"
      style={`position: absolute; top: 0; right: 0; width: ${Rail}px; height: 100%; z-index: 2; ${surface} border-left: 1px solid var(--msui-line); display: flex; flex-direction: column; align-items: center; gap: 4px; padding: 6px 0;`}
    >
      <For each={rightViews}>
        {(v) => (
          <span class="mock-edge-button" style="display: inline-flex;">
            <Button
              size="sm"
              variant="ghost"
              icon={shell.views.get(v)?.icon ?? 'square'}
              title={title(shell, v)}
              onClick={() => shell.reveal(v)}
            />
            <Badge badge={shell.views.get(v)?.badge} />
          </span>
        )}
      </For>
      <span style="flex: 1" />
      <Show when={derive([foldedBottom(shell), bottomFoldAt(shell)], (g, a) => (a === 'rail' ? g : undefined))}>
        {(g) => (
          <div
            data-rail-foot=""
            style="display: flex; flex-direction: column; align-items: center; align-self: stretch; padding-top: 4px; border-top: 1px solid var(--msui-line);"
          >
            <BottomFoldButton shell={shell} group={g} />
          </div>
        )}
      </Show>
      <Button
        size="sm"
        variant="ghost"
        icon="ellipsis-vertical"
        title="Rail menu"
        onClick={(e) => {
          const hidden = shell.layout.value.hidden;
          menuFrom(
            e.currentTarget as Element,
            hidden.length
              ? hidden.map((ref) => ({
                  id: ref,
                  label: `Put back ${title(shell, ref)}`,
                  run: () => shell.putBack(ref),
                }))
              : [{ id: 'none', label: 'Put back', disabled: 'No view is removed', run: () => {} }],
          );
        }}
      />
    </div>
  );
}

export interface ShellFrameProps {
  shell: MockShell;
  /** The content, drawn in the content's box. */
  canvas: Child;
  /** Over the content, in the shell's coordinates (things that follow the free rectangle). */
  overlay?: Child;
  /** Measure the frame's box into the model's area (else the area is the model's own, fixed). */
  measure?: boolean;
}

/** The shell's box: the ground (the content's colour), the content's box, the overlays, the parts. */
export function ShellFrame(props: ShellFrameProps) {
  const { shell } = props;
  const box = shell.canvasBox;
  return (
    <div
      data-mock-frame=""
      style={{
        position: 'relative',
        width: derive(shell.area, (a) => px(a.width)),
        height: derive(shell.area, (a) => px(a.height)),
        overflow: 'hidden',
        background: 'var(--msui-surface-sunken)',
        borderRadius: 'var(--msui-radius-md)',
        boxShadow: 'inset 0 0 0 1px var(--msui-line)',
        color: ink,
        flex: 'none',
      }}
    >
      <style>{FrameStyles}</style>
      <div
        class="mock-box"
        data-canvas-box=""
        style={{
          position: 'absolute',
          left: derive(box, (b) => px(b.x)),
          top: derive(box, (b) => px(b.y)),
          width: derive(box, (b) => px(b.width)),
          height: derive(box, (b) => px(b.height)),
          zIndex: '0',
        }}
      >
        {props.canvas}
      </div>
      <div style="position: absolute; inset: 0; z-index: 1; pointer-events: none;">{props.overlay}</div>
      <HomePart shell={shell} home="left" />
      <HomePart shell={shell} home="bottom" />
      <HomePart shell={shell} home="right" />
      {shell.rail ? <RailStrip shell={shell} /> : null}
      <BottomHandle shell={shell} />
    </div>
  );
}

/** The free rectangle as a dashed outline, in the shell's coordinates. */
export function FreeOutline(props: { shell: MockShell }) {
  const f = props.shell.free;
  return (
    <div
      class="mock-box"
      data-free-outline=""
      style={{
        position: 'absolute',
        left: derive(f, (r) => px(r.x + 2)),
        top: derive(f, (r) => px(r.y + 2)),
        width: derive(f, (r) => px(Math.max(0, r.width - 4))),
        height: derive(f, (r) => px(Math.max(0, r.height - 4))),
        outline: '1.5px dashed var(--msui-accent)',
        borderRadius: '4px',
      }}
    />
  );
}

/** A little stand-in view body: a list of neutral rows. */
export function Rows(props: { rows: readonly string[]; icon?: IconName }) {
  return (
    <div style="display: grid; gap: 2px;">
      {props.rows.map((r) => (
        <div style="display: flex; align-items: center; gap: 6px; height: 24px; white-space: nowrap; overflow: hidden; text-overflow: ellipsis;">
          <Icon name={props.icon ?? 'file'} />
          <span>{r}</span>
        </div>
      ))}
    </div>
  );
}
