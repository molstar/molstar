/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, isState, type ReadonlyState, State } from '@molstar/core/reactive';
import type { IconRef } from '../components/icon/icon.js';
import { Toolbar, type ToolbarItem, type ToolbarMenuRow } from '../components/toolbar/toolbar.js';
import {
  bind,
  type Child,
  effect,
  For,
  observeResize,
  on,
  onCleanup,
  requireScope,
  runInScope,
  Show,
  setAttr,
} from '../dom/index.js';
import { classes } from './_generated/toolbar-line.module.css.js';
import { ToolChip, type ToolChipProps } from './stage.js';
import type { StageModel } from './stage-model.js';
import { toolRow } from './toolbar.js';
import { type LineFit, LineSizes, plainItems, ToolbarLineModel } from './toolbar-line-model.js';

// The toolbar line (stage §3.2): one line over the content, in the stage's `toolbar` slot. Its segments in one order:
// the chip, the tools (a toggle group), the options, the view; an empty segment is not drawn, and nothing is drawn while
// the app gives no items.

/** A tool of the line: a toggle of the tool group, the active one pressed. */
export interface ToolbarLineTool {
  readonly id: string;
  readonly icon: IconRef;
  /** Its name and tooltip. */
  readonly title: string;
  /** Why it cannot run now: greyed with this as its reason (still in the arrows' order); none, it can. */
  readonly refused?: string | ReadonlyState<string | undefined>;
}

/** A field of the options segment (the active tool's, or the app's while no tool is on). */
export interface ToolbarLineOption {
  readonly id: string;
  /** Its width on the line (px), declared: the fit reads it, never measures it. */
  readonly width: number;
  /** The field on the line. */
  readonly view: () => Child;
  /** The field as a menu row, under the segment's ⋯ and in the one menu (built as the menu opens). */
  readonly row: () => ToolbarMenuRow;
}

/** The line's own text (English by default, `DefaultToolbarLineLabels`). */
export interface ToolbarLineLabels {
  /** The tool group's accessible name. */
  tools: string;
  /** The options segment's accessible name. */
  options: string;
  /** The view segment's accessible name, and its one menu's face below `viewMenuBelow`. */
  view: string;
  /** The options' ⋯: the fields under it. */
  more(n: number): string;
  /** The one menu's name (compact): the tools, the options and the view. */
  menu: string;
}

export const DefaultToolbarLineLabels: ToolbarLineLabels = {
  tools: 'Tools',
  options: 'Options',
  view: 'View',
  more: (n) => (n === 1 ? '1 more option' : `${n} more options`),
  menu: 'Tools and options',
};

type Items<T> = readonly T[] | ReadonlyState<readonly T[]>;

export interface ToolbarLineProps {
  /** The stage it sits on (its `compact`). */
  stage: StageModel;
  /** The tool segment: the app's tools as a toggle group. */
  tools?: Items<ToolbarLineTool>;
  /** The active tool's id (pressed); none: no tool is on. */
  tool?: ReadonlyState<string | undefined>;
  /** A tool chosen. */
  onTool?(id: string): void;
  /** The options segment's fields. */
  options?: Items<ToolbarLineOption>;
  /** The view segment at the end: buttons, toggles and menus (`components/toolbar`'s items). */
  view?: Items<ToolbarItem>;
  /** The active tool's chip (§3.3), first on the line while a tool is on; never cut. */
  chip?: ToolChipProps;
  /** Below this free width (px) the view segment is one "View" menu (default `ToolbarLineViewMenuBelow`, 800). */
  viewMenuBelow?: number;
  /**
   * With no pointer move or key over the stage for this long (ms), the segments fade and take no pointer; any move, a
   * key or the focus in the line brings them back. Default off (a toolbar hiding by itself surprises); never under
   * reduced motion.
   */
  idleHideMs?: number;
  /**
   * The free width (px: the content's rectangle's, the line `--msui-stage-edge` in from each side), when the app knows
   * it (the shell's `contentRect`); default measured from the line once a resize.
   */
  width?: ReadonlyState<number>;
  labels?: Partial<ToolbarLineLabels>;
}

const stateOf = <T,>(v: Items<T> | undefined): ReadonlyState<readonly T[]> =>
  v === undefined
    ? new State<readonly T[]>([])
    : isState(v)
      ? (v as ReadonlyState<readonly T[]>)
      : new State(v as readonly T[]);

/**
 * The idle hide (stage §3.2): a pointer move, a press or a key over the stage brings the segments back and restarts the
 * wait (`ToolbarLineModel.activity`: nothing made a move); reduced motion, followed as it changes, keeps them shown.
 * The stage is found once the line is in the page.
 */
function idleHide(line: HTMLElement, model: ToolbarLineModel) {
  bind(model.idle, (i) => setAttr(line, 'data-idle', i));
  const scope = requireScope('ToolbarLine');
  const wake = () => model.activity();
  queueMicrotask(() => {
    if (scope.disposed) return;
    const stage = line.closest('[data-msui-stage]') ?? line.parentElement ?? line;
    runInScope(scope, () => {
      on(stage, 'pointermove', wake, { passive: true });
      on(stage, 'pointerdown', wake, { passive: true });
      on(stage, 'keydown', wake);
      on(line, 'focusin', wake);
      const query = typeof matchMedia === 'function' ? matchMedia('(prefers-reduced-motion: reduce)') : undefined;
      if (query) {
        model.setReducedMotion(!!query.matches);
        if (typeof query.addEventListener === 'function')
          on(query, 'change', () => model.setReducedMotion(!!query.matches));
      }
    });
  });
}

/** Where a part of the line shows: the tools and the options (`line`), the view's buttons or its menu, the one menu. */
type FitPart = 'line' | 'view-buttons' | 'view-menu' | 'one';

function visibleIn(kind: FitPart, fit: LineFit): boolean {
  if (kind === 'line') return fit !== 'one-menu';
  if (kind === 'view-buttons') return fit === 'full';
  if (kind === 'view-menu') return fit === 'view-menu';
  return fit === 'one-menu';
}

/** What takes the focus when the part it was in goes at `fit`. */
function replacement(kind: FitPart, fit: LineFit): FitPart {
  if (fit === 'one-menu') return 'one';
  if (kind === 'view-buttons') return 'view-menu';
  if (kind === 'view-menu') return 'view-buttons';
  return 'line';
}

/**
 * The line at `fit` (stage §3.2), in one write: each part shown or hidden (and inert), and a focus in a part that goes
 * handed to the first button of what replaces it (the one menu, the View menu, the view's buttons, the tools), never
 * left on the page's body.
 */
function showFit(line: HTMLElement, fit: LineFit): void {
  const active = line.ownerDocument.activeElement;
  const from = active && line.contains(active) ? active.closest<HTMLElement>('[data-fit-part]') : null;
  for (const part of line.querySelectorAll<HTMLElement>('[data-fit-part]')) {
    const shown = visibleIn(part.dataset.fitPart as FitPart, fit);
    part.hidden = !shown;
    part.inert = !shown;
  }
  if (!from || !from.hidden) return;
  const to = replacement(from.dataset.fitPart as FitPart, fit);
  const target = line.querySelector<HTMLElement>(`[data-fit-part="${to}"]:not([hidden]) [data-toolbar-button]`);
  target?.focus();
}

/** The one menu's face while no tool is on. */
const OneMenuIcon: IconRef = 'sliders-horizontal';

/**
 * The toolbar line (stage §3.2), for a stage's `toolbar` slot: the chip, the tool group, the options and the view, in
 * that order, each a raised segment 36 px high; an empty segment is not drawn, and nothing at all while there is no
 * item (the chrome under the line then takes its room back). It never wraps: it fits (`lineFit`, refitted once a
 * write or a resize): the options' fields go under their ⋯ first; below `viewMenuBelow` of free width the view is one
 * "View" menu; compact, the line is one menu (its face the active tool's icon: the tools as a choice, the options, the
 * view). The chip never yields.
 */
export function ToolbarLine(props: ToolbarLineProps) {
  const labels = { ...DefaultToolbarLineLabels, ...props.labels };
  const tools = stateOf(props.tools);
  const options = stateOf(props.options);
  const view = stateOf(props.view);
  const active = props.tool ?? new State<string | undefined>(undefined);
  const chipOn = props.chip ? derive(props.chip.tool, (t) => t !== undefined) : new State(false);
  const model = new ToolbarLineModel({
    compact: props.stage.compact,
    ...(props.viewMenuBelow === undefined ? {} : { viewMenuBelow: props.viewMenuBelow }),
    ...(props.idleHideMs === undefined ? {} : { idleHideMs: props.idleHideMs }),
  });
  onCleanup(() => model.dispose());
  effect(
    derive([tools, options, view], (t, o, v) => [t, o, v] as const),
    ([t, o, v]) =>
      model.setItems(
        plainItems(
          t.length,
          o.map((x) => x.width),
          v.length,
        ),
      ),
  );
  if (props.width) bind(props.width, (w) => model.setFree(w));
  const layout = model.layout;
  const fit = derive(layout, (l) => l.fit);

  const toolItems = derive(tools, (list) =>
    list.map(
      (t): ToolbarItem => ({
        id: t.id,
        icon: t.icon,
        title: t.title,
        pressed: derive(active, (a) => a === t.id),
        ...(t.refused === undefined
          ? {}
          : { disabled: isState(t.refused) ? derive(t.refused, (r) => r ?? false) : t.refused }),
        run: () => props.onTool?.(t.id),
      }),
    ),
  );
  const anything = derive(
    [tools, options, view, chipOn],
    (t, o, v, c) => t.length > 0 || o.length > 0 || v.length > 0 || c,
  );

  // The menus' rows, built as a menu is about to open (the items' faces and states now), never while one is open.
  const refusedNow = (t: ToolbarLineTool) => (isState(t.refused) ? t.refused.value : t.refused);
  const toolRows = (): ToolbarMenuRow[] =>
    toolItems.value.map((item, i) => {
      const reason = refusedNow(tools.value[i]);
      return {
        id: item.id,
        label: item.title,
        icon: item.icon,
        group: '\u0000tools',
        choice: true,
        ...(item.pressed ? { pressed: item.pressed } : {}),
        ...(reason ? { disabled: reason } : {}),
        run: () => props.onTool?.(item.id),
      };
    });
  const optionRows = (from: number): ToolbarMenuRow[] =>
    options.value.slice(from).map((o) => ({ group: '\u0000options', ...o.row() }));
  const viewRows = (anchor: () => HTMLElement): ToolbarMenuRow[] => {
    const rows: ToolbarMenuRow[] = [];
    for (const item of view.value) {
      const row = toolRow(item, '\u0000view', anchor);
      if (row) rows.push(row);
    }
    return rows;
  };
  const moreRows = new State<readonly ToolbarMenuRow[]>([], Object.is);
  const viewMenuRows = new State<readonly ToolbarMenuRow[]>([], Object.is);
  const oneRows = new State<readonly ToolbarMenuRow[]>([], Object.is);
  /** As a menu of the line is about to open (the pointer, the focus, a key or a press on its button): its rows now. */
  const opening = (e: Event) => {
    const target = e.target as Element | null;
    if (!target?.closest || target.closest('[role="menu"]')) return;
    const button = target.closest<HTMLElement>('[aria-haspopup="menu"]');
    if (!button || button.getAttribute('aria-expanded') === 'true') return;
    const anchor = () => button;
    const segment = button.closest<HTMLElement>('[data-line-segment]')?.dataset.lineSegment;
    if (segment === 'options') moreRows.set(optionRows(layout.value.shown));
    else if (segment === 'view') viewMenuRows.set(viewRows(anchor));
    else if (segment === 'one') oneRows.set([...toolRows(), ...optionRows(0), ...viewRows(anchor)]);
  };

  const oneFace = derive([active, tools], (a, list) => {
    const t = list.find((x) => x.id === a);
    return { icon: t?.icon ?? OneMenuIcon, title: labels.menu };
  });

  const chipSegment = () =>
    props.chip ? (
      <Show when={chipOn}>
        {() => {
          const seg = (
            <div class={`${classes.segment} ${classes.chip}`} data-line-segment="chip">
              <ToolChip {...(props.chip as ToolChipProps)} placement="line" />
            </div>
          ) as HTMLElement;
          // its width measured once a resize (its text changes it), never per frame; gone, it takes no room
          observeResize(seg, (entries) => {
            const r = entries[entries.length - 1]?.contentRect;
            if (r) model.setChip(r.width);
          });
          onCleanup(() => model.setChip(0));
          return seg;
        }}
      </Show>
    ) : null;

  // The fits swap what shows, never rebuild it (stage §3.2): every part stays mounted, its `data-fit-part` saying in
  // which fits it shows; a fit change hides and shows them in one write (`showFit`), so a focused button that stays is
  // never rebuilt under the focus, and one that goes hands the focus to what replaces it.
  const partHidden = (kind: FitPart) => !visibleIn(kind, fit.value);
  const more = derive([options, layout], (o, l) => o.length - l.shown);
  const moreItem: ToolbarItem = {
    id: 'more',
    icon: 'ellipsis',
    title: labels.more(1),
    face: derive(more, (n) => ({ icon: 'ellipsis', title: labels.more(n) })),
    menu: moreRows,
  };
  const segments = [
    <Show when={derive(tools, (t) => t.length > 0)}>
      {() => (
        <div
          class={classes.segment}
          data-line-segment="tools"
          data-fit-part="line"
          hidden={partHidden('line')}
          inert={partHidden('line')}
        >
          <Toolbar
            groups={derive(toolItems, (items) => [{ id: 'tools', label: labels.tools, items }])}
            elevated
            aria-label={labels.tools}
          />
        </div>
      )}
    </Show>,
    <Show when={derive(options, (o) => o.length > 0)}>
      {() => (
        <div
          class={`${classes.segment} ${classes.options}`}
          data-line-segment="options"
          data-fit-part="line"
          hidden={partHidden('line')}
          inert={partHidden('line')}
          role="group"
          aria-label={labels.options}
        >
          <For each={derive([options, layout], (o, l) => o.slice(0, l.shown))} by={(o) => o.id}>
            {(o) => (
              <span class={classes.field} data-field={o.id} style={{ width: `${o.width}px` }}>
                {o.view()}
              </span>
            )}
          </For>
          {/* kept mounted while the count changes (its name follows it): the focus on it stays */}
          <div class={classes.more} hidden={derive(more, (n) => n <= 0)}>
            <Toolbar groups={[{ id: 'more', items: [moreItem] }]} aria-label={labels.options} />
          </div>
        </div>
      )}
    </Show>,
    <Show when={derive(view, (v) => v.length > 0)}>
      {() => (
        <div class={`${classes.segment} ${classes.view}`} data-line-segment="view">
          <div
            class={classes.viewPart}
            data-fit-part="view-buttons"
            hidden={partHidden('view-buttons')}
            inert={partHidden('view-buttons')}
          >
            <Toolbar
              groups={derive(view, (items) => [{ id: 'view', label: labels.view, items }])}
              elevated
              aria-label={labels.view}
            />
          </div>
          <div
            class={classes.viewPart}
            data-fit-part="view-menu"
            hidden={partHidden('view-menu')}
            inert={partHidden('view-menu')}
          >
            <Toolbar
              groups={[
                {
                  id: 'view',
                  items: [
                    { id: 'view-menu', icon: 'eye', title: labels.view, caption: labels.view, menu: viewMenuRows },
                  ],
                },
              ]}
              elevated
              aria-label={labels.view}
            />
          </div>
        </div>
      )}
    </Show>,
    <div
      class={classes.segment}
      data-line-segment="one"
      data-fit-part="one"
      hidden={partHidden('one')}
      inert={partHidden('one')}
    >
      <Toolbar
        groups={[
          {
            id: 'one',
            items: [{ id: 'one-menu', icon: OneMenuIcon, title: labels.menu, face: oneFace, menu: oneRows }],
          },
        ]}
        elevated
        aria-label={labels.menu}
      />
    </div>,
  ];

  return (
    <Show when={anything}>
      {() => {
        const line = (
          <div class={classes.line} data-msui-toolbar-line="">
            {chipSegment()}
            {segments}
          </div>
        ) as HTMLElement;
        // the parts drawn as they were built (their `hidden` above), then each fit in one write
        let first = true;
        bind(fit, (f) => {
          setAttr(line, 'data-fit', f);
          if (first) first = false;
          else showFit(line, f);
        });
        if (props.idleHideMs) idleHide(line, model);
        for (const type of ['pointerover', 'pointerdown', 'focusin', 'keydown'])
          on(line, type, opening, { capture: true });
        // the free width measured once a resize (the line's own, which does not follow its fit, and its edges), unless
        // the app gives it
        if (!props.width) {
          observeResize(line, (entries) => {
            const r = entries[entries.length - 1]?.contentRect;
            if (r && r.width > 0) model.setFree(r.width + 2 * LineSizes.edge);
          });
        }
        return line;
      }}
    </Show>
  );
}
