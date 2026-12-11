/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, isState, type ReadonlyState, State } from '@molstar/core/reactive';
import type { IconRef } from '../components/icon/icon.js';
import { Toolbar, type ToolbarGroup, type ToolbarItem, type ToolbarMenuRow } from '../components/toolbar/toolbar.js';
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
import { type Items, itemsOf } from '../contribution-list.js';
import { forgetFonts, measureText } from '../styles/measure.js';
import { classes } from './_generated/toolbar-line.module.css.js';
import { ToolChip, type ToolChipProps } from './stage.js';
import type { StageModel } from './stage-model.js';
import { toolRow } from './toolbar.js';
import {
  type LineForm,
  type LineItem,
  type LineLayout,
  LinePriority,
  LineSizes,
  ToolbarLineModel,
} from './toolbar-line-model.js';

// The toolbar line (stage §3.2): one line over the content, in the stage's `toolbar` slot. Its segments in one order:
// the chip, the tools (a toggle group, in groups), the activity, the options (the subject first), the view; an empty
// segment is not drawn, and nothing is drawn while the app gives no items. Its items yield by priority (`lineFit`).

/** A tool of the line: a toggle of the tool group, the active one pressed. */
export interface ToolbarLineTool {
  readonly id: string;
  readonly icon: IconRef;
  /** Its name and tooltip. */
  readonly title: string;
  /** Why it cannot run now: greyed with this as its reason (still in the arrows' order); none, it can. */
  readonly refused?: string | ReadonlyState<string | undefined>;
}

/** A group of tools: drawn between separators; folded into the one menu, a section under its label. */
export interface LineToolGroup {
  readonly id: string;
  readonly label: string;
  readonly tools: readonly ToolbarLineTool[];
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
  /** Higher yields later (default `LinePriority.option`, 10). */
  readonly priority?: number;
  /** Its forms (default `full`, `menu`; `['full']`: never under the ⋯). */
  readonly forms?: readonly ('full' | 'menu')[];
}

/** A button of the view segment: a toolbar item with its priority and forms on the line. */
export interface ToolbarLineViewItem extends ToolbarItem {
  /** Higher yields later (default `LinePriority.view`, 20). */
  readonly priority?: number;
  /** Its forms (default `full`, `icon`, `menu`: with its caption, its icon alone, a row of the View menu). */
  readonly forms?: readonly ('full' | 'icon' | 'menu')[];
}

/**
 * The activity (stage §3.2): what a tool left the person in, drawn after the tools while it holds something; its width
 * taken from the subject (the tools and the view keep their places as it comes and goes).
 */
export interface LineActivity {
  /** It holds something: drawn while true. */
  readonly when: ReadonlyState<boolean>;
  /** Its buttons on the line, with their words (`caption`). */
  readonly items: Items<ToolbarItem>;
  /** Its narrow form: these buttons, icon only (default its items without their words). */
  readonly narrow?: Items<ToolbarItem>;
  /** Its accessible name (default `labels.activity`). */
  readonly label?: string;
  /** Higher yields later (default `LinePriority.activity`, 40: after the tools fold); it yields only to `narrow`. */
  readonly priority?: number;
  /** Kept under compact, narrow (default `compact`). */
  readonly keep?: 'compact' | false;
}

/**
 * The subject (stage §3.2) as the line draws it: made by `lineSubject` (`toolbar-line-subject.tsx`: the selection
 * bar's content, a module an app composes when it has a subject).
 */
export interface LineSubjectPart {
  /** It shows (something is selected). */
  readonly on: ReadonlyState<boolean>;
  /** Its forms' widths (px): its own, its least (`minWidth`), its icon form's; measured once as its words change. */
  readonly widths: ReadonlyState<readonly number[]>;
  /** Higher yields later (`LinePriority.subject`, 25, by default): to its least width, then to its icon. */
  readonly priority: number;
  /** Kept under compact, in its icon form. */
  readonly keep: boolean;
  /** Its full form, the line's button height: stretching from its least width. */
  full(): Child;
  /** Its icon form: the count a badge on one button, its menu the actions. */
  icon(): Child;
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
  /** The activity's accessible name. */
  activity: string;
}

export const DefaultToolbarLineLabels: ToolbarLineLabels = {
  tools: 'Tools',
  options: 'Options',
  view: 'View',
  more: (n) => (n === 1 ? '1 more option' : `${n} more options`),
  menu: 'Tools and options',
  activity: 'Activity',
};

export interface ToolbarLineProps {
  /** The stage it sits on (its `compact`). */
  stage: StageModel;
  /** The tool segment: the app's tools as a toggle group, flat or in groups (separators between). */
  tools?: Items<ToolbarLineTool | LineToolGroup>;
  /** The active tool's id (pressed); none: no tool is on. */
  tool?: ReadonlyState<string | undefined>;
  /** A tool chosen. */
  onTool?(id: string): void;
  /** The tools' priority (default `LinePriority.tools`, 30): they fold into one menu together. */
  toolsPriority?: number;
  /** The activity after the tools. */
  activity?: LineActivity;
  /** The subject at the start of the options segment (`lineSubject`). */
  subject?: LineSubjectPart;
  /** The options segment's fields. */
  options?: Items<ToolbarLineOption>;
  /** The view segment at the end: buttons, toggles and menus (`components/toolbar`'s items). */
  view?: Items<ToolbarLineViewItem>;
  /** Rows of the View menu only (no button on the line): with any, the View menu shows. */
  viewRows?: Items<ToolbarMenuRow>;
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

const stateOr = <T,>(v: T | ReadonlyState<T> | undefined, fallback: T): ReadonlyState<T> =>
  isState(v) ? (v as ReadonlyState<T>) : new State((v as T | undefined) ?? fallback);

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

/** The parts of the line a fit shows or hides (`data-fit-part`). */
type FitPart =
  | 'tools'
  | 'one'
  | 'options'
  | 'fields'
  | 'view-buttons'
  | 'view-menu'
  | 'activity-full'
  | 'activity-narrow'
  | 'subject-full'
  | 'subject-icon';

/**
 * The line's parts in one write (stage §3.2): each shown or hidden (and inert), and a focus in a part that goes handed
 * to the first button of what replaces it (its segment's other part, else the one menu, the View menu, the tools), never
 * left on the page's body.
 */
function showFit(line: HTMLElement, shown: ReadonlySet<FitPart>): void {
  const active = line.ownerDocument.activeElement;
  const from = active && line.contains(active) ? active : null;
  for (const part of line.querySelectorAll<HTMLElement>('[data-fit-part]')) {
    const on = shown.has(part.dataset.fitPart as FitPart);
    part.hidden = !on;
    part.inert = !on;
  }
  handOff(line, from);
  // a button its toolbar hides in the same change (compact keeps the active tool alone) is hidden after this write
  if (from && !from.closest('[hidden]'))
    queueMicrotask(() => from.ownerDocument.activeElement === from && handOff(line, from));
}

/**
 * A focus in a part that went, or on a button its toolbar hid, to what replaces it: the one menu's to the tools;
 * another's to its segment's other part (the View menu for the view's buttons, the activity's or the subject's other
 * form), else the one menu, the View menu, the tools.
 */
function handOff(line: HTMLElement, from: Element | null): void {
  if (!from?.closest('[hidden]')) return;
  const tools = line.querySelector('[data-line-segment="tools"]');
  const order =
    from.closest<HTMLElement>('[data-fit-part]')?.dataset.fitPart === 'one'
      ? [tools]
      : [
          from.closest('[data-line-segment]'),
          line.querySelector('[data-line-segment="one"]'),
          line.querySelector('[data-fit-part="view-menu"]'),
          tools,
        ];
  for (const at of order) if (at && focusFirst(at)) return;
}

/** Focuses the first button `at` shows; whether there was one. */
function focusFirst(at: Element): boolean {
  const target = [...at.querySelectorAll('button')].find((b) => !b.closest('[hidden]'));
  target?.focus();
  return !!target;
}

/** The buttons a part shows, in order. */
const shownButtons = (at: Element) => [...at.querySelectorAll('button')].filter((b) => !b.closest('[hidden]'));

/**
 * A focused button that leaves the line (its item unregistered, the activity ended, the subject cleared) hands the focus
 * to its neighbour in its segment (the button now at its place, else the one before it), else the line's first button:
 * never to the page's body. Checked after each change of the line's items. Returns that check.
 */
function keepFocus(line: HTMLElement): () => void {
  let held: { el: Element; seg: Element | null; at: number } | undefined;
  on(line, 'focusin', (e: FocusEvent) => {
    const el = e.target as Element;
    const seg = el.closest('[data-line-segment]');
    held = { el, seg, at: seg ? shownButtons(seg).indexOf(el as HTMLButtonElement) : 0 };
  });
  on(line, 'focusout', (e: FocusEvent) => {
    if (e.relatedTarget && !line.contains(e.relatedTarget as Node)) held = undefined;
  });
  return () =>
    queueMicrotask(() => {
      const h = held;
      const now = line.ownerDocument.activeElement;
      if (!h || h.el.isConnected || !line.isConnected || (now && now !== line.ownerDocument.body)) return;
      const near = h.seg?.isConnected ? shownButtons(h.seg) : [];
      (near[Math.min(h.at, near.length - 1)] ?? shownButtons(line)[0])?.focus();
    });
}

/** The one menu's face while no tool is on. */
const OneMenuIcon: IconRef = 'sliders-horizontal';

/** What the line holds now: its items for the fit, and where each kind starts among them (-1: none). */
interface LinePlan {
  readonly items: readonly LineItem[];
  readonly tools: number;
  readonly activity: number;
  readonly subject: number;
  readonly fields: number;
  readonly view: number;
}

const ToolForms: readonly LineForm[] = ['full', 'menu'];
const ActivityForms: readonly LineForm[] = ['full', 'narrow'];
const SubjectForms: readonly LineForm[] = ['full', 'min', 'icon'];
const FieldForms: readonly LineForm[] = ['full', 'menu'];
const ViewForms: readonly LineForm[] = ['full', 'icon', 'menu'];
const MenuOnly: readonly LineForm[] = ['menu'];

/** A button's width (px) on the line: square, its caption's words beside the icon (measured, `measureText`). */
export const lineButtonWidth = (caption: string | undefined, at?: Element) =>
  LineSizes.button + (caption ? measureText(caption, 'xs', at) + 2 * LineSizes.fieldGap : 0);
const captionOf = (item: ToolbarItem) => (isState(item.caption) ? item.caption.value : item.caption);
/** An item's form now (none for an item the plan does not hold). */
const formOf = (l: LineLayout, p: LinePlan, i: number) => (i < 0 ? undefined : p.items[i]?.forms[l.steps[i]]);
const onLine = (l: LineLayout, p: LinePlan, i: number) => {
  const f = formOf(l, p, i);
  return f !== undefined && f !== 'menu';
};
/**
 * A toolbar's blocks, one an item (stage §3.2, Contributions that come and go), each made once for its item and kept
 * while the item is in the list: an item that stays keeps its button (and the focus on it) as others come and go. The
 * first block of a group carries its name, and only it draws the separator before it (the line's styles).
 */
function itemBlocks<T extends { readonly id: string }>(make: (item: T) => ToolbarItem) {
  const kept = new WeakMap<T, ToolbarGroup>();
  return (list: readonly T[], label?: string): ToolbarGroup[] =>
    list.map((item, i) => {
      const name = i === 0 ? label : undefined;
      let block = kept.get(item);
      if (!block || block.label !== name)
        kept.set(item, (block = { id: item.id, items: [make(item)], ...(name ? { label: name } : {}) }));
      return block;
    });
}

/**
 * The toolbar line (stage §3.2), for a stage's `toolbar` slot: the chip, the tools (in groups), the activity, the
 * options (the subject first) and the view, in that order, each a raised segment 36 px high; an empty segment is not
 * drawn, and nothing at all while there is no item (the chrome under the line then takes its room back). It never
 * wraps: its items yield by priority (`lineFit`, refitted once a write or a resize): the options' fields go under their
 * ⋯ first, the view to its icons then its View menu (below `viewMenuBelow` of free width at once), the subject to its
 * least width then its icon, the tools into one menu (its face the active tool's icon), the activity narrow. Compact
 * keeps the active tool, the activity narrow and the subject's icon, the rest in the View menu; with neither activity
 * nor subject, the line is one menu. The chip never yields.
 */
export function ToolbarLine(props: ToolbarLineProps) {
  const labels = { ...DefaultToolbarLineLabels, ...props.labels };
  const entries = itemsOf(props.tools);
  const options = itemsOf(props.options);
  const view = itemsOf(props.view);
  const extraRows = itemsOf(props.viewRows);
  const active = props.tool ?? new State<string | undefined>(undefined);
  const chipOn = props.chip ? derive(props.chip.tool, (t) => t !== undefined) : new State(false);
  const activity = props.activity;
  const activityItems = itemsOf(activity?.items);
  const activityNarrow = activity?.narrow
    ? itemsOf(activity.narrow)
    : derive(activityItems, (list) => list.map(({ caption, captionWhole, ...icon }) => icon as ToolbarItem));
  const activityOn = activity ? activity.when : new State(false);
  const subject = props.subject;
  const subjectOn = subject?.on ?? new State(false);
  const subjectWidths = subject?.widths ?? new State<readonly number[]>([]);
  const model = new ToolbarLineModel({
    compact: props.stage.compact,
    ...(props.viewMenuBelow === undefined ? {} : { viewMenuBelow: props.viewMenuBelow }),
    ...(props.idleHideMs === undefined ? {} : { idleHideMs: props.idleHideMs }),
  });
  onCleanup(() => model.dispose());

  // The line once in the page: its theme's fonts measure its words (`measureText` at it)
  let lineEl: HTMLElement | undefined;
  const mounted = new State(false);

  // The tools in groups: a run of loose tools is a group of its own under the tools' name.
  const groups = derive(entries, (list) => {
    const out: LineToolGroup[] = [];
    let loose: ToolbarLineTool[] | undefined;
    for (const t of list) {
      if ('tools' in t) {
        out.push(t);
        loose = undefined;
      } else {
        if (!loose) out.push({ id: `\u0000${out.length}`, label: labels.tools, tools: (loose = []) });
        loose.push(t);
      }
    }
    return out.filter((g) => g.tools.length > 0);
  });
  const tools = derive(groups, (gs) => gs.flatMap((g) => g.tools));

  // The items in the line's order, written to the model as they change (a layout write); the widths the fit cannot be
  // told are measured here once (`measureText`), never read from the page
  const plan = derive(
    [groups, activityOn, activityItems, activityNarrow, subjectOn, subjectWidths, options, view, extraRows, mounted],
    (gs, aOn, aItems, aNarrow, sOn, sWidths, opts, viewItems, rows): LinePlan => {
      const s = LineSizes;
      // a layout write: its theme's fonts read again (a theme switch), once
      const at = lineEl;
      forgetFonts(at);
      const items: LineItem[] = [];
      const starts = { tools: -1, activity: -1, subject: -1, fields: 0, view: 0 };
      const count = gs.reduce((c, g) => c + g.tools.length, 0);
      if (count > 0) {
        starts.tools = items.length;
        const width = count * s.button + (gs.length - 1) * s.separator;
        const priority = props.toolsPriority ?? LinePriority.tools;
        items.push({ segment: 'tools', priority, forms: ToolForms, widths: [width, 0] });
      }
      if (activity && aOn) {
        starts.activity = items.length;
        const full = aItems.reduce((w, it) => w + lineButtonWidth(captionOf(it), at), 0);
        items.push({
          segment: 'activity',
          priority: activity.priority ?? LinePriority.activity,
          forms: ActivityForms,
          widths: [full, aNarrow.length * s.button],
          keep: activity.keep !== false,
        });
      }
      if (subject && sOn) {
        starts.subject = items.length;
        const { priority, keep } = subject;
        items.push({ segment: 'subject', priority, forms: SubjectForms, widths: sWidths, keep });
      }
      starts.fields = items.length;
      for (const o of opts) {
        const forms = o.forms ?? FieldForms;
        const priority = o.priority ?? LinePriority.option;
        items.push({ segment: 'option', priority, forms, widths: forms.map((f) => (f === 'menu' ? 0 : o.width)) });
      }
      starts.view = items.length;
      for (const v of viewItems) {
        const forms = v.forms ?? ViewForms;
        const full = lineButtonWidth(captionOf(v), at);
        const widths = forms.map((f) => (f === 'menu' ? 0 : f === 'full' ? full : s.button));
        // without a priority of its own, `viewMenuBelow` sends it to the View menu, as the line was built
        const own = v.priority;
        items.push({ segment: 'view', priority: own ?? LinePriority.view, forms, widths, byWidth: own === undefined });
      }
      if (rows.length > 0)
        items.push({ segment: 'view', priority: LinePriority.view, forms: MenuOnly, widths: [0], byWidth: true });
      return { items, ...starts };
    },
  );
  effect(plan, (p) => model.setItems(p.items));
  if (props.width) bind(props.width, (w) => model.setFree(w));
  const layout = model.layout;
  const fit = derive(layout, (l) => l.fit);
  const compactKept = derive(layout, (l) => l.fit === 'compact');

  // Which parts show (one set a fit, compared by its members: a resize within a fit writes nothing)
  const shown = derive(
    [layout, plan, active],
    (l, p, a): ReadonlySet<FitPart> => {
      const parts = new Set<FitPart>();
      const one = l.fit === 'one-menu';
      const compact = l.fit === 'compact';
      if (one) parts.add('one');
      else if (!compact || a !== undefined) parts.add('tools');
      let buttons = false;
      let menu = compact;
      for (let i = p.view; i < p.items.length; i++) {
        if (onLine(l, p, i)) buttons = true;
        else menu = true;
      }
      // a view item that outlasts the tools stays on the line beside the one menu
      if (buttons && !compact) parts.add('view-buttons');
      if (menu && !one) parts.add('view-menu');
      const activityForm = formOf(l, p, p.activity);
      if (activityForm) parts.add(activityForm === 'full' ? 'activity-full' : 'activity-narrow');
      const subjectForm = formOf(l, p, p.subject);
      if (subjectForm) parts.add(subjectForm === 'icon' ? 'subject-icon' : 'subject-full');
      if (!compact && (!one || l.shown > 0)) parts.add('fields');
      if (subjectForm || (parts.has('fields') && p.view > p.fields)) parts.add('options');
      return parts;
    },
    (a, b) => a.size === b.size && [...a].every((x) => b.has(x)),
  );

  const toolItem = (t: ToolbarLineTool): ToolbarItem => ({
    id: t.id,
    icon: t.icon,
    title: t.title,
    pressed: derive(active, (a) => a === t.id),
    ...(t.refused === undefined
      ? {}
      : { disabled: isState(t.refused) ? derive(t.refused, (r) => r ?? false) : t.refused }),
    // compact keeps the active tool alone
    visible: derive([compactKept, active], (k, a) => !k || a === t.id),
    run: () => props.onTool?.(t.id),
  });
  const anything = derive(
    [tools, options, view, chipOn, activityOn, subjectOn, extraRows],
    (t, o, v, c, a, s, r) =>
      t.length > 0 || o.length > 0 || v.length > 0 || c || (!!activity && a) || s || r.length > 0,
  );

  // The menus' rows, built as a menu is about to open (the items' faces and states now), never while one is open.
  const refusedNow = (t: ToolbarLineTool) => (isState(t.refused) ? t.refused.value : t.refused);
  const toolRows = (): ToolbarMenuRow[] => {
    const gs = groups.value;
    return gs.flatMap((g) =>
      g.tools.map((t, i) => {
        const reason = refusedNow(t);
        return {
          id: t.id,
          label: t.title,
          icon: t.icon,
          group: `\u0000tools${g.id}`,
          // the groups are the menu's sections
          ...(gs.length > 1 && i === 0 ? { heading: g.label } : {}),
          choice: true,
          pressed: derive(active, (a) => a === t.id),
          ...(reason ? { disabled: reason } : {}),
          run: () => props.onTool?.(t.id),
        };
      }),
    );
  };
  const optionRows = (all: boolean): ToolbarMenuRow[] => {
    const l = layout.value;
    const p = plan.value;
    return options.value
      .filter((_, i) => all || !onLine(l, p, p.fields + i))
      .map((o) => ({ group: '\u0000options', ...o.row() }));
  };
  const viewRows = (anchor: () => HTMLElement, all: boolean): ToolbarMenuRow[] => {
    const l = layout.value;
    const p = plan.value;
    const rows: ToolbarMenuRow[] = [];
    view.value.forEach((item, i) => {
      const row = all || !onLine(l, p, p.view + i) ? toolRow(item, '\u0000view', anchor) : undefined;
      if (row) rows.push(row);
    });
    for (const r of extraRows.value) rows.push({ group: '\u0000view-rows', ...r });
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
    if (segment === 'options' && button.closest('[data-more]')) moreRows.set(optionRows(false));
    // compact: the rest of the line there too (the tools as a choice, the options)
    else if (segment === 'view')
      viewMenuRows.set(
        compactKept.value ? [...toolRows(), ...optionRows(true), ...viewRows(anchor, true)] : viewRows(anchor, false),
      );
    else if (segment === 'one') oneRows.set([...toolRows(), ...optionRows(false), ...viewRows(anchor, false)]);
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

  // The fits swap what shows, never rebuild it (stage §3.2): every part stays mounted, its `data-fit-part` saying where
  // it shows; a fit change hides and shows them in one write (`showFit`), so a focused button that stays is never
  // rebuilt under the focus, and one that goes hands the focus to what replaces it.
  const hide = (part: FitPart) => !shown.value.has(part);
  const part = (name: FitPart, cls: string, child: Child) => (
    <div class={cls} data-fit-part={name} hidden={hide(name)} inert={hide(name)}>
      {child}
    </div>
  );
  const more = derive([options, layout, plan, fit], (o, l, p, f) =>
    f === 'one-menu' || f === 'compact' ? 0 : o.filter((_, i) => !onLine(l, p, p.fields + i)).length,
  );
  const moreItem: ToolbarItem = {
    id: 'more',
    icon: 'ellipsis',
    title: labels.more(1),
    face: derive(more, (n) => ({ icon: 'ellipsis', title: labels.more(n) })),
    menu: moreRows,
  };
  // each view button shows while its item is on the line, its caption while in its full form
  // each view button shows while its item is on the line, its caption while in its full form (by its id: its index
  // follows it as others come and go)
  const viewBlocks = itemBlocks((item: ToolbarLineViewItem): ToolbarItem => {
    const form = derive([layout, plan, view], (l, p, v) => formOf(l, p, p.view + v.findIndex((x) => x.id === item.id)));
    const caption = item.caption;
    return {
      ...item,
      visible: derive([form, stateOr(item.visible, true)], (f, v) => v && f !== 'menu'),
      ...(caption === undefined
        ? {}
        : { caption: derive([form, stateOr(caption, '')], (f, c) => (f === 'full' ? c : '')) }),
    };
  });
  const toolBlocks = itemBlocks(toolItem);
  const activityToolbar = (items: ReadonlyState<readonly ToolbarItem[]>) => (
    <Toolbar
      groups={derive(
        items,
        itemBlocks((item: ToolbarItem) => item),
      )}
      grouping="separators"
      elevated
      aria-label={activity?.label ?? labels.activity}
    />
  );
  const segments = [
    <Show when={derive(tools, (t) => t.length > 0)}>
      {() => (
        <div
          class={classes.segment}
          data-line-segment="tools"
          data-fit-part="tools"
          hidden={hide('tools')}
          inert={hide('tools')}
        >
          <Toolbar
            groups={derive(groups, (gs) => gs.flatMap((g) => toolBlocks(g.tools, g.label)))}
            grouping="separators"
            elevated
            aria-label={labels.tools}
          />
        </div>
      )}
    </Show>,
    activity ? (
      <Show when={activityOn}>
        {() => {
          const seg = (
            <div class={classes.segment} data-line-segment="activity">
              {part('activity-full', classes.viewPart, activityToolbar(activityItems))}
              {part('activity-narrow', classes.viewPart, activityToolbar(activityNarrow))}
            </div>
          ) as HTMLElement;
          return seg;
        }}
      </Show>
    ) : null,
    <Show when={derive([options, subjectOn], (o, s) => o.length > 0 || s)}>
      {() => (
        <div
          class={`${classes.segment} ${classes.options}`}
          data-line-segment="options"
          data-fit-part="options"
          // the subject stretches over the room the other items leave
          data-stretch={derive(subjectOn, (s) => (s ? '' : undefined))}
          hidden={hide('options')}
          inert={hide('options')}
          role="group"
          aria-label={labels.options}
        >
          {subject ? (
            <Show when={subjectOn}>
              {() => {
                const parts = [
                  <div
                    class={classes.subject}
                    data-fit-part="subject-full"
                    hidden={hide('subject-full')}
                    inert={hide('subject-full')}
                    style={{ minWidth: derive(subjectWidths, (w) => `${w[1] ?? 0}px`) }}
                  >
                    {subject.full()}
                  </div>,
                  part('subject-icon', classes.more, subject.icon()),
                ] as HTMLElement[];
                return parts;
              }}
            </Show>
          ) : null}
          {part('fields', classes.fields, [
            <For
              each={derive([options, layout, plan], (o, l, p) => o.filter((_, i) => onLine(l, p, p.fields + i)))}
              by={(o) => o.id}
            >
              {(o) => (
                <span class={classes.field} data-field={o.id} style={{ width: `${o.width}px` }}>
                  {o.view()}
                </span>
              )}
            </For>,
            // kept mounted while the count changes (its name follows it): the focus on it stays
            <div class={classes.more} data-more="" hidden={derive(more, (n) => n <= 0)}>
              <Toolbar groups={[{ id: 'more', items: [moreItem] }]} aria-label={labels.options} />
            </div>,
          ])}
        </div>
      )}
    </Show>,
    // compact keeps the rest of the line in the View menu: drawn then with no view of its own
    <Show
      when={derive(
        [view, extraRows, compactKept, tools, options],
        (v, r, k, t, o) => v.length > 0 || r.length > 0 || (k && (t.length > 0 || o.length > 0)),
      )}
    >
      {() => (
        <div class={`${classes.segment} ${classes.view}`} data-line-segment="view">
          {part(
            'view-buttons',
            classes.viewPart,
            <Toolbar
              groups={derive(view, (items) => viewBlocks(items, labels.view))}
              grouping="separators"
              elevated
              aria-label={labels.view}
            />,
          )}
          {part(
            'view-menu',
            classes.viewPart,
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
            />,
          )}
        </div>
      )}
    </Show>,
    <div class={classes.segment} data-line-segment="one" data-fit-part="one" hidden={hide('one')} inert={hide('one')}>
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
        lineEl = line;
        mounted.set(true);
        onCleanup(() => {
          lineEl = undefined;
          mounted.set(false);
        });
        effect(plan, keepFocus(line));
        // the parts drawn as they were built (their `hidden` above), then each fit in one write
        let first = true;
        bind(fit, (f) => setAttr(line, 'data-fit', f));
        bind(shown, (s) => {
          if (first) first = false;
          else showFit(line, s);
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
