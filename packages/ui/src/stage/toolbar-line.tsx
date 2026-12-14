/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, isState, type ReadonlyState, State } from '@molstar/core/reactive';
import { Toolbar, type ToolbarItem, type ToolbarMenuRow, withOwnAction } from '../components/toolbar/toolbar.js';
import { bind, type Child, effect, For, observeResize, on, onCleanup, Show, setAttr, watch } from '../dom/index.js';
import { itemsOf } from '../contribution-list.js';
import { forgetFonts } from '../styles/measure.js';
import { classes } from './_generated/toolbar-line.module.css.js';
import { ToolChip, type ToolChipProps } from './stage.js';
import { toolRow } from './toolbar.js';
import { type LineItem, LinePriority, LineSizes, ToolbarLineModel } from './toolbar-line-model.js';
import {
  ActivityForms,
  captionOf,
  FieldForms,
  type FitPart,
  formOf,
  idleHide,
  itemBlocks,
  keepFocus,
  type LinePlan,
  lineButtonWidth,
  MenuOnly,
  OneMenuIcon,
  onLine,
  SubjectForms,
  showFit,
  stateOr,
  ToolForms,
  ViewForms,
} from './toolbar-line-parts.js';
import { subjectPart } from './toolbar-line-subject.js';
import {
  DefaultToolbarLineLabels,
  type LineToolGroup,
  type ToolbarLineProps,
  type ToolbarLineTool,
  type ToolbarLineViewItem,
} from './toolbar-line-types.js';

export { lineButtonWidth } from './toolbar-line-parts.js';
export { type LineSubject, type LineSubjectEmpty, LineSubjectMinWidth } from './toolbar-line-subject.js';
export {
  DefaultToolbarLineLabels,
  type LineActivity,
  type LineToolGroup,
  type ToolbarLineLabels,
  type ToolbarLineOption,
  type ToolbarLineProps,
  type ToolbarLineTool,
  type ToolbarLineViewItem,
} from './toolbar-line-types.js';

/** The plan before the line is in the page: no items (nothing measured). */
const NoPlan: LinePlan = Object.freeze({ items: [], tools: -1, activity: -1, subject: -1, fields: 0, view: 0 });

// The toolbar line (stage §3.2): one line over the content, in the stage's `toolbar` slot. Its segments in one order:
// the tools (a toggle group, in groups), the activity, the options (the subject first), the chip, the view; an empty
// segment is not drawn, and nothing is drawn while the app gives no items. Its items yield by priority (`lineFit`).

/**
 * The toolbar line (stage §3.2), for a stage's `toolbar` slot: the tools (in groups), the activity, the options (the
 * subject first), the chip and the view, in that order, each a raised segment 36 px high; an empty segment is not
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
  // The line once in the page (told by the flush after it is drawn, before the first paint): its theme's fonts measure
  // its words and its subject's (`measureText` at it); nothing is measured before
  const attached = new State<HTMLElement | undefined>(undefined);
  // the subject's part made here from its prop (its widths measured at the line as its words change)
  const subject = props.subject ? subjectPart(props.subject, attached) : undefined;
  const subjectOn = subject?.on ?? new State(false);
  const subjectSelected = subject?.selected ?? new State(false);
  const subjectWidths = subject?.widths ?? new State<readonly number[]>([]);
  const model = new ToolbarLineModel({
    compact: props.stage.compact,
    ...(props.viewMenuBelow === undefined ? {} : { viewMenuBelow: props.viewMenuBelow }),
    ...(props.idleHideMs === undefined ? {} : { idleHideMs: props.idleHideMs }),
  });
  onCleanup(() => model.dispose());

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

  // A tool's words change its width: the items' captions that are states, followed as the tools are
  const captions = new State(0);
  let followed: { unsubscribe(): void }[] = [];
  const unfollow = () => {
    for (const s of followed) s.unsubscribe();
    followed = [];
  };
  effect(tools, (list) => {
    unfollow();
    for (const t of list)
      if (isState(t.caption)) followed.push(t.caption.subscribe(() => captions.set(captions.value + 1)));
  });
  onCleanup(unfollow);

  // The items in the line's order, written to the model as they change (a layout write); the widths the fit cannot be
  // told are measured here once (`measureText`), never read from the page
  const plan = derive(
    [
      groups,
      activityOn,
      activityItems,
      activityNarrow,
      subjectOn,
      subjectWidths,
      options,
      view,
      extraRows,
      attached,
      captions,
    ],
    (gs, aOn, aItems, aNarrow, sOn, sWidths, opts, viewItems, rows, at): LinePlan => {
      // before the line is in the page, its theme is not known: nothing measured, nothing fitted
      if (!at) return NoPlan;
      const s = LineSizes;
      // a layout write: its theme's fonts read again (a theme switch), once
      forgetFonts(at);
      const items: LineItem[] = [];
      const starts = { tools: -1, activity: -1, subject: -1, fields: 0, view: 0 };
      const count = gs.reduce((c, g) => c + g.tools.length, 0);
      if (count > 0) {
        starts.tools = items.length;
        const buttons = gs.reduce((w, g) => g.tools.reduce((v, t) => v + lineButtonWidth(captionOf(t), at), w), 0);
        const width = buttons + (gs.length - 1) * s.separator;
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
    ...(t.face ? { face: t.face } : {}),
    ...(t.menu ? { menu: t.menu } : {}),
    ...(t.badge ? { badge: t.badge } : {}),
    ...(t.caption ? { caption: t.caption } : {}),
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
  const toolRows = (anchor: () => HTMLElement): ToolbarMenuRow[] => {
    const gs = groups.value;
    return gs.flatMap((g) =>
      g.tools.map((t, i) => {
        const reason = refusedNow(t);
        const face = t.face?.value ?? t;
        const pressed = derive(active, (a) => a === t.id);
        const run = () => props.onTool?.(t.id);
        // its menu is its submenu, led by the tool itself
        const menu = isState(t.menu) ? t.menu.value : t.menu;
        const own: ToolbarItem = { id: t.id, icon: face.icon, title: face.title, pressed, run };
        const items = menu?.length
          ? withOwnAction(own, menu, anchor).map((r) => (r.id === `${t.id}:run` ? { ...r, choice: true } : r))
          : undefined;
        return {
          id: t.id,
          label: face.title,
          icon: face.icon,
          group: `\u0000tools${g.id}`,
          // the groups are the menu's sections
          ...(gs.length > 1 && i === 0 ? { heading: g.label } : {}),
          choice: true,
          pressed,
          ...(reason ? { disabled: reason } : {}),
          ...(items ? { items } : {}),
          run,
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
        compactKept.value
          ? [...toolRows(anchor), ...optionRows(true), ...viewRows(anchor, true)]
          : viewRows(anchor, false),
      );
    else if (segment === 'one') oneRows.set([...toolRows(anchor), ...optionRows(false), ...viewRows(anchor, false)]);
  };

  const oneFace = derive([active, tools], (a, list) => {
    const t = list.find((x) => x.id === a);
    return { icon: t?.face?.value.icon ?? t?.icon ?? OneMenuIcon, title: labels.menu };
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
    // in the tools' place, as it holds them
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
          data-stretch={derive(subjectSelected, (s) => (s ? '' : undefined))}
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
                    style={{
                      minWidth: derive(subjectWidths, (w) => `${w[1] ?? 0}px`),
                      // the empty form is its declared width at most: no bare block past it
                      width: derive([subjectSelected, subjectWidths], (s, w) => (s ? 'auto' : `${w[0] ?? 0}px`)),
                    }}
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
    // after the options, whose place does not depend on it: a tool picked moves no tool under the pointer
    chipSegment(),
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
  ];

  return (
    <Show when={anything}>
      {() => {
        const line = (
          <div class={classes.line} data-msui-toolbar-line="">
            {segments}
          </div>
        ) as HTMLElement;
        // in the page: a watch renders now and once more in the flush its mark asks for (drawn into the page, it is in
        // it by then); a host that appends it later, its first resize (it gets a box then)
        const attach = () => {
          if (!attached.value && line.isConnected) attached.set(line);
        };
        const drawn = new State(false);
        watch([drawn], () => drawn.value && attach());
        drawn.set(true);
        onCleanup(() => attached.set(undefined));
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
        const own = !props.width;
        observeResize(line, (entries) => {
          attach();
          const r = own ? entries[entries.length - 1]?.contentRect : undefined;
          if (r && r.width > 0) model.setFree(r.width + 2 * LineSizes.edge);
        });
        return line;
      }}
    </Show>
  );
}
