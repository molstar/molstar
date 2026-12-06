/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, isState, KeyedSelector, type ReadonlyState, type State } from '@molstar/core/reactive';
import {
  activeElement,
  type Child,
  frame,
  isInside,
  type MaybeReactive,
  observeResize,
  on,
  Show,
  setAttr,
  setText,
  toStream,
  uniqueId,
  watch,
} from '../../dom/index.js';
import { ListSelection, type SelectionPort } from '../../selection/list-selection.js';
import { held, state } from '../../state.js';
import { Icon } from '../icon/icon.js';
import { dismissable, ownsEscape, refocusFrom } from '../popover/dismiss.js';
import { ScrollArea } from '../scroll-area/scroll-area.js';
import { TextInput } from '../text-input/text-input.js';
import { classes } from './_generated/select.module.css.js';

/** An option: its value, its label, and the group it is listed under (Mol*'s option categories), if any. */
export type SelectOption = readonly [value: string, label: string, group?: string];

export interface SelectProps {
  options: readonly SelectOption[];
  value?: MaybeReactive<string>;
  onChange?(value: string): void;
  /** As `Button`'s sizes: `md` (default) a row's height (24px), on its own; `sm` a control (20px), in a form row. */
  size?: 'sm' | 'md';
  class?: string;
  /** Tooltip (`data-tip`); the accessible name when there is no `aria-label`. */
  title?: string;
  'aria-label'?: string;
  /**
   * Options that cannot be picked now, each with why: listed greyed with the reason under the label (its description
   * and tooltip), not picked by a press, skipped by the arrows (never focused: the reason is read with the list).
   */
  disabled?: MaybeReactive<Readonly<Record<string, string>> | undefined>;
  /**
   * Where the options open. `true` (default): over the field, the current option on the field's text, in the top layer:
   * the layout never moves. `false`: inline, under the field, pushing what follows down (a list meant to stay in the
   * flow of a panel).
   */
  over?: boolean;
  /**
   * Where the focus goes when the list closes (a pick, Escape), in place of the button: the field a person types in
   * while the select is its second control (the command menu's input, commands §5.3). Default: the button.
   */
  refocus?: () => HTMLElement | null | undefined;
  /** A long list's search field's placeholder (the app's words; default `DefaultSelectLabels.search`). */
  search?: string;
}

/**
 * A choice: the button shows the current option; opened, the options list over it (the current one on the button's
 * text, marked), or inline under it (`over={false}`). Looks and works the same on every platform; arrows move, Enter
 * picks, Esc closes. A form composes its own (`SelectButton` + `OptionList` in a `Floating` with `placement="over"`).
 */
export function Select(props: SelectProps) {
  const open = state(false);
  const over = props.over ?? true;
  // Uncontrolled (a plain value, or none): its own state, written by a pick; a state or a stream is the caller's.
  const local =
    isState(props.value) || toStream(props.value as MaybeReactive<string>)
      ? undefined
      : state<string | undefined>(props.value as string | undefined);
  const value = local ?? held<string | undefined>(props.value, undefined);
  const label = derive(value, (v) => props.options.find((o) => o[0] === v)?.[1] ?? '');
  let anchor!: HTMLElement;
  const button = (
    <SelectButton
      label={label}
      open={open}
      size={props.size}
      title={props.title}
      aria-label={props['aria-label'] ?? props.title}
    />
  ) as HTMLElement;
  return (
    <span
      class={props.class ? `${classes.select} ${props.class}` : classes.select}
      ref={(el) => {
        anchor = el;
      }}
    >
      {button}
      <Show when={open}>
        {() => {
          const list = (
            <OptionList
              options={props.options}
              disabled={props.disabled}
              value={value}
              onPick={(v) => {
                open.set(false);
                local?.set(v);
                props.onChange?.(v);
              }}
              onClose={() => open.set(false)}
              anchor={button}
              {...(props.refocus ? { refocus: props.refocus } : {})}
              {...(props.search ? { search: props.search } : {})}
              floating={over}
              aria-label={props['aria-label'] ?? props.title}
            />
          );
          return over ? (
            <Floating anchor={anchor} placement="over">
              {list}
            </Floating>
          ) : (
            list
          );
        }}
      </Show>
    </span>
  );
}

/**
 * The closed choice: the current option's label and a chevron; toggles `open`. The label is a string or a state of one,
 * or a node the caller writes (a text node a form row's watch sets).
 */
export function SelectButton(props: {
  label: MaybeReactive<string> | Node;
  open: State<boolean>;
  size?: 'sm' | 'md';
  title?: string;
  'aria-label'?: string;
}) {
  const button = (
    <button
      type="button"
      class={classes.button}
      data-size={props.size ?? 'md'}
      aria-haspopup="listbox"
      aria-label={props['aria-label']}
      data-tip={props.title}
      onClick={() => props.open.set(!props.open.value)}
    >
      <span class={classes.label}>{props.label as Child}</span>
      <Icon name="chevron-down" class={classes.chevron} />
    </button>
  ) as HTMLButtonElement;
  watch([props.open], () => setAttr(button, 'aria-expanded', String(props.open.value)));
  return button;
}

/**
 * The options, inline: the current one marked; focused on open (the current option), arrows move (its rows are no Tab
 * stops), Enter or a click picks, Esc or Tab closes, and so does a press elsewhere (dismiss.ts); closed from the list
 * (a pick, a key), the focus goes back to its button. Options with a group are listed under it: each group a fold, the
 * current option's open, the others closed; options without one come first. A group's head is a small muted capital
 * label with a rule above it, its options indented under it, so a category never reads as an option. A long list
 * (`SearchFrom` options or more) has a search field on top: typing in the list goes to it, the matches (by label or
 * group) show with their groups open, ArrowDown moves into them, Enter picks the first.
 */
export function OptionList(props: {
  options: readonly SelectOption[];
  /** The current option (one picked); none with `selection`. */
  value?: ReadonlyState<string | undefined>;
  /** A press on an option, Enter: the list closes on it (one picked); none with `selection`. */
  onPick?(value: string): void;
  /**
   * A list of many (styles §10): the app's selection (its port); the options' members drawn and picked through the
   * grammar (selection §1, as a tree's rows: tree §1) over the options as shown (a search's matches, open groups; not
   * the unavailable), built here, where the shown options are known; the list staying open. `aria-multiselectable`; each member `aria-selected`, the selected fill only;
   * a press is `fromPointer` (Shift extends, Mod toggles, else a click), Mod+A `fromKey`. Escape closes the list and
   * keeps the selection: the list is a layer, and its dismissal comes first (keys K2, shell §4); the selection is the
   * app's (often the canvas's), never wiped from a popup.
   */
  selection?: SelectionPort<string>;
  onClose(): void;
  /** Floating over the page (a popover): the wheel stays in it. Inline (default), at its ends it scrolls the panel. */
  floating?: boolean;
  /** Options that cannot be picked now, each with why (`SelectProps.disabled`); a state follows while open. */
  disabled?: MaybeReactive<Readonly<Record<string, string>> | undefined>;
  /** The list's accessible name (a listbox has one): what the choice is, as its button's. */
  'aria-label'?: string;
  /**
   * Its button: a press on it is the button's (it toggles), the focus goes back to it on closing. Default: the anchor
   * of the `Floating` it is in.
   */
  anchor?: HTMLElement;
  /** Where the focus goes on closing, in place of its button (`SelectProps.refocus`). */
  refocus?: () => HTMLElement | null | undefined;
  /** A long list's search field's placeholder (`SelectProps.search`); its name adds the list's. */
  search?: string;
}) {
  // The grammar over the options as shown, in their order (selection §1: a range never takes a hidden row).
  const optionValues = new Map<Element, string>();
  const shownValues = () => {
    const out: string[] = [];
    for (const b of list.querySelectorAll<HTMLElement>('[role="option"]')) {
      if (b.closest('[hidden]') || b.getAttribute('aria-disabled') === 'true') continue;
      const v = optionValues.get(b);
      if (v !== undefined) out.push(v);
    }
    return out;
  };
  const many = props.selection ? new ListSelection({ port: props.selection, rows: shownValues }) : undefined;
  // The current value when opened (with many, the last member): its group starts open, its option takes the focus.
  const current = many ? lastOf(many.value.value) : props.value?.value;
  // The marked option: one selector over the value, so a change rewrites two options, not all.
  const selected = props.value && !many ? new KeyedSelector(props.value) : undefined;
  // Each option's button by its value (the render order is the loose options, then each group's).
  const buttons = new Map<string, HTMLButtonElement>();
  const anchor = () => props.anchor ?? floatingAnchor(list);
  // A pick from the list (the focus there): the focus goes back to the button, not to the page.
  const back = () => props.refocus?.() ?? anchor();
  const pick = (value: string) => {
    const at = back();
    props.onPick?.(value);
    refocusFrom(list, at);
  };
  // What the arrows move over: the options that can be picked and the group heads that show (not inside a closed
  // group). An unavailable option is skipped: its reason shows in its row, read with the list.
  // While searching, the matches only (the groups show open; their heads are no stops).
  const navigable = () =>
    [...list.querySelectorAll<HTMLElement>(Navigable)].filter(
      (b) => !b.closest('[hidden]') && !(query.value.trim() && b.hasAttribute('data-group-head')),
    );
  // Nothing to move to (every option unavailable): the list itself takes the focus, so Escape and Tab work and its
  // reasons are read.
  const focus = (i: number) => {
    const all = navigable();
    const at = all[Math.max(0, Math.min(all.length - 1, i))];
    if (at) return at.focus();
    const box = list.querySelector<HTMLElement>('[role="listbox"]') ?? list;
    box.tabIndex = -1;
    box.focus();
  };
  // The unavailable options, as they are now (a state: a reason that comes or goes while the list is open).
  const disabled = props.disabled === undefined ? undefined : held(props.disabled, undefined);
  // Set once the list is made: an option's first write runs while it is being made.
  let listMade = false;
  const option = ([value, label, groupName]: SelectOption) => {
    const parts = disabled && unavailable(value, label);
    const button = (
      <button
        type="button"
        role="option"
        tabIndex={-1}
        class={classes.option}
        // a press on an unavailable option leaves the focus where it was (the arrows go on from there): a mouse
        // down's default is the focus
        onMouseDown={(e: MouseEvent) => {
          if (button.getAttribute('aria-disabled') === 'true') e.preventDefault();
        }}
        onClick={(e: MouseEvent) => {
          if (button.getAttribute('aria-disabled') === 'true') return;
          if (many) many.fromPointer(e, value);
          else pick(value);
        }}
      >
        {parts ? parts.content : <span class={classes.optionLabel}>{label}</span>}
        <Icon name="check" class={classes.check} />
      </button>
    ) as HTMLButtonElement;
    parts?.bind(button);
    optionValues.set(button, value);
    if (many) {
      const members = many.value;
      watch([members], () => setAttr(button, 'aria-selected', String(members.value.has(value))));
    } else if (selected) {
      const on = selected.key(value);
      watch([on], () => setAttr(button, 'aria-selected', String(on.value)));
    }
    if (searchable)
      watch([query], () => (button.hidden = !matches(label, groupName, query.value.trim().toLowerCase())));
    buttons.set(value, button);
    return button;
  };
  // An option that may be unavailable: named by its label, described by its reason (shown under it, its tooltip), each
  // written as the reason changes; one that becomes unavailable while focused gives the focus on.
  const unavailable = (value: string, label: string) => {
    const id = uniqueId('msui-option');
    const reason = derive(disabled!, (d) => d?.[value]);
    const text = document.createTextNode('');
    const line = (
      <span class={classes.optionReason} id={`${id}-reason`}>
        {text}
      </span>
    ) as HTMLElement;
    const content = (
      <span class={classes.optionText}>
        <span class={classes.optionLabel} id={`${id}-label`}>
          {label}
        </span>
        {line}
      </span>
    ) as HTMLElement;
    const bind = (button: HTMLButtonElement) => {
      setAttr(button, 'aria-labelledby', `${id}-label`);
      watch([reason], () => {
        const r = reason.value;
        const was = button.getAttribute('aria-disabled') === 'true';
        setAttr(button, 'aria-disabled', r !== undefined ? 'true' : false);
        setAttr(button, 'aria-describedby', r !== undefined ? `${id}-reason` : false);
        setAttr(button, 'data-tip', r ?? false);
        line.hidden = r === undefined;
        setText(text, r ?? '');
        if (!was && r !== undefined && listMade && activeElement(list) === button) focus(0);
      });
    };
    return { content, bind };
  };
  // A long list's search (`SearchFrom`): the query, matched against the labels and the groups' names.
  const searchable = props.options.length >= SearchFrom;
  const query = state('');
  const matches = (label: string, group: string | undefined, q: string) =>
    !q || label.toLowerCase().includes(q) || (!!group && group.toLowerCase().includes(q));
  const groups = new Map<string, SelectOption[]>();
  const loose: SelectOption[] = [];
  for (const o of props.options) {
    if (!o[2]) loose.push(o);
    else if (groups.has(o[2])) groups.get(o[2])!.push(o);
    else groups.set(o[2], [o]);
  }
  // The groups' folds: a member's run (`data-block`) follows them.
  const folds: ReadonlyState<boolean>[] = [];
  const group = (name: string, options: readonly SelectOption[]) => {
    const open = state(options.some((o) => o[0] === current));
    folds.push(open);
    const head = (
      <button
        type="button"
        tabIndex={-1}
        class={classes.groupHead}
        data-group-head=""
        onClick={() => open.set(!open.value)}
      >
        <span>{name}</span>
        <Icon name="chevron-down" class={classes.groupChevron} />
      </button>
    ) as HTMLButtonElement;
    const body = (<div class={classes.groupBody}>{options.map(option)}</div>) as HTMLElement;
    const el = (
      <div class={classes.group} role="group" aria-label={name}>
        {head}
        {body}
      </div>
    ) as HTMLElement;
    // While searching: a group with a match shows open (its fold as it was once the query is gone), one without is out.
    watch([open, query], () => {
      const q = query.value.trim().toLowerCase();
      const any = !q || options.some((o) => matches(o[1], name, q));
      el.hidden = !any;
      const shown = q ? any : open.value;
      setAttr(head, 'aria-expanded', String(shown));
      body.hidden = !shown;
    });
    return el;
  };
  const field = searchable
    ? ((
        <TextInput
          search
          value={query}
          onInput={(v) => query.set(v)}
          // Enter in the field picks the first match; in a list of many it toggles it (Mod's), never replacing the
          // selection with it
          onSubmit={() => {
            const first = navigable().find((b) => b.getAttribute('role') === 'option');
            if (!first) return;
            const value = optionValues.get(first);
            if (many && value !== undefined) many.toggle(value);
            else first.click();
          }}
          placeholder={props.search ?? DefaultSelectLabels.search}
          aria-label={[props.search ?? DefaultSelectLabels.search, props['aria-label']].filter(Boolean).join(' ')}
        />
      ) as HTMLInputElement)
    : undefined;
  const scroller = (
    <ScrollArea
      class={field ? classes.listScroll : classes.list}
      contentClass={classes.listContent}
      chain={!props.floating}
      role="listbox"
      aria-label={props['aria-label']}
      aria-multiselectable={many ? 'true' : undefined}
    >
      {loose.map(option)}
      {[...groups].map(([name, options]) => group(name, options))}
    </ScrollArea>
  ) as HTMLElement;
  // A long list: its search on top, outside the listbox (a listbox holds options), kept while the options scroll.
  const list = field
    ? ((
        <div class={`${classes.list} ${classes.withSearch}`}>
          <div class={classes.search}>{field}</div>
          {scroller}
        </div>
      ) as HTMLElement)
    : scroller;
  if (many) {
    // Each member's place in its run of members as shown (`data-block`): the options and the heads that show, in order;
    // a head, a closed group or a search's misses break a run (written after the folds and the search hid theirs)
    const members = many.value;
    watch([members, query, ...folds], () => {
      const shown = [...list.querySelectorAll<HTMLElement>('[role="option"], [data-group-head]')].filter(
        (el) => !el.hidden && !el.closest('[hidden]'),
      );
      const isMember = (el: HTMLElement | undefined) => {
        const v = el && optionValues.get(el);
        return v !== undefined && members.value.has(v);
      };
      for (let i = 0; i < shown.length; i++) {
        const el = shown[i];
        if (!optionValues.has(el)) continue;
        const up = isMember(el) && isMember(shown[i - 1]);
        const down = isMember(el) && isMember(shown[i + 1]);
        setAttr(el, 'data-block', up && down ? 'middle' : up ? 'last' : down ? 'first' : false);
      }
    });
  }
  on<KeyboardEvent>(list, 'keydown', (e) => {
    if (many?.fromKey(e)) {
      e.preventDefault();
      e.stopPropagation();
      return;
    }
    const all = navigable();
    const at = activeElement(list) as HTMLElement;
    const i = all.indexOf(at);
    if (field && at === field) {
      // from the search: ArrowDown into the matches, the field's own keys otherwise
      if (e.key !== 'ArrowDown') return;
    } else if (field && e.key.length === 1 && e.key !== ' ' && !e.ctrlKey && !e.metaKey && !e.altKey) {
      // a printable key in the list types into its search (the focus moves first: the key lands in the field)
      field.focus();
      return;
    }
    if (e.key === 'ArrowDown') focus(i + 1);
    else if (e.key === 'ArrowUp' && i === 0 && field) field.focus();
    else if (e.key === 'ArrowUp') focus(i - 1);
    else if (e.key === 'Home') focus(0);
    else if (e.key === 'End') focus(all.length - 1);
    else return;
    e.preventDefault();
    e.stopPropagation();
  });
  listMade = true;
  // Focus the current option once placed (else the first that shows); close on a press outside the list (its scrollbar
  // too) and its button, on Escape and Tab.
  queueMicrotask(() => {
    const at = current === undefined ? undefined : buttons.get(current);
    if (at && !at.closest('[hidden]') && !at.matches('[aria-disabled="true"]')) at.focus();
    else focus(0);
  });
  dismissable({
    layer: () => list,
    anchor: () => anchor(),
    tab: true,
    close: () => props.onClose(),
    refocus: () => back(),
    // With a field to give the focus back to, an Escape from that field is the list's first (a select as a typed
    // field's second control: the list closes, the field's own surface stays open, commands §5.3); elsewhere the
    // shared rule (dismiss.ts, `ownsEscape`)
    ...(props.refocus
      ? {
          ownsKey: (e: KeyboardEvent) => {
            const field = props.refocus?.();
            return (!!field && isInside(e, field)) || ownsEscape(e, anchor());
          },
        }
      : {}),
  });
  return list;
}

/** The last member of a selection (the last added), if any. */
function lastOf<K>(keys: ReadonlySet<K>): K | undefined {
  let last: K | undefined;
  for (const k of keys) last = k;
  return last;
}

/** The select's words (the app's): a long list's search field (`SelectProps.search` takes another). */
export const DefaultSelectLabels = { search: 'Search' } as const;

/** A list this long or longer has a search field on top (a long list searchable). */
export const SearchFrom = 12;

/** What a list's arrows move over: the options that can be picked, the group heads. */
const Navigable = '[role="option"]:not([aria-disabled="true"]), [data-group-head]';

/**
 * A menu in a popover from its button (a row's ⋯): raised, as a select's floating options; Escape or Tab in it (the
 * focus back on the button) or a press outside it and its button closes it; the focus goes to its first enabled entry
 * once it shows.
 */
export function MenuPopover(props: {
  anchor: HTMLElement;
  onClose(refocus?: boolean): void;
  children: Child;
  'aria-label'?: string;
}) {
  let menu: HTMLElement | undefined;
  // Its Escape (in it, on its button, the focus lost), not any on the page; Tab leaves it closed (dismiss.ts).
  dismissable({
    layer: () => menu,
    anchor: props.anchor,
    tab: true,
    close: (reason) => (reason === 'outside' ? props.onClose() : props.onClose(true)),
  });
  return (
    <Floating anchor={props.anchor} align="end">
      <div
        class={classes.menuPopover}
        role="menu"
        aria-label={props['aria-label']}
        ref={(el: HTMLElement) => {
          menu = el;
          // Into it once it shows (the popover opens on the next microtask).
          frame(() => el.querySelector<HTMLElement>('button:not(:disabled)')?.focus());
        }}
      >
        {props.children}
      </div>
    </Floating>
  );
}

/**
 * What floats over the layout in the top layer (a manual popover), so no panel's clipping or fade cuts it, at least as
 * wide as its anchor; it follows the anchor as things scroll or resize. `below` (default): under the anchor (above it
 * when there is no room below). `over`: a select's options over their field, the current option (`aria-selected`)
 * centered on the anchor so its text lies on the field's (the option rows write at the control inset, as the field);
 * set once, when it opens: it then keeps that place by the anchor (a fold opened in it grows it downward). `above`:
 * over the anchor (under it when there is no room above). `left`, `right`: beside the anchor (a toolbar's menu, a
 * submenu), flipped to the other side where it would leave the window; not widened to the anchor.
 */
export function Floating(props: {
  anchor: HTMLElement;
  children: Child;
  /**
   * Its edge that lines up with the anchor's: `start` (left, or top beside it; the default) or `end` (a menu from a
   * button at the right).
   */
  align?: 'start' | 'end';
  placement?: 'below' | 'over' | 'above' | 'left' | 'right';
  /** Its distance from the anchor, px (default 2): `below`, `above`, `left`, `right`. */
  gap?: number;
  /**
   * How far its aligned edge lies past the anchor's, outward, px (default 0): a menu whose rows' icons line up with
   * the button's (the menu's padding).
   */
  shift?: number;
  /**
   * The column it belongs to (`below`, `above`): it takes the column's left edge and width instead of lining up with
   * the anchor, so a panel opened from a header covers its panel and nothing past it.
   */
  column?: HTMLElement;
}) {
  const placement = props.placement ?? 'below';
  const beside = placement === 'left' || placement === 'right';
  const gap = props.gap ?? 2;
  const shift = props.shift ?? 0;
  const el = (
    <div
      class={classes.floating}
      attr:popover="manual"
      data-placement={placement}
      data-column={props.column ? '' : undefined}
    >
      {props.children}
    </div>
  ) as HTMLElement;
  anchors.set(el, props.anchor);
  // At least as wide as the anchor, as wide as its options need: written only when the anchor's width changes, so a
  // scroll or resize reads the layout once and then writes (no layout forced after a write).
  let minWidth = -1;
  let columnWidth = -1;
  // `over`: its top from the anchor's, measured once on opening.
  let overOffset: number | undefined;
  const place = () => {
    const r = props.anchor.getBoundingClientRect();
    const column = !beside && props.column?.isConnected ? props.column.getBoundingClientRect() : undefined;
    if (column && column.width !== columnWidth) {
      columnWidth = column.width;
      el.style.width = `${column.width}px`;
    } else if (!column && !beside && r.width !== minWidth) {
      minWidth = r.width;
      el.style.minWidth = `${r.width}px`;
    }
    const h = el.offsetHeight;
    const w = el.offsetWidth;
    let top: number;
    let left: number;
    let side = 'over';
    if (beside) {
      // Its side, or the other where it would leave the window and the other has more room.
      const right = window.innerWidth - r.right;
      const onRight = placement === 'right' ? right >= w + 8 || right >= r.left : !(r.left >= w + 8 || r.left >= right);
      left = onRight ? r.right + gap : r.left - gap - w;
      side = onRight ? 'right' : 'left';
      top = props.align === 'end' ? r.bottom - h + shift : r.top - shift;
    } else {
      if (placement === 'over') {
        if (overOffset === undefined) overOffset = measureOver(el, r);
        top = r.top + overOffset;
      } else {
        const below = window.innerHeight - r.bottom;
        const fitsBelow = below >= h + 8 || below >= r.top;
        const fitsAbove = r.top >= h + 8 || r.top >= below;
        const under = placement === 'above' ? !fitsAbove : fitsBelow;
        top = under ? r.bottom + gap : r.top - h - gap;
        side = under ? 'below' : 'above';
      }
      left = column ? column.left : props.align === 'end' ? r.right - w + shift : r.left - shift;
    }
    // The side it took (a flip counts), for its entrance (styles §7.1); written when it changes.
    if (el.dataset.side !== side) el.dataset.side = side;
    // Its anchor scrolled out of the window (a long page): hidden until the anchor is back, never kept on screen
    // without it (the clamp below would pin it to the window's edge, over unrelated content).
    // A box with no layout (an anchor not laid out, jsdom) says nothing about where it is.
    const away =
      (r.width > 0 || r.height > 0) &&
      (r.bottom <= 0 || r.top >= window.innerHeight || r.right <= 0 || r.left >= window.innerWidth);
    if (el.hidden !== away) el.hidden = away;
    // Kept on screen: one that grew past the bottom (a submenu opened in place) moves up, over its anchor if it must.
    el.style.left = `${Math.max(8, Math.min(left, window.innerWidth - 8 - w))}px`;
    el.style.top = `${Math.max(4, Math.min(top, window.innerHeight - 8 - h))}px`;
  };
  // A scroll of its own list does not move the anchor (the listener captures every element's scroll).
  const onScroll = (e: Event) => {
    if (!isInside(e, el)) place();
  };
  queueMicrotask(() => {
    if (!el.isConnected) return;
    el.showPopover?.();
    place();
    // The list focused its current option while still hidden (that does nothing): now that it shows, again.
    (
      el.querySelector<HTMLElement>('[aria-selected="true"]:not([aria-disabled="true"])') ??
      el.querySelector<HTMLElement>(Navigable) ??
      el.querySelector<HTMLElement>('[role="listbox"][tabindex]')
    )?.focus({ preventScroll: true });
  });
  on(window, 'scroll', onScroll, { capture: true });
  on(window, 'resize', place);
  // Its content grew or shrank (a menu's entry opened its sub-entries), or its anchor or column did (a panel resized: it
  // is never wider than its column): placed again, after that layout.
  const resized = observeResize(el, () => {
    if (el.isConnected) place();
  });
  resized?.observe(props.anchor);
  if (props.column) resized?.observe(props.column);
  return el;
}

/** Each floating layer's anchor. */
const anchors = new WeakMap<Element, HTMLElement>();

/** The anchor of the `Floating` that `el` is in, if any. */
export function floatingAnchor(el: Element): HTMLElement | undefined {
  const layer = el.closest('[popover]');
  return layer ? anchors.get(layer) : undefined;
}

/**
 * Where an `over` list goes, from its anchor's top: the current option (else the first) scrolled to the middle of its
 * list, then centered on the anchor. Read once, on opening (the layout of a list just shown).
 */
function measureOver(el: HTMLElement, anchor: DOMRect): number {
  const option =
    el.querySelector<HTMLElement>('[aria-selected="true"]') ?? el.querySelector<HTMLElement>('[role=option]');
  if (!option) return anchor.height + 2;
  // Its scrolling viewport (a long list): the option in its middle, as far as the list scrolls.
  let viewport: HTMLElement | undefined;
  for (let p = option.parentElement; p && p !== el; p = p.parentElement) {
    if (p.scrollHeight > p.clientHeight + 1) {
      viewport = p;
      const vr = p.getBoundingClientRect();
      const or = option.getBoundingClientRect();
      p.scrollTop += or.top - vr.top - (vr.height - or.height) / 2;
      break;
    }
  }
  const o = option.getBoundingClientRect();
  const r = el.getBoundingClientRect();
  let offset = anchor.height / 2 - (o.top - r.top + o.height / 2);
  // Past the window's edge: the list scrolls instead, as far as it can, so the option stays on the field (`place`
  // keeps it on screen, and what the scroll could not take moves it off the field).
  if (viewport) {
    const top = anchor.top + offset;
    const excess = top < 4 ? top - 4 : Math.max(0, top + r.height - (window.innerHeight - 8));
    if (excess !== 0) {
      const before = viewport.scrollTop;
      viewport.scrollTop = before - excess;
      offset += viewport.scrollTop - before;
    }
  }
  return offset;
}
