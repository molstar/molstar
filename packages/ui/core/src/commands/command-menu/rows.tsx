/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The list's rows (commands §5.1): a group to open, a command (or one of its ways in), a prefix's item. Each is made
// once; a `watch` writes what changes while it shows (the highlight, a count, the query's marks).

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { CommandManager } from '../manager.js';
import { matchPositions } from '../../text/match.js';
import { type CommandMatch, rowTitle } from '../query.js';
import { followOn } from '../toggle.js';
import type { CommandArgs, CommandGroup, CommandMenuItem } from '../types.js';
import { onCleanup, setAttr, Show, type WatchSource, watch } from '../../dom/index.js';
import { type ActionNow, actionKeys, actionNow, isInert, readAction } from '../../components/action/action.js';
import { actionWorking } from '../../components/working/working.js';
import { writeCutText } from '../../components/cut-text/cut.js';
import { CutText } from '../../components/cut-text/cut-text.js';
import type { IconRef } from '../../components/icon/icon.js';
import { IconOnDemand as Icon } from '../../components/icon/icon-on-demand.js';
import { lucideCheck } from '../../components/icon/_generated/lucide/check.js';
import { lucideChevronRight } from '../../components/icon/_generated/lucide/chevron-right.js';
import { lucideListTree } from '../../components/icon/_generated/lucide/list-tree.js';
import { classes } from './_generated/command-menu.module.css.js';
import { formatChord } from '../../keys/keys.js';
import type { FindAnswer, FindSource } from './find.js';
import { Keys } from './footer.js';

export type Row =
  | { kind: 'caption'; label: string }
  | { kind: 'group'; group: CommandGroup; index: number }
  /** `index`: its place among the pickable rows. */
  | { kind: 'match'; match: CommandMatch<any>; tail?: string; index: number }
  | { kind: 'item'; item: CommandMenuItem; index: number }
  /** What find found, after the commands; `late`: its caption or a failure. */
  | { kind: 'found'; row: FoundRow; index: number }
  | { kind: 'late'; row: FoundRow };
export type Pickable = Exclude<Row, { kind: 'caption' | 'late' }>;
export const pickable = (r: Row): r is Pickable => r.kind !== 'caption' && r.kind !== 'late';

/** A row of what find's sources answered (commands §5.6). `index`: its place among those that can be picked. */
export type FoundRow =
  | { kind: 'caption'; key: string; title: string; says: string }
  | { kind: 'error'; key: string; text: string }
  /** `landed`: an answer to this query; else to the one before, until its source answers. */
  | { kind: 'answer'; key: string; answer: FindAnswer; source: FindSource<any>; landed: boolean; index: number }
  | { kind: 'all'; key: string; given: number; count: number; index: number };

/** A found row's identity: its group's key has no colon but the one between its parts (`find-mode.tsx`). */
export const foundKey = (r: FoundRow): string => `${r.kind}:${r.key}:${r.kind === 'answer' ? r.answer.id : ''}`;

/** A row's height (`--msui-row`), for the scroll height of the rows not rendered yet. */
export const RowPx = 24;

/** A row's identity, wherever it is in its list: what it shows. */
export function rowKey(r: Row): string {
  switch (r.kind) {
    case 'caption':
      return `caption:${r.label}`;
    case 'group':
      return `group:${r.group.id}`;
    case 'item':
      return `item:${r.item.id}:${itemNow(r.item).label}`;
    case 'match':
      return `match:${r.match.command.id}:${r.match.preset?.id ?? ''}:${r.tail ?? ''}`;
    case 'found':
    case 'late':
      return foundKey(r.row);
  }
}

/** A prefix's item as it is now. */
export const itemNow = (item: CommandMenuItem): ActionNow => actionNow(item, undefined)!;

/** The same row as before: its view shows the same (the query's marks are its own `watch`'s). */
export function sameRow(a: Row, b: Row): boolean {
  if (a.kind === 'caption' && b.kind === 'caption') return a.label === b.label;
  if (a.kind === 'late' && b.kind === 'late') return a.row === b.row;
  if (a.kind !== b.kind || !pickable(a) || !pickable(b) || a.index !== b.index) return false;
  if (a.kind === 'group') return a.group === (b as typeof a).group;
  if (a.kind === 'item') return a.item === (b as typeof a).item;
  if (a.kind === 'found') return a.row === (b as typeof a).row;
  const m = b as typeof a;
  return (
    a.match.command === m.match.command &&
    a.match.preset === m.match.preset &&
    a.match.blocked === m.match.blocked &&
    a.tail === m.tail
  );
}

/** What every option row is given: its id, whether it is the highlighted one, what it does. */
export interface OptionProps {
  id: string;
  /** Told only when it becomes or stops being the highlighted one (a move renders two rows, not all). */
  selected: ReadonlyState<boolean>;
  onPick(): void;
  onHover(): void;
}

/** The highlight as an option's render writes it: `aria-selected`, and into view when it becomes the highlighted one. */
export function writeSelected(el: HTMLElement, selected: boolean, was: boolean): boolean {
  setAttr(el, 'aria-selected', String(selected));
  if (selected && !was) queueMicrotask(() => el.scrollIntoView?.({ block: 'nearest' }));
  return selected;
}

export function GroupRow(props: OptionProps & { manager: CommandManager<any>; group: CommandGroup }) {
  const path = props.manager.groupPath(props.group.parent).map((g) => g.title);
  const el = (
    <div
      id={props.id}
      class={classes.row}
      role="option"
      onClick={() => props.onPick()}
      onPointerMove={() => props.onHover()}
    >
      <span class={classes.rowSlot}>
        <Icon name={props.group.icon ?? lucideListTree} />
      </span>
      <span class={classes.rowTitle}>{props.group.title}</span>
      <CutText text={path.join(' › ')} class={classes.rowMeta} />
      <span class={classes.rowEnd}>
        <Icon name={lucideChevronRight} />
      </span>
    </div>
  ) as HTMLElement;
  let was = false;
  watch([props.selected], () => {
    was = writeSelected(el, props.selected.value, was);
  });
  return el;
}

export function ItemRow(props: OptionProps & { item: CommandMenuItem }) {
  const { item } = props;
  const reader = readAction(item, undefined);
  const now = derive([...reader.sources], () => itemNow(item));
  const keys = actionKeys(now.value);
  // why it cannot run in place of its detail, as a command's row
  const meta = derive(now, (n) => n.reason ?? n.failed ?? item.detail ?? '');
  const slot = (
    <span class={classes.rowSlot}>
      <Show when={derive(now, (n) => n.icon)}>{(icon: IconRef) => <Icon name={icon} />}</Show>
    </span>
  ) as HTMLElement;
  const el = (
    <div
      id={props.id}
      class={classes.row}
      role="option"
      aria-disabled={derive(now, (n) => (isInert(n) ? 'true' : undefined))}
      aria-checked={derive(now, (n) => (n.on === undefined ? undefined : String(n.on)))}
      onClick={() => props.onPick()}
      onPointerMove={() => props.onHover()}
    >
      {slot}
      <span class={classes.rowTitle}>
        {derive(now, (n) => n.label)}
        <Show when={derive(now, (n) => !!n.on)}>
          {() => (
            <span class={classes.rowOn}>
              <Icon name={lucideCheck} />
            </span>
          )}
        </Show>
      </span>
      <CutText text={meta} class={classes.rowMeta} />
      {keys ? <span class={classes.rowEnd}>{keys.shown}</span> : <span />}
    </div>
  ) as HTMLElement;
  actionWorking(el, reader, { slot });
  let was = false;
  watch([props.selected], () => {
    was = writeSelected(el, props.selected.value, was);
  });
  return el;
}

/**
 * A command's row: icon, title with the query's letters marked (and the typed tail after a direct alias), the reason
 * it cannot run or its path or category (highlighted: how much it would do, its count), its key after the keymap. A
 * toggle that is on is checked (commands §2.6): the row follows it itself, while it is shown.
 */
export function CommandRow(
  props: OptionProps & {
    manager: CommandManager<any>;
    row: Extract<Row, { kind: 'match' }>;
    /** Its group path below the group being browsed, shown instead of the category when it has one. */
    path: readonly string[];
    /** Browsing (not searching): the captions say the categories, so a row without a deeper path shows nothing more. */
    inGroup?: boolean;
    query: ReadonlyState<string>;
    /** What the menu offers (commands §5.1): a toggle is on for them. */
    offered?: CommandArgs;
    /** Between its keys. */
    or: string;
  },
) {
  const { manager, query } = props;
  const { match, tail } = props.row;
  const c = match.command;
  const title = rowTitle(c, match.preset);
  // several keys per command: the first, "+N", every one in its title (commands §6.3)
  const chords = manager.shortcuts(c);
  const chord = chords[0];
  // A preset's picture and description over its command's (commands §5.1).
  const thumbnail = match.preset ? (match.preset.thumbnail ?? c.thumbnail) : c.thumbnail;
  const description = match.preset ? (match.preset.description ?? c.description) : c.description;
  const meta =
    match.blocked ?? (props.path.length ? props.path.join(' › ') : (description ?? (props.inGroup ? '' : c.category)));
  const given = match.preset ? { ...props.offered, ...match.preset.values } : props.offered;
  // what it says now, not what it said when the list was made: a row further down is drawn later
  const on = c.on ? new State(manager.on(c, given)) : undefined;
  if (on) {
    onCleanup(followOn(c, manager.context, given, (v) => on.set(v)));
  }
  const titleText = document.createElement('span');
  const metaText = (<CutText text={meta} class={classes.rowMeta} />) as HTMLElement;
  const el = (
    <div
      id={props.id}
      class={classes.row}
      role="option"
      aria-disabled={match.blocked ? 'true' : undefined}
      aria-checked={on && derive(on, (v) => (v === undefined ? undefined : String(v)))}
      aria-description={description}
      data-thumbnail={thumbnail ? '' : undefined}
      onClick={() => props.onPick()}
      onPointerMove={() => props.onHover()}
    >
      <span class={classes.rowSlot}>
        {thumbnail ? <img class={classes.rowThumb} src={thumbnail} alt="" /> : c.icon ? <Icon name={c.icon} /> : null}
      </span>
      <span class={classes.rowTitle}>
        {titleText}
        {tail ? <span class={classes.tail}>{tail}</span> : null}
        {on ? (
          <Show when={on}>
            {() => (
              <span class={classes.rowOn}>
                <Icon name={lucideCheck} />
              </span>
            )}
          </Show>
        ) : null}
      </span>
      {metaText}
      {chord ? (
        <Keys
          keys={chord}
          class={classes.rowEnd}
          more={chords.length - 1}
          title={chords.length > 1 ? chords.map((k) => formatChord(k)).join(` ${props.or} `) : undefined}
        />
      ) : (
        <span />
      )}
    </div>
  ) as HTMLElement;
  let was = false;
  const counted = !!c.count && !match.preset && !match.blocked;
  const sources: WatchSource[] = [props.selected];
  if (counted) sources.push(manager.browsing);
  watch(sources, () => {
    was = writeSelected(el, props.selected.value, was);
    if (counted) {
      const b = manager.browsing.value;
      writeCutText(metaText, (b?.id === c.id ? b.count : undefined) ?? meta);
    }
  });
  // The query's marks in their own watch: the query is a frame state, the highlight a key's.
  let marked: string | undefined;
  const mark = (q: string) => {
    if (q === marked) return;
    marked = q;
    writeMarks(titleText, title, q);
  };
  if (tail) mark('');
  else watch([query], () => mark(query.value));
  return el;
}

/** The text with the query's letters in `mark`s: a few text nodes, written whole. */
function writeMarks(el: HTMLElement, text: string, query: string) {
  const at = new Set(matchPositions(text, query));
  if (!at.size) {
    el.textContent = text;
    return;
  }
  const parts: Node[] = [];
  let run = '';
  let marked = false;
  const flush = () => {
    if (!run) return;
    if (marked) {
      const m = document.createElement('mark');
      m.textContent = run;
      parts.push(m);
    } else parts.push(document.createTextNode(run));
    run = '';
  };
  for (let i = 0; i < text.length; i++) {
    const m = at.has(i);
    if (m !== marked) {
      flush();
      marked = m;
    }
    run += text[i];
  }
  flush();
  el.replaceChildren(...parts);
}
