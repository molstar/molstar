/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Find in the command menu (commands §5.6): the query in its own box, its hint or parse error under it, the answers
// under a caption per source or group with their counts, Show all past `FindMostRows`; a row picks or opens its menu.

import { derive, KeyedSelector } from '@molstar/core/reactive';
import { isMenuKey } from '../../keys/keys.js';
import {
  announce,
  effect,
  For,
  flushFrame,
  follow,
  frameState,
  onCleanup,
  requireScope,
  setAttr,
  setText,
  Show,
  uniqueId,
  watch,
} from '../../dom/index.js';
import { state } from '../../state.js';
import { Icon } from '../../components/icon/icon.js';
import { ScrollArea } from '../../components/scroll-area/scroll-area.js';
import { classes } from './_generated/command-menu.module.css.js';
import { classes as own } from './_generated/find.module.css.js';
import {
  type CommandMenuFind,
  DefaultFindLabels,
  type FindAnswer,
  type FindGroup,
  FindMostRows,
  type FindResult,
  type FindSource,
  findSourceOf,
  parseFind,
} from './find.js';
import { Footer } from './footer.js';
import { writeSelected } from './rows.js';

export interface FindModeProps {
  find: CommandMenuFind<any>;
  /** The text to start with (a prefix and what follows it). */
  initial: string;
  /** Opened for one source (its id): no prefix needed. */
  scope?: string;
  /** Entered by a prefix typed in the list: a text that loses it goes back to the list. */
  byPrefix?: boolean;
  /** Back to the list with this text (⌫ on an empty box; a prefix gone). None: opened for find alone. */
  onBack?(text: string): void;
  onClose(): void;
}

/** A source's group as shown: its caption's key and title, its answers; or a source's failure (`error`). */
interface Shown {
  readonly key: string;
  readonly title: string;
  readonly source: FindSource<any>;
  readonly answers: readonly FindAnswer[];
  /** How many it found: more than `answers` when the source gives only the first. */
  readonly count: number;
  readonly error?: string;
}

/** What one source answered: its result, or why it failed. */
type Outcome = { readonly result: FindResult } | { readonly error: string };

type FindRow =
  | { kind: 'caption'; key: string; title: string; count: number }
  | { kind: 'error'; key: string; text: string }
  | { kind: 'answer'; answer: FindAnswer; source: FindSource<any>; index: number }
  | { kind: 'all'; key: string; given: number; count: number; index: number };

const isPromise = (x: unknown): x is Promise<unknown> => !!x && typeof (x as Promise<unknown>).then === 'function';
/** A failure's words: its `message` (an `Error`, a `DOMException`), else the value as text. */
const messageOf = (e: unknown) => {
  const m = (e as { message?: unknown } | undefined)?.message;
  return typeof m === 'string' ? m : String(e);
};

export function FindMode(props: FindModeProps) {
  const { find } = props;
  const labels = { ...DefaultFindLabels, ...find.labels };
  const sources = find.sources;
  const text = state(props.initial);
  // What is searched: the typed text, once a frame (dom §3, commands §5.1's filter); the box shows each key.
  const query = frameState(props.initial);
  const groups = state<readonly Shown[]>([]);
  // a set has no own keys: compared by identity (the shallow default would call every set equal)
  const expanded = state<ReadonlySet<string>>(new Set(), Object.is);
  const highlight = state(0);
  // The line under the box: the source's hint, or the query's parse error.
  const note = state<{ text: string; error?: boolean }>({ text: labels.hint });
  // Where this query's search is, and its words: said (the announcer: dom §7), and shown where the answers would be while
  // it runs with none there, or found nothing.
  type Status = { readonly at: 'idle' | 'searching' | 'found' | 'nothing' | 'failed'; readonly text: string };
  const status = state<Status>({ at: 'idle', text: '' });
  const seen = derive([status, groups], ({ at, text }, gs) =>
    at === 'nothing' || (at === 'searching' && !gs.length) ? text : '',
  );
  const listId = uniqueId('msui-find-list');
  const noteId = `${listId}-note`;
  const optionId = (i: number) => `${listId}-${i}`;

  let running: AbortController | undefined;
  // The async search in flight for the current query, and the one an Enter waits on: it picks that search's first
  // answer once it lands, never an answer to the query before (commands §5.6).
  let pending: AbortController | undefined;
  let pickOnLand: AbortController | undefined;
  const land = (from: readonly FindSource<any>[], outcomes: readonly Outcome[]) => {
    const out: Shown[] = [];
    from.forEach((source, i) => {
      const o = outcomes[i];
      // a source that failed: its error under its own caption, the others' answers kept
      if ('error' in o) {
        out.push({ key: `${source.id}:`, title: source.title, source, answers: [], count: 0, error: o.error });
        return;
      }
      const r = o.result;
      const list: readonly FindGroup[] = Array.isArray(r) ? r : [r as FindGroup];
      for (const g of list) {
        const { answers } = g;
        if (!answers.length) continue;
        const count = Math.max(answers.length, g.count ?? 0);
        out.push({ key: `${source.id}:${g.id ?? ''}`, title: g.title ?? source.title, source, answers, count });
      }
    });
    expanded.set(new Set());
    highlight.set(0);
    groups.set(out);
    const n = out.reduce((k, g) => k + g.count, 0);
    // a source that failed shows why, under its caption: "Nothing found." is seen only where every one answered
    if (n) status.set({ at: 'found', text: labels.found(n) });
    else if (!out.length) status.set({ at: 'nothing', text: labels.nothing });
    else status.set({ at: 'failed', text: out.map((g) => `${g.title}: ${g.error}`).join('. ') });
  };
  const fail = (e: unknown) => {
    groups.set([]);
    const message = messageOf(e);
    note.set({ text: message, error: true });
    status.set({ at: 'failed', text: message });
  };
  // A search for the published text: the one before aborted; a parse error searches nothing; each source on its own
  // (one failing shows its error, the others answer); sync answers land now, async ones after "Searching…", ignored
  // once a newer search took over.
  const search = (t: string) => {
    running?.abort();
    running = undefined;
    pending = undefined;
    pickOnLand = undefined;
    const { sources: from, query: q } = parseFind(sources, t, props.scope);
    // a source's hint (its query's language) while the query is empty or fine; find's own ("Type to find.") only
    // while it is empty (commands §5.6)
    const own = from.length === 1 ? from[0].hint : undefined;
    if (!q) {
      groups.set([]);
      note.set({ text: own ?? labels.hint });
      status.set({ at: 'idle', text: '' });
      return;
    }
    for (const s of from) {
      const error = s.check?.(q);
      if (error) return fail(new Error(error));
    }
    note.set({ text: own ?? '' });
    const mine = new AbortController();
    running = mine;
    const outcomes = from.map((s): Outcome | Promise<Outcome> => {
      try {
        const r = s.search(q, mine.signal);
        return isPromise(r)
          ? r.then(
              (result) => ({ result }),
              (e) => ({ error: messageOf(e) }),
            )
          : { result: r };
      } catch (e) {
        return { error: messageOf(e) };
      }
    });
    if (!outcomes.some(isPromise)) return land(from, outcomes as Outcome[]);
    status.set({ at: 'searching', text: labels.searching });
    pending = mine;
    // never rejects: each outcome holds its own failure
    void Promise.all(outcomes).then((r) => {
      // dropped only when the menu aborted it (a newer query): a source's own AbortError is that source's failure
      if (mine.signal.aborted) return;
      pending = undefined;
      land(from, r);
      if (pickOnLand !== mine) return;
      pickOnLand = undefined;
      const first = picks().find((x) => x.kind === 'answer');
      if (first) pick(first);
    });
  };
  effect(query, search);
  onCleanup(() => running?.abort());

  const rows = derive([groups, expanded], (gs, open) => {
    const out: FindRow[] = [];
    let n = 0;
    for (const g of gs) {
      out.push({ kind: 'caption', key: g.key, title: g.title, count: g.count });
      if (g.error !== undefined) {
        out.push({ kind: 'error', key: g.key, text: g.error });
        continue;
      }
      const all = open.has(g.key) || g.answers.length <= FindMostRows;
      for (const answer of all ? g.answers : g.answers.slice(0, FindMostRows))
        out.push({ kind: 'answer', answer, source: g.source, index: n++ });
      if (!all) out.push({ kind: 'all', key: g.key, given: g.answers.length, count: g.count, index: n++ });
    }
    return out;
  });
  type Pick = Extract<FindRow, { kind: 'answer' | 'all' }>;
  const pickable = (r: FindRow): r is Pick => r.kind === 'answer' || r.kind === 'all';
  const picks = () => rows.value.filter(pickable);
  const highlighted = new KeyedSelector(highlight.asReadonly);
  const active = derive([highlight, rows], (h, r) => (r.some(pickable) ? optionId(h) : undefined));

  const settle = () => {
    if (query.latest !== query.value) flushFrame();
  };
  const openMenu = (row: Extract<FindRow, { kind: 'answer' }>, anchor: HTMLElement | null) => {
    if (anchor) find.menu?.(row.answer, anchor, row.source);
  };
  const pick = (row: Pick) => {
    if (row.kind === 'all') {
      // the group whole; the highlight stays at its place (now the group's first row past the eight)
      expanded.set(new Set([...expanded.value, row.key]));
      highlight.set(row.index);
      return;
    }
    find.pick(row.answer, row.source);
    props.onClose();
  };
  /** The query a text asks (its prefix taken off). */
  const queryOf = (t: string) => parseFind(sources, t, props.scope).query;
  const write = (t: string) => {
    text.set(t);
    if (props.byPrefix && props.onBack && !findSourceOf(sources, t)) return props.onBack(t);
    query.offer(t);
    highlight.set(0);
  };

  const input = (
    <input
      class={classes.input}
      type="text"
      role="combobox"
      aria-expanded="true"
      aria-controls={listId}
      aria-autocomplete="list"
      aria-describedby={noteId}
      aria-label={labels.find}
      autocomplete="off"
      spellcheck={false}
      onInput={(e) => write(e.currentTarget.value)}
      onKeyDown={(e) => {
        // an IME's keys compose the text: none is the list's
        if (e.isComposing || e.key === 'Process') return;
        settle();
        const all = picks();
        const n = all.length;
        if (e.key === 'ArrowDown' || e.key === 'ArrowUp') {
          e.preventDefault();
          if (n) highlight.set((highlight.value + (e.key === 'ArrowDown' ? 1 : n - 1)) % n);
        } else if (e.key === 'Enter') {
          e.preventDefault();
          // the answers shown are the query before's: wait for this query's, then pick its first
          if (pending && pending === running) {
            pickOnLand = pending;
            return;
          }
          const row = all[highlight.value];
          if (row) pick(row);
        } else if (isMenuKey(e)) {
          const row = all[highlight.value];
          if (row?.kind !== 'answer' || !find.menu) return;
          e.preventDefault();
          openMenu(row, document.getElementById(optionId(row.index)));
        } else if (e.key === 'Escape' && queryOf(e.currentTarget.value)) {
          // the query cleared first, a prefix kept (still in find); with no query, Escape is the menu's (commands §5.6)
          e.preventDefault();
          e.stopPropagation();
          const kept = findSourceOf(sources, e.currentTarget.value)?.prefix ?? '';
          e.currentTarget.value = kept;
          write(kept);
          settle();
        } else if (e.key === 'Backspace' && !e.currentTarget.value && props.onBack) {
          e.preventDefault();
          props.onBack('');
        }
      }}
    />
  ) as HTMLInputElement;
  input.value = props.initial;
  queueMicrotask(() => input.focus());
  const placeholder = derive(text, (t) => {
    const { sources: from } = parseFind(sources, t, props.scope);
    return from.length === 1 && sources.length > 1 ? labels.placeholderIn(from[0].title) : labels.placeholder;
  });
  const noteText = document.createTextNode('');
  const noteEl = (
    <p id={noteId} class={own.note}>
      {noteText}
    </p>
  ) as HTMLElement;
  watch([active, placeholder, text, note], () => {
    setAttr(input, 'aria-activedescendant', active.value);
    setAttr(input, 'placeholder', placeholder.value);
    if (input.value !== text.value) input.value = text.value;
    setText(noteText, note.value.text);
    setAttr(noteEl, 'data-error', note.value.error ? '' : undefined);
  });
  const owner = requireScope('FindMode');
  // from its box: heard inside the menu's modal (dom §7)
  const spoken = derive(status, (s) => s.text);
  follow(spoken, (t, first) => !first && announce(t, { scope: owner, from: input }));

  return (
    <>
      <div class={`${classes.head} ${own.box}`}>
        <span class={classes.headSlot}>
          <Icon name="search" />
        </span>
        <span class={classes.headLine}>{input}</span>
      </div>
      {noteEl}
      <ScrollArea
        class={classes.list}
        contentClass={classes.listContent}
        id={listId}
        role="listbox"
        aria-label={labels.answers}
      >
        <For each={rows}>
          {(row) => {
            if (row.kind === 'caption')
              return (
                <div class={`${classes.caption} ${own.caption}`} role="presentation" data-caption={row.key}>
                  <span class={own.title}>{row.title}</span>
                  <span class={own.count}>{String(row.count)}</span>
                </div>
              );
            if (row.kind === 'error')
              return (
                <div class={own.error} role="presentation" data-find-error={row.key}>
                  {row.text}
                </div>
              );
            const i = row.index;
            const el =
              row.kind === 'all' ? (
                <div
                  id={optionId(i)}
                  class={`${classes.row} ${own.all}`}
                  role="option"
                  data-show-all={row.key}
                  onClick={() => pick(row)}
                  onPointerMove={() => highlight.set(i)}
                >
                  <span class={classes.rowSlot} />
                  <span class={classes.rowTitle}>
                    {row.count > row.given ? labels.showAll(row.given, row.count) : labels.showAll(row.given)}
                  </span>
                  <span />
                  <span />
                </div>
              ) : (
                <AnswerRow
                  id={optionId(i)}
                  row={row}
                  menu={find.menu ? labels.menuFor(row.answer.label) : undefined}
                  onPick={() => pick(row)}
                  onHover={() => highlight.set(i)}
                  onMenu={(anchor) => openMenu(row, anchor)}
                />
              );
            const option = el as HTMLElement;
            let was = false;
            const selected = highlighted.key(i);
            watch([selected], () => {
              was = writeSelected(option, selected.value, was);
            });
            return option;
          }}
        </For>
      </ScrollArea>
      {/* beside the listbox, which holds options only; said by the announcer, so not read again here */}
      <Show when={derive(seen, (t) => t !== '')}>
        {() => (
          <p class={classes.empty} data-find-status="">
            {seen}
          </p>
        )}
      </Show>
      <Footer
        hints={[['↑↓', 'move'], ['↵', 'pick'], ...(find.menu ? [['⇧F10', 'menu'] as const] : []), ['esc', 'clear']]}
      />
    </>
  );
}

/** An answer's row: its icon, label, detail; its ⋯ (a pointer's way to its menu; the keyboard's is Shift+F10). */
function AnswerRow(props: {
  id: string;
  row: Extract<FindRow, { kind: 'answer' }>;
  /** The ⋯'s name; none: no menu. */
  menu: string | undefined;
  onPick(): void;
  onHover(): void;
  onMenu(anchor: HTMLElement): void;
}) {
  const { answer } = props.row;
  return (
    <div
      id={props.id}
      class={classes.row}
      role="option"
      data-answer={answer.id}
      onClick={() => props.onPick()}
      onPointerMove={() => props.onHover()}
      onContextMenu={(e) => {
        if (!props.menu) return;
        e.preventDefault();
        props.onMenu(e.currentTarget as HTMLElement);
      }}
    >
      <span class={classes.rowSlot}>{answer.icon ? <Icon name={answer.icon} /> : null}</span>
      <span class={classes.rowTitle}>{answer.label}</span>
      <span class={classes.rowMeta} title={answer.detail || undefined}>
        {answer.detail ?? ''}
      </span>
      {props.menu ? (
        // not a button inside an option (one control a row for a reader): the keyboard opens the menu by Shift+F10
        <span
          class={own.more}
          aria-hidden="true"
          data-tip={props.menu}
          data-find-more=""
          onClick={(e) => {
            e.stopPropagation();
            props.onMenu(e.currentTarget as HTMLElement);
          }}
        >
          <Icon name="ellipsis" />
        </span>
      ) : (
        <span />
      )}
    </div>
  );
}
