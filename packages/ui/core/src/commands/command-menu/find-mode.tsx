/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Find in the command menu (commands §5.6): what the sources answer (`Found`), its rows under a caption per source or
// group with their counts, Show all past `FindMostRows`, and the find mode that lists them alone. The command list
// lists them under its own matches. A chunk of its own (`find-load.ts`).

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { isMenuKey } from '../../keys/keys.js';
import { effect, For, onCleanup, Show, watch } from '../../dom/index.js';
import { state } from '../../state.js';
import { Icon } from '../../components/icon/icon.js';
import { ScrollArea } from '../../components/scroll-area/scroll-area.js';
import { classes } from './_generated/command-menu.module.css.js';
import { classes as own } from './_generated/find.module.css.js';
import {
  type CommandMenuFind,
  type FindAnswer,
  type FindAsk,
  type FindGroup,
  type FindLabels,
  FindMostRows,
  type FindResult,
  type FindSource,
} from './find.js';
import { Footer } from './footer.js';
import { type FoundRow, writeSelected } from './rows.js';
import type { SearchBox, SearchUse } from './search-box.js';

/** How long a source may search beside others that answered before its caption says so, ms. */
const SlowMs = 300;

/** A source's group as shown: its caption's key and title, its answers; or a source's failure (`error`). */
interface Shown {
  readonly key: string;
  readonly title: string;
  readonly answers: readonly FindAnswer[];
  /** How many it found: more than `answers` when the source gives only the first. */
  readonly count: number;
  readonly error?: string;
}

/** What a source shows: its answers to this query, or, until they come, to the one before. */
interface Slot {
  readonly source: FindSource<any>;
  readonly groups: readonly Shown[];
  readonly landed: boolean;
}

/** Where this query's search is, and its words: said, and shown where the answers would be while there are none. */
export interface FindStatus {
  readonly at: 'idle' | 'searching' | 'found' | 'nothing' | 'failed';
  readonly text: string;
}

const isPromise = (x: unknown): x is Promise<unknown> => !!x && typeof (x as Promise<unknown>).then === 'function';
/** A failure's words: its `message` (an `Error`, a `DOMException`), else the value as text. */
const messageOf = (e: unknown) => {
  const m = (e as { message?: unknown } | undefined)?.message;
  return typeof m === 'string' ? m : String(e);
};
const keyOf = (r: FoundRow) => (r.kind === 'answer' ? `${r.key}${r.answer.id}` : `${r.kind}:${r.key}`);

/** What the sources answer to the text searched now, as rows; each source's as it comes. */
export class Found {
  readonly #slots = state<readonly Slot[]>([]);
  // a set has no own keys: compared by identity (the shallow default would call every set equal)
  readonly #expanded = state<ReadonlySet<string>>(new Set(), Object.is);
  /** A search has run long enough to say so beside what others answered. */
  readonly #slow = state(false);
  readonly status = state<FindStatus>({ at: 'idle', text: '' });
  #running: AbortController | undefined;
  /** An Enter waits for this query's first answer. */
  #waits = false;

  /** Their rows, in the sources' order; the same row (its answer, its place) is the same object. */
  readonly rows: ReadonlyState<readonly FoundRow[]>;
  /** How many were found, those not given included. */
  readonly count = derive(this.#slots, (slots) =>
    slots.reduce((n, s) => n + s.groups.reduce((k, g) => k + g.count, 0), 0),
  );
  readonly searching = derive(this.status, (s) => s.at === 'searching');

  constructor(
    private readonly find: CommandMenuFind<any>,
    private readonly labels: FindLabels,
    private readonly close: () => void,
  ) {
    let kept = new Map<string, FoundRow>();
    this.rows = derive([this.#slots, this.#expanded, this.#slow], (slots, open, slow) => {
      const next = new Map<string, FoundRow>();
      const out: FoundRow[] = [];
      let n = 0;
      const add = (r: FoundRow) => {
        const was = kept.get(keyOf(r));
        const row = was && sameFound(was, r) ? was : r;
        next.set(keyOf(r), row);
        out.push(row);
      };
      const some = slots.some((s) => s.landed);
      for (const { source, groups, landed } of slots) {
        if (!landed && !groups.length && some && slow)
          add({ kind: 'caption', key: `${source.id}:`, title: source.title, says: labels.searching });
        for (const g of groups) {
          const { key } = g;
          add({ kind: 'caption', key, title: g.title, says: String(g.count) });
          if (g.error !== undefined) {
            add({ kind: 'error', key, text: g.error });
            continue;
          }
          const all = open.has(key) || g.answers.length <= FindMostRows;
          for (const answer of all ? g.answers : g.answers.slice(0, FindMostRows))
            add({ kind: 'answer', key, answer, source, landed, index: n++ });
          if (!all) add({ kind: 'all', key, given: g.answers.length, count: g.count, index: n++ });
        }
      }
      kept = next;
      return out;
    });
    onCleanup(() => this.#running?.abort());
  }

  /**
   * A search for a query (empty: none): the one before aborted, each source on its own (one failing shows its error,
   * the others answer). What a source answered before stays until it answers this one.
   */
  search(from: readonly FindSource<any>[], query: string): void {
    this.#stop();
    if (!query) {
      this.#slots.set([]);
      this.status.set({ at: 'idle', text: '' });
      return;
    }
    const mine = new AbortController();
    this.#running = mine;
    const before = this.#slots.value;
    this.#slots.set(
      from.map((source) => ({
        source,
        groups: before.find((s) => s.source === source)?.groups ?? [],
        landed: false,
      })),
    );
    const late: Promise<void>[] = [];
    for (const source of from) {
      const failed = (e: unknown) => this.#land(source, undefined, messageOf(e));
      try {
        const r = source.search(query, mine.signal);
        if (!isPromise(r)) {
          this.#land(source, r);
          continue;
        }
        // dropped only when the menu aborted it (a newer query): a source's own AbortError is that source's failure
        late.push(
          r.then(
            (x) => (mine.signal.aborted ? undefined : this.#land(source, x)),
            (e) => (mine.signal.aborted ? undefined : failed(e)),
          ),
        );
      } catch (e) {
        failed(e);
      }
    }
    if (!late.length) return this.#done();
    this.status.set({ at: 'searching', text: this.labels.searching });
    const slow = setTimeout(() => this.#slow.set(true), SlowMs);
    mine.signal.addEventListener('abort', () => clearTimeout(slow));
    void Promise.all(late).then(() => {
      clearTimeout(slow);
      if (!mine.signal.aborted) this.#done();
    });
  }

  /** The query does not parse: no search, nothing shown. */
  refuse(error: string): void {
    this.#stop();
    this.#slots.set([]);
    this.status.set({ at: 'failed', text: error });
  }

  #stop(): void {
    this.#running?.abort();
    this.#running = undefined;
    this.#waits = false;
    this.#slow.set(false);
  }

  #land(source: FindSource<any>, result: FindResult | undefined, error?: string): void {
    const groups: Shown[] = [];
    if (error !== undefined) groups.push({ key: `${source.id}:`, title: source.title, answers: [], count: 0, error });
    else {
      for (const g of (Array.isArray(result) ? result : [result]) as readonly FindGroup[]) {
        const { answers } = g;
        if (!answers.length) continue;
        const count = Math.max(answers.length, g.count ?? 0);
        groups.push({ key: `${source.id}:${g.id ?? ''}`, title: g.title ?? source.title, answers, count });
      }
    }
    this.#expanded.set(new Set([...this.#expanded.value].filter((k) => !k.startsWith(`${source.id}:`))));
    this.#slots.set(this.#slots.value.map((s) => (s.source === source ? { source, groups, landed: true } : s)));
    if (!this.#waits) return;
    // the first answer in the sources' order: one still searching before it may have a better one
    for (const s of this.#slots.value) {
      if (!s.landed) return;
      const answer = s.groups.find((g) => g.answers.length)?.answers[0];
      if (answer) return this.#take(answer, s.source);
    }
  }

  #done(): void {
    const n = this.count.value;
    const groups = this.#slots.value.flatMap((s) => s.groups);
    this.#waits = false;
    // a source that failed shows why, under its caption: "Nothing found." is seen only where every one answered
    if (n) this.status.set({ at: 'found', text: this.labels.found(n) });
    else if (!groups.length) this.status.set({ at: 'nothing', text: this.labels.nothing });
    else this.status.set({ at: 'failed', text: groups.map((g) => `${g.title}: ${g.error}`).join('. ') });
  }

  #take(answer: FindAnswer, source: FindSource<any>): void {
    this.#waits = false;
    this.find.pick(answer, source);
    this.close();
  }

  /**
   * Enter or a click on a row (none: Enter with nothing to pick). An answer to the query before, or none yet, waits for
   * this query's first (commands §5.6). False: there is nothing to pick, nor to wait for.
   */
  pick(row: FoundRow | undefined): boolean {
    if (row?.kind === 'all') this.#expanded.set(new Set([...this.#expanded.value, row.key]));
    else if (row?.kind === 'answer' && row.landed) this.#take(row.answer, row.source);
    else if (this.searching.value) this.#waits = true;
    else return false;
    return true;
  }

  /** A row's own menu, under it (`at`: its element or its ⋯); false: it has none. */
  menu(row: FoundRow | undefined, at: HTMLElement | null): boolean {
    if (row?.kind !== 'answer' || !this.find.menu || !at) return false;
    this.find.menu(row.answer, at, row.source);
    return true;
  }

  get hasMenu(): boolean {
    return !!this.find.menu;
  }
}

function sameFound(a: FoundRow, b: FoundRow): boolean {
  for (const k of Object.keys(b) as (keyof FoundRow)[]) if (a[k] !== b[k]) return false;
  return true;
}

/** A row of what was found; `at`: its place among the rows of its list. */
export function FoundRowView(props: {
  row: FoundRow;
  at: number;
  box: SearchBox;
  found: Found;
  labels: FindLabels;
  onPick(): void;
}) {
  const { row, at, box, found, labels } = props;
  if (row.kind === 'caption')
    return (
      <div class={`${classes.caption} ${own.caption}`} role="presentation" data-caption={row.key}>
        <span class={own.title}>{row.title}</span>
        <span class={own.count}>{row.says}</span>
      </div>
    );
  if (row.kind === 'error')
    return (
      <div class={own.error} role="presentation" data-find-error={row.key}>
        {row.text}
      </div>
    );
  const option = {
    id: box.optionId(at),
    role: 'option',
    onClick: () => props.onPick(),
    onPointerMove: () => box.move(at),
  } as const;
  const el = (
    row.kind === 'all' ? (
      <div {...option} class={`${classes.row} ${own.all}`} data-show-all={row.key}>
        <span class={classes.rowSlot} />
        <span class={classes.rowTitle}>
          {row.count > row.given ? labels.showAll(row.given, row.count) : labels.showAll(row.given)}
        </span>
        <span />
        <span />
      </div>
    ) : (
      <div
        {...option}
        class={classes.row}
        data-answer={row.answer.id}
        onContextMenu={(e) => {
          if (found.menu(row, e.currentTarget as HTMLElement)) e.preventDefault();
        }}
      >
        <span class={classes.rowSlot}>{row.answer.icon ? <Icon name={row.answer.icon} /> : null}</span>
        <span class={classes.rowTitle}>{row.answer.label}</span>
        <span class={classes.rowMeta} title={row.answer.detail || undefined}>
          {row.answer.detail ?? ''}
        </span>
        {found.hasMenu ? (
          // not a button inside an option (one control a row for a reader): the keyboard opens the menu by Shift+F10
          <span
            class={own.more}
            aria-hidden="true"
            data-tip={labels.menuFor(row.answer.label)}
            data-find-more=""
            onClick={(e) => {
              e.stopPropagation();
              found.menu(row, e.currentTarget as HTMLElement);
            }}
          >
            <Icon name="ellipsis" />
          </span>
        ) : (
          <span />
        )}
      </div>
    )
  ) as HTMLElement;
  let was = false;
  const selected = box.isAt(at);
  watch([selected], () => {
    was = writeSelected(el, selected.value, was);
  });
  return el;
}

/** The keys of the found rows that can be picked. */
export const foundPicks = (rows: readonly FoundRow[]): string[] =>
  rows.flatMap((r) => (r.kind === 'answer' || r.kind === 'all' ? [keyOf(r)] : []));

/** What find lists, under the box: the answers alone. */
export function FindMode(props: {
  box: SearchBox;
  /** What the box is in find, whoever lists (`FindUnderBox`). */
  use: SearchUse;
  find: CommandMenuFind<any>;
  labels: FindLabels;
  asks: ReadonlyState<FindAsk>;
  /** Enter was pressed before this could take it: the first answer is picked. */
  entered: boolean;
  onClose(): void;
}) {
  const { box, labels } = props;
  const found = new Found(props.find, labels, props.onClose);
  effect(props.asks, ({ sources, query, error }) => (error ? found.refuse(error) : found.search(sources, query)));
  if (props.entered) found.pick(firstOf(found.rows.value));
  const rowAt = (i: number) => found.rows.value.find((r) => 'index' in r && r.index === i);
  const seen = derive([found.status, found.rows], ({ at, text }, rows) =>
    at === 'nothing' || (at === 'searching' && !rows.length) ? text : '',
  );
  box.use({
    ...props.use,
    picks: derive(found.rows, foundPicks),
    said: derive(found.status, (s) => s.text),
    enter: () => found.pick(rowAt(box.highlight.value)),
    key: (e) =>
      isMenuKey(e)
        ? found.menu(rowAt(box.highlight.value), document.getElementById(box.optionId(box.highlight.value)))
        : !!props.use.key?.(e),
  });
  return (
    <>
      <ScrollArea
        class={classes.list}
        contentClass={classes.listContent}
        id={box.listId}
        role="listbox"
        aria-label={labels.answers}
      >
        <For each={found.rows}>
          {(row) => {
            const at = 'index' in row ? row.index : -1;
            const onPick = () => {
              // Show all: the highlight stays at its place (now the group's first row past the eight)
              if (row.kind === 'all') box.move(at);
              found.pick(row);
            };
            return <FoundRowView row={row} at={at} box={box} found={found} labels={labels} onPick={onPick} />;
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
        hints={[
          ['↑↓', labels.move],
          ['↵', labels.pickKey],
          ...(found.hasMenu ? [['⇧F10', labels.menuKey] as const] : []),
          ['esc', labels.clear],
        ]}
      />
    </>
  );
}

const firstOf = (rows: readonly FoundRow[]) => rows.find((r) => r.kind === 'answer');
