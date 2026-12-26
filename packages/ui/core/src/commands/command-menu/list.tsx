/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The menu's list (commands §5.1–5.2): browsing, searching, prefixes and help, the Ask row.

import { batch, derive, type ReadonlyState, type State } from '@molstar/core/reactive';
import { formatChord, isMenuKey } from '../../keys/keys.js';
import type { CommandInvocation } from '../invocation.js';
import type { CommandManager, OpenResult } from '../manager.js';
import { fitOf } from '../../text/match.js';
import { aliases, type CommandMatch, rowTitle } from '../query.js';
import type { CommandArgs, CommandGroup, CommandMenuItem, CommandMenuPrefix } from '../types.js';
import {
  effect,
  For,
  getScope,
  observeResize,
  on,
  onCleanup,
  restartable,
  runInScope,
  Show,
  setAttr,
  setStyle,
  setText as writeText,
  watch,
} from '../../dom/index.js';
import { state } from '../../state.js';
import { isInert } from '../../components/action/action.js';
import { IconOnDemand as Icon } from '../../components/icon/icon-on-demand.js';
import { lucideCircleHelp } from '../../components/icon/_generated/lucide/circle-help.js';
import { lucideCommand } from '../../components/icon/_generated/lucide/command.js';
import { lucideKeyboard } from '../../components/icon/_generated/lucide/keyboard.js';
import { lucideSparkles } from '../../components/icon/_generated/lucide/sparkles.js';
import { CutText } from '../../components/cut-text/cut-text.js';
import { writeCutText } from '../../components/cut-text/cut.js';
import { ScrollArea } from '../../components/scroll-area/scroll-area.js';
import { keepRows } from '../../components/virtual-list/virtual-list.js';
import { classes } from './_generated/command-menu.module.css.js';
import { DefaultFindLabels, findSourceOf } from './find.js';
import { type FindModule, findLoader } from './find-load.js';
import type { Found } from './find-mode.js';
import { Footer } from './footer.js';
import type { CommandMenuLabels } from './labels.js';
import {
  CommandRow,
  type FoundRow,
  GroupRow,
  ItemRow,
  itemNow,
  type Pickable,
  pickable,
  type Row,
  RowPx,
  rowKey,
  sameRow,
} from './rows.js';
import type { SearchBox } from './search-box.js';
import type { CommandMenuAssistant, CommandMenuProps } from './types.js';

/** Rows rendered at first, and added at a time as the list scrolls or the highlight goes past them. */
const Screenful = 24;

export function ListMode(
  props: Omit<CommandMenuProps, 'labels'> & {
    box: SearchBox;
    labels: CommandMenuLabels;
    /** The group browsed; its crumbs are the box's (`CommandMenu`). */
    browsed: State<string | undefined>;
    onPropose(words: string): void;
    /** A find source's prefix typed (commands §5.6): the menu goes to its find mode, the text in the box. */
    onFind(): void;
  },
) {
  const { manager, box, labels } = props;
  const { text, query, highlight, moved } = box;
  // what every command picked here is offered (commands §5.1)
  const offer = { shows: true, ...(props.values ? { offered: props.values } : {}) };
  const group = props.browsed;
  const message = state<string | undefined>(undefined);
  const prefixes = [
    ...(props.prefixes ?? []),
    helpPrefix(
      props,
      (t) => box.write(t, true),
      (r) => opened(r),
    ),
  ];
  const prefixOf = (t: string) => prefixes.find((p) => t.startsWith(p.char));

  // A row the same as before (the same command at the same place) keeps its object: the list keeps its node. Keyed by
  // the group browsed and by browsing or searching too: a row's path and meta are made with it.
  const keepSame = keepRows<Row>((r) => `${group.value ?? ''}|${query.value.trim() ? 's' : 'b'}|${rowKey(r)}`, sameRow);
  // Made again when the context changes too: a row's reason it cannot run (`when`) follows it while the menu is open.
  // The same rows (kept objects) are the same list: nothing downstream is told.
  // and when a prefix says its rows changed (a part loaded)
  const changed = [
    ...prefixes.flatMap((p) => (p.changed ? [p.changed] : [])),
    // and when a command's presets say theirs did (the commands registered when the menu was made)
    ...manager.commands.value.flatMap((c) => (c.presetsChanged ? [c.presetsChanged] : [])),
  ];
  const own = derive([query, group, manager.commands, manager.groups, manager.context, ...changed], (t, g) =>
    listRows(manager, prefixOf, t, g, props.values, labels, props.rowsOf),
  );
  // What find's sources answer to the same text, under the commands (commands §5.6: those `listed`), as it comes. The
  // commands never wait for it.
  const listed = props.find?.sources.filter((s) => s.listed) ?? [];
  const late = state<readonly FoundRow[]>([]);
  const lateCount = state(0);
  const searching = state(false);
  let find: { readonly module: FindModule; readonly found: Found } | undefined;
  const findLabels = { ...DefaultFindLabels, ...props.find?.labels };
  /** The sources a text asks: none for a prefix's, nor a query one refuses. */
  const asked = (t: string) => {
    const q = prefixOf(t) ? '' : t.trim();
    return q ? listed.filter((s) => !s.check?.(q)) : [];
  };
  const answers = (module: FindModule) => {
    const found = new module.Found(props.find!, findLabels, props.onClose);
    find = { module, found };
    effect(query, (t) => {
      const from = asked(t);
      found.search(from, from.length ? t.trim() : '');
    });
    effect(found.rows, (r) => late.set(r));
    effect(found.count, (n) => lateCount.set(n));
    effect(found.searching, (s) => searching.set(s));
  };
  // Its code still loading is a search under way (commands §5.6): said so, an Enter kept for it; one that fails says so,
  // and the next text tries again.
  const notLoaded = state(false);
  let entered = false;
  const load = () => {
    const scope = getScope()!;
    let loading = false;
    effect(query, (t) => {
      if (find) return;
      const some = asked(t).length > 0;
      batch(() => {
        notLoaded.set(false);
        searching.set(some);
      });
      if (loading) return;
      loading = true;
      findLoader.load().then(
        (m) => {
          if (scope.disposed) return;
          runInScope(scope, () => answers(m));
          if (!entered) return;
          entered = false;
          const row = at();
          if (row?.kind === 'found') pick(row);
          else find!.found.pick(undefined);
        },
        () => {
          loading = entered = false;
          if (scope.disposed) return;
          batch(() => {
            notLoaded.set(searching.value);
            searching.set(false);
          });
        },
      );
    });
  };
  const rows = derive(
    [own, late],
    (o, l) => keepSame(l.length ? [...o, ...placeFound(l, o)] : o),
    (a, b) => a.length === b.length && a.every((x, i) => x === b[i]),
  );
  let current: readonly Row[] = [];
  effect(rows, (r) => {
    current = r;
  });
  const at = () => current.find((r): r is Pickable => pickable(r) && r.index === highlight.value);
  if (listed.length) {
    if (findLoader.value) answers(findLoader.value);
    else load();
  }
  const unmatched = derive(
    [query, rows, searching],
    (t, r, s) => !!t.trim() && !prefixOf(t) && !s && !r.some(pickable),
  );

  // A screenful first, more as the list scrolls or the highlight moves past them; a spacer keeps the scroll height of
  // the rest. The highlighted option is always rendered (`aria-activedescendant` names it).
  const limit = state<{ of?: readonly Row[]; n: number }>({ n: Screenful });
  const shown = derive(
    [rows, limit],
    (r, l) => {
      const n = l.of === r ? l.n : Screenful;
      return r.length <= n ? r : r.slice(0, n);
    },
    (a, b) => a.length === b.length && a.every((x, i) => x === b[i]),
  );
  const rest = derive([rows, shown], (r, s) => (r.length - s.length) * RowPx);
  const grow = (n: number) => {
    const l = limit.value;
    const have = l.of === current ? l.n : Screenful;
    if (n > have && have < current.length) limit.set({ of: current, n: Math.max(n, have + Screenful) });
  };
  effect(highlight, (h) => {
    const i = current.findIndex((r) => pickable(r) && r.index === h);
    if (i >= 0) grow(i + 1);
  });
  // The highlighted command is previewed and counted (commands §4.5); none once the menu closes.
  effect(
    derive([highlight, rows, moved], (h, r, m) => {
      if (!m) return undefined;
      const row = r.find((x) => x.kind === 'match' && x.index === h);
      return row?.kind === 'match' && !row.match.preset && !row.tail && !row.match.blocked
        ? row.match.command.id
        : undefined;
    }),
    (id) => manager.browse(id, props.values),
  );
  onCleanup(() => manager.browse(undefined));
  // The highlighted row's description whole, in the menu's own line under the list (commands §5.1), while its row does
  // not show it whole (a count, a reason or a path in its place, or cut): never a tooltip over what the menu sits on,
  // where a preview draws.
  const detail = state<string | undefined>(undefined);
  const detailId = `${box.listId}-detail`;
  const measureDetail = () => {
    const row = rows.value.find((x) => x.kind === 'match' && x.index === highlight.value);
    if (row?.kind !== 'match') return detail.set(undefined);
    const c = row.match.command;
    const description = (row.match.preset ? (row.match.preset.description ?? c.description) : c.description) || '';
    const b = manager.browsing.value;
    const replaced =
      !!row.match.blocked ||
      relativePath(manager, c.group, group.value).length > 0 ||
      (b?.id === c.id && b.count !== undefined && !row.match.preset);
    const meta = document.getElementById(box.optionId(row.index))?.querySelector<HTMLElement>(`.${classes.rowMeta}`);
    const cut = !!meta && meta.scrollWidth - meta.clientWidth > 1;
    detail.set(description && (replaced || cut) ? description : undefined);
  };
  // Measured now, and again after the frame (the rows' DOM and its layout updated: a row just rendered, a count
  // written) and when the list's width changes (a cut depends on it).
  let measuring = 0;
  const raf = typeof requestAnimationFrame === 'function';
  watch([highlight, rows, manager.browsing, group], () => {
    measureDetail();
    if (!raf) return;
    cancelAnimationFrame(measuring);
    measuring = requestAnimationFrame(() => measureDetail());
  });
  onCleanup(() => raf && cancelAnimationFrame(measuring));
  const shared = derive([group, manager.groups], (g) => [...manager.groupPath(g)].reverse().find((x) => x.shared));

  // What a search found, said once the typing pauses (the list itself is not live; the announcer says it).
  const said = state('');
  const nothing = labels.nothing(!!props.assistant);
  const say = () => {
    const t = query.value;
    if (!t.trim()) return said.set('');
    // what is said is what is seen (commands §5.6): no count before every source answered this text
    if (searching.value) return said.set(findLabels.searching);
    // the commands, and every answer found, those not given included
    const n = own.value.filter(pickable).length + lateCount.value;
    const why = find?.found.failures.value;
    const words = [...(n ? [labels.results(n)] : []), ...(why ? [why] : [])];
    // find not loaded: its alert says so
    said.set(words.length ? words.join('. ') : notLoaded.value ? '' : nothing);
  };
  const sayTimer = restartable(say);
  watch([rows, searching, notLoaded], () => sayTimer.start(400));

  // The pick that still loads (commands §4.2.1): whatever the person does next in the list leaves it, so nothing opens or
  // runs later over what they do now.
  let loading: OpenResult<any> | undefined;
  const leave = () => {
    if (!loading) return;
    loading = undefined;
    manager.close();
  };
  const enter = (id: string | undefined) => {
    group.set(id);
    box.write('', true);
  };
  /**
   * What came of a pick: refused, the reason; running, the menu closes; asking, its sentence shows (the shell's). While
   * the command's part loads the menu stays and says so (commands §4.2.1): closed meanwhile, nothing opens.
   */
  const opened = (r: OpenResult<any>, asks?: (form: CommandInvocation<any>) => void) => {
    loading = r.kind === 'loading' ? r : undefined;
    if (r.kind === 'blocked') message.set(r.reason);
    else if (r.kind === 'ran') props.onClose();
    else if (r.kind === 'form') asks?.(r.invocation);
    else if (r.kind === 'dropped') message.set(undefined);
    else {
      message.set(labels.loading);
      // picked something else meanwhile: that says what came of it
      void r.result.then((then) => loading === r && opened(then, asks));
    }
  };
  const ask = () => {
    const assistant = props.assistant;
    if (!assistant) return;
    leave();
    if (!assistant.ready()) {
      assistant.setup();
      props.onClose();
      return;
    }
    const words = text.value.trim();
    if (!words || prefixOf(text.value)) return;
    const proposal = assistant.propose(words);
    if (proposal) {
      props.onPropose(words);
      // Proposed: the sentence opens filled in, and nothing runs until Enter.
      const r = manager.open(proposal.command, { ...offer, ...(proposal.tail ? { tail: proposal.tail } : {}) });
      opened(r);
      return;
    }
    assistant.ask(words);
    props.onClose();
  };
  const pick = (row: Pickable) => {
    box.settle();
    leave();
    if (row.kind === 'found') {
      box.move(row.index);
      find?.found.pick(row.row);
      // Show all: the highlight stays at its place
      if (row.row.kind === 'all') box.move(row.index);
      return;
    }
    if (row.kind === 'group') return enter(row.group.id);
    if (row.kind === 'item') {
      const now = itemNow(row.item);
      if (now.reason) return message.set(now.reason);
      if (isInert(now)) return;
      const keep = row.item.run();
      // A completion: the menu's text becomes it, and the list follows.
      if (keep && typeof keep === 'object') return box.write(keep.text, true);
      if (!keep && !manager.active.value) props.onClose();
      return;
    }
    if (row.match.blocked) return message.set(row.match.blocked);
    const r = manager.open(row.match.command.id, {
      ...offer,
      ...(row.tail ? { tail: row.tail } : {}),
      ...(row.match.preset ? { preset: row.match.preset.id } : {}),
    });
    // a value's row (`listValues`) runs the command when nothing required is left, else its form is open with it
    opened(r, (form) => row.match.preset?.joined && void form.enter());
  };
  // Anchored to a group's button, the menu stays in that group (commands §5.1).
  const floor = props.placement === 'anchored' ? props.group : undefined;
  const up = () => {
    const path = manager.groupPath(group.value);
    if (!path.length || (floor !== undefined && group.value === floor)) return false;
    enter(path[path.length - 2]?.id);
    return true;
  };

  box.use({
    label: labels.command,
    placeholder: derive([text, group], (t, g) => {
      const prefix = prefixOf(t);
      if (prefix) return prefix.placeholder ?? prefix.title;
      return g === undefined ? labels.placeholder : labels.placeholderIn(manager.groupPath(g).pop()?.title ?? g);
    }),
    describedBy: derive(detail, (d) => (d ? detailId : undefined)),
    picks: derive(rows, (r) => r.filter(pickable).map(rowKey)),
    // a guess waits to be gone to; under rows of guesses alone nothing is highlighted
    start: derive(
      rows,
      (r) => r.find((x): x is Pickable => pickable(x) && !isGuess(x))?.index ?? (r.some(isGuess) ? -1 : 0),
    ),
    said,
    typed: (t) => {
      if (props.find && findSourceOf(props.find.sources, t)) props.onFind();
    },
    wrote: () => {
      leave();
      entered = false;
      message.set(undefined);
    },
    enter: (e) => {
      const row = at();
      if (e.metaKey || e.ctrlKey) ask();
      else if (row) pick(row);
      // (guesses alone: the person's to go to)
      else if (current.some(isGuess)) return;
      // nothing yet, a source still searching or find still loading: its first answer, once it comes
      else if (!(find ? find.found.pick(undefined) : (entered = searching.value))) ask();
    },
    key: (e) => {
      const empty = !box.input.value;
      const row = at();
      if (e.key === 'ArrowRight' && empty && row?.kind === 'group') {
        enter(row.group.id);
        return true;
      }
      if ((e.key === 'Backspace' || e.key === 'ArrowLeft') && empty) return up();
      if (isMenuKey(e) && row?.kind === 'found')
        return !!find?.found.menu(row.row, document.getElementById(box.optionId(row.index)));
      if (e.key !== 'Escape') return false;
      e.stopPropagation();
      props.onClose();
      return true;
    },
  });

  return (
    <>
      <Show when={notLoaded}>
        {() => (
          <p class={classes.message} role="alert">
            {findLabels.notLoaded}
          </p>
        )}
      </Show>
      <Show when={shared}>{(owner) => <SharedChoice manager={manager} group={owner} />}</Show>
      <Show when={message}>
        {(m) => (
          <p class={classes.message} role="alert">
            {m}
          </p>
        )}
      </Show>
      <ScrollArea
        class={classes.list}
        contentClass={classes.listContent}
        id={box.listId}
        role="listbox"
        aria-label={labels.commands}
        viewportRef={(el) => {
          observeResize(el, () => measureDetail());
          // Reads only (a scroll event): the rows down to two screens below the top.
          on(el, 'scroll', () => grow(Math.ceil((el.scrollTop + 2 * el.clientHeight) / RowPx)), { passive: true });
        }}
      >
        <For
          each={shown}
          fallback={() => (
            <Show when={derive(notLoaded, (f) => !f)}>
              {() => <p class={classes.empty}>{derive(searching, (s) => (s ? findLabels.searching : nothing))}</p>}
            </Show>
          )}
        >
          {(row) => {
            // A caption is not an option (a listbox owns options only): text, skipped by the highlight.
            if (row.kind === 'caption')
              return (
                <div class={classes.caption} role="presentation">
                  {row.label}
                </div>
              );
            if (row.kind === 'late' || row.kind === 'found') {
              const { FoundRowView } = find!.module;
              return (
                <FoundRowView
                  row={row.row}
                  at={row.kind === 'found' ? row.index : -1}
                  box={box}
                  found={find!.found}
                  labels={findLabels}
                  onPick={() => row.kind === 'found' && pick(row)}
                />
              );
            }
            const i = row.index;
            const option = {
              id: box.optionId(i),
              selected: box.isAt(i),
              onPick: () => pick(row),
              onHover: () => box.move(i),
            };
            if (row.kind === 'group') return <GroupRow {...option} manager={manager} group={row.group} />;
            if (row.kind === 'item') return <ItemRow {...option} item={row.item} />;
            return (
              <CommandRow
                {...option}
                manager={manager}
                row={row}
                path={relativePath(manager, row.match.command.group, group.value)}
                inGroup={group.value !== undefined || !query.value.trim()}
                query={query}
                or={labels.or}
                {...(props.values ? { offered: props.values } : {})}
              />
            );
          }}
        </For>
        <Show when={derive(rest, (h) => h > 0)}>
          {() => {
            const spacer = (<div class={classes.rest} role="presentation" />) as HTMLElement;
            watch([rest], () => setStyle(spacer, 'height', `${rest.value}px`));
            return spacer;
          }}
        </Show>
      </ScrollArea>
      <Show when={detail}>
        {(d) => (
          <p id={detailId} class={classes.detail} data-menu-detail="">
            {d}
          </p>
        )}
      </Show>
      {props.assistant ? (
        <AskRow
          assistant={props.assistant}
          labels={labels}
          text={derive(text, (t) => (prefixOf(t) ? '' : t.trim()))}
          unmatched={unmatched}
          onAsk={() => {
            if (!props.assistant?.ready() || text.value.trim()) ask();
            else box.input.focus();
          }}
        />
      ) : null}
      <Footer
        hints={[
          ['↑↓', labels.move],
          ['↵', labels.run],
          ...(props.assistant?.ready() ? [[formatChord({ key: 'Enter', mod: true }), labels.askKey] as const] : []),
          ['→', labels.openGroup],
          ['?', labels.helpKey],
          ['esc', labels.close],
        ]}
      />
    </>
  );
}

/** Matches by their command's category, each once, in the order they first come. */
function byCategory(matches: readonly CommandMatch<any>[]): Map<string, CommandMatch<any>[]> {
  const by = new Map<string, CommandMatch<any>[]>();
  for (const m of matches) {
    const list = by.get(m.command.category);
    if (list) list.push(m);
    else by.set(m.command.category, [m]);
  }
  return by;
}

const isGuess = (r: Row) => r.kind === 'item' && !!r.item.isGuess;

/** The rows for a text in a group (commands §5.1): a prefix's items, browsing, or a search. */
function listRows(
  manager: CommandManager<any>,
  prefixOf: (t: string) => CommandMenuPrefix | undefined,
  t: string,
  g: string | undefined,
  offered: CommandArgs | undefined,
  labels: CommandMenuLabels,
  rowsOf?: (text: string) => readonly CommandMenuItem[],
): Row[] {
  const out: Row[] = [];
  let n = 0;
  const add = (row: Row) => {
    if (pickable(row)) row.index = n++;
    out.push(row);
  };
  const prefix = prefixOf(t);
  if (prefix) {
    for (const item of prefix.items(t.slice(prefix.char.length).trimStart())) add({ kind: 'item', item, index: 0 });
    return out;
  }
  if (!t.trim()) {
    // Browsing: a group's subgroups and commands; at the top, the suggested ones first (a priority above 0 now:
    // loading while nothing is loaded, commands §4.3), the recent ones, then the groups, then the ungrouped commands
    // by category.
    const { groups, commands } = manager.children(g, offered);
    const top = g === undefined ? manager.query('', offered) : undefined;
    const suggested = top?.suggested ?? [];
    const recent = top?.recent ?? [];
    if (suggested.length) {
      add({ kind: 'caption', label: labels.suggested });
      for (const m of suggested) add({ kind: 'match', match: m, index: 0 });
    }
    if (recent.length) {
      add({ kind: 'caption', label: labels.recent });
      for (const m of recent) add({ kind: 'match', match: m, index: 0 });
    }
    if (g === undefined && groups.length) add({ kind: 'caption', label: labels.browse });
    for (const gr of groups) add({ kind: 'group', group: gr, index: 0 });
    if (g !== undefined) {
      // Inside a group: its commands under their categories' captions when there is more than one.
      const inside = byCategory(commands);
      for (const [category, matches] of inside) {
        if (inside.size > 1) add({ kind: 'caption', label: category });
        for (const m of matches) add({ kind: 'match', match: m, index: 0 });
      }
      return out;
    }
    const seen = new Set([...suggested, ...recent].map((m) => m.command));
    for (const [category, matches] of byCategory(commands.filter((m) => !seen.has(m.command)))) {
      add({ kind: 'caption', label: category });
      for (const m of matches) add({ kind: 'match', match: m, index: 0 });
    }
    return out;
  }
  // Searching: everything at any depth (inside a group, its subtree), a direct alias first, then matching groups.
  const q = manager.query(t, offered, g);
  if (q.direct) add({ kind: 'match', match: q.direct, tail: q.direct.tail, index: 0 });
  // What the text itself is, at the top level; a command that has it in a name stays before it.
  const own = g === undefined ? (rowsOf?.(t) ?? []) : [];
  const named = new Set(own.length ? q.matches.filter((m) => m.command !== q.direct?.command && hasIn(m, t)) : []);
  for (const match of named) add({ kind: 'match', match, index: 0 });
  for (const item of own) add({ kind: 'item', item, index: 0 });
  for (const gr of manager.groups.value) {
    // by scattered letters only when nothing else is found (text §1)
    const fit = gr.id === g ? undefined : fitOf(gr.title, t);
    if (!fit || (fit.tier === 0 && q.matches.length)) continue;
    if (g !== undefined && !manager.groupPath(gr.id).some((x) => x.id === g)) continue;
    add({ kind: 'group', group: gr, index: 0 });
  }
  for (const m of q.matches)
    if (m.command !== q.direct?.command && !named.has(m)) add({ kind: 'match', match: m, index: 0 });
  return out;
}

/** Whether a name of the match has the text's words, each whole or a word's start (text §1). */
const hasIn = ({ command, preset }: CommandMatch<any>, text: string) =>
  [rowTitle(command, preset), ...(preset ? (preset.keywords ?? []) : aliases(command))].some(
    (name) => (fitOf(name, text)?.tier ?? 0) > 1,
  );

/** The found rows after the commands' (`own`): their places go on from theirs. */
function placeFound(found: readonly FoundRow[], own: readonly Row[]): Row[] {
  const n = own.filter(pickable).length;
  return found.map((row) =>
    row.kind === 'answer' || row.kind === 'all' ? { kind: 'found', row, index: n + row.index } : { kind: 'late', row },
  );
}

/** A command's group path below the group being browsed (all of it at the top level). */
function relativePath(manager: CommandManager<any>, of: string | undefined, browsing: string | undefined): string[] {
  const path = manager.groupPath(of);
  const at = browsing === undefined ? -1 : path.findIndex((g) => g.id === browsing);
  return path.slice(at + 1).map((g) => g.title);
}

/**
 * The assistant under the list: it takes what is typed (⌘↵, or ↵ when no command matches: then it is the default);
 * without a model, a quiet way to the setup.
 */
function AskRow(props: {
  assistant: CommandMenuAssistant;
  labels: CommandMenuLabels;
  text: ReadonlyState<string>;
  unmatched: ReadonlyState<boolean>;
  onAsk(): void;
}) {
  if (!props.assistant.ready())
    return (
      <button type="button" class={classes.ask} data-setup="" onClick={() => props.onAsk()}>
        <span class={classes.askSlot}>
          <Icon name={lucideSparkles} />
        </span>
        <CutText text={props.labels.askSetup} class={classes.askText} />
      </button>
    );
  const words = (<CutText text="" class={classes.askText} />) as HTMLElement;
  const keys = document.createTextNode('');
  const el = (
    <button type="button" class={classes.ask} onClick={() => props.onAsk()}>
      <span class={classes.askSlot}>
        <Icon name={lucideSparkles} />
      </span>
      <span class={classes.askLabel}>{props.labels.ask}</span>
      {words}
      <kbd class={classes.askKeys}>{keys}</kbd>
    </button>
  ) as HTMLElement;
  watch([props.text, props.unmatched], () => {
    const t = props.text.value;
    const u = props.unmatched.value;
    setAttr(el, 'data-default', u);
    writeCutText(words, t ? `“${t}”` : props.labels.askWhat);
    writeText(keys, u ? '↵' : formatChord({ key: 'Enter', mod: true }));
  });
  return el;
}

/**
 * A group's shared argument (commands §2.3) as toggle buttons under the input: set once, it goes to whichever command
 * in the group runs. Tab reaches them; the input keeps the focus otherwise.
 */
function SharedChoice(props: { manager: CommandManager<any>; group: CommandGroup }) {
  const { manager, group } = props;
  const shared = group.shared!;
  const value = derive(manager.shared, () => manager.sharedValue(group.id));
  const buttons: HTMLElement[] = [];
  const el = (
    <div class={classes.shared} role="group" aria-label={`${group.title}: ${shared.title}`}>
      <span class={classes.sharedTitle}>{shared.title}</span>
      {shared.options.map(([v, label]) => (
        <button
          type="button"
          class={classes.sharedOption}
          ref={(b: HTMLElement) => buttons.push(b)}
          onClick={() => manager.setShared(group.id, v)}
        >
          {label}
        </button>
      ))}
    </div>
  );
  watch([value], () => {
    for (let i = 0; i < buttons.length; i++)
      setAttr(buttons[i], 'aria-pressed', value.value === shared.options[i][0] ? 'true' : 'false');
  });
  return el;
}

/** `?`: the app's help (`help`), the prefixes (picking one types it), then every command with a key. */
function helpPrefix(
  props: Omit<CommandMenuProps, 'labels'> & { labels: CommandMenuLabels },
  type: (text: string) => void,
  opened: (r: OpenResult<any>) => void,
): CommandMenuPrefix {
  const { labels } = props;
  return {
    char: '?',
    title: labels.help,
    placeholder: labels.helpWhat,
    items: (text) => {
      const q = text.toLowerCase();
      const prefixes: CommandMenuItem[] = (props.prefixes ?? []).map((p) => ({
        id: `prefix:${p.char}`,
        label: `${p.char.trim()}  ${p.title}`,
        ...(p.placeholder ? { detail: p.placeholder } : {}),
        icon: lucideCommand,
        run: () => {
          type(p.char);
          return true;
        },
      }));
      // The app's help first, when it has one: its bindings and every key, in one place.
      const help: CommandMenuItem[] = props.help
        ? [
            {
              id: 'help:view',
              label: labels.helpView,
              detail: labels.help,
              icon: lucideCircleHelp,
              run: () => props.help?.(),
            },
          ]
        : [];
      const keys: CommandMenuItem[] = [];
      for (const c of props.manager.commands.value) {
        const chords = props.manager.shortcuts(c);
        if (!chords.length) continue;
        keys.push({
          id: `keys:${c.id}`,
          label: c.title,
          detail: chords.map((k) => formatChord(k)).join(` ${labels.or} `),
          icon: c.icon ?? lucideKeyboard,
          run: () => {
            opened(props.manager.open(c.id, { shows: true, ...(props.values ? { offered: props.values } : {}) }));
            // the menu stays, or went, as that said
            return true;
          },
        });
      }
      return [...help, ...prefixes, ...keys].filter((i) => !q || itemNow(i).label.toLowerCase().includes(q));
    },
  };
}
