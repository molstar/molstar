/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState, type State } from '@molstar/core/reactive';
import {
  deepActiveElement,
  effect,
  follow,
  For,
  getScope,
  observeResize,
  onCleanup,
  rememberFocus,
  runInScope,
  setAttr,
  setText,
  Show,
  trapTab,
  watch,
} from '../../dom/index.js';
import { float } from '../../components/popover/float.js';
import { IconOnDemand as Icon } from '../../components/icon/icon-on-demand.js';
import { lucideChevronRight } from '../../components/icon/_generated/lucide/chevron-right.js';
import { lucideSearch } from '../../components/icon/_generated/lucide/search.js';
import { listRoom, placeWhenLaid } from './place.js';
import type { CommandInvocation } from '../invocation.js';
import { state } from '../../state.js';
import { classes } from './_generated/command-menu.module.css.js';
import { askFind, checkFindPrefixes, type CommandMenuFind, DefaultFindLabels, findSourceOf } from './find.js';
import { findLoader } from './find-load.js';
import { type CommandMenuLabels, DefaultCommandMenuLabels } from './labels.js';
import { ListMode } from './list.js';
import { RowPx } from './rows.js';
import { SearchBox, type SearchUse } from './search-box.js';
import { SentenceMode } from './sentence-mode.js';
import type { CommandMenuProps, FindScope } from './types.js';

export type { CommandMenuItem, CommandMenuPrefix } from '../types.js';
export {
  type CommandMenuFind,
  DefaultFindLabels,
  type FindAnswer,
  type FindGroup,
  type FindLabels,
  FindMostRows,
  type FindResult,
  type FindSource,
} from './find.js';
export { type CommandMenuLabels, DefaultCommandMenuLabels } from './labels.js';
export type {
  CommandFieldView,
  CommandFieldViewProps,
  CommandFormView,
  CommandMenuAssistant,
  CommandMenuProps,
  CommandViewProps,
  FindScope,
} from './types.js';

/**
 * The command menu (commands §5): a modal dialog over its positioned container (a scrim fills it; the content behind
 * stays visible for previews). Empty, it browses (Recent, groups, categories); typed, it searches; a command with
 * params opens as its sentence, which is the editor: the caret in the active field's token, the field's choices under
 * it, the params past the sentence in an Options fold. A command that ran closes it; a failure keeps the sentence open
 * with its error. Closing gives the focus back to what opened it.
 */
/** Kept free under it, px, where it stands clear of the sides. */
const Gutter = 16;

export function CommandMenu(props: CommandMenuProps) {
  const { manager } = props;
  // Open, the menu wants every command: lazy ones are made now and follow changes while it is open (commands §4.2).
  onCleanup(manager.want());
  // The words the assistant proposed the open sentence from, until it closes.
  const proposed = state<string | undefined>(undefined);
  // Its own sentence: the `done` of that invocation's run closes the menu, nothing else's (a key's, a host's, the run
  // that opened the menu; commands §5.1). Back to the list without a run, it is forgotten (the manager closes the
  // invocation before it reports, so a run's `done` is matched by its result).
  let sentence: CommandInvocation<any> | undefined;
  effect(manager.active, (a) => {
    if (!a) {
      proposed.set(undefined);
      if (sentence && sentence.state.value.result === undefined) sentence = undefined;
    } else sentence = a;
  });
  effect(manager.outcomes, (o) => {
    if (o.kind !== 'done' || !sentence || sentence.state.value.result !== o.result) return;
    sentence = undefined;
    props.onClose();
  });
  onCleanup(() => manager.close());
  const labels = { ...DefaultCommandMenuLabels, ...props.labels };
  // Find (commands §5.6): opened for it (`findMode`), moved to it by the app (`findMode`, a state), or by a source's
  // prefix in the initial text or typed in the list; back to the list with what is in the box, unless opened for find
  // alone.
  const find = props.find;
  // a find prefix never shadows the menu's own (`?` help included): refused here, where both are given
  if (find) {
    checkFindPrefixes(find.sources, [...(props.prefixes ?? []).map((p) => p.char), '?']);
    // its code, while the person reads the list; a load that fails is tried again by what needs it
    findLoader.load().catch(() => {});
  }
  const mode = find && typeof props.findMode === 'object' ? props.findMode : undefined;
  const opened = mode ? mode.value : (props.findMode as FindScope | undefined);
  const finding = state<Finding | undefined>(
    find && opened !== undefined
      ? { scope: opened }
      : find && props.initial && findSourceOf(find.sources, props.initial)
        ? { byPrefix: true }
        : undefined,
  );
  let box: SearchBox | undefined;
  // what the box starts with, also as an open command is left for the list
  let start = props.initial;
  if (mode)
    follow(mode, (scope, first) => {
      const now = finding.value;
      if (first || (scope === undefined ? !now || now.byPrefix : now?.scope === scope)) return;
      // a command open meanwhile is left for it
      start = '';
      if (scope !== undefined) manager.close();
      finding.set(scope === undefined ? undefined : { scope });
      box?.write('', true);
    });
  const toList = () => {
    start = '';
    finding.set(undefined);
    mode?.set(undefined);
  };
  // where the focus goes when what opened it went (a run removed it): the host's, else nowhere (commands §5.1)
  const fallback = () => props.returnFocus?.() ?? undefined;
  const restore = rememberFocus(fallback);
  // what opened it: under `passThrough` the focus may have gone to nothing (a press on the canvas leaves it on the
  // page's body), and closing gives it back there too (commands §5.1)
  const opener = deepActiveElement();
  let menu: HTMLElement | undefined;
  onCleanup(() => {
    const now = deepActiveElement();
    if (props.passThrough && (!now || now === now.ownerDocument.body)) {
      const to = opener?.isConnected ? opener : fallback();
      if (to?.isConnected) {
        to.focus({ preventScroll: true });
        return;
      }
    }
    restore(menu);
  });
  const anchored = props.placement === 'anchored' && props.anchor ? props.anchor : undefined;
  // centred on what it commands (`within`: a stage, else the scrim, which fills it), once laid out and at each resize
  const centre = (scrim: HTMLElement) => {
    if (anchored || !props.within) return;
    placeWhenLaid(
      () => ({
        scrim: scrim.getBoundingClientRect(),
        target: (props.within?.(scrim) ?? scrim).getBoundingClientRect(),
      }),
      (box) => {
        if (!menu) return;
        menu.style.position = 'absolute';
        menu.style.left = `${box.left}px`;
        menu.style.top = `${box.top}px`;
        menu.style.width = `${box.width}px`;
      },
      (retry) => requestAnimationFrame(retry),
      props.narrowBelow !== undefined ? { narrowBelow: props.narrowBelow } : {},
    );
  };
  // No taller than where it is, its list ending at a row (commands §5.1): again as the menu or what it is over changes
  // size. The list's most is written, not its height: what else the menu holds then says how tall it is.
  let listMost = 0;
  const fit = () => {
    const scrim = menu?.parentElement;
    if (!menu || !scrim?.clientHeight) return;
    const write = (name: string, px: number) => menu!.style.setProperty(name, `${px}px`);
    if (!anchored) {
      const gutter = menu.offsetLeft > 0 ? Gutter : 0;
      write('--msui-menu-room', Math.max(0, scrim.clientHeight - menu.offsetTop - gutter));
    }
    const list = menu.querySelector<HTMLElement>(`.${classes.list}`);
    if (!list) return;
    let others = 0;
    for (const el of menu.children) if (el !== list) others += (el as HTMLElement).offsetHeight;
    const content = getComputedStyle(list.querySelector(`.${classes.listContent}`)!);
    const padding = Number.parseFloat(content.paddingTop) + Number.parseFloat(content.paddingBottom);
    const most = Number.parseFloat(getComputedStyle(menu).maxHeight);
    if (!(most > 0)) return;
    const to = listRoom(most, others, RowPx, padding);
    if (to === listMost) return;
    // less room (a line came under the list): the highlighted row stays in sight
    const less = to < listMost;
    write('--msui-menu-list', (listMost = to));
    if (less) list.querySelector('[aria-selected="true"]')?.scrollIntoView?.({ block: 'nearest' });
  };
  return (
    <div
      class={props.passThrough ? `${classes.scrim} ${classes.through}` : classes.scrim}
      data-placement={anchored ? 'anchored' : props.within ? 'within' : undefined}
      ref={(scrim: HTMLElement) => {
        // after layout (the scrim connected, its stage sized); again whenever the scrim (the stage's size) changes
        if (props.within && !anchored) requestAnimationFrame(() => centre(scrim));
        observeResize(scrim, () => {
          centre(scrim);
          fit();
        });
      }}
      onPointerDown={(e) => {
        if (e.target === e.currentTarget) props.onClose();
      }}
    >
      <div
        class={classes.menu}
        role="dialog"
        // not modal while what is behind stays usable (`passThrough`): no aria-modal, no Tab trap
        aria-modal={props.passThrough ? undefined : 'true'}
        aria-label={labels.menu}
        // the mark a host finds the menu by, whatever its label (commands §5.1)
        data-msui-command-menu=""
        ref={(el: HTMLElement) => {
          menu = el;
          observeResize(el, fit);
          // Anchored: under its button, with it (commands §5.1, popover §1), once it is in the document.
          if (!anchored) return;
          const scope = getScope()!;
          queueMicrotask(() => {
            if (!el.isConnected) return;
            runInScope(scope, () =>
              // the person types in it: kept where it is while its button is out of sight
              float(el, { anchor: anchored, gap: 0, away: () => {}, gone: () => props.onClose() }),
            );
          });
        }}
        onKeyDown={(e) => {
          // an IME's keys are the composition's, its Escape too (commands §5.1)
          if (e.isComposing || e.key === 'Process') return;
          if (!props.passThrough) trapTab(e, e.currentTarget);
          // Escape anywhere in the menu not taken by what has the focus (a select's list) closes it.
          if (e.key !== 'Escape' || e.defaultPrevented) return;
          e.preventDefault();
          e.stopPropagation();
          props.onClose();
        }}
      >
        <Show
          when={manager.active}
          fallback={() => {
            box = new SearchBox(start);
            return (
              <Searching
                {...props}
                box={box}
                labels={labels}
                finding={finding}
                onPropose={(t) => proposed.set(t)}
                onFind={() => finding.set({ byPrefix: true })}
                {...(mode || props.findMode === undefined ? { onBack: toList } : {})}
                // a command picked in the list may have moved the menu to find: it stays
                onListClose={() => finding.value || props.onClose()}
              />
            );
          }}
        >
          {(invocation) => (
            <SentenceMode
              manager={manager}
              labels={labels}
              invocation={invocation}
              proposed={proposed.asReadonly}
              onClose={props.onClose}
              {...(props.direct ? { direct: true } : {})}
              {...(props.openIn ? { openIn: props.openIn } : {})}
              {...(props.forms?.[invocation.command.id] ? { form: props.forms[invocation.command.id] } : {})}
              {...(props.options ? { options: props.options } : {})}
              {...(props.fieldViews ? { fieldViews: props.fieldViews } : {})}
            />
          )}
        </Show>
      </div>
    </div>
  );
}

/** In find: what it asks (`findMode`), or by the prefix typed. */
type Finding = { readonly scope?: FindScope; readonly byPrefix?: boolean };

/** The search: its one box, over the command list or find. */
function Searching(
  props: Omit<CommandMenuProps, 'labels'> & {
    box: SearchBox;
    labels: CommandMenuLabels;
    finding: State<Finding | undefined>;
    onPropose(words: string): void;
    onFind(): void;
    onBack?(): void;
    onListClose(): void;
  },
) {
  const { box, manager, finding } = props;
  const browsed = state<string | undefined>(props.group);
  queueMicrotask(() => box.input.focus());
  return (
    <>
      <div class={classes.head} data-find={derive(finding, (f) => (f ? '' : undefined))}>
        <span class={classes.headSlot}>
          <Icon name={lucideSearch} />
        </span>
        <span class={classes.headLine}>
          <For each={derive([finding, browsed, manager.groups], (f, g) => (f ? [] : manager.groupPath(g)))}>
            {(g) => (
              <button
                type="button"
                class={classes.crumb}
                onClick={() => {
                  browsed.set(g.id);
                  box.write('', true);
                  box.input.focus();
                }}
              >
                {g.title}
                <Icon name={lucideChevronRight} />
              </button>
            )}
          </For>
          {box.input}
        </span>
      </div>
      <Show
        when={finding}
        fallback={() => <ListMode {...props} browsed={browsed} onClose={props.onListClose} onFind={props.onFind} />}
      >
        {(f) => (
          <FindUnderBox
            box={box}
            find={props.find!}
            finding={f}
            onClose={props.onClose}
            {...(props.onBack ? { onBack: props.onBack } : {})}
          />
        )}
      </Show>
    </>
  );
}

/** Find under the box: its line (a hint, a parse error), then its answers once their code is there (`find-load.ts`). */
function FindUnderBox(props: {
  box: SearchBox;
  find: CommandMenuFind<any>;
  finding: Finding;
  onBack?(): void;
  onClose(): void;
}) {
  const { box, find, finding } = props;
  const { sources } = find;
  const labels = { ...DefaultFindLabels, ...find.labels };
  const scope = typeof finding.scope === 'string' ? finding.scope : undefined;
  const ask = (t: string) => askFind(find, labels, t, scope);
  const asks = derive(box.query, ask);
  const noteId = `${box.listId}-note`;
  const text = document.createTextNode('');
  const note = (
    <p id={noteId} class={classes.note}>
      {text}
    </p>
  ) as HTMLElement;
  watch([asks], () => {
    setText(text, asks.value.note);
    setAttr(note, 'data-error', asks.value.error !== undefined ? '' : undefined);
  });
  const loaded = state(findLoader.value);
  const failed = state(false);
  const live = getScope()!;
  const load = () => {
    if (loaded.value) return;
    failed.set(false);
    findLoader.load().then(
      (m) => live.disposed || loaded.set(m),
      () => live.disposed || failed.set(true),
    );
  };
  // while its code loads, a search is under way (commands §5.6)
  const waiting = derive([asks, loaded, failed], (a, m, f) =>
    a.query && !a.error && !m && !f ? labels.searching : '',
  );
  // once it is there what is said is the search's own
  const said = state('');
  effect(waiting, (t) => loaded.value || said.set(t));
  let entered = false;
  const use: SearchUse = {
    label: labels.find,
    placeholder: derive(box.text, (t) => {
      const from = ask(t).sources;
      return from.length === 1 && sources.length > 1 ? labels.placeholderIn(from[0].title) : labels.placeholder;
    }),
    describedBy: state(noteId),
    said,
    typed: (t) => {
      entered = false;
      if (failed.value) load();
      if (finding.byPrefix && !findSourceOf(sources, t)) props.onBack?.();
    },
    enter: () => {
      entered = true;
    },
    key: (e) => {
      const t = box.input.value;
      if (e.key === 'Escape' && ask(t).query) {
        // the query cleared first, a prefix kept (still in find); with no query, Escape is the menu's (commands §5.6)
        e.stopPropagation();
        box.write(findSourceOf(sources, t)?.prefix ?? '', true);
        return true;
      }
      if (e.key !== 'Backspace' || t || !props.onBack) return false;
      props.onBack();
      return true;
    },
  };
  box.use(use);
  load();
  return (
    <>
      {note}
      <Show when={failed}>
        {() => (
          <p class={classes.message} role="alert">
            {labels.notLoaded}
          </p>
        )}
      </Show>
      <Show when={derive(waiting, (t) => t !== '')}>
        {() => (
          <p class={classes.empty} data-find-status="">
            {waiting}
          </p>
        )}
      </Show>
      <Show when={loaded}>
        {({ FindMode }) => (
          <FindMode
            box={box}
            use={use}
            find={find}
            labels={labels}
            asks={asks as ReadonlyState<ReturnType<typeof ask>>}
            entered={entered}
            onClose={props.onClose}
          />
        )}
      </Show>
    </>
  );
}
