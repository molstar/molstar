/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, isState, listen, type ReadonlyState } from '@molstar/core/reactive';
import { type Action, type ActionSource, isCommandAction, readAction } from '../components/action/action.js';
import { Button } from '../components/button/button.js';
import { wholeWords } from '../components/cut-text/cut-lines.js';
import { CutMiddle } from '../components/cut-text/cut-middle.js';
import { writeCutText } from '../components/cut-text/cut.js';
import { Glyph } from '../components/icon/glyph.js';
import { lucideLoaderCircle } from '../components/icon/_generated/lucide/loader-circle.js';
import { lucideX } from '../components/icon/_generated/lucide/x.js';
import {
  announce,
  type Child,
  DomHost,
  effect,
  For,
  focusables,
  follow,
  type MaybeReactive,
  onCleanup,
  requireScope,
  restartable,
  restPlace,
  Show,
  setAttr,
  setShown,
  setStyle,
  watch,
} from '../dom/index.js';
import { oneLine } from '@molstar/core/util/line-of-words';
import { inputRest } from '../input/rest.js';
import { LogAll, LogProblems } from '../log/log-model.js';
import { LogKindIcons } from '../log/log-icons.js';
import { held as held2, state } from '../state.js';
import { classes } from './_generated/status-line.module.css.js';
import { focusBack, keepFocus } from './focus.js';
import { DefaultStatusLabels, type StatusLabels } from './status-labels.js';
import { fitCompact, isCut } from '../components/action-bar/fit-compact.js';
import type { StatusKind, StatusMessage, StatusModel, StatusTask } from './status-model.js';

// The status views' text lives in a module of its own (no styles): a part that needs only the words does not load the
// status line's.
export { DefaultStatusLabels, type StatusLabels } from './status-labels.js';

export interface StatusLineProps {
  status: StatusModel;
  /** Reads a message's actions that name a command (action §2): the app's command manager. */
  source?: ActionSource;
  /**
   * The message was clicked: the app opens its log (the log's filter is set first: the problems for an error, else
   * everything; and its entry is read whole there, `LogModel.read`). Without it the message is not a button.
   */
  onOpenLog?(kind: StatusKind): void;
  /**
   * A task's pill was pressed: the app shows its `TaskList` (a view to open, or by `at`, the pill), which gives the task's
   * row the focus, and the pill again on Escape (`StatusModel.showTask`, asked here). Without it a pill is not a button.
   */
  onTask?(id: string, at: HTMLElement): void;
  /** Under the tasks (an agent's turn as a `StatusPill`). */
  after?: Child;
  /**
   * Which messages this line shows (status §2), when the app has several lines (one a pane): `id`, the messages of
   * that scope (`post(…, { scope })`); `rest`, the messages without one, the tasks, and what is said (`spoken`, by
   * the announcer: one line in the app takes it). No scope: everything (one line in the app).
   */
  scope?: { readonly id?: string; readonly rest?: boolean };
  /**
   * Where the focus goes when the message goes with it (its ✕, an action that dismisses it), found from the
   * line: a stage's canvas (`stageCanvas` of `stage/stage-canvas`), a document. None: the line's next focusable part
   * (status §1).
   */
  returnFocus?(line: HTMLElement): HTMLElement | null | undefined;
  labels?: Partial<StatusLabels>;
  class?: string;
}

/**
 * The status line (status §2): what is said (`spoken`, by the announcer: dom §7), the message on show, the running tasks (a pill
 * each, made once per id), then `after`. A column growing upward from the bottom: the app places it (a stage's
 * bottom-left slot).
 */
export function StatusLine(props: StatusLineProps) {
  const { status } = props;
  const labels = { ...DefaultStatusLabels, ...props.labels };
  const openLog = props.onOpenLog
    ? (m: StatusMessage, at: HTMLElement) => {
        const { log } = status;
        log.setFilter(m.kind === 'error' ? LogProblems : LogAll);
        log.setQuery('');
        // one shown only (id below zero) was logged by what failed, in the same words
        log.read(m.id > 0 ? m.id : log.latest(m.text)?.id, focusBack(at));
        props.onOpenLog?.(m.kind);
      }
    : undefined;
  const scope = props.scope;
  // The line that speaks and shows the tasks: the only one, or the one taking the rest (nothing said twice).
  const home = !scope || !!scope.rest;
  const mine = scope
    ? derive(status.current, (m) =>
        m && (m.scope === undefined ? !!scope.rest : m.scope === scope.id) ? m : undefined,
      )
    : status.current;
  // said by the announcer (dom §7): each change, not what was said before the line was made
  if (home) {
    const owner = requireScope('StatusLine');
    follow(status.spoken, (text, first) => !first && announce(short(text), { scope: owner, from: line }));
  }
  let line: HTMLElement | undefined;
  const next = () => (line ? (props.returnFocus?.(line) ?? focusables(line)[0]) : undefined);
  // the last input followed between messages too: one that comes under a resting pointer is known as such (input §1)
  inputRest();
  return (
    <div
      class={props.class ? `${classes.status} ${props.class}` : classes.status}
      ref={(el: HTMLElement) => (line = el)}
    >
      <Show when={mine}>
        {(m) => {
          const pill = (
            <StatusPill
              kind={m.kind}
              icon={<Glyph glyph={LogKindIcons[m.kind]} />}
              text={m.text}
              detail={m.detail}
              actions={m.actions}
              source={props.source}
              onCommand={() => status.dismiss(m.id)}
              // a message that fades (not an error) shows its time as the ring around its first action, held with the
              // model's timer
              countdown={m.ms}
              onHold={(held) => status.hold(m.id, held)}
              tip={openLog ? (m.kind === 'error' ? labels.showProblems : labels.showLog) : undefined}
              onClick={openLog ? (at) => openLog(m, at) : undefined}
              // An error stays until its ✕ (the others fade, the model's timer); a message that offers an action (Undo,
              // Restore, Retry) has its ✕ too, after the actions, so it goes on a press there only (status §1)
              onDismiss={m.kind === 'error' || m.actions?.length ? () => status.dismiss(m.id) : undefined}
              labels={labels}
            />
          ) as HTMLElement;
          keepFocus(pill, (was) => afterMessage(pill, line, was, next));
          return pill;
        }}
      </Show>
      {home ? <TaskPills status={status} labels={labels} onTask={props.onTask} next={next} /> : null}
      {props.after}
    </div>
  );
}

/**
 * What takes the focus of a message's pill that went with it (status §2: its ✕, an action that dismissed it): the
 * message that replaced it, if one did (a Retry failing anew: its button of the same words, else its first action),
 * else `next()`.
 */
function afterMessage(
  pill: HTMLElement,
  line: HTMLElement | undefined,
  was: HTMLElement | undefined,
  next: () => HTMLElement | null | undefined,
): HTMLElement | null | undefined {
  const words = was?.textContent || was?.getAttribute('aria-label');
  const replaced = [...(line?.querySelectorAll<HTMLElement>(`.${classes.pill}[data-kind]`) ?? [])].find(
    (p) => p !== pill,
  );
  const parts = replaced ? focusables(replaced) : [];
  const actions = parts.filter((b) => !b.classList.contains(classes.main) && !b.classList.contains(classes.button));
  const same = parts.find((b) => (b.textContent || b.getAttribute('aria-label')) === words);
  return same ?? actions[0] ?? parts[0] ?? next();
}

export interface StatusPillProps {
  icon: Child;
  text: MaybeReactive<string>;
  /** Said after the text, muted (what to do; how long it took). */
  detail?: string;
  /** What follows the text (a state, a progress bar). */
  after?: Child;
  /** What the message offers (Retry, Show): quiet buttons after the body, before the ✕ (status §2). */
  actions?: readonly Action[];
  /** Reads the actions that name a command (action §2). */
  source?: ActionSource;
  /** One of the actions that names a command was pressed (its message goes; an own action's `run` says so itself). */
  onCommand?(): void;
  /** The message's kind (its color). */
  kind?: StatusKind;
  /** The clickable body's tooltip ("Show the log"). */
  tip?: string;
  /** The clickable body's accessible name, when its text is not. */
  label?: string;
  onClick?(at: HTMLElement): void;
  onDismiss?(): void;
  /** Its text (`dismiss`: the ✕'s name and tooltip). */
  labels?: Partial<StatusLabels>;
  /**
   * Dismissed on its own after this many ms (a finished turn), the ring around its first action draining the time left; the pointer
   * over the line (moved there: input §1) or the focus in it holds the time. Undefined: it stays.
   */
  autoDismiss?: MaybeReactive<number | undefined>;
  /**
   * The time a message has before it goes (ms), when its owner keeps the timer (a status model's fade, a bar's Restore):
   * a subtle ring around its first action (Undo, Restore) runs out over it (none without an action: the time still
   * runs); `onHold` tells when the pointer or the focus holds it.
   */
  countdown?: MaybeReactive<number | undefined>;
  /** The pointer is over the line or the focus in it (true), or gone (false): its owner holds the timer meanwhile. */
  onHold?(on: boolean): void;
}

/**
 * One line of the status column (status §2): an icon, its text, its detail (muted), what follows, its actions, and a
 * ✕; the body is a button when `onClick` is given. With `autoDismiss` or `countdown`, its time runs out as a ring around its first action
 * (status §2), held while hovered or focused.
 */
export function StatusPill(props: StatusPillProps) {
  const dismiss = props.labels?.dismiss ?? DefaultStatusLabels.dismiss;
  // The time left, held while the pointer is over the line or the focus is in it. The timer is the scope's (dom §6):
  // paused with hidden UI, gone with the line.
  let left = 0;
  let since = 0;
  let held = false;
  let running = false;
  const ring = state<number | undefined>(undefined);
  const timer = restartable(() => {
    running = false;
    props.onDismiss?.();
  });
  const run = () => {
    timer.cancel();
    running = false;
    if (held || left <= 0) return;
    since = DomHost.now();
    running = true;
    timer.start(left);
  };
  const rest = inputRest();
  let pill: HTMLElement | undefined;
  const hold = (on: boolean) => {
    if (on === held) return;
    held = on;
    // the ring's pause from the same state as the timer (a touch's sticky :hover would hold the band, not the time)
    if (pill) setAttr(pill, 'data-held', on ? '' : false);
    props.onHold?.(on);
    if (on) {
      if (running) left -= DomHost.now() - since;
      timer.cancel();
      running = false;
    } else run();
  };
  if (props.autoDismiss !== undefined && props.onDismiss) {
    effect(props.autoDismiss, (ms) => {
      left = ms ?? 0;
      ring.set(ms);
      run();
    });
    onCleanup(() => timer.cancel());
  }
  // the time left, drawn as a ring around the first action (none without one: the time still runs)
  const countdown = derive([ring, held2(props.countdown, undefined)], (r, b) => r ?? b);
  // one line, whatever the text holds (status §2)
  const given = props.text;
  const text = typeof given === 'string' ? short(given) : derive(held2(given, ''), short);
  const detail = props.detail && short(props.detail);
  const words = (
    <span class={classes.message} data-tip-part="">
      {wholeWords(text)}
      {/* A space between them: one sentence for a reader (the body's name), the margin for the eye. */}
      {detail ? ' ' : null}
      {detail ? <span class={classes.detail}>{wholeWords(detail)}</span> : null}
    </span>
  ) as HTMLElement;
  const body = (
    <>
      {props.icon}
      {words}
      {props.after ?? null}
    </>
  );
  // One line (status §2): where its words do not fit beside its actions' words, the actions with an icon drop theirs
  // first (icon only, `data-compact`: the label still their name and tip); then its own are cut. Measured as the
  // selection's summary (`fitCompact`).
  const compact = state(false);
  const action = (a: Action, first: boolean) => {
    const read = readAction(a, props.source);
    const now = derive([...read.sources], () => read.now());
    const press = (at?: HTMLElement) => {
      read.press(at);
      if (isCommandAction(a)) props.onCommand?.();
    };
    const button = () => (
      <Button
        action={{ ...read, press }}
        size="sm"
        class={classes.pillAction}
        data-has-icon={derive(now, (n) => (n?.icon ? '' : undefined))}
        aria-label={derive(now, (n) => (n?.icon ? n.label : undefined))}
        // its words on it, the tip says no more; icon only, its name
        title={derive([now, compact], (n, c) => (n?.icon && c ? n.label : ''))}
      >
        <span class={classes.actionLabel}>{derive(now, (n) => n?.label ?? '')}</span>
      </Button>
    );
    if (!first) return button();
    // its time, a subtle ring running around its first action (Undo): the countdown where the hand goes
    return (
      <Show when={derive(now, (n) => !!n)}>
        {() => (
          <span class={classes.timed}>
            {button()}
            <Show when={countdown}>
              {(ms) => (
                <svg class={classes.ring} aria-hidden="true" style={{ '--msui-countdown': `${ms}ms` }}>
                  <rect x="0.75" y="0.75" rx="5" pathLength="100" />
                </svg>
              )}
            </Show>
          </span>
        )}
      </Show>
    );
  };
  const sayCut = () => {
    const main = words.parentElement;
    if (!main) return;
    const tip = isCutBelow(words) ? [words.textContent, props.tip].filter((x) => !!x).join(' · ') : props.tip;
    setAttr(main, 'data-tip', tip);
  };
  const el = (
    <span
      class={classes.pill}
      data-kind={props.kind}
      // a notice with an action keeps a stage's chrome awake (stage §2, Idle)
      data-msui-stage-awake={props.actions?.length ? '' : undefined}
      ref={(el: HTMLElement) => (pill = el)}
      // a message that came under a resting pointer keeps its time until the pointer moves (input §1)
      // cut, its tip has the words whole (the tip layer reads it after this, and by itself sees cuts across only)
      onPointerOver={sayCut}
      onPointerEnter={(e) => rest.over(e.currentTarget as Element, () => hold(true))}
      onPointerLeave={() => hold(false)}
      onFocusIn={() => {
        sayCut();
        hold(true);
      }}
      onFocusOut={(e: FocusEvent) => {
        if (!(e.currentTarget as Element).contains(e.relatedTarget as Node | null)) hold(false);
      }}
    >
      {props.onClick ? (
        <button
          type="button"
          class={classes.main}
          data-tip={props.tip}
          data-tip-overflow={props.tip === undefined ? '' : undefined}
          aria-label={props.label}
          onClick={(e) => props.onClick?.(e.currentTarget as HTMLElement)}
        >
          {body}
        </button>
      ) : (
        <span class={classes.main} data-tip-overflow="">
          {body}
        </span>
      )}
      {props.actions?.map((a, i) => action(a, i === 0)) ?? null}
      {props.onDismiss ? (
        <button
          type="button"
          class={classes.button}
          aria-label={dismiss}
          data-tip={dismiss}
          onClick={() => props.onDismiss?.()}
        >
          <Glyph glyph={lucideX} />
        </button>
      ) : null}
    </span>
  ) as HTMLElement;
  if (props.actions?.some((a) => a.icon || isCommandAction(a))) {
    const refit = fitCompact(el, () => !isCut(el) && !isCut(words) && !isCutBelow(words), compact);
    refit();
    // again when its words change (and when its room does: `fitCompact`); a listener, not a render of the line's
    if (isState(props.text)) onCleanup(listen(props.text, refit));
  }
  // nothing to press opens the whole of it: while cut, the keyboard stops at it, and its tip has the words (status §2)
  if (!props.onClick) {
    const main = words.parentElement!;
    const stop = () => setAttr(main, 'tabindex', isCutBelow(words) ? '0' : false);
    const refit = fitCompact(words, () => (stop(), true), state(false));
    refit();
    if (isState(props.text)) onCleanup(listen(props.text, refit));
  }
  return el;
}

/** The words past its one line are below it, out of sight (`-webkit-line-clamp`). */
const isCutBelow = (el: HTMLElement) => el.scrollHeight > el.clientHeight + 1;

/** The most characters of a message its line, its tip and the announcer give: a server's whole answer is the log's. */
const LongestSaid = 400;
const short = (text: string) => oneLine(text, LongestSaid);

/**
 * The status line's tasks, a pill each following its task by id: a task's record is replaced on every progress event,
 * and a pill made anew would restart its spinner and replace its Cancel under a press (status §2).
 */
export function TaskPills(props: {
  status: StatusModel;
  labels?: Partial<StatusLabels>;
  onTask?(id: string, at: HTMLElement): void;
  /** What takes the focus of a pill that ended with it. */
  next?(): HTMLElement | null | undefined;
}) {
  const { status } = props;
  const onTask = props.onTask
    ? (id: string, at: HTMLElement) => {
        status.showTask(id, focusBack(at));
        props.onTask?.(id, at);
      }
    : undefined;
  const places = state<readonly string[]>([]);
  watch([status.taskIds], () => places.set(placesOf(places.value, status.taskIds.value)));
  return (
    <For each={places}>
      {(id) =>
        id.startsWith(Gap) ? (
          <span class={classes.gap} aria-hidden="true" />
        ) : (
          <TaskPill
            task={status.task(id)}
            parts={status.parts(id)}
            part={(p) => status.task(p)}
            labels={props.labels}
            onTask={onTask}
            next={props.next}
          />
        )
      }
    </For>
  );
}

/** The place a task left under another's (a task's id has no such start). */
const Gap = '\0gap:';

/**
 * The tasks' places, top to bottom (status §2): each stays where it is until it ends. A new one takes a place left empty,
 * the lowest first, else goes on top (the line grows upward from its foot); one that ended leaves its place empty while
 * another is above it.
 */
function placesOf(before: readonly string[], ids: readonly string[]): readonly string[] {
  const now = new Set(ids);
  const out = before.map((id) => (id.startsWith(Gap) || now.has(id) ? id : `${Gap}${id}`));
  const placed = new Set(out);
  for (const id of ids) {
    if (placed.has(id)) continue;
    let free = out.length - 1;
    while (free >= 0 && !out[free].startsWith(Gap)) free--;
    if (free < 0) out.unshift(id);
    else out[free] = id;
  }
  const first = out.findIndex((id) => !id.startsWith(Gap));
  return first < 0 ? [] : out.slice(first);
}

/**
 * One task, two lines: its label (a long one cut in its middle, whole in its tip), under it what it does now, its
 * progress and its parts (status §2: a load's download, parse), one made per id. Made once; one render writes it and
 * whether it can be cancelled (its Cancel named after it: `StatusLabels.cancel`).
 */
export function TaskPill(props: {
  task: ReadonlyState<StatusTask | undefined>;
  /** Its parts' ids, and a part's record by id (the model's `parts`, `task`). */
  parts?: ReadonlyState<readonly string[] | undefined>;
  part?: (id: string) => ReadonlyState<StatusTask | undefined>;
  labels?: Partial<StatusLabels>;
  /** Its press (status §2): a button named by the task, not by its progress. */
  onTask?(id: string, at: HTMLElement): void;
  /** What takes the focus when the task ends with it in its pill. */
  next?(): HTMLElement | null | undefined;
}) {
  const { task } = props;
  const progressText = props.labels?.progress ?? DefaultStatusLabels.progress;
  const parts =
    props.parts && props.part
      ? (() => {
          const ids = derive(props.parts, (p) => p ?? NoParts);
          const part = props.part;
          return (
            <Show when={derive(ids, (p) => p.length > 0)}>
              {() => (
                <span class={classes.parts}>
                  <For each={ids}>{(id) => <TaskPart task={part(id)} progress={progressText} />}</For>
                </span>
              )}
            </Show>
          );
        })()
      : null;
  const cancelLabel = props.labels?.cancel ?? DefaultStatusLabels.cancel;
  // the task's progress in words beside its label: its `detail`, else the share done; none while indeterminate and silent
  const wordsEl = (<span class={classes.words} data-tip-part="" />) as HTMLElement;
  const fill = (<span class={classes.fill} />) as HTMLElement;
  const bar = (
    <span class={classes.progress} role="progressbar" aria-valuemin="0" aria-valuemax="100">
      {fill}
    </span>
  ) as HTMLElement;
  // Hidden by its attribute, not removed: whether a task can be cancelled may change as it runs. Once it could, its ✕
  // stays where it is, with its focus and its name, inert while it can not. The click reads the task's latest `abort`.
  let isCancellable = false;
  const cancel = (
    <button type="button" class={classes.button} onClick={() => task.value?.abort?.()}>
      <Glyph glyph={lucideX} />
    </button>
  ) as HTMLElement;
  // Its press lies under its text, named by the task alone: a name with the progress in it would be said at every step
  // while it has the focus, and what is in a button is not read as parts of its own (the bar, the words).
  const { onTask } = props;
  const tip = props.labels?.showTasks ?? DefaultStatusLabels.showTasks;
  const open = onTask ? ((<button type="button" class={classes.open} data-tip={tip} />) as HTMLElement) : undefined;
  // (its verb whole: "Loading a-long-…-name.cif")
  const label = (
    <CutMiddle
      text={derive(task, (t) => t?.label ?? '')}
      keep={12}
      part
      class={classes.text}
      aria-hidden={onTask ? 'true' : undefined}
    />
  ) as HTMLElement;
  const root = (
    <span class={classes.pill} data-task={derive(task, (t) => t?.id ?? '')}>
      <span
        class={classes.main}
        data-press={onTask ? '' : undefined}
        data-tip={onTask ? tip : undefined}
        data-tip-overflow={onTask ? undefined : ''}
        onClick={onTask ? () => task.value && onTask(task.value.id, root) : undefined}
      >
        {open ?? null}
        <Glyph glyph={lucideLoaderCircle} class={classes.spin} />
        {label}
        <span class={classes.phase}>
          {wordsEl}
          {parts}
          {bar}
        </span>
      </span>
      {cancel}
    </span>
  ) as HTMLElement;
  keepFocus(root, () => props.next?.());
  restPlace(cancel);
  watch([task], () => {
    // Gone (the list drops its pill in the same flush): what it showed last stays.
    const t = task.value;
    if (!t) return;
    const percent = Math.round((t.progress ?? 0) * 100);
    if (open) setAttr(open, 'aria-label', t.label);
    const said = t.detail ?? (t.progress === undefined ? '' : progressText(percent));
    writeCutText(wordsEl, said);
    setShown(wordsEl, said !== '');
    setShown(bar, t.progress !== undefined);
    setStyle(fill, 'width', `${percent}%`);
    setAttr(bar, 'aria-valuenow', t.progress === undefined ? undefined : String(percent));
    setAttr(bar, 'aria-label', t.label);
    isCancellable ||= !!t.abort;
    setAttr(cancel, 'hidden', !isCancellable);
    setAttr(cancel, 'aria-disabled', isCancellable && !t.abort ? 'true' : undefined);
    if (!t.abort) return;
    const name = cancelLabel(t.label);
    setAttr(cancel, 'aria-label', name);
    setAttr(cancel, 'data-tip', name);
  });
  return root;
}

const NoParts: readonly string[] = [];

/** A task's part in its pill: its label and, when known, its progress; made once, its text following its record. */
function TaskPart(props: { task: ReadonlyState<StatusTask | undefined>; progress: (percent: number) => string }) {
  const el = (<span class={classes.part} data-tip-part="" />) as HTMLElement;
  watch([props.task], () => {
    const t = props.task.value;
    if (!t) return;
    writeCutText(el, t.progress === undefined ? t.label : `${t.label} ${props.progress(Math.round(t.progress * 100))}`);
  });
  return el;
}
