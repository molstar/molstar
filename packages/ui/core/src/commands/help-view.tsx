/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, KeyedSelector, type ReadonlyState } from '@molstar/core/reactive';
import { Button } from '../components/button/button.js';
import { Icon } from '../components/icon/icon.js';
import { Select } from '../components/select/select.js';
import { announce, type Child, For, follow, requireScope, Show, timeout } from '../dom/index.js';
import { ViewEmpty, ViewHeading, ViewStack } from '../components/view/blocks.js';
import { classes } from './_generated/help-view.module.css.js';
import { chordFromEvent, chordId, chordKeys, type KeyChord } from '../keys/keys.js';
import type { InputBinding, InputBindingGroup, InputBindingTable, KeyArea, KeysModel } from './keys-model.js';
import type { CommandDefinition } from './types.js';

export type { InputBinding, InputBindingGroup, InputBindingTable } from './keys-model.js';

/** Help's words (commands §6.6): strings, or functions for what names a command or a key. */
export interface HelpLabels {
  /** The conflicts' section (its accessible name). */
  readonly conflicts: string;
  /**
   * After a conflict's keys: the commands on them, the one that runs first (commands §6.4), and their scope (undefined:
   * global).
   */
  readonly conflict: (commands: readonly string[], scope: string | undefined) => string;
  /** After a shadowed key: the command that runs inside its scope, the scope (as `scope` says it), the others. */
  readonly shadow: (runs: string, scope: string, shadowed: readonly string[]) => string;
  /** A key scope as an area's heading says it after the area (undefined: global, nothing said). */
  readonly scope: (scope: string) => string | undefined;
  /** A key context, by its title (`contexts.contextTitle`), as a row or an area's heading says it ("in Recording"). */
  readonly inContext: (title: string) => string;
  /** The section of the contexts an app registered, with their captions. */
  readonly contexts: string;
  /** The input column's header of a bindings table. */
  readonly input: string;
  /** Nothing the search takes. */
  readonly noMatch: string;
  readonly clearSearch: string;
  readonly everywhere: string;
  readonly commands: string;
  readonly changeKeys: string;
  /** The keyless commands' choice: its accessible name and its placeholder. */
  readonly giveKey: string;
  readonly giveKeyPlaceholder: string;
  readonly resetAll: string;
  readonly noKey: string;
  readonly or: string;
  readonly change: string;
  readonly changeTip: (command: string) => string;
  readonly add: string;
  readonly addTip: (command: string) => string;
  readonly clear: string;
  readonly clearTip: (command: string) => string;
  readonly reset: string;
  readonly resetTip: (command: string) => string;
  /** The recorder's accessible name. */
  readonly recorder: (command: string) => string;
  readonly recorderText: string;
  /** The default keys that work everywhere (an app's `global` replaces them). */
  readonly closeAction: string;
  readonly nextControl: string;
}

export const DefaultHelpLabels: HelpLabels = {
  conflicts: 'Shortcut conflicts',
  conflict: (commands, scope) =>
    ` is used by ${commands.join(' and ')}${scope ? ` (in ${scope})` : ''}: ${commands[0]} runs, as only the first that can run takes it.`,
  shadow: (runs, scope, shadowed) => ` runs ${runs} ${scope}, ${shadowed.join(' and ')} elsewhere.`,
  scope: (scope) =>
    scope === 'global' ? undefined : scope === 'canvas' ? 'on the canvas' : `in ${scope.replace(/^panel:/, '')}`,
  inContext: (title) => `in ${title}`,
  contexts: 'Contexts',
  input: 'Input',
  noMatch: 'No key or command matches.',
  clearSearch: 'Clear the search',
  everywhere: 'Everywhere',
  commands: 'Commands',
  changeKeys: 'Change keys',
  giveKey: 'Give a key to a command',
  giveKeyPlaceholder: 'Give a key to…',
  resetAll: 'Reset all',
  noKey: 'no key',
  or: 'or',
  change: 'Change',
  changeTip: (c) => `Change the key of ${c}`,
  add: 'Add',
  addTip: (c) => `Add another key to ${c}`,
  clear: 'Clear',
  clearTip: (c) => `Remove the key of ${c}`,
  reset: 'Reset',
  resetTip: (c) => `Back to the default key of ${c}`,
  recorder: (c) => `Press the new keys for ${c}; Escape cancels`,
  recorderText: 'Press keys…',
  closeAction: 'Close a menu, a card or a dialog',
  nextControl: 'Next control',
};

/** The keys that work everywhere unless an app says otherwise. */
const defaultGlobalKeys = (l: HelpLabels): readonly InputBinding[] => [
  { action: l.closeAction, input: ['Esc'] },
  { action: l.nextControl, input: ['Tab'], or: ['Shift', 'Tab'] },
];

/** What the search reads of a binding: its action and its inputs. */
const bindingText = (b: InputBinding) => `${b.action} ${b.input.join(' ')} ${(b.or ?? []).join(' ')}`;

/** A group the search narrows: whole when its title takes the search, else its bindings that do. */
function narrowGroup(model: KeysModel<any>, g: InputBindingGroup): InputBindingGroup | undefined {
  if (model.matches(g.title)) return g;
  const bindings = g.bindings.filter((b) => model.matches(bindingText(b)));
  return bindings.length ? { title: g.title, bindings } : undefined;
}

/** A table the search narrows: whole when its title takes the search, else its rows whose input or actions do. */
function narrowTable(model: KeysModel<any>, t: InputBindingTable): InputBindingTable | undefined {
  if (model.matches(t.title)) return t;
  const rows = t.rows.filter((r) =>
    model.matches(`${r.input.join(' ')} ${r.actions.map((a, i) => (a ? `${t.modes[i]} ${a}` : '')).join(' ')}`),
  );
  return rows.length ? { ...t, rows } : undefined;
}

type Given<T> = readonly T[] | ReadonlyState<readonly T[]>;
const stateOf = <T,>(v: Given<T> | undefined): ReadonlyState<readonly T[]> | undefined =>
  v === undefined || Array.isArray(v) ? undefined : (v as ReadonlyState<readonly T[]>);

/**
 * Help (commands §6.6): shortcut conflicts first (naming the one that runs), an app's prose (`intro`), its bindings as
 * tables by mode and as groups, the keys that work everywhere, then the commands with a key by area and scope. The
 * model's search (`keys.query`, the view's toolbar sets it) narrows all of it, the intro included (the app's `intro`
 * reads the query itself); nothing taken says so. "Change keys" records, adds, clears or resets a command's key, or
 * gives one to a command without; a polite live region says what each did. The state and every change, and what a
 * change says (`KeysLabels`), are the `keys` model's (DOM-free); this renders it, in a view's body (no scroll of its
 * own, styles §8.4).
 */
export function HelpView(props: {
  /** The keys over the app's command manager (`new KeysModel(commands, { labels })`): an agent or a test drives it. */
  keys: KeysModel<any>;
  bindings?: Given<InputBindingGroup>;
  /** Bindings as tables by mode (a canvas's clicks in each mode). */
  tables?: Given<InputBindingTable>;
  /** The keys that work everywhere (the app's command menu key, Help's own); default Esc and Tab. */
  global?: readonly InputBinding[];
  intro?: () => Child;
  /** Whether the intro has something the search takes (default: shown only with no search). */
  introMatches?: ReadonlyState<boolean>;
  labels?: Partial<HelpLabels>;
}) {
  const l = { ...DefaultHelpLabels, ...props.labels };
  const model = props.keys;
  // what a change did, said by the announcer (dom §7)
  const owner = requireScope('HelpView');
  let view: HTMLElement | undefined;
  follow(model.said, (t, first) => !first && announce(t, { scope: owner, from: view }));
  const contexts = model.manager.contexts;
  const shownContexts = derive([contexts.registered, model.query], (list) => {
    const taken = list.filter((c) => model.matches(`${c.title} ${c.caption ?? ''}`));
    return taken.length ? taken : undefined;
  });
  // the contexts' titles too: a conflict and a shadow name them
  const conflicts = derive([model.conflicts, model.shadows, model.manager.contexts.registered], (c, sh) =>
    c.length || sh.length ? { conflicts: c, shadows: sh } : undefined,
  );
  const recording = new KeyedSelector(model.recording);
  // Controlled: the command being recorded while it is keyless, else the placeholder again (after a key is taken or
  // the recording is cancelled).
  const given = derive([model.recording, model.keyless], (id, keyless) =>
    id && keyless.some((c) => c.id === id) ? id : '',
  );
  const tablesIn = stateOf(props.tables);
  const groupsIn = stateOf(props.bindings);
  const tables = derive([model.query, ...(tablesIn ? [tablesIn] : [])] as ReadonlyState<unknown>[], () =>
    (tablesIn?.value ?? (props.tables as readonly InputBindingTable[] | undefined) ?? [])
      .map((t) => narrowTable(model, t))
      .filter((t): t is InputBindingTable => !!t),
  );
  const groups = derive([model.query, ...(groupsIn ? [groupsIn] : [])] as ReadonlyState<unknown>[], () =>
    (groupsIn?.value ?? (props.bindings as readonly InputBindingGroup[] | undefined) ?? [])
      .map((g) => narrowGroup(model, g))
      .filter((g): g is InputBindingGroup => !!g),
  );
  const everywhere = derive(model.query, () =>
    narrowGroup(model, { title: l.everywhere, bindings: props.global ?? defaultGlobalKeys(l) }),
  );
  const intro = props.introMatches ?? derive(model.query, (q) => !q.trim());
  const searching = derive(model.query, (q) => q.trim().length > 0);
  // the Commands section shows while searching only when an area matches (its heading and Change keys with it)
  const commandsShown = derive([model.areas, searching, model.editing], (a, s, e) => a.length > 0 || !s || e);
  const nothing = derive(
    [searching, model.areas, tables, groups, everywhere, intro],
    (s, a, t, g, e, i) => s && !a.length && !t.length && !g.length && !e && !i,
  );
  view = (
    <ViewStack class={classes.help}>
      <Show when={conflicts}>
        {(list) => (
          <section class={classes.conflicts} aria-label={l.conflicts}>
            <Icon name="triangle-alert" />
            <div>
              {list.conflicts.map((x) => (
                <p class={classes.conflict}>
                  <Keys input={chordKeys(x.chord)} />
                  {l.conflict(
                    x.commands.map((c) => c.title),
                    x.context ? contexts.contextTitle(x.context) : x.scope === 'global' ? undefined : x.scope,
                  )}
                </p>
              ))}
              {list.shadows.map((x) => (
                <p class={`${classes.conflict} ${classes.or}`} data-help-shadow="">
                  <Keys input={chordKeys(x.chord)} />
                  {l.shadow(
                    x.runs.title,
                    x.context ? l.inContext(contexts.contextTitle(x.context)) : (l.scope(x.scope) ?? x.scope),
                    x.shadowed.map((c) => c.title),
                  )}
                </p>
              ))}
            </div>
          </section>
        )}
      </Show>
      <Show when={derive(nothing, (n) => (n ? true : undefined))}>
        {() => (
          <ViewEmpty
            action={
              <Button size="sm" onClick={() => model.query.set('')}>
                {l.clearSearch}
              </Button>
            }
          >
            {l.noMatch}
          </ViewEmpty>
        )}
      </Show>
      {props.intro ? <div hidden={derive(intro, (i) => !i)}>{props.intro()}</div> : null}
      <For each={tables} by={(t) => t}>
        {(t) => <Table table={t} input={l.input} />}
      </For>
      <For each={groups} by={(g) => g}>
        {(group) => <Group title={group.title} bindings={group.bindings} or={l.or} />}
      </For>
      <Show when={everywhere}>{(g) => <Group title={g.title} bindings={g.bindings} or={l.or} />}</Show>
      <Show when={shownContexts}>
        {(list) => (
          <section class={classes.group} aria-label={l.contexts}>
            <ViewHeading>{l.contexts}</ViewHeading>
            <dl class={classes.list}>
              {list.map((c) => (
                <div class={`msui-row msui-row-plain ${classes.row}`} data-help-context={c.id}>
                  <dt class={classes.action}>{c.title}</dt>
                  <dd class={`${classes.input} ${classes.or}`}>{c.caption ?? ''}</dd>
                </div>
              ))}
            </dl>
          </section>
        )}
      </Show>
      <section class={classes.group} aria-label={l.commands} hidden={derive(commandsShown, (c) => !c)}>
        <div class={classes.headingRow}>
          <ViewHeading>{l.commands}</ViewHeading>
          <Button
            size="xs"
            variant="ghost"
            pressed={model.editing}
            onClick={() => model.setEditing(!model.editing.value)}
          >
            {l.changeKeys}
          </Button>
        </div>
        <For each={model.areas} by={(a) => a.id}>
          {(area) => <Area model={model} area={area} recording={recording} labels={l} />}
        </For>
        <Show when={derive(model.editing, (e) => (e ? true : undefined))}>
          {() => (
            <div class={classes.editBar}>
              <Show when={derive(model.keyless, (k) => (k.length ? k : undefined))}>
                {(keyless) => (
                  <Select
                    size="sm"
                    aria-label={l.giveKey}
                    options={[['', l.giveKeyPlaceholder], ...keyless.map((c) => [c.id, c.title] as const)]}
                    value={given}
                    onChange={(id) => id && model.record(id)}
                  />
                )}
              </Show>
              <Button size="xs" variant="ghost" onClick={() => void model.resetAll()}>
                {l.resetAll}
              </Button>
            </div>
          )}
        </Show>
      </section>
    </ViewStack>
  ) as HTMLElement;
  return view;
}

/** An area's commands under its title and scope ("Camera · on the canvas"). */
function Area(props: {
  model: KeysModel<any>;
  area: KeyArea<any>;
  recording: KeyedSelector<string | undefined>;
  labels: HelpLabels;
}) {
  const { area, labels: l } = props;
  const scoped = l.scope(area.scope);
  const contexts = props.model.manager.contexts;
  // its context's title as the app registers it, as it changes
  const scope = derive(contexts.registered, () => {
    const inContext = area.context ? l.inContext(contexts.contextTitle(area.context)) : undefined;
    return scoped && inContext ? `${scoped} · ${inContext}` : (scoped ?? inContext);
  });
  return (
    <div class={classes.area} data-help-area={area.id}>
      <p class={classes.areaTitle}>
        {area.title}
        <Show when={scope}>{(text) => <span class={classes.or}>{` · ${text}`}</span>}</Show>
      </p>
      <dl class={classes.list}>
        {area.commands.map((c) => (
          <CommandKeys model={props.model} command={c} recording={props.recording.key(c.id)} labels={l} />
        ))}
      </dl>
    </div>
  );
}

/** A command's row: its keys (several, "or" between); while changing keys, Change, Add, Clear and Reset. */
function CommandKeys(props: {
  model: KeysModel<any>;
  command: CommandDefinition<any>;
  recording: ReadonlyState<boolean>;
  labels: HelpLabels;
}) {
  const { model, command: c, labels: l } = props;
  const keymap = model.manager.keymap;
  // its own keys: those listed under another command are not (commands §6.6)
  const state = derive([keymap.layers, model.remapped, model.inContexts], (_, remapped) => ({
    chords: model.shownKeys(c),
    remapped: remapped.has(c.id),
  }));
  const chords = derive(state, (s) => (s.chords.length ? s.chords : undefined));
  const contexts = model.manager.contexts;
  // the contexts' commands on its key, under it (commands §6.6: a key listed once)
  const under = derive(model.inContexts, (m) => m.get(c.id));
  return (
    <div class={`msui-row msui-row-plain ${classes.row}`} data-help-command={c.id}>
      <dt class={classes.action}>
        {c.title}
        <Show when={under}>
          {(list) => (
            <>
              {list.map((x) => {
                // the key named when the row has others: none of them is implied to work in the context
                const own = model.shownKeys(c);
                const named = own.length > 1 || (own.length === 1 && chordId(own[0]) !== chordId(x.chord));
                return (
                  <span class={classes.or} data-help-in-context={x.context}>
                    {` · ${l.inContext(contexts.contextTitle(x.context))}: ${x.command.title}`}
                    {named ? (
                      <>
                        {' '}
                        <Keys input={chordKeys(x.chord)} />
                      </>
                    ) : null}
                  </span>
                );
              })}
            </>
          )}
        </Show>
      </dt>
      <dd class={classes.input}>
        <Show
          when={derive(props.recording, (r) => (r ? true : undefined))}
          fallback={() => (
            <Show when={chords} fallback={() => <span class={classes.or}>{l.noKey}</span>}>
              {(list) => <ChordList chords={list} or={l.or} />}
            </Show>
          )}
        >
          {() => <Recorder model={model} command={c} labels={l} />}
        </Show>
        <Show when={derive(model.editing, (e) => (e ? true : undefined))}>
          {() => (
            <span class={classes.edit}>
              <Button size="xs" variant="ghost" title={l.changeTip(c.title)} onClick={() => model.record(c.id)}>
                {l.change}
              </Button>
              <Show when={derive(state, (s) => (s.chords.length ? true : undefined))}>
                {() => (
                  <>
                    <Button
                      size="xs"
                      variant="ghost"
                      title={l.addTip(c.title)}
                      onClick={() => model.record(c.id, 'add')}
                    >
                      {l.add}
                    </Button>
                    <Button
                      size="xs"
                      variant="ghost"
                      title={l.clearTip(c.title)}
                      onClick={() => void model.clear(c.id)}
                    >
                      {l.clear}
                    </Button>
                  </>
                )}
              </Show>
              <Show when={derive(state, (s) => (s.remapped ? true : undefined))}>
                {() => (
                  <Button size="xs" variant="ghost" title={l.resetTip(c.title)} onClick={() => void model.reset(c.id)}>
                    {l.reset}
                  </Button>
                )}
              </Show>
            </span>
          )}
        </Show>
      </dd>
    </div>
  );
}

function ChordList(props: { chords: readonly KeyChord[]; or: string }) {
  return (
    <>
      {props.chords.map((k, i) => (
        <>
          {i > 0 ? <span class={classes.or}>{props.or}</span> : null}
          <Keys input={chordKeys(k)} />
        </>
      ))}
    </>
  );
}

/**
 * Waiting for the new keys: a key-shaped well that takes the focus and every key but Tab (no chord: it moves the focus
 * on, and leaving cancels); Esc cancels too.
 */
function Recorder(props: { model: KeysModel<any>; command: CommandDefinition<any>; labels: HelpLabels }) {
  const { model, command: c, labels: l } = props;
  const el = (
    <span
      class={classes.recorder}
      tabIndex={0}
      role="button"
      aria-label={l.recorder(c.title)}
      onBlur={() => model.cancel()}
      onKeyDown={(e: KeyboardEvent) => {
        // Tab is no chord (`chordFromEvent`): it leaves, and the blur cancels; a keyboard user is never trapped.
        if (e.key === 'Tab') return;
        // Nothing behind the recorder takes these keys (an app's shortcuts, a menu's Escape).
        e.preventDefault();
        e.stopPropagation();
        if (e.key === 'Escape') return model.cancel();
        const chord = chordFromEvent(e);
        if (chord) void model.recorded(chord, c.id);
      }}
    >
      {l.recorderText}
    </span>
  ) as HTMLElement;
  // After whatever opened it settles its own focus (a closing choice gives it back to its button).
  timeout(() => el.isConnected && el.focus(), 0);
  return el;
}

function Group(props: { title: string; bindings: readonly InputBinding[]; or: string }) {
  return (
    <section class={classes.group} aria-label={props.title}>
      <ViewHeading>{props.title}</ViewHeading>
      <dl class={classes.list}>
        {props.bindings.map((b) => (
          <div class={`msui-row msui-row-plain ${classes.row}`}>
            <dt class={classes.action}>{b.action}</dt>
            <dd class={classes.input}>
              <Keys input={b.input} />
              {b.or ? (
                <>
                  <span class={classes.or}>{props.or}</span>
                  <Keys input={b.or} />
                </>
              ) : null}
            </dd>
          </div>
        ))}
      </dl>
    </section>
  );
}

/** Bindings by mode: the input, then what it does in each mode (a dash for nothing). */
function Table(props: { table: InputBindingTable; input: string }) {
  const t = props.table;
  return (
    <section class={classes.group} aria-label={t.title}>
      <ViewHeading>{t.title}</ViewHeading>
      <table class={classes.table}>
        <thead>
          <tr>
            <th scope="col">{props.input}</th>
            {t.modes.map((m) => (
              <th scope="col">{m}</th>
            ))}
          </tr>
        </thead>
        <tbody>
          {t.rows.map((r) => (
            <tr>
              <th scope="row">
                <Keys input={r.input} />
              </th>
              {r.actions.map((a) => (
                <td class={a ? undefined : classes.or}>{a ?? '–'}</td>
              ))}
            </tr>
          ))}
        </tbody>
      </table>
    </section>
  );
}

function Keys(props: { input: readonly string[] }) {
  return (
    <kbd class={classes.keys}>
      {props.input.map((k) => (
        <kbd class={classes.key}>{k}</kbd>
      ))}
    </kbd>
  );
}
