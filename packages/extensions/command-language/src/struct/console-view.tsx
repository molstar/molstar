/** @jsxImportSource @molstar/ui/dom */
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { StructViewContext } from '@molstar/struct-viewer';
import { Button } from '@molstar/ui/components/button/button';
import { CutLine, CutText } from '@molstar/ui/components/cut-text/cut-text';
import { Icon } from '@molstar/ui/components/icon/icon';
import { ScrollArea } from '@molstar/ui/components/scroll-area/scroll-area';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { chordFromEvent, chordId, formatChord } from '@molstar/ui/keys/keys';
import { type Child, domView, effect, For, frames, observeResize, Show, watch } from '@molstar/ui/dom';
import { ViewEmpty, ViewToolbar } from '@molstar/ui/components/view/blocks';
import type { Signature } from '../language/completion.js';
import { DialectFacts } from '../language/dialect.js';
import { type Dialect, DialectNames, Dialects } from '../language/ir.js';
import { dialectPrefix } from '../language/script.js';
import { classes } from './console-styles.js';
import {
  type ConsoleCompletion,
  type ConsoleEntry,
  type ConsoleInspection,
  type ConsoleLine,
  type ConsoleModel,
  ScriptExtensions,
} from './console-model.js';
import { commandLanguageModels } from './plugin.js';
import { CommandLanguageId } from './stub.js';

// The Console (_spec §11.2; the viewer's conditional rail tab place, always shown): the PyMOL / VMD / ChimeraX console on
// `@molstar/ui/dom` over the plugin part's `ConsoleModel`. The transcript (each run's status, dialect, command, time,
// what it said, Edit), the empty state's examples, the composer (`ViewToolbar` with a field of two to eight lines, the
// files given with it as chips, Run), its live line (what Enter will do; the keys while empty), the completion card over
// it (the usage, then the options), the history, file drop and Import; compact: the composer and the last entry. A run
// here posts no toast: the transcript says it (the run is quiet).

const Marks: Readonly<Record<ConsoleEntry['state'], 'loader-circle' | 'check' | 'circle-alert'>> = {
  running: 'loader-circle',
  done: 'check',
  failed: 'circle-alert',
};

const MarkNames: Readonly<Record<ConsoleEntry['state'], string>> = {
  running: 'Running',
  done: 'Done',
  failed: 'Failed',
};

const timeOf = (ms: number | undefined) =>
  ms === undefined ? '' : ms < 1000 ? `${ms} ms` : `${(ms / 1000).toFixed(ms < 10000 ? 1 : 0)} s`;

/** What asks for the completion list (⌘I, Ctrl+I). */
const ListChord = { key: 'i', mod: true } as const;

/** The field's lines: two to eight, then it scrolls. */
const MinRows = 2;
const MaxRows = 8;

/** What a completion is, in a few letters (a color shows its swatch instead). */
const KindTags: Partial<Record<ConsoleCompletion['kind'], string>> = {
  command: 'cmd',
  keyword: 'sel',
  selection: 'sel',
  rep: 'rep',
  color: 'color',
  setting: 'set',
  value: 'val',
  object: 'obj',
  name: 'name',
  molecule: 'mol',
  file: 'file',
  enum: 'opt',
  bool: 'opt',
};

/** Each console's list its own id (several viewers on a page). */
let nextList = 0;

function LineView(props: { line: ConsoleLine }) {
  const { line } = props;
  if (line.kind === 'value') return <div class={classes.value}>{line.text}</div>;
  if (line.kind === 'did') return <div class={classes.line}>{line.text}</div>;
  const icon = line.kind === 'error' ? 'circle-alert' : line.kind === 'warning' ? 'triangle-alert' : 'info';
  return (
    <div class={classes.notice} data-kind={line.kind}>
      <Icon name={icon} />
      <span class={classes.noticeText}>
        {line.text}
        {line.hint ? <span class={classes.hint}> {line.hint}</span> : null}
      </span>
    </div>
  );
}

function EntryView(props: { entry: ConsoleEntry; model: ConsoleModel; onSize: () => void }) {
  const { entry, model } = props;
  const state = derive(entry.result, (r) => r.state);
  const el = (
    <div class={classes.entry} data-state={state} data-console-entry="">
      <div class={classes.head}>
        <Show when={state}>
          {(st) => (
            <span class={classes.mark} role="img" aria-label={MarkNames[st]} data-tip={MarkNames[st]}>
              <Icon name={Marks[st]} />
            </span>
          )}
        </Show>
        <span class={classes.chip}>{DialectNames[entry.dialect]}</span>
        <span class={classes.code} data-tip={entry.input}>
          {entry.input}
        </span>
        <span class={classes.time}>{derive(entry.result, (r) => timeOf(r.ms))}</span>
        {entry.file ? null : (
          <Button
            variant="ghost"
            size="xs"
            icon="pencil"
            title="Edit and run again"
            onClick={() => model.edit(entry)}
          />
        )}
      </div>
      <Show when={derive(entry.result, (r) => (r.lines.length ? r.lines : undefined))}>
        {(lines) => (
          <div class={classes.lines}>
            {lines.map((l) => (
              <LineView line={l} />
            ))}
          </div>
        )}
      </Show>
    </div>
  ) as HTMLElement;
  // Its size, from its first layout and as what it said comes in: the transcript follows.
  observeResize(el, props.onSize);
  return el;
}

/** The empty console: one muted line, then the dialect's lines as examples (a press puts one in the field). */
function EmptyView(props: { model: ConsoleModel; onPick: (text: string) => void }) {
  return (
    <div class={classes.empty} data-console-empty="">
      <ViewEmpty>
        Type the PyMOL, VMD or ChimeraX commands you know; Enter runs them as one step, which Undo takes back.
      </ViewEmpty>
      <div class={classes.examplesTitle}>Examples</div>
      <div class={classes.examples} role="list" aria-label="Examples">
        <For each={derive(props.model.dialect, (d) => DialectFacts[d].lines)}>
          {(example) => (
            <div role="listitem">
              <Button variant="ghost" size="xs" class={classes.example} onClick={() => props.onPick(example)}>
                {example}
              </Button>
            </div>
          )}
        </For>
      </div>
    </div>
  );
}

/** The live line, one row whatever it says: the keys while empty, what Enter will do, or why it will not. */
function LiveLine(props: { inspection: ConsoleInspection; usageShown: boolean }) {
  const i = props.inspection;
  if (i.kind === 'empty') {
    const keys = `Enter runs · Shift+Enter a new line · Tab completes · ${formatChord(ListChord)} lists · ↑ ↓ history`;
    return <CutText text={keys} part="none" class={classes.live} data-tip={keys} data-console-live="" />;
  }
  if (i.kind === 'error') {
    const full = i.hint ? `${i.message} ${i.hint}` : i.message;
    return (
      <CutLine tip={false} class={classes.live} data-kind="error" data-tip={full} data-console-live="">
        <CutText text={i.message} part="none" />
        {/* the hint is mostly the usage: left to the card while it shows it (still in the tip) */}
        {i.hint && !props.usageShown ? <CutText text={i.hint} trails part="none" class={classes.hint} /> : null}
      </CutLine>
    );
  }
  const does = i.does ? `${i.does.charAt(0).toLowerCase()}${i.does.slice(1)}` : 'run nothing';
  const said = [does, ...i.warnings].join(' · ');
  return (
    <CutText
      text={`Enter will ${said}`}
      part="none"
      class={classes.live}
      data-tip={`Enter will ${said}`}
      data-console-live=""
    />
  );
}

/** The card's header: the usage with the argument being typed in bold, then what the command does. */
function SignatureView(props: { signature: Signature; dialect: Dialect }) {
  const { signature: sig, dialect } = props;
  const sep = DialectFacts[dialect].separator;
  const parts: Child[] = [<span class={classes.sigName}>{sig.name}</span>, ' '];
  sig.params.forEach((p, k) => {
    if (k) parts.push(sep);
    const text = p.optional ? `[${p.name}]` : p.name;
    parts.push(k === sig.active ? <strong>{text}</strong> : text);
  });
  return (
    <div class={classes.signature} data-console-usage="">
      <div class={classes.usage}>{parts}</div>
      <div class={classes.summary}>{sig.summary}</div>
    </div>
  );
}

/** A completion's label, the part typed so far marked. */
function labelWithTyped(label: string, typed: string): Child {
  const at = typed ? label.toLowerCase().indexOf(typed.toLowerCase()) : -1;
  if (at < 0) return label;
  return [
    label.slice(0, at),
    <mark class={classes.typed}>{label.slice(at, at + typed.length)}</mark>,
    label.slice(at + typed.length),
  ];
}

async function readFiles(files: readonly File[]) {
  return Promise.all(files.map(async (f) => ({ name: f.name, bytes: new Uint8Array(await f.arrayBuffer()) })));
}

/** The console over a loaded model. */
export function ConsoleView(props: { model: ConsoleModel; compact?: ReadonlyState<boolean> }) {
  const { model } = props;
  const compact = props.compact ?? new State(false);
  const dropping = new State(false);

  const shownEntries = derive([model.entries, compact], (entries, c) => (c ? entries.slice(-1) : entries));
  let output!: HTMLElement;
  const transcript = (
    <ScrollArea
      class={classes.output}
      contentClass={classes.entries}
      gutter
      viewportRef={(el) => (output = el)}
      role="log"
      aria-live="off"
      aria-label="Console output"
      data-console-output=""
    >
      <Show when={derive([model.dropped, compact], (n, c) => (n && !c ? n : undefined))}>
        {(n) => (
          <div class={classes.dropped} data-console-dropped="">
            … {n === 1 ? 'one earlier entry' : `${n} earlier entries`} cleared
          </div>
        )}
      </Show>
      <For each={shownEntries} fallback={() => <EmptyView model={model} onPick={(t) => fill(t)} />}>
        {(e) => <EntryView entry={e} model={model} onSize={() => stick()} />}
      </For>
    </ScrollArea>
  );
  // The newest at the bottom, always in view: one scroll a frame, however many entries say they changed size.
  const stick = frames(() => {
    output.scrollTop = output.scrollHeight;
  }).request;
  observeResize(output, stick);

  // Esc closes the card until the next keystroke; ⌘I asks for the list (every command on the empty field).
  const dismissed = new State(false);
  const asked = new State(false);
  const active = new State(-1);
  const help = derive([model.draft, model.dialect, model.entries, model.files, asked], (t, _d, _e, _f, a) => ({
    assist: a && !t.trim() ? model.assist(t, Number.POSITIVE_INFINITY, true) : model.assist(t),
    inspection: model.inspect(t),
    dialect: dialectPrefix(t)?.dialect ?? model.dialect.value,
  }));
  // The card: the command's usage from its name typed until the line runs, and the completions of the word at the end.
  const card = derive([help, dismissed], (h, d) =>
    d || (!h.assist.signature && !h.assist.items.length)
      ? undefined
      : { items: h.assist.items, signature: h.assist.signature, dialect: h.dialect, typed: h.assist.typed },
  );
  const shown = derive(card, (c) => c?.items ?? []);
  const listId = `msui-console-completions-${(nextList += 1)}`;

  const input = (
    <textarea
      class={classes.input}
      rows={MinRows}
      spellcheck={false}
      aria-label="Command"
      // A textarea takes no combobox role: a textbox that says it completes from a list, which one, and the row picked.
      aria-autocomplete="list"
      data-console-input=""
      onInput={(e) => model.setDraft((e.currentTarget as HTMLTextAreaElement).value)}
      onKeyDown={(e) => onKey(e as KeyboardEvent)}
    />
  ) as HTMLTextAreaElement;

  /** The field grows a line at a time, two to eight, then scrolls; the focus stays (rows change, not the node). */
  const grow = () => {
    const lines = input.value.split('\n').length;
    let rows = Math.min(MaxRows, Math.max(MinRows, lines));
    input.rows = rows;
    // wrapped lines too, where the field is laid out (a browser: jsdom lays nothing out)
    while (rows < MaxRows && input.scrollHeight > input.clientHeight && input.clientHeight > 0) input.rows = ++rows;
  };

  const fill = (text: string) => {
    model.setDraft(text);
    input.focus();
  };
  const accept = (item: ConsoleCompletion) => fill(item.text);
  // A line from the history comes without its card, so ↑ ↓ go on through the history; typing brings the card back.
  const recall = (step: () => void) => {
    step();
    dismissed.set(true);
  };
  const run = () => {
    if (model.runRefusal()) return;
    void model.submit(input.value);
  };

  function onKey(e: KeyboardEvent) {
    // Composing text (an input method) owns its keys; Safari confirms with an Enter that says so by its code only.
    if (e.isComposing || e.keyCode === 229) return;
    const el = input;
    const chord = chordFromEvent(e);
    if (chord && chordId(chord) === chordId(ListChord)) {
      e.preventDefault();
      dismissed.set(false);
      asked.set(true);
      return;
    }
    const items = shown.value;
    if (card.value && e.key === 'Escape') {
      e.preventDefault();
      e.stopPropagation();
      dismissed.set(true);
      return;
    }
    // The card's list, while open and the caret at the end: ↑ ↓ move in it, Tab or Enter take the one picked (Tab:
    // the first when none is); Enter with none picked runs, as always.
    if (items.length && el.selectionStart === el.value.length) {
      const at = active.value;
      if (e.key === 'ArrowDown' || e.key === 'ArrowUp') {
        e.preventDefault();
        const n = items.length;
        active.set(e.key === 'ArrowDown' ? (at + 1) % n : at <= 0 ? n - 1 : at - 1);
        return;
      }
      if (e.key === 'Tab' && !e.shiftKey) {
        e.preventDefault();
        accept(items[Math.max(0, at)]);
        return;
      }
      if (e.key === 'Enter' && !e.shiftKey && at >= 0) {
        e.preventDefault();
        accept(items[at]);
        return;
      }
    }
    if (e.key === 'Enter' && !e.shiftKey) {
      // a line whose live line is an error stays, and nothing runs
      e.preventDefault();
      run();
    } else if (e.key === 'ArrowUp' && !card.value && !el.value.slice(0, el.selectionStart).includes('\n')) {
      e.preventDefault();
      recall(() => model.previous());
    } else if (e.key === 'ArrowDown' && !card.value && !el.value.slice(el.selectionEnd).includes('\n')) {
      e.preventDefault();
      recall(() => model.next());
    } else if (e.key === 'Tab' && !e.shiftKey && el.value.trim() && el.selectionStart === el.value.length) {
      const filled = model.completeLine(el.value);
      if (filled !== undefined) {
        e.preventDefault();
        model.setDraft(filled);
      }
    }
  }

  effect(model.draft, (text) => {
    if (input.value !== text) {
      input.value = text;
      input.setSelectionRange(text.length, text.length);
    }
    asked.set(false);
    dismissed.set(false);
    grow();
  });
  effect(model.dialect, (d) => {
    input.placeholder = model.placeholder(d);
  });
  // none picked whenever the rows change
  effect(shown, () => active.set(-1));
  watch([shown, active], () => {
    const l = shown.value;
    const at = active.value;
    if (l.length) input.setAttribute('aria-controls', listId);
    else input.removeAttribute('aria-controls');
    if (l.length && at >= 0) input.setAttribute('aria-activedescendant', `${listId}-${at}`);
    else input.removeAttribute('aria-activedescendant');
  });

  const picker = (
    <input
      class={classes.picker}
      type="file"
      multiple
      hidden
      onChange={(e) => {
        const el = e.currentTarget as HTMLInputElement;
        const files = [...(el.files ?? [])];
        el.value = '';
        if (files.length) void readFiles(files).then((read) => model.addFiles(read));
      }}
    />
  ) as HTMLInputElement;
  picker.accept = [...ScriptExtensions.map((x) => `.${x}`), '*/*'].join(',');

  const runReason = derive([model.draft, model.files, model.entries, model.dialect], () => model.runRefusal());
  const clearReason = derive(model.entries, () => model.clearRefusal());

  const root = (
    <div
      class={classes.console}
      data-console=""
      onDragEnter={(e) => {
        if ((e as DragEvent).dataTransfer?.types.includes('Files')) dropping.set(true);
      }}
      onDragOver={(e) => e.preventDefault()}
      onDragLeave={(e) => {
        if (!root.contains((e as DragEvent).relatedTarget as Node | null)) dropping.set(false);
      }}
      onDrop={(e) => {
        dropping.set(false);
        const files = [...((e as DragEvent).dataTransfer?.files ?? [])];
        if (!files.length) return;
        e.preventDefault();
        e.stopPropagation();
        void readFiles(files).then((read) => model.addFiles(read));
      }}
    >
      <ViewToolbar label="Console" class={classes.bar}>
        <Segmented
          size="sm"
          aria-label="Dialect"
          value={model.dialect}
          options={Dialects.map((d) => ({ value: d, label: DialectNames[d] }))}
          onChange={(d) => model.setDialect(d)}
        />
        <span class={classes.spacer} />
        <Button
          variant="ghost"
          size="sm"
          icon="upload"
          title="Import a .pml, .tcl, .vmd or .cxc script with the files it loads, or structure files (or drop them here)"
          // its icon alone: beside three dialects its word would push Clear out of the narrow tab
          aria-label="Import"
          onClick={() => picker.click()}
        />
        <Button
          variant="ghost"
          size="sm"
          icon="trash-2"
          aria-label="Clear"
          title="Clear the output"
          reason={clearReason}
          onClick={() => model.clear()}
        />
        {picker}
      </ViewToolbar>
      {transcript}
      <div class={classes.composer}>
        <Show when={card}>
          {(c) => {
            // A detail every row shares says nothing the usage does not: left out.
            const details = c.items.some((i) => i.detail !== c.items[0].detail);
            return (
              <ScrollArea class={classes.card} contentClass={classes.cardContent} gutter data-console-card="">
                {c.signature ? <SignatureView signature={c.signature} dialect={c.dialect} /> : null}
                {c.items.length ? (
                  <div class={classes.completions} id={listId} role="listbox" aria-label="Completions">
                    {c.items.map((item, k) => (
                      <div
                        id={`${listId}-${k}`}
                        class={classes.completion}
                        role="option"
                        aria-selected={derive(active, (a) => String(a === k))}
                        onPointerMove={() => active.set(k)}
                        onMouseDown={(e) => {
                          // keeps the field's focus
                          e.preventDefault();
                          accept(item);
                        }}
                      >
                        <span class={classes.kind}>
                          {item.rgb !== undefined ? (
                            // visual-language-ignore: a color's own swatch (data)
                            <span
                              class={classes.swatch}
                              style={`background: #${item.rgb.toString(16).padStart(6, '0')}`}
                            />
                          ) : (
                            (KindTags[item.kind] ?? '')
                          )}
                        </span>
                        <span class={classes.label} data-tip-overflow="">
                          {labelWithTyped(item.label, c.typed)}
                        </span>
                        <span class={classes.detail}>{details ? (item.detail ?? '') : ''}</span>
                      </div>
                    ))}
                  </div>
                ) : null}
              </ScrollArea>
            );
          }}
        </Show>
        <Show when={derive(model.files, (f) => (f.length ? f : undefined))}>
          {(files) => (
            <div class={classes.chips} role="list" aria-label="Files given with the commands">
              {files.map((f) => (
                <span class={classes.fileChip} role="listitem" data-console-chip="">
                  <Icon name="file-code" />
                  <CutText text={f.name} />
                  <Button
                    variant="ghost"
                    size="xs"
                    icon="x"
                    title={`Remove ${f.name}`}
                    onClick={() => model.removeFile(f.name)}
                  />
                </span>
              ))}
            </div>
          )}
        </Show>
        <ViewToolbar label="Composer" class={classes.field}>
          {input}
          <Button
            variant="primary"
            size="sm"
            icon="arrow-up"
            aria-label="Run"
            title="Run (Enter)"
            reason={runReason}
            onClick={run}
          />
        </ViewToolbar>
        <div class={classes.status}>
          <Show when={derive([help, card], (h, c) => ({ inspection: h.inspection, usageShown: !!c?.signature }))}>
            {(st) => <LiveLine inspection={st.inspection} usageShown={st.usageShown} />}
          </Show>
        </div>
      </div>
      <div class={classes.drop} aria-hidden="true">
        Drop a .pml, .tcl, .vmd or .cxc script with the files it loads
      </div>
    </div>
  ) as HTMLElement;
  effect(dropping, (on) => {
    if (on) root.setAttribute('data-dropping', '');
    else root.removeAttribute('data-dropping');
  });
  return root;
}

/** The tab's view: the plugin part loaded first (a placeholder meanwhile; a failure says why, with Retry). */
export const ConsoleTabView = domView<StructViewContext>(({ ctx }) => {
  const { plugin } = ctx;
  const state = new State<'loading' | 'ready' | { error: string }>('loading');
  const load = () => {
    state.set('loading');
    void plugin.extensions.load(CommandLanguageId).then((r) => state.set(r.ok ? 'ready' : { error: r.message }));
  };
  load();
  return (
    <div class={classes.tab} data-console-tab="">
      <Show when={derive(state, (s) => (s === 'ready' ? consoleModel(plugin) : undefined))}>
        {(model) => <ConsoleView model={model} compact={ctx.compact} />}
      </Show>
      <Show when={derive(state, (s) => (s === 'loading' ? true : undefined))}>
        {() => <ViewEmpty>Loading the PyMOL, VMD and ChimeraX commands…</ViewEmpty>}
      </Show>
      <Show when={derive(state, (s) => (typeof s === 'object' ? s.error : undefined))}>
        {(error) => (
          <ViewEmpty action={<Button onClick={load}>Retry</Button>}>The console could not load: {error}</ViewEmpty>
        )}
      </Show>
    </div>
  );
});

function consoleModel(plugin: StructPlugin): ConsoleModel | undefined {
  return commandLanguageModels(plugin.models)?.console;
}
