/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Command language mock's views: the Console (a rail tab: extensions.md, Conditional rail tab), its transcript, its
// composer with the live line and the completion card, and the viewer around it: the real shell with its rail (as
// the built viewer's), the stage with its status line (B9's toasts), the command menu with the extension's prefixes (Palette
// prefix) and the drop overlay naming the scripts (Load option). Built from `@molstar/ui` only; the few inline styles
// are a region's layout (the transcript's place, the mock's controls).

import { derive, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Button } from '@molstar/ui/components/button/button';
import { CommandMenu } from '@molstar/ui/components/command-menu/command-menu';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { ScrollArea } from '@molstar/ui/components/scroll-area/scroll-area';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { ColorTile } from '@molstar/ui/components/swatches/swatches';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { type Child, domView, For, onCleanup, Show, watch } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { ShellModel, type ShellViewDef } from '@molstar/ui/shell/shell-model';
import { ShellView } from '@molstar/ui/shell/shell-view';
import { ViewEmpty, ViewFooter, ViewHeading, ViewRow, ViewStack, ViewToolbar } from '@molstar/ui/shell/view-frame';
import { GlassEmptyMark } from '@molstar/ui/stage/glass-empty-mark';
import { Stage } from '@molstar/ui/stage/stage';
import { StageModel } from '@molstar/ui/stage/stage-model';
import { StatusChips, StatusLine } from '@molstar/ui/status/status-line';
import { DefaultViewerLayout } from '@molstar/struct-viewer';
import {
  BindingSiteScript,
  type CompletionKind,
  type ConsoleEntry,
  type ConsoleLineKind,
  ConsoleExamples,
  type Dialect,
  DialectNames,
  Dialects,
  inspect,
} from './console-data.js';
import type { ConsoleMock } from './console-model.js';

// --- The transcript ---

const Marks: Readonly<Record<ConsoleEntry['state'], { icon: IconName; label: string }>> = {
  running: { icon: 'loader-circle', label: 'Running' },
  done: { icon: 'check', label: 'Done' },
  failed: { icon: 'circle-alert', label: 'Failed' },
};

const LineIcons: Readonly<Record<ConsoleLineKind, IconName | undefined>> = {
  did: undefined,
  value: 'scroll-text',
  warning: 'triangle-alert',
  note: 'info',
  error: 'circle-alert',
};

const commandsOf = (text: string) =>
  text
    .split('\n')
    .map((l) => l.trim())
    .filter((l) => l && !l.startsWith('#'));

const timeOf = (ms?: number) => (ms === undefined ? '' : ms < 1000 ? `${ms} ms` : `${(ms / 1000).toFixed(1)} s`);

/** A mark that is not a button (a state, always shown): the row's status in its icon slot, named for a reader. */
function StateMark(props: { icon: IconName; label: string }) {
  return (
    <span role="img" aria-label={props.label} data-tip={props.label}>
      <Icon name={props.icon} />
    </span>
  );
}

/**
 * One submission: a row for the command (its status mark, the command or the script's name, its dialect, lines and
 * time; Edit and run again on hover), then what it said, a level in (B6: one line each, fading, the side tooltip).
 */
function EntryView(props: { entry: ConsoleEntry; mock: ConsoleMock }) {
  const { entry, mock } = props;
  const lines = commandsOf(entry.input);
  const mark = Marks[entry.state];
  const facts = [
    DialectNames[entry.dialect],
    lines.length > 1 ? `${lines.length} lines` : undefined,
    entry.state === 'running' ? 'Running…' : timeOf(entry.ms),
  ]
    .filter(Boolean)
    .join(' · ');
  return (
    <div role="listitem" data-entry={entry.id}>
      <ViewRow
        tabIndex={0}
        icon={<StateMark icon={mark.icon} label={mark.label} />}
        label={entry.file ?? lines[0] ?? entry.input}
        description={facts}
        trailing={
          <Button
            variant="ghost"
            size="xs"
            icon={<Icon name="pencil" />}
            title="Edit and run again"
            onClick={() => mock.edit(entry)}
          />
        }
      />
      {entry.lines.map((l) => (
        <ViewRow
          level={1}
          icon={LineIcons[l.kind]}
          label={l.text}
          description={l.hint}
          aria-label={`${l.kind}: ${l.text}${l.hint ? ` ${l.hint}` : ''}`}
        />
      ))}
    </div>
  );
}

/** Empty: what goes here and how (one line), then the dialect's example lines; a press puts one in the input. */
function EmptyConsole(props: { mock: ConsoleMock }) {
  const { mock } = props;
  return (
    <ViewStack>
      <ViewEmpty>
        Type a PyMOL or VMD command, or pick an example. Enter runs it as one step; Undo takes it back.
      </ViewEmpty>
      <ViewHeading>Examples</ViewHeading>
      <div role="listbox" aria-label="Examples">
        <For each={derive(mock.dialect, (d) => ConsoleExamples[d])}>
          {(line) => {
            const i = inspect(line, mock.dialect.value);
            return (
              <ViewRow
                role="option"
                tabIndex={0}
                aria-selected="false"
                icon="terminal"
                label={line}
                description={i.kind === 'ready' ? i.does : ''}
                onClick={() => mock.setDraft(line)}
              />
            );
          }}
        </For>
      </div>
    </ViewStack>
  );
}

/** The transcript: oldest first, the newest kept in view; a request to show an entry scrolls to it. */
function Transcript(props: { mock: ConsoleMock }) {
  const { mock } = props;
  let viewport: HTMLDivElement | undefined;
  const toEnd = () => requestAnimationFrame(() => viewport && (viewport.scrollTop = viewport.scrollHeight));
  watch([mock.entries], toEnd);
  watch([mock.reveal], () => {
    const id = mock.reveal.value;
    if (id === undefined || !viewport) return;
    viewport.querySelector(`[data-entry="${id}"]`)?.scrollIntoView({ block: 'nearest' });
  });
  return (
    // The transcript's place: the room the toolbar and the composer leave (a region's layout only).
    <div style="flex: 1; min-height: 0; display: grid; grid-template-rows: minmax(0, 1fr);">
      <ScrollArea edge viewportRef={(v) => (viewport = v)}>
        <Show when={derive(mock.entries, (e) => e.length > 0)} fallback={() => <EmptyConsole mock={mock} />}>
          {() => (
            <div role="log" aria-label="Console output" aria-live="off">
              <ViewStack>
                <For each={mock.entries} by={(e) => `${e.id}:${e.state}`}>
                  {(e) => <EntryView entry={e} mock={mock} />}
                </For>
              </ViewStack>
            </div>
          )}
        </Show>
      </ScrollArea>
    </div>
  );
}

// --- The composer ---

const KindIcons: Readonly<Record<CompletionKind, IconName>> = {
  command: 'terminal',
  rep: 'shapes',
  color: 'palette',
  keyword: 'crosshair',
  object: 'tag',
  setting: 'sliders-horizontal',
  file: 'file',
};

/**
 * The card while a command is typed: its usage and what it does, then the completions of the word at the end (a
 * listbox; ↑/↓ pick, Tab or Enter take). ui: drawn in the composer, above the field, not floating over the transcript.
 */
function CompletionCard(props: { mock: ConsoleMock }) {
  const { mock } = props;
  return (
    <Show when={derive(mock.assist, (a) => (a.items.length || a.signature ? a : undefined))}>
      {(a) => (
        <div>
          {a.signature ? (
            <ViewRow
              icon="info"
              label={a.signature.usage}
              description={`${a.signature.summary}${a.signature.active ? ` Typing the ${a.signature.active}.` : ''}`}
            />
          ) : null}
          {a.items.length ? (
            <div role="listbox" aria-label="Completions">
              {a.items.map((item, k) => (
                <ViewRow
                  role="option"
                  aria-selected={derive(mock.active, (x) => String(x === k))}
                  icon={KindIcons[item.kind]}
                  label={item.label}
                  description={item.detail}
                  trailing={item.color ? <ColorTile colors={[item.color]} label={item.label} /> : undefined}
                  onMouseDown={(e: MouseEvent) => {
                    // Keeps the input's focus.
                    e.preventDefault();
                    mock.accept(k);
                  }}
                />
              ))}
            </div>
          ) : null}
        </div>
      )}
    </Show>
  );
}

/** Run: the composer's toolbar's last tool, at the field's end (its last line when the field has several). */
function RunButton(props: { mock: ConsoleMock }) {
  const { mock } = props;
  return (
    <Button
      variant="primary"
      size="sm"
      icon={<Icon name="arrow-up" />}
      title={derive(mock.draft, (t) => (t.trim() ? 'Run (Enter)' : 'Type a command first'))}
      disabled={derive(mock.draft, (t) => !t.trim())}
      onClick={() => {
        mock.submit();
        // The focus back in the composer: the button disables itself once the draft is empty.
        mock.focusComposer(0);
      }}
    />
  ) as HTMLButtonElement;
}

/**
 * The line under the field, one row whatever it says (a plain row: its text on the column, fading where it is cut, the
 * field above never moving): the keys while empty, what Enter will do, or why it will not (B9: in place).
 */
function LiveLine(props: { mock: ConsoleMock }) {
  const { mock } = props;
  const said = derive(mock.inspection, (i) =>
    i.kind === 'error'
      ? { label: i.message, description: i.hint ?? '' }
      : i.kind === 'ready'
        ? {
            label: `Enter will ${i.does.charAt(0).toLowerCase()}${i.does.slice(1)}`,
            description: [DialectNames[i.dialect], ...i.warnings].join(' · '),
          }
        : {
            label: 'Enter runs',
            description: 'Shift+Enter a new line · Tab completes · ⌘I every completion · ↑ ↓ the history',
          },
  );
  return <ViewRow plain label={derive(said, (s) => s.label)} description={derive(said, (s) => s.description)} />;
}

/**
 * The params form's multi-line field, taken out of its form (no label: the composer is the field). ui: `@molstar/ui`
 * has no multi-line text field of its own (TextInput is one line); this is the closest without a raw `<textarea>`.
 */
function borrowedArea(): HTMLTextAreaElement {
  const form = new ParamsFormModel({ script: PD.Text('', { multiline: true }) }, { script: '' });
  const area = (<ParamsForm form={form} />) as HTMLElement;
  const el = area.querySelector('textarea')!;
  el.removeAttribute('aria-labelledby');
  el.setAttribute('aria-label', 'Command');
  el.setAttribute('aria-autocomplete', 'list');
  el.spellcheck = false;
  // ui: the params form's field is six lines at least (its class); the composer's grows from two lines to eight, then
  // scrolls: its height only (the content's, `field-sizing`; `rows` where that is not supported), never its padding.
  el.style.minHeight = 'calc(2 * var(--msui-leading-sm) + 2 * var(--msui-space-1))';
  el.style.maxHeight = 'calc(8 * var(--msui-leading-sm) + 2 * var(--msui-space-1))';
  el.style.setProperty('field-sizing', 'content');
  el.remove();
  return el;
}

/**
 * The composer, under the transcript (a view's footer: its hairline and padding): the card, the field, the live line.
 * One composer that grows: one line is a TextInput with Run at its end; a new line (Shift+Enter, a script opened, an
 * entry edited) puts the multi-line field in its place, the toolbar's first child (Run after it, at its last line), the
 * focus and the caret kept; it grows from two lines to eight, then scrolls; an empty draft goes back. The
 * keys are the composer's (completion, history, Shift+Enter, ⌘I), the same on both.
 */
function Composer(props: { mock: ConsoleMock }) {
  const { mock } = props;
  /** Where the caret goes after the draft changes (a new line typed, a run): set by the keys, taken by the render. */
  let caret: number | undefined;
  const input = (
    <TextInput
      value={mock.draft}
      onInput={(v) => mock.setDraft(v)}
      placeholder={derive(mock.dialect, (d) =>
        d === 'pymol' ? 'A PyMOL command: show sticks, resn REA' : 'A VMD command: mol addrep top',
      )}
      aria-label="Command"
    />
  ) as HTMLInputElement;
  input.setAttribute('aria-autocomplete', 'list');
  const area = borrowedArea();
  area.addEventListener('input', () => mock.setDraft(area.value));

  const keys = (el: HTMLInputElement | HTMLTextAreaElement) => (e: KeyboardEvent) => {
    if (e.isComposing) return;
    const card = mock.assist.value.items.length > 0;
    const at = el.selectionStart ?? el.value.length;
    if ((e.metaKey || e.ctrlKey) && e.key.toLowerCase() === 'i') {
      e.preventDefault();
      mock.card.set('asked');
      return;
    }
    if (card && (e.key === 'ArrowDown' || e.key === 'ArrowUp')) {
      e.preventDefault();
      mock.move(e.key === 'ArrowDown' ? 1 : -1);
      return;
    }
    if (card && ((e.key === 'Tab' && !e.shiftKey) || (e.key === 'Enter' && !e.shiftKey && mock.active.value >= 0))) {
      e.preventDefault();
      mock.accept();
      return;
    }
    if (e.key === 'Escape' && mock.card.value !== 'off') {
      e.preventDefault();
      e.stopPropagation();
      mock.card.set('off');
      return;
    }
    if (e.key === 'Enter' && e.shiftKey) {
      // A new line at the caret (not at the end), the caret after it.
      e.preventDefault();
      const end = el.selectionEnd ?? at;
      caret = at + 1;
      mock.setDraft(`${el.value.slice(0, at)}\n${el.value.slice(end)}`);
      return;
    }
    if (e.key === 'Enter') {
      e.preventDefault();
      caret = 0;
      mock.submit();
      return;
    }
    // The history from the first line (↑) or the last (↓); inside several lines the arrows move the caret.
    if (e.key === 'ArrowUp' && !el.value.slice(0, at).includes('\n')) {
      e.preventDefault();
      mock.previous();
    } else if (e.key === 'ArrowDown' && !el.value.slice(at).includes('\n')) {
      e.preventDefault();
      mock.next();
    }
  };
  input.addEventListener('keydown', keys(input));
  area.addEventListener('keydown', keys(area));

  const bar = (
    <ViewToolbar label="Command">
      {input}
      <RunButton mock={mock} />
    </ViewToolbar>
  ) as HTMLElement;

  // One render for the draft and a request for the focus: the field the draft needs shown, its value written, and the
  // focus moved to it (with the caret) when the composer had it or was asked for it.
  const place = (to: HTMLInputElement | HTMLTextAreaElement, at: number | undefined, tries = 2) => {
    if (!to.isConnected) {
      // Asked before the view is in place (a script opened with the Console closed): once it is.
      if (tries > 0) requestAnimationFrame(() => place(to, at, tries - 1));
      return;
    }
    if (document.activeElement !== to) to.focus();
    if (at !== undefined) to.setSelectionRange(at, at);
  };
  watch([mock.draft, mock.focus], () => {
    const text = mock.draft.value;
    const many = text.includes('\n');
    const [from, to] = many ? [input, area] : [area, input];
    const asked = mock.focus.value;
    const had = document.activeElement === from || document.activeElement === to;
    const at = caret ?? asked?.at ?? (document.activeElement === from ? (from.selectionStart ?? undefined) : undefined);
    caret = undefined;
    if (area.value !== text) area.value = text;
    // The field the draft needs, the toolbar's first child (its rules: the text on the column, Run at its last line).
    if (from.parentElement === bar) from.replaceWith(to);
    area.rows = Math.min(8, Math.max(2, text.split('\n').length));
    if (asked) mock.focus.set(undefined);
    if (had || asked) place(to, at);
  });

  return (
    <ViewFooter>
      <CompletionCard mock={mock} />
      {/* The field and its line, a block apart as a toolbar and what is under it (styles §8.4). */}
      <ViewStack>
        {bar}
        <LiveLine mock={mock} />
      </ViewStack>
    </ViewFooter>
  );
}

/** The Console (F-EXT-CMDL-1): the dialect over the transcript, the composer under it. */
export function ConsoleView(props: { mock: ConsoleMock }) {
  const { mock } = props;
  return (
    <>
      <ViewToolbar label="Dialect">
        <Segmented<Dialect>
          size="sm"
          options={Dialects.map((d) => ({ value: d, label: DialectNames[d] }))}
          value={mock.dialect}
          aria-label="Dialect"
        />
      </ViewToolbar>
      <Transcript mock={mock} />
      <Composer mock={mock} />
    </>
  );
}

/** The header's actions: Import a script (stand-in: the host's file dialog gives binding-site.pml), Clear. */
function ConsoleActions(props: { mock: ConsoleMock }) {
  const { mock } = props;
  return (
    <>
      <Button
        variant="ghost"
        size="sm"
        icon={<Icon name="upload" />}
        title="Import a .pml, .tcl or .vmd script with the files it loads (or drop them on the viewer)"
        onClick={() => mock.openScript(BindingSiteScript.name, BindingSiteScript.text)}
      />
      <Button
        variant="ghost"
        size="sm"
        icon={<Icon name="trash-2" />}
        title={derive(mock.entries, (e) => (e.length ? 'Clear the output' : 'Nothing to clear'))}
        disabled={derive(mock.entries, (e) => !e.length)}
        onClick={() => {
          mock.clear();
          // Back to the composer, the caret where it was (the button disables itself).
          mock.focusComposer();
        }}
      />
    </>
  );
}

// --- The viewer around it ---

/** A stand-in for the 3D canvas (data colors only): three chains as discs. */
function Canvas() {
  const colors = ['#5fae8b', '#c98a4b', '#7b74c9'];
  const discs: SVGElement[] = [];
  for (let i = 0; i < 160; i++) {
    const a = i * 2.399;
    const r = 6 * Math.sqrt(i);
    discs.push(
      (
        <circle
          cx={(50 + r * Math.cos(a)).toFixed(1)}
          cy={(50 + r * 0.7 * Math.sin(a)).toFixed(1)}
          r="4"
          fill={colors[i % 3]}
          opacity="0.85"
        />
      ) as SVGElement,
    );
  }
  return (
    <svg
      viewBox="-40 -10 180 120"
      preserveAspectRatio="xMinYMin meet"
      style="position: absolute; inset: 0; width: 100%; height: 100%;"
      aria-label="1CBS"
    >
      {discs}
    </svg>
  );
}

/** A rail view that is another mock's: named, and where to find it. */
const elsewhere = (id: string, title: string, icon: IconName, place: ShellViewDef['place'], order: number) =>
  ({
    id,
    title,
    icon,
    place,
    order,
    render: domView(() => (
      <ViewStack>
        <ViewEmpty>{`${title}: its own mock (Struct*/Viewer/Design/Mocks).`}</ViewEmpty>
      </ViewStack>
    )),
  }) satisfies ShellViewDef;

/** The formats the drop overlay names (formats.md; the scripts are the extension's Load option). */
const DropFormats =
  'Structures, volumes, trajectories, sessions, MolViewSpec. Scripts (.pml, .tcl, .vmd) open in the Console.';

export interface ConsoleShellOptions {
  /** The right group's width (default the shell's, 340). */
  size?: number;
  /** The command menu open with this text (a prefix). */
  menu?: string;
}

/** The viewer: the shell with its rail (the Console a foot tab), the stage, the command menu with the prefixes. */
export function ConsoleShell(props: { mock: ConsoleMock; options?: ConsoleShellOptions }) {
  const { mock } = props;
  const o = props.options ?? {};
  const shell = new ShellModel({ mode: 'auto', compactWidth: DefaultViewerLayout.compactBelowPx, size: o.size });
  const stage = new StageModel({ empty: false });
  onCleanup(() => stage.dispose());
  const menu = new State<string | undefined>(o.menu);
  mock.connect((view) => shell.show(view));
  // Stand-ins named as commands.md names them.
  mock.plugin.register('view.open', (a: { view: string }) => {
    if (a.view === 'commands') menu.set('');
    else shell.show(a.view);
    return { ok: true, changed: false };
  });

  const views: ShellViewDef[] = [
    elsewhere('home', 'Home', 'molstar', 'head', 0),
    elsewhere('scene', 'Scene', 'layers', 'strip', 1),
    elsewhere('selection', 'Selection', 'mouse-pointer-click', 'strip', 2),
    elsewhere('snapshots', 'Snapshots', 'camera', 'strip', 3),
    elsewhere('history', 'History', 'history', 'foot', 10),
    // The extension's Conditional rail tab (always shown): its label the tooltip, "Console" the header.
    {
      id: 'console',
      title: 'PyMOL and VMD console',
      heading: 'Console',
      icon: 'terminal',
      place: 'foot',
      order: 10.5,
      fill: true,
      actions: domView(() => <ConsoleActions mock={mock} />),
      render: domView(() => <ConsoleView mock={mock} />),
    },
    elsewhere('settings', 'Settings', 'settings', 'foot', 11),
    elsewhere('help', 'Help', 'circle-help', 'foot', 12),
  ];
  shell.registerViews(views);
  shell.registerRailItems([
    {
      id: 'commands',
      icon: 'command',
      title: 'Commands',
      caption: '⌘K',
      corner: true,
      run: () => mock.plugin.commands.run('view.open', { view: 'commands' }),
    },
  ]);
  shell.show('console');

  const prefixes = mock.prefixes(() => menu.set(undefined));
  const main = (m: { pane: import('@molstar/ui/shell/shell-model').PanePort }) => (
    <Stage
      model={stage}
      emptyMark={GlassEmptyMark}
      canvas={<Canvas />}
      status={<StatusLine status={mock.status} scope={{ id: m.pane.id, rest: true }} />}
      chips={<StatusChips status={mock.status} />}
      insets={m.pane.insets}
      overlays={
        <Show when={derive(menu, (t) => (t === undefined ? undefined : { text: t }))}>
          {(s) => (
            <CommandMenu
              manager={mock.manager}
              initial={s.text}
              prefixes={prefixes}
              onClose={() => menu.set(undefined)}
            />
          )}
        </Show>
      }
    />
  );

  return (
    <div style="width: 100%; height: 100%; display: flex; background: var(--msui-bg); color: var(--msui-text);">
      <ShellView
        shell={shell}
        main={(m) => main(m as never)}
        dropFormats={DropFormats}
        onDropFiles={(files) => {
          const script = files.find((f) => /\.(pml|tcl|vmd)$/i.test(f.name));
          if (!script) return;
          void script.text().then((text) => mock.openScript(script.name, text));
        }}
      />
    </div>
  );
}

/** The mock's own controls, outside the viewer (as the Commands mock's): what a person would do with a file. */
export function MockControls(props: { mock: ConsoleMock }) {
  return (
    <div
      style="display: flex; align-items: center; gap: var(--msui-space-2); flex-wrap: wrap; padding: var(--msui-space-2) var(--msui-space-4);"
      data-mock="controls"
    >
      <strong>Mock controls</strong>
      <Button
        size="xs"
        icon={<Icon name="file-code" />}
        onClick={() => props.mock.openScript(BindingSiteScript.name, BindingSiteScript.text)}
      >
        Drop binding-site.pml and 1cbs.cif on the viewer
      </Button>
    </div>
  ) as Child;
}
