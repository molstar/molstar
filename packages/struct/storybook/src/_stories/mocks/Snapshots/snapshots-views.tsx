/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Snapshots views (views.md, Snapshots and the Story card; visual-language.md): the list under its toolbar (Add,
// what it includes, Play, Story, the list's view: compact or expanded), the editor of the current one below it, the Story card in the panel's place (the
// step row, the description in `@molstar/ui`'s `Markdown` with the host markdown.md describes, the transition
// scrubber, the audio bar in its footer), and the stage with the fake canvas, the toast line and Restore. Every control
// is `@molstar/ui`'s; every action runs a command.

import { derive, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Button } from '@molstar/ui/components/button/button';
import { type ContextMenuItem, openContextMenu } from '@molstar/ui/components/context-menu/context-menu';
import { Expandable } from '@molstar/ui/components/expandable/expandable';
import { Icon } from '@molstar/ui/components/icon/icon';
import { Markdown } from '@molstar/ui/components/markdown/markdown';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { type StepperModel, withoutTitle } from '@molstar/ui/components/playback/stepper-model';
import { StepCard, TimelineRow } from '@molstar/ui/components/playback/playback';
import { Popover } from '@molstar/ui/components/popover/popover';
import { ScrollArea } from '@molstar/ui/components/scroll-area/scroll-area';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { reorderRows } from '@molstar/ui/components/reorder/drag-to-reorder';
import { installTooltips } from '@molstar/ui/components/tooltip/tooltip';
import { Toolbar, type ToolbarGroup } from '@molstar/ui/components/toolbar/toolbar';
import { type Child, domView, For, onCleanup, Show, watch } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { ShellModel, type ShellViewDef } from '@molstar/ui/shell/shell-model';
import {
  ViewEmpty,
  ViewError,
  ViewFooter,
  ViewFrame,
  ViewRow,
  ViewStack,
  ViewToolbar,
} from '@molstar/ui/shell/view-frame';
import { StatusLine } from '@molstar/ui/status/status-line';
import { FakeCanvas, Thumb } from './snapshots-canvas.js';
import { defaultShowFor, type Look, type Snapshot, views } from './snapshots-data.js';
import { includeOptions, type ListView, restoreMs, type SnapshotsMock } from './snapshots-model.js';
import { textifyLinks } from './snapshots-links.js';

const root = (el: Element) => el.closest<HTMLElement>('.msui-root') ?? document.body;

/**
 * A view in a docked frame (the shell hosts it in the built viewer): its ✕ (shell §3.1: every frame has one), none for a
 * frame nested in a fill view (`closable: false`: the outer frame's ✕ closes the view); `head: 'none'` where the outer
 * header already names it.
 */
function Frame(props: {
  title: string;
  icon?: ShellViewDef['icon'];
  kind?: ShellViewDef['kind'];
  fill?: boolean;
  head?: 'header' | 'none';
  closable?: boolean;
  /** The header's own content (a title that follows a state); the title stays its name. */
  heading?: ShellViewDef['heading'];
  onClose?: () => void;
  view: () => Child;
}) {
  const shell = new ShellModel();
  const id = `snapshots-${props.title}`;
  const def: ShellViewDef = {
    id,
    title: props.title,
    kind: props.kind,
    icon: props.icon ?? 'camera',
    fill: props.fill,
    heading: props.heading,
    render: domView(props.view),
  };
  shell.registerViews([def]);
  return (
    <ViewFrame
      shell={shell}
      ref={id}
      def={def}
      placement="docked"
      head={props.head}
      onClose={props.closable === false ? undefined : (props.onClose ?? (() => {}))}
    />
  );
}

/** The first line of a description for the row: its first text line, links and marks read as text. */
function firstLine(markdown: string): string {
  const line = markdown
    .split('\n')
    .map((l) => l.trim())
    .find((l) => l && !l.startsWith('#') && !l.startsWith('|') && !l.startsWith('-'));
  return (line ?? '')
    .replace(/!\[[^\]]*\]\([^)]*\)/g, '')
    .replace(/\[([^\]]+)\]\([^)]*\)/g, '$1')
    .replace(/[*`]/g, '')
    .trim();
}

// --- The list ---

// A touch drag on a row reorders it, a vertical swipe still scrolls (behaviour, not a look).
const rowStyles = `.snap-list [data-id] { touch-action: pan-y; }`;

function rowMenu(m: SnapshotsMock, s: Snapshot): ContextMenuItem[] {
  const i = m.index(s.id);
  const last = m.steps.value.length - 1;
  const run = (id: string, a: Record<string, unknown>) => () => void m.plugin.commands.run(id, { id: s.id, ...a });
  return [
    { id: 'retake', label: 'Retake snapshot', icon: 'camera', run: run('snapshot.retake', {}) },
    {
      id: 'up',
      label: 'Move up',
      icon: 'arrow-up',
      shortcut: 'Alt+↑',
      disabled: i === 0 ? 'It is the first.' : undefined,
      run: run('snapshot.move', { index: i - 1 }),
    },
    {
      id: 'down',
      label: 'Move down',
      icon: 'arrow-down',
      shortcut: 'Alt+↓',
      disabled: i === last ? 'It is the last.' : undefined,
      run: run('snapshot.move', { index: i + 1 }),
    },
    { id: 'remove', label: 'Remove', icon: 'trash-2', separated: true, run: run('snapshot.remove', {}) },
  ];
}

function SnapshotRow(props: { mock: SnapshotsMock; snapshot: Snapshot; number: number }) {
  const { mock: m, snapshot } = props;
  const id = snapshot.id;
  // The row follows the snapshot in the list (a rename, a retake); its thumbnail is its look's own picture.
  const now = derive(m.steps, (steps) => steps.find((s) => s.id === id) ?? snapshot);
  const apply = () => m.plugin.commands.run('snapshot.apply', { id });
  return (
    <ViewRow
      role="option"
      tabIndex={0}
      data-id={id}
      aria-selected={derive(m.currentId, (c) => String(c === id))}
      // Compact: one line, the grip in the slot (on hover, an action), so the names start on one column; expanded: an lg
      // row, the picture in its media slot (itself the handle), the grip for a step without one (styles §8.5).
      size={derive(m.listView, (v) => (v === 'expanded' ? 'lg' : 'md'))}
      icon={
        derive(
          [m.listView, now],
          (v, s) =>
            (v !== 'expanded' || s.picture === false ? (
              <span data-grip="" data-tip="Drag to reorder">
                <Icon name="grip-vertical" />
              </span>
            ) : (
              <Thumb look={s.look} view={views[s.look.zoom]} />
            )) as Child,
        ) as never
      }
      label={derive([m.steps, now], (steps, s) => `${steps.findIndex((x) => x.id === id) + 1}. ${s.title}`)}
      description={derive(now, (s) => `#${s.key} · ${firstLine(s.description)}`)}
      onClick={apply}
      onKeyDown={(e: KeyboardEvent) => {
        const i = m.index(id);
        if (e.altKey && (e.key === 'ArrowUp' || e.key === 'ArrowDown')) {
          e.preventDefault();
          m.plugin.commands.run('snapshot.move', { id, index: i + (e.key === 'ArrowUp' ? -1 : 1) });
          queueMicrotask(() =>
            (e.currentTarget as HTMLElement | null)?.parentElement
              ?.querySelector<HTMLElement>(`[data-id="${id}"]`)
              ?.focus(),
          );
        } else if (e.key === 'Enter' || e.key === ' ') {
          e.preventDefault();
          apply();
        }
      }}
      trailing={
        <>
          <Button
            variant="ghost"
            size="xs"
            title="Retake snapshot: replace it with the current scene"
            aria-label={`Retake ${snapshot.title}`}
            icon={<Icon name="camera" />}
            onClick={(e) => {
              e.stopPropagation();
              m.plugin.commands.run('snapshot.retake', { id });
            }}
          />
          <Button
            variant="ghost"
            size="xs"
            title="More"
            aria-label={`More for ${snapshot.title}`}
            icon={<Icon name="ellipsis" />}
            onClick={(e) => {
              e.stopPropagation();
              const r = (e.currentTarget as HTMLElement).getBoundingClientRect();
              openContextMenu(root(e.currentTarget as HTMLElement), { x: r.left, y: r.bottom }, rowMenu(m, now.value));
            }}
          />
        </>
      }
    />
  );
}

function SnapshotList(props: { mock: SnapshotsMock }) {
  const m = props.mock;
  return (
    <ScrollArea
      edge
      class="snap-list"
      role="listbox"
      aria-label="Snapshots"
      ref={(el: HTMLElement) =>
        reorderRows(el, '[data-id]', (id, index) => void m.plugin.commands.run('snapshot.move', { id, index }))
      }
    >
      <style>{rowStyles}</style>
      <For each={m.steps} by={(s) => s.id}>
        {(s) => <SnapshotRow mock={m} snapshot={s} number={0} />}
      </For>
    </ScrollArea>
  );
}

const includeParams = {
  include: PD.MultiSelect(['scene', 'camera'], includeOptions as never, { label: 'Include' }),
};

function SnapshotsToolbar(props: { mock: SnapshotsMock }) {
  const m = props.mock;
  const anchor = new State<HTMLElement | undefined>(undefined);
  const form = new ParamsFormModel(includeParams, { include: [...m.include.value] } as never, {
    onChange: (next) => m.include.set([...((next as { include: string[] }).include ?? [])]),
  });
  const playable = derive(m.steps, (s) => s.length > 1);
  return (
    <>
      <ViewToolbar label="Snapshots">
        <Button
          variant="ghost"
          size="sm"
          icon={<Icon name="plus" />}
          title="Add the current scene as a snapshot"
          onClick={() => m.plugin.commands.run('snapshot.add', { include: m.include.value })}
        >
          Add
        </Button>
        <Button
          variant="ghost"
          size="sm"
          icon={<Icon name="sliders-horizontal" />}
          title="What a snapshot includes"
          aria-haspopup="dialog"
          onClick={(e) => {
            const el = e.currentTarget as HTMLElement;
            anchor.set(anchor.value ? undefined : el);
          }}
        />
        <span style="flex: 1;" />
        <Button
          variant="ghost"
          size="sm"
          icon={
            <Show when={m.playing} fallback={() => <Icon name="play" />}>
              {() => <Icon name="pause" />}
            </Show>
          }
          title={derive([m.playing, playable], (p, ok) =>
            !ok ? 'Two or more snapshots to play' : p ? 'Pause the story' : 'Play the story',
          )}
          disabled={derive(playable, (ok) => !ok)}
          onClick={() => m.plugin.commands.run(m.playing.value ? 'snapshot.stop' : 'snapshot.play', {})}
        />
        <Button
          variant="ghost"
          size="sm"
          icon={<Icon name="book-open" />}
          title="Open the Story card"
          onClick={() => m.plugin.commands.run('view.open', { view: 'story' })}
        />
        <Segmented<ListView>
          aria-label="View"
          size="sm"
          iconOnly
          value={m.listView}
          options={[
            { value: 'compact', label: 'Compact: one line a snapshot', icon: 'list' },
            { value: 'expanded', label: 'Expanded: the pictures', icon: 'layout-list' },
          ]}
        />
      </ViewToolbar>
      <Show when={anchor}>
        {(a) => (
          <Popover
            anchor={a}
            column={a.closest<HTMLElement>('[data-snap-panel]')}
            onClose={() => anchor.set(undefined)}
            aria-label="What a snapshot includes"
          >
            <ParamsForm form={form} />
          </Popover>
        )}
      </Show>
    </>
  );
}

export function SnapshotsView(props: { mock: SnapshotsMock }) {
  const m = props.mock;
  return (
    <Frame
      title="Snapshots"
      head="none"
      closable={false}
      fill
      view={() => (
        <>
          <SnapshotsToolbar mock={m} />
          <Show
            when={derive(m.steps, (s) => s.length > 0)}
            fallback={() => (
              <ViewEmpty
                action={
                  <Button
                    variant="primary"
                    size="sm"
                    icon={<Icon name="plus" />}
                    onClick={() => m.plugin.commands.run('snapshot.add', { include: m.include.value })}
                  >
                    Add
                  </Button>
                }
              >
                No snapshots. Add the current scene as one.
              </ViewEmpty>
            )}
          >
            {() => <SnapshotList mock={m} />}
          </Show>
        </>
      )}
    />
  );
}

// --- The editor ---

const editorParams = {
  title: PD.Text('', { label: 'Name' }),
  key: PD.Text('', { label: 'Key' }),
  showFor: PD.Numeric(defaultShowFor, { min: 0.5, max: 60, step: 0.5 }, { label: 'Show for' }),
  description: PD.Text('', { label: 'Description', multiline: true }),
};

/** The current snapshot's editor, below the list: name, key, show for, the description and its preview. */
export function SnapshotEditor(props: { mock: SnapshotsMock }) {
  const m = props.mock;
  const keyError = new State<string | undefined>(undefined);
  const valuesOf = (s: Snapshot) => ({
    title: s.title,
    key: s.key,
    showFor: s.showFor ?? defaultShowFor,
    description: s.description,
  });
  let host: HTMLElement | undefined;
  let editing: string | undefined;
  const form = new ParamsFormModel(
    editorParams,
    valuesOf(m.current.value ?? ({ title: '', key: '', description: '' } as Snapshot)) as never,
    {
      onChange: (next, changed) => {
        const id = m.currentId.value;
        if (!id) return;
        const v = next as ReturnType<typeof valuesOf>;
        editing = changed;
        try {
          if (changed === 'title') m.plugin.commands.run('snapshot.rename', { id, title: v.title });
          else if (changed === 'key') {
            const r = m.plugin.commands.run('snapshot.set-key', { id, key: v.key });
            keyError.set(r.ok ? undefined : `${r.message} ${r.hint ?? ''}`);
          } else if (changed === 'showFor') m.plugin.commands.run('snapshot.set-duration', { id, showFor: v.showFor });
          else if (changed === 'description')
            m.plugin.commands.run('snapshot.set-description', { id, description: v.description });
        } finally {
          editing = undefined;
        }
      },
    },
  );
  // The form follows another snapshot, and the list's changes to this one, except while a field of it has the focus.
  watch([m.current], () => {
    const s = m.current.value;
    if (!s || editing) return;
    if (host?.contains(document.activeElement) && keyError.value) return;
    keyError.set(undefined);
    form.load(valuesOf(s) as never);
  });
  const marks = m.host({ preview: true });
  const description = derive(m.current, (s) =>
    s ? textifyLinks(s.description, { hasCommand: (id) => m.plugin.commands.has(id) }) : '',
  );
  return (
    <Frame
      title="Snapshot"
      icon="camera"
      closable={false}
      kind={derive(
        [m.steps, m.currentId],
        (steps, id) => `${steps.findIndex((x) => x.id === id) + 1} of ${steps.length}`,
      )}
      view={() => (
        <ViewStack gap="sections">
          <div ref={(el: HTMLElement) => (host = el)} data-mock="editor-form">
            <ParamsForm form={form} units={{ showFor: 's' }} />
          </div>
          <Show when={keyError}>{(e) => <ViewError>{e}</ViewError>}</Show>
          <div style="display: contents;" ref={(el: HTMLElement) => onCleanup(marks.watch(el))}>
            <Expandable title="Preview" open>
              {() => (
                <div class="msui-block" data-mock="preview">
                  <Show
                    when={derive(description, (d) => d.trim().length > 0)}
                    fallback={() => <ViewEmpty>Nothing to preview yet.</ViewEmpty>}
                  >
                    {() => <Show when={description}>{(source) => <Markdown source={source} host={marks.host} />}</Show>}
                  </Show>
                </div>
              )}
            </Expandable>
          </div>
        </ViewStack>
      )}
    />
  );
}

// --- The Story card ---

const clock = (s: number) => `${Math.floor(s / 60)}:${String(Math.floor(s % 60)).padStart(2, '0')}`;

/** The audio bar in the card's footer: the source, the time, play or pause, stop (markdown.md, Images and audio). */
function AudioBar(props: { mock: SnapshotsMock }) {
  const m = props.mock;
  const a = m.audio;
  const run = (id: string) => () => void m.plugin.commands.run(id, {});
  return (
    <ViewRow
      data-mock="audio"
      icon={derive(a, (s) => (<Icon name={s.state === 'failed' ? 'circle-alert' : 'volume-2'} />) as Child) as never}
      label={derive(a, (s) => s.src?.split('/').pop() ?? '')}
      description={derive(a, (s) =>
        s.state === 'failed'
          ? (s.reason ?? 'It failed.')
          : s.state === 'loading'
            ? 'Loading…'
            : `${clock(s.time)} / ${clock(s.duration)}`,
      )}
      trailing={
        <>
          <Show when={derive(a, (s) => s.state !== 'failed')}>
            {() => (
              <>
                <Button
                  variant="ghost"
                  rowState
                  size="xs"
                  icon={
                    <Show
                      when={derive(a, (s) => s.state === 'playing' || s.state === 'loading')}
                      fallback={() => <Icon name="play" />}
                    >
                      {() => <Icon name="pause" />}
                    </Show>
                  }
                  title={derive(a, (s) => (s.state === 'playing' ? 'Pause' : 'Play'))}
                  onClick={run('audio.toggle')}
                />
                <Button
                  variant="ghost"
                  rowState
                  size="xs"
                  icon={<Icon name="square" />}
                  title="Stop"
                  onClick={run('audio.stop')}
                />
              </>
            )}
          </Show>
          <Button
            variant="ghost"
            rowState
            size="xs"
            icon={<Icon name="x" />}
            title="Close the player"
            onClick={run('audio.close')}
          />
        </>
      }
    />
  );
}

/** The Story card: in the panel's place (views.md, Story card), a persistent card; Back or ✕ returns to the list. */
export function StoryCard(props: { mock: SnapshotsMock }) {
  const m = props.mock;
  const marks = m.host();
  m.stepper.markdown = marks.host;
  // The header carries the step's title; the card's own bar keeps the position and the controls.
  const cardModel = Object.create(m.stepper, {
    title: { value: new State<string | undefined>(undefined) },
    description: {
      value: derive([m.stepper.description!, m.stepper.title], (d, t) => (d ? withoutTitle(d, t ?? '') : d)),
    },
  }) as StepperModel;
  const hasTransition = derive(m.transition.duration!, (d) => d > 0);
  const audioShown = derive(m.audio, (a) => a.state !== 'idle');
  return (
    <Frame
      title="Story"
      heading={() => <span>{derive(m.stepper.title, (t) => t ?? 'Story')}</span>}
      icon="book-open"
      fill
      onClose={() => m.plugin.commands.run('view.open', { view: 'snapshots' })}
      view={() => (
        <div
          style="display: contents;"
          data-mock="story"
          ref={(el: HTMLElement) => {
            onCleanup(marks.watch(el));
            // Escape returns to the list, as the header's ✕ does.
            el.addEventListener(
              'keydown',
              (e) => e.key === 'Escape' && m.plugin.commands.run('view.open', { view: 'snapshots' }),
            );
          }}
        >
          <Show
            when={derive(m.steps, (s) => s.length > 0)}
            fallback={() => (
              <ViewEmpty
                action={
                  <Button
                    variant="ghost"
                    size="sm"
                    onClick={() => m.plugin.commands.run('view.open', { view: 'snapshots' })}
                  >
                    Snapshots
                  </Button>
                }
              >
                There is no story. Add snapshots to tell one.
              </ViewEmpty>
            )}
          >
            {() => (
              <>
                <StepCard model={cardModel} label="Story" bare />
                <Show when={hasTransition}>
                  {() => (
                    <ViewRow
                      data-mock="transition"
                      icon="film"
                      label="Transition"
                      content={<TimelineRow model={m.transition} label="Transition" lead={false} />}
                    />
                  )}
                </Show>
              </>
            )}
          </Show>
          <Show when={audioShown}>
            {() => (
              <ViewFooter>
                <AudioBar mock={m} />
              </ViewFooter>
            )}
          </Show>
        </div>
      )}
    />
  );
}

// --- The stage ---

const lookLabels: Record<Look['color'], string> = {
  chain: 'Chain ID',
  'secondary-structure': 'Secondary structure',
  uniform: 'Uniform',
};
const nextOf = <T,>(list: readonly T[], v: T): T => list[(list.indexOf(v) + 1) % list.length];

/** "Removed … · Restore": what the person may act on, so it is a pill and not a toast (the last removal only). */
function RestorePill(props: { mock: SnapshotsMock }) {
  const m = props.mock;
  const groups = derive(m.removed, (r): readonly ToolbarGroup[] =>
    r
      ? [
          {
            id: 'restore',
            label: 'Snapshot removed',
            items: [
              {
                id: 'restore',
                icon: 'undo-2',
                title: `Restore "${r.snapshot.title}" (shown for ${restoreMs / 1000} s)`,
                caption: `Removed "${r.snapshot.title}" · Restore`,
                run: () => m.plugin.commands.run('snapshot.restore-removed', {}),
              },
            ],
          },
        ]
      : [],
  );
  return (
    <Show when={derive(m.removed, (r) => !!r)}>
      {() => (
        <div style="position: absolute; right: var(--msui-space-3); bottom: var(--msui-space-3);" data-mock="restore">
          <Toolbar groups={groups} grouping="separators" elevated menuSide="above" aria-label="Restore" />
        </div>
      )}
    </Show>
  );
}

const rowStyle = 'display: flex; align-items: center; gap: var(--msui-space-2); flex-wrap: wrap;';

export function Stage(props: { mock: SnapshotsMock }) {
  const m = props.mock;
  const view = m.camera.asReadonly;
  const set = (look: Partial<Look>) => m.plugin.commands.run('scene.set-look', { look });
  return (
    <div style="flex: 1; min-width: 0; display: grid; grid-template-rows: 1fr auto; background: var(--msui-surface-sunken);">
      <div style="position: relative; min-height: 0;" data-mock="canvas">
        <FakeCanvas look={m.live.asReadonly} view={view} lit={m.lit.asReadonly} />
        <div style="position: absolute; left: var(--msui-space-3); bottom: var(--msui-space-3);" data-mock="status">
          <StatusLine status={m.status} />
        </div>
        <RestorePill mock={m} />
      </div>
      <div
        style={`${rowStyle} padding: var(--msui-space-2) var(--msui-space-3); font-size: var(--msui-text-xs);`}
        data-mock="controls"
      >
        <strong>Mock controls</strong>
        <Button
          size="xs"
          pressed={derive(m.live, (l) => l.surface)}
          onClick={() => set({ surface: !m.live.value.surface })}
        >
          Surface
        </Button>
        <Button
          size="xs"
          pressed={derive(m.live, (l) => l.ligand)}
          onClick={() => set({ ligand: !m.live.value.ligand })}
        >
          Ligand
        </Button>
        <Button
          size="xs"
          onClick={() =>
            set({ color: nextOf(['chain', 'secondary-structure', 'uniform'] as const, m.live.value.color) })
          }
        >
          {derive(m.live, (l) => `Color: ${lookLabels[l.color]}`)}
        </Button>
        <Button
          size="xs"
          onClick={() => set({ zoom: nextOf(['all', 'pocket', 'ligand', 'helix'] as const, m.live.value.zoom) })}
        >
          {derive(m.live, (l) => `Zoom: ${l.zoom}`)}
        </Button>
        <span>
          link channel: {derive(m.lit, (l) => (l.size ? [...l].join(', ') : 'none'))} · audio:{' '}
          {derive(m.audio, (a) => a.state)}
        </span>
      </div>
    </div>
  );
}

/**
 * The panel's place: the Snapshots view (a docked view with its ✕, the list's frame over the editor's), or the Story
 * card; one at a time.
 */
export function Panel(props: { mock: SnapshotsMock; width: number }) {
  const m = props.mock;
  return (
    <div
      ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      data-tip-edge="right"
      data-snap-panel=""
      style={`width: ${props.width}px; flex: none; display: flex; flex-direction: column; min-height: 0; position: relative; background: var(--msui-surface); box-shadow: -1px 0 0 var(--msui-line);`}
    >
      <Show
        when={derive(m.panel, (p) => p === 'story')}
        fallback={() => (
          <Frame
            title="Snapshots"
            fill
            view={() => (
              <>
                <div style="flex: 1; min-height: 0; display: flex; flex-direction: column;">
                  <SnapshotsView mock={m} />
                </div>
                <Show when={derive(m.current, (c) => !!c)}>
                  {() => (
                    <div style="height: 380px; flex: none; display: flex; flex-direction: column;" data-mock="editor">
                      <SnapshotEditor mock={m} />
                    </div>
                  )}
                </Show>
              </>
            )}
          />
        )}
      >
        {() => (
          <div style="flex: 1; min-height: 0; display: flex; flex-direction: column;">
            <StoryCard mock={m} />
          </div>
        )}
      </Show>
    </div>
  );
}
