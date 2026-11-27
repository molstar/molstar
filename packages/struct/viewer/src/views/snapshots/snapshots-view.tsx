/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Snapshots tab (viewer › Snapshots): its toolbar (Add with what it includes, Play, the list's view), "Removed … · Restore", the numbered rows in their compact or expanded view (click or Enter applies;
// Retake and "…" on hover; drag or Alt+↑/↓ reorders), and the current step's editor under them (name, key, show for,
// the description with its preview, whose links run nothing). A chunk of its own (`snapshots-tab.ts`).

import { derive, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Button } from '@molstar/ui/components/button/button';
import { openContextMenu } from '@molstar/ui/components/context-menu/context-menu';
import { Expandable } from '@molstar/ui/components/expandable/expandable';
import { Icon } from '@molstar/ui/components/icon/icon';
import { Markdown, type MarkdownHost } from '@molstar/ui/components/markdown/markdown';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { Popover } from '@molstar/ui/components/popover/popover';
import { reorderRows } from '@molstar/ui/components/reorder/drag-to-reorder';
import { ScrollArea } from '@molstar/ui/components/scroll-area/scroll-area';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { domView, For, onCleanup, Show, watch } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { PinnedHeader, ViewDivider, ViewEmpty, ViewRow, ViewStack, ViewToolbar } from '@molstar/ui/shell/view-frame';
import type { SessionLevel, StructResult } from '@molstar/struct-plugin';
import { createMarkdownHost } from '../../markdown.js';
import type { StructViewContext } from '../../spec.js';
import { IncludeLevels, type ListView, type SnapshotRow, SnapshotsPanelModel } from './snapshots-model.js';

/** The editor's height under the list (the list fills the rest). */
export const EditorHeightPx = 360;

const rootOf = (el: Element) => el.closest<HTMLElement>('.msui-root') ?? document.body;

/** A row's picture in the expanded view (an object URL of the step's image, revoked with the row). */
function Picture(props: { model: SnapshotsPanelModel; row: SnapshotRow }) {
  const blob = props.model.picture(props.row.key);
  if (!blob)
    return (
      <span data-grip="" data-tip="Drag to reorder">
        <Icon name="grip-vertical" />
      </span>
    );
  const url = URL.createObjectURL(blob);
  onCleanup(() => URL.revokeObjectURL(url));
  return <img src={url} alt="" draggable={false} data-grip="" />;
}

function Row(props: { model: SnapshotsPanelModel; row: SnapshotRow }) {
  const { model } = props;
  const key = props.row.key;
  const row = derive(model.rows, (rows) => rows.find((r) => r.key === key) ?? props.row);
  const title = (r: SnapshotRow) => r.title || r.key;
  const more = (e: MouseEvent) => {
    e.stopPropagation();
    const at = (e.currentTarget as HTMLElement).getBoundingClientRect();
    openContextMenu(rootOf(e.currentTarget as HTMLElement), { x: at.left, y: at.bottom }, model.rowMenu(key));
  };
  return (
    <ViewRow
      role="option"
      tabIndex={0}
      data-id={key}
      aria-selected={derive(model.current, (c) => String(c === key))}
      size={derive(model.listView, (v) => (v === 'expanded' ? 'lg' : 'md'))}
      // compact: the slot kept, the grip in it; expanded: the picture, or the grip where there is none (every name on one
      // column, viewer › Snapshots)
      icon={
        derive(model.listView, (v) =>
          v === 'expanded' ? (
            <Picture model={model} row={props.row} />
          ) : (
            <span data-grip="" data-tip="Drag to reorder">
              <Icon name="grip-vertical" />
            </span>
          ),
        ) as never
      }
      label={derive(row, (r) => `${r.number}. ${title(r)}`)}
      description={derive(row, (r) => (r.line ? `#${r.key} · ${r.line}` : `#${r.key}`))}
      onClick={() => void model.apply(key)}
      onKeyDown={(e: KeyboardEvent) => {
        if (e.altKey && (e.key === 'ArrowUp' || e.key === 'ArrowDown')) {
          e.preventDefault();
          const list = (e.currentTarget as HTMLElement).parentElement;
          void model.moveBy(key, e.key === 'ArrowUp' ? -1 : 1)?.then(() => {
            list?.querySelector<HTMLElement>(`[data-id="${CSS.escape(key)}"]`)?.focus();
          });
        } else if (e.key === 'Enter' || e.key === ' ') {
          e.preventDefault();
          void model.apply(key);
        }
      }}
      trailing={
        <>
          <Button
            variant="ghost"
            size="xs"
            title="Retake snapshot: the current scene replaces it"
            aria-label={derive(row, (r) => `Retake ${title(r)}`)}
            icon={<Icon name="camera" />}
            onClick={(e: MouseEvent) => {
              e.stopPropagation();
              void model.retake(key);
            }}
          />
          <Button
            variant="ghost"
            size="xs"
            title="More"
            aria-label={derive(row, (r) => `More for ${title(r)}`)}
            aria-haspopup="menu"
            icon={<Icon name="ellipsis" />}
            onClick={more}
          />
        </>
      }
    />
  );
}

function List(props: { model: SnapshotsPanelModel }) {
  const { model } = props;
  return (
    <ScrollArea
      edge
      class="msui-list"
      role="listbox"
      aria-label="Snapshots"
      data-snapshots-list=""
      // the whole row is the handle past the click slop (a click still applies)
      ref={(el: HTMLElement) => reorderRows(el, '[data-id]', (key, to) => void model.move(key, to))}
    >
      <For each={model.rows} by={(r) => r.key}>
        {(r) => <Row model={model} row={r} />}
      </For>
    </ScrollArea>
  );
}

const includeParams = {
  include: PD.MultiSelect<SessionLevel>(
    ['data', 'scene', 'camera'],
    IncludeLevels.map(([l, n]) => [l, n]),
    {
      label: 'Include',
      description: 'What a new snapshot keeps of the scene',
    },
  ),
};

/** What Add includes: a standing choice in a popover beside Add (kept per viewer). */
function IncludePopover(props: { model: SnapshotsPanelModel; anchor: HTMLElement; onClose(): void }) {
  const { model } = props;
  const form = new ParamsFormModel(
    includeParams,
    { include: [...model.include.value] },
    { onChange: (v) => void model.setInclude(v.include) },
  );
  watch([model.include], () => form.load({ include: [...model.include.value] }));
  return (
    <Popover
      anchor={props.anchor}
      column={props.anchor.closest<HTMLElement>('[data-snapshots-panel]')}
      title="What a snapshot includes"
      onClose={props.onClose}
    >
      <ParamsForm form={form} />
    </Popover>
  );
}

function Toolbar(props: { model: SnapshotsPanelModel }) {
  const { model } = props;
  const anchor = new State<HTMLElement | undefined>(undefined);
  const view = new State<ListView>(model.listView.value);
  watch([model.listView], () => view.set(model.listView.value));
  return (
    <>
      <ViewToolbar label="Snapshots">
        <Button
          variant="ghost"
          size="sm"
          icon={<Icon name="plus" />}
          title={derive(model.include, (l) => `Add the current scene as a snapshot (${l.join(', ')})`)}
          onClick={() => void model.add()}
        >
          Add
        </Button>
        <Button
          variant="ghost"
          size="sm"
          icon={<Icon name="sliders-horizontal" />}
          title="What a snapshot includes"
          aria-haspopup="dialog"
          aria-expanded={derive(anchor, (a) => !!a)}
          onClick={(e: MouseEvent) => anchor.set(anchor.value ? undefined : (e.currentTarget as HTMLElement))}
        />
        <span style="flex: 1;" />
        <Show when={derive(model.count, (n) => n > 0)}>
          {() => (
            <Button
              variant="ghost"
              size="sm"
              icon={
                <Show when={model.playing} fallback={() => <Icon name="play" />}>
                  {() => <Icon name="pause" />}
                </Show>
              }
              title={derive([model.playing, model.playable], (p, ok) =>
                !ok ? 'Two or more snapshots to play' : p ? 'Pause the story' : 'Play the story',
              )}
              disabled={derive(model.playable, (ok) => !ok)}
              onClick={() => void model.togglePlay()}
            />
          )}
        </Show>
        <Button
          variant="ghost"
          size="sm"
          icon={<Icon name="book-open" />}
          title="Open the Story card"
          onClick={() => void model.openStory()}
        />
        <Segmented<ListView>
          aria-label="List view"
          size="sm"
          iconOnly
          value={view}
          onChange={(v) => void model.setListView(v)}
          options={[
            { value: 'compact', label: 'Compact: one line a snapshot', icon: 'list' },
            { value: 'expanded', label: 'Expanded: the pictures', icon: 'layout-list' },
          ]}
        />
      </ViewToolbar>
      <Show when={anchor}>
        {(a) => <IncludePopover model={model} anchor={a} onClose={() => anchor.set(undefined)} />}
      </Show>
    </>
  );
}

/** "Removed "View 3" · Restore" for `viewerSpec.restoreMs` (never an undo step). */
function RestoreRow(props: { model: SnapshotsPanelModel }) {
  const { model } = props;
  return (
    <Show when={model.removed}>
      {(r) => (
        <div class="msui-list" data-snapshots-restore="">
          <ViewRow
            icon="trash-2"
            label={`Removed "${r.title}"`}
            trailing={
              <Button
                variant="ghost"
                size="xs"
                rowState
                icon={<Icon name="undo-2" />}
                onClick={() => void model.restore()}
              >
                Restore
              </Button>
            }
          />
        </div>
      )}
    </Show>
  );
}

const editorParams = {
  name: PD.Text('', { label: 'Name' }),
  key: PD.Text('', { label: 'Key', description: 'Links name it: [text](#key)' }),
  showFor: PD.Numeric(
    1.5,
    { min: 0, max: 600, step: 0.5 },
    { label: 'Show for', description: 'While the story plays' },
  ),
  description: PD.Text('', { label: 'Description', multiline: true, description: 'Markdown, with links' }),
};

/** The current step's editor: name, key (checked as typed, EC-181), show for, the description and its preview. */
function Editor(props: { model: SnapshotsPanelModel; host: MarkdownHost }) {
  const { model } = props;
  const values = (v = model.editor.value) => ({
    name: v?.name ?? '',
    key: v?.key ?? '',
    showFor: v?.showFor ?? 1.5,
    description: v?.description ?? '',
  });
  const form = new ParamsFormModel(editorParams, values(), {
    onChange(v, changed) {
      if (changed === 'name') void model.rename(v.name);
      else if (changed === 'showFor') void model.setShowFor(v.showFor);
      else if (changed === 'description') void model.setDescription(v.description);
      else if (changed === 'key') {
        const problem = model.keyProblem(v.key);
        form.setError('key', problem);
        if (!problem) void model.setKey(v.key);
      }
    },
  });
  let host: HTMLElement | undefined;
  // the form follows the step (another one, or this one changed elsewhere); a field being typed in keeps its text
  watch([model.editor], () => {
    if (host?.contains(document.activeElement) && form.errors.value.key) return;
    form.setError('key', undefined);
    form.load(values());
  });
  const description = derive(model.editor, (v) => v?.description ?? '');
  return (
    <section
      aria-label="Snapshot"
      data-snapshots-editor=""
      style={`height: ${EditorHeightPx}px; box-sizing: border-box; flex: none; display: flex; flex-direction: column; min-height: 0;`}
    >
      <PinnedHeader
        header={
          <div class="msui-list">
            <ViewRow
              icon="camera"
              label={derive([model.rows, model.current], (rows, c) => {
                const r = rows.find((x) => x.key === c);
                return r ? r.title || r.key : '';
              })}
              description={derive([model.rows, model.current], (rows, c) => {
                const i = rows.findIndex((x) => x.key === c);
                return i < 0 ? '' : `${i + 1} of ${rows.length}`;
              })}
            />
          </div>
        }
      >
        <ViewStack gap="sections">
          <div
            ref={(el: HTMLElement) => {
              host = el;
              // the key checked as it is typed (EC-181): a taken or empty key is said at the field, never set
              el.addEventListener('input', (e) => {
                const input = e.target as HTMLInputElement;
                const label = document.getElementById(input.getAttribute('aria-labelledby') ?? '');
                if (label?.textContent?.trim() !== 'Key') return;
                form.setError('key', input.value === model.current.value ? undefined : model.keyProblem(input.value));
              });
            }}
          >
            <ParamsForm form={form} units={{ showFor: 's' }} />
          </div>
          <Expandable title="Preview" open>
            {() => (
              <div data-snapshots-preview="">
                <Show
                  when={derive(description, (d) => d.trim().length > 0)}
                  fallback={() => <ViewEmpty>Nothing to preview yet.</ViewEmpty>}
                >
                  {() => <Show when={description}>{(source) => <Markdown source={source} host={props.host} />}</Show>}
                </Show>
              </div>
            )}
          </Expandable>
        </ViewStack>
      </PinnedHeader>
    </section>
  );
}

/** What the panel runs as the person's. */
interface PersonRun {
  run(id: string, args: object, options: { origin: 'person' }): Promise<StructResult>;
}

/** The Snapshots tab (a `rail-tab` part's view, `fill`: the list fills, the editor keeps its height). */
export const SnapshotsPanel = domView<StructViewContext>(({ ctx }) => {
  const model = new SnapshotsPanelModel({
    plugin: ctx.plugin,
    run: (id, args = {}) => (ctx.plugin.commands as unknown as PersonRun).run(id, args, { origin: 'person' }),
    ...(ctx.viewer.spec.restoreMs !== undefined ? { restoreMs: ctx.viewer.spec.restoreMs } : {}),
  });
  onCleanup(() => model.dispose());
  // the preview draws links and runs none (viewer › Markdown, `inert`)
  const preview = createMarkdownHost(ctx.plugin, { inert: true });
  return (
    <div style="display: flex; flex-direction: column; height: 100%; min-height: 0;" data-snapshots-panel="">
      <Toolbar model={model} />
      <RestoreRow model={model} />
      <Show
        when={derive(model.count, (n) => n > 0)}
        fallback={() => (
          <ViewEmpty
            action={
              <Button variant="primary" size="sm" icon={<Icon name="plus" />} onClick={() => void model.add()}>
                Add
              </Button>
            }
          >
            No snapshots. Add the current scene as one.
          </ViewEmpty>
        )}
      >
        {() => (
          <>
            <div style="flex: 1; min-height: 0; display: flex; flex-direction: column;">
              <List model={model} />
            </div>
            <Show when={derive(model.editor, (e) => e !== undefined)}>
              {() => (
                <>
                  <ViewDivider />
                  <Editor model={model} host={preview} />
                </>
              )}
            </Show>
          </>
        )}
      </Show>
    </div>
  );
});
