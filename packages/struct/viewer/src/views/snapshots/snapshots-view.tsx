/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Snapshots tab (viewer › Snapshots): its toolbar (Add with what it includes, Play, the Story, the list's view,
// More: Save, Open, Share), the share link once made, "Removed … · Restore"; then split as Scene (ui's `ViewSplit`,
// the lower part's height kept: `keptSplit`): the numbered rows above in their compact or expanded view (a click or
// Enter picks a row and shows it, a second unpicks; Retake and "…" on hover; drag or Alt+↑/↓ reorders), the picked
// step's editor below (name, key, show for, the camera's ease into it, the description); ↑/↓ move through the rows, a
// right-click opens a row's "…" menu. A chunk of its own
// (`snapshots-tab.ts`).

import { derive, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Button } from '@molstar/ui/components/button/button';
import { type ContextMenuItem, openContextMenu, openMenuBelow } from '@molstar/ui/components/context-menu/context-menu';
import { Icon } from '@molstar/ui/components/icon/icon';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { Popover } from '@molstar/ui/components/popover/popover';
import { reorderRows } from '@molstar/ui/components/reorder/drag-to-reorder';
import { ScrollArea } from '@molstar/ui/components/scroll-area/scroll-area';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { domView, For, onCleanup, Show, watch } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { PinnedHeader, RowMore, ViewEmpty, ViewRow, ViewStack, ViewToolbar } from '@molstar/ui/shell/view-frame';
import type { SessionLevel, StructResult } from '@molstar/struct-plugin';
import type { StructViewContext } from '../../spec.js';
import { keptSplit } from '../kept-split.js';
import { ViewSplit } from '@molstar/ui/shell/view-split';
import { browserPorts } from '../export/browser-ports.js';
import { readFiles } from '../home/home-model.js';
import { IncludeLevels, type ListView, type SnapshotRow, SnapshotsPanelModel } from './snapshots-model.js';

const rootOf = (el: Element) => el.closest<HTMLElement>('.msui-root') ?? document.body;

/**
 * A row's picture in the expanded view (an object URL of the step's image, revoked with the row); a step without one
 * holds a tile with its number in its place (the whole row drags).
 */
function Picture(props: { model: SnapshotsPanelModel; row: SnapshotRow }) {
  const blob = props.model.picture(props.row.key);
  if (!blob)
    return (
      <span data-media-placeholder="" aria-hidden="true">
        {/* a renumbered row is a new value: rendered anew (`For`) */}
        {String(props.row.number)}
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
  // its "…" and a right-click on it: the same menu
  const menu = (el: HTMLElement, at: { x: number; y: number }) => openContextMenu(rootOf(el), at, model.rowMenu(key));
  return (
    <ViewRow
      role="option"
      tabIndex={0}
      data-id={key}
      aria-selected={derive(model.picked, (c) => String(c === key))}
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
      onClick={() => void model.pick(key)}
      onContextMenu={(e: MouseEvent) => {
        e.preventDefault();
        menu(e.currentTarget as HTMLElement, { x: e.clientX, y: e.clientY });
      }}
      onKeyDown={(e: KeyboardEvent) => {
        // the row's own keys only: Enter and Space on Retake or "…" are those buttons'
        if (e.target !== e.currentTarget) return;
        if (e.altKey && (e.key === 'ArrowUp' || e.key === 'ArrowDown')) {
          e.preventDefault();
          const list = (e.currentTarget as HTMLElement).parentElement;
          void model.moveBy(key, e.key === 'ArrowUp' ? -1 : 1)?.then(() => {
            list?.querySelector<HTMLElement>(`[data-id="${CSS.escape(key)}"]`)?.focus();
          });
        } else if (e.key === 'Enter' || e.key === ' ') {
          e.preventDefault();
          void model.pick(key);
        } else if (e.key === 'ArrowUp' || e.key === 'ArrowDown' || e.key === 'Home' || e.key === 'End') {
          // through the rows (a list's arrows), the focus only: Enter picks
          const rows = [
            ...((e.currentTarget as HTMLElement).parentElement?.querySelectorAll<HTMLElement>(':scope > [data-id]') ??
              []),
          ];
          const i = rows.indexOf(e.currentTarget as HTMLElement);
          const to = e.key === 'Home' ? 0 : e.key === 'End' ? rows.length - 1 : i + (e.key === 'ArrowUp' ? -1 : 1);
          const row = rows[Math.max(0, Math.min(rows.length - 1, to))];
          e.preventDefault();
          row?.focus();
        } else if (e.key === 'ContextMenu' || (e.key === 'F10' && e.shiftKey)) {
          e.preventDefault();
          const r = (e.currentTarget as HTMLElement).getBoundingClientRect();
          menu(e.currentTarget as HTMLElement, { x: r.left, y: r.bottom });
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
          <RowMore
            label={derive(row, (r) => `More for ${title(r)}`)}
            open={(el) => {
              const at = el.getBoundingClientRect();
              menu(el, { x: at.left, y: at.bottom });
            }}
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

export const includeParams = {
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

/** More: Save the session (archive or state), Open a session, Share a link (the state server). */
function moreMenu(model: SnapshotsPanelModel, pick: () => void): ContextMenuItem[] {
  const share = model.shareReason();
  return [
    { id: 'save', label: 'Save session', icon: 'save', run: () => void model.save('archive') },
    { id: 'save-state', label: 'Save state', icon: 'download', run: () => void model.save('tree') },
    { id: 'open', label: 'Open session…', icon: 'folder-open', run: pick },
    {
      id: 'share',
      label: 'Share a link',
      icon: 'share-2',
      separated: true,
      ...(share ? { disabled: share } : {}),
      run: () => void model.shareLink(),
    },
  ];
}

function Toolbar(props: { model: SnapshotsPanelModel }) {
  const { model } = props;
  const anchor = new State<HTMLElement | undefined>(undefined);
  const pick = async (e: Event) => {
    const input = e.currentTarget as HTMLInputElement;
    const [read] = await readFiles([...(input.files ?? [])]);
    input.value = '';
    if (read) void model.open(read);
  };
  const attrs = { type: 'file', hidden: true, accept: model.accept, 'aria-label': 'Open a session', onChange: pick };
  // visual-language-ignore: the browser's file picker, hidden; More's "Open session…" is the control
  const file = (<input {...attrs} />) as HTMLInputElement;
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
          title="Open the Story"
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
        <Button
          variant="ghost"
          size="sm"
          icon={<Icon name="ellipsis" />}
          title={derive(model.busy, (b) => b ?? 'Save, open, share')}
          aria-label="Save, open, share"
          aria-haspopup="menu"
          disabled={derive(model.busy, (b) => b !== undefined)}
          // the toolbar's menu (ui's shared menu): under its button, flipped at the window's edge, its button's state
          // `aria-expanded`
          onClick={(e: MouseEvent) => {
            e.stopPropagation();
            const button = e.currentTarget as HTMLElement;
            openMenuBelow(
              rootOf(button),
              button,
              moreMenu(model, () => file.click()),
            );
          }}
        />
        {file}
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

/** The share link made (the state server's state, opened by the page's `?snapshot-url=`): Copy, Close. */
function ShareRow(props: { model: SnapshotsPanelModel; copy?: (text: string) => Promise<void> }) {
  const { model } = props;
  return (
    <Show when={model.share}>
      {(link) => (
        <div class="msui-list" data-snapshots-share="">
          <ViewRow
            icon="link"
            label="Share link"
            description={link}
            trailing={
              <>
                {props.copy ? (
                  <Button
                    variant="ghost"
                    size="xs"
                    rowState
                    title="Copy the link"
                    icon={<Icon name="copy" />}
                    onClick={() => void props.copy!(link).catch(() => undefined)}
                  />
                ) : null}
                <Button
                  variant="ghost"
                  size="xs"
                  rowState
                  title="Close"
                  icon={<Icon name="x" />}
                  onClick={() => model.closeShare()}
                />
              </>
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
  hasCamera: PD.Boolean(false, { isHidden: true }),
  camera: PD.Numeric(
    0.25,
    { min: 0, max: 10, step: 0.05 },
    {
      label: 'Camera',
      description: 'How long the camera eases into it (0: it jumps)',
      hideIf: (p: { hasCamera?: boolean }) => !p.hasCamera,
    },
  ),
  description: PD.Text('', { label: 'Description', multiline: true, description: 'Markdown, with links' }),
};

/** The picked step's editor: name, key (checked as typed, EC-181), show for, the camera's ease, the description. */
function Editor(props: { model: SnapshotsPanelModel }) {
  const { model } = props;
  const values = (v = model.editor.value) => ({
    name: v?.name ?? '',
    key: v?.key ?? '',
    showFor: v?.showFor ?? 1.5,
    hasCamera: v?.camera !== undefined,
    camera: v?.camera ?? 0.25,
    description: v?.description ?? '',
  });
  const form = new ParamsFormModel(editorParams, values(), {
    onChange(v, changed) {
      if (changed === 'name') void model.rename(v.name);
      else if (changed === 'showFor') void model.setShowFor(v.showFor);
      else if (changed === 'camera') void model.setCamera(v.camera);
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
  return (
    <section
      aria-label="Snapshot"
      data-snapshots-editor=""
      style="flex: 1; box-sizing: border-box; display: flex; flex-direction: column; min-height: 0;"
    >
      <PinnedHeader
        header={
          <div class="msui-list">
            <ViewRow
              icon="camera"
              label={derive([model.rows, model.picked], (rows, c) => {
                const r = rows.find((x) => x.key === c);
                return r ? r.title || r.key : '';
              })}
              description={derive([model.rows, model.picked], (rows, c) => {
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
              // a refused key left behind: the field shows the step's key again
              el.addEventListener('focusout', () => {
                if (!form.errors.value.key) return;
                form.setError('key', undefined);
                form.load(values());
              });
            }}
          >
            <ParamsForm form={form} units={{ showFor: 's', camera: 's' }} />
          </div>
        </ViewStack>
      </PinnedHeader>
    </section>
  );
}

/** What the panel runs as the person's. */
interface PersonRun {
  run(id: string, args: object, options: { origin: 'person' }): Promise<StructResult>;
}

/** The Snapshots tab (a `rail-tab` part's view, `fill`: the list its rows' height, the editor under it at its own). */
export const SnapshotsPanel = domView<StructViewContext>(({ ctx }) => {
  const ports = browserPorts();
  const model = new SnapshotsPanelModel({
    plugin: ctx.plugin,
    run: (id, args = {}) => (ctx.plugin.commands as unknown as PersonRun).run(id, args, { origin: 'person' }),
    ...(ctx.viewer.spec.restoreMs !== undefined ? { restoreMs: ctx.viewer.spec.restoreMs } : {}),
    save: (file) => ports.save(file as never),
    ...(ports.copyText ? { copyText: ports.copyText } : {}),
    page: () => (typeof location !== 'undefined' ? location.href : undefined),
  });
  onCleanup(() => model.dispose());
  const split = keptSplit(ctx, 'snapshots');
  return (
    <div style="display: flex; flex-direction: column; height: 100%; min-height: 0;" data-snapshots-panel="">
      <Toolbar model={model} />
      <RestoreRow model={model} />
      <ShareRow model={model} {...(ports.copyText ? { copy: ports.copyText } : {})} />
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
        {() =>
          // split as Scene (styles §8.4): the list above, the picked step's editor below, a divider between
          ViewSplit({
            top: (<List model={model} />) as HTMLElement,
            bottom: (
              <div style="display: flex; flex-direction: column; flex: 1; min-height: 0;">
                <Show
                  when={derive(model.editor, (e) => e !== undefined)}
                  fallback={() => <ViewEmpty>Pick a snapshot to edit it here.</ViewEmpty>}
                >
                  {() => <Editor model={model} />}
                </Show>
              </div>
            ) as HTMLElement,
            size: split.size,
            onResize: (px) => split.onResize(px),
            label: 'Resize the snapshot',
          })
        }
      </Show>
    </div>
  );
});
