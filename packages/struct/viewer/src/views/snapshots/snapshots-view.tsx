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
import { EasingParamDefinition } from '@molstar/core/math/easing';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Button } from '@molstar/ui/components/button/button';
import { type ContextMenuItem, openContextMenu, openMenuBelow } from '@molstar/ui/components/context-menu/context-menu';
import { Icon } from '@molstar/ui/components/icon/icon';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { Popover } from '@molstar/ui/components/popover/popover';
import { reorderRows } from '@molstar/ui/components/reorder/drag-to-reorder';
import { ReorderGrip } from '@molstar/ui/components/reorder/reorder-grip';
import { ScrollArea } from '@molstar/ui/components/scroll-area/scroll-area';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { deepActiveElement, domView, flush, For, onCleanup, rovingOptions, Show, watch } from '@molstar/ui/dom';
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
 * The focus is in `el` (a row and its own controls, the Restore notice: where a closed menu gives it back), or lost on
 * the page (a closed menu's, a removed node's): one that goes with `el`. Elsewhere it is the person's, kept.
 */
function focusLostOrIn(el: HTMLElement | null | undefined): boolean {
  const doc = el?.ownerDocument;
  const active = doc && deepActiveElement(doc);
  return !!el && (!active || active === doc.body || el.contains(active));
}

/** The list's focus: its Tab stop, else its first row, else the list itself. */
function focusList(list: HTMLElement) {
  const to = list.querySelector<HTMLElement>('[data-id][tabindex="0"]') ?? list.querySelector<HTMLElement>('[data-id]');
  if (!to && !list.hasAttribute('tabindex')) list.tabIndex = -1;
  (to ?? list).focus({ preventScroll: true });
}

/**
 * A row's Remove (its "…" menu, a right-click): with the focus in the row (itself or its ⋯, where the menu gives it
 * back) or lost on the page, the focus goes to the row now at the removed one's place, else the previous row, else the
 * list; with no row left, the notice's Restore (viewer › Snapshots, Remove). Elsewhere (a field, Add, the canvas), or
 * moved there meanwhile, it stays; a failed remove moves nothing.
 */
async function removeRow(model: SnapshotsPanelModel, key: string, from: HTMLElement) {
  const panel = from.closest<HTMLElement>('[data-snapshots-panel]');
  const row = from.closest<HTMLElement>('[data-id]');
  const had = focusLostOrIn(row);
  const at = model.rows.value.findIndex((r) => r.key === key);
  const r = await model.remove(key);
  if (!had || !r.ok || !panel?.isConnected) return;
  flush();
  if (!focusLostOrIn(row)) return;
  const rows = model.rows.value;
  const to = rows[Math.min(at, rows.length - 1)];
  const list = panel.querySelector<HTMLElement>('[role="listbox"]');
  const el = to && list?.querySelector<HTMLElement>(`[data-id="${CSS.escape(to.key)}"]`);
  if (el) el.focus({ preventScroll: true });
  else if (list) focusList(list);
  // the notice's first button: Restore
  else panel.querySelector<HTMLElement>('[data-snapshots-restore] button')?.focus({ preventScroll: true });
}

/** A picture's object URL, made once per file and revoked when the file is collected (a row may draw it again). */
const urls = new WeakMap<Blob, string>();
const revokeWhenGone = new FinalizationRegistry<string>((url) => URL.revokeObjectURL(url));
function urlOf(blob: Blob): string {
  let url = urls.get(blob);
  if (!url) {
    urls.set(blob, (url = URL.createObjectURL(blob)));
    revokeWhenGone.register(blob, url);
  }
  return url;
}

/**
 * A row's picture in the expanded view (an object URL of the step's image); a step without one holds a tile with its
 * number in its place, until the picture arrives (the whole row drags).
 */
function Picture(props: { model: SnapshotsPanelModel; row: SnapshotRow }) {
  const { model } = props;
  const key = props.row.key;
  // the picture arrives a moment after Add (the view is captured): the tile stands until then
  const has = derive(model.rows, (rows) => rows.find((r) => r.key === key)?.image ?? props.row.image);
  const placeholder = () => (
    <span data-media-placeholder="" aria-hidden="true">
      {/* a renumbered row is a new value: rendered anew (`For`) */}
      {String(props.row.number)}
    </span>
  );
  return (
    <Show when={has} fallback={placeholder}>
      {() => {
        const blob = model.picture(key);
        return blob ? <img src={urlOf(blob)} alt="" draggable={false} /> : placeholder();
      }}
    </Show>
  );
}

/**
 * The row's icon: the picture (or its tile) when expanded; compact rows are plain (no slot). The grip is the shared
 * one, among the row's trailing actions (styles §5, reordering), as every reorderable list's (the author: "maybe we
 * should show the grip on the right too like in other places of the app? so the default view looks aligned?").
 */
function RowIcon(props: { model: SnapshotsPanelModel; row: SnapshotRow }) {
  const expanded = derive(props.model.listView, (v) => v === 'expanded');
  return <Show when={expanded}>{() => <Picture model={props.model} row={props.row} />}</Show>;
}

function Row(props: { model: SnapshotsPanelModel; row: SnapshotRow }) {
  const { model } = props;
  const key = props.row.key;
  const row = derive(model.rows, (rows) => rows.find((r) => r.key === key) ?? props.row);
  const title = (r: SnapshotRow) => r.title || r.key;
  // its "…" and a right-click on it: the same menu
  // (its Remove keeps the focus in the list: `removeRow`)
  const menu = (el: HTMLElement, at: { x: number; y: number }) =>
    openContextMenu(
      rootOf(el),
      at,
      model.rowMenu(key).map((i) => (i.id === 'remove' ? { ...i, run: () => void removeRow(model, key, el) } : i)),
    );
  return (
    <ViewRow
      role="option"
      data-id={key}
      aria-selected={derive(model.picked, (c) => String(c === key))}
      size={derive(model.listView, (v) => (v === 'expanded' ? 'lg' : 'md'))}
      // compact: no icon slot, the titles at the inset under Add (the author: "the left padding could now go then in
      // the compact version"); expanded: the picture's slot
      plain={derive(model.listView, (v) => v !== 'expanded')}
      // expanded: the picture, or its number's tile until there is one (every name on one column, viewer › Snapshots)
      icon={(<RowIcon model={model} row={props.row} />) as never}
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
        } else if (e.key === 'ContextMenu' || (e.key === 'F10' && e.shiftKey)) {
          e.preventDefault();
          const r = (e.currentTarget as HTMLElement).getBoundingClientRect();
          menu(e.currentTarget as HTMLElement, { x: r.left, y: r.bottom });
        }
      }}
      trailing={
        <>
          <ReorderGrip
            label={derive(row, (r) => `Move ${title(r)}`)}
            onStep={(delta) => {
              const i = model.rows.value.findIndex((r) => r.key === key);
              const to = i + delta;
              if (i < 0 || to < 0 || to >= model.rows.value.length) return false;
              void model.moveBy(key, delta);
              return key;
            }}
          />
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
      role="listbox"
      aria-label="Snapshots"
      data-snapshots-list=""
      // the whole row is the handle past the click slop (a click still applies); one Tab stop, the arrows through the
      // rows, the focus only: Enter picks (ui's `rovingOptions`; Retake and "…" are the row's menu's for the keyboard)
      ref={(el: HTMLElement) => {
        reorderRows(el, '[data-id]', (key, to) => void model.move(key, to));
        onCleanup(rovingOptions(el));
      }}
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

/** More: Save the session (archive or state), Open a session; no state server in this viewer (viewer › Snapshots). */
function moreMenu(model: SnapshotsPanelModel, pick: () => void): ContextMenuItem[] {
  return [
    { id: 'save', label: 'Save session', icon: 'save', run: () => void model.save('archive') },
    { id: 'save-state', label: 'Save state', icon: 'download', run: () => void model.save('tree') },
    { id: 'open', label: 'Open session…', icon: 'folder-open', run: pick },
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
          title={derive(model.busy, (b) => b ?? 'Save or open a session')}
          aria-label="Save or open a session"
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

/** "Removed "View 3" · Restore ✕" for `viewerSpec.restoreMs` (never an undo step). */
function RestoreRow(props: { model: SnapshotsPanelModel }) {
  const { model } = props;
  return (
    <Show when={model.removed}>
      {(r) => {
        let row: HTMLElement | undefined;
        // its ✕ with the focus in the row: the focus to the list (its Tab stop, else the list), not lost on the body
        const dismiss = () => {
          const doc = row?.ownerDocument;
          const had = !!row && !!doc && row.contains(deepActiveElement(doc) ?? null);
          const list = row?.closest('[data-snapshots-panel]')?.querySelector<HTMLElement>('[role="listbox"]');
          model.dismissRestore();
          if (!had || !list) return;
          focusList(list);
        };
        // Restore with the focus in the notice (or lost on the page, a press that focuses no button): the focus to
        // the restored row, not lost with the notice; elsewhere it stays
        const restore = async () => {
          const panel = row?.closest<HTMLElement>('[data-snapshots-panel]');
          const notice = row;
          const had = focusLostOrIn(notice);
          const res = await model.restore();
          if (!had || !res.ok || !panel?.isConnected) return;
          flush();
          if (!focusLostOrIn(notice)) return;
          panel
            .querySelector<HTMLElement>(`[role="listbox"] [data-id="${CSS.escape(r.key)}"]`)
            ?.focus({ preventScroll: true });
        };
        return (
          <div data-snapshots-restore="" ref={(el: HTMLElement) => (row = el)}>
            <ViewRow
              icon="trash-2"
              label={`Removed "${r.title}"`}
              trailing={
                <>
                  <Button
                    variant="ghost"
                    size="xs"
                    rowState
                    icon={<Icon name="undo-2" />}
                    onClick={() => void restore()}
                  >
                    Restore
                  </Button>
                  {/* its ✕ after Restore (status §1: a notice with an action has one); a press elsewhere does nothing */}
                  <Button variant="ghost" size="xs" rowState icon="x" title="Dismiss" onClick={dismiss} />
                </>
              }
            />
          </div>
        );
      }}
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
  cameraEasing: {
    ...EasingParamDefinition('linear'),
    label: 'Easing',
    hideIf: (p: { hasCamera?: boolean }) => !p.hasCamera,
  } as PD.Select<string>,
  description: PD.Text('', { label: 'Description', multiline: true, description: 'Markdown, with links' }),
};

/** The picked step's editor: name, key (checked as typed, EC-181), show for, the camera's ease and easing, the description. */
function Editor(props: { model: SnapshotsPanelModel }) {
  const { model } = props;
  const values = (v = model.editor.value) => ({
    name: v?.name ?? '',
    key: v?.key ?? '',
    showFor: v?.showFor ?? 1.5,
    hasCamera: v?.camera !== undefined,
    camera: v?.camera ?? 0.25,
    cameraEasing: v?.cameraEasing ?? 'linear',
    description: v?.description ?? '',
  });
  const form = new ParamsFormModel(editorParams, values(), {
    onChange(v, changed) {
      if (changed === 'name') void model.rename(v.name);
      else if (changed === 'showFor') void model.setShowFor(v.showFor);
      else if (changed === 'camera' || changed === 'cameraEasing') void model.setCamera(v.camera, v.cameraEasing);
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
          <div>
            <ViewRow
              icon="layers"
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
          <TransitionEditor model={model} />
        </ViewStack>
      </PinnedHeader>
    </section>
  );
}

const transitionParams = (frames: readonly number[]): PD.Params => ({
  autoplay: PD.Boolean(false, { label: 'Autoplay', description: 'Plays when the step is shown' }),
  loop: PD.Boolean(false, { label: 'Loop', description: 'Plays again from the start when it ends' }),
  ...Object.fromEntries(
    frames.map((_, i) => [
      `frame${i}`,
      PD.Numeric(1, { min: 0.001, max: 600, step: 0.1 }, { label: `Frame ${i + 1}`, description: 'Its length' }),
    ]),
  ),
});

/** The form of a transition of `n` frames: its autoplay and loop, each frame's length in seconds. */
function TransitionForm(props: { model: SnapshotsPanelModel; count: number }) {
  const { model, count } = props;
  const values = (t = model.transition.value) => ({
    autoplay: t?.autoplay ?? false,
    loop: t?.loop ?? false,
    ...Object.fromEntries(Array.from({ length: count }, (_, i) => [`frame${i}`, t?.frames[i] ?? 1])),
  });
  const form = new ParamsFormModel(transitionParams(Array.from({ length: count }, () => 0)), values() as never, {
    onChange(v: Record<string, unknown>, changed) {
      if (changed === 'autoplay' || changed === 'loop') void model.editTransition({ [changed]: v[changed] as boolean });
      else void model.editTransition({ seconds: Array.from({ length: count }, (_, i) => v[`frame${i}`] as number) });
    },
  });
  watch([model.transition], () => form.load(values() as never));
  return (
    <ParamsForm form={form} units={Object.fromEntries(Array.from({ length: count }, (_, i) => [`frame${i}`, 's']))} />
  );
}

/** The transition toolbar's menu: the last frame removed, or the whole transition. */
function transitionMenu(model: SnapshotsPanelModel): ContextMenuItem[] {
  return [
    {
      id: 'remove-frame',
      label: 'Remove the last frame',
      icon: 'minus',
      run: () => void model.editTransition({ remove: model.transition.value!.frames.length - 1 }),
    },
    { id: 'remove', label: 'Remove the transition', icon: 'trash-2', run: () => void model.removeTransition() },
  ];
}

/**
 * The picked step's transition (viewer › Snapshots): v5's frames, each a state of the scene with its length; a frame
 * made from the scene as it is, its length, autoplay and loop edited, the last frame or the transition removed.
 */
function TransitionEditor(props: { model: SnapshotsPanelModel }) {
  const { model } = props;
  const count = derive(model.transition, (t) => t?.frames.length ?? 0);
  const total = derive(model.transition, (t) => (t ? t.frames.reduce((a, b) => a + b, 0) : 0));
  return (
    <div data-snapshots-transition="">
      <div>
        <ViewRow
          icon="clapperboard"
          label="Transition"
          description={derive([count, total], (n, s) =>
            n ? `${n} frame${n === 1 ? '' : 's'} · ${Number(s.toFixed(2))} s` : 'None: add a frame from the scene',
          )}
        />
      </div>
      <For each={derive(count, (n) => (n ? [n] : []))} by={(n) => n}>
        {(n) => <TransitionForm model={model} count={n} />}
      </For>
      <ViewToolbar label="Transition">
        <Button variant="ghost" size="sm" icon={<Icon name="plus" />} onClick={() => void model.addFrame()}>
          Add a frame
        </Button>
        <Show when={count}>
          {() => (
            <Button
              variant="ghost"
              size="sm"
              icon={<Icon name="ellipsis" />}
              title="Remove frames"
              aria-label="Remove frames"
              aria-haspopup="menu"
              // the removes in the toolbar's menu, as the list's Save and Open: three labelled buttons ran past a
              // narrow inspector's edge (the author: "one more UI overflow issue in the snapshot inspector")
              onClick={(e: MouseEvent) => {
                e.stopPropagation();
                const button = e.currentTarget as HTMLElement;
                openMenuBelow(rootOf(button), button, transitionMenu(model));
              }}
            />
          )}
        </Show>
      </ViewToolbar>
    </div>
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
  });
  onCleanup(() => model.dispose());
  const split = keptSplit(ctx, 'snapshots');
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
            onResize: (share) => split.onResize(share),
            label: 'Resize the snapshot',
          })
        }
      </Show>
    </div>
  );
});
