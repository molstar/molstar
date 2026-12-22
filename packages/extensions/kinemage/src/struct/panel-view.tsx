/** @jsxImportSource @molstar/ui/dom */
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Kinemage panel (the package's `_spec`, Viewer part), the rail tab's view: Next frame in its toolbar, then one tree
// (ui's `Tree`) over the panel model's rows, drawn as Scene's: the kind icon or the chevron, the label, the muted line,
// the eye (busy while its command runs: `Pending`) and the "…" (the row's menu, a right-click's too). A press on a view
// goes to it, on a frame's group shows that frame; Space is the eye, Enter the press. Every action is a command.

import { derive, State } from '@molstar/core/reactive';
import type { StructViewContext } from '@molstar/struct-viewer';
import { Button } from '@molstar/ui/components/button/button';
import { type ContextMenuItem, openContextMenu, openMenuBelow } from '@molstar/ui/components/context-menu/context-menu';
import { Icon, type IconRef } from '@molstar/ui/components/icon/icon';
import { selectionOfOne, Tree, type TreeRowView } from '@molstar/ui/components/tree/tree';
import { domView, onCleanup, Show } from '@molstar/ui/dom';
import { RowMore } from '@molstar/ui/components/view/row-more';
import { ViewEmpty, ViewToolbar, viewPart } from '@molstar/ui/components/view/blocks';
import { type KinemageRow, KinemagePanelModel } from './panel-model.js';
import { KinemageId, type KinemageModel } from './types.js';

const Icons: Readonly<Record<KinemageRow['type'], IconRef>> = {
  kinemage: 'shapes',
  views: 'camera',
  view: 'camera',
  frames: 'film',
  masters: 'layers',
  master: 'layers',
  group: 'folder-open',
  subgroup: 'box',
};

const NoMenu = new State(false);
const rootOf = (el: HTMLElement) => el.closest<HTMLElement>('.msui-root') ?? el.ownerDocument.body;

function menuAt(model: KinemagePanelModel, row: KinemageRow, anchor: HTMLElement, at: { x: number; y: number }) {
  const items = model.menu(row) as ContextMenuItem[];
  if (items.length) openContextMenu(rootOf(anchor), at, items);
}

/** A row as Scene draws one: the eye, then the "…". */
function rowView(model: KinemagePanelModel, row: KinemageRow): TreeRowView {
  const eye = model.hasEye(row) ? row : undefined;
  // an eye as Scene's (ui's styles §10): one name, pressed while shown, `aria-pressed` its state
  const label = `Visibility of ${row.label}`;
  const trailing = (
    <span style="display: contents;">
      {eye ? (
        <Button
          variant="ghost"
          size="xs"
          title={label}
          aria-label={label}
          pressed={eye.visible}
          data-eye=""
          rowState={new State(!eye.visible)}
          busy={model.pending.busy(row.key)}
          onClick={(e: MouseEvent) => {
            e.stopPropagation();
            void model.toggle(row);
          }}
          icon={<Icon name={eye.visible ? 'eye' : 'eye-off'} />}
        />
      ) : null}
      <RowMore
        label={`More for ${row.label}`}
        when={model.menu(row).length ? undefined : NoMenu}
        open={(el) => {
          const r = el.getBoundingClientRect();
          menuAt(model, row, el, { x: r.left, y: r.bottom });
        }}
      />
    </span>
  );
  return {
    icon: Icons[row.type],
    label: row.label,
    ...(row.description ? { description: row.description } : {}),
    muted: eye ? !eye.visible : false,
    trailing,
    working: model.pending.busy(row.key),
  };
}

/** Next frame: a press steps the one sequence; with several (2animate, more kinemages) it asks which. */
function NextFrame(props: { model: KinemagePanelModel }) {
  const { model } = props;
  return (
    <Button
      variant="ghost"
      size="sm"
      icon={<Icon name="step-forward" />}
      disabled={derive(model.steps, (s) => s.length === 0)}
      busy={model.pending.busy('next-frame')}
      onClick={(e: MouseEvent) => {
        const steps = model.steps.value;
        if (steps.length === 1) return void model.nextFrame();
        const items: ContextMenuItem[] = steps.map((s) => ({
          id: s.id,
          label: s.label,
          icon: 'step-forward',
          run: () => void model.nextFrame(s),
        }));
        const el = e.currentTarget as HTMLElement;
        openMenuBelow(rootOf(el), el, items);
      }}
    >
      Next frame
    </Button>
  );
}

/** The panel (a `rail-tab` part's view, `fill`): the toolbar, then the tree. */
export const KinemagePanel = domView<StructViewContext>(({ ctx }) => {
  const ext = (ctx.plugin.models.ext as unknown as Record<string, KinemageModel | undefined>)[KinemageId];
  if (!ext) return <ViewEmpty>Open a .kin file: its views, frames, masters and groups show here.</ViewEmpty>;
  const model = new KinemagePanelModel(ext.kinemages, (id, args) => ctx.viewer.run(id, args));
  onCleanup(() => model.picked.set(undefined));
  return (
    <div style="display: flex; flex-direction: column; height: 100%; min-height: 0;" data-kinemage-panel="">
      <ViewToolbar label="Kinemage">
        <NextFrame model={model} />
      </ViewToolbar>
      <div {...viewPart(true)}>
        <Show
          when={derive(model.empty, (e) => !e)}
          fallback={() => <ViewEmpty>No kinemage is loaded. Open a .kin file.</ViewEmpty>}
        >
          {() => (
            <Tree
              rows={model.rows}
              rowKey={(r) => r.key}
              level={(r) => r.level}
              expandable={(r) => r.expandable}
              expanded={model.expanded}
              onToggle={(r, open) => model.setOpen(r, open)}
              selection={selectionOfOne(model.picked, {
                rows: () => model.rows.value.map((r) => r.key),
                pick: (key) => model.picked.set(key),
                unpick: () => model.picked.set(undefined),
              })}
              place={(r) => [r.posinset, r.setsize]}
              onPick={(r) => void model.pick(r)}
              onActivate={(r) => void model.activate(r)}
              onShowHide={(r) => {
                if (!model.hasEye(r)) return false;
                void model.toggle(r);
              }}
              onMenu={(r, at, el) => menuAt(model, r, el, at)}
              aria-label="Kinemages"
              edge
              render={(r) => rowView(model, r)}
            />
          )}
        </Show>
      </div>
    </div>
  );
});
