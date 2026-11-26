/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The selection's chrome on the stage (viewer › Selection › Bar, menus): the selection bar and the tool's hint as the
// stage's bottom-row slots (`selection`, `tool`), and the canvas's right-click: `scene.pick` under the pointer, then
// the atom menu (its title the target's label) or the canvas menu. All state is `SelectionBarModel`'s.

import { derive } from '@molstar/core/reactive';
import { type ContextMenuItem, openContextMenu } from '@molstar/ui/components/context-menu/context-menu';
import { Toolbar, type ToolbarGroup, type ToolbarMenuRow } from '@molstar/ui/components/toolbar/toolbar';
import type { Child } from '@molstar/ui/dom';
import type { ScenePick, StructResult } from '@molstar/struct-plugin';
import type { StructViewer } from '../../viewer.js';
import { SelectionBarModel } from './selection-bar.js';

/** A context menu's rows as a toolbar menu's (the bar's summary menu). */
const rowsOf = (items: readonly ContextMenuItem[]): ToolbarMenuRow[] =>
  items.map((i) => ({
    id: i.id,
    label: i.label,
    ...(i.icon ? { icon: i.icon } : {}),
    ...(i.disabled ? { disabled: i.disabled } : {}),
    run: () => i.run(),
  }));

/** The bar: the summary as a menu, then Color, Show as, Hide, Unfocus (while focused), Clear; or Restore. */
function SelectionBar(props: { model: SelectionBarModel }) {
  const { model } = props;
  const groups = derive([model.state, model.focused], (s, focused): ToolbarGroup[] => {
    if (!s) return [];
    if (s.kind === 'restore')
      return [
        {
          id: 'restore',
          label: 'Selection cleared',
          items: [
            {
              id: 'restore',
              icon: 'undo-2',
              title: 'Restore the selection',
              caption: 'Selection cleared · Restore',
              run: () => void model.restore(),
            },
          ],
        },
      ];
    return [
      {
        id: 'summary',
        label: 'The selection',
        items: [
          {
            id: 'summary',
            icon: 'mouse-pointer-click',
            title: `${s.label} selected`,
            caption: s.label,
            menu: rowsOf(model.menu()),
          },
        ],
      },
      {
        id: 'actions',
        label: 'On the selection',
        items: [
          { id: 'color', icon: 'palette', title: 'Color', run: () => void model.color() },
          { id: 'show-as', icon: 'shapes', title: 'Show as', run: () => void model.showAs() },
          { id: 'hide', icon: 'eye-off', title: 'Hide', run: () => void model.hide() },
          ...(focused
            ? [{ id: 'unfocus', icon: 'locate-off' as const, title: 'Unfocus', run: () => void model.unfocus() }]
            : []),
          { id: 'clear', icon: 'x', title: 'Clear the selection', run: () => void model.clear() },
        ],
      },
    ];
  });
  return (
    <div data-selection-bar="">
      <Toolbar groups={groups} elevated grouping="separators" menuSide="above" aria-label="Selection" />
    </div>
  );
}

/** The tool's hint while one is on: what to click, Escape to end; a press ends it. */
function ToolHint(props: { model: SelectionBarModel }) {
  const { model } = props;
  const groups = derive(model.toolHint, (hint): ToolbarGroup[] =>
    hint
      ? [
          {
            id: 'tool',
            label: 'Tool',
            items: [
              { id: 'end', icon: 'x', title: 'End the tool (Escape)', caption: hint, run: () => void model.endTool() },
            ],
          },
        ]
      : [],
  );
  return (
    <div data-tool-hint="">
      <Toolbar groups={groups} elevated aria-label="Tool" />
    </div>
  );
}

export interface SelectionChrome {
  /** The stage's bottom-row slots: `selection` (the bar) and `tool` (the hint). */
  readonly row: Readonly<Record<string, () => Child>>;
  /** The canvas's right-click: the atom menu or the canvas menu. */
  attach(canvas: HTMLElement): void;
  dispose(): void;
}

interface Untyped {
  run(id: string, args: object): Promise<StructResult>;
}

/** The selection's chrome on a viewer's stage; none without the selection feature (the minimal plugin). */
export function selectionChrome(viewer: StructViewer): SelectionChrome {
  const { plugin, stage } = viewer;
  if (!('selection' in plugin.models)) return { row: {}, attach() {}, dispose() {} };
  const model = new SelectionBarModel({
    plugin,
    run: viewer.run,
    ...(viewer.spec.selection?.restoreMs !== undefined ? { restoreMs: viewer.spec.selection.restoreMs } : {}),
  });
  const subs = [
    model.state.subscribe((s) => stage.showInRow('selection', s !== undefined)),
    model.toolHint.subscribe((h) => stage.showInRow('tool', h !== undefined)),
  ];
  let detach = () => {};
  /** What is under a point of the canvas (CSS px from its top-left), at a level: `scene.pick`, a read. */
  const pick = async (point: readonly [number, number], granularity?: string) => {
    if (!plugin.commands.get('scene.pick') || plugin.views.value.length === 0) return null;
    const r = await (plugin.commands as unknown as Untyped).run('scene.pick', {
      point,
      ...(granularity ? { granularity } : {}),
    });
    return r.ok ? ((r.value as ScenePick | null) ?? null) : null;
  };
  const copy =
    typeof navigator !== 'undefined' && navigator.clipboard
      ? (text: string) => void navigator.clipboard.writeText(text).catch(() => undefined)
      : undefined;
  return {
    row: { selection: () => <SelectionBar model={model} />, tool: () => <ToolHint model={model} /> },
    attach(canvas) {
      const onMenu = (e: MouseEvent) => {
        e.preventDefault();
        const rect = canvas.getBoundingClientRect();
        const point = [e.clientX - rect.left, e.clientY - rect.top] as const;
        const at = { x: e.clientX, y: e.clientY };
        void (async () => {
          const hit = await pick(point);
          if (!hit) return void openContextMenu(viewer.root, at, model.canvasMenu());
          const atom = await pick(point, 'element');
          openContextMenu(
            viewer.root,
            at,
            model.atomMenu(hit.target, { ...(atom ? { atom: atom.target } : {}), ...(copy ? { copy } : {}) }),
            undefined,
            { title: hit.label },
          );
        })();
      };
      canvas.addEventListener('contextmenu', onMenu);
      detach = () => canvas.removeEventListener('contextmenu', onMenu);
    },
    dispose() {
      detach();
      for (const s of subs) s.unsubscribe();
      stage.showInRow('selection', false);
      stage.showInRow('tool', false);
      model.dispose();
    },
  };
}
