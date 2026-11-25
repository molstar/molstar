/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Presets mock's views (views.md, Scene and the structure menu; presets.md): the Scene panel with the Preset
// button and the structure's rows, the preset card under it (the highlighted preset's painted thumbnail and
// description, else the applied one), and the stage with the command menu over it.

import { derive, State } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { CommandMenu } from '@molstar/ui/components/command-menu/command-menu';
import { openContextMenu } from '@molstar/ui/components/context-menu/context-menu';
import { Icon } from '@molstar/ui/components/icon/icon';
import { installTooltips } from '@molstar/ui/components/tooltip/tooltip';
import { Tree, type TreeRowView } from '@molstar/ui/components/tree/tree';
import { keepRows } from '@molstar/ui/components/virtual-list/virtual-list';
import { type Child, domView, onCleanup, Show } from '@molstar/ui/dom';
import { ShellModel, type ShellViewDef } from '@molstar/ui/shell/shell-model';
import { ViewEmpty, ViewFrame, ViewRow, ViewStack, ViewToolbar } from '@molstar/ui/shell/view-frame';
import { StatusLine } from '@molstar/ui/status/status-line';
import { PresetCanvas, Thumb } from './presets-art.js';
import { type Comp, lookIcon, lookTitle, type PresetDef, type PresetsMock } from './presets-model.js';

/**
 * One view frame in its own shell (styles §8.5): its header, a body that scrolls or fills; `head: 'none'` for a frame
 * inside a fill view that the outer header already names.
 */
function Frame(props: {
  title: string;
  kind?: string;
  fill?: boolean;
  head?: 'header' | 'none';
  /** No ✕ (a frame nested in a fill view: the outer frame's ✕ closes the view). */
  closable?: boolean;
  view: () => Child;
}) {
  const shell = new ShellModel();
  const id = `presets-${props.title}`;
  const def: ShellViewDef = {
    id,
    title: props.title,
    kind: props.kind,
    icon: 'layers',
    fill: props.fill,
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
      onClose={props.closable === false ? undefined : () => {}}
    />
  );
}

// --- The Scene panel: the structure and its components ---

/** One row of the scene's tree: the structure, then the components under it. */
interface SceneRow {
  readonly key: string;
  readonly level: number;
  readonly comp?: Comp;
}

const sameRow = (a: SceneRow, b: SceneRow) => a.level === b.level && a.comp === b.comp;

/** A mark that is not a button (the component is the person's own), always shown, its meaning in its tooltip. */
function OwnMark() {
  return (
    <span data-tip="Made by you: Keep mine leaves it">
      <Icon name="palette" size={12} label="Made by you" />
    </span>
  );
}

/** The scene's tree (`Tree`, tree §1): the structure, its components under it. */
function SceneTree(props: { mock: PresetsMock }) {
  const { mock } = props;
  const expanded = new State<ReadonlySet<string>>(new Set(['1cbs']));
  const keep = keepRows<SceneRow>((r) => r.key, sameRow);
  const rows = derive([mock.comps, expanded], (comps, open): readonly SceneRow[] =>
    keep([
      { key: '1cbs', level: 0 },
      ...(open.has('1cbs') ? comps.map((comp): SceneRow => ({ key: comp.id, level: 1, comp })) : []),
    ]),
  );
  const facts = derive(mock.applied, (a) => `3,624 atoms · 2 chains${a ? ` · ${a.title}` : ''}`);
  // The structure menu (views.md): Preset opens the command menu at its group, Save look as preset its own sentence.
  const structureMenu = (e: MouseEvent) => {
    const target = e.currentTarget as HTMLElement;
    const r = target.getBoundingClientRect();
    openContextMenu(target.closest<HTMLElement>('.msui-root') ?? document.body, { x: r.left, y: r.bottom }, [
      { id: 'preset', label: 'Preset', icon: 'sparkles', run: () => mock.openMenu('preset') },
      {
        id: 'save-look',
        label: 'Save look as preset',
        icon: 'palette',
        separated: true,
        run: () => mock.openSave('My look'),
      },
    ]);
  };
  return (
    <Tree
      rows={rows}
      rowKey={(r) => r.key}
      level={(r) => r.level}
      expandable={(r) => !r.comp}
      expanded={expanded}
      onToggle={(_, open) => expanded.set(open ? new Set(['1cbs']) : new Set())}
      aria-label="Scene"
      edge
      render={(r): TreeRowView => {
        const { comp } = r;
        if (!comp) {
          return {
            icon: 'structure',
            label: '1CBS',
            description: facts,
            trailing: (
              <Button
                variant="ghost"
                size="xs"
                title="More for 1CBS"
                icon={<Icon name="ellipsis" />}
                onClick={(e) => (e.stopPropagation(), structureMenu(e))}
              />
            ),
          };
        }
        return {
          icon: lookIcon[comp.look],
          label: comp.label,
          description: `${lookTitle[comp.look]} · ${comp.theme}`,
          trailing: comp.tag ? undefined : <OwnMark />,
        };
      }}
    />
  );
}

/** The view's toolbar (styles §8.2): the labelled first button, its icon on the text column. */
function SceneToolbar(props: { mock: PresetsMock }) {
  return (
    <ViewToolbar label="Scene">
      <Button
        variant="ghost"
        size="sm"
        icon={<Icon name="sparkles" />}
        aria-haspopup="dialog"
        onClick={() => props.mock.openMenu('preset')}
      >
        Preset
      </Button>
    </ViewToolbar>
  );
}

// --- The preset card: the highlighted preset, else the applied one ---

function Facts(props: { def: PresetDef }) {
  const { def } = props;
  return (
    <ViewRow
      plain
      label={
        def.unavailable ??
        (def.wrapped ? 'Engine preset: no preview, applies on click' : 'Previews on hover before it is applied')
      }
    />
  );
}

/** The card's body for one preset: its painted thumbnail on the text column, its description, what it does. */
function PresetBody(props: { def: PresetDef }) {
  return (
    <ViewStack>
      <div class="msui-block">
        <div style="max-width: 200px;">
          <Thumb nodes={props.def.nodes} />
        </div>
      </div>
      <p class="msui-block">{props.def.description}</p>
      <Facts def={props.def} />
    </ViewStack>
  );
}

function PresetCard(props: { mock: PresetsMock }) {
  const { mock } = props;
  return (
    <Show
      when={mock.menu}
      fallback={() => (
        <Show
          when={derive(mock.applied, (a) => mock.def(a?.id))}
          fallback={() => (
            <Frame
              title="No preset"
              kind="Preset"
              closable={false}
              view={() => <ViewEmpty>Nothing applied. Open Preset to apply one.</ViewEmpty>}
            />
          )}
        >
          {(def) => <Frame title={def.title} kind="Preset" closable={false} view={() => <PresetBody def={def} />} />}
        </Show>
      )}
    >
      {(menu) => {
        // The row the menu highlights (the manager names it at once; its preview comes after the delay).
        const shown = derive(menu.manager.browsing, (b) => mock.def(b?.id.split(':').slice(1).join(':')));
        return (
          <Show
            when={shown}
            fallback={() => (
              <Frame
                title="Preset"
                kind="Highlight a preset"
                closable={false}
                view={() => <ViewEmpty>Its look shows here.</ViewEmpty>}
              />
            )}
          >
            {(def) => <Frame title={def.title} kind="Preset" closable={false} view={() => <PresetBody def={def} />} />}
          </Show>
        );
      }}
    </Show>
  );
}

/** The panel's place: a docked view (its ✕), the tree's frame (toolbar, tree) over the preset card's. */
export function PresetsPanel(props: { mock: PresetsMock; width: number; cardHeight?: number }) {
  return (
    <div
      ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      data-tip-edge="right"
      style={`width: ${props.width}px; flex: none; display: flex; flex-direction: column; min-height: 0; position: relative; background: var(--msui-surface); box-shadow: -1px 0 0 var(--msui-line);`}
    >
      <Frame
        title="Scene"
        fill
        view={() => (
          <>
            <div style="flex: 1; min-height: 0; display: flex; flex-direction: column;">
              <Frame
                title="Scene"
                head="none"
                closable={false}
                fill
                view={() => (
                  <>
                    <SceneToolbar mock={props.mock} />
                    <SceneTree mock={props.mock} />
                  </>
                )}
              />
            </div>
            <div style={`flex: none; height: ${props.cardHeight ?? 290}px; display: flex; flex-direction: column;`}>
              <PresetCard mock={props.mock} />
            </div>
          </>
        )}
      />
    </div>
  );
}

// --- The stage: the canvas, its status line, the mock's controls and the command menu over it ---

export function PresetsStage(props: { mock: PresetsMock; initial?: string }) {
  const { mock } = props;
  return (
    <div style="flex: 1; min-width: 0; display: grid; grid-template-rows: 1fr auto; background: var(--msui-surface-sunken);">
      <div style="position: relative; min-height: 0;">
        <PresetCanvas mock={mock} />
        <div style="position: absolute; left: var(--msui-space-3); bottom: var(--msui-space-3);" data-mock="status">
          <StatusLine status={mock.status} />
        </div>
        <Show when={mock.menu}>
          {(menu) => (
            <CommandMenu
              manager={menu.manager}
              onClose={() => mock.closeMenu()}
              {...(menu.group ? { group: menu.group } : {})}
              {...(menu.direct ? { direct: true } : {})}
              {...(props.initial && !menu.direct ? { initial: props.initial } : {})}
            />
          )}
        </Show>
      </div>
      <div
        style="display: flex; align-items: center; gap: var(--msui-space-2); padding: var(--msui-space-2) var(--msui-space-3); font-size: var(--msui-text-xs);"
        data-mock="controls"
      >
        <strong>Mock controls</strong>
        <Button size="xs" disabled={derive(mock.canUndo, (c) => !c)} onClick={() => mock.undo()}>
          Undo
        </Button>
      </div>
    </div>
  );
}
