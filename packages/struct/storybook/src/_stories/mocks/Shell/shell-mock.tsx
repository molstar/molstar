/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The docked shell of the Struct* viewer as a mock: the rail (Home, Scene, Selection, Snapshots; History, Settings,
// Help), the command menu in the corner, the stage with its toolbar and the glass mark, the stage pane beside the
// canvas, a card in the panel's place, the stage pane in the panel's place or floating over the canvas. Views are crude stand-ins that read the real plugin's models (`plugin.models`); a plugin action runs a command through
// `surface.commands.run`, the shell's own (`view.*`) through the mock's own list.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Button } from '@molstar/ui/components/button/button';
import { Keys } from '@molstar/ui/components/command-menu/footer';
import { Icon } from '@molstar/ui/components/icon/icon';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import type { ToolbarGroup } from '@molstar/ui/components/toolbar/toolbar';
import { type Child, domView, For, onCleanup, Show, watch } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { findView } from '@molstar/ui/shell/layout';
import { ShellModel, type ShellOptions, type ShellViewDef } from '@molstar/ui/shell/shell-model';
import { ShellView } from '@molstar/ui/shell/shell-view';
import { ViewEmpty, ViewHeading, ViewRow, ViewStack, ViewToolbar } from '@molstar/ui/shell/view-frame';
import { GlassWordmark } from '@molstar/ui/components/logo/glass-wordmark';
import { GlassEmptyMark } from '@molstar/ui/stage/glass-empty-mark';
import { Stage } from '@molstar/ui/stage/stage';
import { StageModel } from '@molstar/ui/stage/stage-model';
import { StageToolbar } from '@molstar/ui/stage/toolbar';
import { StatusChips, StatusLine } from '@molstar/ui/status/status-line';
import { StatusModel } from '@molstar/ui/status/status-model';
import type { SceneFacts, SceneNode } from '@molstar/struct-plugin/models/scene-types';
import type { RealPlugin } from '../../support/real-plugin.js';

/** The viewer's drafted defaults (views.md, Configuration; extensions.md, stage pane). */
export const viewerSpec = {
  layout: { compactBelowPx: 720, compactBelowHeightPx: 480 },
  stagePane: { floating: { width: 420, height: 420, inset: 12 }, minCanvasPx: 360 },
};

export interface ShellMockOptions {
  width?: string;
  height?: string;
  /** The stage starts empty (the glass mark). */
  empty?: boolean;
  mode?: ShellOptions['mode'];
  /** Open this rail view on start. */
  open?: string;
  /** The stage pane open at start: in the panel's place, or floating over the canvas. */
  pane?: 'panel' | 'floating';
  /** Plots in the pane: PAE alone, or PAE and Ramachandran as tabs. */
  plots?: 1 | 2;
  card?: string;
  /** Hide the rail's Hide button and the toggle (an embedded host that owns the chrome). */
  railToggle?: boolean;
}

/** A stand-in for the 3D canvas: three chains as shaded discs (gap: the stage's placeholder is not public). */
function CanvasPlaceholder() {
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
      data-msui-stage-canvas=""
    >
      {discs}
    </svg>
  );
}

/** A fake PAE matrix: two domains with a confident diagonal, drawn as SVG cells (crude on purpose). */
function PlotPlaceholder(props: { kind: 'pae' | 'rama' }) {
  const n = 36;
  const cells: SVGElement[] = [];
  if (props.kind === 'pae') {
    for (let i = 0; i < n; i++)
      for (let j = 0; j < n; j++) {
        const same = i < 20 === j < 20;
        const v = same ? Math.min(1, Math.abs(i - j) / 14) * 0.3 : 0.55 + ((i * 7 + j * 3) % 10) / 30;
        cells.push(
          (<rect x={i} y={j} width="1" height="1" fill={`hsl(${220 - v * 190} 70% ${42 + v * 25}%)`} />) as SVGElement,
        );
      }
  } else {
    for (let k = 0; k < 90; k++) {
      const x = (k * 37) % 36;
      const y = (k * 53) % 36;
      cells.push((<circle cx={x + 0.5} cy={y + 0.5} r="0.6" fill="var(--msui-text)" />) as SVGElement);
    }
  }
  return (
    <svg
      viewBox={`0 0 ${n} ${n}`}
      preserveAspectRatio="xMinYMin meet"
      style="display: block; width: 100%; aspect-ratio: 1;"
    >
      {cells}
    </svg>
  );
}

/** A self-describing block (a strip, a plot) on the text column: `@molstar/ui`'s `.msui-block`. */
function FullRow(props: { children: Child }) {
  return (
    <div class="msui-block" style="display: grid;">
      {props.children}
    </div>
  );
}

/** One command the shell ran itself: the rail, the panels and the stage pane are the shell's, not the plugin's. */
export interface ViewRun {
  readonly seq: number;
  readonly id: string;
  readonly args: unknown;
}

/** The commands the shell ran itself, newest last (the plugin's own are in the plugin's strip). */
export function ViewRunsStrip(props: { runs: ReadonlyState<readonly ViewRun[]> }) {
  return (
    <div
      data-mock="view-runs"
      style="display: grid; gap: var(--msui-space-1); padding: var(--msui-space-3) var(--msui-space-4); border-top: 1px solid var(--msui-line); font-size: var(--msui-text-xs); line-height: var(--msui-leading-xs); color: var(--msui-text-muted);"
    >
      <strong style="color: var(--msui-text);">View commands run (the shell's own, not the plugin's)</strong>
      <For each={props.runs} by={(r) => r.seq} fallback={() => <span>None yet.</span>}>
        {(r) => (
          <code>
            {r.id} {JSON.stringify(r.args)}
          </code>
        )}
      </For>
    </div>
  );
}

/** The scene's rows under `nodes`, each with its children below it (`plugin.models.scene`: a state per list). */
function SceneRows(props: { real: RealPlugin; nodes: ReadonlyState<readonly SceneNode[]>; level: number }) {
  const { plugin, surface } = props.real;
  const scene = plugin.models.scene;
  return (
    <For each={props.nodes} by={(n) => n}>
      {(n) => (
        <>
          <ViewRow
            role="treeitem"
            tabIndex={0}
            level={props.level}
            icon={n.kind === 'structure' ? 'box' : n.kind === 'representation' ? 'shapes' : 'layers'}
            label={n.label}
            description={n.kind === 'structure' ? derive(scene.facts(n.id), factsText) : undefined}
            trailing={
              <Button
                variant="ghost"
                size="xs"
                icon={<Icon name={n.visible ? 'eye' : 'eye-off'} />}
                title={n.visible ? `Hide ${n.label}` : `Show ${n.label}`}
                rowState={!n.visible}
                onClick={() => void surface.commands.run('scene.set-visibility', { node: n.id, visible: !n.visible })}
              />
            }
          />
          <SceneRows real={props.real} nodes={scene.children(n.id)} level={props.level + 1} />
        </>
      )}
    </For>
  );
}

const factsText = (f: SceneFacts | 'pending') =>
  f === 'pending' ? '' : `${f.atoms.toLocaleString('en-US')} atoms · ${f.chains.length} chains`;

export function ShellMock(props: {
  options?: ShellMockOptions;
  real: RealPlugin;
  viewRuns?: State<readonly ViewRun[]>;
}) {
  const o = props.options ?? {};
  const { plugin, surface } = props.real;
  const viewRuns = props.viewRuns ?? new State<readonly ViewRun[]>([]);
  // What the plugin has none of: the shell's own commands (`view.*`), kept beside the plugin's runs.
  const local = new Map<string, (a: any) => void>();
  let viewSeq = 0;
  const run = (id: string, args: object = {}) => {
    const own = local.get(id);
    if (own) {
      own(args);
      viewRuns.set([...viewRuns.value.slice(-19), { seq: ++viewSeq, id, args }]);
      return;
    }
    // A run that failed is said on the stage, as the viewer does (a failure is the status line's, never silent).
    void surface.commands.run(id, args).then((r) => {
      if (!r.ok) status.post(r.message, 'error');
    });
  };
  const shell = new ShellModel({ mode: o.mode ?? 'auto', compactWidth: viewerSpec.layout.compactBelowPx });
  const stage = new StageModel({ empty: o.empty ?? false });
  const status = new StatusModel();
  onCleanup(() => {
    stage.dispose();
    status.retire();
  });
  const plot = new State<'pae' | 'rama'>('pae');
  const plotCount = o.plots ?? 1;
  let root: HTMLElement | undefined;

  // The shell's own commands, named as commands.md names them (view.open, view.expand, view.fullscreen).
  local.set('view.open', (a: { view: string }) => shell.show(a.view));
  local.set('view.expand', () => shell.toggleExpanded());
  local.set('view.fullscreen', () => shell.requestFullscreen());
  local.set('view.close-pane', (a: { view: string }) => shell.close(a.view));
  // gap: the drafts name Pop out and Dock as title-bar actions but no command; the mock names them like the shell's
  // own (`float`, `dock`), and keeps the floating box per pane (the shell remembers the window's last rectangle).
  local.set('view.pop-out', (a: { view: string }) => {
    shell.close(a.view);
    const f = viewerSpec.stagePane.floating;
    const area = root?.querySelector('[data-msui-stage-canvas]')?.getBoundingClientRect();
    const x = Math.max(0, (area?.width ?? 900) - f.width - f.inset);
    shell.show(a.view, { target: { kind: 'float', rect: { x, y: f.inset, width: f.width, height: f.height } } });
  });
  local.set('view.dock', (a: { view: string }) => {
    shell.close(a.view);
    shell.show(a.view);
  });
  // The stage is empty while the scene has no structure, and shows the canvas once one is loaded (or cleared again).
  const loadExample = () => void props.real.loadFixture('1cbs_full.bcif');
  watch([plugin.models.scene.roots], () => stage.setEmpty(plugin.models.scene.roots.value.length === 0));

  const paneOpen = derive([shell.layout, shell.card], (l, c) => !!findView(l, 'plots') || c?.ref === 'plots');
  const toggle = () => run(paneOpen.value ? 'view.close-pane' : 'view.open', { view: 'plots' });

  const views: ShellViewDef[] = [
    {
      id: 'home',
      title: 'Home',
      // The small glass wordmark is Home's identity: its header (assembles each time Home shows).
      heading: () => <GlassWordmark />,
      icon: 'molstar',
      place: 'head',
      order: 0,
      compactBar: true,
      render: domView(() => (
        <ViewStack>
          <ViewHeading>Start</ViewHeading>
          <ViewEmpty
            action={
              <Button variant="primary" onClick={() => loadExample()}>
                Load 1CBS
              </Button>
            }
          >
            Nothing is loaded. Download an entry, open files, or drop them anywhere.
          </ViewEmpty>
          <ViewHeading>Session</ViewHeading>
          {/* Actions are buttons with verbs, their explanation in the tooltip; a row is a thing (visual language B6). */}
          <ViewToolbar label="Session">
            <Button
              icon={<Icon name="folder-open" />}
              title="Open a session or files"
              onClick={() => run('session.open')}
            >
              Open…
            </Button>
            <Button icon={<Icon name="save" />} title="Save the session as a file" onClick={() => run('session.save')}>
              Save
            </Button>
            <Button
              variant="ghost"
              icon={<Icon name="trash-2" />}
              title="Remove everything loaded (Undo brings it back)"
              onClick={() => run('session.clear')}
            >
              Clear
            </Button>
          </ViewToolbar>
        </ViewStack>
      )),
    },
    {
      id: 'scene',
      title: 'Scene',
      icon: 'layers',
      order: 1,
      compactBar: true,
      render: domView(() => (
        <ViewStack>
          <div class="msui-list" role="tree" aria-label="Scene">
            <SceneRows real={props.real} nodes={plugin.models.scene.roots} level={0} />
          </div>
        </ViewStack>
      )),
    },
    {
      id: 'selection',
      title: 'Selection',
      icon: 'mouse-pointer-click',
      order: 2,
      compactBar: true,
      render: domView(() => (
        <ViewStack>
          <ViewHeading>Selection</ViewHeading>
          <ViewEmpty>{derive(plugin.models.selection.summary, (s) => s.label)}</ViewEmpty>
        </ViewStack>
      )),
    },
    {
      id: 'snapshots',
      title: 'Snapshots',
      icon: 'camera',
      order: 3,
      compactBar: true,
      render: domView(() => (
        <ViewStack>
          <div class="msui-list">
            <For
              each={plugin.models.snapshots.steps}
              by={(st) => st.key}
              fallback={() => <ViewEmpty>No snapshots. Add the current scene as one.</ViewEmpty>}
            >
              {(st, i) => <ViewRow icon="image" label={st.title || `#${st.key}`} description={`#${st.key}`} />}
            </For>
          </div>
        </ViewStack>
      )),
    },
    {
      id: 'history',
      title: 'History',
      icon: 'history',
      place: 'foot',
      order: 10,
      render: domView(() => (
        <ViewStack>
          <ViewHeading>Commands run</ViewHeading>
          <div class="msui-list">
            <For each={surface.runs} by={(r) => r.seq} fallback={() => <ViewEmpty>Nothing yet.</ViewEmpty>}>
              {(r) => <ViewRow icon="terminal" label={r.id} description={r.summary} />}
            </For>
          </div>
        </ViewStack>
      )),
    },
    {
      id: 'settings',
      title: 'Settings',
      icon: 'settings',
      place: 'foot',
      order: 11,
      render: domView(() => (
        <ViewStack>
          <ParamsForm
            form={
              new ParamsFormModel(
                {
                  density: PD.Select('comfortable', [
                    ['comfortable', 'Comfortable'],
                    ['compact', 'Compact'],
                  ]),
                  labels: PD.Boolean(true),
                },
                { density: 'comfortable', labels: true },
              )
            }
          />
        </ViewStack>
      )),
    },
    {
      id: 'help',
      title: 'Help',
      icon: 'circle-help',
      place: 'foot',
      order: 12,
      render: domView(() => (
        <ViewStack>
          <ViewHeading>Keys</ViewHeading>
          <div class="msui-list">
            {[
              ['Cmd K', 'Search every command'],
              ['Esc', 'Close the innermost'],
            ].map(([k, v]) => (
              <ViewRow plain label={v} trailing={<Keys keys={k} />} />
            ))}
          </div>
        </ViewStack>
      )),
    },
    // A card in the panel's place (Export is the Export mock's; a stand-in here).
    {
      id: 'export',
      title: 'Export image',
      icon: 'download',
      home: 'card',
      render: domView(() => (
        <ViewStack>
          <ViewEmpty>The Export card (its own mock): in the panel's place, Back and close in its title bar.</ViewEmpty>
        </ViewStack>
      )),
    },
    {
      id: 'commands',
      title: 'Commands',
      icon: 'command',
      home: 'modal',
      render: domView(() => (
        <ViewStack>
          <ViewEmpty>The command menu (its own mock).</ViewEmpty>
        </ViewStack>
      )),
    },
    // The stage pane place (extensions.md): Model Archive's PAE and a Ramachandran plot. In the panel's place (a card:
    // Back to the panel in its title bar) or popped out as a window over the canvas; its tabs when several plots.
    {
      id: 'plots',
      title: plotCount > 1 ? 'Plots' : 'Predicted aligned error',
      icon: 'layout-grid',
      home: 'card',
      persistent: true,
      size: { width: viewerSpec.stagePane.floating.width, height: viewerSpec.stagePane.floating.height },
      minSize: { width: 280, height: 240 },
      actions: domView(({ ctx }) => (
        <>
          <Button
            variant="ghost"
            size="sm"
            icon={<Icon name={ctx.placement === 'window' ? 'panel-right' : 'app-window'} />}
            title={ctx.placement === 'window' ? 'Dock in the panel’s place' : 'Pop out over the canvas'}
            onClick={() => run(ctx.placement === 'window' ? 'view.dock' : 'view.pop-out', { view: 'plots' })}
          />
          <Show when={ctx.placement !== 'window'}>
            {() => (
              <Button
                variant="ghost"
                size="sm"
                icon={<Icon name="chevron-left" />}
                title="Back to the panel"
                onClick={() => run('view.open', { view: 'scene' })}
              />
            )}
          </Show>
        </>
      )),
      render: domView(() => (
        <ViewStack>
          <Show when={plotCount > 1}>
            {() => (
              <FullRow>
                <Segmented
                  options={[
                    { value: 'pae', label: 'PAE', icon: 'layout-grid' },
                    { value: 'rama', label: 'Ramachandran', icon: 'chart-gantt' },
                  ]}
                  value={plot}
                  aria-label="Plot"
                />
              </FullRow>
            )}
          </Show>
          <ViewHeading>
            {derive(plot, (p) => (p === 'rama' && plotCount > 1 ? 'Ramachandran' : 'Predicted aligned error'))}
          </ViewHeading>
          <FullRow>
            <Show
              when={derive(plot, (p) => p === 'pae' || plotCount < 2)}
              fallback={() => <PlotPlaceholder kind="rama" />}
            >
              {() => <PlotPlaceholder kind="pae" />}
            </Show>
          </FullRow>
        </ViewStack>
      )),
    },
  ];
  shell.registerViews(views);

  const theme = new State<'auto' | 'light' | 'dark'>('auto');
  shell.registerRailItems([
    {
      id: 'theme',
      icon: 'sun-moon',
      title: 'Theme',
      order: 1,
      menu: () =>
        (
          [
            ['light', 'Light', 'sun'],
            ['dark', 'Dark', 'moon'],
            ['auto', 'Auto (system)', 'sun-moon'],
          ] as const
        ).map(([id, label, icon]) => ({ id, label, icon, checked: theme.value === id, run: () => theme.set(id) })),
    },
    {
      id: 'commands',
      icon: 'command',
      title: 'Commands',
      caption: '⌘K',
      corner: true,
      run: () => run('view.open', { view: 'commands' }),
    },
  ]);

  if (o.open) shell.show(o.open);
  if (o.card) shell.show(o.card);
  if (o.pane === 'panel') shell.show('plots');
  if (o.pane === 'floating') {
    // Placed once the stage has a size (a frame loop, not at mount: the canvas is not laid out yet).
    let frames = 0;
    let raf = 0;
    const place = () => {
      const w = root?.querySelector('[data-msui-stage-canvas]')?.getBoundingClientRect().width ?? 0;
      if (w > 0 || ++frames > 120) run('view.pop-out', { view: 'plots' });
      else raf = requestAnimationFrame(place);
    };
    raf = requestAnimationFrame(place);
    onCleanup(() => cancelAnimationFrame(raf));
  }

  const toolbar: ToolbarGroup[] = [
    {
      id: 'camera',
      label: 'Camera',
      items: [
        {
          id: 'reset',
          icon: 'refresh-cw',
          title: 'Reset the camera',
          run: () => run('camera.reset'),
          menu: [
            { id: 'reset', label: 'Reset', run: () => run('camera.reset') },
            { id: 'orient', label: 'Orient' },
          ],
        },
        { id: 'expand', icon: 'maximize-2', title: 'Expand', run: () => run('view.expand') },
        {
          id: 'fullscreen',
          icon: 'fullscreen',
          title: 'Fullscreen',
          run: () => run('view.fullscreen'),
        },
      ],
    },
    {
      id: 'tools',
      label: 'Tools',
      items: [
        {
          id: 'plots',
          icon: 'layout-grid',
          title: 'Predicted aligned error',
          pressed: paneOpen,
          run: toggle,
        },
        {
          id: 'export',
          icon: 'download',
          title: 'Export image',
          run: () => run('view.open', { view: 'export' }),
        },
      ],
    },
  ];

  const mainArea = (m: { top: () => unknown; pane: import('@molstar/ui/shell/shell-model').PanePort }) => (
    <Stage
      model={stage}
      emptyMark={GlassEmptyMark}
      canvas={
        <Show when={stage.empty} fallback={() => <CanvasPlaceholder />}>
          {() => <div data-msui-stage-canvas="" style="position: absolute; inset: 0;" />}
        </Show>
      }
      status={<StatusLine status={status} scope={{ id: m.pane.id, rest: true }} />}
      chips={<StatusChips status={status} />}
      corner={
        <Show when={derive(stage.empty, (e) => !e)}>{() => <StageToolbar groups={toolbar} stage={stage} />}</Show>
      }
      insets={m.pane.insets}
    />
  );

  return (
    <div
      ref={(el: HTMLElement) => (root = el)}
      data-msui-theme={derive(theme, (t) => (t === 'auto' ? undefined : t))}
      style={`width: ${o.width ?? '100%'}; height: ${o.height ?? '100%'}; display: flex; background: var(--msui-bg); color: var(--msui-text);`}
    >
      <ShellView
        shell={shell}
        main={(m) => mainArea(m as never)}
        onDropFiles={() => loadExample()}
        railToggle={o.railToggle}
      />
    </div>
  );
}
