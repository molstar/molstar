/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The default viewer's parts (viewer › Layout, Stage): the rail's tabs, the cards and the toolbar's buttons, each
// panel its `views/` folder's (Home, Scene, Selection, State tree, Snapshots, Animation, Export, History, Settings with
// the canvas's settings, Help); the toolbar's buttons are the shell's and the stage's own, each a command.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { formatChord } from '@molstar/ui/commands/keys';
import type { IconName } from '@molstar/ui/components/icon/icon';
import { GlassWordmark } from '@molstar/ui/components/logo/glass-wordmark';
import type { ToolbarMenuRow } from '@molstar/ui/components/toolbar/toolbar';
import type { Granularity, NodeKind, NodeLevel } from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';
import type { PlaceContribution } from './spec.js';
import { StatusBadge } from './views/status-badge.js';
import { HistoryTabView } from './views/history/history-tab.js';
import { HomeView } from './views/home/home-view.js';
import { AnimationView } from './views/animation/animation-tab.js';
import { ExportView } from './views/export/export-view.js';
import { HelpView } from './views/help/help-tab.js';
import { SettingsView } from './views/settings/settings-tab.js';
import { SceneView } from './views/scene/scene-view.js';
import { SelectionTabView } from './views/selection/selection-tab.js';
import { SelectionQueriesButton } from './views/selection/selection-queries.js';
import { bandContentHeight, SequenceBandView, sequenceBandShown } from './views/sequence/sequence-band.js';
import { SnapshotsView } from './views/snapshots/snapshots-tab.js';
import { StateTreeView } from './views/state-tree/state-tree-view.js';
import { StoryCardId, StoryCardView, storyHeading } from './views/story/story-card-view.js';
import type { StructViewer } from './viewer.js';
import { type ControlsDisplay, type PanelState, panelState } from './commands.js';
import { UnitCellRow } from './views/scene/scene-unit-cell.js';

/** The picking levels the select button's menu offers (viewer › Stage), each with its icon. */
const Levels: readonly (readonly [Granularity, string, IconName])[] = [
  ['element', 'Atom', 'pick-atom'],
  ['residue', 'Residue', 'pick-residue'],
  ['chain', 'Chain', 'pick-chain'],
  ['entity', 'Entity', 'pick-entity'],
  ['model', 'Model', 'pick-model'],
  ['operator', 'Operator', 'copy'],
  ['structure', 'Structure', 'box'],
  // the level in every instance (v5's), under the heading "All instances", each with its own badge
  ['element-instances', 'Atom', 'pick-atom-instances'],
  ['residue-instances', 'Residue', 'pick-residue-instances'],
  ['chain-instances', 'Chain', 'pick-chain-instances'],
];

const isInstances = (g: Granularity) => g.endsWith('-instances');

const has = (v: StructViewer, id: string) => v.plugin.commands.get(id) !== undefined;

/** The other kinds' levels (viewer › Stage, the level menu): each kind's own group, shown while one is in the scene. */
const KindLevelRows: readonly (readonly [NodeKind, string, readonly (readonly [NodeLevel, string, IconName])[]])[] = [
  [
    'volume',
    'Volume',
    [
      ['cell', 'Cell', 'square'],
      ['segment', 'Segment', 'layout-grid'],
      ['whole-volume', 'Whole volume', 'cloud'],
    ],
  ],
  [
    'shape',
    'Shape',
    [
      ['group', 'Group', 'circle'],
      ['instance', 'Instance', 'layers'],
      ['whole-shape', 'Whole shape', 'shapes'],
    ],
  ],
  [
    'particles',
    'Particles',
    [
      ['particle', 'Particle', 'circle'],
      ['whole-list', 'Whole list', 'sparkles'],
    ],
  ],
];

/**
 * The picking levels (viewer › Stage): the structure's, then a group per other kind in the scene (a volume's, a
 * shape's, a list's), one level kept per kind (`selection.set-granularity { kind, level }`).
 */
function levelMenu(v: StructViewer): ReadonlyState<readonly ToolbarMenuRow[]> {
  const { selection, scene } = v.plugin.models;
  const levels = selection.levels;
  const structure: ToolbarMenuRow[] = Levels.map(([level, label, icon]) => ({
    id: level,
    label,
    icon,
    ...(isInstances(level)
      ? { group: 'instances', ...(level === 'element-instances' ? { heading: 'All instances' } : {}) }
      : {}),
    choice: true,
    pressed: derive(levels, (l) => l.structure === level),
    run: () => void v.run('selection.set-granularity', { level }),
  }));
  const kindRows = new Map(
    KindLevelRows.map(([kind, heading, rows]) => [
      kind,
      rows.map(
        ([level, label, icon], i): ToolbarMenuRow => ({
          id: `${kind}:${level}`,
          label,
          icon,
          group: kind,
          ...(i === 0 ? { heading } : {}),
          choice: true,
          pressed: derive(levels, (l) => l[kind] === level),
          run: () => void v.run('selection.set-granularity', { kind, level }),
        }),
      ),
    ]),
  );
  return derive(scene.roots, (roots) => {
    const present = new Set(roots.map((r) => r.kind));
    const others = KindLevelRows.flatMap(([kind]) => (present.has(kind) ? kindRows.get(kind)! : []));
    // with other kinds in the scene the structure's levels are a group of their own, headed
    if (!others.length) return structure;
    return [
      { ...structure[0], group: 'structure', heading: 'Structure' },
      ...structure.slice(1).map((r) => (r.group ? r : { ...r, group: 'structure' })),
      ...others,
    ];
  });
}

/** v5's region states of the controls (`regionState`), as the panel's (`view.set-layout { panel }`). */
const PanelStates: readonly (readonly [PanelState, string])[] = [
  ['full', 'Full'],
  ['collapsed', 'Collapsed'],
  ['hidden', 'Hidden'],
];

/** v5's controls display (`controlsDisplay`) as the shell's mode (`view.set-layout { controls }`). */
const Displays: readonly (readonly [ControlsDisplay, string])[] = [
  ['auto', 'By the width'],
  ['desktop', 'Beside the canvas'],
  ['compact', 'Bottom sheet'],
];

/** The Controls submenu (viewer › Layout, Layout modes): the panel's state, then how the controls show (not embedded). */
function controlsMenu(v: StructViewer): ToolbarMenuRow[] {
  const panel = derive(v.shell.layout, panelState);
  const rows: ToolbarMenuRow[] = PanelStates.map(([state, label], i) => ({
    id: `panel:${state}`,
    label,
    group: 'panel',
    ...(i === 0 ? { heading: 'Panel' } : {}),
    choice: true,
    pressed: derive(panel, (p) => p === state),
    run: () => void v.run('view.set-layout', { panel: state }),
  }));
  if (v.shell.modeOption.value === 'embedded') return rows;
  return rows.concat(
    Displays.map(([mode, label], i) => ({
      id: `display:${mode}`,
      label,
      group: 'display',
      ...(i === 0 ? { heading: 'Display' } : {}),
      choice: true,
      pressed: derive(v.shell.modeOption, (m) => m === mode),
      run: () => void v.run('view.set-layout', { controls: mode }),
    })),
  );
}

/** The default parts, a fresh list. */
export function DefaultParts(): PlaceContribution[] {
  return [
    // the rail: Home at the head, the work, then the app's own at the foot (viewer › Layout)
    {
      place: 'rail-tab',
      id: 'core.tab.home',
      label: 'Home',
      icon: 'molstar',
      dock: 'head',
      heading: (v) => (
        <>
          <GlassWordmark />
          <StatusBadge text={v.spec.badge} />
        </>
      ),
      view: HomeView,
    },
    {
      place: 'rail-tab',
      id: 'core.tab.scene',
      label: 'Scene',
      // a thing in 3D: what is loaded and shown (Snapshots took the stack, the author: "maybe use the icon we have for
      // scene for snapshots and pick new one for scene?")
      icon: 'box',
      fill: true,
      view: SceneView,
    },
    {
      place: 'rail-tab',
      id: 'core.tab.selection',
      label: 'Selection',
      icon: 'mouse-pointer-click',
      // with the selection feature (the minimal plugin has none)
      when: (v) => new State('selection' in v.plugin.models).asReadonly,
      // the header's Queries: the command menu at Select (v5's selection queries, viewer › Selection)
      actions: SelectionQueriesButton,
      view: SelectionTabView,
    },
    {
      place: 'rail-tab',
      id: 'core.tab.snapshots',
      label: 'Snapshots',
      // a stack: the steps of a story, one over another (a camera reads as a screenshot, the author's)
      icon: 'layers',
      // the list its rows' height, the editor under it at its own (viewer › Snapshots)
      fill: true,
      view: SnapshotsView,
    },
    // the state tree (viewer › State tree): a docked panel split as Scene; with the state commands
    {
      place: 'rail-tab',
      id: 'core.tab.state-tree',
      label: 'State tree',
      icon: 'list-tree',
      fill: true,
      when: (v) => new State(has(v, 'state.get')).asReadonly,
      view: StateTreeView,
    },
    // Animation (viewer › Animation): Play and Wiggle
    {
      place: 'rail-tab',
      id: 'core.tab.animation',
      label: 'Animation',
      icon: 'clapperboard',
      when: (v) => new State(has(v, 'representation.wiggle') || has(v, 'trajectory.play')).asReadonly,
      view: AnimationView,
    },
    // Export (viewer › Export): the image, the camera, the session and the state, the models; the panels' width
    {
      place: 'rail-tab',
      id: 'core.tab.export',
      label: 'Export',
      icon: 'download',
      view: ExportView,
    },
    {
      place: 'rail-tab',
      id: 'core.tab.history',
      label: 'History',
      icon: 'history',
      dock: 'foot',
      fill: true,
      view: HistoryTabView,
    },
    {
      place: 'rail-tab',
      id: 'core.tab.settings',
      label: 'Settings',
      icon: 'settings',
      dock: 'foot',
      view: SettingsView,
    },
    {
      place: 'rail-tab',
      id: 'core.tab.help',
      label: 'Help',
      icon: 'circle-help',
      dock: 'foot',
      // a fill view: its search stays over the scroll (viewer › Help)
      fill: true,
      view: HelpView,
    },
    // the Story card (viewer › Story): the current step, its links, the playback bar as its step row; stays on a press
    // outside
    {
      place: 'card',
      id: StoryCardId,
      label: 'Story',
      icon: 'book-open',
      persistent: true,
      fill: true,
      heading: (v) => storyHeading(v.plugin),
      view: StoryCardView,
    },
    // the toolbar's pill, minimal (viewer › Stage › The toolbar): Clear focus while something is focused ·
    // Interact | Select (the level beside it) · Reset camera, Expand · View options: Spin, Measure, Canvas settings,
    // Export, and the rest
    {
      place: 'canvas-toolbar',
      id: 'core.toolbar.clear-focus',
      label: 'Clear focus (Esc)',
      icon: 'locate-off',
      group: 'focus',
      command: 'focus.clear',
      visible: (v) => derive(v.plugin.models.focus.current, (f) => f !== undefined),
      run: (v) => void v.run('focus.clear'),
    },
    {
      place: 'canvas-toolbar',
      id: 'core.toolbar.interact',
      label: 'Interact',
      icon: 'rotate-3d',
      group: 'mode',
      command: 'selection.set-mode',
      pressed: (v) => derive(v.plugin.models.selection.mode, (m) => m === 'interact'),
      run: (v) => void v.run('selection.set-mode', { mode: 'interact' }),
    },
    {
      place: 'canvas-toolbar',
      id: 'core.toolbar.spin',
      label: 'Spin',
      icon: 'orbit',
      // the view menu's groups: the view (Spin, Measure), then the panels it opens (Canvas settings, Export, Sequence)
      group: 'view',
      where: 'more',
      command: 'camera.spin',
      pressed: (v) =>
        derive(v.plugin.models.settings.device, (d) => (d.animate as { name?: string } | undefined)?.name === 'spin'),
      run: (v) => void v.run('camera.spin'),
    },
    {
      place: 'canvas-toolbar',
      id: 'core.toolbar.mode',
      label: 'Select',
      icon: 'mouse-pointer-click',
      group: 'mode',
      command: 'selection.set-mode',
      pressed: (v) => derive(v.plugin.models.selection.mode, (m) => m === 'select'),
      run: (v) => void v.run('selection.set-mode', { mode: 'select' }),
      menu: levelMenu,
      badge: (v) =>
        derive(v.plugin.models.selection.granularity, (g) => Levels.find(([l]) => l === g)?.[2] ?? undefined),
    },
    {
      place: 'canvas-toolbar',
      id: 'core.toolbar.measure',
      label: 'Measure',
      icon: 'ruler',
      group: 'view',
      shortcut: 'M',
      where: 'more',
      command: 'measurement.start',
      // the measure tool (plugin › Tools › Tool mode): pressed while on, a press ends it
      pressed: (v) => derive(v.plugin.models.tool, (t) => t?.id === 'measure'),
      run: (v) =>
        void (v.plugin.models.tool.value?.id === 'measure'
          ? v.run('tool.clear')
          : v.run('tool.set', { tool: 'measure' })),
      // its kinds (v5's): the tool on in that kind
      menu: (v) =>
        (
          [
            ['distance', 'Distance'],
            ['angle', 'Angle'],
            ['dihedral', 'Dihedral'],
            ['label', 'Label'],
          ] as const
        ).map(([kind, label]) => ({
          id: `measure:${kind}`,
          label,
          run: () => void v.run('tool.set', { tool: 'measure', args: { kind } }),
        })),
    },
    // v5's viewport toggles (viewer › Stage › The toolbar): illumination, a look item (one step); XR where offered
    {
      place: 'canvas-toolbar',
      id: 'core.toolbar.illumination',
      label: 'Illumination',
      icon: 'lightbulb',
      group: 'view',
      where: 'more',
      command: 'canvas.set',
      pressed: (v) => derive(v.plugin.models.canvas.look(), (l) => l.illumination.on),
      run: (v) =>
        void v.run('canvas.set', {
          look: { illumination: { on: !v.plugin.models.canvas.look().value.illumination.on } },
        }),
    },
    {
      place: 'canvas-toolbar',
      id: 'core.toolbar.xr',
      label: 'XR',
      icon: 'glasses',
      group: 'view',
      where: 'more',
      command: 'view.xr',
      // the device's `xr`: `auto` while the browser offers a session, `always` (greyed with why), `never`
      visible: (v) =>
        derive([v.xr.supported, v.plugin.models.settings.device], (on, d) =>
          d.xr === 'always' ? true : d.xr !== 'never' && on,
        ),
      disabled: (v) => derive(v.xr.supported, (on) => (on ? false : 'This browser offers no XR session here')),
      pressed: (v) => v.xr.presenting,
      run: (v) => void v.run('view.xr'),
    },
    {
      place: 'canvas-toolbar',
      id: 'core.toolbar.camera',
      label: 'Reset the camera',
      icon: 'refresh-cw',
      group: 'camera',
      command: 'camera.reset',
      run: (v) => void v.run('camera.reset'),
      menu: (v) => [
        { id: 'reset', label: 'Reset', icon: 'refresh-cw', run: () => void v.run('camera.reset') },
        ...(has(v, 'camera.orient')
          ? [{ id: 'orient', label: 'Orient', icon: 'rotate-3d' as const, run: () => void v.run('camera.orient') }]
          : []),
        // v5's Reset Axes beside Orient Axes (its viewport's camera controls)
        ...(has(v, 'camera.reset-axes')
          ? [
              {
                id: 'reset-axes',
                label: 'Reset axes',
                icon: 'axis-3d' as const,
                run: () => void v.run('camera.reset-axes'),
              },
            ]
          : []),
      ],
    },
    {
      place: 'canvas-toolbar',
      id: 'core.toolbar.expand',
      label: 'Expand the viewport',
      icon: 'maximize-2',
      group: 'camera',
      command: 'view.expand',
      pressed: (v) => v.shell.expanded,
      // one click (the author, 2026-11-30): Fullscreen and the layout's modes are the view menu's Layout group
      run: (v) => void v.run('view.expand'),
    },
    {
      place: 'canvas-toolbar',
      id: 'core.toolbar.canvas',
      label: 'Canvas settings',
      icon: 'sliders-horizontal',
      group: 'look',
      where: 'more',
      command: 'view.open',
      // Settings at the canvas's part (viewer › Settings: one tab, the canvas first)
      run: (v) => void v.run('view.open', { view: 'core.tab.settings', section: 'canvas' }),
    },
    {
      place: 'canvas-toolbar',
      id: 'core.toolbar.export',
      label: 'Export image',
      icon: 'download',
      group: 'look',
      where: 'more',
      shortcut: 'mod+E',
      command: 'view.export',
      run: (v) => void v.run('view.export', { section: 'image' }),
    },
    // the sequence band (viewer › Sequence): a pane of the split stage above the canvas while the followed structure
    // has polymers and a chain shown; what it shows is the Sequence node's in Scene
    {
      place: 'stage-top',
      id: 'core.top.sequence',
      label: 'Sequence',
      icon: 'sequence',
      view: SequenceBandView,
      shown: (v) => sequenceBandShown(v.plugin),
      // its tracks' height (the ruler, residues, secondary structure, the legend row while on), until one is dragged
      contentHeight: (v) => bandContentHeight(v.plugin),
      heightPx: 96,
      // its fold in the ruler's well: Seq*'s frame insets the wells 8 px from the band's edges (viewer › Sequence)
      endInset: { x: 8, y: 8 },
    },
    // the toolbar's Sequence item: Scene with the Sequence row picked, its inspector below (viewer › Sequence)
    {
      place: 'canvas-toolbar',
      id: 'core.toolbar.sequence',
      label: 'Sequence',
      icon: 'sequence',
      group: 'look',
      where: 'more',
      command: 'sequence.set-style',
      run: (v) => void v.run('view.open', { view: 'core.tab.scene', section: 'sequence' }),
    },
    // the view menu's Layout group: v5's layout modes (viewer › Layout, Layout modes); Expand is the pill's button
    {
      place: 'canvas-toolbar',
      id: 'core.toolbar.fullscreen',
      label: 'Fullscreen',
      icon: 'fullscreen',
      group: 'layout',
      where: 'more',
      command: 'view.fullscreen',
      pressed: (v) => v.shell.fullscreen,
      // greyed only where the page does not allow it, with why (followed: the shell knows once it is mounted)
      disabled: (v) => derive(v.shell.fullscreenAvailable, (a) => (a === true ? false : a)),
      run: (v) => void v.run('view.fullscreen'),
    },
    {
      place: 'canvas-toolbar',
      id: 'core.toolbar.show-controls',
      label: 'Show controls',
      icon: 'panel-right',
      group: 'layout',
      where: 'more',
      command: 'view.show-tabs',
      // the row says what it does now (decided): Show controls while they are hidden, Hide controls while shown
      labelOf: (v) => derive(v.shell.railShown, (s) => (s ? 'Hide controls' : 'Show controls')),
      run: (v) => void v.run('view.show-tabs'),
    },
    {
      place: 'canvas-toolbar',
      id: 'core.toolbar.controls',
      label: 'Controls',
      icon: 'layout-grid',
      group: 'layout',
      where: 'more',
      command: 'view.set-layout',
      menu: controlsMenu,
    },
    // the rail's corner: the command menu (viewer › Command menu), mod+K
    {
      place: 'rail-item',
      id: 'core.rail.commands',
      label: 'Search commands',
      icon: 'command',
      corner: true,
      caption: formatChord({ key: 'k', mod: true }),
      // the command, as mod+K: a key, the rail and a host open it the same way
      run: (v) => void v.run('view.open-commands'),
    },
    // Scene › Extras: a crystal's unit cell, off at first (viewer › Scene › Extras)
    UnitCellRow,
  ];
}
