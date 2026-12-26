/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The default viewer's parts (viewer › Layout, Stage): the rail's tabs, the cards and the toolbar's buttons, each
// panel its `views/` folder's (Home, Scene, Selection, State tree, Snapshots, Animation, Export, History, Settings with
// the canvas's settings, Help); the toolbar's buttons are the shell's and the stage's own, each a command.

import { derive } from '@molstar/core/reactive';
import { GlassWordmark } from './parts/logo/glass-wordmark.js';
import { ThemeLabels, ThemeNames } from '@molstar/ui/styles/theme';
import type { MenuItem } from '@molstar/ui/components/context-menu/context-menu';
import type { ViewRenderer } from '@molstar/ui/dom';
import type { PlaceContribution, RailTabPart, StructViewHost } from './spec.js';
import { ExportPanel } from './panels/export.js';
import { isComposed, type PanelRecord } from './panels/panel.js';
import { ScenePanel } from './panels/scene.js';
import { SelectionPanel } from './panels/selection.js';
import { StatusBadge } from './views/status-badge.js';
import { HistoryTabView } from './views/history/history-tab.js';
import { HomeView } from './views/home/home-view.js';
import { HelpView } from './views/help/help-tab.js';
import { SettingsView } from './views/settings/settings-tab.js';
import { levelIcon, levelMenu } from './views/selection/level-menu.js';
import { SelectionQueriesButton } from './views/selection/selection-queries.js';
import {
  DefaultBandPx,
  sequenceBandHeight,
  SequenceBandView,
  sequenceBandRoom,
} from './views/sequence/sequence-band.js';
import { SnapshotsView } from './views/snapshots/snapshots-tab.js';
import { StoryCardId, StoryCardView, storyHeading } from './views/story/story-card-view.js';
import { StopButton, stoppable, stopPlaying, titlesOf } from './views/animation/playing.js';
import { type ControlsDisplay, type PanelState } from './commands.js';
import { commandKey } from './keys.js';
import { setTheme } from './theme.js';
import { UnitCellRow } from './views/scene/scene-unit-cell.js';
import { SceneView } from './views/scene/scene-view.js';

/** A panel's record as the rail's tab, shown with the features it needs (viewer › Hosts › Panels alone, A record). */
const tabOf = (panel: PanelRecord): RailTabPart => ({
  place: 'rail-tab',
  id: panel.id,
  label: panel.label,
  icon: panel.icon,
  ...(panel.fill ? { fill: true } : {}),
  ...(panel.needs.length ? { when: (v: StructViewHost) => isComposed(panel, v.plugin) } : {}),
  // in the viewer it gets the viewer whole (`BuiltInViewContext`)
  view: panel.view as ViewRenderer<any>,
});

const has = (v: StructViewHost, id: string) => v.plugin.commands.get(id) !== undefined;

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
function controlsMenu(v: StructViewHost): MenuItem[] {
  const rows: MenuItem[] = PanelStates.map(([state, label], i) => ({
    id: `panel:${state}`,
    label,
    group: 'panel',
    ...(i === 0 ? { heading: 'Panel' } : {}),
    choice: true,
    command: 'view.set-layout',
    values: { panel: state },
  }));
  if (v.controls.mode.value === 'embedded') return rows;
  return rows.concat(
    Displays.map(([mode, label], i) => ({
      id: `display:${mode}`,
      label,
      group: 'display',
      ...(i === 0 ? { heading: 'Display' } : {}),
      choice: true,
      command: 'view.set-layout',
      values: { controls: mode },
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
      heading: (v: StructViewHost) => (
        <>
          <GlassWordmark />
          <StatusBadge text={v.badge} />
        </>
      ),
      view: HomeView,
    },
    // in the viewer's start: a page's is a chunk
    tabOf({ ...ScenePanel, view: SceneView }),
    // the header's Queries: the command menu at Select (v5's selection queries, viewer › Selection)
    { ...tabOf(SelectionPanel), actions: SelectionQueriesButton },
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
    // Export (viewer › Export): the image, the camera, the session and the state, the models; the panels' width
    tabOf(ExportPanel),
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
      fill: true,
      heading: (v) => storyHeading(v.plugin),
      view: StoryCardView,
    },
    // the toolbar's pill, minimal (viewer › Stage › The toolbar): Stop while something plays · Clear focus while something is focused ·
    // Interact | Select (the level beside it) · Reset camera, Expand · View options: Spin, Measure, Canvas settings,
    // Export, and the rest
    {
      place: 'canvas-toolbar',
      // what plays, stopped from anywhere; first, so the pill grows away from its corner and no button moves
      id: StopButton,
      label: 'Stop',
      icon: 'stop',
      group: 'playing',
      labelOf: (v) => derive(stoppable(v.plugin), (all) => (all.length ? `Stop: ${titlesOf(all)}` : 'Stop')),
      visible: (v) => derive(stoppable(v.plugin), (all) => all.length > 0),
      run: (v) => {
        for (const id of stoppable(v.plugin).value) void stopPlaying(v.plugin, id);
      },
    },
    {
      place: 'canvas-toolbar',
      id: 'core.toolbar.clear-focus',
      label: 'Clear focus',
      icon: 'locate-off',
      group: 'focus',
      // Escape's command, the focus its first rung (plugin › Focus › Escape): its key is the button's
      command: 'focus.escape',
      visible: (v) => derive(v.plugin.models.focus.current, (f) => f !== undefined),
    },
    {
      place: 'canvas-toolbar',
      id: 'core.toolbar.interact',
      label: 'Interact mode',
      icon: 'rotate-3d',
      group: 'mode',
      command: 'selection.set-mode',
      values: { mode: 'interact' },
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
    },
    {
      place: 'canvas-toolbar',
      id: 'core.toolbar.mode',
      label: 'Select mode',
      icon: 'mouse-pointer-click',
      group: 'mode',
      command: 'selection.set-mode',
      values: { mode: 'select' },
      menu: (v) => levelMenu(v.plugin),
      badge: (v) => levelIcon(v.plugin),
    },
    {
      place: 'canvas-toolbar',
      id: 'core.toolbar.measure',
      label: 'Measure',
      icon: 'ruler',
      group: 'view',
      where: 'more',
      needs: 'measurement.start',
      keys: (v) => commandKey(v.plugin, 'measurement.tool'),
      // the measure tool (plugin › Tools › Tool mode): pressed while on, a press ends it
      on: (v) => derive(v.plugin.models.tool, (t) => t?.id === 'measure'),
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
          command: 'tool.set',
          values: { tool: 'measure', args: { kind } },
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
      needs: 'canvas.set',
      on: (v) => derive(v.plugin.models.canvas.look(), (l) => l.illumination.on),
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
    },
    {
      place: 'canvas-toolbar',
      id: 'core.toolbar.camera',
      label: 'Reset camera',
      icon: 'refresh-cw',
      group: 'camera',
      command: 'camera.reset',
      menu: (v) => [
        { id: 'reset', label: 'Reset camera', icon: 'refresh-cw', command: 'camera.reset' },
        ...(has(v, 'camera.orient') ? [{ id: 'orient', icon: 'rotate-3d' as const, command: 'camera.orient' }] : []),
        // v5's Reset Axes beside Orient Axes (its viewport's camera controls)
        ...(has(v, 'camera.reset-axes')
          ? [{ id: 'reset-axes', icon: 'axis-3d' as const, command: 'camera.reset-axes' }]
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
      // one click (the author, 2026-11-30): Fullscreen and the layout's modes are the view menu's Layout group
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
      values: { view: 'core.tab.settings', section: 'canvas' },
    },
    {
      place: 'canvas-toolbar',
      id: 'core.toolbar.export',
      label: 'Export image…',
      icon: 'download',
      group: 'look',
      where: 'more',
      command: 'view.export',
      values: { section: 'image' },
    },
    // the sequence band (viewer › Sequence): a pane of the split stage above the canvas while the followed structure
    // has polymers and a chain shown; what it shows is the Sequence node's in Scene
    {
      place: 'stage-top',
      id: 'core.top.sequence',
      label: 'Sequence',
      icon: 'sequence',
      view: SequenceBandView,
      shown: (v) => sequenceBandRoom(v.plugin),
      // its tracks' height (the ruler, residues, secondary structure, the legend row while on), until one is dragged
      contentHeight: (v) => sequenceBandHeight(v.plugin),
      heightPx: DefaultBandPx,
      // its fold in line with the tracks' end: Seq*'s frame insets them 8 px from the band's edges (viewer › Sequence)
      endInset: 8,
    },
    // the toolbar's Sequence item: Scene with the Sequence row picked, its inspector below (viewer › Sequence)
    {
      place: 'canvas-toolbar',
      id: 'core.toolbar.sequence',
      label: 'Sequence',
      icon: 'sequence',
      group: 'look',
      where: 'more',
      needs: 'sequence.set-style',
      command: 'view.open',
      values: { view: 'core.tab.scene', section: 'sequence' },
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
    },
    {
      place: 'canvas-toolbar',
      id: 'core.toolbar.show-controls',
      label: 'Show controls',
      icon: 'panel-right',
      group: 'layout',
      where: 'more',
      needs: 'view.show-tabs',
      // the row says what it does now (decided): Show controls while they are hidden, Hide controls while shown; so not
      // the command, a toggle whose row has a check
      labelOf: (v) => derive(v.controls.shown, (s) => (s ? 'Hide controls' : 'Show controls')),
      run: (v) => void v.run('view.show-tabs'),
    },
    {
      place: 'canvas-toolbar',
      id: 'core.toolbar.controls',
      label: 'Controls',
      icon: 'layout-grid',
      group: 'layout',
      where: 'more',
      needs: 'view.set-layout',
      menu: controlsMenu,
    },
    // the rail's corner: the command menu (viewer › Command menu), mod+K
    {
      place: 'rail-item',
      id: 'core.rail.commands',
      label: 'Search commands',
      icon: 'command',
      corner: true,
      command: 'view.open-commands',
    },
    // the rail's foot: the theme, a choice kept once changed (viewer › Themes)
    {
      place: 'rail-item',
      id: 'core.rail.theme',
      label: 'Theme',
      icon: 'sun-moon',
      menu: (v) =>
        ThemeNames.map((t) => ({
          id: t,
          label: ThemeLabels[t],
          choice: true,
          on: v.theme.value === t,
          run: () => void setTheme(v.plugin, t),
        })),
    },
    // Scene › Extras: a crystal's unit cell, off at first (viewer › Scene › Extras)
    UnitCellRow,
  ];
}
