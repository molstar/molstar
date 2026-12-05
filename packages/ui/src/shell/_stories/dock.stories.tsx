/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { story } from '../../_stories/support.js';
import { DefaultColumnSize, defaultLayout, findView, normalize, RightGroup } from '../layout.js';
import { DemoShell, type DemoOptions } from './demo.js';

// The drag (shell §3.10, docking L3–L4): every move of a view as one drag onto a target, played with a real pointer
// (and touch's long press). From the drag's start every group and the content are outlined, the edge guides and the
// rail's slot show; over a group or the content its compass; the target hit lights its guide and draws its preview and
// label; the drop is one undo step (⌥⌘Z).

const meta: Meta = { title: 'Shell/Docking', parameters: { layout: 'fullscreen' } };
export default meta;

const dockStory = (options: DemoOptions = {}): StoryObj => ({
  render: () => story(() => <DemoShell options={options} />),
});

/**
 * A tab dragged: Layers and Inspect at the left (their tabs a row), Home in the rail's group. Drag a tab onto another
 * group's centre (join), its edges (split), the shell's edges, the rail's slot under its last button, beside the
 * content, or outside every target (a window at the pointer).
 */
export const DragTab = dockStory({
  sizes: { left: 300 },
  setup: (s) => {
    s.show('home');
    s.move('layers', { kind: 'edge', home: 'left' });
    const left = findView(s.layout.value, 'layers')?.group.id;
    if (left) s.move('inspect', { kind: 'tab', group: left });
  },
});

/** A group dragged by its header's empty part (right of its tabs): every view of it moves, its open one kept. */
export const DragGroup = dockStory({
  setup: (s) => {
    s.show('layers');
    s.splitBelow('inspect');
    const lower = findView(s.layout.value, 'inspect')?.group.id;
    if (lower) s.move('loading', { kind: 'tab', group: lower });
  },
});

/**
 * A window dragged by its header: it follows the pointer across groups and edges with the guides shown, and docks only
 * on a guide (its preview while on it); dropped elsewhere it stays there; Escape puts it back.
 */
export const DragWindow = dockStory({
  setup: (s) => {
    s.show('home');
    s.float('inspect');
    const w = findView(s.layout.value, 'inspect')?.window?.group.id;
    if (w) s.setWindowRect(w, { x: 48, y: 48, width: 340, height: 300 });
  },
});

/**
 * Refused targets: Inspect may not enter the main area's region, nor be docked at the bottom, and stands alone (it
 * never shares a group); its guides there greyed, `no-drop`, their reason in a pill, no preview, and a drop there moves
 * nothing. Layers moves anywhere.
 */
export const DragRefused = dockStory({
  setup: (s) => {
    s.registerViews([{ ...s.view('inspect')!, moves: { region: false, join: false, homes: ['left', 'right'] } }]);
    s.show('layers');
    s.splitBelow('inspect');
  },
});

/**
 * Move to (docking L5): the places a drag offers, in words. Right-click a tab or a rail button (or focus it and press
 * Shift+F10), then Move to: the shell's edges, the rail, each group (Beside Home › its splits), beside the content (its
 * four sides), Window. Rest the pointer on a row, or arrow to it: the drag's preview and label show where it lands; a
 * click or Enter moves it (⌥⌘Z puts it back), Escape closes with nothing moved. Inspect stands alone and may not enter
 * the region: its places greyed with their reasons.
 */
export const MoveTo = dockStory({
  sizes: { left: 300 },
  setup: (s) => {
    s.registerViews([{ ...s.view('inspect')!, moves: { region: false, join: false } }]);
    s.show('home');
    s.move('layers', { kind: 'edge', home: 'left' });
    s.splitBelow('inspect');
  },
});

// two arrangements an app would offer: the shell's own default, and Layers at the left beside Home
const sideBySide = normalize({
  ...defaultLayout(),
  root: {
    kind: 'split',
    id: 'root',
    dir: 'row',
    children: [
      { kind: 'group', id: 'left', views: ['layers'], active: 'layers', size: 300 },
      { kind: 'main', id: 'main' },
      { kind: 'group', id: RightGroup, views: ['home'], active: 'home', size: DefaultColumnSize },
    ],
  },
});

/**
 * Resets and named layouts (shell D11), from ⋯ and a tab's menu: Reset location (that view back at its place, greyed
 * while it is there), Layouts › (Default, Side by side: with two or more), Reset layout; each one undo step. Drag a view
 * or two, then try each; ⌥⌘Z takes the layout back.
 */
export const ResetAndLayouts = dockStory({
  layouts: [
    { id: 'default', label: 'Default', layout: defaultLayout() },
    { id: 'side-by-side', label: 'Side by side', layout: sideBySide },
  ],
  setup: (s) => {
    s.show('home');
    s.show('layers');
    s.float('inspect', undefined, { by: 'person' });
  },
});

/**
 * Touch (docking L4): a long press on a tab or a rail button, half a second, starts the drag; a move before it is a
 * scroll. Use the browser's device toolbar. Move to (a tab's long press leaves the menu to ⋯) is the same list as ever.
 */
export const Touch = dockStory({
  width: '720px',
  height: '420px',
  setup: (s) => {
    s.show('home');
    s.move('layers', { kind: 'edge', home: 'left' });
  },
});
