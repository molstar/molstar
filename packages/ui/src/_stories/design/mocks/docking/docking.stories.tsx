/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Note, story, ThemePair } from '../../../support.js';
import { DockingShell, type DockingShellProps } from './stand-in.js';

// Mocks of the docking draft (drafts/docking.md: L3 the targets, L4 the drag, L5 Move to), played at gate 0b.
// Crude on purpose: the built drag in the shell replaces them and deletes this folder.

const meta: Meta = { title: 'Design/Mocks/Docking', parameters: { layout: 'fullscreen' } };
export default meta;

const play = (notes: readonly string[], options: DockingShellProps = {}): StoryObj => ({
  render: () =>
    story(() => (
      <div style="display: grid; gap: var(--msui-space-3); padding: var(--msui-space-4);">
        {notes.map((n) => (
          <Note>{n}</Note>
        ))}
        <ThemePair>{() => <DockingShell {...options} />}</ThemePair>
      </div>
    )),
});

/**
 * Drag a tab (draft L3, L4: the docking guides). Try: press Files' tab (or a rail button) and move 4 px: the drag
 * starts. From then on every group and the content take a faint dashed outline, and the three edge guides show (the
 * middle of the shell's left, right and bottom edges). Over a group, its compass: five 32 px guides with pictograms of
 * the result (a half filled: split; the whole with a tab: join); over the content, its compass (four splits beside it,
 * Window in the middle). The guide hit lights in the accent and the preview shows the result with its label ("Split
 * right of Notes", "New column at the left", "Join Outline", "Window"). Without aiming, the areas still work: a group's
 * edges and centre, a caret between tabs, a 32 px band along each shell edge (it wins over the group under it).
 * Outside the shell, a window at the pointer. A window's header moves the window with the pointer; it docks only when
 * dropped on a guide. Nothing else in the layout moves before the drop; Escape cancels. Every docked part draws its
 * hairline on its side toward the main area (draft Defaults): the left column's on its right, a bottom group's on top.
 */
export const DragTab = play([
  'Drag a tab or a rail button: 4 px starts the drag. Outlines, the three edge guides and the rail’s slot (under its last button) show at once; over a group or the content, its compass of five guides. The guide hit lights, the preview and its label show the result.',
  'Every docked part has its hairline toward the main area: the left column on its right, the right column on its left, a group dropped at the bottom on its top.',
  'Aim at a guide, or drop on an area without aiming: a tab strip, a group’s edge or centre, a 32 px band along a shell edge, beside the content. The content’s centre or outside the shell makes a window; drag the window by its header: it follows the pointer, and docks only when dropped on a guide. Escape cancels.',
]);

/**
 * Drag a group (draft L2 `moveGroup`, L4). Try: press the empty part of the Files and Properties group's header (right
 * of its tabs, left of ✕) and drag it: the ghost names the group; drop it on a guide of Notes' compass, an edge guide,
 * an area, or outside.
 * All its views move, the open one kept open.
 */
export const DragGroup = play([
  'Drag the Files and Properties group by its header’s empty part (right of the tabs): every view of it moves, the open one stays open.',
  'Drop it on another group’s join guide (its tabs join), a split guide (a new group), an edge guide, beside the content, or outside the shell (a window).',
]);

/**
 * The main area's region (draft L2, L3: `region`, the content's Window; L1 `moves.region`). Try: drag Files to the
 * content's left, right, top or bottom edge: a pane beside the content (the region). Drag Notes onto the content's
 * centre: a window at the pointer, moved by its header and docked back only on a guide. Properties is
 * marked as never entering the region: over the content its four split guides are greyed (the pointer says no-drop,
 * no preview, a drop there moves nothing), Window is offered.
 */
export const Region = play(
  [
    'Drag Files to any edge of the shapes (the content): it docks beside it, in the main area’s region. Drag Notes onto the content’s centre: a window at the pointer; drag it by its header to move it, and drop it on a guide to dock it back.',
    'Properties never enters the region: the content’s split guides are greyed (no-drop, no preview); Window is offered, and a drop on the content floats it.',
  ],
  { outOfRegion: ['properties'] },
);

/**
 * A view that stands alone (draft L1 `moves.join: false`: it never shares a group). Plot is marked so, in a group of its
 * own under the main area. Try: drag Plot by its header onto Notes' or Files' group: the join guide is greyed and its reason shows
 * ("Join Notes: Plot stands alone"); the split guides, the edges, beside the content and a window are offered. Drag
 * Files onto Plot's group: its join is refused the same way, and the bottom edge guide ("Join the bottom group") too.
 * Its header shows its title, never tabs.
 */
export const StandsAlone = play(
  [
    'Plot stands alone: it never shares a group. Drag it by its header onto another group: the join guide is greyed and says why; a split, an edge, beside the content or a window are offered.',
    'Drag Files onto Plot’s group, or to the bottom edge (which would join Plot’s group): refused the same way. Its header shows its title, never tabs.',
  ],
  { plot: true, alone: ['plot'] },
);

/**
 * Chosen views move (draft L1: the default `moves: 'chosen'`). Notes and Outline opted in (as an extension's views do);
 * Files and Properties are the app's frame: fixed. Try: drag Files' tab or Properties' (nothing starts: a press stays
 * a click), then right-click one (no Move to, Float or Dock right; Hide stays). Drag Notes or Outline anywhere, even
 * into the fixed group: a movable view may dock beside or join a fixed one.
 */
export const Chosen = play(
  [
    'Only Notes and Outline move (they opted in). Files and Properties are fixed: their tabs do not drag, and their menus have no Move to, Float or Dock right.',
    'Drag Notes or Outline anywhere, beside or into the fixed group too.',
  ],
  { movable: ['notes', 'outline'] },
);

/**
 * Close and Put back, one rule in every place (draft L2: where a view is, is its home). Try: drop a view anywhere (a
 * group, the shell's left, right or bottom edge, beside the content, the content's centre for a window), then press
 * ✕ on its header: it hides there, its place kept. Put back (the toolbar's row, or a rail button's right-click menu)
 * returns it to that same place. The rail's own group keeps the shell's rule: its ✕ folds it to the rail.
 */
export const Close = play([
  'Drop a view anywhere: a group, the shell’s left, right or bottom edge, beside the content, a window. Press ✕ on its header: it hides there.',
  'Put back (the toolbar row, or right-click a rail button) returns it to the same place, whichever it was.',
]);

/**
 * Move to (draft L5): the places a drag offers, in words. Try: right-click a tab or a rail button (or focus it and press
 * Shift+F10), then Move to: the shell's edges, the rail, each group (Beside Notes › its four splits), beside the content
 * (its four sides), Window. Rest the pointer on a row, or move to it with the arrows: the drag's preview and label show
 * where it lands; a click or Enter moves it there (Undo puts it back). A place a lock forbids is greyed with its reason.
 */
export const MoveTo = play([
  'Right-click Properties’ tab (or focus it and press Shift+F10), then Move to: every place the view can go, in words.',
  'Rest on a row (or arrow to it): the preview shows where it lands. Click or Enter moves it; Escape closes with nothing moved.',
]);

/**
 * Locked and Undo (draft L1 `locked`, L2 undo). Try: tick Locked: no tab, rail button or header drags, and a tab's
 * menu (right-click, Shift+F10) offers no layout rows (the status says the layout is locked). Untick it, drop a view
 * anywhere, then Undo (the button, or mod+alt+Z with the focus in the shell): the layout as it was, one drop at a time.
 */
export const LockedAndUndo = play([
  'Tick Locked: nothing drags, and the tabs’ and headers’ menus offer no layout rows.',
  'Untick it and drop a view anywhere; Undo (the button, or mod+alt+Z with the focus in the shell) puts the layout back, one drop at a time.',
]);

/**
 * Resets and named layouts (shell D11), each one undo step. Try: drag a view or two anywhere, then right-click one's tab
 * (or a rail button) and choose Reset location: that view goes back to its place, the rest stay where you put them.
 * The Layout button (and the same menu's last rows): Layouts › Default, Side by side, Focus (every view hidden, the
 * content alone), and Reset layout. After any of them, Undo puts the layout you had back.
 */
export const ResetAndLayouts = play([
  'Drag a view or two anywhere, then right-click one’s tab (or a rail button): Reset location sends only that view back to its place.',
  'The Layout button: Layouts › Default, Side by side, Focus, and Reset layout. Each is one step: Undo puts back the layout you had.',
]);

/**
 * Touch (draft L4: on touch, a long press starts the drag). Try it with the browser's device toolbar (a touch device):
 * hold a tab or a rail button for half a second, then drag; a move before that is a scroll. The shells are narrower
 * here so two fit a tablet's width.
 */
export const Touch = play(
  [
    'Turn on the browser’s device toolbar (a touch device). Hold a tab or a rail button for half a second, then drag it: the same zones and preview. A move before the half second is a scroll, not a drag.',
  ],
  { width: '720px', height: '420px' },
);
