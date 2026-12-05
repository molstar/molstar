/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Note, story, ThemePair } from '../../../support.js';
import { DockingShell, type DockingShellProps } from './stand-in.js';

// Mocks of the docking draft (drafts/docking.md: L3 the targets, L4 the drag, L5 the move mode), played at gate 0b.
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
 * Drag a tab (draft L3, L4). Try: press Files' tab (or a rail button) and move 4 px: the drag starts. Over a group, its
 * five-zone cross shows (centre: join its tabs; an edge: split it); over a tab strip or the rail, a caret between tabs;
 * the shell's left, right and bottom edges are bands (a new column, the end of the right column, a group under the main
 * area); the content's edges put the view beside it, its centre over it; outside the shell, a window at the pointer.
 * The preview shows where it lands; nothing in the layout moves before the drop. Escape cancels mid-drag.
 */
export const DragTab = play([
  'Drag a tab or a rail button: 4 px starts the drag. The cross shows over the group under the pointer, the bands at the shell’s edges, a caret over a tab strip, and the preview where the view lands.',
  'Drop on a tab strip, a group’s centre or edge, a shell edge band, beside the content, over it; drop outside the shell for a window. Escape cancels: nothing moved.',
]);

/**
 * Drag a group (draft L2 `moveGroup`, L4). Try: press the empty part of the Files and Properties group's header (right
 * of its tabs, left of ✕) and drag it: the ghost names the group; drop it on Notes' centre, an edge, a band or outside.
 * All its views move, the open one kept open.
 */
export const DragGroup = play([
  'Drag the Files and Properties group by its header’s empty part (right of the tabs): every view of it moves, the open one stays open.',
  'Drop it on another group’s centre (its tabs join), an edge (a new group), a shell edge band, beside the content, or outside the shell (a window).',
]);
