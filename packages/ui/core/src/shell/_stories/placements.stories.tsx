/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { story } from '../../_stories/support.js';
import { domView } from '../../dom/index.js';
import { HandleDemo } from './drag-handle.js';
import { ContentInsetsDemo, PlacementsDemo } from './placements.js';

// Views placed on the stage (shell §2.1, Placements): one operation `place`, its rows in each view's toolbar item and
// in Move to, a refusal in the app's words, Escape removing the view over the content, the motion by what changes.

const meta: Meta = { title: 'Shell/Placements', parameters: { layout: 'fullscreen' } };
export default meta;

/**
 * A stand-in Chart and Properties on a shell in `over` (Files at the left). Each toolbar item: a press toggles the view
 * (off to its last placement, else off); its menu (↓ on the button, or hover) offers the placements as a choice.
 *
 * Try: press Chart (it comes beside, at the right); from its menu place it Beside the content at the left, the bottom,
 * the top; then Replace the content; then Over the content; place Properties Over the content; press Escape; open
 * Properties' menu (its Beside rows); right-click a pane's header (Move to holds the same placements).
 *
 * What should happen: beside takes 40 % of the free rectangle at its side, the content keeping the rest (the dashed
 * outline and its centre, the "content" readout); replace shows the view alone, the content away under it; over lays
 * the view 8 px inside the content's share, the content dimmed to 60 %. A second over ends the first; Escape removes
 * the over view and the focus returns to the scene. Properties' Beside rows are greyed with the reason "Properties is
 * too wide to sit beside the content". The motion ("motion" readout): to or from off a cut, into or out of over a fade,
 * between beside and replace (or sides) a slide; with reduced motion a fade at most.
 */
export const Placements: StoryObj = {
  render: () => story(() => <PlacementsDemo height="100vh" />),
};

/** Chart placed over the content as the story opens: Escape removes it, the scene takes the focus. */
export const Over: StoryObj = {
  render: () => story(() => <PlacementsDemo height="100vh" setup={(s) => s.place('chart', 'over')} />),
};

/**
 * Crop placed over the content as a card, on a stage with its toolbar line.
 *
 * Try: open the over item's menu at the line's end ("Crop"); press its ✕; press Crop on the line again; press Escape.
 *
 * What should happen: the card has no header nor ✕, centred in the content's rectangle below the line and above the
 * status row, at most 420 × 260; the scene under it is dimmed, the line and the status row are not. The line's end
 * holds the over item (Crop, its placements in its menu, Over the content checked) and its ✕ ("Close Crop"), which
 * takes the card off and puts the focus on the scene. Escape does the same.
 */
export const OverCard: StoryObj = {
  render: () => story(() => <PlacementsDemo height="100vh" stage setup={(s) => s.place('crop', 'over')} />),
};

/**
 * Table placed in the content's place keeping its chrome, with a band at the top and one at the bottom.
 *
 * Try: hover the bands; press a button on the line; press Escape; place Table Replace the content from its line item.
 *
 * What should happen: Table lies on the content's ground between the line and the status row, the bands over it;
 * the line, the status row and both bands stay live and undimmed; no pane is maximized. Escape (or Table's item) gives
 * the scene back, the focus on it.
 */
export const KeptReplace: StoryObj = {
  render: () =>
    story(() => (
      <PlacementsDemo
        height="100vh"
        stage
        setup={(s) => {
          s.show('track');
          s.show('ruler');
          s.place('table', 'replace');
        }}
      />
    )),
};

/**
 * A 2 × 2 grid under `over`: the scene, Chart, Crop and Table in one call (`grid`), Files docked at the left.
 *
 * What should happen: four equal cells over the free rectangle (the part Files leaves), not over the whole main area;
 * one undo step (Ctrl+Z on the layout) takes the grid back.
 */
export const Grid: StoryObj = {
  render: () =>
    story(() => <PlacementsDemo height="100vh" stage setup={(s) => s.grid(['chart', 'crop', 'table'], '2x2')} />),
};

/**
 * A stage compact by the room it has (stage §1): under `over`, Files at the left and Chart beside the content at the
 * right, the stage's box the whole main area.
 *
 * Try: at 800 px wide, then at 1440; fold Files; take Chart away.
 *
 * What should happen: at 800 the stage is compact (`data-compact`: its line keeps four) though the stage's box is wider than 480:
 * the room its slots have (the dashed outline's width) is less. At 1440, or with Chart away, the desktop line.
 */
export const CompactByRoom: StoryObj = {
  render: () => story(() => <PlacementsDemo height="100vh" stage setup={(s) => s.place('chart', 'beside', 'right')} />),
};

/**
 * The content share's insets as the docking changes: a band at the top, Chart beside the content, a stage with its line
 * and status row.
 *
 * Try: toggle the docking; fold Files; move Chart to the left.
 *
 * What should happen: the dashed outline (the scene's own box less `contentInsets`) is the part no part and no chrome
 * covers: under `over` it leaves out Files, Chart, the band, the line and the status row; under `beside` the scene's box
 * is its pane already, so only the band, the line and the row. The "insets" readout follows (top right bottom left).
 */
export const ContentInsets: StoryObj = {
  render: () => story(() => <ContentInsetsDemo />),
};

/**
 * Views moved by a handle the app draws (shell §2.1, A view's handle): a grip in a body ("⋮⋮ Move Outline") and a chip
 * on the stage's line (Crop, Legend).
 *
 * Try: drag Outline's grip onto the content, away from its edges, and drop; drag it by the over item's face on the
 * line back to the left column; drag it onto the content's centre guide; press its ✕ (or Escape). Drag the Legend chip
 * onto the content and aim at Over (beside the centre, up and to the right). Press the Crop chip; press the Move Crop
 * grip without moving it. Use Tab to reach a grip and press Enter.
 *
 * What should happen: past 4 px a drag shows the targets: the content's compass has In place at its centre and Over a
 * step beside it (their pictograms: the whole filled, a raised frame), and the content's area away from its edges is
 * Over's. Dropped there, Outline lies over the content and the left column shows Files; dropped on the centre guide it
 * takes the content's place. Its ✕ or Escape returns it to its tab in the column, shown, the focus on its tab. Legend's
 * Over is greyed with "Legend needs the content beside it" and a drop there moves nothing. A press of the Crop chip
 * lays Crop over the content first (a card). A press on a grip without a drag, or Enter on it, opens the view's places
 * as a menu; Escape closes it, the focus back on the grip.
 */
export const DragByHandle: StoryObj = {
  name: 'Drag by handle',
  render: () => story(() => <HandleDemo />),
};

/**
 * A pane as long as its content (shell §2.1, `region.across: 'content'`): Square, a 240 px plot, placed beside the
 * content at the right on a shell in `over`.
 *
 * Try: press the scene below Square's pane; drag the pane's free end (its bottom edge) down, then double-click it; place
 * Square at the bottom from its menu; maximize it.
 *
 * What should happen: the pane at the top of its side, as tall as its header and the plot, the scene below it live; a
 * drag keeps a length (one undo step), a double-click fits it again; at the bottom it is as wide as the plot, at the
 * bottom's start; maximized it takes the whole rectangle.
 */
export const PaneAsLongAsItsContent: StoryObj = {
  render: () =>
    story(() => (
      <PlacementsDemo
        height="100vh"
        setup={(s) => {
          s.registerViews([
            {
              id: 'square',
              title: 'Square',
              icon: 'scan',
              home: 'stage',
              region: { side: 'right', size: 280, across: 'content' },
              render: domView(() => (
                <div
                  aria-label="A square plot"
                  style="width: 240px; height: 240px; margin: 8px; border-radius: var(--msui-radius-sm); background: repeating-linear-gradient(45deg, var(--msui-accent-muted) 0 6px, transparent 6px 12px), var(--msui-surface-sunken);"
                />
              )),
            },
          ]);
          s.place('square', 'beside', 'right');
        }}
      />
    )),
};
