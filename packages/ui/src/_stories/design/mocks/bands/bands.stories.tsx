/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Note, story, ThemePair } from '../../../support.js';
import { Icon } from '../../../../components/icon/icon.js';
import { Segmented } from '../../../../components/segmented/segmented.js';
import { BandsModel, type Corner, standInBands } from './bands-model.js';
import { BandsDemo } from './bands-view.js';

// Mocks of the shell draft's bands (D10: a part laid along an edge of the content, over it or pushing it), played at
// gate 0b; the built `band` placement replaces them.

/** The page: wide enough for the light and the dark demo side by side at 1440 px. */
const page = 'display: grid; gap: var(--msui-space-4); padding: var(--msui-space-5);';

const meta: Meta = { title: 'Design/Mocks/Bands' };
export default meta;

/**
 * Edges (D10, a placement). A Track at the top, a Scale at the bottom, a Colour bar at the right, over a canvas of
 * shapes. Try: open a band's menu (⋯ at its end, or a right-click on it) and Move to another edge; the edges it may not
 * lie at are greyed, their reason as the tip (the Track reads across, the Colour bar stands upright). Move the Scale to
 * the top: it stacks after the Track (the first nearest the edge); Nearer the edge swaps them. Remove puts a band in
 * the side panel; Put back lays it at its edge again.
 */
export const Edges: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <Note>Each band's menu moves it to another edge; a refused edge is greyed with its reason.</Note>
        <ThemePair>{() => <BandsDemo model={new BandsModel(standInBands())} />}</ThemePair>
      </div>
    )),
};

/**
 * Stacked (D10, the order). The Track and the Scale both at the top, in their order: the Track nearest the edge, the
 * Scale under it. Try: the Scale's menu, Nearer the edge: it goes above the Track; Move it to the bottom and back: it
 * comes last at the top again.
 */
export const Stacked: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <Note>Two bands at one edge stack in their order, the first nearest the edge.</Note>
        <ThemePair>{() => <BandsDemo model={new BandsModel(standInBands({ scale: { edge: 'top' } }))} />}</ThemePair>
      </div>
    )),
};

/**
 * Over or push (D10). A switch per band (above the demo, and in its menu): Over lays it on the content, the canvas
 * keeping its size, the free rectangle (the dashed outline) inset by the band and the centre marker sliding into it;
 * its backdrop fades out over 24 px past the content, and a shape under the fade still takes the pointer (its name in
 * the hover label). Push makes it a pane at that edge with its hairline: the canvas's box shrinks (the shapes are cut
 * at its new edge).
 */
export const OverOrPush: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <Note>Over keeps the canvas's size and insets the free rectangle; Push shrinks the canvas's box.</Note>
        <ThemePair>{() => <BandsDemo model={new BandsModel(standInBands())} />}</ThemePair>
      </div>
    )),
};

/**
 * Fit and size (D10). The band takes its content's height: Add a track row grows the Track, up to 0.4 of the main area,
 * then it scrolls inside. Drag its inner edge (the canvas side) to set a size it keeps (a row added no longer grows it);
 * double-click the edge to fit its content again.
 */
export const FitAndSize: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <Note>Its size is its content's, at most 0.4 of the main area; a drag keeps a size, a double-click fits.</Note>
        <ThemePair>{() => <BandsDemo model={new BandsModel(standInBands())} />}</ThemePair>
      </div>
    )),
};

/**
 * Little chrome and fold (D10). A band has no header: hover it (or Tab into it) and its title, its menu (⋯) and its
 * fold show at its end; a right-click anywhere on it opens the same menu (Fold, Over or Push, Move to, Remove). Fold it:
 * it takes no room (the content gets its height or width back), and its icon button joins one stack in a corner of
 * the content, over every band and its fade, never gone. The corner is the app's (Folded to), and the app's own parts
 * stack in it too (the Fit button here).
 */
export const ChromeAndFold: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <Note>
          No header: the title, menu and fold show at the band's end on hover or focus; folded, it takes no room, its
          button joins the corner stack (the app picks the corner; its own Fit button stacks there too).
        </Note>
        <ThemePair>
          {() => {
            const model = new BandsModel(standInBands());
            return (
              <BandsDemo
                model={model}
                controls={
                  <Segmented
                    label="Folded to"
                    options={[
                      { value: 'top-right', label: 'Top right' },
                      { value: 'top-left', label: 'Top left' },
                      { value: 'bottom-right', label: 'Bottom right' },
                      { value: 'bottom-left', label: 'Bottom left' },
                    ]}
                    value={model.foldCorner}
                    onChange={(v) => model.foldCorner.set(v as Corner)}
                  />
                }
                stackItems={<AppStackItem />}
              />
            );
          }}
        </ThemePair>
      </div>
    )),
};

/** The app's own part in the corner stack: a stand-in "Fit" button, the size of a folded band's. */
function AppStackItem() {
  return (
    <button
      type="button"
      data-app-stack-item=""
      aria-label="Fit the content"
      title="Fit the content"
      style="width: 24px; height: 24px; display: grid; place-items: center; padding: 0; border: 0; border-radius: var(--msui-radius-sm); background: var(--msui-surface-raised); color: var(--msui-text); box-shadow: 0 0 0 1px var(--msui-line), var(--msui-shadow-float); cursor: pointer;"
    >
      <Icon name="maximize" />
    </button>
  );
}

/**
 * Hover (D10, the hover relay of D6). Move the pointer over the Track's cells: the stage's hover label (its corner,
 * inside the free rectangle) says "Cell 42 · Row 1", where a shape of the canvas says its own name; the Scale and the
 * Colour bar say their position and value. Leave the band: the label goes.
 */
export const Hover: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <Note>The pointer over a band drives the stage's hover label, where the content's own hover is.</Note>
        <ThemePair>{() => <BandsDemo model={new BandsModel(standInBands())} />}</ThemePair>
      </div>
    )),
};

/**
 * By drag (D10, the docking draft's content compass). The Track starts as a tab in the side panel. Drag it (or a
 * band's title, at its end on hover) over the content: the compass shows, at each edge an inner guide (beside the
 * content, a split) and an outer one (a band at that edge), Window at its centre, each with its pictogram; over a guide
 * its label ("Band at the top") and its preview. Drop on an outer guide: it becomes a band there. The Track's left and
 * right band guides are greyed (it reads across), the Colour bar's top and bottom. Escape cancels; the inner guides and
 * Window only say what they would do (the docking mock plays them).
 */
export const ByDrag: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <Note>
          Drag the Track's tab or a band's title over the content; drop on an outer guide for a band at that edge.
        </Note>
        <ThemePair>{() => <BandsDemo model={new BandsModel(standInBands({ track: { where: 'off' } }))} />}</ThemePair>
      </div>
    )),
};
