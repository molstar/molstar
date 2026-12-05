/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Gate 0b's mocks of the menus-and-selection draft: one selection grammar, one context menu by kind, find, a
// breadcrumb. Stand-ins are neutral (files, folders, shapes); each story is a gesture to play.

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { onCleanup } from '../../../../dom/index.js';
import { Note, ThemePair, story } from '../../../support.js';
import { createBreadcrumb } from './breadcrumb.js';
import { createFindPanel, sampleSources } from './find.js';
import { makeMenus } from './kinds.js';
import { Store } from './store.js';
import { createWorkbench, type WorkbenchOptions } from './workbench.js';

const meta: Meta = { title: 'Design/Mocks/Selection' };
export default meta;

const Page = 'display: grid; gap: var(--msui-space-3); padding: var(--msui-space-4);';

function Bench(props: WorkbenchOptions) {
  const wb = createWorkbench(props);
  onCleanup(wb.dispose);
  return wb.el;
}

/**
 * The grammar. A tree of files and a flat list share one selection, with a canvas of shapes (light and dark each its
 * own). Try: click a row (selects it alone); Shift+click (the rows from the anchor to it, over the filter's hits:
 * type in the list's filter first); Cmd or Ctrl+click (toggles); Cmd or Ctrl+A (all shown rows of the focused list);
 * Escape (clears, then does nothing). Members are lit in both lists and on the canvas (a selected folder lights its
 * files softly with an edge); a hover on a canvas shape lights its row, a hover on a row lights its shapes. On the
 * canvas Shift adds and Cmd or Ctrl toggles (it has no order); a click on the empty canvas clears. Arrows move the
 * focus in a list, Enter and Space pick as a click does.
 */
export const Grammar: StoryObj = {
  render: () =>
    story(() => (
      <div style={Page}>
        <Note>
          Click, Shift (range from the anchor, over the filtered rows), Mod (toggle), Mod+A, Escape (clears, then
          nothing).
        </Note>
        <ThemePair children={() => <Bench />} />
      </div>
    )),
};

/**
 * The selection bar. It shows with a selection and hides with none: the count and the selection in words (press it:
 * focus), ✕ clears. For a mixed set (a folder and files: Shift-click across the tree) a Narrow to button per kind with
 * its count keeps only that kind. Two actions: Compare needs exactly two items, Archive needs none already archived
 * (select a file of Archive): a greyed action says why in its tooltip. ⋯ opens the selection's menu.
 */
export const SelectionBar: StoryObj = {
  render: () =>
    story(() => (
      <div style={Page}>
        <Note>
          Select a folder and files together: the bar offers Narrow to per kind. Hover a greyed action for its reason.
        </Note>
        <ThemePair children={() => <Bench bar menus />} />
      </div>
    )),
};

/**
 * The context menu by kind. Right-click a row of the tree or the list, a legend entry or a canvas shape: the same menu
 * for the same kind (file, folder, shape), whichever surface it is drawn on. Nine rows, the rest under More… (a file has
 * twelve). Rename and Delete grey in Archive with their reason. On a selected thing the menu is the selection's. The
 * title row names the thing by its path (folder › file › shape); its ↑ and ↓ buttons, or Alt+↑ and Alt+↓ while the menu
 * is open, widen and narrow the pick one step at the same point, lighting what the menu is for. The menu key and
 * Shift+F10 open it under the focused row. On touch a held press (500 ms) opens it; here a mouse hold does too, and
 * its ending click picks nothing.
 */
export const ContextMenu: StoryObj = {
  render: () =>
    story(() => (
      <div style={Page}>
        <Note>Right-click or hold a row, a legend entry or a shape. Alt+↑ ↓ while the menu is open.</Note>
        <ThemePair children={() => <Bench bar menus hold />} />
      </div>
    )),
};

function Find() {
  const store = new Store();
  const menus = makeMenus(store);
  const panel = createFindPanel(store, menus, { sources: sampleSources(store) });
  onCleanup(panel.dispose);
  const log = document.createElement('p');
  log.className = 'mk-log';
  log.setAttribute('aria-live', 'polite');
  store.subscribe(() => {
    log.textContent = store.message ? `ran: ${store.message}` : '';
  });
  return (
    <div style="display: grid; gap: var(--msui-space-2);">
      {panel.el}
      {log}
    </div>
  );
}

/**
 * Find. Two sources, "Files" and "Symbols", in one box: type "t" to see both under captions with their counts
 * (Symbols answers a moment later, the previous search cancelled by the next key, "Searching…" said politely). Eight
 * rows a group, then Show all. "/" opens files alone, "@" symbols alone. Arrows move over the rows, Enter or a click
 * picks (selects the file, said below), a row's ⋯, a right-click or Shift+F10 opens its menu, Escape clears the query.
 */
export const FindMode: StoryObj = {
  render: () =>
    story(() => (
      <div style={Page}>
        <ThemePair children={() => <Find />} />
      </div>
    )),
};

const longPath = ['Home', 'Projects', 'Archive', 'Old work', 'Drafts', 'Chapter 1', 'notes.txt'].map((label) => ({
  id: label,
  label,
}));

function Crumbs(props: { width: number }) {
  const log = document.createElement('p');
  log.className = 'mk-log';
  const crumbs = createBreadcrumb(longPath, (s) => (log.textContent = `went to ${s.label}`));
  onCleanup(crumbs.dispose);
  const box = document.createElement('div');
  box.style.cssText = `width: ${props.width}px; resize: horizontal; overflow: hidden; border: 1px dashed var(--msui-line); padding: 2px; min-width: 60px;`;
  box.append(crumbs.el);
  return (
    <div style="display: grid; gap: var(--msui-space-1);">
      <span style="color: var(--msui-text-muted); font-size: var(--msui-text-xs);">
        {props.width}px (drag the corner)
      </span>
      {box}
      {log}
    </div>
  );
}

/**
 * The breadcrumb. The path's steps are buttons, the last the current page; at a narrow width it is cut from the middle
 * with an ellipsis, whose menu lists the hidden steps; the full label is on hover. Drag the corner of a box to narrow
 * or widen it.
 */
export const BreadcrumbCut: StoryObj = {
  render: () =>
    story(() => (
      <div style={Page}>
        <ThemePair
          children={() => (
            <>
              <Crumbs width={520} />
              <Crumbs width={300} />
              <Crumbs width={170} />
            </>
          )}
        />
      </div>
    )),
};
