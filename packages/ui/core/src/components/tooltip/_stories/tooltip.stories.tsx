/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { onCleanup } from '../../../dom/index.js';
import { story } from '../../../_stories/support.js';
import { ViewRow } from '../../view/row.js';
import { state } from '../../../state.js';
import { SelectionBar } from '../../../status/selection-bar.js';
import { Icon } from '../../icon/icon.js';
import { Toolbar as ToolbarView } from '../../toolbar/toolbar.js';
import { installTooltips } from '../tooltip.js';

const meta: Meta = { title: 'Components/Tooltip' };
export default meta;

const panel =
  'display: grid; gap: var(--msui-space-3); width: 300px; padding: var(--msui-space-3) var(--msui-space-3) 48px; background: var(--msui-surface); color: var(--msui-text); font-size: var(--msui-text-sm);';
const row =
  'display: flex; gap: var(--msui-space-2); align-items: center; justify-content: center; padding: var(--msui-space-5) 0;';
const muted = 'color: var(--msui-text-muted);';

// Removed with the story: the ref runs in the story's scope, so the uninstall function goes to its cleanup.
const tips = (el: HTMLElement) => onCleanup(installTooltips(el));

const iconButton =
  'display: grid; place-items: center; width: 28px; height: 28px; border-radius: var(--msui-radius-md); background: var(--msui-control); color: var(--msui-text);';

/** Icon buttons with `data-tip`, placed by `data-tip-side`: bottom (the default), left and top. Hover or focus one. */
export const Sides: StoryObj = {
  render: () =>
    story(() => (
      <div style={panel} ref={tips}>
        <div role="toolbar" aria-label="Sides" style={row}>
          <button type="button" style={iconButton} aria-label="Refresh" data-tip="Bottom (default)">
            <Icon name="refresh-cw" />
          </button>
          <button type="button" style={iconButton} aria-label="Add" data-tip="Left" data-tip-side="left">
            <Icon name="plus" />
          </button>
          <button type="button" style={iconButton} aria-label="Remove" data-tip="Top" data-tip-side="top">
            <Icon name="trash-2" />
          </button>
        </div>
        <span style={muted}>Shown after a short rest; moving to a neighbour in the toolbar switches at once.</span>
      </div>
    )),
};

/** `data-tip-overflow`: a label shows its own text as a tooltip, only while it is cut off. */
export const Overflow: StoryObj = {
  render: () =>
    story(() => (
      <div style={panel} ref={tips}>
        <span
          data-tip-overflow
          style="display: block; width: 120px; overflow: hidden; white-space: nowrap; mask-image: linear-gradient(to right, #000 calc(100% - 20px), transparent)"
        >
          A long label that does not fit
        </span>
        <span
          data-tip-overflow
          style="display: block; width: 120px; overflow: hidden; white-space: nowrap; mask-image: linear-gradient(to right, #000 calc(100% - 20px), transparent)"
        >
          Fits
        </span>
        <span style={muted}>Only the first one is cut off, so only it has a tooltip.</span>
      </div>
    )),
};

/**
 * Cut text (styles §10): each part shows its whole text on hover only while it is cut. The rows' cards join the label
 * and the description with " · "; the toolbar's caption and the selection bar's words are said before the button's
 * title. The second of each pair fits, and shows no more than its title.
 */
export const CutText: StoryObj = {
  render: () =>
    story(() => (
      <div style={`${panel}; width: 390px`} ref={tips} data-tip-edge="">
        <div style="width: 216px">
          <ViewRow icon="box" label="A long name that does not fit the row" description="what it holds" />
          <ViewRow icon="box" label="Short" description="fits" />
        </div>
        <ToolbarView
          groups={[
            {
              id: 'g',
              items: [
                {
                  id: 'allow',
                  icon: 'shield',
                  label: 'Allow these addresses, once',
                  caption: 'Allow once: first.example.org, second.example.org, third.example.org',
                  run() {},
                },
                { id: 'cancel', icon: 'x', label: 'Cancel', caption: 'Cancel', run() {} },
              ],
            },
          ]}
          aria-label="Prompt"
        />
        <div style="width: 180px">
          <SelectionBar
            count={state(1234)}
            label={state('1,234 items in 17 folders')}
            focus={() => {}}
            clear={() => {}}
          />
        </div>
        <span style={muted}>Rest on each: only the cut ones say their words.</span>
      </div>
    )),
};

const item =
  'display: block; padding: var(--msui-space-1) var(--msui-space-2); border-radius: var(--msui-radius-md); background: var(--msui-control);';

/** A toolbar is a tooltip group: after the first tip, the next button's shows at once; the first one waits. */
export const Toolbar: StoryObj = {
  render: () =>
    story(() => (
      <div style={panel} ref={tips}>
        <div role="toolbar" aria-label="Tools" style={row}>
          <button type="button" style={iconButton} aria-label="Refresh" data-tip="Refresh">
            <Icon name="refresh-cw" />
          </button>
          <button type="button" style={iconButton} aria-label="Add" data-tip="Add">
            <Icon name="plus" />
          </button>
          <button type="button" style={iconButton} aria-label="Remove" data-tip="Remove">
            <Icon name="trash-2" />
          </button>
        </div>
        <span style={muted}>Rest on one, then sweep along: the others show at once.</span>
      </div>
    )),
};

/** A tree's rows are a group: moving between rows shows each tip at once. */
export const Tree: StoryObj = {
  render: () =>
    story(() => (
      <div style={panel} ref={tips}>
        <div role="tree" aria-label="Entries" style="display: grid; gap: var(--msui-space-1)">
          <div role="treeitem" tabIndex={0} style={item} data-tip="Sample s-102">
            s-102
          </div>
          <div role="treeitem" tabIndex={-1} style={item} data-tip="Body strand A">
            Strand A
          </div>
          <div role="treeitem" tabIndex={-1} style={item} data-tip="Cluster TAG">
            Cluster
          </div>
        </div>
        <span style={muted}>Rest on a row, then move to the next: it shows at once.</span>
      </div>
    )),
};

/**
 * A toolbar beside a list: two groups. Moving from a toolbar button to a list row (or back) waits again; within each
 * group the tips follow the pointer.
 */
export const ToolbarBesideList: StoryObj = {
  render: () =>
    story(() => (
      <div style={`${panel}; grid-template-columns: auto 1fr; align-items: start`} ref={tips}>
        <div role="toolbar" aria-label="Tools" style="display: grid; gap: var(--msui-space-2)">
          <button type="button" style={iconButton} aria-label="Refresh" data-tip="Refresh" data-tip-side="right">
            <Icon name="refresh-cw" />
          </button>
          <button type="button" style={iconButton} aria-label="Add" data-tip="Add" data-tip-side="right">
            <Icon name="plus" />
          </button>
        </div>
        <ul style="display: grid; gap: var(--msui-space-1); margin: 0; padding: 0; list-style: none">
          <li style={item} data-tip="First row">
            First
          </li>
          <li style={item} data-tip="Second row">
            Second
          </li>
          <li style={item} data-tip="Third row">
            Third
          </li>
        </ul>
      </div>
    )),
};
