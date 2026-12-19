/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from shell.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../styles/registry.js';

export const classes = {
  'acrossBar': 'msui-shell-acrossBar',
  'adjustHint': 'msui-shell-adjustHint',
  'badge': 'msui-shell-badge',
  'band': 'msui-shell-band',
  'bandBody': 'msui-shell-bandBody',
  'bandButton': 'msui-shell-bandButton',
  'bandEnd': 'msui-shell-bandEnd',
  'bandFade': 'msui-shell-bandFade',
  'bandHeader': 'msui-shell-bandHeader',
  'bandResize': 'msui-shell-bandResize',
  'bandStack': 'msui-shell-bandStack',
  'bands': 'msui-shell-bands',
  'bottomHandle': 'msui-shell-bottomHandle',
  'busy': 'msui-shell-busy',
  'busyCard': 'msui-shell-busyCard',
  'busyPlace': 'msui-shell-busyPlace',
  'busyRow': 'msui-shell-busyRow',
  'card': 'msui-shell-card',
  'cardSlot': 'msui-shell-cardSlot',
  'compact': 'msui-shell-compact',
  'dock': 'msui-shell-dock',
  'drop': 'msui-shell-drop',
  'dropFormats': 'msui-shell-dropFormats',
  'dropText': 'msui-shell-dropText',
  'edge': 'msui-shell-edge',
  'edgeButton': 'msui-shell-edgeButton',
  'edgeGroup': 'msui-shell-edgeGroup',
  'grip': 'msui-shell-grip',
  'ground': 'msui-shell-ground',
  'group': 'msui-shell-group',
  'inPlaceView': 'msui-shell-inPlaceView',
  'layout': 'msui-shell-layout',
  'linkMark': 'msui-shell-linkMark',
  'main': 'msui-shell-main',
  'mainContent': 'msui-shell-mainContent',
  'mainSlot': 'msui-shell-mainSlot',
  'maximizedPane': 'msui-shell-maximizedPane',
  'modal': 'msui-shell-modal',
  'node': 'msui-shell-node',
  'over': 'msui-shell-over',
  'overCard': 'msui-shell-overCard',
  'overCardSurface': 'msui-shell-overCardSurface',
  'overCorner': 'msui-shell-overCorner',
  'overStatus': 'msui-shell-overStatus',
  'overView': 'msui-shell-overView',
  'page': 'msui-shell-page',
  'progress': 'msui-shell-progress',
  'rail': 'msui-shell-rail',
  'railButton': 'msui-shell-railButton',
  'railCaption': 'msui-shell-railCaption',
  'railFoot': 'msui-shell-railFoot',
  'railSection': 'msui-shell-railSection',
  'railToggle': 'msui-shell-railToggle',
  'region': 'msui-shell-region',
  'regionGround': 'msui-shell-regionGround',
  'regionSlot': 'msui-shell-regionSlot',
  'regionTree': 'msui-shell-regionTree',
  'scrim': 'msui-shell-scrim',
  'sheet': 'msui-shell-sheet',
  'sheetBar': 'msui-shell-sheetBar',
  'sheetButton': 'msui-shell-sheetButton',
  'sheetContent': 'msui-shell-sheetContent',
  'sheetTabs': 'msui-shell-sheetTabs',
  'shell': 'msui-shell-shell',
  'split': 'msui-shell-split',
  'splitter': 'msui-shell-splitter',
  'tab': 'msui-shell-tab',
  'tabLabel': 'msui-shell-tabLabel',
  'tabs': 'msui-shell-tabs',
  'tree': 'msui-shell-tree',
  'window': 'msui-shell-window',
  'windowTabs': 'msui-shell-windowTabs',
  'windows': 'msui-shell-windows',
} as const;

defineStyles('shell/shell.module.css', `@layer msui.components {
.msui-shell-shell {
  --msui-shell-rail: calc(10 * var(--msui-unit));
  --msui-shell-button: calc(8 * var(--msui-unit));
  --msui-shell-caption: calc(3 * var(--msui-unit));
  --msui-shell-head-inset: var(--msui-surface-pad);
  --msui-shell-head-row: var(--msui-shell-button);
  --msui-shell-head: calc(var(--msui-shell-head-inset) + var(--msui-shell-head-row));
  --msui-shell-splitter: calc(2 * var(--msui-unit));
  --msui-shell-edge: calc(7 * var(--msui-unit));
  --msui-shell-badge: calc(3.5 * var(--msui-unit));
  --msui-shell-line: color-mix(in oklab, var(--msui-line) 60%, transparent);
  background: var(--msui-bg);
  width: 100%;
  min-width: 0;
  height: 100%;
  min-height: 0;
  color: var(--msui-text);
  font: var(--msui-text-sm) / var(--msui-leading-sm) var(--msui-font-sans);
  display: flex;
  position: relative;
  overflow: hidden;
  container: shell / size;
}

.msui-shell-layout {
  flex: auto;
  min-width: 0;
  min-height: 0;
  display: flex;
}

@container shell (height <= 619px) {
  .msui-shell-rail, .msui-shell-dock {
    --msui-shell-button: calc(7 * var(--msui-unit));
  }
}

@container shell (height <= 519px) {
  .msui-shell-rail, .msui-shell-dock {
    --msui-shell-button: calc(6 * var(--msui-unit));
  }
}

.msui-shell-dock {
  --msui-shell-head-inset: var(--msui-surface-pad);
  --msui-shell-head-row: var(--msui-shell-button);
  --msui-shell-head: calc(var(--msui-shell-head-inset) + var(--msui-shell-head-row));
  flex: auto;
  min-width: 0;
  min-height: 0;
  display: flex;
}

.msui-shell-split {
  flex: auto;
  min-width: 0;
  min-height: 0;
  display: flex;
  position: relative;

  &[data-dir="row"] {
    flex-direction: row;
  }

  &[data-dir="column"] {
    flex-direction: column;
  }
}

.msui-shell-node {
  min-width: 0;
  min-height: 0;
  display: flex;
  position: relative;

  &[data-flex] {
    flex: 1 1 0;
  }

  &:not([data-flex]) {
    flex: 0 0 var(--msui-shell-size);
  }

  &[data-shown="false"] {
    display: none;
  }

  &[data-folded] {
    flex: none;
  }
}

.msui-shell-main {
  background: var(--msui-stage-color, transparent);
  flex: auto;
  min-width: 0;
  min-height: 0;
  position: relative;
  overflow: hidden;
  container: shell-main / size;
}

.msui-shell-ground {
  pointer-events: auto;
  display: flex;
  position: absolute;
  inset: 0;
}

.msui-shell-mainSlot {
  pointer-events: none;
  flex: auto;
  min-width: 0;
  min-height: 0;
}

.msui-shell-shell[data-docking="over"] > .msui-shell-layout {
  position: relative;

  & > .msui-shell-dock {
    pointer-events: none;

    & .msui-shell-group, & .msui-shell-splitter, & .msui-shell-card {
      pointer-events: auto;
    }
  }

  & > .msui-shell-edge, & > .msui-shell-rail {
    position: relative;
  }

  & > .msui-shell-ground > .msui-shell-main {
    container-type: normal;

    & > .msui-shell-region {
      z-index: 0;
    }

    & > .msui-shell-over {
      inset: auto var(--msui-shell-free-right, 0) var(--msui-shell-free-bottom, 0) var(--msui-shell-free-left, 0);
    }

    & > .msui-shell-page, & > .msui-shell-maximizedPane {
      inset: var(--msui-shell-free-top, 0) var(--msui-shell-free-right, 0) var(--msui-shell-free-bottom, 0)
        var(--msui-shell-free-left, 0);
    }

    & > .msui-shell-railToggle {
      top: calc(var(--msui-shell-free-top, 0px) + var(--msui-surface-pad));
      right: calc(var(--msui-shell-free-right, 0px) + var(--msui-surface-pad));
    }

    & > .msui-shell-bottomHandle {
      bottom: var(--msui-shell-free-bottom, 0);
      left: calc(var(--msui-shell-free-left, 0px) + var(--msui-space-2));
    }
  }
}

.msui-shell-tree {
  flex: auto;
  min-width: 0;
  min-height: 0;
  display: flex;
}

.msui-shell-region {
  position: absolute;
  inset: 0;
}

.msui-shell-regionGround {
  display: flex;
  position: absolute;
  inset: 0;

  &[hidden] {
    display: none;
  }
}

.msui-shell-regionTree {
  inset: var(--msui-shell-free-top, 0px) var(--msui-shell-free-right, 0px) var(--msui-shell-free-bottom, 0px)
    var(--msui-shell-free-left, 0px);
  pointer-events: none;
  position: absolute;

  & .msui-shell-group, & .msui-shell-splitter {
    pointer-events: auto;
  }
}

.msui-shell-regionSlot {
  pointer-events: none;
  flex: auto;
  min-width: 0;
  min-height: 0;
}

.msui-shell-mainContent {
  min-width: 0;
  min-height: 0;
  margin: var(--msui-shell-push-top, 0) var(--msui-shell-push-right, 0) var(--msui-shell-push-bottom, 0)
    var(--msui-shell-push-left, 0);
  flex: auto;
  display: flex;
  position: relative;

  &[data-dimmed] {
    opacity: var(--msui-stage-over-dim, .6);
  }
}

.msui-shell-linkMark {
  top: var(--msui-space-1);
  right: calc(var(--msui-space-1) + var(--msui-header));
  z-index: 3;
  width: var(--msui-control-height);
  height: var(--msui-control-height);
  color: var(--msui-accent);
  --msui-icon-size: var(--msui-icon-sm);
  pointer-events: auto;
  justify-content: center;
  align-items: center;
  display: flex;
  position: absolute;
}

.msui-shell-overView {
  --msui-over-edge: var(--msui-stage-edge, var(--msui-space-2));
  left: calc(var(--msui-over-x, 0px) + var(--msui-over-edge));
  top: calc(var(--msui-over-y, 0px) + var(--msui-over-edge));
  width: calc(var(--msui-over-w, 100%) - 2 * var(--msui-over-edge));
  height: calc(var(--msui-over-h, 100%) - 2 * var(--msui-over-edge));
  z-index: 2;
  border-radius: var(--msui-radius-lg);
  background: var(--msui-surface);
  min-width: 0;
  min-height: 0;
  box-shadow: var(--msui-edge), var(--msui-shadow-float);
  pointer-events: auto;
  flex-direction: column;
  display: flex;
  position: absolute;
  overflow: hidden;
}

.msui-shell-overCard {
  --msui-over-edge: var(--msui-stage-edge, var(--msui-space-2));
  left: var(--msui-over-x, 0px);
  top: var(--msui-over-y, 0px);
  width: var(--msui-over-w, 100%);
  height: var(--msui-over-h, 100%);
  z-index: 2;
  background: color-mix(in srgb,
    var(--msui-stage-color, #fff) calc((1 - var(--msui-stage-over-dim, .6)) * 100%),
    transparent);
  pointer-events: none;
  justify-content: center;
  align-items: center;
  display: flex;
  position: absolute;
}

.msui-shell-overCardSurface {
  width: min(var(--msui-card-w), calc(100% - 2 * var(--msui-over-edge)));
  height: min(var(--msui-card-h), calc(100% - 2 * var(--msui-over-edge)));
  border-radius: var(--msui-radius-lg);
  background: var(--msui-surface);
  min-width: 0;
  min-height: 0;
  box-shadow: var(--msui-edge), var(--msui-shadow-float);
  pointer-events: auto;
  flex-direction: column;
  display: flex;
  overflow: hidden;
}

.msui-shell-inPlaceView {
  left: var(--msui-over-x, 0px);
  top: var(--msui-over-y, 0px);
  width: var(--msui-over-w, 100%);
  height: var(--msui-over-h, 100%);
  z-index: 0;
  background: var(--msui-stage-color, var(--msui-surface));
  pointer-events: auto;
  flex-direction: column;
  min-width: 0;
  min-height: 0;
  display: flex;
  position: absolute;
}

.msui-shell-region [data-dir] > .msui-shell-node + .msui-shell-node:before {
  content: "";
  z-index: 2;
  background: var(--msui-shell-line);
  pointer-events: none;
  position: absolute;
}

.msui-shell-region [data-dir="row"] > .msui-shell-node + .msui-shell-node:before {
  width: 1px;
  inset: 0 auto 0 0;
}

.msui-shell-region [data-dir="column"] > .msui-shell-node + .msui-shell-node:before {
  height: 1px;
  inset: 0 0 auto;
}

.msui-shell-region[data-panes] [data-pane]:after {
  content: "";
  z-index: 3;
  background: var(--msui-accent);
  opacity: 0;
  pointer-events: none;
  height: 2px;
  transition: opacity var(--msui-motion-fast) var(--msui-ease);
  position: absolute;
  inset: 0 0 auto;
}

.msui-shell-region[data-panes] [data-pane][data-active]:after {
  opacity: 1;
}

.msui-shell-over {
  z-index: 1;
  justify-content: space-between;
  align-items: flex-end;
  gap: var(--msui-space-2);
  padding: var(--msui-space-2);
  pointer-events: none;
  display: flex;
  position: absolute;
  inset: auto 0 0;

  & > * > * {
    pointer-events: auto;
  }
}

.msui-shell-overStatus {
  min-width: 0;
}

.msui-shell-overCorner {
  flex: none;
}

.msui-shell-bands {
  z-index: 1;
  pointer-events: none;
  position: absolute;
  inset: 0;
}

.msui-shell-band {
  --msui-band-ground: color-mix(in srgb, var(--msui-stage-color, var(--msui-surface)) 70%, transparent);
  background: var(--msui-band-ground);
  pointer-events: auto;
  min-width: 0;
  min-height: 0;
  display: flex;
  position: absolute;

  &[hidden] {
    display: none;
  }

  &[data-mode="push"] {
    --msui-band-ground: var(--msui-stage-color, var(--msui-surface));
  }

  &[data-mode="push"][data-edge="top"] {
    box-shadow: inset 0 -1px 0 var(--msui-line);
  }

  &[data-mode="push"][data-edge="bottom"] {
    box-shadow: inset 0 1px 0 var(--msui-line);
  }

  &[data-mode="push"][data-edge="left"] {
    box-shadow: inset -1px 0 0 var(--msui-line);
  }

  &[data-mode="push"][data-edge="right"] {
    box-shadow: inset 1px 0 0 var(--msui-line);
  }
}

.msui-shell-bandBody {
  overscroll-behavior: contain;
  flex: auto;
  min-width: 0;
  min-height: 0;
  overflow: auto;

  [data-edge="top"] > &, [data-edge="bottom"] > & {
    overflow-x: hidden;

    & > * {
      height: max-content;
    }
  }

  [data-edge="left"] > &, [data-edge="right"] > & {
    overflow-y: hidden;

    & > * {
      width: max-content;
      height: 100%;
    }
  }
}

.msui-shell-band[data-header], .msui-shell-band[data-header][data-mode="push"] {
  --msui-band-ground: var(--msui-surface);
  color: var(--msui-text);
  flex-direction: column;
}

.msui-shell-bandHeader {
  align-items: center;
  gap: var(--msui-space-1);
  padding-inline: var(--msui-space-2) var(--msui-space-1);
  font-size: var(--msui-text-sm);
  white-space: nowrap;
  box-shadow: inset 0 -1px 0 var(--msui-line);
  flex: 0 0 28px;
  display: flex;

  & > [data-band-subtitle] {
    color: var(--msui-text-muted);
  }

  & > [data-band-controls], & > :last-child {
    flex: none;
    display: flex;
    overflow: visible;
  }

  & > :last-child {
    margin-inline-start: auto;
  }

  & [aria-expanded="false"] svg {
    rotate: 180deg;
  }
}

.msui-shell-bandHeader > span {
  text-overflow: ellipsis;
  min-width: 0;
  overflow: hidden;
}

.msui-shell-bandEnd {
  z-index: 2;
  align-items: center;
  gap: var(--msui-space-1);
  opacity: 0;
  pointer-events: none;
  max-width: 100%;
  transition: opacity var(--msui-motion-fast) var(--msui-ease);
  display: flex;
  position: absolute;

  &[data-shown], &:focus-within {
    opacity: 1;
    pointer-events: auto;
  }

  & button {
    background: color-mix(in srgb, var(--msui-stage-color, var(--msui-surface)) 60%, transparent);
  }

  & button:hover:not(:disabled) {
    background: color-mix(in srgb, var(--msui-stage-color, var(--msui-surface)) 85%, transparent);
  }

  [data-edge="top"] > &, [data-edge="bottom"] > & {
    top: var(--msui-band-end-y, 0px);
    right: var(--msui-band-end-x, 0px);
  }

  [data-edge="left"] > &, [data-edge="right"] > & {
    right: var(--msui-band-end-x, 0px);
    bottom: var(--msui-band-end-y, 0px);
    flex-direction: column-reverse;
  }
}

.msui-shell-bandStack {
  z-index: 3;
  pointer-events: none;
  max-width: 50%;
  position: absolute;

  &[hidden] {
    display: none;
  }
}

.msui-shell-bandButton {
  background: var(--msui-surface-raised);
  box-shadow: inset 0 0 0 1px var(--msui-line),
    var(--msui-shadow-float);
}

.msui-shell-bandResize {
  z-index: 1;
  touch-action: none;
  position: absolute;

  [data-edge="top"] > & {
    cursor: ns-resize;
    height: 6px;
    bottom: -3px;
    left: 0;
    right: 0;
  }

  [data-edge="bottom"] > & {
    cursor: ns-resize;
    height: 6px;
    top: -3px;
    left: 0;
    right: 0;
  }

  [data-edge="left"] > & {
    cursor: ew-resize;
    width: 6px;
    top: 0;
    bottom: 0;
    right: -3px;
  }

  [data-edge="right"] > & {
    cursor: ew-resize;
    width: 6px;
    top: 0;
    bottom: 0;
    left: -3px;
  }

  &:focus-visible, &[data-dragging] {
    background: var(--msui-accent);
  }
}

.msui-shell-bandFade {
  --msui-band-fade: var(--msui-stage-band-fade, var(--msui-space-2));
  pointer-events: none;
  position: absolute;

  [data-edge="top"] > & {
    height: var(--msui-band-fade);
    background: linear-gradient(to bottom, var(--msui-band-ground), transparent);
    top: 100%;
    left: 0;
    right: 0;
  }

  [data-edge="bottom"] > & {
    height: var(--msui-band-fade);
    background: linear-gradient(to top, var(--msui-band-ground), transparent);
    bottom: 100%;
    left: 0;
    right: 0;
  }

  [data-edge="left"] > & {
    width: var(--msui-band-fade);
    background: linear-gradient(to right, var(--msui-band-ground), transparent);
    top: 0;
    bottom: 0;
    left: 100%;
  }

  [data-edge="right"] > & {
    width: var(--msui-band-fade);
    background: linear-gradient(to left, var(--msui-band-ground), transparent);
    top: 0;
    bottom: 0;
    right: 100%;
  }
}

.msui-shell-railToggle {
  top: var(--msui-surface-pad);
  right: var(--msui-surface-pad);
  z-index: 1;
  gap: var(--msui-space-1);
  display: flex;
  position: absolute;
}

.msui-shell-group {
  --msui-hairline: inset 1px 0 0 var(--msui-shell-line);
  --msui-hairline-above: inset 0 0 0 0 transparent;
  background: var(--msui-surface);
  min-width: 0;
  min-height: 0;
  box-shadow: var(--msui-hairline), var(--msui-hairline-above);
  flex-direction: column;
  flex: auto;
  display: flex;

  [data-dir="column"] > .msui-shell-node + .msui-shell-node > & {
    --msui-hairline-above: inset 0 1px 0 var(--msui-shell-line);
  }

  [data-toward="right"] > & {
    --msui-hairline: inset -1px 0 0 var(--msui-shell-line);
  }

  [data-toward="top"] > & {
    --msui-hairline: inset 0 1px 0 var(--msui-shell-line);
  }

  [data-toward="bottom"] > & {
    --msui-hairline: inset 0 -1px 0 var(--msui-shell-line);
  }
}

.msui-shell-node[data-across="height"] {
  height: var(--msui-shell-across, auto);
  align-self: flex-start;
  max-height: 100%;
}

.msui-shell-node[data-across="width"] {
  width: var(--msui-shell-across, auto);
  align-self: flex-start;
  max-width: 100%;
}

.msui-shell-acrossBar {
  z-index: 2;
  touch-action: none;
  background: none;
  display: none;
  position: absolute;
}

.msui-shell-node[data-across] > .msui-shell-group {
  position: relative;
}

.msui-shell-node[data-across="height"] > .msui-shell-group > .msui-shell-acrossBar:not([hidden]) {
  left: 0;
  right: 0;
  bottom: calc(-.5 * var(--msui-shell-splitter));
  height: var(--msui-shell-splitter);
  cursor: row-resize;
  display: block;
}

.msui-shell-node[data-across="width"] > .msui-shell-group > .msui-shell-acrossBar:not([hidden]) {
  top: 0;
  bottom: 0;
  right: calc(-.5 * var(--msui-shell-splitter));
  width: var(--msui-shell-splitter);
  cursor: col-resize;
  display: block;
}

.msui-shell-node:not([data-at]) > .msui-shell-splitter {
  display: none;
}

.msui-shell-node[data-at="start"] > .msui-shell-splitter[data-dir="row"] {
  left: calc(-.5 * var(--msui-shell-splitter));
}

.msui-shell-node[data-at="end"] > .msui-shell-splitter[data-dir="row"] {
  right: calc(-.5 * var(--msui-shell-splitter));
}

.msui-shell-node[data-at="start"] > .msui-shell-splitter[data-dir="column"] {
  top: calc(-.5 * var(--msui-shell-splitter));
}

.msui-shell-node[data-at="end"] > .msui-shell-splitter[data-dir="column"] {
  bottom: calc(-.5 * var(--msui-shell-splitter));
}

.msui-shell-splitter {
  z-index: 2;
  touch-action: none;
  background: none;
  position: absolute;

  &[data-dir="row"] {
    width: var(--msui-shell-splitter);
    cursor: col-resize;
    top: 0;
    bottom: 0;
  }

  &[data-dir="column"] {
    height: var(--msui-shell-splitter);
    cursor: row-resize;
    left: 0;
    right: 0;
  }

  &:hover, &:focus-visible, &[data-dragging], &[data-linked] {
    background: color-mix(in oklab, var(--msui-accent) 40%, transparent);
    outline: none;
  }
}

.msui-shell-rail {
  width: var(--msui-shell-rail);
  min-height: 0;
  padding: var(--msui-surface-pad);
  background: var(--msui-surface);
  box-shadow: inset 1px 0 0 var(--msui-shell-line);
  flex-direction: column;
  flex: none;
  align-items: stretch;
  display: flex;
}

.msui-shell-railSection {
  flex-direction: column;
  gap: 0;
  display: flex;
  position: relative;

  & + & {
    margin-top: var(--msui-space-1);
    padding-top: var(--msui-space-1);

    &:before {
      content: "";
      top: 0;
      left: var(--msui-space-1);
      right: var(--msui-space-1);
      background: var(--msui-shell-line);
      height: 1px;
      position: absolute;
    }
  }
}

.msui-shell-railFoot > .msui-shell-railSection + .msui-shell-railSection {
  margin-top: 0;
  padding-top: 0;

  &:before {
    content: none;
  }
}

.msui-shell-railFoot {
  padding-top: var(--msui-space-1);
  flex-direction: column;
  margin-top: auto;
  display: flex;
}

.msui-shell-railButton {
  --msui-icon-size: var(--msui-icon);
  width: 100%;
  height: var(--msui-shell-button);
  border-radius: var(--msui-radius-md);
  color: var(--msui-text-muted);
  transition: background-color var(--msui-motion-fast) var(--msui-ease),
    color var(--msui-motion-fast) var(--msui-ease);
  flex-direction: column;
  justify-content: center;
  align-items: center;
  display: flex;
  position: relative;

  &:hover:not([data-pressed]) {
    background: var(--msui-control-hover);
    color: var(--msui-text);
  }

  &[aria-selected="true"], &[aria-pressed="true"] {
    background: var(--msui-control-active);
    color: var(--msui-text);
  }

  &[data-captioned] {
    height: calc(var(--msui-shell-button) + var(--msui-shell-caption));
  }

  &[hidden] {
    display: none;
  }
}

.msui-shell-railCaption {
  color: var(--msui-text-subtle);
  font-size: var(--msui-text-xs);
  line-height: var(--msui-shell-caption);

  &[data-key-hint]:before {
    content: attr(data-key-hint);
  }
}

.msui-shell-edge {
  width: var(--msui-shell-edge);
  min-height: 0;
  padding-block: var(--msui-surface-pad);
  background: var(--msui-surface);
  box-shadow: inset -1px 0 0 var(--msui-shell-line);
  cursor: pointer;
  flex-direction: column;
  flex: none;
  align-items: center;
  display: flex;
}

.msui-shell-edgeGroup {
  align-self: stretch;
  align-items: center;
  gap: var(--msui-space-1);
  flex-direction: column;
  display: flex;
  position: relative;

  & + & {
    margin-top: var(--msui-space-1);
    padding-top: var(--msui-space-1);

    &:before {
      content: "";
      top: 0;
      left: var(--msui-space-1);
      right: var(--msui-space-1);
      background: var(--msui-shell-line);
      height: 1px;
      position: absolute;
    }
  }
}

.msui-shell-edgeButton {
  width: calc(6 * var(--msui-unit));
  height: calc(6 * var(--msui-unit));
  cursor: default;
  position: relative;
}

.msui-shell-bottomHandle {
  bottom: 0;
  left: var(--msui-space-2);
  z-index: 2;
  padding: var(--msui-space-1) var(--msui-space-1) 0;
  border-radius: var(--msui-radius-md) var(--msui-radius-md) 0 0;
  background: var(--msui-surface-raised);
  box-shadow: inset 0 0 0 1px var(--msui-line),
    var(--msui-shadow-float);
  display: flex;
  position: absolute;
}

.msui-shell-badge {
  min-width: var(--msui-shell-badge);
  height: var(--msui-shell-badge);
  padding-inline: var(--msui-space-1);
  border-radius: calc(var(--msui-shell-badge) / 2);
  background: var(--msui-accent);
  color: var(--msui-on-accent);
  font-size: 10px;
  font-weight: var(--msui-weight-strong);
  line-height: var(--msui-shell-badge);
  text-align: center;
  pointer-events: none;
  position: absolute;
  top: -2px;
  right: -2px;
}

.msui-shell-shell [data-changed] {
  position: relative;

  &:before {
    content: "";
    top: var(--msui-space-1);
    right: var(--msui-space-1);
    width: calc(1.5 * var(--msui-unit));
    aspect-ratio: 1;
    background: var(--msui-accent);
    border-radius: 50%;
    position: absolute;
  }
}

@media (forced-colors: active) {
  .msui-shell-shell [data-changed]:before {
    forced-color-adjust: none;
    background: canvastext;
  }
}

.msui-shell-windows {
  z-index: 3;
  pointer-events: none;
  position: absolute;
  inset: 0;
}

.msui-shell-shell[data-expanded] .msui-shell-windows {
  display: none;
}

.msui-shell-maximizedPane {
  z-index: 3;
  background: var(--msui-surface);
  display: flex;
  position: absolute;
  inset: 0;
}

.msui-shell-window {
  border-radius: var(--msui-radius-lg);
  background: var(--msui-surface);
  min-width: 0;
  min-height: 0;
  box-shadow: var(--msui-edge), var(--msui-shadow-float);
  pointer-events: auto;
  flex-direction: column;
  display: flex;
  position: absolute;
  overflow: hidden;

  & header {
    cursor: grab;
    touch-action: none;
  }

  &[data-enter] {
    --msui-rise-y: var(--msui-rise);
    animation: msui-float-in var(--msui-enter);
  }

  &[hidden] {
    display: none;
  }

  &[data-adjusting] {
    outline: 2px solid var(--msui-focus);
    outline-offset: -2px;
  }
}

.msui-shell-adjustHint {
  inset-inline: var(--msui-space-2);
  bottom: var(--msui-space-2);
  z-index: 1;
  padding: var(--msui-space-1) var(--msui-space-2);
  border-radius: var(--msui-radius-sm);
  background: var(--msui-surface-raised);
  box-shadow: var(--msui-edge);
  font-size: var(--msui-text-sm);
  color: var(--msui-text-muted);
  text-align: center;
  pointer-events: none;
  position: absolute;

  &:empty {
    display: none;
  }
}

.msui-shell-windowTabs, .msui-shell-tabs {
  align-items: stretch;
  gap: var(--msui-space-1);
  min-width: 0;
  height: 100%;
  scrollbar-width: none;
  flex: 1;
  margin-inline-start: calc(-1 * var(--msui-inner));
  display: flex;
  overflow-x: auto;
}

.msui-shell-tab {
  min-width: calc(var(--msui-icon-sm) + 2 * var(--msui-space-2) + 3ch);
  align-items: center;
  gap: var(--msui-space-1);
  padding-inline: var(--msui-space-2);
  color: var(--msui-text-muted);
  font-weight: var(--msui-weight-title);
  white-space: nowrap;
  cursor: pointer;
  --msui-icon-size: var(--msui-icon-sm);
  flex: 0 auto;
  display: flex;
  position: relative;

  &:hover {
    color: var(--msui-text);
  }

  &:has( > [data-badge]) {
    min-width: calc(var(--msui-icon-sm) + 2 * var(--msui-space-2) + 3ch + var(--msui-shell-badge));
  }

  & > [data-badge] {
    top: var(--msui-space-1);
    right: var(--msui-space-1);
  }

  &[aria-selected="true"] {
    color: var(--msui-text);
    box-shadow: inset 0 -2px 0 var(--msui-accent);
    flex-shrink: .2;
  }
}

.msui-shell-tabLabel {
  text-overflow: ellipsis;
  min-width: 0;
  overflow: hidden;
}

.msui-shell-grip {
  z-index: 1;
  touch-action: none;
  position: absolute;

  &[data-edge="right"] {
    top: 0;
    right: 0;
    bottom: var(--msui-space-3);
    width: var(--msui-space-1);
    cursor: ew-resize;
  }

  &[data-edge="bottom"] {
    left: 0;
    right: var(--msui-space-3);
    height: var(--msui-space-1);
    cursor: ns-resize;
    bottom: 0;
  }

  &[data-edge="corner"] {
    width: var(--msui-space-3);
    height: var(--msui-space-3);
    cursor: nwse-resize;
    bottom: 0;
    right: 0;
  }
}

.msui-shell-cardSlot {
  display: contents;
}

.msui-shell-card {
  z-index: 4;
  width: var(--msui-shell-card, 340px);
  background: var(--msui-surface);
  max-width: 100%;
  box-shadow: inset 1px 0 0 var(--msui-shell-line);
  display: flex;
  position: absolute;
  top: 0;
  bottom: 0;
  right: 0;
}

.msui-shell-page {
  z-index: 4;
  background: var(--msui-surface);
  display: flex;
  position: absolute;
  inset: 0;
}

.msui-shell-scrim {
  z-index: var(--msui-z-dialog);
  padding: var(--msui-space-6);
  background: var(--msui-scrim);
  place-items: center;
  display: grid;
  position: absolute;
  inset: 0;
}

.msui-shell-modal {
  border-radius: var(--msui-radius-lg);
  background: var(--msui-surface);
  width: min(480px, 100%);
  max-height: 100%;
  box-shadow: var(--msui-edge), var(--msui-shadow-overlay);
  display: flex;
  overflow: hidden;
}

.msui-shell-busy {
  z-index: var(--msui-z-dialog);
  will-change: transform;
  background: var(--msui-scrim);
  place-items: center;
  display: grid;
  position: absolute;
  inset: 0;
}

.msui-shell-busyPlace {
  place-items: center;
  display: grid;
  position: absolute;
  inset: 0;
}

.msui-shell-busyCard {
  gap: var(--msui-space-2);
  width: min(320px, calc(100% - 2 * var(--msui-space-4)));
  padding: var(--msui-space-3) var(--msui-inset);
  border-radius: var(--msui-radius-lg);
  background: var(--msui-surface-raised);
  box-shadow: var(--msui-edge), var(--msui-shadow-overlay);
  display: grid;
}

.msui-shell-busyRow {
  align-items: center;
  gap: var(--msui-space-2);
  display: flex;
}

.msui-shell-progress {
  height: var(--msui-space-1);
  border-radius: var(--msui-radius-sm);
  background: var(--msui-control);
  overflow: hidden;

  & > span {
    background: var(--msui-accent);
    block-size: 100%;
    max-inline-size: 100%;
    transition: width var(--msui-motion-fast) var(--msui-ease);
    margin-inline-end: auto;
    display: block;
  }

  &[data-indeterminate] > span {
    background: linear-gradient(to right, transparent 35%, var(--msui-accent) 35% 65%, transparent 65%) 100% 0 / 300% 100%
      no-repeat;
    animation: msui-shell-indeterminate 1.2s var(--msui-ease-in-out) infinite;
    transition: none;
    inline-size: 100% !important;
  }

  &[data-indeterminate]:dir(rtl) > span {
    animation-direction: reverse;
  }
}

@keyframes msui-shell-indeterminate {
  from {
    background-position-x: 100%;
  }

  to {
    background-position-x: 0%;
  }
}

.msui-shell-drop {
  inset: var(--msui-space-2);
  z-index: var(--msui-z-overlay);
  border: 2px dashed var(--msui-accent);
  border-radius: var(--msui-radius-lg);
  background: color-mix(in oklab, var(--msui-bg) 80%, transparent);
  color: var(--msui-text);
  font-size: var(--msui-text-md);
  font-weight: var(--msui-weight-strong);
  pointer-events: none;
  place-items: center;
  display: grid;
  position: absolute;
}

.msui-shell-dropText {
  gap: var(--msui-space-1);
  text-align: center;
  justify-items: center;
  display: grid;
}

.msui-shell-dropFormats {
  color: var(--msui-text-muted);
  font-size: var(--msui-text-sm);
  font-weight: var(--msui-weight-regular);
}

.msui-shell-shell[data-fill="page"] {
  z-index: var(--msui-z-overlay);
  width: auto;
  height: auto;
  position: fixed;
  inset: 0;
}

.msui-shell-compact {
  flex-direction: column;
  flex: auto;
  min-width: 0;
  min-height: 0;
  display: flex;
}

.msui-shell-sheet {
  background: var(--msui-surface);
  min-height: 0;
  box-shadow: inset 0 1px 0 var(--msui-shell-line);
  flex-direction: column;
  flex: 0 0 min(45cqh, 420px);
  display: flex;

  &[data-open="false"] {
    flex-basis: auto;
  }
}

.msui-shell-sheetContent {
  flex: auto;
  min-height: 0;
  display: flex;

  &[hidden] {
    display: none;
  }
}

.msui-shell-sheetBar {
  --msui-icon-size: var(--msui-icon);
  height: calc(11 * var(--msui-unit));
  padding-inline: var(--msui-surface-pad);
  box-shadow: inset 0 1px 0 var(--msui-shell-line);
  flex: none;
  align-items: stretch;
  display: flex;
}

.msui-shell-sheetTabs {
  display: contents;
}

.msui-shell-sheetButton {
  min-width: 0;
  color: var(--msui-text-muted);
  font-size: var(--msui-text-xs);
  line-height: var(--msui-leading-xs);
  flex-direction: column;
  flex: 1 1 0;
  justify-content: center;
  align-items: center;
  gap: 0;
  display: flex;

  &[aria-selected="true"] {
    color: var(--msui-accent);
  }
}

[data-msui-drags] :is([data-rail-button][data-ref], [data-edge-button], [data-msui-view] > header, [data-msui-view-handle]) {
  touch-action: none;
}

[data-msui-drags] [role="tablist"] > [role="tab"][data-ref]:not([data-rail-button]) {
  touch-action: pan-x;
}
}
`);
