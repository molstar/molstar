/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from params-form.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'changedMark': 'msui-params-params-form-changedMark',
  'channels': 'msui-params-params-form-channels',
  'chevron': 'msui-params-params-form-chevron',
  'count': 'msui-params-params-form-count',
  'expand': 'msui-params-params-form-expand',
  'file': 'msui-params-params-form-file',
  'fileClear': 'msui-params-params-form-fileClear',
  'fileNames': 'msui-params-params-form-fileNames',
  'filePick': 'msui-params-params-form-filePick',
  'fold': 'msui-params-params-form-fold',
  'foldHeader': 'msui-params-params-form-foldHeader',
  'formNote': 'msui-params-params-form-formNote',
  'item': 'msui-params-params-form-item',
  'itemAction': 'msui-params-params-form-itemAction',
  'itemLabel': 'msui-params-params-form-itemLabel',
  'itemRow': 'msui-params-params-form-itemRow',
  'meta': 'msui-params-params-form-meta',
  'page': 'msui-params-params-form-page',
  'pageTitle': 'msui-params-params-form-pageTitle',
  'presets': 'msui-params-params-form-presets',
  'swatch': 'msui-params-params-form-swatch',
} as const;

defineStyles('forms/params/params-form.module.css', `@layer msui.components {
.msui-params-params-form-fold, .msui-params-params-form-item {
  grid-template-columns: subgrid;
  grid-column: 1 / -1;
  min-width: 0;
  display: grid;

  &[hidden] {
    display: none;
  }
}

:where(.msui-params-params-form-fold, .msui-params-params-form-item, .msui-params-params-form-page) > * {
  grid-column: 1 / -1;
}

.msui-params-params-form-swatch {
  border-radius: var(--msui-radius-sm);
  width: 12px;
  height: 12px;
  box-shadow: inset 0 0 0 1px color-mix(in oklab, var(--msui-text), transparent 88%);
  flex: none;
}

.msui-params-params-form-channels, .msui-params-params-form-fileNames, .msui-params-params-form-meta, .msui-params-params-form-itemLabel {
  white-space: nowrap;
  min-width: 0;
  mask-image: linear-gradient(to right, #000 calc(100% - var(--msui-fade)), transparent);
  animation-name: msui-fade-overflow;
  animation-fill-mode: both;
  animation-timeline: scroll(self inline);
  overflow: hidden;
}

.msui-params-params-form-channels {
  font-variant-numeric: tabular-nums;
}

.msui-params-params-form-foldHeader {
  --msui-icon-size: var(--msui-icon-sm);
  align-items: center;
  gap: var(--msui-space-1);
  min-width: 0;
  max-width: 100%;
  color: var(--msui-text-muted);
  text-align: start;
  display: flex;

  &:hover {
    color: var(--msui-text);
  }
}

.msui-params-params-form-chevron {
  color: var(--msui-text-subtle);
  transition: transform var(--msui-motion-fast) var(--msui-ease);
  flex: none;

  [aria-expanded="true"] > & {
    transform: rotate(90deg);
  }
}

.msui-params-params-form-meta {
  color: var(--msui-text-subtle);
  flex: 1;
  padding-inline-start: var(--msui-control-inset);
}

.msui-params-params-form-presets {
  flex: none;
  margin-inline-start: auto;
}

.msui-params-params-form-expand {
  flex: none;

  &[aria-expanded="true"] {
    background: var(--msui-control-active);
  }
}

[role="switch"] ~ .msui-params-params-form-expand {
  margin-inline-start: auto;
}

.msui-params-params-form-file {
  width: 100%;
  min-width: 0;
  height: var(--msui-control-height);
  border-radius: var(--msui-radius-md);
  background: var(--msui-control);
  box-shadow: inset 0 0 0 1px var(--msui-field-edge);
  align-items: center;
  display: flex;

  &:hover {
    background: var(--msui-control-hover);
  }

  &[data-dragging] {
    background: var(--msui-control-hover);
    outline: 1px dashed var(--msui-line-strong);
    outline-offset: -1px;
  }
}

.msui-params-params-form-filePick {
  min-width: 0;
  height: 100%;
  padding: 0 var(--msui-control-inset);
  border-radius: var(--msui-radius-md);
  text-align: start;
  flex: 1;
  align-items: center;
  display: flex;

  &:focus-visible {
    outline: 2px solid var(--msui-focus);
    outline-offset: -2px;
  }
}

.msui-params-params-form-fileNames {
  color: var(--msui-text);
  flex: 1;

  &[data-empty] {
    color: var(--msui-text-muted);
  }
}

.msui-params-params-form-fileClear {
  --msui-icon-size: var(--msui-icon-sm);
  width: var(--msui-control-height);
  height: var(--msui-control-height);
  border-radius: var(--msui-radius-md);
  color: var(--msui-text-muted);
  flex: none;
  place-items: center;
  display: grid;

  &:hover {
    background: var(--msui-control-active);
    color: var(--msui-text);
  }
}

.msui-params-params-form-count {
  min-width: 0;
  color: var(--msui-text-subtle);
  flex: 1;
  padding-inline-start: var(--msui-control-inset);
}

.msui-params-params-form-item {
  display: grid;
}

.msui-params-params-form-itemRow {
  align-items: center;
  gap: var(--msui-space-1);
  min-height: var(--msui-row);
  margin-inline: calc(-1 * var(--msui-control-inset));
  padding-inline: calc(var(--msui-control-inset) + var(--msui-form-level, 0) * var(--msui-form-indent)) 0;
  border-radius: var(--msui-radius-md);
  cursor: pointer;
  display: flex;

  &:hover {
    background: var(--msui-control-hover);
  }
}

.msui-params-params-form-itemLabel {
  flex: 1;
}

.msui-params-params-form-itemRow.msui-params-params-form-itemRow > :last-child {
  margin-inline-end: var(--msui-control-inset);
}

.msui-params-params-form-itemAction {
  opacity: 0;
  flex: none;

  &[aria-expanded="true"] {
    background: var(--msui-control-active);
  }

  .msui-params-params-form-itemRow:hover > &, &:focus-visible, [data-open] > .msui-params-params-form-itemRow > & {
    opacity: 1;
  }
}

.msui-params-params-form-changedMark {
  width: var(--msui-space-3);
  height: var(--msui-space-3);
  margin: 0 0 0 var(--msui-space-1);
  cursor: pointer;
  background: none;
  border: 0;
  border-radius: 50%;
  flex: none;
  place-items: center;
  padding: 0;
  display: grid;

  &:before {
    content: "";
    width: var(--msui-space-1);
    height: var(--msui-space-1);
    background: var(--msui-accent);
    border-radius: 50%;
  }

  &:hover:before {
    background: var(--msui-text);
  }

  &:focus-visible {
    outline: 2px solid var(--msui-focus);
  }
}

.msui-params-params-form-formNote {
  padding-block: var(--msui-space-1);
  color: var(--msui-text-subtle);
  font-size: var(--msui-text-xs);
  line-height: var(--msui-leading-xs);
  grid-column: 1 / -1;

  &[hidden] {
    display: none;
  }
}

.msui-params-params-form-page {
  grid-template-columns: subgrid;
  grid-column: 1 / -1;
  min-width: 0;
  display: grid;
}

.msui-params-params-form-pageTitle {
  padding-block: var(--msui-space-1);
  color: var(--msui-text);
  font-weight: var(--msui-weight-strong);
}
}
`);
