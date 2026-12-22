/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from row.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'more': 'msui-view-row-more',
  'row': 'msui-view-row-row',
  'rowContent': 'msui-view-row-rowContent',
  'rowDescription': 'msui-view-row-rowDescription',
  'rowLabel': 'msui-view-row-rowLabel',
  'rowOptions': 'msui-view-row-rowOptions',
  'rowText': 'msui-view-row-rowText',
  'rowTrailing': 'msui-view-row-rowTrailing',
} as const;

defineStyles('components/view/row.module.css', `@layer msui.components {
.msui-view-row-row {
  min-width: 0;
}

.msui-view-row-rowText {
  align-items: baseline;
  gap: var(--msui-space-1);
  white-space: nowrap;
  min-width: 0;
  display: flex;
  overflow: hidden;
}

.msui-view-row-rowLabel, .msui-view-row-rowDescription {
  min-width: 0;
  mask-image: linear-gradient(to right, #000 calc(100% - var(--msui-fade)), transparent);
  animation-name: msui-fade-overflow;
  animation-fill-mode: both;
  animation-timeline: scroll(self inline);
  overflow: hidden;
}

.msui-view-row-rowLabel {
  flex: 0 auto;
}

.msui-view-row-rowDescription {
  color: var(--msui-text-muted);
  flex: 1 1 0;
}

.msui-view-row-row[data-plain] {
  grid-template-columns: minmax(0, 1fr) auto;

  & > .msui-slot {
    display: none;
  }
}

.msui-view-row-row[data-size="lg"] {
  --msui-row-media-width: calc(16 * var(--msui-unit));
  --msui-row-media-height: calc(11 * var(--msui-unit));
  grid-template-columns: var(--msui-row-media-width) minmax(0, 1fr) auto;
  height: calc(2 * var(--msui-row));

  &.msui-row-plain {
    grid-template-columns: minmax(0, 1fr) auto;
  }

  & > .msui-slot {
    width: var(--msui-row-media-width);
    height: var(--msui-row-media-height);
    border-radius: var(--msui-radius-sm);
    overflow: hidden;

    & > :is(img, canvas, video) {
      object-fit: cover;
      width: 100%;
      height: 100%;
      display: block;
    }

    & > [data-media-placeholder] {
      background: var(--msui-surface-sunken);
      width: 100%;
      height: 100%;
      color: var(--msui-text-muted);
      font-variant-numeric: tabular-nums;
      justify-content: center;
      align-items: center;
      display: flex;
    }
  }

  & .msui-view-row-rowText {
    flex-direction: column;
    align-items: stretch;
    gap: 0;
  }

  & .msui-view-row-rowLabel, & .msui-view-row-rowDescription {
    flex: none;
  }
}

.msui-view-row-rowContent {
  align-items: center;
  min-width: 0;
  height: 100%;
  display: flex;
  overflow: hidden;
  container: msui-row-content / inline-size;

  & > * {
    flex: auto;
    min-width: 0;
    height: 100%;
    padding-inline: 0;
  }
}

.msui-view-row-rowTrailing {
  align-items: center;
  gap: var(--msui-space-1);
  display: flex;
}

.msui-view-row-row[role="treeitem"] .msui-view-row-rowTrailing :is(button, [role="button"]):not([data-row-state], .msui-view-row-rowTrailing :is([role="dialog"], [role="menu"]) *) {
  opacity: 0;
  transition: opacity var(--msui-motion-fast) var(--msui-ease);

  .msui-view-row-row:is(:hover, :focus-within, [aria-selected="true"]) &, &[aria-expanded="true"], &:focus-visible {
    opacity: 1;
  }

  @media (hover: none), (pointer: coarse) {
    opacity: 1;
  }
}

.msui-view-row-row:is([role="option"], [role="checkbox"], [role="menuitemcheckbox"], [role="button"], [tabindex]) {
  cursor: default;

  &:hover:not([aria-disabled="true"]) {
    background: var(--msui-control-hover);
  }

  &:focus-visible {
    outline-offset: -2px;
  }
}

.msui-view-row-row[aria-disabled="true"] {
  color: var(--msui-text-subtle);

  & .msui-view-row-rowDescription {
    color: var(--msui-text-subtle);
  }
}

.msui-view-row-row[aria-selected="true"], .msui-view-row-row[aria-selected="true"]:hover {
  background: var(--msui-control-active);
}

.msui-view-row-rowOptions {
  gap: var(--msui-space-1);
  min-width: 0;
  margin-block: var(--msui-space-1) var(--msui-space-2);
  margin-inline: var(--msui-form-indent) var(--msui-inner);
  padding-block: var(--msui-space-1);
  border-radius: var(--msui-radius-md);
  background: var(--msui-surface-sunken);
  display: grid;

  :where([data-variant="well"][data-open]) & {
    background: var(--msui-surface);
  }

  & > :where(.msui-params-params-form-form, .msui-params-params-form-group), & > :where(div:not([class])) > .msui-params-params-form-form {
    --msui-params-level: 1;
    --msui-params-label-cap: max(min(var(--msui-label), 40cqi), calc(3 * var(--msui-form-indent)));
    margin-inline: calc(-1 * var(--msui-form-indent)) calc(-1 * var(--msui-inner));
  }

  & > :where(.msui-params-params-form-group) > * {
    --msui-params-level: 1;
  }

  & [data-variant="concise"][data-open] > [role="region"] > :where(.msui-params-params-form-form, .msui-params-params-form-group), & [data-variant="concise"][data-open] > [role="region"] > :where(div:not([class])) > .msui-params-params-form-form {
    --msui-params-level: 2;
    --msui-params-label-cap: max(min(var(--msui-label), 40cqi), calc(4 * var(--msui-form-indent)));
    margin-inline: calc(-2 * var(--msui-form-indent)) calc(-1 * var(--msui-inner));
  }
}

@container (width < 220px) {
  .msui-view-row-rowOptions :where(.msui-params-params-form-control) {
    margin-inline-end: var(--msui-inner);
  }
}

.msui-view-row-more {
  min-width: max(var(--msui-control-height), var(--msui-touch-target, 0px));
  flex: none;
  justify-content: center;
  display: inline-flex;
}
}
`);
