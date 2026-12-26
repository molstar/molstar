/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from blocks.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'empty': 'msui-view-blocks-empty',
  'emptyAction': 'msui-view-blocks-emptyAction',
  'emptyText': 'msui-view-blocks-emptyText',
  'error': 'msui-view-blocks-error',
  'footer': 'msui-view-blocks-footer',
  'heading': 'msui-view-blocks-heading',
  'note': 'msui-view-blocks-note',
  'part': 'msui-view-blocks-part',
  'pinned': 'msui-view-blocks-pinned',
  'pinnedBody': 'msui-view-blocks-pinnedBody',
  'pinnedHeader': 'msui-view-blocks-pinnedHeader',
  'stack': 'msui-view-blocks-stack',
  'toolbar': 'msui-view-blocks-toolbar',
} as const;

defineStyles('components/view/blocks.module.css', `@layer msui.components {
.msui-view-blocks-pinned {
  flex-direction: column;
  flex: auto;
  min-width: 0;
  min-height: 0;
  display: flex;
}

.msui-view-blocks-pinnedHeader {
  min-width: 0;
  flex: none;
  padding-block-end: var(--msui-space-2);
}

.msui-view-blocks-pinnedBody {
  flex: auto;
  min-height: 0;
}

.msui-view-blocks-part {
  flex-direction: column;
  flex: 0 auto;
  min-height: 0;
  display: flex;

  &[data-view-part="fill"] {
    flex: 1 1 0;
  }
}

.msui-view-blocks-stack {
  gap: var(--msui-space-2);
  flex-direction: column;
  flex: 1 0 auto;
  min-width: 0;
  display: flex;

  &[data-gap="sections"] {
    gap: var(--msui-space-1);
  }

  & .msui-view-blocks-stack {
    flex-grow: 0;
  }

  && > [data-strip] {
    padding-inline: var(--msui-inner);
  }

  & > :is(input, textarea) {
    margin-inline: var(--msui-inner);
  }
}

.msui-view-blocks-toolbar {
  align-items: center;
  gap: var(--msui-space-1);
  min-height: var(--msui-row);
  padding-inline: var(--msui-inner);
  display: flex;

  &:has( > :is(input, textarea):first-child), &:has( > button:first-child:not([data-icon-only])) {
    padding-inline-start: 0;
  }

  & > button:not([data-icon-only]) > .msui-button-icon {
    inline-size: var(--msui-icon-slot);
    justify-content: center;
  }

  &:has( > :is(input, textarea):last-child) {
    padding-inline-end: 0;
  }

  & > :is(input, textarea) {
    flex: 1;
    min-width: 0;
  }

  &:has( > textarea) {
    align-items: end;
  }
}

.msui-view-blocks-empty {
  gap: var(--msui-space-2);
  padding: var(--msui-space-2) var(--msui-inner);
  justify-items: start;
  display: grid;
}

.msui-view-blocks-emptyText {
  color: var(--msui-text-muted);
  margin: 0;
}

.msui-view-blocks-emptyAction {
  align-items: center;
  gap: var(--msui-space-1);
  display: flex;

  &:not(:has(*)) {
    display: none;
  }
}

.msui-view-blocks-error {
  --msui-icon-size: var(--msui-icon-sm);
  align-items: center;
  gap: var(--msui-space-1);
  min-height: var(--msui-row);
  padding-inline: var(--msui-inner);
  color: var(--msui-danger);
  display: flex;

  & > span {
    overflow-wrap: anywhere;
    flex: 1;
    min-width: 0;
  }

  & > :not(span, svg) {
    flex: none;
  }
}

.msui-view-blocks-note {
  align-items: center;
  gap: var(--msui-space-1);
  min-height: var(--msui-row);
  padding-inline: var(--msui-inner);
  color: var(--msui-text-muted);
  display: flex;

  & > span {
    overflow-wrap: anywhere;
    flex: 1;
    min-width: 0;
  }

  & > :not(span) {
    flex: none;
  }
}

.msui-view-blocks-footer {
  min-width: 0;
}

.msui-view-blocks-heading {
  padding: var(--msui-space-2) var(--msui-inner) 0;
  color: var(--msui-text-muted);
  font-size: var(--msui-text-xs);
  font-weight: var(--msui-weight-strong);
  line-height: var(--msui-leading-xs);
  margin: 0;
}
}
`);
