/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from expandable.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'after': 'msui-expandable-after',
  'body': 'msui-expandable-body',
  'chevron': 'msui-expandable-chevron',
  'expandable': 'msui-expandable-expandable',
  'head': 'msui-expandable-head',
  'header': 'msui-expandable-header',
  'list': 'msui-expandable-list',
  'trailing': 'msui-expandable-trailing',
  'words': 'msui-expandable-words',
} as const;

defineStyles('components/expandable/expandable.module.css', `@layer msui.components {
.msui-expandable-list {
  gap: var(--msui-space-1);
  min-width: 0;
  display: grid;
}

.msui-expandable-expandable {
  border-radius: var(--msui-radius-md);
  min-width: 0;
  display: grid;

  &[data-variant="well"][data-open] {
    background: var(--msui-surface-sunken);
  }
}

.msui-expandable-head {
  display: contents;
}

.msui-expandable-header {
  --msui-icon-size: var(--msui-icon-sm);
  align-items: center;
  gap: var(--msui-space-2);
  width: 100%;
  min-width: 0;
  height: var(--msui-header);
  padding-inline: var(--msui-inner) calc(var(--msui-inner) + var(--msui-space-1));
  border-radius: var(--msui-radius-md);
  color: var(--msui-text);
  font-size: var(--msui-text-sm);
  font-weight: var(--msui-weight-strong);
  line-height: var(--msui-leading-sm);
  text-align: start;
  transition: background-color var(--msui-motion-fast) var(--msui-ease);
  display: flex;

  &:hover {
    background: var(--msui-control-hover);
  }

  [data-open] > .msui-expandable-head > & {
    border-end-end-radius: 0;
    border-end-start-radius: 0;
  }
}

.msui-expandable-words {
  column-gap: var(--msui-space-2);
  flex: auto;
}

.msui-expandable-after {
  flex: 1 1000 auto;
  column-gap: 0;

  &:before {
    content: "";
  }
}

.msui-expandable-expandable[data-dragging] {
  outline: 1px dashed var(--msui-line-strong);
  outline-offset: -1px;
}

[data-title-fixed] .msui-expandable-trailing {
  margin-inline-start: var(--msui-space-2);
}

.msui-expandable-trailing {
  text-align: end;
  color: var(--msui-text-muted);
  font-size: var(--msui-text-sm);
  font-weight: var(--msui-weight-regular);
  line-height: var(--msui-leading-sm);
  flex: auto;
}

.msui-expandable-chevron {
  color: var(--msui-text-subtle);
  transition: transform var(--msui-motion-fast) var(--msui-ease);
  flex: none;
  margin-inline-start: auto;

  [aria-expanded="false"] > & {
    transform: rotate(-90deg);
  }

  [dir="rtl"] [aria-expanded="false"] > & {
    transform: rotate(90deg);
  }
}

.msui-expandable-body {
  min-width: 0;
  padding-block: var(--msui-space-1) var(--msui-space-2);

  &[hidden] {
    display: none;
  }

  && > [data-strip] {
    padding-inline: var(--msui-inner);
  }

  & > :is(input, textarea) {
    margin-inline: var(--msui-inner);
  }

  &[data-footer] {
    padding-block-end: var(--msui-space-1);

    & > :last-child {
      margin-block-start: var(--msui-space-2);
    }
  }
}

.msui-expandable-expandable[data-variant="flat"] {
  & .msui-expandable-header {
    height: var(--msui-row);
    font-size: var(--msui-text-sm);
    line-height: var(--msui-leading-sm);

    &:hover {
      color: var(--msui-accent);
      background: none;
    }
  }

  & .msui-expandable-body {
    padding-block: 0 var(--msui-space-2);
  }
}

.msui-expandable-expandable[data-variant="concise"] {
  & .msui-expandable-header {
    gap: var(--msui-space-1);
    height: var(--msui-row);
    color: var(--msui-text-muted);
    font-weight: var(--msui-weight-regular);

    &:hover {
      color: var(--msui-text);
      background: none;
    }
  }

  & .msui-expandable-chevron {
    margin-inline-start: 0;
  }

  & .msui-expandable-trailing {
    text-align: start;
    color: var(--msui-text-subtle);
  }

  & .msui-expandable-body {
    padding-block: 0 var(--msui-space-1);
    padding-inline-start: var(--msui-form-indent);

    & > :where(.msui-field-form, .msui-field-group), & > :where(div:not([class])) > :where(.msui-field-form) {
      --msui-form-level: 1;
      --msui-form-label-cap: max(min(var(--msui-label), 40cqi), calc(3 * var(--msui-form-indent)));
      margin-inline-start: calc(-1 * var(--msui-form-indent));
    }

    & > :where(.msui-field-group) > * {
      --msui-form-level: 1;
    }
  }
}
}
`);
