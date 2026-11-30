/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from expandable.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'body': 'msui-expandable-body',
  'chevron': 'msui-expandable-chevron',
  'expandable': 'msui-expandable-expandable',
  'head': 'msui-expandable-head',
  'header': 'msui-expandable-header',
  'list': 'msui-expandable-list',
  'title': 'msui-expandable-title',
  'trailing': 'msui-expandable-trailing',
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

.msui-expandable-title {
  white-space: nowrap;
  min-width: 0;
  mask-image: linear-gradient(to right, #000 calc(100% - var(--msui-fade)), transparent);
  flex: auto;
  animation-name: msui-fade-overflow;
  animation-fill-mode: both;
  animation-timeline: scroll(self inline);
  overflow: hidden;
}

.msui-expandable-expandable[data-dragging] {
  outline: 1px dashed var(--msui-line-strong);
  outline-offset: -1px;
}

[data-title-fixed] .msui-expandable-title {
  flex: none;
  animation: none;
  mask-image: none;
}

[data-title-fixed] .msui-expandable-trailing {
  text-align: end;
  text-overflow: ellipsis;
  white-space: nowrap;
  min-width: 0;
  flex: 1 1 0;
  margin-inline-start: var(--msui-space-2);
  overflow: hidden;
}

.msui-expandable-trailing {
  text-overflow: ellipsis;
  white-space: nowrap;
  min-width: 0;
  color: var(--msui-text-muted);
  font-size: var(--msui-text-sm);
  font-weight: var(--msui-weight-regular);
  line-height: var(--msui-leading-sm);
  flex: 0 1000 auto;
  overflow: hidden;
}

.msui-expandable-chevron {
  color: var(--msui-text-subtle);
  transition: transform var(--msui-motion-fast) var(--msui-ease);
  flex: none;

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

  & > [data-strip] {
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

  & .msui-expandable-title {
    flex: 0 auto;
  }

  & .msui-expandable-chevron {
    order: 1;
  }

  & .msui-expandable-trailing {
    color: var(--msui-text-subtle);
    order: 2;
  }

  & .msui-expandable-body {
    padding-block: 0 var(--msui-space-1);
    padding-inline-start: var(--msui-form-indent);

    & > :where(.msui-params-params-form-form, .msui-params-params-form-group), & > :where(div:not([class])) > .msui-params-params-form-form {
      --msui-params-level: 1;
      --msui-params-label-cap: max(min(var(--msui-label), 40cqi), calc(3 * var(--msui-form-indent)));
      margin-inline-start: calc(-1 * var(--msui-form-indent));
    }

    & > :where(.msui-params-params-form-group) > * {
      --msui-params-level: 1;
    }
  }
}

@container (width < 220px) {
  .msui-expandable-expandable[data-variant="concise"] > .msui-expandable-body :where(.msui-params-params-form-control) {
    margin-inline-start: var(--msui-form-indent);
  }
}
}
`);
