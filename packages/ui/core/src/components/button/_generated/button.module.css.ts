/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from button.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'block': 'msui-button-block',
  'button': 'msui-button-button',
  'danger': 'msui-button-danger',
  'ghost': 'msui-button-ghost',
  'icon': 'msui-button-icon',
  'iconOnly': 'msui-button-iconOnly',
  'overlay': 'msui-button-overlay',
  'primary': 'msui-button-primary',
  'small': 'msui-button-small',
  'tiny': 'msui-button-tiny',
  'toolChevron': 'msui-button-toolChevron',
  'toolLabel': 'msui-button-toolLabel',
  'toolbar': 'msui-button-toolbar',
} as const;

defineStyles('components/button/button.module.css', `@layer msui.components {
.msui-button-button {
  --msui-button-height: var(--msui-row);
  --msui-button-icon: var(--msui-icon);
  justify-content: center;
  align-items: center;
  gap: var(--msui-space-1);
  height: max(var(--msui-button-height), var(--msui-touch-target, 0px));
  padding: 0 var(--msui-space-2);
  border-radius: var(--msui-radius-md);
  background: var(--msui-control);
  --msui-button-edge: var(--msui-field-edge);
  color: var(--msui-text);
  font-size: var(--msui-text-sm);
  line-height: var(--msui-leading-sm);
  white-space: nowrap;
  transition: background var(--msui-motion-fast) var(--msui-ease),
    color var(--msui-motion-fast) var(--msui-ease);
  display: inline-flex;

  &:hover:not(:disabled, [aria-disabled="true"]), &[aria-haspopup][aria-expanded="true"] {
    background: var(--msui-control-hover);
  }

  &:active:not(:disabled, [aria-disabled="true"]), &[aria-pressed="true"], &[aria-expanded="true"]:not([aria-haspopup]) {
    background: var(--msui-control-active);
    box-shadow: inset 0 0 0 1px var(--msui-selected-edge);
  }

  &:where(:not([data-icon-only], [aria-pressed="true"])) {
    box-shadow: inset 0 0 0 1px var(--msui-button-edge);
  }

  &:disabled, &[aria-disabled="true"] {
    color: var(--msui-text-subtle);
  }

  &&[aria-busy="true"] {
    background: var(--msui-control-active);
    color: var(--msui-text-subtle);
  }

  &&[data-failed] {
    color: var(--msui-danger);
  }

  &[data-eye][aria-pressed]:not(:active) {
    box-shadow: none;
    background: none;
  }

  &[data-eye]:hover:not(:disabled, [aria-disabled="true"], :active) {
    background: var(--msui-control-hover);
  }
}

.msui-button-primary {
  background: color-mix(in oklab, var(--msui-accent), transparent 84%);
  color: var(--msui-accent-strong);
  font-weight: var(--msui-weight-strong);

  &:hover:not(:disabled, [aria-disabled="true"]), &[aria-haspopup][aria-expanded="true"] {
    background: color-mix(in oklab, var(--msui-accent), transparent 76%);
  }

  &:active:not(:disabled, [aria-disabled="true"]), &[aria-pressed="true"], &[aria-expanded="true"]:not([aria-haspopup]) {
    background: color-mix(in oklab, var(--msui-accent), transparent 70%);
    box-shadow: inset 0 0 0 1px var(--msui-selected-edge);
  }

  &&[aria-busy="true"] {
    background: color-mix(in oklab, var(--msui-accent), transparent 70%);
  }

  &:disabled {
    background: color-mix(in oklab, var(--msui-accent), transparent 92%);
    color: var(--msui-text-subtle);
  }
}

.msui-button-block {
  width: 100%;
}

.msui-button-ghost:where([data-icon-only]) {
  background: none;
}

.msui-button-danger:hover:not(:disabled, [aria-disabled="true"]) {
  background: var(--msui-danger);
  color: var(--msui-on-accent);
}

.msui-button-small {
  --msui-button-height: var(--msui-control-height);
  --msui-button-icon: var(--msui-icon-sm);
  padding: 0 var(--msui-control-inset);
}

.msui-button-tiny {
  --msui-button-height: var(--msui-control-height);
  --msui-button-icon: var(--msui-icon-sm);
  padding: 0 var(--msui-space-1);
  font-size: var(--msui-text-xs);
  line-height: var(--msui-leading-xs);
}

.msui-button-iconOnly {
  width: max(var(--msui-button-height), var(--msui-touch-target, 0px));
  flex: none;
  padding: 0;
}

.msui-button-icon {
  --msui-icon-size: var(--msui-button-icon);
  display: inline-flex;

  &[hidden] {
    display: none;
  }
}

.msui-button-overlay {
  z-index: 1;
  --msui-icon-size: var(--msui-icon-sm);
  color: #fff;
  cursor: pointer;
  background: #141418d1;
  border-radius: 50%;
  place-items: center;
  width: 18px;
  height: 18px;
  padding: 0;
  display: inline-grid;
  position: absolute;
  box-shadow: 0 0 0 1px #ffffffb3;

  &:hover {
    background: #141418f5;
  }

  &:focus-visible {
    outline: 2px solid var(--msui-focus);
    outline-offset: 1px;
  }
}

.msui-button-toolbar {
  align-items: center;
  gap: var(--msui-space-1);
  flex-wrap: wrap;
  min-width: 0;
  display: flex;
  container-type: inline-size;
}

.msui-button-toolChevron {
  display: inline-flex;
}

@container (width >= 300px) {
  .msui-button-toolbar > [data-group-start]:not(:first-child) {
    margin-inline-start: var(--msui-space-2);
  }
}

@container (width < 400px) {
  .msui-button-toolLabel[data-hideable] {
    display: none;
  }

  .msui-button-toolbar > [data-icon-tool] {
    width: max(var(--msui-control-height), var(--msui-touch-target, 0px));
    padding: 0;
  }
}

.msui-button-toolbar[data-strip] {
  grid-auto-flow: column;
  grid-auto-columns: minmax(var(--msui-strip-height), 1fr);
  padding: var(--msui-surface-pad);
  border-radius: var(--msui-radius-lg);
  background: var(--msui-surface-sunken);
  box-shadow: var(--msui-surface-edge);
  gap: 0;
  display: grid;

  & > button {
    --msui-button-height: var(--msui-strip-height);
    --msui-button-icon: var(--msui-strip-icon);
    border-radius: max(0px, calc(var(--msui-radius-lg) - var(--msui-surface-pad)));
    --msui-button-edge: transparent;
    width: auto;
    color: var(--msui-text-muted);
    background: none;
    padding: 0;

    &:hover:not(:disabled, [aria-disabled="true"]) {
      color: var(--msui-text);
    }
  }

  & .msui-button-toolLabel {
    display: none;
  }
}
}
`);
