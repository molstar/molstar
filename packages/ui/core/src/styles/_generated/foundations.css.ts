/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from foundations.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../registry.js';

defineStyles('styles/foundations.css', `@property --msui-motion-fast {
  syntax: "<time>";
  inherits: true;
  initial-value: .1s;
}

@property --msui-motion-base {
  syntax: "<time>";
  inherits: true;
  initial-value: .2s;
}

@property --msui-motion-slow {
  syntax: "<time>";
  inherits: true;
  initial-value: .36s;
}

@layer msui.foundations {
  :root, :host, [data-msui-theme="auto"], [data-msui-theme="light"] {
    --msui-bg: #f1efea;
    --msui-fg: #2d271e;
    --msui-accent: #8f4c06;
    --msui-danger: #b8101f;
    --msui-success: #12703a;
    --msui-warning: #7a5806;
    --msui-info: #5b3a72;
    --msui-on-accent: #fff;
    --msui-shade: #000;
    --msui-step-1: 3%;
    --msui-step-2: 6%;
    --msui-step-3: 9%;
    --msui-step-4: 13%;
    --msui-step-lit: 7%;
    --msui-mix-muted: 24%;
    --msui-mix-subtle: 27%;
    --msui-well-mix: 8%;
  }

  [data-msui-theme="auto"], [data-msui-theme="light"] {
    color-scheme: light;
  }

  [data-msui-theme="dark"] {
    color-scheme: dark;
    --msui-bg: #121419;
    --msui-fg: #cfd6e1;
    --msui-accent: #5aa6f8;
    --msui-danger: #fb4a5c;
    --msui-success: #25c768;
    --msui-warning: #f2c43c;
    --msui-info: #b590c9;
    --msui-on-accent: #121419;
    --msui-shade: #fff;
    --msui-step-1: 4%;
    --msui-step-2: 9%;
    --msui-step-3: 14%;
    --msui-step-4: 19%;
    --msui-step-lit: 11%;
    --msui-mix-muted: 23%;
    --msui-mix-subtle: 29%;
    --msui-well-mix: 14%;
  }

  [data-msui-theme="blue"] {
    color-scheme: dark;
    --msui-bg: #2c3d4f;
    --msui-fg: #edf1f3;
    --msui-accent: #7cb9e6;
    --msui-danger: #ff9a8e;
    --msui-success: #3fd987;
    --msui-warning: #f6cf52;
    --msui-info: #c8aad6;
    --msui-on-accent: #15212d;
    --msui-shade: #fff;
    --msui-step-1: 4%;
    --msui-step-2: 9%;
    --msui-step-3: 14%;
    --msui-step-4: 19%;
    --msui-step-lit: 11%;
    --msui-mix-muted: 13%;
    --msui-mix-subtle: 20%;
    --msui-well-mix: 14%;
  }

  [data-msui-theme="contrast"] {
    color-scheme: dark;
    --msui-bg: #000;
    --msui-fg: #fff;
    --msui-accent: #ffd60a;
    --msui-danger: #ff6b6b;
    --msui-success: #3ddc84;
    --msui-warning: #ffd60a;
    --msui-info: #d0a8ff;
    --msui-on-accent: #000;
    --msui-shade: #fff;
    --msui-step-1: 8%;
    --msui-step-2: 16%;
    --msui-step-3: 24%;
    --msui-step-4: 32%;
    --msui-step-lit: 18%;
    --msui-mix-muted: 12%;
    --msui-mix-subtle: 22%;
    --msui-well-mix: 20%;
  }

  @media (prefers-color-scheme: dark) {
    [data-msui-theme="auto"] {
      color-scheme: dark;
      --msui-bg: #121419;
      --msui-fg: #cfd6e1;
      --msui-accent: #5aa6f8;
      --msui-danger: #fb4a5c;
      --msui-success: #25c768;
      --msui-warning: #f2c43c;
      --msui-info: #b590c9;
      --msui-on-accent: #121419;
      --msui-shade: #fff;
      --msui-step-1: 4%;
      --msui-step-2: 9%;
      --msui-step-3: 14%;
      --msui-step-4: 19%;
      --msui-step-lit: 11%;
      --msui-mix-muted: 23%;
      --msui-mix-subtle: 29%;
      --msui-well-mix: 14%;
    }
  }

  :root, :host, [data-msui-theme] {
    --msui-surface-sunken: var(--msui-bg);
    --msui-surface: color-mix(in oklab, var(--msui-bg), var(--msui-shade) var(--msui-step-1));
    --msui-surface-raised: color-mix(in oklab, var(--msui-bg), var(--msui-shade) var(--msui-step-2));
    --msui-surface-well: color-mix(in srgb, var(--msui-text) var(--msui-well-mix), var(--msui-bg));
    --msui-control: var(--msui-surface-raised);
    --msui-control-hover: color-mix(in oklab, var(--msui-bg), var(--msui-shade) var(--msui-step-3));
    --msui-control-active: color-mix(in oklab, var(--msui-bg), var(--msui-shade) var(--msui-step-4));
    --msui-control-lit: color-mix(in oklab, var(--msui-bg), var(--msui-shade) var(--msui-step-lit));
    --msui-text: var(--msui-fg);
    --msui-text-muted: color-mix(in oklab, var(--msui-fg), var(--msui-bg) var(--msui-mix-muted));
    --msui-text-subtle: color-mix(in oklab, var(--msui-fg), var(--msui-bg) var(--msui-mix-subtle));
    --msui-line: color-mix(in oklab, var(--msui-bg), var(--msui-shade) 14%);
    --msui-line-strong: color-mix(in oklab, var(--msui-bg), var(--msui-shade) 28%);
    --msui-accent-muted: color-mix(in oklab, var(--msui-accent), var(--msui-bg) 80%);
    --msui-accent-strong: color-mix(in oklab, var(--msui-accent), var(--msui-shade) 12%);
    --msui-focus: var(--msui-accent);
    --msui-picked-ring: 2px solid var(--msui-focus);
    --msui-picked-offset: 2px;
    --msui-scrim: #00000059;
    --msui-field-edge: transparent;
    --msui-selected-edge: transparent;
    --msui-edge: 0 0 0 1px var(--msui-line);
    --msui-surface-edge: none;
    --msui-shadow-float: 0 2px 8px #00000029;
    --msui-shadow-overlay: 0 8px 28px #00000042;
    --msui-float: inset 0 0 0 1px var(--msui-line), var(--msui-shadow-float);
    --msui-overlay: inset 0 0 0 1px var(--msui-line), var(--msui-shadow-overlay);
  }

  :root, :host, [data-msui-theme]:not([data-msui-theme] *) {
    --msui-font-sans: "Helvetica Neue", "Segoe UI", Helvetica, "Source Sans Pro", Arial, sans-serif;
    --msui-font-mono: ui-monospace, "SF Mono", Menlo, Consolas, "Liberation Mono", monospace;
    --msui-text-xs: 11px;
    --msui-leading-xs: 16px;
    --msui-text-sm: 12px;
    --msui-leading-sm: 16px;
    --msui-text-md: 14px;
    --msui-leading-md: 20px;
    --msui-text-lg: 16px;
    --msui-leading-lg: 24px;
    --msui-text-xl: 20px;
    --msui-leading-xl: 28px;
    --msui-weight-regular: 400;
    --msui-weight-strong: 600;
    --msui-weight-title: 500;
    --msui-unit: 4px;
    --msui-space-1: calc(1 * var(--msui-unit));
    --msui-space-2: calc(2 * var(--msui-unit));
    --msui-space-3: calc(3 * var(--msui-unit));
    --msui-space-4: calc(4 * var(--msui-unit));
    --msui-space-5: calc(6 * var(--msui-unit));
    --msui-space-6: calc(8 * var(--msui-unit));
    --msui-row: calc(6 * var(--msui-unit));
    --msui-control-height: calc(var(--msui-row) - var(--msui-unit));
    --msui-header: calc(8 * var(--msui-unit));
    --msui-icon-sm: calc(3 * var(--msui-unit));
    --msui-icon: calc(4 * var(--msui-unit));
    --msui-icon-lg: calc(5 * var(--msui-unit));
    --msui-strip-height: var(--msui-header);
    --msui-strip-icon: var(--msui-icon-lg);
    --msui-inset: var(--msui-space-3);
    --msui-surface-pad: var(--msui-space-1);
    --msui-inner: calc(var(--msui-inset) - var(--msui-surface-pad));
    --msui-icon-slot: var(--msui-icon);
    --msui-icon-gap: var(--msui-space-1);
    --msui-indent: calc(var(--msui-icon-slot) + var(--msui-icon-gap));
    --msui-form-indent: var(--msui-space-3);
    --msui-tree-indent: var(--msui-space-3);
    --msui-control-inset: var(--msui-space-2);
    --msui-label: calc(28 * var(--msui-unit));
    --msui-corner-shape: round;
    --msui-radius-sm: 2px;
    --msui-radius-lg: 8px;
    --msui-radius-md: max(0px, calc(var(--msui-radius-lg) - var(--msui-surface-pad)));
    --msui-z-overlay: 10;
    --msui-z-dialog: 20;
    --msui-z-tooltip: 40;
    --msui-motion-fast: .1s;
    --msui-motion-base: .2s;
    --msui-motion-slow: .36s;
    --msui-ease: cubic-bezier(.2, 0, 0, 1);
    --msui-ease-in-out: cubic-bezier(.4, 0, .2, 1);
    --msui-ease-in: cubic-bezier(.4, 0, 1, 1);
    --msui-enter: var(--msui-motion-base) var(--msui-ease);
    --msui-exit: var(--msui-motion-fast) var(--msui-ease-in);
    --msui-rise: var(--msui-space-1);
  }

  @supports (corner-shape: squircle) {
    :root, :host, [data-msui-theme]:not([data-msui-theme] *) {
      --msui-corner-shape: squircle;
      --msui-radius-sm: 3px;
      --msui-radius-lg: 12px;
    }
  }

  [data-msui-theme="contrast"] {
    --msui-line: color-mix(in oklab, var(--msui-bg), var(--msui-shade) 45%);
    --msui-line-strong: color-mix(in oklab, var(--msui-bg), var(--msui-shade) 70%);
    --msui-surface-edge: inset 0 0 0 1px var(--msui-line-strong);
    --msui-field-edge: var(--msui-line-strong);
    --msui-selected-edge: var(--msui-accent);
  }

  @media (prefers-contrast: more) {
    [data-msui-theme] {
      --msui-text-muted: color-mix(in oklab, var(--msui-fg), var(--msui-bg) calc(.6 * var(--msui-mix-muted)));
      --msui-text-subtle: color-mix(in oklab, var(--msui-fg), var(--msui-bg) calc(.6 * var(--msui-mix-subtle)));
      --msui-line: color-mix(in oklab, var(--msui-bg), var(--msui-shade) 40%);
      --msui-line-strong: color-mix(in oklab, var(--msui-bg), var(--msui-shade) 60%);
      --msui-surface-edge: inset 0 0 0 1px var(--msui-line-strong);
      --msui-field-edge: var(--msui-line-strong);
      --msui-selected-edge: var(--msui-accent);
    }
  }

  @media (prefers-reduced-motion: reduce) {
    :root, :host, [data-msui-theme] {
      --msui-motion-fast: 0s;
      --msui-motion-base: 0s;
      --msui-motion-slow: 0s;
    }
  }
}

@layer msui.primitives {
  .msui-surface {
    padding: var(--msui-space-1) var(--msui-surface-pad);
    border-radius: var(--msui-radius-lg);
    background: var(--msui-surface);
    box-shadow: var(--msui-surface-edge);
    color: var(--msui-text);
    font: var(--msui-text-sm) / var(--msui-leading-sm) var(--msui-font-sans);
    align-content: start;
    display: grid;
  }

  .msui-header {
    align-items: center;
    gap: var(--msui-icon-gap);
    --msui-icon-size: var(--msui-icon);
    height: var(--msui-header);
    padding-inline: var(--msui-inner);
    font-weight: var(--msui-weight-title);
    display: flex;
  }

  .msui-row {
    grid-template-columns: var(--msui-icon-slot) minmax(0, 1fr) auto;
    column-gap: var(--msui-icon-gap);
    height: var(--msui-row);
    border-radius: var(--msui-radius-md);
    align-items: center;
    padding-inline-start: calc(var(--msui-inner) + var(--msui-level, 0) * var(--msui-tree-indent));
    padding-inline-end: var(--msui-inner);
    display: grid;
  }

  .msui-reorder > [data-dragging] {
    opacity: .5;
  }

  .msui-reorder > [data-drop] {
    position: relative;
  }

  .msui-reorder > [data-drop]:after {
    content: "";
    inset-inline: var(--msui-inner);
    background: var(--msui-accent);
    pointer-events: none;
    border-radius: 1px;
    height: 2px;
    position: absolute;
  }

  .msui-reorder > [data-drop="before"]:after {
    top: -1px;
  }

  .msui-reorder > [data-drop="after"]:after {
    bottom: -1px;
  }

  .msui-reorder-x > [data-drop]:after {
    width: 2px;
    height: auto;
    inset-block: 0;
    inset-inline: auto;
  }

  .msui-reorder-x > [data-drop="before"]:after {
    left: calc(-1px - var(--msui-reorder-gap, 0px) / 2);
  }

  .msui-reorder-x > [data-drop="before"]:first-child:after {
    left: 0;
  }

  .msui-reorder-x > [data-drop="after"]:after {
    right: 0;
  }

  @media (hover: none) {
    .msui-reorder > * {
      -webkit-touch-callout: none;
      user-select: none;
    }
  }

  [data-paint] {
    outline: 2px solid var(--msui-accent);
    outline-offset: -2px;
  }

  [data-paint="off"] > * {
    opacity: .4;
  }

  .msui-reorder > * [data-grip] {
    opacity: 0;
    transition: opacity var(--msui-motion-fast) var(--msui-ease);
  }

  .msui-reorder > :is(:hover, :focus-within, [data-dragging]) [data-grip], .msui-reorder [data-grip]:focus-visible {
    opacity: 1;
  }

  @media (hover: none) {
    .msui-reorder > * [data-grip] {
      opacity: 1;
    }
  }

  .msui-row-plain {
    grid-template-columns: minmax(0, 1fr) auto;
  }

  .msui-slot {
    --msui-icon-size: var(--msui-icon);
    width: var(--msui-icon-slot);
    height: var(--msui-icon);
    color: var(--msui-text-muted);
    justify-content: center;
    align-items: center;
    display: inline-flex;
  }

  .msui-muted {
    color: var(--msui-text-muted);
  }

  .msui-block {
    padding-inline: var(--msui-inner);
  }

  .msui-form {
    grid-template-columns: var(--msui-label) minmax(0, 1fr);
    column-gap: var(--msui-space-3);
    grid-auto-rows: minmax(var(--msui-row), auto);
    padding-inline: var(--msui-inner);
    align-items: center;
    display: grid;
  }

  .msui-label {
    color: var(--msui-text-muted);
  }

  .msui-value {
    padding-inline-start: var(--msui-control-inset);
  }

  .msui-control {
    height: var(--msui-control-height);
    padding-inline: var(--msui-control-inset);
    border-radius: var(--msui-radius-md);
    background: var(--msui-control);
    color: var(--msui-text);
    font: inherit;
    border: 0;
    align-items: center;
    display: flex;
  }

  .msui-num {
    font-variant-numeric: tabular-nums;
    text-align: end;
  }
}
`);
