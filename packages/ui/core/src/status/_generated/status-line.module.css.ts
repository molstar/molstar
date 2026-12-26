/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from status-line.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../styles/registry.js';

export const classes = {
  'action': 'msui-status-status-line-action',
  'actionLabel': 'msui-status-status-line-actionLabel',
  'button': 'msui-status-status-line-button',
  'detail': 'msui-status-status-line-detail',
  'drain': 'msui-status-status-line-drain',
  'fill': 'msui-status-status-line-fill',
  'gap': 'msui-status-status-line-gap',
  'main': 'msui-status-status-line-main',
  'message': 'msui-status-status-line-message',
  'open': 'msui-status-status-line-open',
  'part': 'msui-status-status-line-part',
  'parts': 'msui-status-status-line-parts',
  'phase': 'msui-status-status-line-phase',
  'pill': 'msui-status-status-line-pill',
  'pill-in': 'msui-status-status-line-pill-in',
  'pillAction': 'msui-status-status-line-pillAction',
  'progress': 'msui-status-status-line-progress',
  'ring': 'msui-status-status-line-ring',
  'spin': 'msui-status-status-line-spin',
  'status': 'msui-status-status-line-status',
  'text': 'msui-status-status-line-text',
  'timed': 'msui-status-status-line-timed',
  'words': 'msui-status-status-line-words',
} as const;

defineStyles('status/status-line.module.css', `@layer msui.components {
.msui-status-status-line-status {
  justify-content: flex-end;
  align-items: flex-start;
  gap: var(--msui-status-pad, 0px);
  min-width: 0;
  max-width: 100%;
  color: var(--msui-status-ink, var(--msui-text));
  pointer-events: none;
  flex-direction: column;
  display: flex;
}

:where(.msui-status-status-line-status) > * {
  pointer-events: auto;
}

.msui-status-status-line-pill {
  --msui-icon-size: var(--msui-icon);
  align-items: center;
  gap: var(--msui-space-1);
  max-width: 100%;
  min-height: var(--msui-row);
  padding: var(--msui-status-pad, 0px);
  border-radius: var(--msui-radius-lg);
  background: var(--msui-status-surface, none);
  box-shadow: var(--msui-status-float, none);
  font-size: var(--msui-text-sm);
  line-height: var(--msui-leading-sm);
  white-space: nowrap;
  text-shadow: 0 0 2px var(--msui-status-halo, var(--msui-bg)),
    0 0 6px var(--msui-status-halo, var(--msui-bg));
  animation: msui-status-status-line-pill-in var(--msui-enter);
  display: inline-flex;
  position: relative;

  &[data-kind="error"] {
    color: var(--msui-danger);
  }

  &[data-kind="warning"] {
    color: var(--msui-warning);
  }

  &[data-kind="success"] {
    color: var(--msui-success);
  }

  &[data-task] {
    width: calc(72 * var(--msui-unit));
    align-items: flex-end;
    animation: none;

    & > .msui-status-status-line-main {
      height: auto;
      padding-block: calc((var(--msui-row) - 1lh) / 2);
      flex: 1 1 0;
      grid-template-columns: auto minmax(0, 1fr);
      display: grid;
    }
  }
}

.msui-status-status-line-status > .msui-status-status-line-pill[data-kind]:has( > .msui-status-status-line-button) {
  min-width: min(100%, calc(72 * var(--msui-unit)));

  & > .msui-status-status-line-main {
    flex: auto;
  }
}

.msui-status-status-line-status:has( > .msui-status-status-line-pill[data-kind] > .msui-status-status-line-button):before {
  width: calc(72 * var(--msui-unit));
  max-width: 100%;
  height: 0;
  content: "";
  margin-block-end: calc(-1 * var(--msui-status-pad, 0px));
}

.msui-status-status-line-gap {
  font-size: var(--msui-text-sm);
  line-height: var(--msui-leading-sm);
  min-height: calc(var(--msui-row) + 1lh + 2 * var(--msui-status-pad, 0px));
  visibility: hidden;
  flex: none;
}

@keyframes msui-status-status-line-pill-in {
  from {
    opacity: 0;
    transform: translateY(var(--msui-rise));
  }
}

.msui-status-status-line-main {
  align-items: center;
  gap: var(--msui-space-1);
  min-width: 0;
  height: var(--msui-row);
  padding: 0 var(--msui-space-1);
  border-radius: var(--msui-radius-md);
  color: inherit;
  font: inherit;
  text-align: start;
  background: none;
  border: 0;
  display: inline-flex;

  &:is(button) {
    cursor: pointer;
  }

  &[data-press] {
    isolation: isolate;
    cursor: pointer;
    position: relative;
  }

  &:is(button, [data-press]):hover :is(.msui-status-status-line-text, .msui-status-status-line-message) {
    text-underline-offset: 3px;
    text-decoration: underline;
  }

  &:focus-visible {
    outline: 2px solid var(--msui-focus);
    outline-offset: -2px;
  }
}

.msui-status-status-line-text {
  min-width: 0;
}

.msui-status-status-line-phase {
  align-items: center;
  gap: var(--msui-space-1);
  grid-column: 2;
  min-width: 0;
  min-height: 1lh;
  display: flex;
}

.msui-status-status-line-open {
  z-index: -1;
  border-radius: inherit;
  cursor: inherit;
  background: none;
  border: 0;
  padding: 0;
  position: absolute;
  inset: 0;

  &:focus-visible {
    outline: 2px solid var(--msui-focus);
    outline-offset: -2px;
  }
}

.msui-status-status-line-message {
  overflow-wrap: anywhere;
  white-space: normal;
  -webkit-line-clamp: var(--msui-status-lines, none);
  -webkit-box-orient: vertical;
  min-width: min(8ch, 100%);
  display: -webkit-box;
  overflow: hidden;
}

.msui-status-status-line-main:has( > .msui-status-status-line-message) {
  height: auto;
  min-height: var(--msui-row);
  padding-block: calc((var(--msui-row) - 1lh) / 2);
  align-items: flex-start;

  & > :first-child:not(.msui-status-status-line-message) {
    margin-block: calc((1lh - var(--msui-icon)) / 2);
  }
}

.msui-status-status-line-pill:has( > .msui-status-status-line-main > .msui-status-status-line-message) {
  align-items: flex-end;

  & > :is(.msui-status-status-line-timed, .msui-status-status-line-pillAction) {
    margin-block-end: calc((var(--msui-row) - max(var(--msui-control-height), var(--msui-touch-target, 0px))) / 2);
  }
}

.msui-status-status-line-detail {
  color: var(--msui-status-muted, var(--msui-text-muted));
  margin-inline-start: var(--msui-space-1);
}

.msui-status-status-line-words {
  min-width: 0;
  color: var(--msui-status-muted, var(--msui-text-muted));
  flex: 0 auto;
}

.msui-status-status-line-parts {
  gap: var(--msui-space-2);
  min-width: 0;
  color: var(--msui-status-muted, var(--msui-text-muted));
  white-space: nowrap;
  flex: 0 auto;
  display: flex;
  overflow: hidden;
}

.msui-status-status-line-part {
  flex: 0 auto;
  min-width: 0;
}

.msui-status-status-line-action {
  height: var(--msui-row);
  padding: 0 var(--msui-space-2);
  border-radius: var(--msui-radius-md);
  color: inherit;
  font: inherit;
  font-weight: var(--msui-weight-strong);
  cursor: pointer;
  background: none;
  border: 0;
  flex: none;

  &:hover {
    background: var(--msui-control-hover);
  }

  &:focus-visible {
    outline: 2px solid var(--msui-focus);
    outline-offset: -2px;
  }
}

.msui-status-status-line-pillAction {
  flex: none;
}

.msui-status-status-line-pill[data-compact] .msui-status-status-line-pillAction[data-has-icon] {
  width: var(--msui-row);
  padding: 0;

  & .msui-status-status-line-actionLabel {
    display: none;
  }
}

.msui-status-status-line-actionLabel {
  white-space: nowrap;
}

.msui-status-status-line-button {
  --msui-icon-size: var(--msui-icon-sm);
  width: var(--msui-row);
  height: var(--msui-row);
  border-radius: var(--msui-radius-md);
  color: inherit;
  opacity: .8;
  cursor: pointer;
  background: none;
  border: 0;
  flex: none;
  place-items: center;
  padding: 0;
  display: grid;
  position: relative;

  &:hover {
    background: var(--msui-control-hover);
    opacity: 1;
  }

  &:focus-visible {
    outline: 2px solid var(--msui-focus);
    outline-offset: -2px;
  }

  &[hidden] {
    display: none;
  }

  &[aria-disabled="true"] {
    opacity: .4;
    cursor: default;
  }
}

.msui-status-status-line-timed {
  flex: none;
  display: inline-flex;
  position: relative;
}

.msui-status-status-line-ring {
  pointer-events: none;
  width: 100%;
  height: 100%;
  position: absolute;
  inset: 0;
  overflow: visible;

  & rect {
    fill: none;
    stroke: currentColor;
    stroke-width: 1.5px;
    stroke-dasharray: 100;
    stroke-linecap: round;
    opacity: .45;
    width: calc(100% - 1.5px);
    height: calc(100% - 1.5px);
    animation: msui-status-status-line-drain var(--msui-countdown, 3s) linear forwards;
  }

  .msui-status-status-line-pill[data-held] & rect {
    animation-play-state: paused;
  }
}

@keyframes msui-status-status-line-drain {
  from {
    stroke-dashoffset: 0;
  }

  to {
    stroke-dashoffset: 100px;
  }
}

.msui-status-status-line-progress {
  width: calc(12 * var(--msui-unit));
  height: var(--msui-unit);
  border-radius: var(--msui-radius-sm);
  background: var(--msui-line-strong);
  flex: none;
  margin-inline-start: auto;
  display: block;
  overflow: hidden;

  &[hidden] {
    display: none;
  }
}

.msui-status-status-line-fill {
  background: var(--msui-accent);
  height: 100%;
  display: block;
}

.msui-status-status-line-spin {
  animation: 1s linear infinite msui-status-status-line-spin;
}

@keyframes msui-status-status-line-spin {
  to {
    transform: rotate(360deg);
  }
}

@media (prefers-reduced-motion: reduce) {
  .msui-status-status-line-ring rect, .msui-status-status-line-spin {
    animation: none;
  }
}
}
`);
