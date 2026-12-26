/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from field.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'control': 'msui-field-control',
  'fact': 'msui-field-fact',
  'facts': 'msui-field-facts',
  'field': 'msui-field-field',
  'fieldError': 'msui-field-fieldError',
  'fieldNote': 'msui-field-fieldNote',
  'fields': 'msui-field-fields',
  'form': 'msui-field-form',
  'group': 'msui-field-group',
  'input': 'msui-field-input',
  'interval': 'msui-field-interval',
  'intervalTrack': 'msui-field-intervalTrack',
  'intervalValue': 'msui-field-intervalValue',
  'knob': 'msui-field-knob',
  'label': 'msui-field-label',
  'note-in': 'msui-field-note-in',
  'number': 'msui-field-number',
  'numberWithUnit': 'msui-field-numberWithUnit',
  'numeric': 'msui-field-numeric',
  'pair': 'msui-field-pair',
  'part': 'msui-field-part',
  'range': 'msui-field-range',
  'row': 'msui-field-row',
  'rowEnd': 'msui-field-rowEnd',
  'slider': 'msui-field-slider',
  'textarea': 'msui-field-textarea',
  'unit': 'msui-field-unit',
} as const;

defineStyles('components/field/field.module.css', `@layer msui.components {
:where(.msui-field-form) {
  --msui-form-level: 0;
}

.msui-field-form {
  column-gap: var(--msui-space-3);
  padding-inline: var(--msui-inner);
  font-size: var(--msui-text-sm);
  line-height: var(--msui-leading-sm);
  grid-template-columns: fit-content(50%) minmax(0, 1fr);
  display: grid;
  container-type: inline-size;
}

.msui-field-group {
  column-gap: var(--msui-space-3);
  row-gap: var(--msui-space-1);
  grid-template-columns: fit-content(50%) minmax(0, 1fr);
  min-width: 0;
  display: grid;
  container-type: inline-size;

  & > .msui-field-form, & > .msui-field-part > .msui-field-form {
    grid-template-columns: subgrid;
    container-type: normal;
  }

  & > .msui-field-row, & > .msui-field-part > .msui-field-row {
    padding-inline: var(--msui-inner);
  }

  &[data-values="end"] > .msui-field-row > .msui-field-control {
    justify-content: flex-end;
  }

  & > .msui-field-part {
    grid-template-columns: subgrid;
    row-gap: var(--msui-space-1);
    min-width: 0;
    display: grid;

    &[hidden] {
      display: none;
    }

    & > * {
      grid-column: 1 / -1;
    }
  }
}

.msui-field-field, .msui-field-fields, .msui-field-row {
  grid-template-columns: subgrid;
  grid-column: 1 / -1;
  min-width: 0;
  display: grid;

  &[hidden] {
    display: none;
  }
}

:where(.msui-field-form, .msui-field-field, .msui-field-fields, .msui-field-group) > * {
  grid-column: 1 / -1;
}

.msui-field-row {
  min-height: var(--msui-row);
  align-items: center;
}

.msui-field-row > .msui-field-label {
  grid-column: 1;
}

.msui-field-row > .msui-field-control {
  grid-column: 2;
}

:where(.msui-field-facts) {
  margin: 0;
}

.msui-field-facts {
  font-size: var(--msui-text-sm);
  line-height: var(--msui-leading-sm);
  row-gap: 0;
}

.msui-field-row > .msui-field-fact {
  grid-column: 2;
  min-width: 0;
  margin: 0;
}

.msui-field-label {
  min-width: min(var(--msui-label), 40cqi);
  max-width: var(--msui-form-label-cap, none);
  padding-block: var(--msui-space-1);
  color: var(--msui-text-muted);
  white-space: nowrap;
  align-items: center;
  padding-inline-start: calc(var(--msui-form-level, 0) * var(--msui-form-indent));
  display: flex;
}

.msui-field-control {
  align-items: center;
  gap: var(--msui-space-1);
  min-width: 0;
  min-height: var(--msui-row);
  display: flex;
}

.msui-field-rowEnd {
  align-items: center;
  gap: var(--msui-space-1);
  flex: none;
  margin-inline-start: auto;
  display: inline-flex;
}

.msui-field-input, .msui-field-number, .msui-field-textarea {
  width: 100%;
  min-width: 0;
  height: var(--msui-control-height);
  padding: 0 var(--msui-control-inset);
  border-radius: var(--msui-radius-md);
  background: var(--msui-control);
  box-shadow: inset 0 0 0 1px var(--msui-field-edge);
  color: var(--msui-text);
  font: inherit;
  border: 0;
  margin: 0;

  &:hover {
    background: var(--msui-control-hover);
  }

  &:focus-visible {
    outline: 2px solid var(--msui-focus);
    outline-offset: -2px;
  }

  &::placeholder {
    color: var(--msui-text-subtle);
  }
}

.msui-field-number, .msui-field-numeric {
  font-variant-numeric: tabular-nums;
}

.msui-field-number {
  text-align: end;
}

.msui-field-textarea {
  height: auto;
  min-height: calc(6 * var(--msui-leading-sm) + 2 * var(--msui-space-1));
  padding-block: var(--msui-space-1);
  resize: vertical;
  display: block;
}

:where(.msui-field-slider) {
  width: 100%;
}

.msui-field-slider {
  align-items: center;
  gap: var(--msui-space-2);
  grid-template-columns: minmax(0, 1fr) 48px;
  display: grid;
  container-type: inline-size;

  &[data-unit] {
    column-gap: var(--msui-space-1);
    grid-template-columns: minmax(0, 1fr) 48px auto;
  }

  &[data-plain] {
    grid-template-columns: minmax(0, 1fr);

    & > .msui-field-range {
      width: 100%;
      margin: 0;
    }
  }
}

@container (width < 100px) {
  .msui-field-slider:not([data-plain]) > .msui-field-range {
    display: none;
  }

  .msui-field-slider > .msui-field-number {
    grid-column: 1 / 3;
  }

  .msui-field-slider > .msui-field-unit {
    grid-column: 3;
  }
}

.msui-field-unit {
  min-width: var(--msui-space-3);
  color: var(--msui-text-muted);
  white-space: nowrap;
  flex: none;
}

.msui-field-numberWithUnit {
  align-items: center;
  gap: var(--msui-space-1);
  width: 100%;
  min-width: 0;
  display: flex;
}

.msui-field-range {
  --msui-range-fill: color-mix(in oklab, var(--msui-text-muted), transparent 45%);
  width: calc(100% - var(--msui-control-inset));
  height: var(--msui-control-height);
  margin: 0 0 0 var(--msui-control-inset);
  -webkit-appearance: none;
  appearance: none;
  cursor: pointer;
  background: none;

  &::-webkit-slider-runnable-track {
    border-radius: var(--msui-radius-sm);
    background: linear-gradient(to right,
      var(--msui-range-fill) var(--msui-range-progress, 0%),
      var(--msui-control-active) var(--msui-range-progress, 0%));
    height: 4px;
  }

  &::-webkit-slider-thumb {
    background: var(--msui-text-muted);
    -webkit-appearance: none;
    appearance: none;
    width: 12px;
    height: 12px;
    transition: transform var(--msui-motion-fast) var(--msui-ease);
    border-radius: 50%;
    margin-top: -4px;
  }

  &:hover::-webkit-slider-thumb, &:active::-webkit-slider-thumb {
    transform: scale(1.2);
  }

  &::-moz-range-track {
    border-radius: var(--msui-radius-sm);
    background: var(--msui-control-active);
    height: 4px;
  }

  &::-moz-range-progress {
    border-radius: var(--msui-radius-sm);
    background: var(--msui-range-fill);
    height: 4px;
  }

  &::-moz-range-thumb {
    background: var(--msui-text-muted);
    border: 0;
    border-radius: 50%;
    width: 12px;
    height: 12px;
  }

  &[data-several]:not(:active)::-webkit-slider-thumb {
    opacity: 0;
  }

  &[data-several]:not(:active)::-moz-range-thumb {
    opacity: 0;
  }

  &:focus-visible {
    outline: 2px solid var(--msui-focus);
    outline-offset: 2px;
    border-radius: var(--msui-radius-sm);
  }
}

@media (forced-colors: active) {
  .msui-field-range {
    &::-webkit-slider-runnable-track {
      forced-color-adjust: none;
      background: linear-gradient(to right,
        Highlight var(--msui-range-progress, 0%),
        GrayText var(--msui-range-progress, 0%));
    }

    &::-webkit-slider-thumb {
      background: buttontext;
    }

    &::-moz-range-track {
      background: graytext;
    }

    &::-moz-range-progress {
      background: highlight;
    }

    &::-moz-range-thumb {
      background: buttontext;
    }
  }
}

.msui-field-interval {
  align-items: center;
  gap: var(--msui-space-2);
  grid-template-columns: minmax(0, 1fr) 72px;
  width: 100%;
  display: grid;

  &[data-unit] {
    column-gap: var(--msui-space-1);
    grid-template-columns: minmax(0, 1fr) 72px auto;
  }
}

.msui-field-intervalTrack {
  height: var(--msui-control-height);
  margin-inline-start: var(--msui-control-inset);
  position: relative;

  &:before {
    content: "";
    border-radius: var(--msui-radius-sm);
    background: linear-gradient(90deg,
      var(--msui-control-active) var(--msui-interval-from),
      color-mix(in oklab, var(--msui-text-muted), transparent 45%) var(--msui-interval-from) var(--msui-interval-to),
      var(--msui-control-active) var(--msui-interval-to));
    height: 4px;
    position: absolute;
    top: 50%;
    left: 0;
    right: 0;
    translate: 0 -50%;
  }
}

.msui-field-knob {
  -webkit-appearance: none;
  appearance: none;
  pointer-events: none;
  background: none;
  width: 100%;
  margin: 0;
  position: absolute;
  inset: 0;

  &::-webkit-slider-runnable-track {
    background: none;
    height: 4px;
  }

  &::-webkit-slider-thumb {
    background: var(--msui-text-muted);
    -webkit-appearance: none;
    appearance: none;
    pointer-events: auto;
    cursor: pointer;
    border-radius: 50%;
    width: 12px;
    height: 12px;
    margin-top: -4px;
  }

  &::-moz-range-track {
    background: none;
  }

  &::-moz-range-thumb {
    background: var(--msui-text-muted);
    pointer-events: auto;
    cursor: pointer;
    border: 0;
    border-radius: 50%;
    width: 12px;
    height: 12px;
  }

  &:focus-visible {
    outline: none;
  }

  &:focus-visible::-webkit-slider-thumb {
    outline: 2px solid var(--msui-focus);
    outline-offset: 2px;
  }
}

.msui-field-intervalValue {
  height: var(--msui-control-height);
  padding: 0 var(--msui-control-inset);
  border-radius: var(--msui-radius-md);
  background: var(--msui-control);
  color: var(--msui-text);
  font-variant-numeric: tabular-nums;
  line-height: var(--msui-control-height);
  text-align: end;
  white-space: nowrap;
}

.msui-field-intervalTrack[data-several] > .msui-field-knob {
  &::-webkit-slider-thumb {
    background: var(--msui-surface);
    box-shadow: inset 0 0 0 1px var(--msui-text-muted);
  }

  &::-moz-range-thumb {
    background: var(--msui-surface);
    box-shadow: inset 0 0 0 1px var(--msui-text-muted);
  }
}

.msui-field-pair {
  gap: var(--msui-space-1);
  grid-template-columns: repeat(2, minmax(0, 1fr));
  width: 100%;
  display: grid;

  &[data-unit] {
    grid-template-columns: repeat(2, minmax(0, 1fr)) auto;
  }
}

.msui-field-row:has( > .msui-field-control > .msui-field-textarea) {
  align-items: start;
  row-gap: var(--msui-space-1);
  padding-block: var(--msui-space-1);
  grid-template-columns: minmax(0, 1fr);

  & > .msui-field-label, & > .msui-field-control {
    grid-column: 1;
  }
}

@container (width < 300px) {
  .msui-field-row:has( > .msui-field-control [data-wide]) {
    grid-template-columns: minmax(0, 1fr);

    & > .msui-field-label, & > .msui-field-control {
      grid-column: 1;
    }

    & > .msui-field-label {
      min-width: 0;
      max-width: none;
    }

    & > .msui-field-control {
      margin-inline-start: calc(var(--msui-form-level, 0) * var(--msui-form-indent));
    }
  }
}

@container (width < 280px) {
  .msui-field-label {
    max-width: 40cqi;
  }
}

@container (width < 220px) {
  .msui-field-row {
    grid-template-columns: minmax(0, 1fr);

    & > .msui-field-label, & > .msui-field-control {
      grid-column: 1;
    }

    & > .msui-field-label {
      min-width: 0;
      max-width: none;
    }

    & > .msui-field-control {
      margin-inline-start: calc(var(--msui-form-level, 0) * var(--msui-form-indent));
    }

    &:has( > .msui-field-control > [role="switch"]) {
      grid-template-columns: minmax(0, 1fr) auto;

      & > .msui-field-control {
        grid-column: 2;
        margin-inline-start: 0;
      }
    }
  }
}

.msui-field-row:has( > .msui-field-control > .msui-field-textarea) {
  align-items: start;
}

.msui-field-field > .msui-field-fieldError {
  margin-block: 0 var(--msui-space-1);
  padding-inline: var(--msui-control-inset);
  color: var(--msui-danger);
  font-size: var(--msui-text-xs);
  line-height: var(--msui-leading-xs);
  grid-column: 2;

  &[hidden] {
    display: none;
  }
}

.msui-field-field [aria-invalid="true"] {
  box-shadow: inset 0 0 0 1px var(--msui-danger);
}

.msui-field-field > .msui-field-fieldNote, .msui-field-row > .msui-field-fieldNote {
  margin-block: 0 var(--msui-space-1);
  padding-inline: var(--msui-control-inset);
  color: var(--msui-text-subtle);
  font-size: var(--msui-text-xs);
  line-height: var(--msui-leading-xs);
  grid-column: 2;

  &[hidden] {
    display: none;
  }
}

.msui-field-field:has( > .msui-field-row > .msui-field-control > .msui-field-textarea) > :is(.msui-field-fieldError, .msui-field-fieldNote), .msui-field-row:has( > .msui-field-control > .msui-field-textarea) > .msui-field-fieldNote {
  grid-column: 1 / -1;
}

@container (width < 300px) {
  .msui-field-field:has( > .msui-field-row > .msui-field-control [data-wide]) > :is(.msui-field-fieldError, .msui-field-fieldNote), .msui-field-row:has( > .msui-field-control [data-wide]) > .msui-field-fieldNote {
    grid-column: 1 / -1;
    margin-inline-start: calc(var(--msui-form-level, 0) * var(--msui-form-indent));
  }
}

@container (width < 220px) {
  .msui-field-field > :is(.msui-field-fieldError, .msui-field-fieldNote), .msui-field-row > .msui-field-fieldNote {
    grid-column: 1 / -1;
    margin-inline-start: calc(var(--msui-form-level, 0) * var(--msui-form-indent));
  }
}

.msui-field-field > .msui-field-fieldNote[role="status"] {
  animation: 1ms .3s backwards msui-field-note-in;
}

@keyframes msui-field-note-in {
  from {
    visibility: hidden;
    height: 0;
    margin: 0;
    overflow: hidden;
  }
}

.msui-field-field[data-disabled] .msui-field-control {
  opacity: .5;
}
}
`);
