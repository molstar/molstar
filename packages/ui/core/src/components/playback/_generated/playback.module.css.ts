/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from playback.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'bar': 'msui-playback-bar',
  'barClip': 'msui-playback-barClip',
  'barFold': 'msui-playback-barFold',
  'barGroup': 'msui-playback-barGroup',
  'barMark': 'msui-playback-barMark',
  'barPosition': 'msui-playback-barPosition',
  'barSr': 'msui-playback-barSr',
  'barTime': 'msui-playback-barTime',
  'bare': 'msui-playback-bare',
  'card': 'msui-playback-card',
  'cell': 'msui-playback-cell',
  'controlsAfter': 'msui-playback-controlsAfter',
  'controlsBefore': 'msui-playback-controlsBefore',
  'counter': 'msui-playback-counter',
  'deck': 'msui-playback-deck',
  'description': 'msui-playback-description',
  'descriptionContent': 'msui-playback-descriptionContent',
  'dot': 'msui-playback-dot',
  'dots': 'msui-playback-dots',
  'empty': 'msui-playback-empty',
  'label': 'msui-playback-label',
  'lane': 'msui-playback-lane',
  'laneCount': 'msui-playback-laneCount',
  'laneInstant': 'msui-playback-laneInstant',
  'laneLabel': 'msui-playback-laneLabel',
  'laneName': 'msui-playback-laneName',
  'laneSpan': 'msui-playback-laneSpan',
  'laneSpanName': 'msui-playback-laneSpanName',
  'laneTrack': 'msui-playback-laneTrack',
  'lanes': 'msui-playback-lanes',
  'lead': 'msui-playback-lead',
  'list': 'msui-playback-list',
  'listIndex': 'msui-playback-listIndex',
  'listItems': 'msui-playback-listItems',
  'listRow': 'msui-playback-listRow',
  'listRows': 'msui-playback-listRows',
  'listRowsContent': 'msui-playback-listRowsContent',
  'listTitle': 'msui-playback-listTitle',
  'mark': 'msui-playback-mark',
  'marks': 'msui-playback-marks',
  'plain': 'msui-playback-plain',
  'playbackBar': 'msui-playback-playbackBar',
  'playhead': 'msui-playback-playhead',
  'position': 'msui-playback-position',
  'rowWrap': 'msui-playback-rowWrap',
  'scrubber': 'msui-playback-scrubber',
  'speed': 'msui-playback-speed',
  'status': 'msui-playback-status',
  'stepFooter': 'msui-playback-stepFooter',
  'stepRow': 'msui-playback-stepRow',
  'title': 'msui-playback-title',
  'track': 'msui-playback-track',
} as const;

defineStyles('components/playback/playback.module.css', `@layer msui.components {
.msui-playback-deck, .msui-playback-card {
  --msui-icon-size: var(--msui-icon-sm);
  border-radius: var(--msui-radius-lg);
  background: var(--msui-surface-raised);
  box-shadow: inset 0 0 0 1px var(--msui-line),
    var(--msui-shadow-float);
  color: var(--msui-text);
  font: var(--msui-text-sm) / var(--msui-leading-sm) var(--msui-font-sans);
}

.msui-playback-deck {
  grid-template-columns: minmax(0, 1fr);
  justify-self: start;
  width: fit-content;
  max-width: 100%;
  display: grid;
  overflow: clip;

  &:not(:has([data-row])) {
    display: none;
  }

  & [data-row] {
    box-shadow: 0 -1px 0 var(--msui-line);
  }
}

.msui-playback-card {
  flex-direction: column;
  min-width: 0;
  min-height: 0;
  display: flex;
  overflow: clip;
}

.msui-playback-stepRow {
  min-width: 0;
  padding: 0 var(--msui-surface-pad) var(--msui-space-2);
  align-items: center;
  display: flex;
}

.msui-playback-stepFooter {
  min-width: 0;
  padding: var(--msui-space-1) var(--msui-surface-pad);
  box-shadow: inset 0 1px var(--msui-line);
  flex: none;
}

.msui-playback-stepRow:empty, .msui-playback-stepFooter:empty {
  display: none;
}

.msui-playback-bare {
  --msui-icon-size: var(--msui-icon-sm);
  flex-direction: column;
  flex: 1 1 0;
  min-width: 0;
  min-height: 0;
  display: flex;

  & .msui-playback-description {
    flex: 1 1 0;
    max-height: none;
  }

  & .msui-playback-bar, & .msui-playback-descriptionContent {
    padding-inline: var(--msui-inner);
  }
}

.msui-playback-rowWrap {
  grid-template-columns: minmax(0, 1fr);
  display: grid;
}

.msui-playback-bar {
  min-width: 0;
  height: var(--msui-bar-height, var(--msui-header));
  padding-inline: var(--msui-surface-pad);
  align-items: center;
  gap: 0;
  display: flex;

  & button {
    color: var(--msui-text-muted);

    &:hover:not(:disabled) {
      color: var(--msui-text);
    }
  }
}

.msui-playback-lead {
  width: var(--msui-control-height);
  height: var(--msui-control-height);
  color: var(--msui-text-muted);
  flex: none;
  justify-content: center;
  align-items: center;
  display: inline-flex;
}

.msui-playback-label, .msui-playback-title {
  min-width: 0;
  max-width: 168px;
  padding-inline: var(--msui-space-2);
  white-space: nowrap;
  font-weight: var(--msui-weight-strong);
  mask-image: linear-gradient(to right, #000 calc(100% - var(--msui-fade)), transparent);
  flex: 0 auto;
  animation-name: msui-fade-overflow;
  animation-fill-mode: both;
  animation-timeline: scroll(self inline);
  overflow: hidden;
}

.msui-playback-title {
  max-width: none;
  flex: auto;
  padding-inline-start: var(--msui-inner);
}

.msui-playback-counter, .msui-playback-status {
  min-width: 0;
  padding-inline: var(--msui-space-1);
  color: var(--msui-text-muted);
  font-size: var(--msui-text-xs);
  font-variant-numeric: tabular-nums;
  text-align: center;
  white-space: nowrap;
  mask-image: linear-gradient(to right, #000 calc(100% - var(--msui-fade)), transparent);
  flex: 0 auto;
  animation-name: msui-fade-overflow;
  animation-fill-mode: both;
  animation-timeline: scroll(self inline);
  overflow: hidden;
}

.msui-playback-empty {
  min-width: 0;
  padding-inline: var(--msui-space-2);
  color: var(--msui-text-muted);
  white-space: nowrap;
  mask-image: linear-gradient(to right, #000 calc(100% - var(--msui-fade)), transparent);
  flex: auto;
  animation-name: msui-fade-overflow;
  animation-fill-mode: both;
  animation-timeline: scroll(self inline);
  overflow: hidden;
}

.msui-playback-status {
  text-align: start;
  margin-inline-end: auto;

  &:empty {
    min-width: 0;
    padding: 0;
  }
}

.msui-playback-scrubber {
  min-width: 40px;
  height: var(--msui-icon);
  margin: 0 var(--msui-space-2);
  -webkit-appearance: none;
  appearance: none;
  cursor: pointer;
  background: none;
  flex: 96px;

  &::-webkit-slider-runnable-track {
    background: linear-gradient(to right,
      var(--msui-text-muted) var(--msui-progress, 0%),
      var(--msui-line-strong) var(--msui-progress, 0%));
    border-radius: 1px;
    height: 2px;
  }

  &::-webkit-slider-thumb {
    background: var(--msui-text);
    -webkit-appearance: none;
    appearance: none;
    border-radius: 50%;
    width: 10px;
    height: 10px;
    margin-top: -4px;
  }

  &::-moz-range-track {
    background: var(--msui-line-strong);
    border-radius: 1px;
    height: 2px;
  }

  &::-moz-range-progress {
    background: var(--msui-text-muted);
    border-radius: 1px;
    height: 2px;
  }

  &::-moz-range-thumb {
    background: var(--msui-text);
    border: 0;
    border-radius: 50%;
    width: 10px;
    height: 10px;
  }

  &:focus-visible {
    outline: 2px solid var(--msui-focus);
    outline-offset: 2px;
    border-radius: var(--msui-radius-sm);
  }

  &:disabled {
    cursor: default;
    opacity: .5;
  }
}

.msui-playback-track {
  --msui-knob-half: 5px;
  min-width: 40px;
  margin: 0 var(--msui-space-2);
  flex: 96px;
  align-items: center;
  display: flex;
  position: relative;

  & > .msui-playback-scrubber {
    flex: auto;
    min-width: 0;
    margin: 0;
  }
}

.msui-playback-marks {
  pointer-events: none;
  position: absolute;
  inset: 0;
}

.msui-playback-mark {
  top: calc(50% - 6px);
  cursor: pointer;
  pointer-events: auto;
  background: none;
  border: 0;
  place-items: center;
  width: 8px;
  height: 12px;
  padding: 0;
  display: grid;
  position: absolute;
  inset-inline-start: calc(var(--msui-knob-half) + var(--msui-at, 0) * (100% - 2 * var(--msui-knob-half)) - 4px);

  &:before {
    content: "";
    background: var(--msui-text-muted);
    border-radius: 1px;
    width: 2px;
    height: 6px;
  }

  &[data-glyph="dot"]:before {
    border-radius: 50%;
    width: 6px;
  }

  &[data-glyph="diamond"]:before {
    width: 4px;
    height: 4px;
    rotate: 45deg;
  }

  &:hover:before, &:focus-visible:before {
    background: var(--msui-text);
  }

  &:focus-visible {
    outline: 2px solid var(--msui-focus);
    border-radius: var(--msui-radius-sm);
  }

  &:disabled {
    cursor: default;
  }
}

.msui-playback-mark[data-under-knob] {
  pointer-events: none;
}

.msui-playback-lanes {
  --msui-knob-half: 5px;
  --msui-lane: 16px;
  grid-template-columns: [names-start] var(--msui-lanes-start, 0px)
    [names-end track-start] var(--msui-lanes-width, 1fr)
    [track-end] minmax(0, 1fr);
  min-width: 0;
  color: var(--msui-text-muted);
  font-size: var(--msui-text-xs);
  padding-block-end: var(--msui-space-1);
  display: grid;
  position: relative;

  &:focus-visible {
    outline: 2px solid var(--msui-focus);
    outline-offset: -2px;
  }
}

.msui-playback-lane {
  grid-column: 1 / -1;
  grid-template-columns: subgrid;
  height: var(--msui-lane);
  align-items: center;
  display: grid;
}

.msui-playback-laneName {
  align-items: center;
  gap: var(--msui-space-1);
  min-width: 0;
  height: var(--msui-lane);
  padding: 0;
  padding-inline: calc(var(--msui-lane-pad, var(--msui-surface-pad)) +
      var(--msui-depth, 0) *
      var(--msui-space-3) +
      var(--msui-lane-fold, 0px))
    var(--msui-space-1);
  color: inherit;
  font: inherit;
  white-space: nowrap;
  mask-image: linear-gradient(to right, #000 calc(100% - var(--msui-fade)), transparent);
  background: none;
  border: 0;
  grid-column: names;
  animation-name: msui-fade-overflow;
  animation-fill-mode: both;
  animation-timeline: scroll(self inline);
  display: flex;
  overflow: hidden;

  &:is(button) {
    cursor: pointer;

    &:hover {
      color: var(--msui-text);
    }

    &:focus-visible {
      outline: 2px solid var(--msui-focus);
      outline-offset: -2px;
      border-radius: var(--msui-radius-sm);
    }

    & svg {
      width: 12px;
      height: 12px;
      transition: rotate var(--msui-motion-fast) var(--msui-ease);
      flex: none;
    }

    &[aria-expanded="true"] svg {
      rotate: 90deg;
    }
  }
}

.msui-playback-lanes:has(button.msui-playback-laneName) .msui-playback-laneName:not(button) {
  --msui-lane-fold: calc(12px + var(--msui-space-1));
}

.msui-playback-laneLabel {
  min-width: 0;
  overflow: hidden;
}

.msui-playback-laneTrack {
  height: var(--msui-lane);
  margin-inline: var(--msui-lane-edge, 0px);
  grid-column: track;
  position: relative;
}

.msui-playback-laneSpan {
  top: 2px;
  width: max(2px, calc((var(--msui-to, 0) - var(--msui-from, 0)) * (100% - 2 * var(--msui-knob-half))));
  border-radius: var(--msui-radius-sm);
  background: var(--msui-control-active);
  height: 12px;
  color: var(--msui-text);
  line-height: 12px;
  position: absolute;
  inset-inline-start: calc(var(--msui-knob-half) + var(--msui-from, 0) * (100% - 2 * var(--msui-knob-half)));
  overflow: hidden;
}

.msui-playback-laneSpanName {
  padding-inline: var(--msui-space-1);
  white-space: nowrap;
  display: block;
  overflow: hidden;

  &[data-cut] {
    visibility: hidden;
  }
}

.msui-playback-laneInstant {
  top: 2px;
  place-items: center;
  width: 6px;
  height: 12px;
  display: grid;
  position: absolute;
  inset-inline-start: calc(var(--msui-knob-half) + var(--msui-at, 0) * (100% - 2 * var(--msui-knob-half)) - 3px);

  &:before {
    content: "";
    background: var(--msui-text-muted);
    border-radius: 1px;
    width: 2px;
    height: 12px;
  }
}

.msui-playback-laneSpan[hidden], .msui-playback-laneInstant[hidden] {
  display: none;
}

.msui-playback-laneCount {
  padding-inline: var(--msui-space-1);
  font-variant-numeric: tabular-nums;
  grid-column: track-end / span 1;
}

.msui-playback-playhead {
  top: 0;
  bottom: 0;
  background: var(--msui-accent);
  pointer-events: none;
  grid-column: track;
  width: 1px;
  position: absolute;
  inset-inline-start: calc(var(--msui-lane-edge, 0px) +
    var(--msui-knob-half) +
    var(--msui-at, 0) *
    (100% - 2 * var(--msui-lane-edge, 0px) - 2 * var(--msui-knob-half)) -
    .5px);
}

.msui-playback-bar[data-columns="host"], .msui-playback-lanes[data-columns="host"] {
  grid-column: 1 / -1;
  grid-template-columns: subgrid;
  display: grid;
}

.msui-playback-bar[data-columns="host"] {
  align-items: center;

  & > * {
    grid-row: 1;
  }

  & > .msui-playback-empty {
    grid-column: track-start / controls-end;
  }
}

.msui-playback-lanes[data-columns="host"] {
  --msui-lane-pad: 0px;
  --msui-lane-edge: var(--msui-space-2);
  padding-inline: var(--msui-surface-pad);
}

.msui-playback-cell {
  align-items: center;
  min-width: 0;
  display: flex;

  &[data-cell="names"] {
    grid-column: names;
  }

  &[data-cell="track"] {
    grid-column: track;

    & > .msui-playback-scrubber, & > .msui-playback-track {
      flex: auto;
    }
  }

  &[data-cell="readout"] {
    grid-column: readout;
  }

  &[data-cell="controls"] {
    grid-column: controls;
  }
}

.msui-playback-controlsBefore, .msui-playback-controlsAfter {
  display: contents;
}

.msui-playback-cell[data-cell="controls"] {
  grid-template-columns: 1fr auto 1fr;
  display: grid;

  & > .msui-playback-controlsBefore, & > .msui-playback-controlsAfter {
    align-items: center;
    display: flex;
  }

  & > .msui-playback-controlsBefore {
    justify-content: flex-end;
  }
}

.msui-playback-bar[data-controls="start"] > .msui-playback-cell[data-cell="controls"] {
  grid-template-columns: auto auto auto;
  justify-content: start;
}

.msui-playback-speed {
  flex: none;
  margin-inline-start: var(--msui-space-1);
  display: inline-flex;
}

.msui-playback-dots {
  margin-inline: var(--msui-space-1) auto;
  align-items: center;
  display: flex;
}

.msui-playback-dot {
  width: var(--msui-icon);
  height: var(--msui-control-height);
  cursor: pointer;
  background: none;
  border: 0;
  place-items: center;
  padding: 0;
  display: grid;

  &:before {
    content: "";
    background: var(--msui-line-strong);
    border-radius: 50%;
    width: 6px;
    height: 6px;
  }

  &:hover:before {
    background: var(--msui-text-muted);
  }

  &[aria-current]:before {
    background: var(--msui-text);
  }

  &:focus-visible {
    outline: 2px solid var(--msui-focus);
    outline-offset: -2px;
    border-radius: var(--msui-radius-sm);
  }
}

.msui-playback-position {
  height: var(--msui-control-height);
  padding: 0 var(--msui-space-2);
  border-radius: var(--msui-radius-md);
  font-size: var(--msui-text-xs);
  font-variant-numeric: tabular-nums;
  white-space: nowrap;
  cursor: pointer;
  background: none;
  border: 0;
  flex: none;
  margin-inline-end: auto;

  &:hover, &[aria-expanded="true"] {
    background: var(--msui-control-hover);
  }
}

.msui-playback-title ~ .msui-playback-position, .msui-playback-title ~ .msui-playback-dots {
  margin-inline-end: 0;
}

.msui-playback-list {
  gap: var(--msui-space-1);
  min-width: 240px;
  padding: 0 var(--msui-surface-pad) var(--msui-surface-pad);
  display: grid;
}

.msui-playback-listRows {
  max-height: 216px;
}

.msui-playback-listRowsContent {
  grid-template-columns: minmax(0, 1fr);
  display: grid;
}

.msui-playback-listItems {
  grid-template-columns: minmax(0, 1fr);
  margin: 0;
  padding: 0;
  list-style: none;
  display: grid;
}

.msui-playback-listRow {
  grid-template-columns: var(--msui-icon-slot) minmax(0, 1fr);
  align-items: center;
  column-gap: var(--msui-icon-gap);
  width: 100%;
  height: var(--msui-row);
  padding: 0 var(--msui-inner);
  border-radius: var(--msui-radius-md);
  color: var(--msui-text-muted);
  font: inherit;
  text-align: start;
  cursor: pointer;
  background: none;
  border: 0;
  display: grid;

  &:hover {
    background: var(--msui-control-hover);
    color: var(--msui-text);
  }

  &[aria-current] {
    color: var(--msui-accent);
  }

  &:focus-visible {
    outline-offset: -2px;
  }
}

.msui-playback-listIndex {
  color: var(--msui-text-subtle);
  font-size: var(--msui-text-xs);
  font-variant-numeric: tabular-nums;
  text-align: end;
}

.msui-playback-listTitle {
  white-space: nowrap;
  min-width: 0;
  mask-image: linear-gradient(to right, #000 calc(100% - var(--msui-fade)), transparent);
  animation-name: msui-fade-overflow;
  animation-fill-mode: both;
  animation-timeline: scroll(self inline);
  overflow: hidden;
}

.msui-playback-description {
  max-height: 40cqh;
}

.msui-playback-descriptionContent {
  min-width: 0;
  padding: 0 var(--msui-inset) var(--msui-inset);
  overflow-wrap: anywhere;
}

.msui-playback-plain {
  font-size: var(--msui-text-sm);
  line-height: var(--msui-leading-sm);
  white-space: pre-wrap;
  margin: 0;

  &[data-size="md"] {
    font-size: var(--msui-text-md);
    line-height: var(--msui-leading-md);
  }
}

@container msui-row-content (width < 200px) {
  .msui-playback-bar > .msui-playback-label {
    display: none;
  }
}

@container msui-row-content (width < 150px) {
  .msui-playback-bar > .msui-playback-counter {
    display: none;
  }
}

@container msui-row-content (width < 200px) {
  .msui-playback-bar > .msui-playback-scrubber, .msui-playback-bar > .msui-playback-track {
    margin-inline: var(--msui-space-1);
  }
}

@container msui-row-content (width < 170px) {
  .msui-playback-bar[data-kind="counted"] .msui-playback-speed {
    margin-inline-start: 0;

    & button {
      padding-inline: var(--msui-space-1);

      & > :first-child {
        display: none;
      }
    }
  }
}

.msui-playback-playbackBar {
  --msui-icon-size: var(--msui-icon);
  align-items: center;
  gap: var(--msui-space-2);
  box-sizing: border-box;
  min-width: 0;
  max-width: 100%;
  width: var(--msui-playback-width, 448px);
  padding: var(--msui-surface-pad);
  border-radius: var(--msui-radius-lg);
  background: var(--msui-surface-raised);
  box-shadow: inset 0 0 0 1px var(--msui-line),
    var(--msui-shadow-float);
  color: var(--msui-text);
  font: var(--msui-text-sm) / var(--msui-leading-sm) var(--msui-font-sans);
  animation: msui-playback-enter var(--msui-enter) both;
  display: flex;
  container: msui-playback / inline-size;

  &[data-layout="compact"] {
    width: var(--msui-playback-compact-width, 320px);
    gap: var(--msui-space-1);
  }

  &:not(:has([data-grow])) {
    width: fit-content;
    container-type: normal;
  }

  &[data-variant="inline"] {
    width: 100%;
    box-shadow: none;
    background: none;
    border-radius: 0;
    padding: 0;
    animation: none;
  }

  & button {
    color: var(--msui-text-muted);

    &:hover:not(:disabled, [aria-disabled="true"]), &[aria-pressed="true"], &[aria-expanded="true"] {
      color: var(--msui-text);
    }

    &[aria-disabled="true"] {
      color: var(--msui-text-subtle);
      opacity: .4;
    }
  }
}

@keyframes msui-playback-enter {
  from {
    opacity: 0;
    translate: 0 var(--msui-rise);
  }
}

.msui-playback-barGroup {
  flex: none;
  align-items: center;
  min-width: 0;
  display: flex;

  & + & {
    border-inline-start: 1px solid var(--msui-line);
    padding-inline-start: var(--msui-space-2);
  }

  &[data-grow] {
    flex: 1 1 0;
  }

  & .msui-playback-scrubber {
    min-width: var(--msui-playback-scrubber-min, 64px);
  }
}

.msui-playback-barClip {
  flex: 1 1 0;
  align-items: center;
  min-width: 0;
  display: flex;
}

.msui-playback-barFold {
  flex: none;
  display: inline-flex;
  position: relative;

  &[data-playing]:after {
    inset-inline: 4px;
    background: linear-gradient(to right,
      var(--msui-text-muted) var(--msui-progress, 0%),
      var(--msui-line) var(--msui-progress, 0%));
    content: "";
    pointer-events: none;
    border-radius: 1px;
    height: 2px;
    position: absolute;
    bottom: 1px;
  }
}

.msui-playback-barPosition:where(:not(.msui-button-button)), .msui-playback-barPosition.msui-button-button:where(:not(:disabled, [aria-disabled])), .msui-playback-barTime {
  min-width: 40px;
  padding-inline: var(--msui-space-1);
  color: var(--msui-text-muted);
  font-size: var(--msui-text-xs);
  font-variant-numeric: tabular-nums;
  text-align: center;
  white-space: nowrap;
  flex: none;
}

.msui-playback-barTime {
  min-width: 72px;
}

.msui-playback-barSr {
  clip-path: inset(50%);
  white-space: nowrap;
  width: 1px;
  height: 1px;
  position: absolute;
  overflow: hidden;
}

.msui-playback-barPosition:focus-visible {
  outline: 2px solid var(--msui-focus);
  outline-offset: -2px;
  border-radius: var(--msui-radius-sm);
}

.msui-playback-barMark {
  width: var(--msui-row);
  height: var(--msui-row);
  color: var(--msui-text-muted);
  flex: none;
  justify-content: center;
  align-items: center;
  display: inline-flex;
}

@container msui-playback (width < 360px) {
  .msui-playback-barTime {
    display: none;
  }
}

@container msui-playback (width < 280px) {
  .msui-playback-barPosition:where(:not(.msui-button-button)), .msui-playback-barPosition.msui-button-button, .msui-playback-barMark {
    display: none;
  }
}
}
`);
