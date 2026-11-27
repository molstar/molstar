/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { defineStyles } from '@molstar/ui/styles/registry';

// The Console's layout (_spec §11.2): regions, gaps from the tokens, the transcript's lines and the card's place; no
// control's look (the buttons, the strip, the toolbar are `@molstar/ui`'s), no color outside the tokens.

export const classes = {
  tab: 'mscl-console-tab',
  console: 'mscl-console',
  bar: 'mscl-console-bar',
  spacer: 'mscl-console-spacer',
  picker: 'mscl-console-picker',
  output: 'mscl-console-output',
  empty: 'mscl-console-empty',
  examplesTitle: 'mscl-console-examples-title',
  examples: 'mscl-console-examples',
  example: 'mscl-console-example',
  dropped: 'mscl-console-dropped',
  entry: 'mscl-console-entry',
  head: 'mscl-console-head',
  mark: 'mscl-console-mark',
  chip: 'mscl-console-chip',
  code: 'mscl-console-code',
  time: 'mscl-console-time',
  lines: 'mscl-console-lines',
  line: 'mscl-console-line',
  value: 'mscl-console-value',
  notice: 'mscl-console-notice',
  noticeText: 'mscl-console-notice-text',
  hint: 'mscl-console-hint',
  composer: 'mscl-console-composer',
  card: 'mscl-console-card',
  signature: 'mscl-console-signature',
  usage: 'mscl-console-usage',
  sigName: 'mscl-console-sig-name',
  summary: 'mscl-console-summary',
  completions: 'mscl-console-completions',
  completion: 'mscl-console-completion',
  kind: 'mscl-console-kind',
  swatch: 'mscl-console-swatch',
  label: 'mscl-console-label',
  detail: 'mscl-console-detail',
  typed: 'mscl-console-typed',
  chips: 'mscl-console-chips',
  fileChip: 'mscl-console-file-chip',
  chipName: 'mscl-console-chip-name',
  field: 'mscl-console-field',
  input: 'mscl-console-input',
  status: 'mscl-console-status',
  live: 'mscl-console-live',
  drop: 'mscl-console-drop',
} as const;

defineStyles(
  'command-language/struct/console',
  `@layer msui.components {
.mscl-console-tab, .mscl-console { display: flex; flex-direction: column; flex: 1; min-height: 0; min-width: 0; }
.mscl-console { position: relative; }
.mscl-console-spacer { flex: 1; }
.mscl-console-output {
  flex: 1; min-height: 0; overflow-y: auto; overflow-x: hidden;
  display: flex; flex-direction: column; gap: var(--msui-space-2); padding-block: var(--msui-space-2);
}
.mscl-console-empty { display: grid; gap: var(--msui-space-1); }
.mscl-console-examples-title { padding-inline: var(--msui-inner); color: var(--msui-text-muted); font-size: var(--msui-text-xs); }
.mscl-console-dropped { padding-inline: var(--msui-inner); color: var(--msui-text-muted); font-size: var(--msui-text-xs); }
.mscl-console-examples { display: flex; flex-direction: column; align-items: start; padding-inline: var(--msui-inner); }
.mscl-console-example { font-family: var(--msui-font-mono); }
.mscl-console-entry { display: grid; gap: var(--msui-space-1); padding-inline: var(--msui-inner); min-width: 0; }
.mscl-console-head { display: flex; align-items: center; gap: var(--msui-space-1); min-width: 0; min-height: var(--msui-row); }
.mscl-console-mark { display: inline-flex; color: var(--msui-text-muted); flex: none; }
.mscl-console-entry[data-state="done"] .mscl-console-mark { color: var(--msui-success); }
.mscl-console-entry[data-state="failed"] .mscl-console-mark { color: var(--msui-danger); }
.mscl-console-chip { flex: none; color: var(--msui-text-muted); font-size: var(--msui-text-xs); }
.mscl-console-code {
  flex: 1; min-width: 0; font-family: var(--msui-font-mono); font-size: var(--msui-text-sm);
  white-space: nowrap; overflow: hidden; text-overflow: ellipsis;
}
.mscl-console-entry[data-state="failed"] .mscl-console-code { white-space: pre-wrap; overflow-wrap: anywhere; }
.mscl-console-time { flex: none; color: var(--msui-text-muted); font-size: var(--msui-text-xs); }
.mscl-console-lines { display: grid; gap: var(--msui-space-1); min-width: 0; font-size: var(--msui-text-sm); }
.mscl-console-line { overflow-wrap: anywhere; }
.mscl-console-value {
  font-family: var(--msui-font-mono); white-space: pre-wrap; overflow-wrap: anywhere;
  padding: var(--msui-space-1) var(--msui-space-2); border-radius: var(--msui-radius-md); background: var(--msui-surface-sunken);
}
.mscl-console-notice { display: flex; align-items: start; gap: var(--msui-space-1); min-width: 0; }
.mscl-console-notice[data-kind="error"] { color: var(--msui-danger); }
.mscl-console-notice[data-kind="warning"] { color: var(--msui-warning); }
.mscl-console-notice-text { white-space: pre-wrap; overflow-wrap: anywhere; min-width: 0; }
.mscl-console-hint { color: var(--msui-text-muted); }
.mscl-console-composer { position: relative; display: grid; gap: var(--msui-space-1); padding-block: var(--msui-space-1); }
.mscl-console-card {
  position: absolute; inset-inline: var(--msui-inner); bottom: 100%; z-index: 1; max-height: 50vh; overflow-y: auto;
  display: grid; gap: var(--msui-space-1); padding: var(--msui-space-2);
  border-radius: var(--msui-radius-md); background: var(--msui-surface-raised); box-shadow: var(--msui-shadow-float);
}
.mscl-console-usage { font-family: var(--msui-font-mono); font-size: var(--msui-text-sm); overflow-wrap: anywhere; }
.mscl-console-summary { color: var(--msui-text-muted); font-size: var(--msui-text-xs); }
.mscl-console-completions { display: grid; }
.mscl-console-completion {
  display: grid; grid-template-columns: 3em minmax(0, 1fr) auto; align-items: center; gap: var(--msui-space-1);
  min-height: var(--msui-row); padding-inline: var(--msui-space-1); border-radius: var(--msui-radius-sm); cursor: default;
}
.mscl-console-completion[aria-selected="true"] { background: var(--msui-control-active); }
.mscl-console-kind { color: var(--msui-text-muted); font-size: var(--msui-text-xs); display: inline-flex; }
.mscl-console-swatch { width: 12px; height: 12px; border-radius: var(--msui-radius-sm); box-shadow: inset 0 0 0 1px var(--msui-line); }
.mscl-console-label { font-family: var(--msui-font-mono); font-size: var(--msui-text-sm); overflow: hidden; text-overflow: ellipsis; white-space: nowrap; }
.mscl-console-detail { color: var(--msui-text-muted); font-size: var(--msui-text-xs); white-space: nowrap; }
.mscl-console-typed { background: none; color: inherit; font-weight: var(--msui-weight-strong); }
.mscl-console-chips { display: flex; flex-wrap: wrap; gap: var(--msui-space-1); padding-inline: var(--msui-inner); }
.mscl-console-file-chip {
  display: inline-flex; align-items: center; gap: var(--msui-space-1); min-width: 0; max-width: 100%;
  padding-inline-start: var(--msui-space-1); border-radius: var(--msui-radius-md); background: var(--msui-control);
  font-size: var(--msui-text-sm);
}
.mscl-console-chip-name { min-width: 0; overflow: hidden; text-overflow: ellipsis; white-space: nowrap; }
.mscl-console-input {
  resize: none; min-width: 0; padding: var(--msui-space-1) var(--msui-control-inset); border: 0; margin: 0;
  border-radius: var(--msui-radius-md); background: var(--msui-control); box-shadow: inset 0 0 0 1px var(--msui-field-edge);
  color: var(--msui-text); font-family: var(--msui-font-mono); font-size: var(--msui-text-sm); line-height: var(--msui-leading-sm);
}
.mscl-console-input:focus-visible { outline: 2px solid var(--msui-focus); outline-offset: -1px; }
.mscl-console-status { min-height: var(--msui-row); padding-inline: var(--msui-inner); display: flex; align-items: center; min-width: 0; }
.mscl-console-live {
  flex: 1; min-width: 0; white-space: nowrap; overflow: hidden; text-overflow: ellipsis;
  color: var(--msui-text-muted); font-size: var(--msui-text-xs);
}
.mscl-console-live[data-kind="error"] { color: var(--msui-danger); }
.mscl-console-drop {
  display: none; position: absolute; inset: 0; align-items: center; justify-content: center; text-align: center;
  padding: var(--msui-space-4); background: var(--msui-scrim); color: var(--msui-text); pointer-events: none;
}
.mscl-console[data-dropping] > .mscl-console-drop { display: flex; }
}`,
);
