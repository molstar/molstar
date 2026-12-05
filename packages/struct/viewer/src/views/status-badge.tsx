/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The status mark beside the app's name (`viewerSpec.badge`, viewer › Composition: "Beta"): one element for every
// place that names the app (Home's heading, Help), drawn only when the spec has a badge.

import type { Child } from '@molstar/ui/dom';
import { defineStyles } from '@molstar/ui/styles/registry';
import { ViewerRoot } from '../root.js';

// A small pill in the muted ink on the well's tint: a status, not an action (viewer › Visual language: the accent is for
// actions). Its edge is a hairline (`--msui-line`); it sits centred on the line, a gap after the
// app's name (the view's heading, `data-view`).
const R = `[${ViewerRoot}]`;
defineStyles(
  'struct-viewer/status-badge',
  `@layer msui.components {
  ${R} [data-struct-badge] {
    display: inline-flex;
    align-items: center;
    align-self: center;
    flex: none;
    padding: 1px 7px;
    border-radius: 999px;
    background: var(--msui-surface-well);
    box-shadow: inset 0 0 0 1px var(--msui-line);
    color: var(--msui-text-muted);
    font-size: 10px;
    font-weight: var(--msui-weight-strong);
    line-height: 14px;
    letter-spacing: 0.08em;
    text-transform: uppercase;
    vertical-align: middle;
    white-space: nowrap;
  }
  ${R} [data-view] > [data-struct-badge] { margin-inline-start: var(--msui-space-2); }
}`,
);

/** `text` as a small pill; nothing when the spec has none. */
export function StatusBadge(props: { text: string | undefined }): Child {
  if (!props.text) return null;
  return <span data-struct-badge="">{props.text}</span>;
}
