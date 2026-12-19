/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { IconName } from '../components/icon/icon.js';
import type { LogKind } from './log-model.js';

/**
 * An entry's kind as an icon (the log's rows, the status line's message; log §3). A module of its own: a status line
 * names them without loading the log's view.
 */
export const LogKindIcons: Readonly<Record<LogKind, IconName>> = {
  info: 'info',
  success: 'circle-check',
  warning: 'triangle-alert',
  error: 'circle-alert',
  debug: 'terminal',
};
