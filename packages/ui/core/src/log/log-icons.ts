/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { lucideCircleAlert } from '../components/icon/_generated/lucide/circle-alert.js';
import { lucideCircleCheck } from '../components/icon/_generated/lucide/circle-check.js';
import { lucideInfo } from '../components/icon/_generated/lucide/info.js';
import { lucideTerminal } from '../components/icon/_generated/lucide/terminal.js';
import { lucideTriangleAlert } from '../components/icon/_generated/lucide/triangle-alert.js';
import type { IconGlyph } from '../icons.js';
import type { LogKind } from './log-model.js';

/**
 * An entry's kind as an icon (the log's rows, the status line's message; log §3). A module of its own: a status line
 * draws them without loading the log's view, nor the set of icons.
 */
export const LogKindIcons: Readonly<Record<LogKind, IconGlyph>> = {
  info: lucideInfo,
  success: lucideCircleCheck,
  warning: lucideTriangleAlert,
  error: lucideCircleAlert,
  debug: lucideTerminal,
};
