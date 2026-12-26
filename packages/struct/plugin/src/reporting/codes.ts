/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The code catalog (plugin › Codes): every specific code the plugin raises, by area, with the result class it comes
// with (`issue` for a log entry that is no run's result), its message and when. The rows are in `./catalog/`, imported
// here: creation needs them before its first message, so a chunk of their own would only be awaited (plugin › Lifecycle,
// Nothing queued). A test reads the sources: every code they raise is in the catalog, and every row is raised by a test
// (plugin › Reporting › Codes). Each area's lane adds its rows to a part of `./catalog/` at its merge.

import type { RunErrorCode } from '@molstar/ui/commands/types';
import { oneLine } from '../security/text.js';
import type { StructCode } from './errors.js';
import type * as Areas from './catalog/index.js';
import { Rows } from './catalog/index.js';

export interface CodeEntry {
  /** The result class a run ends with, or `issue` (a log entry), or `error` (creation and `settle` reject). */
  readonly class: RunErrorCode | 'issue' | 'error';
  /** The message, `{…}` for what it names. */
  readonly message: string;
  readonly when: string;
}

/** Every code: the areas' tables. */
export const StructCodeCatalog: Record<StructCode, CodeEntry> = Rows;

/** What fills a message is anybody's (a file's name, a server's answer): one line, no longer. */
const LongValue = 2000;
const Filled = /\{(\w+)\}/g;

/** A catalog message with its names filled (`{id}`). */
export function codeMessage(code: StructCode, values: Readonly<Record<string, unknown>> = {}): string {
  const message = StructCodeCatalog[code]?.message ?? code;
  return message.replace(Filled, (m, k: string) => (k in values ? oneLine(String(values[k]), LongValue) : m));
}

/** A code of the catalog: what an outcome that names one is typed by. */
export type StructCatalogCode =
  | keyof typeof Areas.ComposeCodes
  | keyof typeof Areas.EngineCodes
  | keyof typeof Areas.PluginCodes
  | keyof typeof Areas.CommandCodes
  | keyof typeof Areas.HistoryCodes
  | keyof typeof Areas.SecurityCodes
  | keyof typeof Areas.PersistenceCodes
  | keyof typeof Areas.SceneCodes
  | keyof typeof Areas.SelectionCodes
  | keyof typeof Areas.SessionCodes
  | keyof typeof Areas.LookCodes
  | keyof typeof Areas.BehaviorCodes
  | keyof typeof Areas.CanvasCodes
  | keyof typeof Areas.DataCodes
  | keyof typeof Areas.InteractionCodes
  | keyof typeof Areas.VolumeCodes
  | keyof typeof Areas.CommandSurfaceCodes
  | keyof typeof Areas.ExtensionCodes;
