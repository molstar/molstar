/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The code catalog (plugin › Codes): every specific code the plugin raises, by area, with the result class it comes
// with (`issue` for a log entry that is no run's result), its message and when. The rows are in `./catalog/` and load
// lazily: a code is a string at its raise site, so only a message needs the rows. A message asked before they are loaded
// is the code with its values (`struct.x.y {"id":"a"}`) and starts the load; the log holds such a report and writes it
// with its text once they are (`resolveCodeText`). A test reads the sources: every code they raise is in the catalog,
// and every row is raised by a test (plugin › Reporting › Codes). Each area's lane adds its rows to a part of
// `./catalog/` at its merge.

import type { RunErrorCode } from '@molstar/ui/commands/types';
import type { StructCode } from './errors.js';
import type * as Areas from './catalog/index.js';

export interface CodeEntry {
  /** The result class a run ends with, or `issue` (a log entry), or `error` (creation and `settle` reject). */
  readonly class: RunErrorCode | 'issue' | 'error';
  /** The message, `{…}` for what it names. */
  readonly message: string;
  readonly when: string;
}

/** Every code: the areas' tables. Empty until `loadCodeCatalog` resolves. */
export const StructCodeCatalog: Record<StructCode, CodeEntry> = {};

let loaded = false;
let loading: Promise<void> | undefined;

/** Loads the catalog's rows (once): the first report that needs a text starts it, the log awaits it. */
export function loadCodeCatalog(): Promise<void> {
  loading ??= import('./catalog/index.js').then(
    (m) => {
      Object.assign(StructCodeCatalog, m.Rows);
      loaded = true;
    },
    (e) => {
      loading = undefined; // a failed load is tried again by the next report
      throw e;
    },
  );
  return loading;
}

export function codeTextsLoaded(): boolean {
  return loaded;
}

const Filled = /\{(\w+)\}/g;
const fill = (template: string, values: Readonly<Record<string, unknown>>) =>
  template.replace(Filled, (m, k: string) => (k in values ? String(values[k]) : m));

/**
 * A catalog message with its names filled (`{id}`). Before the rows are loaded: the code with its values, and the
 * load started.
 */
export function codeMessage(code: StructCode, values: Readonly<Record<string, unknown>> = {}): string {
  if (!loaded) {
    loadCodeCatalog().catch(() => undefined);
    return pendingText(code, values);
  }
  return fill(StructCodeCatalog[code]?.message ?? code, values);
}

function pendingText(code: string, values: Readonly<Record<string, unknown>>): string {
  if (!Object.keys(values).length) return code;
  try {
    return `${code} ${JSON.stringify(values)}`;
  } catch {
    return code;
  }
}

const Pending = /^(struct\.[a-z0-9.-]+)(?: (\{.*\}))?$/s;

/** Whether a text is a message asked before the rows were loaded (`codeMessage`'s fallback). */
export function isPendingText(text: string): boolean {
  return !loaded && Pending.test(text);
}

/** A pending text with its message (once the rows are loaded); any other text as it is. */
export function resolveCodeText(text: string): string {
  if (!loaded) return text;
  const m = Pending.exec(text);
  const entry = m ? StructCodeCatalog[m[1] as StructCode] : undefined;
  if (!m || !entry) return text;
  try {
    return fill(entry.message, m[2] ? (JSON.parse(m[2]) as Record<string, unknown>) : {});
  } catch {
    return text;
  }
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
