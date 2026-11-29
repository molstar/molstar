/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The code catalog (plugin › Codes): every specific code the plugin raises, by area, with the result class it comes
// with (`issue` for a log entry that is no run's result), its message and when. The rows are in `./catalog/` and load
// lazily: a code is a string at its raise site, so only a message needs the rows. `createStructPlugin` awaits
// `loadCodeCatalog` before it resolves, so every message a plugin makes has its text. Code that runs with no plugin (a
// bare `StructLog`, a helper in a test) asking before the rows are loaded gets the code with its values
// (`struct.x.y {"id":"a"}`) and starts the load. A test reads the sources: every code they raise is in the catalog,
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

/**
 * Loads the catalog's rows, once: a failure sticks (one attempt, the same error for every caller), so a failing chunk
 * is one clear error from `createStructPlugin`, never a retry per message.
 */
export function loadCodeCatalog(): Promise<void> {
  loading ??= import('./catalog/index.js').then(
    (m) => {
      Object.assign(StructCodeCatalog, m.Rows);
      loaded = true;
    },
    (e) => {
      throw new Error(
        `The message texts (the plugin's catalog chunk) did not load: ${e instanceof Error ? e.message : e}`,
        {
          cause: e,
        },
      );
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
