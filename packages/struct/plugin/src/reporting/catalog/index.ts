/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The code catalog's rows, joined: the one lazy chunk `../codes.ts` loads with the first report that needs a text.
// Each area's lane adds its table to one of the parts and to `Rows` here.

import type { StructCode } from '../errors.js';
import type { CodeEntry } from '../codes.js';
import {
  CommandCodes,
  ComposeCodes,
  EngineCodes,
  HistoryCodes,
  PersistenceCodes,
  PluginCodes,
  SecurityCodes,
} from './core.js';
import { DataCodes, InteractionCodes, CommandSurfaceCodes, VolumeCodes } from './data.js';
import { LookCodes, SceneCodes, SessionCodes } from './scene.js';
import { BehaviorCodes, CanvasCodes, SelectionCodes } from './selection.js';
import { ExtensionCodes, ToolsCodes } from './tools.js';

export {
  BehaviorCodes,
  CanvasCodes,
  CommandCodes,
  CommandSurfaceCodes,
  ComposeCodes,
  DataCodes,
  EngineCodes,
  ExtensionCodes,
  HistoryCodes,
  InteractionCodes,
  LookCodes,
  PersistenceCodes,
  PluginCodes,
  SceneCodes,
  SecurityCodes,
  SelectionCodes,
  SessionCodes,
  ToolsCodes,
  VolumeCodes,
};

/** Every code: the areas' tables. */
export const Rows: Readonly<Record<StructCode, CodeEntry>> = {
  ...ComposeCodes,
  ...EngineCodes,
  ...PluginCodes,
  ...CommandCodes,
  ...HistoryCodes,
  ...SecurityCodes,
  ...PersistenceCodes,
  ...SceneCodes,
  ...SelectionCodes,
  ...SessionCodes,
  ...LookCodes,
  ...BehaviorCodes,
  ...CanvasCodes,
  ...DataCodes,
  ...InteractionCodes,
  ...VolumeCodes,
  ...CommandSurfaceCodes,
  ...ExtensionCodes,
  ...ToolsCodes,
};
