/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The scene's options as a file says them (plugin › Session › Opening): by their own params, what it does not say, or says
// wrong, their default.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { InteractivityManager } from '@molstar/engine/state/manager/interactivity';
import { StructureComponentManager } from '@molstar/engine/state/manager/structure/component';
import { fitted } from '../values/fitted.js';

/** The clip objects a file may put on a scene: each is a cut of every representation. */
const MaxListed = 256;

const said = (params: PD.Params, value: unknown): any => {
  const fits = fitted(PD.Group(params), value, MaxListed);
  return fits && PD.normalizeParams(params, fits, 'all');
};

export const componentsOf = (value: unknown): StructureComponentManager.Options | undefined =>
  said(StructureComponentManager.OptionsParams, value);

export const interactivityOf = (value: unknown): InteractivityManager.Props | undefined =>
  said(InteractivityManager.Params, value);
