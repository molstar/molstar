/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// SB NCBR's Struct* plugin part, loaded (the package's `_spec`, Plugin part): the engine hook registers v5's partial
// charges (the property, read from the file; its color theme), undone with the part; the hover line and the charge
// set's commands are `charges.ts`'; the tunnels' command (ChannelsDB's tunnels as shapes) `tunnels.ts`', their
// transformers a session's kinds. Imported only by the stub's `load`.

import type { StructExtension } from '@molstar/struct-plugin';
import { SbNcbrPartialChargesColorThemeProvider } from '../partial-charges/color.js';
import { SbNcbrPartialChargesPropertyProvider } from '../partial-charges/property.js';
import { ChargeLabel, chargeCommands, Engines } from './charges.js';
import { ChargeTrack } from './charge-track.js';
import { tunnelCommands, tunnelSceneKind } from './tunnels.js';
import { SbNcbrId } from './types.js';
import { SelectTunnel, TunnelFromRawData, TunnelShapeProvider, TunnelsFromRawData } from '../tunnels/representation.js';

/** SB NCBR, loaded: what the stub (`SbNcbr`) declares. */
export const SbNcbrLoaded: StructExtension = {
  id: SbNcbrId,
  title: 'SB NCBR',
  engineHook({ engine, registrar, models }) {
    registrar.registryEntry({ structure: { themes: { color: [SbNcbrPartialChargesColorThemeProvider] } } });
    engine.customModelProperties.register(SbNcbrPartialChargesPropertyProvider, false);
    registrar.add(() => engine.customModelProperties.unregister(SbNcbrPartialChargesPropertyProvider.descriptor.name));
    Engines.set(models, engine);
    registrar.add(() => void Engines.delete(models));
  },
  commands: (ctx) => [...chargeCommands(ctx), ...tunnelCommands(ctx)],
  session: {
    transformers: [TunnelsFromRawData, SelectTunnel, TunnelFromRawData, TunnelShapeProvider] as never[],
  },
  labels: [ChargeLabel],
  sequenceTracks: [ChargeTrack],
  init: (ctx) => ctx.models.scene.registerKind(tunnelSceneKind(ctx.models)),
};
