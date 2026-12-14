/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Adam Midlik <midlik@gmail.com>
 */

import { PluginStateObject } from '@molstar/plugin/state/objects';
import type { Volume } from '@molstar/model/model/volume';
import type { Structure } from '@molstar/model/model/structure';
import { VolumeServerHeader } from '@molstar/model/formats/volume/volume-server';
import type { VolumeStreaming } from './behavior.js';

// the header is the model's, beside the server's URLs; its name here is kept
export { VolumeServerHeader };

export class VolumeServerInfo extends PluginStateObject.Create<VolumeServerInfo.Data>({
  name: 'Volume Streaming',
  typeClass: 'Object',
}) {}

export namespace VolumeServerInfo {
  export type Kind = 'x-ray' | 'em';
  export interface EntryData {
    kind: Kind;
    // for em, the EMDB access code, for x-ray, the PDB id
    dataId: string;
    header: VolumeServerHeader;
    emDefaultContourLevel?: Volume.IsoValue;
  }
  export interface Data {
    serverUrl: string;
    entries: EntryData[];
    structure: Structure;
    defaultView: VolumeStreaming.ViewTypes;
    defaultChannelParams: VolumeStreaming.DefaultChannelParams;
  }
}
