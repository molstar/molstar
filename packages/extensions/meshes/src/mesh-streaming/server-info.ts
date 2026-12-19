/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Adam Midlik <midlik@gmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { PluginStateObject } from '@molstar/engine/state/objects';
import { Choice } from '@molstar/core/util/param-choice';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';

export const DEFAULT_MESH_SERVER = 'http://localhost:9000/v2';

export class MeshServerInfo extends PluginStateObject.Create<MeshServerInfo.Data>({
  name: 'Volume Server',
  typeClass: 'Object',
}) {}

export namespace MeshServerInfo {
  export const MeshSourceChoice = new Choice({ empiar: 'EMPIAR', emdb: 'EMDB' }, 'empiar');
  export type MeshSource = Choice.Values<typeof MeshSourceChoice>;

  export const Params = {
    serverUrl: PD.Text(DEFAULT_MESH_SERVER),
    source: MeshSourceChoice.PDSelect(),
    entryId: PD.Text(''),
  };
  export type Data = PD.Values<typeof Params>;
}
