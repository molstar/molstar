/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// SB NCBR's tunnels in Struct* (the package's `_spec`, Plugin part, Tunnels): ChannelsDB's answers read through the
// run's asset manager (the read policy judges each, EC-344), each tunnel a shape of the scene (v5's preset's: the
// tunnel's data, its shape, its representation), all in one step. v5's sources: PDB ids, UniProtKB accessions (AlphaFill's
// models), a URL; a loaded structure's PDB entry (v5's preset).

import { StateTransformer } from '@molstar/core/state';
import { Asset } from '@molstar/core/util/assets';
import { distinctColors } from '@molstar/core/util/color/distinct';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Model } from '@molstar/model/model/structure';
import {
  codedError,
  type StructCommand,
  type StructCommandContext,
  type StructExtensionContext,
} from '@molstar/struct-plugin';
import { optional } from '@molstar/struct-plugin/models/scene-edit';
import type { SceneKind } from '@molstar/struct-plugin/models/scene-types';
import type { ChannelsDBdata, Tunnel, TunnelDB } from '../tunnels/data-model.js';
import { TunnelsServerConfig } from '../tunnels/props.js';
import { TunnelFromRawData, TunnelShapeProvider } from '../tunnels/representation.js';
import { Engines } from './charges.js';
import { ChannelsDbUrl, type LoadedTunnels, type LoadTunnelsArgs, SbNcbrCommandIds as Ids } from './types.js';

/** The engine's shape representation (reached by its id: the Struct* part imports no v5 plugin). */
const ShapeRepresentation = 'ms-plugin.shape-representation-3d';

/** ChannelsDB's answer as v5 reads it: every list's tunnels, in the answer's order. */
export function tunnelsOf(answer: unknown): Tunnel[] {
  const channels = (answer as { Channels?: Partial<ChannelsDBdata> } | undefined)?.Channels;
  const out: Tunnel[] = [];
  for (const list of Object.values(channels ?? {}) as (TunnelDB[] | undefined)[]) {
    for (const t of list ?? []) {
      out.push({ data: t.Profile, props: { id: t.Id, type: t.Type, label: `Tunnel ${t.Id}`, description: t.Type } });
    }
  }
  return out;
}

const words = (text: string) => text.split(/[\s,]+/).filter((x) => x);

export function tunnelCommands(ctx: StructExtensionContext): StructCommand[] {
  const engineOf = () => {
    const e = Engines.get(ctx.models);
    if (!e) throw codedError('struct.extension.failed', 'The SB NCBR part has no engine');
    return e;
  };

  /** The reads asked for: `[what, url]` each. */
  const sourcesOf = (args: LoadTunnelsArgs): [string, string][] => {
    const server = (engineOf().config.get(TunnelsServerConfig.DefaultServerUrl) ?? ChannelsDbUrl).replace(/\/+$/, '');
    if (args.structure) {
      const s = ctx.models.scene.structureData(args.structure);
      if (!s) throw codedError('struct.scene.not-found', `No structure '${args.structure}'`);
      const m = s.models[0];
      if (s.models.length !== 1 || !Model.hasPdbId(m))
        throw codedError(
          'struct.properties.not-applicable',
          'ChannelsDB lists the tunnels of one model of a PDB entry',
        );
      const id = m.entryId.toLowerCase();
      return [[id, `${server}/channels/pdb/${id}`]];
    }
    const source = args.source ?? 'pdb';
    if (source === 'url') {
      if (!args.url?.trim()) throw codedError('struct.data.invalid', 'Give the URL of the tunnels (ChannelsDB’s JSON)');
      return [[args.url.trim(), args.url.trim()]];
    }
    const ids = words(args.id ?? '');
    if (!ids.length)
      throw codedError('struct.data.invalid', source === 'pdb' ? 'Give a PDB id' : 'Give a UniProtKB accession');
    return ids.map((id) =>
      source === 'pdb'
        ? [id, `${server}/channels/pdb/${id}`]
        : [id, `${server}/channels/alphafill/${id.toLowerCase()}`],
    );
  };

  /** One answer, through the run's assets (none: refused, never the engine's unscoped manager). */
  const read = async (run: StructCommandContext, what: string, url: string) => {
    if (!run.assets)
      throw codedError('struct.properties.failed', 'No read policy to ask ChannelsDB: compose the security feature');
    try {
      const json = await run.assets.resolve(Asset.getUrlAsset(run.assets, url), 'json').run();
      try {
        return tunnelsOf(json.data);
      } finally {
        json.dispose();
      }
    } catch (e) {
      throw codedError(
        'struct.properties.failed',
        `ChannelsDB has no tunnels for ${what}: ${e instanceof Error ? e.message : String(e)}`,
      );
    }
  };

  const load: StructCommand<LoadTunnelsArgs, LoadedTunnels> = {
    id: Ids.loadTunnels,
    title: 'Load tunnels',
    category: 'Tunnels',
    effect: 'commit',
    params: () => ({
      source: optional(
        PD.Select<'pdb' | 'alphafold' | 'url'>('pdb', [
          ['pdb', 'PDB'],
          ['alphafold', 'AlphaFold DB'],
          ['url', 'URL'],
        ]),
      ),
      id: optional(PD.Text('', { description: 'PDB ids or UniProtKB accessions, comma or space separated' })),
      url: optional(PD.Text('')),
      structure: optional(PD.Text('')),
    }),
    async run(args, run) {
      const sources = sourcesOf(args);
      const all: Tunnel[] = [];
      for (const [what, url] of sources) all.push(...(await read(run, what, url)));
      const named = sources.map(([what]) => what).join(', ');
      if (!all.length)
        return {
          data: { tunnels: 0, sources: [] },
          changed: false,
          message: `ChannelsDB lists no tunnels for ${named}`,
        };
      const engine = engineOf();
      const colors = distinctColors(all.length);
      const b = engine.state.data.build();
      all.forEach((data, i) => {
        b.toRoot()
          .apply(TunnelFromRawData, { data })
          .apply(TunnelShapeProvider, { colorTheme: colors[i] } as never)
          .apply(StateTransformer.get(ShapeRepresentation) as never);
      });
      await b.commit({ revertOnError: true });
      const n = all.length;
      return {
        data: { tunnels: n, sources: sources.map(([what]) => what) },
        changed: true,
        message: `Loaded ${n} tunnel${n === 1 ? '' : 's'} of ${named}`,
      };
    },
  };
  return [load] as StructCommand[];
}

/**
 * A tunnel's scene kind (plugin › Scene › Kinds): a root shape as any (its eye, its inspector), named by its tunnel
 * ("Tunnel 3", its provider's object) where the engine's shape is v5's "Surface" for every one.
 */
export function tunnelSceneKind(models: object): SceneKind {
  return {
    kind: 'shape',
    match: (c) =>
      c.objectType === 'Shape 3D' &&
      Engines.get(models)?.state.data.tree.transforms.get(c.parent ?? '')?.transformer.id === TunnelShapeProvider.id,
    parent: () => undefined,
    label: (c) => {
      const label = Engines.get(models)?.state.data.cells.get(c.parent ?? '')?.obj?.label;
      return label || c.objectLabel;
    },
  };
}
