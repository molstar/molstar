/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { PluginContext } from '@molstar/engine/context';
import { StateAction, StateTransformer, StateSelection } from '@molstar/core/state';
import { Task } from '@molstar/core/task';
import { getFileNameInfo } from '@molstar/core/util/file-info';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { PluginStateObject } from '../objects.js';
import type { Download } from '@molstar/engine/state/transforms/data/fetch';
import type { DataFormatProvider } from '../formats/provider.js';
import { Asset } from '@molstar/core/util/assets';
import { AssignColorVolume as AssignColorVolumeTransformer } from '@molstar/engine/state/transforms/volume/ops';
import { assertUnreachable } from '@molstar/core/util/type-helpers';
import { shortPdbId } from '@molstar/core/util/pdb-id';

export type EmdbDownloadProvider = 'pdbe' | 'rcsb';

export { DownloadDensity };
type DownloadDensity = typeof DownloadDensity;
const DownloadDensity = StateAction.build({
  from: PluginStateObject.Root,
  display: {
    name: 'Download Density',
    description: 'Load a density from the provided source and create its default visual.',
    triggerLabel: 'Download',
  },
  params: (a, ctx: PluginContext) => {
    const { options } = ctx.dataFormats;
    return {
      source: PD.MappedStatic(
        'pdb-xray',
        {
          'pdb-xray': PD.Group(
            {
              provider: PD.Group(
                {
                  id: PD.Text('1tqn', { label: 'Id' }),
                  server: PD.Select('pdbe', [['pdbe', 'PDBe']]),
                },
                { pivot: 'id' },
              ),
              type: PD.Select('2fofc', [
                ['2fofc', '2Fo-Fc'],
                ['fofc', 'Fo-Fc'],
              ]),
            },
            { isFlat: true },
          ),
          'pdb-xray-ds': PD.Group(
            {
              provider: PD.Group(
                {
                  id: PD.Text('1tqn', { label: 'Id' }),
                  server: PD.Select('pdbe', [
                    ['pdbe', 'PDBe'],
                    ['rcsb', 'RCSB PDB'],
                  ]),
                },
                { pivot: 'id' },
              ),
              detail: PD.Numeric(3, { min: 0, max: 6, step: 1 }, { label: 'Detail' }),
            },
            { isFlat: true },
          ),
          'pdb-emd-ds': PD.Group(
            {
              provider: PD.Group(
                {
                  id: PD.Text('emd-8004', { label: 'Id' }),
                  server: PD.Select<EmdbDownloadProvider>('pdbe', [
                    ['pdbe', 'PDBe'],
                    ['rcsb', 'RCSB PDB'],
                  ]),
                },
                { pivot: 'id' },
              ),
              detail: PD.Numeric(3, { min: 0, max: 6, step: 1 }, { label: 'Detail' }),
            },
            { isFlat: true },
          ),
          url: PD.Group(
            {
              url: PD.Url(''),
              isBinary: PD.Boolean(false),
              format: PD.Select('auto', options),
            },
            { isFlat: true },
          ),
        },
        {
          options: [
            ['pdb-xray', 'PDB X-ray maps'],
            ['pdb-emd-ds', 'PDB EMD Density Server'],
            ['pdb-xray-ds', 'PDB X-ray Density Server'],
            ['url', 'URL'],
          ],
        },
      ),
    };
  },
})(({ params }, plugin: PluginContext) =>
  Task.create('Download Density', async (taskCtx) => {
    const src = params.source;
    let downloadParams: StateTransformer.Params<Download>;
    let provider: DataFormatProvider | undefined;

    switch (src.name) {
      case 'url':
        downloadParams = src.params;
        break;
      case 'pdb-xray':
        downloadParams = {
          url: Asset.Url(
            src.params.type === '2fofc'
              ? `https://www.ebi.ac.uk/pdbe/coordinates/files/${src.params.provider.id.toLowerCase()}.ccp4`
              : `https://www.ebi.ac.uk/pdbe/coordinates/files/${src.params.provider.id.toLowerCase()}_diff.ccp4`,
          ),
          isBinary: true,
          label: `PDBe X-ray map: ${src.params.provider.id}`,
        };
        break;
      case 'pdb-emd-ds':
        downloadParams =
          src.params.provider.server === 'pdbe'
            ? {
                url: Asset.Url(
                  `https://www.ebi.ac.uk/pdbe/densities/emd/${src.params.provider.id.toLowerCase()}/cell?detail=${src.params.detail}`,
                ),
                isBinary: true,
                label: `PDBe EMD Density Server: ${src.params.provider.id}`,
              }
            : {
                url: Asset.Url(
                  `https://maps.rcsb.org/em/${src.params.provider.id.toLowerCase()}/cell?detail=${src.params.detail}`,
                ),
                isBinary: true,
                label: `RCSB PDB EMD Density Server: ${src.params.provider.id}`,
              };
        break;
      case 'pdb-xray-ds':
        downloadParams =
          src.params.provider.server === 'pdbe'
            ? {
                url: Asset.Url(
                  `https://www.ebi.ac.uk/pdbe/densities/x-ray/${shortPdbId(src.params.provider.id).toLowerCase()}/cell?detail=${src.params.detail}`,
                ),
                isBinary: true,
                label: `PDBe X-ray Density Server: ${src.params.provider.id}`,
              }
            : {
                url: Asset.Url(
                  `https://maps.rcsb.org/x-ray/${src.params.provider.id.toLowerCase()}/cell?detail=${src.params.detail}`,
                ),
                isBinary: true,
                label: `RCSB PDB X-ray Density Server: ${src.params.provider.id}`,
              };
        break;
      default:
        assertUnreachable(src);
    }

    const data = await plugin.builders.data.download(downloadParams);
    let entryId: string | undefined = undefined;

    switch (src.name) {
      case 'url':
        downloadParams = src.params;
        provider =
          src.params.format === 'auto'
            ? plugin.dataFormats.auto(getFileNameInfo(Asset.getUrl(downloadParams.url)), data.cell?.obj!)
            : plugin.dataFormats.get(src.params.format);
        break;
      case 'pdb-xray':
        entryId = src.params.provider.id;
        provider = plugin.dataFormats.get('ccp4');
        break;
      case 'pdb-emd-ds':
      case 'pdb-xray-ds':
        entryId = src.params.provider.id;
        provider = plugin.dataFormats.get('dscif');
        break;
      default:
        assertUnreachable(src);
    }

    if (!provider) {
      plugin.log.warn('DownloadDensity: Format provider not found.');
      return;
    }

    const volumes = await provider.parse(plugin, data, { entryId });
    await provider.visuals?.(plugin, volumes);
  }),
);

export const AssignColorVolume = StateAction.build({
  display: { name: 'Assign Volume Colors', description: 'Assigns another volume to be available for coloring.' },
  from: PluginStateObject.Volume.Data,
  isApplicable(a) {
    return !a.data.colorVolume;
  },
  params(a, plugin: PluginContext) {
    const cells = plugin.state.data.select(
      StateSelection.Generators.root
        .subtree()
        .ofType(PluginStateObject.Volume.Data)
        .filter((cell) => !!cell.obj && !cell.obj?.data.colorVolume && cell.obj !== a),
    );
    if (cells.length === 0) return { ref: PD.Text('', { isHidden: true, label: 'Volume' }) };
    return {
      ref: PD.Select(
        cells[0].transform.ref,
        cells.map((c) => [c.transform.ref, c.obj!.label]),
        { label: 'Volume' },
      ),
    };
  },
})(({ ref, params, state }, plugin: PluginContext) => {
  return plugin
    .build()
    .to(ref)
    .apply(AssignColorVolumeTransformer, { ref: params.ref }, { dependsOn: [params.ref] })
    .commit();
});
