/** @jsxImportSource @molstar/ui/dom */
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Home's Tunnels section (the package's `_spec`, Viewer part): v5's "Download Tunnels" form (the source: PDB ids,
// UniProtKB accessions of AlphaFold DB's models, or a URL; v5's examples its defaults) and Load (`sb-ncbr.load-tunnels`,
// busy while it reads; what it read or why not in the status line). A chunk, loaded when the section first shows.

import { State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { ParamsForm } from '@molstar/ui/forms/params/params-form';
import { domView } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { ViewStack } from '@molstar/ui/components/view/blocks';
import type { StructViewContext } from '@molstar/struct-viewer';
import { SbNcbrCommandIds as Ids } from './types.js';

/** v5's action's params: the source and, by it, the ids (its examples' defaults) or the URL. */
export const TunnelSourceParams = {
  source: PD.Select<'pdb' | 'alphafold' | 'url'>(
    'pdb',
    [
      ['pdb', 'PDB'],
      ['alphafold', 'AlphaFold DB'],
      ['url', 'URL'],
    ],
    { label: 'Source' },
  ),
  pdb: PD.Text('1tqn', {
    label: 'PDB Id(s)',
    description: 'One or more comma/space separated PDB ids.',
    hideIf: (v: { source: string }) => v.source !== 'pdb',
  }),
  alphafold: PD.Text('Q8W3K0', {
    label: 'UniProtKB AC(s)',
    description: 'One or more comma/space separated ACs.',
    hideIf: (v: { source: string }) => v.source !== 'alphafold',
  }),
  url: PD.Text('', { label: 'URL', hideIf: (v: { source: string }) => v.source !== 'url' }),
};

/** The command's args of the form's values. */
export function loadArgs(v: PD.Values<typeof TunnelSourceParams>) {
  if (v.source === 'url') return { source: v.source, url: v.url };
  return { source: v.source, id: v.source === 'pdb' ? v.pdb : v.alphafold };
}

export const TunnelsSection = domView<StructViewContext>(({ ctx }) => {
  const form = new ParamsFormModel(TunnelSourceParams);
  const busy = new State(false);
  const load = async () => {
    busy.set(true);
    try {
      await ctx.viewer.run(Ids.loadTunnels, loadArgs(form.values.value));
    } finally {
      busy.set(false);
    }
  };
  return (
    <ViewStack>
      <div data-sb-ncbr-tunnels="">
        <ParamsForm form={form} />
        <ActionFooter action={{ label: 'Load Tunnels', run: () => void load() }} busy={busy} />
      </div>
    </ViewStack>
  );
});
