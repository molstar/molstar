/** @jsxImportSource @molstar/ui/dom */
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The inspector's Charges section (the package's `_spec`, Viewer part): the charge set the theme and the hover line
// read (v5's property's `typeId`), the file's sets by method; a pick runs `sb-ncbr.set-charge-set`, and every command
// (an undo too) reads the sets again. Shown for a structure whose file carries charges and what is under it (its `when`); a
// chunk, loaded when it first shows.

import { derive, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ParamsForm } from '@molstar/ui/forms/params/params-form';
import { domView, effect, onCleanup, Show } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import type { SceneNode } from '@molstar/struct-plugin';
import type { StructPanelContext } from '@molstar/struct-viewer';
import { type ChargeSet, SbNcbrCommandIds as Ids, structureOfNode } from './types.js';

export const ChargesSection = domView<StructPanelContext>(({ ctx }) => {
  const structure = derive(ctx.subject, (n) => structureOfNode(ctx.plugin, n as SceneNode | undefined));
  const sets = new State<readonly ChargeSet[] | undefined>(undefined);
  let asked = 0;
  const read = async (ref: string | undefined) => {
    const at = ++asked;
    if (!ref) return sets.set(undefined);
    const r = await ctx.viewer.run(Ids.chargeSets, { structure: ref });
    if (at === asked) sets.set(r.ok ? (r.value as readonly ChargeSet[]) : undefined);
  };
  effect(structure, (ref) => void read(ref));
  // read again after each command but its own read (a set from here, the palette, a host; an undo): the choice is
  // the one read
  onCleanup(
    ctx.plugin.on('command', (e) => {
      if (e.id !== Ids.chargeSets && e.result.ok) void read(structure.value);
    }),
  );
  const chosen = (list: readonly ChargeSet[] | undefined) =>
    `${list?.find((c) => c.current)?.id ?? list?.[0]?.id ?? ''}`;
  return (
    <div data-sb-ncbr-charges="">
      <Show when={sets}>
        {(list) => {
          const ref = structure.value;
          const options = list.map((c) => [`${c.id}`, c.method] as [string, string]);
          const form = new ParamsFormModel(
            { set: PD.Select(chosen(list), options, { label: 'Charge set' }) },
            undefined,
            {
              transactions: {
                begin: () =>
                  ctx.plugin.commands.transactions.begin<unknown>({
                    key: `sb-ncbr:${ref}/charge-set`,
                    read: derive(sets, chosen),
                    label: 'Charge set',
                    send: (set, o) => ctx.viewer.run(Ids.setChargeSet, { structure: ref, set: Number(set) }, o),
                  }),
              },
            },
          );
          return <ParamsForm form={form} />;
        }}
      </Show>
    </div>
  );
});
