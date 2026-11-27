/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Superpose's body (viewer › Selection › Superpose): the method, each structure's contribution (the reference first,
// a press makes one the reference), the results with Put back. All state is `SuperposeSectionModel`'s.

import { derive } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { For, Show } from '@molstar/ui/dom';
import { ViewRow } from '@molstar/ui/shell/view-frame';
import { SuperposeListed, SuperposeMethods, type SuperposeSectionModel } from './superpose-model.js';

export function SuperposeBody(props: { model: SuperposeSectionModel }) {
  const { model } = props;
  return (
    <>
      <Segmented
        options={SuperposeMethods.map(([value, label]) => ({ value, label }))}
        value={model.method}
        label="Method"
      />
      <Show when={derive(model.method, (m) => m === 'by-chains' || m === 'by-tm-align' || m === 'by-database')}>
        {() => (
          <Segmented
            options={[
              { value: true, label: 'C-alpha trace' },
              { value: false, label: 'All atoms' },
            ]}
            value={model.traceOnly}
            label="Atoms"
          />
        )}
      </Show>
      <div class="msui-list" data-superpose="">
        <For
          each={derive([model.rows, model.showAllStructures], (rows, all) =>
            all ? rows : rows.slice(0, SuperposeListed),
          )}
          by={(r) => `${r.ref}:${r.role}:${r.why}`}
        >
          {(row) => (
            <ViewRow
              icon="box"
              label={row.label}
              description={`${row.role === 'reference' ? 'reference' : row.role === 'moves' ? 'moves onto it' : 'left out'} · ${row.why}`}
              trailing={
                row.role === 'moves' ? (
                  <Button variant="ghost" size="xs" rowState onClick={() => model.reference.set(row.ref)}>
                    Reference
                  </Button>
                ) : undefined
              }
            />
          )}
        </For>
        <Show
          when={derive([model.rows, model.showAllStructures], (rows, all) =>
            !all && rows.length > SuperposeListed ? rows.length : undefined,
          )}
        >
          {(n) => (
            <Button variant="ghost" size="xs" onClick={() => model.showAllStructures.set(true)}>
              {`Show all (${n})`}
            </Button>
          )}
        </Show>
        <For each={model.superposed} by={(s) => s.structure}>
          {(s) => (
            <ViewRow
              icon="superpose"
              label={model.label(s.structure)}
              description={`RMSD ${s.rmsd.toFixed(2)} Å`}
              trailing={
                <Button variant="ghost" size="xs" onClick={() => void model.unsuperpose(s.structure)}>
                  Put back
                </Button>
              }
            />
          )}
        </For>
      </div>
    </>
  );
}
