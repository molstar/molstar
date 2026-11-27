/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Superpose's body (viewer › Selection › Panel, Superpose): the method (each greyed with why), its options, the reference, a
// row per structure with what it contributes (a chain or a ligand picked from its list, its selection), the pairs of
// the atom picks, the results with Put back. All state is `SuperposeSectionModel`'s.

import { derive } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { Select } from '@molstar/ui/components/select/select';
import { For, onCleanup, Show } from '@molstar/ui/dom';
import { ViewHeading, ViewRow } from '@molstar/ui/shell/view-frame';
import { SuperposeListed, type SuperposeRow, type SuperposeSectionModel } from './superpose-model.js';

const part = (r: SuperposeRow) =>
  `${r.role === 'reference' ? 'reference' : r.role === 'moves' ? 'moves onto it' : 'left out'} · ${r.why}`;

/** A structure's row, and under it the pick of what it contributes (chains, ligands). */
function StructureRow(props: { model: SuperposeSectionModel; row: SuperposeRow }) {
  const { model, row } = props;
  return (
    <>
      <ViewRow icon="box" label={row.label} description={part(row)} />
      <Show when={row.options.length ? row : undefined}>
        {(r) => (
          <ViewRow
            plain
            label={`What ${r.label} contributes`}
            content={
              <Select
                size="sm"
                options={r.options.map(([value, label]) => [value, label] as [string, string])}
                value={r.choice}
                onChange={(v) => model.choose(r.ref, v)}
                aria-label={`What ${r.label} contributes`}
              />
            }
          />
        )}
      </Show>
    </>
  );
}

export function SuperposeBody(props: { model: SuperposeSectionModel }) {
  const { model } = props;
  // its chains and ligands are read while the section is open
  model.watch(true);
  onCleanup(() => model.watch(false));
  return (
    <>
      <Show when={model.methods}>
        {(methods) => (
          <Segmented
            options={methods.map(({ value, label, disabled }) => ({ value, label, ...(disabled ? { disabled } : {}) }))}
            value={model.method}
            label="Method"
          />
        )}
      </Show>
      <Show when={derive(model.method, (m) => m === 'by-chains')}>
        {() => (
          <Segmented
            options={[
              { value: true, label: 'Sequence alignment' },
              { value: false, label: 'Residue order' },
            ]}
            value={model.alignSequences}
            label="Pair residues by"
          />
        )}
      </Show>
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
      <Show when={derive(model.referenceOptions, (o) => (o.length > 1 ? o : undefined))}>
        {(options) => (
          <ViewRow
            plain
            label="Reference"
            description="the others move onto it"
            content={
              <Select
                size="sm"
                options={options.map(([value, label]) => [value, label] as [string, string])}
                value={options[0][0]}
                onChange={(v) => model.reference.set(v)}
                aria-label="Reference"
              />
            }
          />
        )}
      </Show>
      <div class="msui-list" data-superpose="">
        <For
          each={derive([model.rows, model.showAllStructures], (rows, all) =>
            all ? rows : rows.slice(0, SuperposeListed),
          )}
          by={(r) => `${r.ref}:${r.role}:${r.why}:${r.options.length}:${r.choice}`}
        >
          {(row) => <StructureRow model={model} row={row} />}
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
      </div>
      <Show when={derive(model.pairs, (p) => (p.length ? p : undefined))}>
        {(pairs) => (
          <>
            <ViewHeading>Pairs</ViewHeading>
            <div class="msui-list" data-pairs="">
              {pairs.map((p) => (
                <ViewRow
                  icon={<span data-point-number="">{String(p.n)}</span>}
                  label={p.names.map((n) => n ?? '—').join(' ↔ ')}
                  description={derive(model.pairColumns, (c) => c.join(' ↔ '))}
                />
              ))}
            </div>
          </>
        )}
      </Show>
      <Show when={derive(model.superposed, (s) => (s.length ? s : undefined))}>
        {() => (
          <div class="msui-list" data-superposed="">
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
        )}
      </Show>
    </>
  );
}
