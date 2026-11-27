/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Superpose's body (viewer › Selection › Panel, Superpose): the method and the reference as labelled selects, a row per
// structure with what it contributes (a chain or a ligand picked from its list, its selection), the pairs of the atom
// picks, the results with Put back, and the options (how residues are paired, which atoms) folded under "Options", as
// v5 folds them. One form's columns (`FormGroup`): every label on one column. All state is `SuperposeSectionModel`'s.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { Expandable } from '@molstar/ui/components/expandable/expandable';
import { Row } from '@molstar/ui/components/params/extra-controls';
import { FormGroup } from '@molstar/ui/components/params/params-form';
import { Select } from '@molstar/ui/components/select/select';
import { type Child, For, onCleanup, Show } from '@molstar/ui/dom';
import { ViewHeading, ViewRow } from '@molstar/ui/shell/view-frame';
import {
  SuperposeListed,
  type SuperposeMethod,
  type SuperposeRow,
  type SuperposeSectionModel,
} from './superpose-model.js';

const part = (r: SuperposeRow) =>
  `${r.role === 'reference' ? 'reference' : r.role === 'moves' ? 'moves onto it' : 'left out'} · ${r.why}`;

/**
 * A labelled row of the form's columns, on the section's inset: a bare `FormGroup` row has no padding of its own (a
 * `ParamsForm` pads its rows, the group's other children, the `ViewRow`s, pad themselves).
 */
function FieldRow(props: { label: string; children: Child }) {
  const el = (<Row head={props.label}>{props.children}</Row>) as HTMLElement;
  el.style.paddingInline = 'var(--msui-inner)';
  return el;
}

/** A structure's row, and under it the pick of what it contributes (chains, ligands), labelled on the form's column. */
function StructureRow(props: { model: SuperposeSectionModel; row: SuperposeRow }) {
  const { model, row } = props;
  return (
    <>
      <ViewRow icon="box" label={row.label} description={part(row)} data-superpose="" />
      <Show when={row.options.length ? row : undefined}>
        {(r) => (
          <FieldRow label="Contributes">
            <Select
              size="sm"
              options={r.options.map(([value, label]) => [value, label] as [string, string])}
              value={r.choice}
              onChange={(v) => model.choose(r.ref, v)}
              aria-label={`What ${r.label} contributes`}
            />
          </FieldRow>
        )}
      </Show>
    </>
  );
}

/** A choice of two or more in a labelled row of the form's columns (a select: it never wraps, whatever the width). */
function Choice(props: {
  label: string;
  options: readonly (readonly [string, string])[];
  value: ReadonlyState<string | undefined>;
  onChange(value: string): void;
  title?: string;
}) {
  return (
    <FieldRow label={props.label}>
      <Select
        size="sm"
        options={props.options.map(([value, label]) => [value, label] as [string, string])}
        value={derive(props.value, (v) => v ?? '')}
        onChange={props.onChange}
        aria-label={props.label}
        {...(props.title ? { title: props.title } : {})}
      />
    </FieldRow>
  );
}

export function SuperposeBody(props: { model: SuperposeSectionModel }) {
  const { model } = props;
  // its chains and ligands are read while the section is open
  model.watch(true);
  onCleanup(() => model.watch(false));
  const byChains = derive(model.method, (m) => m === 'by-chains');
  const atomsOption = derive(model.method, (m) => m === 'by-chains' || m === 'by-tm-align' || m === 'by-database');
  return (
    <FormGroup>
      <Show when={model.methods}>
        {(methods) => (
          <Choice
            label="Method"
            options={methods.map(({ value, label }) => [value, label] as const)}
            value={model.method}
            onChange={(v) => model.method.set(v as SuperposeMethod)}
          />
        )}
      </Show>
      <Show when={derive(model.referenceOptions, (o) => (o.length > 1 ? o : undefined))}>
        {(options) => (
          <Choice
            label="Reference"
            title="the others move onto it"
            options={options}
            value={derive(model.referenceOptions, (o) => o[0]?.[0])}
            onChange={(v) => model.reference.set(v)}
          />
        )}
      </Show>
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
      <Show when={derive([byChains, atomsOption], (c, a) => c || a)}>
        {() => (
          <Expandable variant="flat" title="Options">
            {() => (
              <FormGroup>
                <Show when={byChains}>
                  {() => (
                    <Choice
                      label="Pair residues by"
                      options={[
                        ['sequence', 'Sequence alignment'],
                        ['order', 'Residue order'],
                      ]}
                      value={derive(model.alignSequences, (v) => (v ? 'sequence' : 'order'))}
                      onChange={(v) => model.alignSequences.set(v === 'sequence')}
                    />
                  )}
                </Show>
                <Show when={atomsOption}>
                  {() => (
                    <Choice
                      label="Atoms"
                      options={[
                        ['trace', 'C-alpha trace'],
                        ['all', 'All atoms'],
                      ]}
                      value={derive(model.traceOnly, (v) => (v ? 'trace' : 'all'))}
                      onChange={(v) => model.traceOnly.set(v === 'trace')}
                    />
                  )}
                </Show>
              </FormGroup>
            )}
          </Expandable>
        )}
      </Show>
    </FormGroup>
  );
}
