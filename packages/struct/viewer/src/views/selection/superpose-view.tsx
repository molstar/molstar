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

import { derive } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { Expandable } from '@molstar/ui/components/expandable/expandable';
import { FormGroup } from '@molstar/ui/components/field/row';
import { Select } from '@molstar/ui/components/select/select';
import { rmsdWords } from '@molstar/struct-plugin/extension';
import { For, onCleanup, Show } from '@molstar/ui/dom';
import { ViewEmpty, ViewHeading } from '@molstar/ui/components/view/blocks';
import { ViewRow } from '@molstar/ui/components/view/row';
import { ChoiceRow } from '@molstar/ui/components/field/choice-row';
import { Row } from '@molstar/ui/components/field/row';
import {
  SuperposeListed,
  type SuperposeMethod,
  type SuperposeRow,
  type SuperposeSectionModel,
} from './superpose-model.js';

const part = (r: SuperposeRow) =>
  `${r.role === 'reference' ? 'reference' : r.role === 'moves' ? 'moves onto it' : 'left out'} · ${r.why}`;

/** A structure's row, and under it the pick of what it contributes (chains, ligands), labelled on the form's column. */
function StructureRow(props: { model: SuperposeSectionModel; row: SuperposeRow }) {
  const { model, row } = props;
  return (
    <>
      <ViewRow icon="box" label={row.label} description={part(row)} data-superpose="" />
      <Show when={row.options.length ? row : undefined}>
        {(r) => (
          <Row inset head="Contributes">
            <Select
              size="sm"
              options={r.options.map(([value, label]) => [value, label] as [string, string])}
              value={r.choice}
              onChange={(v) => model.choose(r.ref, v)}
              aria-label={`What ${r.label} contributes`}
              // a long pick ("Selection · 1 residue (22 atoms)") may be cut in the column: its whole text is the tooltip
              title={r.options.find(([value]) => value === r.choice)?.[1]}
            />
          </Row>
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
  const byChains = derive(model.method, (m) => m === 'by-chains');
  const atomsOption = derive(model.method, (m) => m === 'by-chains' || m === 'by-tm-align' || m === 'by-database');
  return (
    <FormGroup>
      <Show when={model.methods}>
        {(methods) => (
          <ChoiceRow
            inset
            label="Method"
            options={methods.map(({ value, label }) => [value, label] as const)}
            unavailable={Object.fromEntries(methods.flatMap((m) => (m.disabled ? [[m.value, m.disabled]] : [])))}
            value={model.method}
            onChange={(v) => model.method.set(v as SuperposeMethod)}
          />
        )}
      </Show>
      <Show when={derive(model.referenceOptions, (o) => (o.length > 1 ? o : undefined))}>
        {(options) => (
          <ChoiceRow
            inset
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
            <div data-pairs="">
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
          <div data-superposed="">
            <For each={model.superposed} by={(s) => s.structure}>
              {(s) => (
                <ViewRow
                  icon="superpose"
                  label={model.label(s.structure)}
                  description={
                    s.fits
                      ? rmsdWords(s)
                      : `Moved since: no longer on ${s.reference ? model.label(s.reference) : 'its reference'}`
                  }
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
      <Show when={derive(model.warnings, (w) => (w.length ? w : undefined))}>
        {(warnings) => (
          <div data-superpose-warnings="" role="status">
            {warnings.map((w) => (
              <ViewEmpty>{w}</ViewEmpty>
            ))}
          </div>
        )}
      </Show>
      <Show when={derive([byChains, atomsOption], (c, a) => c || a)}>
        {() => (
          <Expandable variant="concise" title="Options">
            {() => (
              <FormGroup>
                <Show when={byChains}>
                  {() => (
                    <ChoiceRow
                      inset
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
                    <ChoiceRow
                      inset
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
