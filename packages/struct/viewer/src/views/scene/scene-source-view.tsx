/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A structure's own parts in Scene's inspector (viewer › Scene › Inspector › Source): its facts as plain rows, its
// source (type, model, hierarchy, custom properties). Drawn by `scene-inspector-view.tsx`'s node inspector.

import { derive } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { FactList, FactRow } from '@molstar/ui/components/field/fact-row';
import { FormGroup, FormGroupSection } from '@molstar/ui/components/field/row';
import { ParamsForm } from '@molstar/ui/forms/params/params-form';
import { For, Show } from '@molstar/ui/dom';
import { ViewHeading, ViewStack } from '@molstar/ui/components/view/blocks';
import { ViewRow } from '@molstar/ui/components/view/row';
import type { StructViewContext } from '../../spec.js';
import type { StructureSource } from './scene-source.js';

/** A structure's facts as plain rows. */
export function StructureFacts(props: { ctx: StructViewContext; id: string }) {
  const facts = props.ctx.plugin.models.scene.facts(props.id);
  const n = (v: number) => v.toLocaleString('en-US');
  return (
    <Show when={derive(facts, (f) => (f === 'pending' ? undefined : f))}>
      {(f) => (
        <FactList>
          <FactRow label="Atoms" value={n(f.atoms)} />
          <FactRow label="Residues" value={n(f.residues)} />
          <FactRow label="Chains" value={n(f.chains.length)} />
          <FactRow label="Entities" value={n(f.entities.length)} />
          {f.models > 1 ? <FactRow label="Models" value={n(f.models)} /> : null}
        </FactList>
      )}
    </Show>
  );
}

/** The words for a custom property's state (its row's description). */
const PropertyStates: Readonly<Record<string, string>> = {
  absent: 'Not computed',
  computing: 'Computing…',
  ready: 'Computed',
  failed: 'Failed',
};

/**
 * A structure's source (v5's Source panel, viewer › Scene › Inspector › Source): its type (the model, an assembly,
 * symmetry), the model of several, and its custom properties, each computed on a press.
 */
export function SourceView(props: { source: StructureSource }) {
  const { source } = props;
  return (
    <ViewStack gap="blocks">
      <ViewHeading>Source</ViewHeading>
      {/* the hierarchy, the type, the model and the properties on one pair of columns (viewer › Layout L2); Apply under
          its form */}
      <FormGroup>
        {source.hierarchy ? <ParamsForm form={source.hierarchy} /> : null}
        {source.hierarchy ? (
          <div class="msui-block" style="display: flex; justify-content: end;">
            <Button
              variant="ghost"
              size="sm"
              title="Apply the hierarchy preset"
              onClick={() => void source.applyHierarchy()}
            >
              Apply
            </Button>
          </div>
        ) : null}
        {source.type ? <ParamsForm form={source.type} /> : null}
        <For each={derive(source.model, (m) => (m ? [m] : []))} by={(m) => m}>
          {(m) => <ParamsForm form={m} />}
        </For>
        <Show when={derive(source.properties, (p) => (p.length ? p : undefined))}>
          {(rows) => (
            <FormGroupSection label="Custom properties">
              {rows.map((p) => (
                <>
                  <ViewRow
                    plain
                    label={p.label}
                    description={p.issue?.message ?? PropertyStates[p.state] ?? p.state}
                    trailing={
                      p.state === 'computing' ? null : (
                        <Button
                          variant="ghost"
                          size="xs"
                          rowState
                          title={`${p.state === 'ready' ? 'Compute again' : 'Compute'} ${p.label}`}
                          onClick={() => void source.compute(p.id)}
                        >
                          {p.state === 'ready' ? 'Apply' : 'Compute'}
                        </Button>
                      )
                    }
                  />
                  {p.form ? <ParamsForm form={p.form} /> : null}
                </>
              ))}
            </FormGroupSection>
          )}
        </Show>
      </FormGroup>
    </ViewStack>
  );
}
