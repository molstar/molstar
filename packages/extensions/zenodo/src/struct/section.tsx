/** @jsxImportSource @molstar/ui/dom */
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Home's Zenodo section (the package's `_spec`, Viewer part): `ZenodoSectionModel` drawn. The record's form with Load
// Record (Enter runs it), then the record's line (its title quoted, as text: EC-229) with Clear, then the import form
// with Import File, or "No supported files". A chunk, loaded when the section first shows.

import { derive } from '@molstar/core/reactive';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { Button } from '@molstar/ui/components/button/button';
import { ParamsForm } from '@molstar/ui/forms/params/params-form';
import { domView, Show } from '@molstar/ui/dom';
import { ViewRow } from '@molstar/ui/components/view/row';
import { ViewStack } from '@molstar/ui/components/view/blocks';
import type { StructViewContext } from '@molstar/struct-viewer';
import { ZenodoSectionModel } from './section-model.js';

export const ZenodoSection = domView<StructViewContext>(({ ctx }) => {
  const model = new ZenodoSectionModel((id, args) => ctx.viewer.run(id, args));
  const noRecord = derive(model.record.values, (v) => !v.record.trim());
  return (
    <ViewStack>
      <Show when={derive(model.listing, (l) => !l)}>
        {() => (
          <div data-zenodo-record="">
            <ParamsForm form={model.record} />
            <ActionFooter
              action={{
                label: 'Load Record',
                reason: derive(noRecord, (none) => (none ? "Type a Zenodo record's id, DOI or link" : undefined)),
                run: () => void model.list(),
              }}
              busy={model.busy}
            />
          </div>
        )}
      </Show>
      <Show when={model.listing}>
        {(record) => (
          <div data-zenodo-listing="">
            <ViewRow
              icon="box"
              label={`Record ${record.id}: “${record.title}”`}
              trailing={
                <Button variant="ghost" size="xs" rowState onClick={() => model.clear()}>
                  Clear
                </Button>
              }
            />
          </div>
        )}
      </Show>
      <Show when={model.importForm}>
        {(form) =>
          model.empty.value ? (
            <p class="msui-muted msui-block">No supported files</p>
          ) : (
            <div data-zenodo-import="">
              <ParamsForm form={form} />
              <ActionFooter action={{ label: 'Import File', run: () => void model.load() }} busy={model.busy} />
            </div>
          )
        }
      </Show>
    </ViewStack>
  );
});
