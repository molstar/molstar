/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A section of a form's generated rows and an app's own `Row`s (styles §5), for its story and its browser case.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ParamsFormModel } from '../../params-form.js';
import { state } from '../../../state.js';
import { Button } from '../../../components/button/button.js';
import { Select } from '../../../components/select/select.js';
import { FormGroup, Row } from '../../../components/field/row.js';
import { NumberField } from '../../../components/field/number-field.js';
import { ParamsForm } from '../params-form.js';

/** Every kind of control a line under its row may follow: some rows disabled with why, one with an error. */
function drawn() {
  const form = new ParamsFormModel({
    style: PD.Select('outline', PD.arrayToOptions(['outline', 'surface']), { label: 'Style' }),
    count: PD.Numeric(3, {}, { label: 'Count' }),
    size: PD.Numeric(1, { min: 0, max: 4, step: 0.1 }, { label: 'Size' }),
    title: PD.Text('One', { label: 'Title' }),
    shown: PD.Boolean(true, { label: 'Shown' }),
    place: PD.Vec3([1, 2, 3] as never, {}, { label: 'Place' }),
    notes: PD.Text('', { label: 'Notes', multiline: true }),
    more: PD.Group({ depth: PD.Numeric(1, {}, { label: 'Depth' }) }, { label: 'More', isFlat: true }),
  } as PD.Params);
  for (const path of ['count', 'shown', 'place', 'notes', 'more/depth']) form.disable(path, 'Follows the preset.');
  form.setError('title', 'Another item has this title.');
  return form;
}

export function RowsTogether() {
  const unit = state('one');
  const width = state<number | undefined>(2);
  return (
    <div class="msui-surface">
      <FormGroup>
        <Row head={<span>Unit</span>}>
          <Select
            size="sm"
            options={[
              ['one', 'One'],
              ['two', 'Two'],
            ]}
            value={unit}
            onChange={(v) => unit.set(v)}
            aria-label="Unit"
          />
        </Row>
        <ParamsForm form={drawn()} />
        <Row
          head={<span>Width</span>}
          note="Half of it at the ends."
          // after the value, at the column's end (`end`): its reset
          end={
            <Button size="xs" variant="ghost" icon="rotate-ccw" title="Reset the width" onClick={() => width.set(2)} />
          }
        >
          <NumberField value={width} unit="Å" aria-label="Width" onChange={(v) => width.set(v)} />
        </Row>
        <Row head={<span>Read as</span>}>
          <span class="msui-value">Two strands</span>
        </Row>
      </FormGroup>
    </div>
  );
}
