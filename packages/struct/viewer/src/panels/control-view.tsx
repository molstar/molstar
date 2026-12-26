/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A value as a control of ui's (viewer › Hosts › Controls alone): its kind says which, no params form with it.

import { derive } from '@molstar/core/reactive';
import type { StructValue, ValueChoice, ValueLimits } from '@molstar/struct-plugin';
import { parseColor } from '@molstar/ui/components/color/color-picker';
import { FormGroup, Row } from '@molstar/ui/components/field/row';
import { Slider } from '@molstar/ui/components/field/slider';
import { Icon } from '@molstar/ui/components/icon/icon';
import { Select } from '@molstar/ui/components/select/select';
import { ColorButton } from '@molstar/ui/components/swatches/color-button';
import { Switch } from '@molstar/ui/components/switch/switch';
import { type Child, domView, Show } from '@molstar/ui/dom';
import { defineStyles } from '@molstar/ui/styles/registry';
import { ViewerRoot } from '../root.js';
import type { ControlContext } from './control.js';

defineStyles(
  'struct-viewer/control',
  `@layer msui.components {
  /* alone in the page's element, the page's edges are its edges, and what the label leaves is the control's */
  [${ViewerRoot}][data-struct-panel][data-struct-panel='control'] {
    padding-inline: 0;
  }
  .msui-struct-control {
    --msui-inner: 0px;
    --msui-label: 0px;
    min-width: 0;
    margin: 0;
    padding: 0;
    border: 0;
  }
  [data-struct-control][disabled] [data-control] {
    opacity: 0.5;
  }
  /* beside a page's own words a swatch is a control, not a row's mark */
  [data-struct-control='color'] {
    --msui-icon-sm: 18px;
    --msui-control-height: 24px;
  }
  [data-control-trouble] {
    display: inline-flex;
    flex: none;
    margin-inline-start: var(--msui-space-1);
    color: var(--msui-text-muted);
  }
  [data-control] {
    display: flex;
    flex: 1;
    align-items: center;
    min-width: 0;
  }
}`,
);

type Drawn = { readonly value: StructValue<any, any>; readonly name: string };

function NumberControl({ value, name }: Drawn) {
  return (
    <Show when={value.limits}>
      {({ min, max, step }: ValueLimits) => (
        <Slider
          value={value.value}
          onChange={value.onChange}
          gesture={value.gesture}
          min={min}
          max={max}
          step={step}
          several={derive([value.value, value.status], (v, s) => v === undefined && s !== 'absent')}
          {...(value.unit ? { unit: value.unit } : {})}
          aria-label={name}
        />
      )}
    </Show>
  );
}

const ColorControl = ({ value, name }: Drawn) => (
  <ColorButton
    label={name}
    value={derive(value.value, (hex) => (hex === undefined ? 0 : (parseColor(hex) ?? 0)))}
    onChange={(c) => value.onChange(c)}
    gesture={value.gesture}
    several={derive(value.value, (hex) => hex === undefined)}
    severalText="No one color"
    busy={value.busy}
    failed={value.failed}
  />
);

const SwitchControl = ({ value, name }: Drawn) => (
  <Switch
    on={derive(value.value, (on) => on === true)}
    onChange={(on) => void value.set(on)}
    busy={value.busy}
    aria-label={name}
  />
);

const ChoiceControl = ({ value, name }: Drawn) => (
  <Show when={derive(value.choices, (all) => ({ all }))}>
    {({ all }: { all: readonly ValueChoice[] }) => (
      <Select
        size="sm"
        placement="below"
        aria-label={name}
        options={all.map((c) => (c.group ? [c.value, c.label, c.group] : [c.value, c.label]))}
        value={derive(value.value, (v) => v ?? '')}
        placeholder={derive(value.value, (v) => v ?? '—')}
        onChange={(v) => void value.set(v)}
      />
    )}
  </Show>
);

const Kinds: Readonly<Record<StructValue['kind'], (of: Drawn) => Child>> = {
  number: NumberControl,
  color: ColorControl,
  boolean: SwitchControl,
  choice: ChoiceControl,
};

export const ControlView = domView<ControlContext>(({ ctx }) => {
  const { value, compact } = ctx;
  const label = ctx.label ?? value.label;
  const Kind = Kinds[value.kind];
  const isAbsent = derive(value.status, (s) => s === 'absent');
  // why it is disabled, or what it could not be: under its row, or beside it where it is alone
  const trouble = derive([value.status, value.message], (s, m) => (s === 'absent' || s === 'failed' ? m : undefined));
  const control = (
    <span data-control="" data-tip={compact ? value.message : undefined}>
      <Kind value={value} name={label} />
      {compact ? (
        <Show when={trouble}>
          {(why: string) => (
            <span data-control-trouble="" data-tip={why}>
              <Icon name="triangle-alert" />
            </span>
          )}
        </Show>
      ) : undefined}
    </span>
  );
  return (
    <fieldset
      // (the class: a page's `fieldset {}` stops at it, ui styles §9)
      class="msui-struct-control"
      data-struct-control={value.kind}
      disabled={isAbsent}
      aria-label={label}
      aria-description={trouble}
    >
      {compact ? (
        control
      ) : (
        <FormGroup>
          <Row head={label} note={value.message}>
            {control}
          </Row>
        </FormGroup>
      )}
    </fieldset>
  );
});
