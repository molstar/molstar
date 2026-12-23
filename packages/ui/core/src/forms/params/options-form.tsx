/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ReadonlyState } from '@molstar/core/reactive';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { CommandParams } from '../../commands/fields.js';
import { effect } from '../../dom/index.js';
import { formParams } from '../param-fields.js';
import { ParamsFormModel } from '../params-form.js';
import type { LegendDrawer } from './help.js';
import { ParamsForm } from './params-form.js';

/**
 * A form over values held elsewhere (params §5): `values` is what they are, `set` sends an edit there. The command menu's
 * Options fold is drawn by it (`CommandMenu`'s `options`, commands §5.3).
 */
export function OptionsForm(props: {
  /** What they are: core's params, or a command's fields. */
  params: CommandParams;
  values: ReadonlyState<Readonly<Record<string, unknown>>>;
  set(name: string, value: unknown): void;
  legend?: LegendDrawer;
}) {
  const { values } = props;
  const params = formParams(props.params);
  const form = new ParamsFormModel(params, values.value as PD.Values<PD.Params>, {
    onChange: (v, name) => props.set(name, v[name]),
  });
  // Set from elsewhere (a command's own form, the assistant): the form shows it. Its own edits come back as the values
  // it holds already, key by key: no reload.
  effect(values, (v) => {
    const shown = form.values.value as Record<string, unknown>;
    if (Object.keys(params).some((k) => !Object.is(v[k], shown[k]))) form.load(v as PD.Values<PD.Params>);
  });
  return <ParamsForm form={form} legend={props.legend} />;
}
