/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The params the sentence does not hold (commands §5.3): the concise fold (`Expandable`, styles §8.5), closed by
// default, "2 changed" muted after its label; open, a params form whose edits go to the invocation (`set`), so the
// run, the preview and `check` see them.

import { derive } from '@molstar/core/reactive';
import { Color } from '@molstar/core/util/color';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { CommandInvocation } from '../../commands/invocation.js';
import type { ChangedOption } from '../../commands/sentence.js';
import { deepActiveElement, effect, focusables, onCleanup, Show, setAttr, setText, watch } from '../../dom/index.js';
import { state } from '../../state.js';
import { ParamsFormModel } from '../../forms/params-form.js';
import { Expandable } from '../expandable/expandable.js';
import { ParamsForm } from '../params/params-form.js';
import { classes } from './_generated/options-fold.module.css.js';

export function OptionsFold(props: { invocation: CommandInvocation<any> }) {
  const { invocation } = props;
  // The form's params change only when the command reshapes (not at each edit): the form is made again then.
  const shape = derive(
    invocation.state,
    (s) => ({ params: s.params, formOnly: s.formOnly }),
    (a, b) => a.params === b.params && a.formOnly === b.formOnly,
  );
  // Kept over a reshape (a provider picked in the form builds the params again, the form with them): the fold stays
  // open, and the control that had the focus (by its place among the form's) has it again.
  const open = state(false);
  let refocus = -1;
  return (
    <Show when={derive(shape, (x) => (x.formOnly.length ? x : undefined))}>
      {(x) => {
        let root: HTMLElement | undefined;
        onCleanup(() => {
          const at = root ? deepActiveElement(root.ownerDocument) : null;
          refocus = root && at && root.contains(at) ? focusables(root).indexOf(at as HTMLElement) : -1;
        });
        if (refocus >= 0) {
          const i = refocus;
          refocus = -1;
          queueMicrotask(() => {
            const to = root ? focusables(root)[i] : undefined;
            to?.focus({ preventScroll: true });
          });
        }
        const summary = document.createTextNode('');
        const trailing = (<span data-options-summary="">{summary}</span>) as HTMLElement;
        watch([invocation.options], () => {
          const changed = invocation.options.value.changed;
          setText(summary, changed.length ? `${changed.length} changed` : '');
          // what differs, whole, on the summary's tooltip
          setAttr(trailing, 'title', changed.length ? summarize(changed, x.params, x.formOnly.length) : undefined);
        });
        return (
          <div class={classes.fold} ref={(el: HTMLElement) => (root = el)}>
            <Expandable variant="concise" title="Options" trailing={trailing} open={open}>
              {() => {
                const own: PD.Params = {};
                for (const name of x.formOnly) own[name] = x.params[name];
                const form = new ParamsFormModel(own, invocation.options.value.values as PD.Values<PD.Params>, {
                  onChange: (values, name) => invocation.set(name, values[name]),
                });
                // Set from elsewhere (a command's own form, the assistant): the form shows it. Its own edits come back
                // as the values it holds already, key by key: no reload.
                effect(
                  derive(invocation.options, (o) => o.values),
                  (v) => {
                    const shown = form.values.value as Record<string, unknown>;
                    if (x.formOnly.some((k) => !Object.is(v[k], shown[k]))) form.load(v as PD.Values<PD.Params>);
                  },
                );
                return <ParamsForm form={form} />;
              }}
            </Expandable>
          </div>
        );
      }}
    </Show>
  );
}

/** "3 · size 0.4, color #ff0000": how many, and what differs from the defaults (or that none does). */
export function summarize(changed: readonly ChangedOption[], params: PD.Params, count: number): string {
  if (!changed.length) return `${count} at their defaults`;
  return changed.map((c) => `${c.label.toLowerCase()} ${formatValue(params[c.name], c.value)}`).join(', ');
}

function formatValue(param: PD.Any | undefined, value: unknown): string {
  if (param?.type === 'color' && typeof value === 'number') return Color.toHexStyle(value as Color);
  if (param?.type === 'select') return String(param.options.find((o) => o[0] === value)?.[1] ?? value);
  if (typeof value === 'boolean') return value ? 'on' : 'off';
  if (typeof value === 'number') return String(Math.round(value * 1000) / 1000);
  if (typeof value === 'string') return value.length > 24 ? `${value.slice(0, 24)}…` : value;
  return 'changed';
}
