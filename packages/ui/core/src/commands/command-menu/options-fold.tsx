/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The params the sentence does not hold (commands §5.3): the concise fold (`Expandable`, styles §8.5), closed by
// default, "2 changed" muted after its label; open, the host's form of them (`options`), whose edits go to the invocation
// (`set`), so the run, the preview and `check` see them.

import { derive } from '@molstar/core/reactive';
import { Color } from '@molstar/core/util/color/color';
import { type CommandParams, type Field, type Fields, shownFields } from '../fields.js';
import type { CommandInvocation } from '../invocation.js';
import type { ChangedOption } from '../sentence.js';
import type { CommandMenuLabels } from './labels.js';
import type { CommandOptionsView } from './types.js';
import { deepActiveElement, focusables, onCleanup, setAttr, setText, Show, watch } from '../../dom/index.js';
import { state } from '../../state.js';
import { Expandable } from '../../components/expandable/expandable.js';
import { classes } from './_generated/options-fold.module.css.js';

export function OptionsFold(props: {
  labels: CommandMenuLabels;
  invocation: CommandInvocation<any>;
  /** The form's drawing (`CommandMenuProps.options`). */
  draw: CommandOptionsView;
}) {
  const { invocation, labels } = props;
  // The form's params change only when the command reshapes (not at each edit): the form is made again then.
  const shape = derive(
    invocation.state,
    (s) => ({
      takes: s.takes,
      params: s.params,
      formOnly: s.formOnly,
      // none of them says anything now (`Field.hideIf`): no fold
      some: shownFields(s.takes, s.formOnly, invocation.args()).length > 0,
    }),
    (a, b) => a.params === b.params && a.formOnly === b.formOnly && a.some === b.some,
  );
  // Kept over a reshape (a provider picked in the form builds the params again, the form with them): the fold stays
  // open, and the control that had the focus (by its place among the form's) has it again.
  const open = state(false);
  const sentence = derive(invocation.state, (s) => s.values);
  let refocus = -1;
  return (
    <Show when={derive(shape, (x) => (x.some ? x : undefined))}>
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
          setText(summary, changed.length ? labels.changed(changed.length) : '');
          // what differs, whole, on the summary's tooltip
          setAttr(trailing, 'title', changed.length ? summarize(changed, x.takes, labels) : undefined);
        });
        return (
          <div class={classes.fold} ref={(el: HTMLElement) => (root = el)}>
            <Expandable variant="concise" title={labels.options} trailing={trailing} open={open}>
              {() => {
                const own: CommandParams = Object.fromEntries(x.formOnly.map((name) => [name, x.params[name]]));
                return props.draw({
                  params: own,
                  // with the sentence's: an option may show by one of them
                  values: derive([invocation.options, sentence], (o, v) => ({ ...v, ...o.values })),
                  set: (name, value) => invocation.set(name, value as never),
                });
              }}
            </Expandable>
          </div>
        );
      }}
    </Show>
  );
}

/** "size 0.4, color #ff0000": what differs from the defaults. */
function summarize(changed: readonly ChangedOption[], takes: Fields, labels: CommandMenuLabels): string {
  return changed.map((c) => `${c.label.toLowerCase()} ${formatValue(takes[c.name], c.value, labels)}`).join(', ');
}

function formatValue(field: Field | undefined, value: unknown, labels: CommandMenuLabels): string {
  if (field?.kind === 'color' && typeof value === 'number') return Color.toHexStyle(value as Color);
  if (field?.kind === 'select') return String(field.options.find((o) => o.value === value)?.label ?? value);
  if (typeof value === 'boolean') return value ? labels.on : labels.off;
  if (typeof value === 'number') return String(Math.round(value * 1000) / 1000);
  if (typeof value === 'string') return value.length > 24 ? `${value.slice(0, 24)}…` : value;
  return labels.other;
}
