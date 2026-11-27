/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A labelled field of a section's body (viewer › Visual language, L3 and L8): the label on the form's label column and
// the control beside it, on the section's inset. A long set of choices (long names, many) is a select here, never a
// strip that wraps to a tall block. The rows are those of one `FormGroup` (a section's body holds its rows in one).

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { Row } from '@molstar/ui/components/params/extra-controls';
import { Select } from '@molstar/ui/components/select/select';
import type { Child } from '@molstar/ui/dom';

/**
 * A labelled row of the form's columns, on the section's inset: a bare `FormGroup` row has no padding of its own (a
 * `ParamsForm` pads its rows, the group's other children, the `ViewRow`s, pad themselves).
 */
export function FieldRow(props: { label: string; children: Child }) {
  const el = (<Row head={props.label}>{props.children}</Row>) as HTMLElement;
  el.classList.add('msui-block');
  return el;
}

/** A choice in a labelled row (a select: it never wraps, whatever the width); `disabled` says why an option is out. */
export function Choice(props: {
  label: string;
  options: readonly (readonly [string, string])[];
  value: ReadonlyState<string | undefined>;
  onChange(value: string): void;
  title?: string;
  disabled?: Readonly<Record<string, string>>;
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
        {...(props.disabled ? { disabled: props.disabled } : {})}
      />
    </FieldRow>
  );
}
