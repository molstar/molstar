/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { type Child, deepActiveElement, effect, Show } from '../../dom/index.js';
import { Row } from './extra-controls.js';
import { type FieldBinding, within } from './field-binding.js';
import { Toggle } from './params-fields.js';
import { ExpandButton } from './params-folds.js';
import type { Place } from './params-place.js';

/**
 * A switched row (params spec §2): its label and a switch on one row and, while on, its settings behind a sliders button
 * after it, opening as rows a level deeper under the row; off, the button is gone and the rows are not drawn. The shape
 * of an on/off mapped param and of a group switched by its boolean (`PD.Group`'s `switchedBy`). Turned off while the focus
 * is in its rows (a command, an undo), the focus goes to its switch (dom §7).
 */
export function SwitchControl(props: {
  label: string;
  labelId: string;
  head: Child;
  place: Place;
  /** The row's binding (its edit's gesture). */
  binding: FieldBinding;
  on: ReadonlyState<boolean>;
  /** Writes the switch (the fold is closed as it turns off). */
  set(on: boolean): void;
  /** The rows behind the button; none: a switch alone. */
  settings?: () => Child;
  /** Open while searching (a match among its rows). */
  force?: ReadonlyState<boolean>;
}) {
  const { on, place, settings } = props;
  const open = place.form.fold(`${place.path}#params`);
  const toggle: FieldBinding<boolean> = within(props.binding, {
    value: on,
    set: (v) => {
      props.set(v);
      if (!v) open.set(false);
    },
  });
  const shown = props.force ? derive([open, props.force], (o, f) => o || f) : open;
  const row = (
    <Row head={props.head}>
      <Toggle binding={toggle} labelId={props.labelId} />
      {settings ? (
        <Show when={on}>
          {() => (
            <ExpandButton
              open={shown}
              label={place.labels.settingsOf(props.label)}
              onClick={() => open.set(!open.value)}
            />
          )}
        </Show>
      ) : null}
    </Row>
  ) as HTMLElement;
  if (!settings) return row;
  let rows: HTMLElement | undefined;
  // Before the rows go (a binding made before their Show's, at its depth: run first): the focus inside them goes to the
  // switch.
  effect(on, (v) => {
    if (v || !rows) return;
    const active = deepActiveElement(rows.ownerDocument);
    if (active && rows.contains(active)) row.querySelector<HTMLElement>('[role=switch]')?.focus();
  });
  return (
    <>
      {row}
      <Show when={derive([on, shown], (a, b) => a && b)} reveal>
        {() => {
          const el = settings() as HTMLElement;
          rows = el;
          return el;
        }}
      </Show>
    </>
  );
}
