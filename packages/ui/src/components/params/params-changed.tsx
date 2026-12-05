/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Show } from '../../dom/index.js';
import { classes } from './_generated/params-form.module.css.js';
import type { Place } from './params-place.js';

/**
 * A row's changed mark (F-LOOK-2): present while its value differs from the default, a button that puts the row back
 * (`ParamsFormModel.useDefault`). Named by the row's label, so assistive tech reads "Use default for Opacity".
 */
export function ChangedMark(props: { place: Place; label: string }) {
  const { place, label } = props;
  const path = place.path.slice(1);
  return (
    <Show when={place.form.isChanged(path)}>
      {() => (
        <button
          type="button"
          class={classes.changedMark}
          aria-label={place.labels.useDefaultOf(label)}
          data-tip={place.labels.useDefault}
          onClick={(e) => {
            e.stopPropagation();
            if (!place.form.disabledBy(path).value) place.form.useDefault(path);
          }}
        />
      )}
    </Show>
  );
}
