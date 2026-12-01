/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Settings section's view (the package's `_spec`, Viewer part; viewer › Settings): the eight options as a form, off,
// each change the command `debug-helpers.set` (the plugin part loads when the section is first shown). A chunk. Written
// with the JSX runtime's `jsx` (a `.ts` module: the package's `./*` export maps `.ts` files only).

import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { domView, onCleanup } from '@molstar/ui/dom';
import { jsx } from '@molstar/ui/dom/jsx-runtime';
import type { StructViewContext } from '@molstar/struct-viewer';
import { DebugHelpersId, DebugCommandIds } from './ids.js';
import { debugModelOf } from './plugin.js';
import { DebugOptionParams, type DebugOptions } from './helpers.js';

/** The section's view: the form over the model the plugin part keeps. */
export const DebugSectionView = domView<StructViewContext>(({ ctx }) => {
  const { plugin } = ctx;
  const form = new ParamsFormModel(DebugOptionParams, undefined, {
    onChange: (values: DebugOptions) => void plugin.commands.run(DebugCommandIds.set, values, { origin: 'person' }),
  });
  let gone = false;
  let follow: { unsubscribe(): void } | undefined;
  void plugin.extensions.load(DebugHelpersId).then((r) => {
    const model = r.ok && !gone ? debugModelOf(plugin.models) : undefined;
    // the form shows what is drawn (a command from elsewhere moves it too)
    follow = model?.options.subscribe((o: DebugOptions) => form.load(o));
  });
  onCleanup(() => {
    gone = true;
    follow?.unsubscribe();
  });
  return jsx(ParamsForm, { form });
});
