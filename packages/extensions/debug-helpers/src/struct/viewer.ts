/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Settings section's view (the package's `_spec`, Viewer part; viewer › Settings): the eight options as a form, off,
// drawn from the options' own declaration (nothing of the plugin part or the graphics layer); a change is the command
// `debug-helpers.set`, which loads the part at the first one. A chunk. Written with the JSX runtime's `jsx` (a `.ts`
// module: the package's `./*` export maps `.ts` files only).

import { derive, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { ParamsForm } from '@molstar/ui/forms/params/params-form';
import { domView, onCleanup } from '@molstar/ui/dom';
import { jsx } from '@molstar/ui/dom/jsx-runtime';
import type { StructViewContext } from '@molstar/struct-viewer';
import { DebugCommandIds } from './ids.js';
import { DebugOptionParams, type DebugOptions, debugModelOf } from './options.js';

/** The section's view: the form, over the model once the plugin part is loaded (a command from elsewhere moves it). */
export const DebugSectionView = domView<StructViewContext>(({ ctx }) => {
  const { plugin } = ctx;
  // the options as the plugin part has them (their defaults before it is in)
  const now = new State<DebugOptions>(PD.getDefaultValues(DebugOptionParams) as DebugOptions);
  const form: ParamsFormModel<typeof DebugOptionParams> = new ParamsFormModel(DebugOptionParams, undefined, {
    transactions: {
      begin: (path) => {
        const key = path as keyof DebugOptions;
        return plugin.commands.transactions.begin<unknown>({
          key: `debug-helpers/${key}`,
          read: derive(now, (o) => o[key]),
          label: 'Debug helpers',
          send: (value, o) =>
            plugin.commands.run(
              DebugCommandIds.set,
              { ...form.values.value, [key]: value },
              { origin: 'person', ...o },
            ),
        });
      },
    },
  });
  let follow: { unsubscribe(): void } | undefined;
  const attach = () => {
    const model = debugModelOf(plugin.models);
    if (model && !follow)
      follow = model.options.subscribe((o: DebugOptions) => {
        now.set(o);
        form.load(o);
      });
  };
  attach();
  // loaded by the first change: followed from then on
  const loaded = plugin.extensions.list.subscribe(attach);
  onCleanup(() => {
    loaded.unsubscribe();
    follow?.unsubscribe();
  });
  return jsx(ParamsForm, { form });
});
