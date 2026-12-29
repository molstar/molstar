/**
 * Copyright (c) 2021-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Arpit Agarwal <79632012+Aarpit688@users.noreply.github.com>
 */

import { PluginContext } from '@molstar/engine/context';
import type { PluginUISpec } from '@molstar/plugin-ui-v5/spec';
import type { StateTransformParameters } from '@molstar/plugin-ui-v5/state/common';

export class PluginUIContext extends PluginContext {
  readonly customParamEditors = new Map<string, StateTransformParameters.Class>();
  readonly customUIState: Record<string, any> = {};

  /** Unmounts the UI, set by `createPluginUI` if its `render` returns a function */
  unmountUI?: () => void;

  private initCustomParamEditors() {
    if (!this.spec.customParamEditors) return;

    for (const [t, e] of this.spec.customParamEditors) {
      this.customParamEditors.set(t.id, e);
    }
  }

  dispose(options?: { doNotForceWebGLContextLoss?: boolean }) {
    super.dispose(options);
    this.layout.dispose();

    const unmount = this.unmountUI;
    this.unmountUI = undefined;
    // deferred: a React component may dispose the plugin during its own unmount
    if (unmount) queueMicrotask(unmount);
  }

  constructor(public spec: PluginUISpec) {
    super(spec);

    this.initCustomParamEditors();
  }
}
