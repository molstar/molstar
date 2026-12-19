/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { PluginUIComponent } from '@molstar/plugin-ui-v5/base';

export class CustomToastMessage extends PluginUIComponent {
  render() {
    return (
      <>
        Custom <i>Toast</i> content. No timeout.
      </>
    );
  }
}
