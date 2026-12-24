/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The entry of a button with an action of the app's own for `sizes.mjs`: no command, so no source of any.

import { Button } from '../src/components/button/button.js';

export const reset = () => Button({ action: { label: 'Reset', icon: 'refresh-cw', keys: 'mod+R', run: () => {} } });
