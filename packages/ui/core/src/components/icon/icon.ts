/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type IconProps, IconOnDemand } from './icon-on-demand.js';
import './set.js';

export { type AppIconNames, type IconGlyph, type IconName, registerIcons } from '../../icons.js';
export type { IconOrNode, IconProps, IconRef } from './icon-on-demand.js';

/**
 * A stroke icon by name (Lucide's, the library's mark, an app's registered glyph) or a glyph of the caller's, in
 * `currentColor`, sized by its context (styles §4.1) or `size`. A name not in the set nor registered draws `circle-help`,
 * warned once a name: an app that forgot to register still draws. A name can be any of the set, so this brings the whole
 * set; `Glyph` (`glyph.ts`) draws one icon without it, `IconOnDemand` a name whose set comes when it is needed.
 */
export function Icon(props: IconProps): SVGSVGElement {
  return IconOnDemand(props);
}
