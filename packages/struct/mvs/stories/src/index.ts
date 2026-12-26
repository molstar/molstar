/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The package's entry: importing it defines `<mvs-story>`. What it draws with is loaded as the first story comes near.

import { defineMvsStory } from './element.js';

export {
  defineMvsStory,
  type MvsStoryAttributes,
  type MvsStoryElement,
  type MvsStoryEventMap,
  type MvsStoryHandlers,
} from './element.js';

defineMvsStory();
