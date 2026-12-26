/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ImportWords } from '@molstar/struct-plugin';

const Own = new Set(['@molstar/parts-extension', '@molstar/parts-extension/parts', '@molstar/struct-viewer/mount']);
const Features = '@molstar/struct-plugin/default';
const Panels = '@molstar/struct-viewer/ui';

export const PanelsInModule =
  "The panels are in the module, not in this script: import { mount, panels } from '…/build/view/molstar-view.js'";

const elsewhere: ImportWords = (names, from) =>
  `${names} is in ${from}, not in molstar's file: npm install ${from.split('/').slice(0, 2).join('/')}`;

/** How a page gets a package's `names` from the module of `molstar` it imports. */
export const moduleWords: ImportWords = (names, from) => {
  if (Own.has(from)) return `import { ${names} } from molstar's own file`;
  if (from === Features) return `const { ${names} } = await features(), features imported from molstar`;
  if (from === Panels) return `const { ${names} } = await panels(), panels imported from molstar`;
  return elsewhere(names, from);
};

/** The same of the plain script's global. */
export const scriptWords: ImportWords = (names, from) => {
  if (Own.has(from)) return `const { ${names} } = molstar`;
  if (from === Features) return `const { ${names} } = await molstar.features()`;
  if (from === Panels) return PanelsInModule;
  return elsewhere(names, from);
};
