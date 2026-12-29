/**
 * Copyright (c) 2024-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Arpit Agarwal <79632012+Aarpit688@users.noreply.github.com>
 */

import { createRoot } from 'react-dom/client';

/** Renders the element into the target. Returns a function that unmounts it. */
export function renderReact18(element: any, target: Element) {
  const root = createRoot(target);
  root.render(element);
  return () => root.unmount();
}
