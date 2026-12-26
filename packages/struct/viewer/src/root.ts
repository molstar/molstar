/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The viewer root's attribute, in a module with no imports: views read it while their modules load (their scoped
// styles), and `theme.ts` is inside the spec's import cycle (theme → spec → views), where it can still be unset.

/** The root's attribute: the viewer's styles reach no element outside it. */
export const ViewerRoot = 'data-struct-viewer';

/** What has the focus in the document or the shadow root `root` is in. */
export const focusedIn = (root: Node): Element | null =>
  (root.getRootNode() as Partial<DocumentOrShadowRoot>).activeElement ?? null;
