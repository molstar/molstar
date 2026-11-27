/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene's extension places (viewer › Places): the parts of a node's row (a badge, a value, an eye), each whose `when`
// holds for the node (asked in the places model), drawn before the row's own eye; a part whose view throws draws
// nothing, said once.

import type { Child } from '@molstar/ui/dom';
import { getScope, onCleanup } from '@molstar/ui/dom';
import type { SceneNode } from '@molstar/struct-plugin';
import { mountPlace, placeEntries } from '../../places.js';
import type { SceneRowPart, StructViewContext } from '../../spec.js';

/** The row parts of `node` (viewer › Places, Scene row part), each its own element, mounted in the row's scope. */
export function rowParts(ctx: StructViewContext, node: SceneNode): Child {
  const parts = placeEntries<SceneRowPart>(ctx.viewer.places, 'scene-row-part', node);
  if (!parts.length) return null;
  const scope = getScope()!;
  return parts.map((p) => {
    const el = document.createElement('span');
    el.setAttribute('data-struct-row-part', p.id);
    el.style.display = 'contents';
    const partCtx = Object.assign(Object.create(ctx) as StructViewContext, { node });
    onCleanup(mountPlace(ctx.plugin, p.id, p.view, el, partCtx, scope));
    return el;
  });
}
