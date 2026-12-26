/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene's extension places (viewer › Places): the parts of a node's row (a badge, a value, an eye), each whose `when`
// holds for the node (asked in the places model), drawn before the row's own eye; a part whose view throws draws
// nothing, said once.

import { listen, type ReadonlyState } from '@molstar/core/reactive';
import type { Child } from '@molstar/ui/dom';
import { getScope, onCleanup } from '@molstar/ui/dom';
import type { SceneNode } from '@molstar/struct-plugin';
import { placeEntries } from '../../menu-rows.js';
import { mountPlace } from '../../places.js';
import type { PanelContext } from '../../panels/panel.js';
import type { SceneRowPart, StructPanelContext } from '../../spec.js';

/**
 * The row parts of `node` (viewer › Places, Scene row part), each its own element, mounted in the row's scope. A part
 * whose `when` returns a state is followed: the parts are asked again when it changes (EC-40).
 */
export function rowParts(ctx: PanelContext, node: SceneNode): Child {
  const scope = getScope()!;
  const partCtx = Object.assign(Object.create(ctx) as StructPanelContext, { node });
  let mounted: (() => void)[] = [];
  let stops: (() => void)[] = [];
  const host = document.createElement('span');
  host.style.display = 'contents';
  const draw = () => {
    for (const u of mounted) u();
    for (const s of stops) s();
    // the states the parts' `when` returned: `shown` gives its own two first (its entries' version, the owners), which a
    // row part, never lazy, does not follow
    const followed: ReadonlyState<unknown>[] = [];
    let n = 0;
    const parts = placeEntries<SceneRowPart>(ctx.viewer.places, 'scene-row-part', node, (st) => {
      if (n++ >= 2) followed.push(st);
    });
    mounted = [];
    host.replaceChildren(
      ...parts.map((p) => {
        const el = document.createElement('span');
        el.setAttribute('data-struct-row-part', p.id);
        el.style.display = 'contents';
        mounted.push(mountPlace(ctx.plugin, p.id, p.view, el, partCtx, scope));
        return el;
      }),
    );
    stops = followed.map((st) => listen(st, draw));
    return parts.length > 0 || followed.length > 0;
  };
  onCleanup(() => {
    for (const u of mounted) u();
    for (const s of stops) s();
  });
  return draw() ? host : null;
}
