/**
 * Copyright (c) 2024-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Adam Midlik <midlik@gmail.com>
 */

import { decodeColor } from '@molstar/mvs/helpers/utils';
import type { MVSNode } from '@molstar/mvs-builder/tree/mvs/mvs-tree';

/** The groups of one primitives shape: the node each was made for, and its size, color and tooltip where it has one. */
export class GroupManager {
  private current = -1;
  groupToNodeMap = new Map<number, MVSNode<'primitive'>>();
  sizes = new Map<number, number>();
  colors = new Map<number, number>();
  tooltips = new Map<number, string>();

  allocateSingle(node: MVSNode<'primitive'>) {
    const group = ++this.current;
    this.groupToNodeMap.set(group, node);
    return group;
  }

  allocateMany(node: MVSNode<'primitive'>, groups: number[]) {
    const newGroups = new Map<number, number>();
    const base = this.current;
    for (const g of groups) {
      if (newGroups.has(g)) continue;
      const group = base + newGroups.size + 1;
      this.groupToNodeMap.set(group, node);
      newGroups.set(g, group);
    }
    this.current += newGroups.size + 1;
    return newGroups;
  }

  updateColor(group: number, color?: string | null) {
    const c = decodeColor(color);
    if (typeof c === 'number') this.colors.set(group, c);
  }

  updateTooltip(group: number, tooltip?: string | null) {
    if (typeof tooltip === 'string') this.tooltips.set(group, tooltip);
  }

  updateSize(group: number, size?: number | null) {
    if (typeof size === 'number') this.sizes.set(group, size);
  }
}
