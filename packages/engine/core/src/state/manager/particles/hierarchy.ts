/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { setSubtreeVisibility } from '@molstar/engine/behavior/static/state';
import type { PluginContext } from '@molstar/engine/context';
import { PluginComponent } from '../../component.js';
import { PluginStateObject as SO } from '../../objects.js';
import { trackObjectRefs } from '../object-refs.js';
import {
  buildParticleHierarchy,
  ParticleHierarchy,
  type ParticleHierarchyRef,
  type ParticleListRef,
} from './hierarchy-state.js';

export class ParticleHierarchyManager extends PluginComponent {
  private state = {
    syncedTree: this.dataState.tree,
    notified: false,

    hierarchy: ParticleHierarchy(),
    selection: void 0 as ParticleListRef | undefined,
  };

  /** the cells of the hierarchy's root objects (particle lists): their representations are only looked for below them */
  private roots = trackObjectRefs(this, this.plugin.state.data, (o) => SO.Particle.List.is(o));

  readonly behaviors = {
    selection: this.ev.behavior({
      hierarchy: this.current,
      list: this.selection,
    }),
  };

  private get dataState() {
    return this.plugin.state.data;
  }

  get current() {
    this.sync(false);
    return this.state.hierarchy;
  }

  get selection() {
    this.sync(false);
    return this.state.selection;
  }

  private sync(notify: boolean) {
    if (!notify && this.dataState.inUpdate) return;

    if (this.state.syncedTree === this.dataState.tree) {
      if (notify && !this.state.notified) {
        this.state.notified = true;
        this.behaviors.selection.next({ hierarchy: this.state.hierarchy, list: this.state.selection });
      }

      return;
    }

    this.state.syncedTree = this.dataState.tree;

    // without any root object and an empty hierarchy, the walk over the whole state could only find nothing new
    if (this.roots.size === 0 && this.state.hierarchy.refs.size === 0) return;

    const update = buildParticleHierarchy(this.plugin.state.data, this.current);
    if (!update.changed) {
      return;
    }

    const { hierarchy } = update;

    this.state.hierarchy = hierarchy;
    if (!this.state.selection) {
      this.state.selection = hierarchy.lists[0];
    } else {
      this.state.selection = hierarchy.refs.has(this.state.selection.cell.transform.ref)
        ? (hierarchy.refs.get(this.state.selection.cell.transform.ref) as ParticleListRef)
        : hierarchy.lists[0];
    }

    if (notify) {
      this.state.notified = true;
      this.behaviors.selection.next({ hierarchy, list: this.state.selection });
    } else {
      this.state.notified = false;
    }
  }

  setCurrent(list?: ParticleListRef) {
    this.state.selection = list || this.state.hierarchy.lists[0];
    this.behaviors.selection.next({ hierarchy: this.state.hierarchy, list: list || this.state.hierarchy.lists[0] });
  }

  remove(refs: (ParticleHierarchyRef | string)[], canUndo?: boolean) {
    if (refs.length === 0) return;
    const deletes = this.plugin.state.data.build();
    for (const r of refs) deletes.delete(typeof r === 'string' ? r : r.cell.transform.ref);
    return deletes.commit({ canUndo: canUndo ? 'Remove' : false });
  }

  toggleVisibility(refs: ReadonlyArray<ParticleHierarchyRef>, action?: 'show' | 'hide') {
    if (refs.length === 0) return;

    const isHidden = action !== void 0 ? (action === 'show' ? false : true) : !refs[0].cell.state.isHidden;
    for (const c of refs) {
      setSubtreeVisibility(this.dataState, c.cell.transform.ref, isHidden);
    }
  }

  /** The transform is fetched here: a plugin without particles does not carry it */
  async addRepresentation(ref: ParticleListRef, type: string) {
    const { ParticlesRepresentation3D } = await import('@molstar/engine/state/transforms/particles/representation');
    const update = this.dataState
      .build()
      .to(ref.cell)
      .apply(ParticlesRepresentation3D, { type: { name: type, params: {} } });

    return update.commit({ canUndo: 'Add Representation' });
  }

  constructor(private plugin: PluginContext) {
    super();

    this.subscribe(plugin.state.data.events.changed, (e) => {
      if (e.inTransaction || plugin.behaviors.state.isAnimating.value) return;
      this.sync(true);
    });

    this.subscribe(plugin.behaviors.state.isAnimating, (isAnimating) => {
      if (!isAnimating && !plugin.behaviors.state.isUpdating.value) this.sync(true);
    });
  }
}

export namespace ParticleHierarchyManager {
  export function getRepresentationTypes(plugin: PluginContext, pivot: ParticleListRef | undefined) {
    return pivot?.cell.obj?.data
      ? plugin.representation.particles.registry.getApplicableTypes(pivot.cell.obj?.data!)
      : plugin.representation.particles.registry.types;
  }
}
