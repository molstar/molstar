/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Adam Midlik <midlik@gmail.com>
 */

import { EveryLoci, isEmptyLoci, Loci } from '@molstar/model/model/loci';
import { Structure, StructureElement } from '@molstar/model/model/structure';
import type { PluginContext } from '@molstar/engine/context';
import { Representation } from '@molstar/graphics/repr/representation';
import type { ButtonsType, ModifiersKeys } from '@molstar/core/util/input/input-observer';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { shallowEqual } from '@molstar/core/util/object';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { StatefulPluginComponent } from '../component.js';
import type { StructureSelectionManager } from './structure/selection.js';
import type { Vec2, Vec3 } from '@molstar/core/math/linear-algebra';

export { InteractivityManager };

interface InteractivityManagerState {
  props: PD.ValuesFor<InteractivityManager.Params>;
}

// TODO: make this customizable somewhere?
const DefaultInteractivityFocusOptions = {
  minRadius: 6,
  extraRadius: 6,
  durationMs: 250,
};

export type InteractivityFocusLociOptions = typeof DefaultInteractivityFocusOptions;

class InteractivityManager extends StatefulPluginComponent<InteractivityManagerState> {
  readonly lociSelects: InteractivityManager.LociSelectManager;
  readonly lociHighlights: InteractivityManager.LociHighlightManager;
  /**
   * Representations whose clicks are their owner's: what a tool draws outside the state tree (a clipping gizmo, a
   * preview) and handles itself. Their clicks do not reach `behaviors.interaction.click` (focus on click, select, the
   * host's click events); the canvas' own `interaction.click` still has them, and hover is untouched (highlight,
   * labels).
   */
  readonly clickOwners = new InteractivityManager.ClickOwners();

  private _props = PD.getDefaultValues(InteractivityManager.Params);

  readonly events = {
    propsUpdated: this.ev(),
  };

  get props(): Readonly<InteractivityManagerState['props']> {
    return { ...this.state.props };
  }

  setProps(props: Partial<InteractivityManager.Props>) {
    const old = this.props;
    const _new = { ...this.state.props, ...props };
    if (shallowEqual(old, _new)) return;

    this.updateState({ props: _new });
    this.lociSelects.setProps(_new);
    this.lociHighlights.setProps(_new);
    this.events.propsUpdated.next(void 0);
  }

  dispose() {
    super.dispose();
    this.lociSelects.dispose();
    this.lociHighlights.dispose();
  }

  constructor(
    readonly plugin: PluginContext,
    props: Partial<InteractivityManager.Props> = {},
  ) {
    super({ props: { ...PD.getDefaultValues(InteractivityManager.Params), ...props } });

    this.lociSelects = new InteractivityManager.LociSelectManager(plugin, this._props);
    this.lociHighlights = new InteractivityManager.LociHighlightManager(plugin, this._props);
  }
}

namespace InteractivityManager {
  /** Who owns a representation's clicks (`InteractivityManager.clickOwners`) */
  export class ClickOwners {
    private readonly owners: ((repr: Representation.Any) => boolean)[] = [];

    /** The representations `owns` says are a tool's: their clicks are its own until the returned removal */
    claim(owns: (repr: Representation.Any) => boolean): () => void {
      this.owners.push(owns);
      return () => {
        const i = this.owners.indexOf(owns);
        if (i >= 0) this.owners.splice(i, 1);
      };
    }

    owns(repr: Representation.Any | undefined): boolean {
      return !!repr && this.owners.some((o) => o(repr));
    }
  }

  export const Params = {
    granularity: PD.Select('residue', Loci.GranularityOptions, {
      label: 'Picking Level',
      description:
        'Controls if selections are expanded upon picking to whole residues, chains, structures, instances, or left as atoms and coarse elements',
    }),
  };
  export type Params = typeof Params;
  export type Props = PD.Values<Params>;

  export interface HoverEvent {
    current: Representation.Loci;
    buttons: ButtonsType;
    button: ButtonsType.Flag;
    modifiers: ModifiersKeys;
    page?: Vec2;
    position?: Vec3;
  }
  export interface DragEvent {
    current: Representation.Loci;
    buttons: ButtonsType;
    button: ButtonsType.Flag;
    modifiers: ModifiersKeys;
    pageStart: Vec2;
    pageEnd: Vec2;
  }
  export interface ClickEvent {
    current: Representation.Loci;
    buttons: ButtonsType;
    button: ButtonsType.Flag;
    modifiers: ModifiersKeys;
    page?: Vec2;
    position?: Vec3;
    /** When the press ended (`performance.now()`), the pick read after it. */
    time?: number;
    /** A finger's. */
    touch?: true;
  }

  /**
   * The `noRender` argument indicates that the action should only update the internal
   * data structure but not render anything user visible. For example, no ui update of
   * loci labels.
   *
   * This is useful because some actions require clearing any markings before
   * they can be applied.
   */
  export type LociMarkProvider = (
    loci: Representation.Loci,
    action: MarkerAction,
    /* test */ noRender?: boolean,
  ) => void;

  export abstract class LociMarkManager {
    protected providers: LociMarkProvider[] = [];
    protected sel: StructureSelectionManager;

    readonly props: Readonly<Props> = PD.getDefaultValues(Params);

    setProps(props: Partial<Props>) {
      Object.assign(this.props, props);
    }

    addProvider(provider: LociMarkProvider) {
      this.providers.push(provider);
    }

    removeProvider(provider: LociMarkProvider) {
      this.providers = this.providers.filter((p) => p !== provider);
      // TODO clear, then re-apply remaining providers
    }

    protected normalizedLoci(reprLoci: Representation.Loci, applyGranularity: boolean, alwaysConvertBonds = false) {
      const { loci, repr } = reprLoci;
      const granularity = applyGranularity ? this.props.granularity : undefined;
      return { loci: Loci.normalize(loci, granularity, alwaysConvertBonds), repr };
    }

    protected mark(current: Representation.Loci, action: MarkerAction, noRender = false) {
      if (!Loci.isEmpty(current.loci)) {
        for (const p of this.providers) p(current, action, noRender);
      }
    }

    dispose() {
      this.providers.length = 0;
      this.sel.dispose();
    }

    constructor(
      public readonly ctx: PluginContext,
      props: Partial<Props> = {},
    ) {
      this.sel = ctx.managers.structure.selection;
      this.setProps(props);
    }
  }

  //

  export class LociHighlightManager extends LociMarkManager {
    private prev: Representation.Loci[] = [];
    /** what `markTone` marked, its action's removal with it (a mark's tones: bits of their own, under the highlight) */
    private marked: { loci: Representation.Loci; remove: MarkerAction }[] = [];

    private isHighlighted(loci: Representation.Loci) {
      for (const p of this.prev) {
        if (Representation.Loci.areEqual(p, loci)) return true;
      }
      return false;
    }

    private addHighlight(loci: Representation.Loci) {
      this.mark(loci, MarkerAction.Highlight);
      this.prev.push(loci);
    }

    clearHighlights = (noRender = false) => {
      for (const p of this.prev) {
        this.mark(p, MarkerAction.RemoveHighlight, noRender);
      }
      this.prev.length = 0;
    };

    /**
     * Marks `current` in a mark's tone (the renderer's `markPrimaryColor` or `markSecondaryColor`, drawn under the
     * highlight and the select): its own bits, so a highlight comes and goes over it; cleared by `clearMarkTones`.
     */
    markTone(current: Representation.Loci, tone: 'primary' | 'secondary', applyGranularity = true) {
      const normalized = this.normalizedLoci(current, applyGranularity);
      const primary = tone === 'primary';
      this.mark(normalized, primary ? MarkerAction.MarkPrimary : MarkerAction.MarkSecondary);
      this.marked.push({
        loci: normalized,
        remove: primary ? MarkerAction.UnmarkPrimary : MarkerAction.UnmarkSecondary,
      });
    }

    clearMarkTones = (noRender = false) => {
      for (const m of this.marked) this.mark(m.loci, m.remove, noRender);
      this.marked.length = 0;
    };

    highlight(current: Representation.Loci, applyGranularity = true) {
      const normalized = this.normalizedLoci(current, applyGranularity);
      if (!this.isHighlighted(normalized)) {
        this.addHighlight(normalized);
      }
    }

    highlightOnly(current: Representation.Loci, applyGranularity = true) {
      const normalized = this.normalizedLoci(current, applyGranularity);
      if (!this.isHighlighted(normalized)) {
        if (Loci.isEmpty(normalized.loci)) {
          this.clearHighlights();
        } else {
          this.clearHighlights(true);
          this.addHighlight(normalized);
        }
      }
    }

    highlightOnlyExtend(current: Representation.Loci, applyGranularity = true) {
      const normalized = this.normalizedLoci(current, applyGranularity);
      if (StructureElement.Loci.is(normalized.loci)) {
        const range = this.ctx.selectionMode
          ? this.sel.tryGetRange(normalized.loci)
          : this.ctx.managers.structure.focus.tryGetRange(normalized.loci);
        const extended = {
          loci: range ?? normalized.loci,
          repr: normalized.repr,
        };
        if (!this.isHighlighted(extended)) {
          if (Loci.isEmpty(extended.loci)) {
            this.clearHighlights();
          } else {
            this.clearHighlights(true);
            this.addHighlight(extended);
          }
        }
      }
    }

    dispose() {
      super.dispose();
      this.prev.length = 0;
      this.marked.length = 0;
    }
  }

  //

  export class LociSelectManager extends LociMarkManager {
    toggle(current: Representation.Loci, applyGranularity = true) {
      if (Loci.isEmpty(current.loci)) return;

      const normalized = this.normalizedLoci(current, applyGranularity, true);

      if (StructureElement.Loci.is(normalized.loci)) {
        this.toggleSel(normalized);
      } else {
        super.mark(normalized, MarkerAction.Toggle);
      }
    }

    toggleExtend(current: Representation.Loci, applyGranularity = true) {
      if (Loci.isEmpty(current.loci)) return;

      const normalized = this.normalizedLoci(current, applyGranularity, true);
      if (StructureElement.Loci.is(normalized.loci)) {
        const loci = this.sel.tryGetRange(normalized.loci) || normalized.loci;
        this.toggleSel({ loci, repr: normalized.repr });
      }
    }

    select(current: Representation.Loci, applyGranularity = true) {
      const normalized = this.normalizedLoci(current, applyGranularity, true);
      if (StructureElement.Loci.is(normalized.loci)) {
        this.sel.modify('add', normalized.loci);
      }
      this.mark(normalized, MarkerAction.Select);
    }

    selectJoin(current: Representation.Loci, applyGranularity = true) {
      const normalized = this.normalizedLoci(current, applyGranularity, true);
      if (StructureElement.Loci.is(normalized.loci)) {
        this.sel.modify('intersect', normalized.loci);
      }
      this.mark(normalized, MarkerAction.Select);
    }

    selectOnly(current: Representation.Loci, applyGranularity = true) {
      const normalized = this.normalizedLoci(current, applyGranularity, true);
      if (StructureElement.Loci.is(normalized.loci)) {
        // only deselect for the structure of the given loci
        this.mark({ loci: Structure.Loci(normalized.loci.structure), repr: normalized.repr }, MarkerAction.Deselect);
        this.sel.modify('set', normalized.loci);
      }
      this.mark(normalized, MarkerAction.Select);
    }

    deselect(current: Representation.Loci, applyGranularity = true) {
      const normalized = this.normalizedLoci(current, applyGranularity, true);
      if (StructureElement.Loci.is(normalized.loci)) {
        this.sel.modify('remove', normalized.loci);
      }
      this.mark(normalized, MarkerAction.Deselect);
    }

    deselectAll() {
      this.sel.clear();
      this.mark({ loci: EveryLoci }, MarkerAction.Deselect);
    }

    deselectAllOnEmpty(current: Representation.Loci) {
      if (isEmptyLoci(current.loci)) this.deselectAll();
    }

    protected mark(current: Representation.Loci, action: MarkerAction.Select | MarkerAction.Deselect) {
      const { loci } = current;
      if (!Loci.isEmpty(loci)) {
        if (StructureElement.Loci.is(loci)) {
          // do a full deselect/select for the current structure so visuals that are
          // marked with granularity unequal to 'element' and join/intersect operations
          // are handled properly
          const selLoci = this.sel.getLoci(loci.structure);
          super.mark({ loci: Structure.Loci(loci.structure) }, MarkerAction.Deselect, !Loci.isEmpty(selLoci));
          super.mark({ loci: selLoci }, MarkerAction.Select);
        } else {
          super.mark(current, action);
        }
      }
    }

    private toggleSel(current: Representation.Loci) {
      if (this.sel.has(current.loci)) {
        this.sel.modify('remove', current.loci);
        this.mark(current, MarkerAction.Deselect);
      } else {
        this.sel.modify('add', current.loci);
        this.mark(current, MarkerAction.Select);
      }
    }
  }
}
