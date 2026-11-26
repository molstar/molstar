/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene's Focus group as data (viewer › Scene › Focus), headless: what is focused (`plugin.models.focus`) as its row
// (Frame again, Keep this view, Unfocus), and, as the earlier viewer's focus menu, what can be focused in the current
// structures: their ligands by name and their polymer chains, each a `focus.set`. The focus's options (the
// surroundings' radius, interactions, dimming the rest, framing) are a form in Scene's inspector, each change a
// `focus.set` of the same target with that option.

import { derive, listen, type ReadonlyState, State } from '@molstar/core/reactive';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import type { Ref, StructPlugin, StructResult, Target } from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';

/** The Focus group's picked row: what the inspector shows the focus's options for. */
export const FocusKey = 'focus:current';

/** What can be focused: a ligand (by its name) or a polymer chain of a structure. */
export interface FocusOffer {
  readonly key: string;
  readonly kind: 'ligand' | 'chain';
  readonly label: string;
  readonly facts: string;
  readonly target: Target;
}

/** The options of `focus.set` the inspector's form edits (its other params name the target). */
const Options = ['surroundings', 'showInteractions', 'dimRest', 'frame'] as const;

export interface SceneFocusHost {
  readonly plugin: StructPlugin;
  run(id: string, args?: object, options?: { gesture?: string }): Promise<StructResult>;
}

const molscriptResidue = (name: string) => `(sel.atom.atom-groups :residue-test (= atom.label_comp_id ${name}))`;

/** Whether the plugin focuses (the `focus` feature composed). */
export function hasFocus(plugin: StructPlugin): boolean {
  return plugin.commands.get('focus.set') !== undefined && !!plugin.models.focus;
}

/** What is focused, in words: the row's own label when a row focused it, else the target printed, else its counts. */
export function focusLabel(plugin: StructPlugin, target: Target, named?: ReadonlyMap<string, string>): string {
  const key = JSON.stringify(target.select);
  const own = named?.get(key);
  if (own) return own;
  const printed = plugin.targets.print(target);
  if (printed) return printed;
  const count = plugin.targets.resolve(target).count;
  return count.residues === 1 ? '1 residue' : `${count.residues.toLocaleString('en-US')} residues`;
}

/** The ligands and polymer chains of `structures`, from their facts (none while those are counted). */
export function focusOffers(plugin: StructPlugin, structures: readonly Ref[]): FocusOffer[] {
  const scene = plugin.models.scene;
  const many = structures.length > 1;
  const out: FocusOffer[] = [];
  for (const s of structures) {
    const facts = scene.facts(s).value;
    if (facts === 'pending') continue;
    const where = many ? `${scene.get(s)?.label ?? s} · ` : '';
    for (const l of facts.ligands) {
      out.push({
        key: `focus:${s}:ligand:${l.name}`,
        kind: 'ligand',
        label: l.label,
        facts: `${where}ligand${l.count > 1 ? ` · ${l.count}` : ''}`,
        target: { structures: [s], select: { query: molscriptResidue(l.name), language: 'molscript' } },
      });
    }
    const polymers = new Set(facts.entities.filter((e) => e.kind === 'polymer').map((e) => e.id));
    const entityLabel = new Map(facts.entities.map((e) => [e.id, e.label]));
    for (const c of facts.chains) {
      if (!polymers.has(c.entity)) continue;
      out.push({
        key: `focus:${s}:chain:${c.label}`,
        kind: 'chain',
        label: `Chain ${c.label}`,
        facts: `${where}${entityLabel.get(c.entity) ?? ''}`,
        target: { structures: [s], select: { address: c.id } },
      });
    }
  }
  return out;
}

/**
 * The focus's options as a form (viewer › Scene › Focus): `focus.set`'s own params for them, the current focus's
 * values; a change focuses the same target again with it. Undefined while nothing is focused.
 */
export class FocusOptionsModel {
  readonly form: ParamsFormModel;
  readonly #stop: () => void;
  #gesture: string | undefined;

  constructor(private readonly host: SceneFocusHost) {
    const def = host.plugin.commands.get('focus.set')!;
    const all = (def.params?.({} as never, {} as never) ?? {}) as PD.Params;
    const params: PD.Params = {};
    for (const k of Options) if (all[k]) params[k] = unwrap(all[k]);
    const focus = host.plugin.models.focus;
    this.form = new ParamsFormModel(params, (focus.current.value?.options ?? {}) as never, {
      onChange: (next, changed) => this.#set(changed, (next as Record<string, unknown>)[changed]),
    });
    this.#stop = listen(focus.current, () => {
      const c = focus.current.value;
      if (c) this.form.load(c.options as never);
    });
  }

  #set(key: string, value: unknown) {
    const c = this.host.plugin.models.focus.current.value;
    if (!c) return;
    void this.host.run(
      'focus.set',
      { target: c.target, ...c.options, [key]: value },
      this.#gesture ? { gesture: this.#gesture } : undefined,
    );
  }

  dispose() {
    this.#stop();
  }
}

/** A command's optional param as the form's: a value always there (the form fills its default). */
const unwrap = (p: PD.Any): PD.Any => ({ ...p, isOptional: false }) as PD.Any;

/**
 * The focus as the tree reads it: what is focused and its label (the rows remember the words of what they focused),
 * the offers of the current structures.
 */
export class SceneFocus {
  /** Labels of the targets the group's rows focused, by their address. */
  readonly #named = new Map<string, string>();
  readonly current: ReadonlyState<{ target: Target; label: string } | undefined>;
  readonly #tick = new State(0);

  constructor(private readonly host: SceneFocusHost) {
    const focus = host.plugin.models.focus;
    this.current = derive([focus.current, this.#tick], (c) =>
      c ? { target: c.target, label: focusLabel(host.plugin, c.target, this.#named) } : undefined,
    );
  }

  /** Focuses an offer, its words kept for the focused row. */
  focus(offer: FocusOffer) {
    this.#named.set(JSON.stringify(offer.target.select), offer.label);
    this.#tick.set(this.#tick.value + 1);
    return this.host.run('focus.set', { target: offer.target });
  }

  unfocus() {
    return this.host.run('focus.clear', {});
  }

  keep() {
    return this.host.run('focus.keep', {});
  }

  /** The camera to the focus again. */
  frame() {
    return this.host.run('camera.frame', { target: { select: { live: 'focus' } } });
  }
}
