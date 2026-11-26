/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `representation.hide` and `representation.show` (plugin › Scene › Commands, Hide and show): the selection bar's Hide
// and its undo by hand. Hide is a style layer (a full transparency over the target, F-REPR: never a component); show
// takes back the hide layers at the target's place (so hide then show restores the same look), else clears a part of a
// wider hide that covers the target with a `clear` layer. One step each: the layer commands joined to the run. A hide's
// layer is a place of its own (the target as a one-part union), so it never replaces a layer of the person's; only
// layers of the hide's value count as hides. The representation feature's lazy chunk (its stubs in `index.ts`).

import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { StructCommand, StructResult } from '../../commands/types.js';
import { Changed, Unchanged } from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import { codedError } from '../../reporting/errors.js';
import type { ScriptExpression, Target, TargetInput } from '../../selection/types.js';
import type { StructFeatureContext } from '../../spec.js';
import { compileTarget } from '../component/index.js';
import { componentKey, lociOf } from '../component/target.js';

/** A hide's transparency: none of the target is drawn. */
const Hidden = 1;

export function hideCommands(ctx: StructFeatureContext): StructCommand[] {
  const { engine, targets } = ctx;

  /** The target with its live parts read now (a layer stores a query, never the live selection) and its structures. */
  const resolve = (input: TargetInput) => {
    const r = targets.resolveLoci(input);
    const structures = [...r.loci].filter(([, l]) => !StructureElement.Loci.isEmpty(l)).map(([ref]) => ref);
    if (structures.length === 0) throw codedError('struct.target.not-found', 'The target selects nothing');
    const held = targets.snapshot(targets.readInput(input));
    if ('bundle' in held.select)
      throw codedError('struct.layer.bad-target', 'A layer holds a query, never atoms: write an element-level query');
    // held compiled (a layer never needs the target reader) and as a one-part union: a place no other layer has
    const type = compile({ combine: 'union', of: [held.select] });
    const select = { expression: type.params as ScriptExpression };
    return { target: { ...held, select }, structures, loci: r.loci, key: componentKey(type) };
  };

  const compile = (select: Target['select']) => compileTarget(engine, select, (a) => targets.compile(a));

  /** The hide layers of a structure (a transparency at the hide's value, or a show's `clear`), their place and atoms. */
  const hides = (structure: Ref) =>
    ctx.models.looks
      .layers(structure)
      .value.filter((l) => l.kind === 'transparency' && (l.value === Hidden || l.value === 'clear'))
      .map((l) => {
        const type = compile(l.target.select);
        return { ref: l.ref, clear: l.value === 'clear', key: componentKey(type), type };
      });

  /**
   * The layer commands in one group joined by this run's signal: one step (plugin › Commands, Runner). A plain run of
   * them from this lane run would be refused (a lane run never waits for another, ui's commands §4.7).
   */
  const inGroup = async (label: string, signal: AbortSignal, runs: readonly (readonly [string, object])[]) => {
    const r = await ctx.commands.group(
      label,
      async (scope) => {
        for (const [id, args] of runs) {
          const o = await (scope.run as (id: string, args: object) => Promise<StructResult>)(id, args);
          if (!o.ok) throw codedError(o.detail?.code ?? 'struct.layer.bad-value', o.message);
        }
      },
      undefined,
      { signal },
    );
    if (!r.ok)
      throw codedError((r as { detail?: { code?: string } }).detail?.code ?? 'struct.layer.bad-value', r.message);
    return { ...Changed(label), label };
  };

  const params = () => ({ target: PD.Value<TargetInput>('selection') });

  const hide: StructCommand<{ target: TargetInput }> = {
    id: 'representation.hide',
    title: 'Hide',
    category: 'Representation',
    effect: 'commit',
    needs: ['look'],
    params,
    async run(args, _c, signal, options) {
      const { target, structures, key } = resolve(args.target);
      // hidden already where every structure has a hide at this place
      if (structures.every((s) => hides(s).some((h) => !h.clear && h.key === key)))
        return Unchanged('It is hidden already');
      return inGroup('Hide', options.signal ?? signal, [
        ['representation.add-layer', { target, kind: 'transparency', value: Hidden }],
      ]);
    },
  };

  const show: StructCommand<{ target: TargetInput }> = {
    id: 'representation.show',
    title: 'Show',
    category: 'Representation',
    effect: 'commit',
    needs: ['look'],
    params,
    async run(args, _c, signal, options) {
      const { target, structures, key, loci } = resolve(args.target);
      const own = structures.flatMap((s) => hides(s).filter((h) => h.key === key));
      // a wider hide that covers some of the target: a `clear` over the target
      const covers = (s: Ref) => {
        const data = ctx.models.scene.structureData(s);
        const atoms = loci.get(s);
        return hides(s).some(
          (h) =>
            !h.clear &&
            h.key !== key &&
            !!data &&
            !!atoms &&
            StructureElement.Loci.areIntersecting(lociOf(h.type, data), atoms),
        );
      };
      const wider = structures.filter(covers);
      if (own.length === 0 && wider.length === 0) return Unchanged('Nothing hides it');
      const runs: [string, object][] = own.map((h) => ['representation.remove-layer', { ref: h.ref }]);
      if (wider.length)
        runs.push([
          'representation.add-layer',
          { target: { ...target, structures: wider }, kind: 'transparency', value: 'clear' },
        ]);
      return inGroup('Show', options.signal ?? signal, runs);
    },
  };

  return [hide, show];
}
