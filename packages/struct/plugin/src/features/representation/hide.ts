/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `representation.hide` and `representation.show` (plugin › Scene › Commands, Hide and show): the selection bar's Hide
// and its undo by hand. Hide is a style layer (a full transparency over the target, F-REPR: never a component); show
// takes back the hide layers at the target's place (so hide then show restores the same look), else clears a part of a
// wider hide with a `clear` layer. One step each: a group of the looks' layer commands. Composed by the selection
// feature (the default spec): the minimal one has no bar.

import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand, StructCommandReturn, StructResult } from '../../commands/types.js';
import { Changed, Unchanged } from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import { codedError } from '../../reporting/errors.js';
import type { ScriptExpression, Target, TargetInput } from '../../selection/types.js';
import type { StructFeatureContext } from '../../spec.js';
import { compileTarget } from '../component/index.js';
import { componentKey } from '../component/target.js';

declare module '../../commands/table.js' {
  interface StructCommandTable {
    /** The selection bar's Hide: the target made invisible as a transparency layer (its structures' looks). */
    'representation.hide': Cmd<{ target: TargetInput }>;
    /** Takes back what hid the target: its hide layers, else a `clear` over the part a wider hide covers. */
    'representation.show': Cmd<{ target: TargetInput }>;
  }
}

/** A hide's transparency: none of the target is drawn. */
const Hidden = 1;

export function hideCommands(ctx: StructFeatureContext): StructCommand[] {
  const { engine, targets } = ctx;

  /** The target with its live parts read now (a layer stores a query, never the live selection) and its structures. */
  const resolve = (input: TargetInput): { target: Target; structures: Ref[]; key: string } => {
    const r = targets.resolveLoci(input);
    const structures = [...r.loci].filter(([, l]) => !StructureElement.Loci.isEmpty(l)).map(([ref]) => ref);
    if (structures.length === 0) throw codedError('struct.target.not-found', 'The target selects nothing');
    const held = targets.snapshot(targets.readInput(input));
    if ('bundle' in held.select)
      throw codedError('struct.layer.bad-target', 'A layer holds a query, never atoms: write an element-level query');
    // a form only the target reader compiles (an address, around) is held compiled: a layer never needs the reader
    const type = compile(held.select);
    const select = type.name === 'expression' ? { expression: type.params as ScriptExpression } : held.select;
    return { target: { ...held, select }, structures, key: componentKey(type) };
  };

  const compile = (select: Target['select']) => compileTarget(engine, select, (a) => targets.compile(a));

  /** The hide layers (transparency, not `clear`) of a structure and whether they sit at `key`. */
  const hides = (structure: Ref) =>
    ctx.models.looks
      .layers(structure)
      .value.filter((l) => l.kind === 'transparency')
      .map((l) => ({
        ref: l.ref,
        clear: l.value === 'clear',
        key: componentKey(compile(l.target.select)),
      }));

  /** One step: the layer commands in a group joined by this run's signal (plugin › Commands, Runner). */
  const grouped = async (
    label: string,
    signal: AbortSignal,
    work: (run: (id: string, args: object) => Promise<void>) => Promise<void>,
  ): Promise<StructCommandReturn<unknown>> => {
    const r = await ctx.commands.group(
      label,
      (scope) =>
        work(async (id, args) => {
          const o = await (scope.run as (id: string, args: object) => Promise<StructResult>)(id, args);
          if (!o.ok) throw codedError(o.detail?.code ?? 'struct.layer.bad-value', o.message);
        }),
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
      return grouped('Hide', options.signal ?? signal, (run) =>
        run('representation.add-layer', { target, kind: 'transparency', value: Hidden }),
      );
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
      const { target, structures, key } = resolve(args.target);
      const own = structures.flatMap((s) => hides(s).filter((h) => h.key === key));
      // a wider hide covering a part of the target: a `clear` over the target
      const wider = structures.filter((s) => hides(s).some((h) => !h.clear && h.key !== key));
      if (own.length === 0 && wider.length === 0) return Unchanged('Nothing hides it');
      return grouped('Show', options.signal ?? signal, async (run) => {
        for (const h of own) await run('representation.remove-layer', { ref: h.ref });
        if (wider.length)
          await run('representation.add-layer', {
            target: { ...target, structures: wider },
            kind: 'transparency',
            value: 'clear',
          });
      });
    },
  };

  return [hide, show];
}
