/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `representation.hide` and `representation.show` (plugin › Scene › Commands, Hide and show): the selection bar's Hide
// and its undo by hand. Hide is a style layer (a full transparency over the target, F-REPR: never a component); show
// takes the hides back from the target: one that lies in it goes, a wider one keeps its rest (its place less the
// target), so what lay under a hide shows as it was. One step each: the layer commands joined to the run. A hide's
// layer is a place of its own (the target as a one-part union), so it never replaces a layer of the person's; only
// layers marked as hide's (`role: 'hide'`) count as hides, never a person's transparency of the same value. The representation feature's lazy chunk (its stubs in `index.ts`).

import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { CommandRuns } from '../../commands/lazy.js';
import type { StructCommand, StructResult } from '../../commands/types.js';
import { Changed, Unchanged } from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import { codedError } from '../../reporting/errors.js';
import type { ScriptExpression, Target, TargetInput } from '../../selection/types.js';
import type { StructFeatureContext } from '../../spec.js';
import { compileTarget } from '../component/index.js';
import { isCovered } from '../look/layers.js';
import { componentKey, lociOf } from '../component/target.js';
import { nodeWords, targetWords } from '../../commands/step-words.js';

/** A hide's transparency: none of the target is drawn. */
const Hidden = 1;

export function hideRuns(ctx: StructFeatureContext): CommandRuns {
  const { engine, targets } = ctx;

  /**
   * The target with its live parts read now (a layer stores a query, never the live selection), and per structure
   * its place: a query, a one-part union (a place no other layer has) with its key. Exact atoms (a pick's bundle) are
   * each structure's own element-level query (the reader's `asQuery`, as a layer writes them).
   */
  const resolve = (input: TargetInput) => {
    // the live parts read first: a selection of other kinds only says why (hide reads atoms: plugin › Selection › A
    // selection of any kind; a volume hides from its node)
    const q = targets.asQuery(targets.readInput(input));
    const r = targets.resolveLoci(input);
    const structures = [...r.loci].filter(([, l]) => !StructureElement.Loci.isEmpty(l)).map(([ref]) => ref);
    if (structures.length === 0) throw codedError('struct.target.not-found', 'The target selects nothing');
    const place = (held: Target) => {
      // held compiled (a layer never needs the target reader) and as a one-part union
      const type = compile({ combine: 'union', of: [held.select] });
      const select = { expression: type.params as ScriptExpression };
      return { target: { ...held, select }, key: componentKey(type) };
    };
    const shared = q.per ? undefined : place(q.target);
    const parts = structures.map((structure) => {
      const own = q.per?.get(structure);
      const p = own ? place(own) : shared!;
      return { structure, target: { ...p.target, structures: [structure] } as Target, key: p.key };
    });
    return { parts, loci: r.loci };
  };

  /** Parts of the same place as one run: its structures together. */
  const byPlace = (parts: readonly { structure: Ref; target: Target; key: string }[]) => {
    const out = new Map<string, { target: Target; structures: Ref[] }>();
    for (const p of parts) {
      const g = out.get(p.key);
      if (g) g.structures.push(p.structure);
      else out.set(p.key, { target: p.target, structures: [p.structure] });
    }
    return [...out.values()].map((g) => ({ ...g.target, structures: g.structures }));
  };

  const compile = (select: Target['select']) => compileTarget(engine, select, (a) => targets.compile(a));

  /** The hide layers of a structure (a `clear` one: an older session's show), their place and atoms. */
  const hides = (structure: Ref) =>
    // the engine's layers: a hide decides on what is there, never on a value being dragged
    ctx.models.looks
      .committedLayers(structure)
      .value.filter(
        (l) => l.kind === 'transparency' && l.role === 'hide' && (l.value === Hidden || l.value === 'clear'),
      )
      .map((l) => {
        const type = compile(l.target.select);
        return { ref: l.ref, id: l.id, clear: l.value === 'clear', key: componentKey(type), type, target: l.target };
      });

  /**
   * The layer commands in one group joined by this run's signal: one step (plugin › Commands, Runner). A plain run of
   * them from this lane run would be refused (a lane run never waits for another, ui's commands §4.7).
   */
  /**
   * What a hide or show acted on, in the person's words (the status toast's, plugin › Commands › Results): the
   * selection's words ("A 23–38 · 16 residues"; beside other kinds its atoms' count, "16 residues"), else the target's.
   */
  const words = (target: TargetInput) => {
    const sel = (
      ctx.models as { selection?: { summary: { value: { atoms?: string; others?: string; label: string } } } }
    ).selection;
    const s = sel?.summary.value;
    if (target === 'selection' && s?.atoms) return s.others ? s.atoms : s.label;
    return targetWords(target, nodeWords(ctx.models.scene));
  };

  const inGroup = async (
    label: string,
    signal: AbortSignal,
    runs: readonly (readonly [string, object])[],
    message = label,
  ) => {
    const r = await ctx.commands.group(
      label,
      async (scope) => {
        for (const [id, args] of runs) {
          // quiet: the hide or show says what it did, once (its layer runs are no status lines of their own)
          const o = await (scope.run as (id: string, args: object, o: object) => Promise<StructResult>)(id, args, {
            quiet: true,
          });
          if (!o.ok) throw codedError(o.detail?.code ?? 'struct.layer.bad-value', o.message);
        }
      },
      undefined,
      { signal },
    );
    if (!r.ok)
      throw codedError((r as { detail?: { code?: string } }).detail?.code ?? 'struct.layer.bad-value', r.message);
    return { ...Changed(message), label };
  };

  const hide: StructCommand<{ target: TargetInput }>['run'] = async (args, _c, signal, options) => {
    const { parts } = resolve(args.target);
    // hidden already where every structure has a hide at its place, and nothing later draws some of it again
    const hidden = (p: (typeof parts)[number]) => {
      const h = hides(p.structure).find((x) => !x.clear && x.key === p.key);
      if (!h) return false;
      const layers = ctx.models.looks.committedLayers(p.structure).value;
      const at = layers.findIndex((l) => l.id === h.id);
      return !isCovered(engine, ctx.models.scene.structureData(p.structure), layers, at);
    };
    if (parts.every(hidden)) return Unchanged('It is hidden already');
    const what = words(args.target);
    return inGroup(
      `Hide ${what}`,
      options.signal ?? signal,
      byPlace(parts).map((target) => [
        'representation.add-layer',
        { target, kind: 'transparency', value: Hidden, role: 'hide' },
      ]),
      // a hide is a transparency layer at 100 %: said so, with Undo (the status toast's)
      `Hidden: ${what}, transparency 100 %`,
    );
  };

  const show: StructCommand<{ target: TargetInput }>['run'] = async (args, _c, signal, options) => {
    const { parts, loci } = resolve(args.target);
    const runs: [string, object][] = [];
    for (const { structure, target, key } of parts) {
      const data = ctx.models.scene.structureData(structure);
      const atoms = loci.get(structure);
      const all = hides(structure).map((h) => ({ ...h, atoms: data && lociOf(h.type, data) }));
      const meets = (h: (typeof all)[number]) =>
        h.key === key || (!!h.atoms && !!atoms && StructureElement.Loci.areIntersecting(h.atoms, atoms));
      if (!all.some((h) => !h.clear && meets(h))) continue;
      for (const h of all) {
        if (!meets(h)) continue;
        if (h.key === key || StructureElement.Loci.isSubset(atoms!, h.atoms!)) {
          runs.push(['representation.remove-layer', { ref: h.ref }]);
        } else if (!h.clear) {
          // (one list however many parts are shown)
          const { select } = h.target;
          const of = 'combine' in select && select.combine === 'subtract' ? select.of : [select];
          const rest = { structures: [structure], select: { combine: 'subtract', of: [...of, target.select] } };
          runs.push(['representation.update-layer', { ref: h.ref, target: rest }]);
        }
      }
    }
    if (!runs.length) return Unchanged('Nothing hides it');
    const what = words(args.target);
    return inGroup(`Show ${what}`, options.signal ?? signal, runs, `Shown: ${what}`);
  };

  return { 'representation.hide': hide, 'representation.show': show } as unknown as CommandRuns;
}
