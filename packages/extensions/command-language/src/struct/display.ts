/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { StructureElement } from '@molstar/model/model/structure';
import type { Ref } from '@molstar/struct-plugin';
import type { Command, RepType } from '../language/ir.js';
import { RepTypes } from '../language/ir.js';
import { atomCount, compactExpression, lociOfExpression, polymerAtoms } from './atoms.js';
import { atomsTarget, HostFailure, type Ops, type TreeComponent, type Where } from './ops.js';
import { MolstarReps, repTypeOf } from './reps.js';

// PyMOL's per-atom show flags on Struct*'s components (_spec §5.2): the tree is the truth, read at each command; the
// command is set algebra on atoms, written back through `component.*` and `representation.*` in the group. The
// console's own components (one per structure and type, in the names model's `display`) grow and shrink; another
// (a preset's, the person's) showing only hidden types loses the atoms in place, and one showing other types too gives
// up the hidden type's representation, its remaining atoms moving to the console's component.

type Loci = StructureElement.Loci;

interface Shown {
  readonly component: TreeComponent;
  /** The console's own, and its type. */
  readonly own?: RepType;
  /** What it shows, in the IR's words; types PyMOL has no word for are left out. */
  readonly types: readonly RepType[];
  /** Mol* types it shows that PyMOL has no word for (carbohydrates, labels). */
  readonly other: readonly string[];
  readonly loci: Loci;
}

function shownOf(ops: Ops, w: Where): Shown[] {
  const display = ops.names.value.display;
  return ops.components(w.ref).map((component) => {
    const own = display[component.ref];
    const types: RepType[] = [];
    const other: string[] = [];
    for (const r of component.representations) {
      const t = own ?? repTypeOf(r.type, r.params.type?.params as { visuals?: string[] } | undefined);
      if (t) {
        if (!types.includes(t)) types.push(t);
      } else other.push(r.type);
    }
    return { component, ...(own ? { own } : {}), types, other, loci: ops.componentAtoms(component, w.data) };
  });
}

const union = (xs: readonly Loci[], parent: StructureElement.Loci['structure']) =>
  xs.reduce((a, b) => StructureElement.Loci.union(a, b), StructureElement.Loci.none(parent));

/** The representations that draw polymers only. */
const PolymerTypes: ReadonlySet<RepType> = new Set(['cartoon', 'putty', 'tube', 'backbone']);

/** The component's representation of a type, as the type asks (licorice sticks, a wireframe mesh, a tube). */
export async function addRepresentation(
  ops: Ops,
  structure: Ref,
  component: Ref,
  type: RepType,
  words?: string,
): Promise<void> {
  const rep = MolstarReps[type];
  await ops.ensureNames({ representations: [rep.type] });
  await ops.run('representation.set', {
    // the selection as written names the step ("Show chain A as ball & stick"), not the console's component
    target: { structures: [structure], select: { node: component }, ...(words ? { label: words } : {}) },
    type: rep.type,
    ...(rep.typeParams ? { params: rep.typeParams } : {}),
  });
  if (!rep.sizeTheme) return;
  const made = ops
    .components(structure)
    .find((c) => c.ref === component)
    ?.representations.find((r) => r.type === rep.type);
  if (made) await ops.run('representation.update', { ref: made.ref, path: 'sizeTheme', value: rep.sizeTheme });
}

/** Adds atoms to the console's component of a type, making it when there is none. */
async function addOwn(
  ops: Ops,
  w: Where,
  shown: readonly Shown[],
  type: RepType,
  atoms: Loci,
  words?: string,
): Promise<void> {
  // What another component shows as this type already: not drawn twice. A polymer representation takes the polymer
  // only (`show cartoon` after a load: the waters and the ligand left, PyMOL draws nothing more; Mol* would refuse).
  const others = shown.filter((x) => !x.own && x.types.includes(type)).map((x) => x.loci);
  const drawn = PolymerTypes.has(type) ? polymerAtoms(atoms) : atoms;
  const todo = others.length ? StructureElement.Loci.subtract(drawn, union(others, w.data)) : drawn;
  if (!atomCount(todo)) return;
  const own = shown.find((x) => x.own === type);
  if (own) {
    await ops.run('component.modify', { ref: own.component.ref, by: 'union', target: atomsTarget(w.ref, todo) });
    return;
  }
  const made = await ops.run<{ ref: Ref }>('component.add', {
    target: atomsTarget(w.ref, todo),
    label: type,
    structures: [w.ref],
  });
  const ref = made.value?.ref;
  if (!ref) throw new HostFailure(`Could not make a component for ${type}.`);
  ops.names.update({ display: { ...ops.names.value.display, [ref]: type } });
  await addRepresentation(ops, w.ref, ref, type, words);
}

/** Takes atoms out of what shows a type: the console's component, and the others (in place, or by splitting). */
async function hideType(ops: Ops, w: Where, type: RepType, atoms: Loci): Promise<number> {
  let changed = 0;
  for (const x of shownOf(ops, w)) {
    if (!x.types.includes(type) || !StructureElement.Loci.areIntersecting(x.loci, atoms)) continue;
    const gone = StructureElement.Loci.intersect(x.loci, atoms);
    const keep = StructureElement.Loci.subtract(x.loci, atoms);
    if (x.own || (x.types.length === 1 && !x.other.length)) {
      // Shows only this type: the atoms leave the component; one left empty goes.
      if (!atomCount(keep)) await ops.run('component.remove', { ref: x.component.ref });
      else
        await ops.run('component.modify', { ref: x.component.ref, by: 'subtract', target: atomsTarget(w.ref, gone) });
    } else {
      // Shows other types too: it gives up this one; its atoms not hidden keep it in the console's component.
      for (const r of x.component.representations) {
        if (repTypeOf(r.type, r.params.type?.params as { visuals?: string[] } | undefined) === type) {
          await ops.run('representation.remove', { ref: r.ref });
        }
      }
      if (atomCount(keep)) await addOwn(ops, w, shownOf(ops, w), type, keep);
    }
    changed++;
  }
  return changed;
}

/** The types that draw atoms: ChimeraX draws each atom as one of them. */
const AtomTypes: readonly RepType[] = ['sticks', 'ball-and-stick', 'spheres', 'lines', 'points', 'ellipsoids'];

/** The atoms of a set that are drawn as atoms now. */
const drawnAsAtoms = (shown: readonly Shown[], w: Where, atoms: Loci) =>
  StructureElement.Loci.intersect(
    union(
      shown.filter((x) => x.types.some((t) => AtomTypes.includes(t))).map((x) => x.loci),
      w.data,
    ),
    atoms,
  );

/** `show atoms`: those not drawn yet, each in its style. */
async function showAtoms(ops: Ops, w: Where, words: string): Promise<void> {
  let left = StructureElement.Loci.subtract(w.loci, drawnAsAtoms(shownOf(ops, w), w, w.loci));
  const styles = ops.names.value.styles[w.ref] ?? [];
  for (const { style, atoms } of [...styles].reverse()) {
    const own = StructureElement.Loci.intersect(left, lociOfExpression(atoms, w.data));
    await addOwn(ops, w, shownOf(ops, w), style, own, words);
    left = StructureElement.Loci.subtract(left, own);
  }
  await addOwn(ops, w, shownOf(ops, w), 'sticks', left, words);
}

/** ChimeraX's `style`: the atoms drawn now change, the others are drawn so when they are shown. */
export async function style(ops: Ops, cmd: Extract<Command, { kind: 'style' }>): Promise<string> {
  const where = ops.some(cmd.sel);
  let changed = 0;
  let atoms = 0;
  for (const w of where) {
    atoms += atomCount(w.loci);
    const { styles } = ops.names.value;
    // what the new one covers is dropped, so a script in a loop keeps one of each
    const before = (styles[w.ref] ?? []).flatMap((s) => {
      const rest = StructureElement.Loci.subtract(lociOfExpression(s.atoms, w.data), w.loci);
      return atomCount(rest) ? [{ style: s.style, atoms: compactExpression(rest) }] : [];
    });
    const now = { style: cmd.style, atoms: compactExpression(w.loci) };
    ops.names.update({ styles: { ...styles, [w.ref]: [...before, now] } });
    const shown = shownOf(ops, w);
    const done = shown.find((x) => x.own === cmd.style);
    const drawn = drawnAsAtoms(shown, w, w.loci);
    const todo = done ? StructureElement.Loci.subtract(drawn, done.loci) : drawn;
    if (!atomCount(todo)) continue;
    for (const t of AtomTypes) await hideType(ops, w, t, todo);
    await addOwn(ops, w, shownOf(ops, w), cmd.style, todo, cmd.sel.text);
    changed += atomCount(todo);
  }
  const what = cmd.style === 'ball-and-stick' ? 'balls and sticks' : cmd.style;
  const n = `${atoms} atom${atoms === 1 ? '' : 's'}`;
  return changed ? `Drew ${n} as ${what}.` : `${n} will be ${what} where shown: show ${cmd.sel.text} atoms.`;
}

/** The types a structure shows now (for `hide everything`). */
function typesShown(shown: readonly Shown[]): RepType[] {
  return RepTypes.filter((t) => shown.some((x) => x.types.includes(t)));
}

/** `show`, `hide`, `as`: per structure the selection selects atoms in. */
export async function display(ops: Ops, cmd: Extract<Command, { kind: 'display' }>): Promise<string> {
  const where = cmd.mode === 'hide' ? ops.where(cmd.sel) : ops.some(cmd.sel);
  let atoms = 0;
  for (const found of where) {
    // ChimeraX's surface is over a chain: what it holds, its waters and ligands, is out unless named alone
    const chains = cmd.as === 'surfaces' && cmd.mode === 'show' ? polymerAtoms(found.loci) : found.loci;
    const w = atomCount(chains) ? { ...found, loci: chains } : found;
    const shown = shownOf(ops, w);
    const hide = cmd.mode === 'show' ? [] : cmd.mode === 'only' || cmd.reps === 'all' ? typesShown(shown) : cmd.reps;
    for (const t of hide) {
      if (cmd.mode === 'only' && cmd.reps !== 'all' && cmd.reps.includes(t)) continue;
      await hideType(ops, w, t, w.loci);
    }
    // Everything: also what PyMOL has no word for (carbohydrate symbols, labels), which leaves with the atoms.
    if (cmd.mode === 'only' || (cmd.mode === 'hide' && cmd.reps === 'all')) {
      for (const x of shownOf(ops, w)) {
        if (!x.other.length || !StructureElement.Loci.areIntersecting(x.loci, w.loci)) continue;
        const keep = StructureElement.Loci.subtract(x.loci, w.loci);
        if (!atomCount(keep)) await ops.run('component.remove', { ref: x.component.ref });
        else {
          const gone = StructureElement.Loci.intersect(x.loci, w.loci);
          await ops.run('component.modify', { ref: x.component.ref, by: 'subtract', target: atomsTarget(w.ref, gone) });
        }
      }
    }
    if (cmd.mode !== 'hide') {
      if (cmd.reps === 'all')
        throw new HostFailure('Showing everything at once is not supported.', 'Name a representation.');
      if (cmd.as === 'atoms') await showAtoms(ops, w, cmd.sel.text);
      else for (const t of cmd.reps) await addOwn(ops, w, shownOf(ops, w), t, w.loci, cmd.sel.text);
    }
    atoms += atomCount(w.loci);
  }
  if (cmd.mode === 'hide' && !where.length) return `'${cmd.sel.text}' selects nothing: nothing was hidden.`;
  const what = cmd.as ?? (cmd.reps === 'all' ? 'everything' : cmd.reps.join(', '));
  const verb = cmd.mode === 'hide' ? 'Hid' : 'Showed';
  const many = where.length > 1 ? ` in ${where.length} structures` : '';
  return `${verb} ${what} for ${atoms} atom${atoms === 1 ? '' : 's'}${many}.`;
}

/** `cartoon putty|tube|automatic`: what cartoon-like atoms of the selection show as. */
export async function cartoon(ops: Ops, cmd: Extract<Command, { kind: 'cartoon' }>): Promise<string> {
  const from: readonly RepType[] =
    cmd.style === 'automatic'
      ? ['putty', 'tube']
      : (['cartoon', 'putty', 'tube'].filter((t) => t !== cmd.style) as RepType[]);
  const to: RepType = cmd.style === 'automatic' ? 'cartoon' : cmd.style;
  let atoms = 0;
  for (const w of ops.some(cmd.sel)) {
    const shown = shownOf(ops, w);
    const drawn = union(
      shown.filter((x) => from.some((t) => x.types.includes(t))).map((x) => x.loci),
      w.data,
    );
    const y = StructureElement.Loci.intersect(drawn, w.loci);
    if (!atomCount(y)) continue;
    for (const t of from) await hideType(ops, w, t, y);
    await addOwn(ops, w, shownOf(ops, w), to, y, cmd.sel.text);
    atoms += atomCount(y);
  }
  if (!atoms) return `Nothing in '${cmd.sel.text}' is shown as a cartoon: show it first (show cartoon, …).`;
  return `Drew the cartoon of ${atoms} atoms as ${to}.`;
}
