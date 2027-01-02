/**
 * Copyright (c) 2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// 1BNA as DNATCO annotates it, changed: a second model with steps of its own, or none.

/** How far the second model is from the first. */
export const Away = 100;

const isAtom = (line: string) => /^(ATOM|HETATM)\s/.test(line);
const isStep = (line: string) => /^\s*\d+\s+1bna_\w+\s/.test(line);
const fields = (line: string) => line.trim().split(/\s+/);

/** The file's lines, and where the rows of its steps and of their classes are. */
function read(cif: string) {
  const lines = cif.split(/\r?\n/);
  const atoms = lines.findLastIndex(isAtom);
  const steps = lines.findLastIndex(isStep);
  const summary = lines.findIndex((l) => l.startsWith('_ndb_struct_ntc_step_summary.closest_step_golden')) + 1;
  const count = lines.filter(isStep).length;
  return { lines, atoms, steps, summary, count };
}

/**
 * Two models: the second away from the first, its steps numbered after and of the classes of the first's in reverse. It
 * has the first's atoms, then the two share their static data, or `fewer`: without the last, a water's.
 */
export function twoModelsCif(cif: string, fewer = false): string {
  const { lines, atoms, steps, summary, count } = read(cif);
  const row = (line: string, changed: Record<number, string | number>) =>
    Object.assign(fields(line), changed).join(' ');
  const classes = lines.slice(summary, summary + count);
  const added = new Map([
    [
      atoms,
      lines
        .filter(isAtom)
        .slice(0, fewer ? -1 : undefined)
        .map((l) => {
          const f = fields(l);
          return row(l, { 1: +f[1] + 1000, 10: (+f[10] + Away).toFixed(3), 20: 2 });
        }),
    ],
    [steps, lines.filter(isStep).map((l) => row(l, { 0: +fields(l)[0] + count, 2: 2 }))],
    [summary + count - 1, classes.map((_, i) => row(classes[count - 1 - i], { 0: i + 1 + count }))],
  ]);
  return lines.flatMap((l, i) => [l, ...(added.get(i) ?? [])]).join('\n');
}

/** The file with a step that has no class: its steps cannot be read. */
export function unreadable(cif: string): string {
  const { lines, summary } = read(cif);
  return lines.toSpliced(summary, 1).join('\n');
}

/** The file without what DNATCO adds. */
export const withoutSteps = (cif: string): string => cif.replaceAll('_ndb_struct_ntc_', '_other_');
