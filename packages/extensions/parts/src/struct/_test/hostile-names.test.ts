/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import { color, distance, label, type Part, show, structure } from '../parts.js';
import { file, Page, textCanvas } from './page.js';

// A file's names in what the parts say: 1CBS with an entry, its chains, its ligand (its atom, its insertion code) and
// its assembly named to forge a line of the program's own. In each they are on their line and in quotes.

const forged = (name: string) => `${name}\u2028problem: \u202elost`;
const said = (name: string) => `"${name} problem: lost"`;

const cif = (entry: string) =>
  file('1cbs_updated.cif')
    .toString()
    .replace(/^_entry\.id .*$/m, `_entry.id '${forged(entry)}'`)
    .replace(/^(_pdbx_struct_assembly\.id +)1$/m, `$1'${forged('M')}'`)
    .replace(/^(_pdbx_struct_assembly_gen\.assembly_id +)1$/m, `$1'${forged('M')}'`)
    .replace(/^REA /m, `'${forged('R')}' `)
    .replace(/^(?:ATOM|HETATM) .*$/gm, (row) => {
      const t = row.trim().split(/\s+/);
      t[23] = `'${forged(t[5] === 'REA' ? 'D' : 'C')}'`;
      if (t[5] !== 'REA') return t.join(' ');
      t[5] = t[22] = `'${forged('R')}'`;
      t[9] = `'${forged('I')}'`;
      if (t[3] === 'C1') t[3] = t[24] = `'${forged('X')}'`;
      return t.join(' ');
    });
const addressOf = (text: string) => `data:text/plain;base64,${Buffer.from(text).toString('base64')}`;
const source = (entry = 'E') => ({ url: addressOf(cif(entry)), format: 'mmcif' }) as const;

let page: Page | undefined;
textCanvas(beforeEach, afterEach);
afterEach(async () => {
  await page?.close();
  page = undefined;
});

/** What is said of the parts, a line an issue. */
async function told(...parts: Part[]): Promise<string> {
  page = await Page.open();
  const { issues } = await page.show(...parts);
  const lines = issues.flatMap(({ message, hint }) => [message, hint ?? '']);
  for (const line of lines) expect(line).not.toMatch(/[\n\r\u2028\u2029\u202e]/);
  return lines.join('\n');
}

describe("a file's names in what is said", () => {
  it('of a place that is not there: the chains and the ligands there are', async () => {
    const text = await told(structure(source(), show('cartoon'), color('red', 'resi 999')));
    expect(text).toContain(`has chain ${said('C')} and ligand ${said('R')} 200`);
  }, 60_000);

  it('of an end that is not one atom', async () => {
    const end = 'id 100 or id 1092';
    const text = await told(structure(source(), show('cartoon'), distance(end, { residue: 22, atom: 'CA' })));
    expect(text).toContain(
      `it is chain ${said('C')} SER 12 OG, chain ${said('D')} ${said('R')} 200${said('I')} ${said('X')}`,
    );
    // (half a name is nothing to write)
    expect(text).toContain("Name one: { residue: …, atom: 'CA' }");
  }, 60_000);

  it('of an assembly that is not there', async () => {
    const text = await told(structure({ ...source(), assembly_id: '7' }, show('cartoon')));
    expect(text).toContain(`there is no assembly '7' in ${said('E')}`);
    expect(text).toContain("There is 'M problem: lost'; ");
  }, 60_000);

  it('of a file of no crystal', async () => {
    const url = addressOf(cif('E').replace(/^(_cell\.length_\w +)\S+$/gm, '$10'));
    const text = await told(structure({ url, format: 'mmcif', type: 'symmetry_mates' }, show('cartoon')));
    expect(text).toContain(`${said('E')} is of no crystal`);
  }, 60_000);

  it('of a structure that is not there', async () => {
    const two = [structure({ ...source('E'), ref: 'left' }, show('cartoon')), structure(source('F'), show('cartoon'))];
    const text = await told(...two, color('red', { structure: 'middle' }));
    expect(text).toContain(`there is 'left' (${said('E')}), ${said('F')}`);
  }, 60_000);

  it("of a page's own function that failed: what it threw", async () => {
    const failed = (() => {
      throw new Error(forged('T'));
    }) as () => Part;
    expect(await told(structure(source(), show('cartoon')), failed)).toContain('T problem: lost');
  }, 60_000);

  it('a label of each residue', async () => {
    await told(structure(source(), show('cartoon'), label({ each: 'residue' }, 'id 1092')));
    expect(page!.nodes('primitive')[0].params!.text).toBe(`${said('R')} 200${said('I')}`);
  }, 60_000);
});
