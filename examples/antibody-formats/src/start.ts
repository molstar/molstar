/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { createStructCanvas } from '@molstar/struct-viewer/canvas';
import { mountSequenceBand } from '@molstar/struct-viewer/ui';
import { alignmentSpec, type Kind, type Row, rowsOf } from './alignment.js';
import { diagram } from './diagram.js';
import { features } from './features.js';
import type { Format, Formats, Part } from './formats.js';
import { Molecules } from './molecules.js';

const Folder = '../../../data/examples/antibody';

const byId = <T extends HTMLElement>(id: string) => document.getElementById(id) as T;
const text = (tag: string, className: string, ...children: (Node | string)[]) => {
  const made = Object.assign(document.createElement(tag), { className });
  made.append(...children);
  return made;
};

/** One binding site in six formats: how each is built, how each looks on the target, and where their letters differ. */
export async function start(folder = Folder) {
  const all: Formats = await (await fetch(`${folder}/formats.json`)).json();

  // #region place
  const { plugin, dispose: end } = await createStructCanvas('molecule', { spec: { features }, scroll: 'page' });
  const band = mountSequenceBand(plugin, byId('alignment'));
  // #endregion
  const { run } = plugin.commands;
  const molecules = new Molecules(plugin, all, folder);

  // what is pointed at: no color of the picture's own
  await run('canvas.set', { look: { marking: { highlightColor: 0xffd23f } } });

  let format = molecules.reference;
  let withTarget = true;

  // #region formats
  const buttons = new Map<Format, HTMLButtonElement>();
  for (const f of all.formats) {
    const button = text('button', '', diagram(f), text('span', '', f.name)) as HTMLButtonElement;
    button.type = 'button';
    button.onclick = () => void show(f);
    buttons.set(f, button);
    byId('formats').append(button);
  }
  // #endregion

  // #region point
  // a domain of the drawing, a letter of the alignment: each is lit in the molecule while it is pointed at
  const point = async (chain?: string, from = 0, to = from) => {
    const target = chain && (await molecules.get(format)).at(chain, from, to);
    await run('hover.set', { target: target || null, surface: 'page' });
  };
  const press = async ({ chain, domain }: Part) => {
    const target = (await molecules.get(format)).at(chain.id, domain.from, domain.to);
    await run('selection.set', { target });
  };
  // #endregion

  const about = (fit?: { rmsd: number; paired: number }) => {
    const { name, what, about, target, note, entry, method } = format;
    const facts = [`PDB ${entry}`, method];
    if (fit) facts.push(`Its heavy domain lies ${fit.rmsd.toFixed(1)} Å from the Fab's, over ${fit.paired} residues`);
    byId('about').replaceChildren(
      text('h2', '', name),
      text('p', 'what', what),
      text('p', '', about),
      text('p', 'target', target),
      ...(note ? [text('p', 'note', note)] : []),
      text('p', 'facts', facts.join(' · ')),
    );
  };

  // #region show
  /** On the antibody: HER2 is larger, and goes on past the edge. */
  const frame = async (durationMs?: number) => {
    const { structure } = await molecules.get(format);
    const address = format.chains.map((c) => c.id).join(', ');
    const target = { structures: [structure], select: { address, numbering: 'label' as const } };
    await run('camera.frame', { target, padding: 0.15, durationMs });
  };
  const show = async (next: Format, durationMs?: number) => {
    format = next;
    for (const [f, button] of buttons) button.ariaPressed = `${f === next}`;
    const drawing = diagram(next, {
      point: (part) => void point(part?.chain.id, part?.domain.from, part?.domain.to),
      press: (part) => void press(part),
    });
    byId('drawing').replaceChildren(drawing);
    about();
    await run('selection.clear');
    const { fit } = await molecules.show(next, withTarget);
    if (format !== next) return; // another was asked for meanwhile
    about(fit);
    await frame(durationMs);
  };
  // #endregion

  const target = byId<HTMLButtonElement>('target');
  target.onclick = async () => {
    withTarget = !withTarget;
    target.ariaPressed = `${withTarget}`;
    await molecules.show(format, withTarget);
    await frame();
  };
  byId('reset').onclick = () => void reset();

  // #region alignment
  let rows: Row[] = [];
  const kinds = { VH: byId<HTMLButtonElement>('heavy'), VL: byId<HTMLButtonElement>('light') };
  const alignment = async (kind: Kind) => {
    for (const [k, button] of Object.entries(kinds)) button.ariaPressed = `${k === kind}`;
    rows = rowsOf(all, kind);
    await run('data.load-svs', { data: alignmentSpec(all, kind) });
  };
  kinds.VH.onclick = () => void alignment('VH');
  kinds.VL.onclick = () => void alignment('VL');
  await alignment('VH');
  // the rows are short enough to be read as they are
  await run('sequence.set-lens', { on: false });

  const viewer = await plugin.models.sequence.viewer();
  const pointed = ({ position = -1, yPosition = -1 }: { position?: number; yPosition?: number }) => {
    // (a loop's name has no row of its own: the row of the format shown)
    const row = rows[yPosition] ?? rows.find((r) => r.format === format);
    return { row, residue: row?.residues[position] };
  };
  const hovers = viewer.hover.version.listen(() => {
    const { row, residue } = pointed(viewer.hover.current);
    void point(row?.format === format && residue ? row.chain : undefined, residue);
  });
  byId('alignment').addEventListener('click', async (e) => {
    // (what is under the click itself: a finger points at nothing before it)
    const { left, top } = byId('alignment').querySelector('canvas')!.getBoundingClientRect();
    const hit = viewer.hit(e.clientX - left, e.clientY - top);
    const { row, residue } = hit ? pointed(hit) : {};
    if (!row || !residue) return;
    if (row.format !== format) await show(row.format);
    await run('selection.set', { target: (await molecules.get(format)).at(row.chain, residue) });
  });
  // #endregion

  // every format lies as the reference does, so one side shows the site of each, its loops up as in the drawings
  const reset = async () => {
    await run('camera.set', { camera: all.view });
    await frame(0);
  };
  await molecules.get(format);
  await run('camera.set', { camera: all.view });
  await show(format, 0);

  const dispose = async () => {
    hovers();
    band.dispose();
    await end();
  };
  return [{ plugin, reset, dispose }];
}
