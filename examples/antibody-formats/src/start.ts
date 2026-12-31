/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Hit } from '@molstar/seq-core/render';
import { projectRanges } from '@molstar/seq-core/resolve';
import { createStructCanvas } from '@molstar/struct-viewer/canvas';
import { mountSequenceBand } from '@molstar/struct-viewer/ui';
import { formatOf, siteSpec, systemOf } from './alignment.js';
import { diagram } from './diagram.js';
import { features } from './features.js';
import { type Format, type Formats, Kinds, siteOf } from './formats.js';
import { Molecules } from './molecules.js';

/** Where a file of the page's data is: in a folder here, as well the address of a server. */
const fileOf = (name: string) => `../../../data/examples/antibody/${name}`;

const byId = <T extends HTMLElement>(id: string) => document.getElementById(id) as T;
const text = (tag: string, className: string, ...children: (Node | string)[]) => {
  const made = Object.assign(document.createElement(tag), { className });
  made.append(...children);
  return made;
};

/** One binding site in six formats: how each is built, how each looks on the target, and where their letters differ. */
export async function start(file: (name: string) => string = fileOf) {
  const all: Formats = await (await fetch(file('formats.json'))).json();

  const { plugin, dispose: end } = await createStructCanvas('molecule', {
    spec: { features, config: { sequence: { trackNames: true } } },
    scroll: 'page',
  });
  const band = mountSequenceBand(plugin, byId('alignment'));
  const { run } = plugin.commands;
  const molecules = new Molecules(plugin, all, file);

  // what is pointed at: no color of the picture's own
  await run('canvas.set', { look: { marking: { highlightColor: 0xffd23f } } });

  let format = molecules.reference;
  let withTarget = true;

  const buttons = new Map<Format, HTMLButtonElement>();
  for (const f of all.formats) {
    const button = text('button', '', diagram(f), text('span', '', f.name)) as HTMLButtonElement;
    button.type = 'button';
    button.onclick = () => void show(f);
    buttons.set(f, button);
    byId('formats').append(button);
  }

  // #region antibody-point
  // a domain of the drawing, a letter of the alignment: each is lit in the molecule while it is pointed at
  const point = async (chain?: string, from = 0, to = from) => {
    const target = chain && (await molecules.get(format)).at(chain, from, to);
    await run('hover.set', { target: target || null, surface: 'page' });
  };
  // #endregion
  // #region antibody-press
  // pressed, it stays lit; pressed again, or anywhere beside, no more
  let pressed = '';
  const press = async (chain?: string, from = 0, to = from) => {
    const next = chain ? `${chain}:${from}-${to}` : '';
    if (!next || next === pressed) return void (await run('selection.clear'));
    await run('selection.set', { target: (await molecules.get(format)).at(chain!, from, to) });
    mark(next);
  };
  // #endregion
  const mark = (now: string) => {
    pressed = now;
    for (const domain of byId('drawing').querySelectorAll<SVGElement>('[data-place]'))
      domain.setAttribute('aria-pressed', `${domain.dataset.place === now}`);
  };
  // (cleared in another way, by a key: the drawing follows)
  const cleared = plugin.models.selection.summary.listen(({ empty }) => {
    if (empty) mark('');
  });
  byId('drawing').onclick = () => void press();
  const beside = plugin.on('click', ({ onNothing }) => void (onNothing && press()));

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
    // #region antibody-drawing
    const drawing = diagram(next, {
      point: (part) => void point(part?.chain.id, part?.domain.from, part?.domain.to),
      press: ({ chain, domain }) => void press(chain.id, domain.from, domain.to),
    });
    byId('drawing').replaceChildren(drawing);
    // #endregion
    about();
    await run('selection.clear');
    const { fit } = await molecules.show(next, withTarget);
    if (format !== next) return; // another was asked for meanwhile
    about(fit);
    await frame(durationMs);
  };

  const target = byId<HTMLButtonElement>('target');
  target.onclick = async () => {
    withTarget = !withTarget;
    target.ariaPressed = `${withTarget}`;
    await molecules.show(format, withTarget);
    await frame();
  };
  byId('reset').onclick = () => void reset();

  await run('data.load-svs', { data: siteSpec(all) });
  const viewer = await plugin.models.sequence.viewer();
  /** What a mark of the picture is in the format shown: every format has the site's residues, one for one. */
  const residuesAt = ({ extent, system = '', position = -1 }: Partial<Pick<Hit, 'extent' | 'system' | 'position'>>) => {
    // a letter and a loop have an extent; a bar is a position
    const part = extent?.parts[0] ?? { system, ranges: [position, position + 1] };
    if (part.ranges[0] < 0) return;
    for (const kind of Kinds) {
      const { path } = viewer.view.model.value.path(part.system, systemOf('trastuzumab', kind));
      const on = path && projectRanges(path, part.ranges);
      if (!on?.length) continue;
      const { chain, domain } = siteOf(format, kind);
      return { chain: chain.id, from: domain.from + on[0], to: domain.from + on[on.length - 1] - 1 };
    }
  };
  // #region antibody-hover
  const hovers = viewer.hover.version.listen(() => {
    const at = residuesAt(viewer.hover.current);
    void point(at?.chain, at?.from, at?.to);
  });
  // #endregion
  byId('alignment').addEventListener('click', async (e) => {
    // (what is under the click itself: a finger points at nothing before it)
    const { left, top } = byId('alignment').querySelector('canvas')!.getBoundingClientRect();
    const hit = viewer.hit(e.clientX - left, e.clientY - top);
    // a header folds its tracks, by itself
    if (hit?.target === 'group-header') return;
    if (!hit) return void press();
    // in a format's track: that format is shown
    const of = formatOf(all, hit.layer);
    if (of && of !== format) await show(of);
    const at = residuesAt(hit);
    await press(at?.chain, at?.from, at?.to);
  });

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
    cleared();
    beside();
    band.dispose();
    await end();
  };
  return [{ plugin, reset, dispose }];
}
