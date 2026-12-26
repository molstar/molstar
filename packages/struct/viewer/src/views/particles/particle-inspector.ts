/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A particle list's inspector as data (viewer › Particles › Inspector), headless, the chunk Scene loads at the first
// open of a list's or a cell's inspector: its facts as plain rows, its targets (each with its source and state, the
// picked one's source field: a PDB id or a URL, or a file), its source form (the format's read params), its tiles' and
// its playback's forms; a cell's color and opacity. Every edit is a command run as the person's: a target's source
// `particles.set-targets`, the source form `particles.set-source`, each one step.

import { derive, listen, type ReadonlyState, State } from '@molstar/core/reactive';
import { locationName } from '@molstar/core/util/location-name';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import type { Ref, StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { ParticleListForms, ParticleListInfo, ParticleTargetInfo } from '@molstar/struct-plugin/default';
import { ModeOptions } from '../trajectory/frames.js';
import { particlesOf } from './scene-particles.js';
import { topName } from '../edit-through.js';
import type { EditRunOptions } from '../run-options.js';

export interface ParticleInspectorHost {
  readonly plugin: StructPlugin;
  run(id: string, args?: object, options?: EditRunOptions): Promise<StructResult>;
  /** The first targets shown before Show all (default 8, EC-35). */
  readonly showAllAfter?: number;
}

/**
 * A particle form's row as a transaction (ui commands §4.8): its key the list's and the row's, read from the forms as
 * last read, sent as the person's with the transaction's gesture (a slider's drag live, one step).
 */
function rowEdit(
  host: ParticleInspectorHost,
  key: string,
  read: ReadonlyState<unknown>,
  send: (value: unknown, options: EditRunOptions) => Promise<StructResult>,
) {
  return host.plugin.commands.transactions.begin<unknown>({
    key,
    read,
    equals: (a, b) => a === b || JSON.stringify(a) === JSON.stringify(b),
    label: 'Particles',
    send,
  });
}

/** The formats in people's words. */
const FormatWords: Readonly<Record<string, string>> = {
  star: 'RELION STAR',
  tbl: 'Dynamo table',
  ndjson: 'CryoET Data Portal',
  em: 'Artiatomi EM',
  simularium: 'Simularium',
  mmcif: 'mmCIF assembly',
  mspk: 'Particle pack',
};

const count = (n: number) => n.toLocaleString('en-US');
const num = (n: number) => (Number.isInteger(n) ? count(n) : `${Number(n.toPrecision(3))}`);

/**
 * A list's facts as plain rows (F-PART-8): a kind it has none of is left out (no "Fibers: none"): the facts say what
 * the list holds, the types it cannot have say why where they are offered.
 */
export function listFactRows(l: ParticleListInfo): { label: string; value: string }[] {
  const some = (label: string, n: number) => (n ? [{ label, value: count(n) }] : []);
  return [
    { label: 'Particles', value: l.tiled ? `${count(l.count)} drawn` : count(l.count) },
    { label: 'Format', value: FormatWords[l.format] ?? l.format },
    ...(l.orientations ? [{ label: 'Orientations', value: 'yes' }] : []),
    ...some('Entities', l.entities),
    ...some('Compartments', l.compartments),
    ...some('Fibers', l.fibers),
    ...l.attributes.map((a) => ({ label: a.label, value: `${num(a.min)} – ${num(a.max)}` })),
    ...(l.cell ? [{ label: 'Cell', value: `${l.cell.size.map(num).join(' × ')} Å` }] : []),
  ];
}

/** A target's source in a row's words: "from the file", "4V4Q · PDB", the file's name, the address's. */
export function targetSourceText(t: ParticleTargetInfo): string {
  switch (t.source.kind) {
    case 'format':
      return 'from the file';
    case 'pdb':
      return `${t.source.label} · PDB`;
    case 'url':
      return locationName(t.source.label);
    default:
      return t.source.label;
  }
}

/**
 * A target's line under its name: its source, and for a failed one why ("not read from 4V4Q · PDB": the engine read
 * nothing from that source and kept the file's own, EC-373).
 */
export function targetLineText(t: ParticleTargetInfo): string {
  const source = targetSourceText(t);
  return t.state === 'failed' ? `Not read from ${source === 'from the file' ? 'the file' : source}` : source;
}

/** What the source field holds: a PDB id (four characters, a digit first) or a URL. */
export const isPdbId = (text: string) => /^[1-9][a-z0-9]{3}$/i.test(text.trim());

const tilesParams = {
  follow: PD.Boolean(true, { label: 'Follow the camera' }),
  budget: PD.Numeric(0, { min: 0, step: 1 }, { label: 'Particles per step', description: '0: no limit' }),
  maxParticles: PD.Numeric(0, { min: 0, step: 1 }, { label: 'Draw at most', description: '0: no cap' }),
  occlusion: PD.Boolean(true, { label: 'Occlusion' }),
};
const playbackParams = {
  mode: PD.Select<string>('loop', ModeOptions, { label: 'Mode' }),
  secondsPerPass: PD.Numeric(5, { min: 0.1, max: 600, step: 0.1 }, { label: 'Seconds per pass' }),
};

/** One list's inspector: what the view draws while the list is picked. */
export class ParticleListInspector {
  readonly info: ReadonlyState<ParticleListInfo | undefined>;
  readonly facts: ReadonlyState<readonly { label: string; value: string }[]>;
  readonly targets: ReadonlyState<readonly ParticleTargetInfo[]>;
  /** The targets shown: the first few until Show all (EC-35). */
  readonly shown: ReadonlyState<readonly ParticleTargetInfo[]>;
  readonly showAll = new State(false);
  /** The picked target's id (the first by default): its source is the field's. */
  readonly #picked = new State<number | undefined>(undefined);
  readonly picked: ReadonlyState<ParticleTargetInfo | undefined>;
  /** The source field's text. */
  readonly text = new State('');
  /** A list read by tiles: its targets are its pack's (no field). */
  readonly blocked: ReadonlyState<boolean>;
  /** The forms, once read (`particles.read-list`). */
  readonly source = new State<ParamsFormModel | undefined>(undefined);
  readonly tiles = new State<ParamsFormModel<typeof tilesParams> | undefined>(undefined);
  readonly playback = new State<ParamsFormModel<typeof playbackParams> | undefined>(undefined);
  /** The last read (tests and the view await it). */
  reading: Promise<void> = Promise.resolve();
  /** The forms as last read (what their rows' transactions start from). */
  readonly #read = new State<ParticleListForms | undefined>(undefined);
  #definition: PD.Params | undefined;
  #reads = 0;
  readonly #stop: (() => void)[] = [];
  #disposed = false;

  constructor(
    private readonly host: ParticleInspectorHost,
    readonly ref: Ref,
  ) {
    const lists = particlesOf(host.plugin) ?? new State<readonly ParticleListInfo[]>([]);
    this.info = derive(lists, (ls) => ls.find((l) => l.ref === ref));
    this.facts = derive(this.info, (l) => (l ? listFactRows(l) : []));
    this.targets = derive(
      this.info,
      (l) => l?.targets ?? [],
      (a, b) => a === b,
    );
    const after = host.showAllAfter ?? 8;
    this.shown = derive([this.targets, this.showAll], (ts, all) => (all ? ts : ts.slice(0, after)));
    this.picked = derive([this.targets, this.#picked], (ts, id) => ts.find((t) => t.id === id) ?? ts[0]);
    this.blocked = derive(this.info, (l) => !!l?.tiled);
    // the field follows the picked target's source (a PDB id or a URL given before), until the person types
    this.#stop.push(listen(this.picked, () => this.text.set(this.#fieldOf(this.picked.value))));
    this.text.set(this.#fieldOf(this.picked.value));
    // the forms read again when the list is read again or its targets move (an edit, an undo), not at each frame
    const read = derive(
      this.info,
      (l) => l,
      (a, b) => a?.targets === b?.targets && a?.count === b?.count && a?.tiled === b?.tiled,
    );
    this.#stop.push(listen(read, () => void this.read()));
    this.reading = this.read();
  }

  #fieldOf(t: ParticleTargetInfo | undefined) {
    return t && (t.source.kind === 'pdb' || t.source.kind === 'url') ? t.source.label : '';
  }

  pick(id: number) {
    this.#picked.set(id);
  }

  /** The picked target from the field: a PDB id or a URL (`particles.set-targets`, one step). */
  async setSource(): Promise<StructResult | undefined> {
    const t = this.picked.value;
    const text = this.text.value.trim();
    if (!t || !text) return undefined;
    const source = isPdbId(text) ? { pdb: text.toUpperCase() } : { url: text };
    return this.#setTarget(t, text, source);
  }

  /** The picked target from a file (Open file…). */
  async openFile(file: { name: string; arrayBuffer(): Promise<ArrayBuffer> }): Promise<StructResult | undefined> {
    const t = this.picked.value;
    if (!t) return undefined;
    const bytes = new Uint8Array(await file.arrayBuffer());
    return this.#setTarget(t, file.name, { file: { name: file.name, bytes } });
  }

  /** The picked target back to the format's own. */
  reset(): Promise<StructResult> | undefined {
    const t = this.picked.value;
    if (!t || t.source.kind === 'format') return undefined;
    return this.#setTarget(t, 'the file', null);
  }

  /** The key a target's source is edited by, its value the source's words. */
  #targetKey = (id: number) => `particles:${this.ref}/target/${id}`;

  /** A target's source: said on its row from the press (`targetLine`), read in the background, one step. */
  async #setTarget(t: ParticleTargetInfo, words: string, source: object | null): Promise<StructResult> {
    let sent: StructResult | undefined;
    const r = await this.host.plugin.commands.transactions.edit<{ readonly words: string }>(
      {
        key: this.#targetKey(t.id),
        read: derive(this.targets, (ts) => {
          const now = ts.find((x) => x.id === t.id);
          return { words: now ? targetSourceText(now) : '' };
        }),
        label: 'Target',
        send: async (_, o) =>
          (sent = await this.host.run(
            'particles.set-targets',
            { ref: this.ref, targets: [{ target: t.id, source }] },
            o,
          )),
      },
      // an object of its own: the same words can be another file's
      { words },
    );
    return sent ?? ({ ok: r.ok, ...(r.ok ? {} : { message: r.reason }) } as StructResult);
  }

  /** A target's line: what is being read for it, else its source. */
  targetLine(t: ParticleTargetInfo): ReadonlyState<string> {
    return derive(this.host.plugin.commands.transactions.value(this.#targetKey(t.id)), (asked) =>
      asked === undefined ? targetLineText(t) : `Reading ${(asked as { words: string }).words}…`,
    );
  }

  /** The forms' values again (`particles.read-list`): a new definition, a new source form. */
  async read(): Promise<void> {
    const seq = ++this.#reads;
    if (!this.info.value) return;
    const commands = this.host.plugin.commands as unknown as {
      run(id: string, args: object): Promise<StructResult<ParticleListForms>>;
    };
    const r = await commands.run('particles.read-list', { ref: this.ref });
    if (seq !== this.#reads || this.#disposed || !r.ok || !r.value) return;
    const forms = r.value;
    this.#read.set(forms);
    const ref = this.ref;
    const host = this.host;
    // each row's edit a transaction (`particles:<ref>/<form>/<key>`): a slider's drag one step; the forms load in place
    const edit = (
      form: 'source' | 'tiles' | 'playback',
      path: string,
      send: (k: string, v: unknown, o: EditRunOptions) => Promise<StructResult>,
    ) => {
      const k = topName(path);
      const read = derive(this.#read, (f) =>
        form === 'source'
          ? (f?.source?.params as Record<string, unknown> | undefined)?.[k]
          : (f?.[form] as Record<string, unknown> | undefined)?.[k],
      );
      return rowEdit(host, `particles:${ref}/${form}/${k}`, read, (v, o) => send(k, v, o));
    };
    const src = forms.source;
    // made again only for another shape of params (a definition read anew is a new object: the form is made once)
    if (src && shapeOf(src.definition) !== shapeOf(this.#definition)) {
      this.#definition = src.definition;
      this.source.set(
        new ParamsFormModel(src.definition, src.params as never, {
          transactions: {
            begin: (path) =>
              edit('source', path, (k, v, o) => host.run('particles.set-source', { ref, params: { [k]: v } }, o)),
          },
        }),
      );
    } else if (src) this.source.value?.load(src.params as never);
    if (forms.tiles) {
      if (!this.tiles.value) {
        this.tiles.set(
          new ParamsFormModel(tilesParams, forms.tiles, {
            transactions: {
              begin: (path) => edit('tiles', path, (k, v, o) => host.run('particles.set-tiles', { ref, [k]: v }, o)),
            },
          }),
        );
      } else this.tiles.value.load(forms.tiles);
    }
    if (this.info.value?.frames) {
      if (!this.playback.value) {
        this.playback.set(
          new ParamsFormModel(playbackParams, forms.playback, {
            transactions: {
              begin: (path) =>
                edit('playback', path, (k, v, o) => host.run('particles.set-options', { ref, [k]: v }, o)),
            },
          }),
        );
      } else this.playback.value.load(forms.playback);
    }
  }

  dispose() {
    this.#disposed = true;
    for (const stop of this.#stop) stop();
  }
}

/** A unit cell's color and opacity (`particles.set-unit-cell` on its list). */
const cellParams = (color: number) => ({
  color: PD.Color(color as never, { label: 'Color' }),
  opacity: PD.Numeric(100, { min: 0, max: 100, step: 1 }, { label: 'Opacity' }),
});

export class ParticleCellInspector {
  readonly form: ParamsFormModel<ReturnType<typeof cellParams>>;
  /** The cell's params as last read (what its rows' transactions start from). */
  readonly #values: State<{ color: number; opacity: number }>;

  constructor(
    host: ParticleInspectorHost,
    readonly list: Ref,
    values: { color: number; opacity: number },
  ) {
    this.#values = new State(values);
    // each row's edit a transaction (`particles:<list>/cell/<key>`, opacity in percent): a drag one step
    this.form = new ParamsFormModel(
      cellParams(values.color),
      { color: values.color as never, opacity: Math.round(values.opacity * 100) },
      {
        transactions: {
          begin: (path) => {
            const opacity = topName(path) === 'opacity';
            return rowEdit(
              host,
              `particles:${list}/cell/${opacity ? 'opacity' : 'color'}`,
              derive(this.#values, (c) => (opacity ? Math.round(c.opacity * 100) : c.color)),
              (v, o) =>
                host.run(
                  'particles.set-unit-cell',
                  opacity ? { ref: list, opacity: (v as number) / 100 } : { ref: list, color: v as number },
                  o,
                ),
            );
          },
        },
      },
    );
  }

  /** The cell's params as read again: the form loads in place (a row held by its press keeps what is being edited). */
  follow(values: { color: number; opacity: number }) {
    this.#values.set(values);
    this.form.load({ color: values.color as never, opacity: Math.round(values.opacity * 100) });
  }
}

/** A params definition's shape: its names, each one's type and choices (what a form made for it draws). */
function shapeOf(def: PD.Params | undefined): string {
  if (!def) return '';
  return JSON.stringify(Object.entries(def).map(([k, p]) => [k, p.type, (p as { options?: unknown }).options ?? null]));
}
