/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Model Archive's Struct* plugin part, loaded (the package's `_spec`, Plugin part): the engine hook registers the
// quality property, the confidence and QMEAN themes and the automatic quality preset (plugin › Extensions › Engine
// hook); the PAE model holds each structure's PAE (the model's own, or fetched); the commands fetch it (a read through
// the run's asset manager: the read policy judges it, EC-344), open the pane on it and switch its strips. The
// confidence track's layer is here too (plugin › Sequence › Tracks). Imported only by the stub's `load`.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { StateTransform } from '@molstar/core/state';
import { Task } from '@molstar/core/task';
import { Asset, type AssetManager } from '@molstar/core/util/assets';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { unzip } from '@molstar/core/util/zip/zip';
import { CIF } from '@molstar/io/reader/cif';
import { DefaultQueryRuntimeTable } from '@molstar/model/script/runtime/query/compiler';
import { MmcifFormat } from '@molstar/model/formats/structure/mmcif';
import type { Model } from '@molstar/model/model/structure';
import { StructureElement, StructureProperties } from '@molstar/model/model/structure';
import {
  codedError,
  type Ref,
  type StructCommand,
  type StructExtension,
  type StructExtensionContext,
  type StructModels,
  type StructRunOptions,
  type TargetInput,
} from '@molstar/struct-plugin';
import type { StructEngineContext } from '@molstar/struct-plugin/extensions/types';
import type { PaeMatrix } from '../pae/data.js';
import { type AssociatedPae, associatedPaeOf } from '../pae/associated.js';
import { QualityAutoPreset } from '../quality-assessment/auto-preset.js';
import { PLDDTConfidenceColorThemeProvider } from '../quality-assessment/color/plddt.js';
import { QmeanScoreColorThemeProvider } from '../quality-assessment/color/qmean.js';
import { QualityAssessmentProvider } from '../quality-assessment/prop.js';
import { AfdbError, type AfdbEntry, afdbApiUrl, afdbEntryOf, readAfdbPae } from './afdb.js';
import { carriesPae, cifMatrix, jsonMatrix, ownMatrix, paeMetrics } from './matrix.js';
import { QualityLabel, QualityQuerySymbols } from './quality.js';
import { PaeListing } from './listing.js';
import { confidenceLayer } from './track.js';
import {
  ConfidenceTrackId,
  type FetchArgs,
  ModelArchiveId,
  PaeCommandIds as Ids,
  type PaeModel,
  PaePlaceIds,
  type PaeRow,
  type PaeService,
  type PaeShown,
  type SetStripsArgs,
  type ShowArgs,
} from './types.js';

type Engine = StructEngineContext['engine'];
/** A structure's fetch status, for the model it was asked for (a replaced model's is not the new one's). */
type Status = { readonly model: Model; readonly fetching: number; readonly error?: string };
/** A fetched PAE, kept for the model it was fetched for (a structure replaced meanwhile drops it). */
type Fetched = { readonly model: Model; readonly matrix: PaeMatrix; readonly note?: string };

/** A read in flight: its model and scope, its result, the read's own abort, how many runs wait on it. */
type Inflight = {
  readonly model: Model;
  readonly scope: string;
  readonly done: Promise<Fetched>;
  readonly read: AbortController;
  waiting: number;
};

const message = (e: unknown) => (e instanceof Error ? e.message : String(e));
const sameRow = (a: PaeRow, b: PaeRow) => JSON.stringify(a) === JSON.stringify(b);
/** Each matrix's number (`row.matrix`): a new matrix of the same size is another row. */
const MatrixIds = new WeakMap<PaeMatrix, number>();
let matrixCount = 0;
const matrixId = (m: PaeMatrix) => {
  let id = MatrixIds.get(m);
  if (id === undefined) MatrixIds.set(m, (id = ++matrixCount));
  return id;
};
const hostOf = (url: string) => {
  try {
    return new URL(url).host || undefined;
  } catch {
    return undefined;
  }
};
const sizeOf = (m: PaeMatrix) => ({ residues: m.size, chains: new Set(m.residues.map((r) => r.chain)).size });

/** A transform's address parameter (a text or an asset's `{ url }`), if any. */
function urlOf(params: unknown): string | undefined {
  const url = (params as { url?: unknown } | undefined)?.url;
  if (typeof url === 'string') return url || undefined;
  const inner = (url as { url?: unknown } | undefined)?.url;
  return typeof inner === 'string' && inner ? inner : undefined;
}

/** The PAE model: each structure's row read from the engine, again at each engine update, fetch and status. */
class Pae implements PaeModel {
  readonly revision = new State(0);
  readonly status = new State<ReadonlyMap<Ref, Status>>(new Map());
  readonly fetched = new Map<Ref, Fetched>();
  readonly #strips = new State(true);
  readonly #shown = new State<PaeShown>({ asked: 0 });
  readonly #rows = new Map<Ref, ReadonlyState<PaeRow>>();
  readonly #applies = new Map<Ref, ReadonlyState<boolean>>();
  /** By model and metric: its own matrix, read once (null: none). */
  readonly #own = new WeakMap<Model, Map<number | undefined, PaeMatrix | null>>();
  /** The metric chosen per structure (`pae.show { metric }`), of its model's own. */
  readonly metricChoice = new Map<Ref, number>();
  readonly #carries = new WeakMap<Model, boolean>();
  readonly structures: ReadonlyState<readonly Ref[]>;
  readonly strips = this.#strips.asReadonly;
  readonly shown = this.#shown.asReadonly;
  /** Each structure's fetch in flight (one read however many ask), by the model it was asked for. */
  readonly inflight = new Map<Ref, Inflight[]>();

  constructor(
    readonly engine: Engine,
    readonly models: StructModels,
  ) {
    this.structures = derive([this.revision, models.scene.roots], (_, roots) =>
      roots.filter((n) => n.kind === 'structure' && this.appliesNow(n.id)).map((n) => n.id),
    );
  }

  modelOf(ref: Ref): Model | undefined {
    return this.models.scene.structureData(ref)?.model;
  }

  /** The model's own PAE (a metric by id, none: the first), read once. */
  own(model: Model, metric?: number): PaeMatrix | undefined {
    let byMetric = this.#own.get(model);
    if (!byMetric) this.#own.set(model, (byMetric = new Map()));
    let m = byMetric.get(metric);
    if (m === undefined) byMetric.set(metric, (m = ownMatrix(model, metric) ?? null));
    return m ?? undefined;
  }

  /** The model's own PAE metrics (none unless its file lists them). */
  metrics(model: Model): readonly { readonly id: number; readonly name: string }[] {
    return this.#carriesPae(model) && MmcifFormat.is(model.sourceData) ? paeMetrics(model.sourceData.data.frame) : [];
  }

  #carriesPae(model: Model): boolean {
    let c = this.#carries.get(model);
    if (c === undefined) this.#carries.set(model, (c = carriesPae(model)));
    return c;
  }

  matrix(ref: Ref): PaeMatrix | undefined {
    const model = this.modelOf(ref);
    if (!model) return undefined;
    if (this.#carriesPae(model)) {
      const own = this.own(model, this.metricChoice.get(ref));
      if (own) return own;
    }
    const f = this.fetched.get(ref);
    return f && f.model === model ? f.matrix : undefined;
  }

  /** Has one without reading the matrix: the file lists the metric, or one was fetched for this model. */
  has(ref: Ref, model = this.modelOf(ref)): boolean {
    if (!model) return false;
    const f = this.fetched.get(ref);
    if (f && f.model === model) return true;
    // a ModelCIF whose metric is in an associated file lists it but has no rows: read to tell
    return this.#carriesPae(model) && !!this.own(model);
  }

  /** The cells from the structure to the root: their labels, addresses and file names (what it was loaded from). */
  #ancestry(ref: Ref): { texts: (string | undefined)[]; url?: string } {
    const cells = this.engine.state.data.cells;
    const texts: (string | undefined)[] = [];
    let url: string | undefined;
    for (let c = cells.get(ref); c && c.transform.ref !== StateTransform.RootRef; c = cells.get(c.transform.parent)) {
      const p = c.transform.params as { file?: { name?: string }; label?: string } | undefined;
      const u = urlOf(p);
      url ??= u;
      texts.push(c.obj?.label, u, p?.file?.name, p?.label);
    }
    return { texts, ...(url ? { url } : {}) };
  }

  afdbEntry(ref: Ref, model = this.modelOf(ref)): AfdbEntry | undefined {
    if (!model) return undefined;
    const texts: (string | undefined)[] = [model.entryId, model.label];
    if (MmcifFormat.is(model.sourceData)) {
      const frame = model.sourceData.data.frame;
      texts.push(frame.header, frame.categories.entry?.getField('id')?.str(0));
    }
    return afdbEntryOf([...texts, ...this.#ancestry(ref).texts]);
  }

  associated(ref: Ref, model = this.modelOf(ref)): AssociatedPae | undefined {
    if (!model || !MmcifFormat.is(model.sourceData)) return undefined;
    return associatedPaeOf(model.sourceData.data.frame, this.#ancestry(ref).url);
  }

  /** Where a fetch reads a structure's PAE (Model Archive's associated file first), with the id messages name. */
  source(ref: Ref, model = this.modelOf(ref)) {
    if (!model) return undefined;
    const file = this.associated(ref, model);
    if (file) return { service: 'Model Archive' as const, id: model.entryId || ref, file };
    const entry = this.afdbEntry(ref, model);
    return entry ? { service: 'AlphaFold DB' as const, id: entry.id, entry } : undefined;
  }

  appliesNow(ref: Ref): boolean {
    const model = this.modelOf(ref);
    return !!model && (this.has(ref, model) || !!this.source(ref, model));
  }

  applies(ref: Ref): ReadonlyState<boolean> {
    let s = this.#applies.get(ref);
    if (!s) this.#applies.set(ref, (s = derive([this.revision, this.models.scene.roots], () => this.appliesNow(ref))));
    return s;
  }

  row(ref: Ref): ReadonlyState<PaeRow> {
    let s = this.#rows.get(ref);
    if (!s) {
      s = derive([this.revision, this.status], (_, status) => this.read(ref, status.get(ref)), sameRow);
      this.#rows.set(ref, s);
    }
    return s;
  }

  read(ref: Ref, kept: Status | undefined): PaeRow {
    const model = this.modelOf(ref);
    // a status of the model it was asked for only: a replaced model's fetch and error are not this one's
    const status = kept && kept.model === model ? kept : undefined;
    const fetching = (status?.fetching ?? 0) > 0;
    if (!model) return { has: false, fetching: false };
    const has = this.has(ref, model);
    const source = has ? undefined : this.source(ref, model);
    const f = this.fetched.get(ref);
    const m = has ? this.matrix(ref) : undefined;
    const url = source && (source.service === 'AlphaFold DB' ? afdbApiUrl(source.entry!.accession) : source.file!.url);
    const refused = url && this.#refused(url);
    const host = url && hostOf(url);
    const error = fetching || has ? undefined : status?.error;
    const metrics = this.metrics(model);
    return {
      has,
      ...(source ? { service: source.service, id: source.id } : {}),
      ...(host ? { host } : {}),
      fetching,
      ...(error ? { error } : {}),
      ...(refused ? { refused } : {}),
      ...(m ? { size: sizeOf(m), matrix: matrixId(m), max: m.max } : {}),
      ...(has && f?.note && f.model === model ? { note: f.note } : {}),
      ...(metrics.length > 1 ? { metrics, metric: this.metricChoice.get(ref) ?? metrics[0].id } : {}),
    };
  }

  /** The read policy's answer for the person's press (plugin › Security › Policy, `check`): a reason when refused. */
  #refused(url: string): string | undefined {
    const check = this.models.readPolicy?.check(url, 'person');
    return check && !check.allowed ? check.reason : undefined;
  }

  /**
   * A structure's status for `model`, written only while it is there (a fetch ending after its removal leaves no entry)
   * and only for that model (another model's is started afresh); its count never below 0.
   */
  setStatus(ref: Ref, model: Model, f: (s: Status) => Omit<Status, 'model'>) {
    if (!this.engine.state.data.cells.has(ref)) return;
    const m = new Map(this.status.value);
    const kept = m.get(ref);
    const next = f(kept && kept.model === model ? kept : { model, fetching: 0 });
    m.set(ref, { ...next, model, fetching: Math.max(0, next.fetching) });
    this.status.set(m);
  }

  setStrips(on: boolean) {
    this.#strips.set(on);
  }

  ask(structure: Ref, target: ShowArgs['target'], residue: number | undefined) {
    this.#shown.set({
      structure,
      ...(target !== undefined ? { target } : {}),
      ...(residue !== undefined ? { residue } : {}),
      asked: this.#shown.value.asked + 1,
    });
  }

  bump() {
    this.revision.set(this.revision.value + 1);
  }

  /** Forgets what is kept for structures gone (an engine update), and fetched PAEs of replaced models. */
  prune() {
    const cells = this.engine.state.data.cells;
    for (const map of [this.#rows, this.#applies] as Map<Ref, unknown>[])
      for (const ref of map.keys()) if (!cells.has(ref)) map.delete(ref);
    for (const [ref, f] of this.fetched) if (this.modelOf(ref) !== f.model) this.fetched.delete(ref);
    for (const ref of this.metricChoice.keys()) if (!cells.has(ref)) this.metricChoice.delete(ref);
    // gone, or of another model (its error and count not the new one's)
    const stale = ([ref, s]: [Ref, Status]) => !cells.has(ref) || this.modelOf(ref) !== s.model;
    if ([...this.status.value].some(stale)) this.status.set(new Map([...this.status.value].filter((e) => !stale(e))));
  }
}

/** Reads a URL through the run's assets (judged by its scope): JSON, or bytes. */
async function readUrl<T extends 'json' | 'binary'>(assets: AssetManager, url: string, type: T, signal: AbortSignal) {
  const task = assets.resolve(Asset.getUrlAsset(assets, url), type);
  const wrapper = await task.run();
  if (signal.aborted) {
    wrapper.dispose();
    throw signal.reason ?? new Error('Aborted');
  }
  const data = wrapper.data;
  wrapper.dispose();
  return data as T extends 'json' ? unknown : Uint8Array;
}

/** What an associated archive may hold before anything is inflated (Model Archive's: a PAE and an MSA). */
const ArchiveLimits = { maxEntries: 256, maxBytes: 1 << 30 };

/** Model Archive's associated file: the CIF (or the zip's entry) parsed, its pairwise metric over the model. */
async function readAssociated(assets: AssetManager, file: AssociatedPae, model: Model, signal: AbortSignal) {
  let bytes = await readUrl(assets, file.url, 'binary', signal);
  if (file.path) {
    const buf = bytes.buffer.slice(bytes.byteOffset, bytes.byteOffset + bytes.byteLength) as ArrayBuffer;
    const path = file.path;
    const entries = await Task.create('Unzip the PAE', (ctx) =>
      unzip(ctx, buf, false, ArchiveLimits, (name) => name === path),
    ).run();
    const entry = entries[path];
    if (!(entry instanceof Uint8Array)) throw new Error(`the archive has no ${path}`);
    bytes = entry;
  }
  const parsed = await CIF.parse(bytes).run();
  if (parsed.isError) throw new Error(parsed.message);
  const frame = parsed.result.blocks[0];
  const m = frame && cifMatrix(model, frame);
  if (!m) throw new Error("it has no PAE over the model's residues");
  return { matrix: m };
}

/** The matrix's index of a target's first residue (author chain, number and insertion code); none outside it. */
function residueIn(m: PaeMatrix | undefined, loci: StructureElement.Loci): number | undefined {
  const l = m && StructureElement.Loci.getFirstLocation(loci);
  if (!l) return undefined;
  const chain = StructureProperties.chain.auth_asym_id(l);
  const seq = StructureProperties.residue.auth_seq_id(l);
  const ins = StructureProperties.residue.pdbx_PDB_ins_code(l) ?? '';
  const k = m!.residues.findIndex((r) => r.chain === chain && r.seq === seq && r.insCode === ins);
  return k < 0 ? undefined : k;
}

const Models = new WeakMap<object, Pae>();
const Engines = new WeakMap<object, Engine>();

function commands(ctx: StructExtensionContext): StructCommand[] {
  const models = ctx.models;
  const pae = () => {
    const m = Models.get(models);
    if (!m) throw codedError('struct.extension.unknown', 'Model Archive is not loaded');
    return m;
  };
  const nameOf = (ref: Ref) => models.scene.node(ref).value?.label ?? ref;
  const structureOf = (ref: Ref) => {
    const m = pae();
    const model = m.modelOf(ref);
    if (!model) throw codedError('struct.scene.not-found', `No structure "${ref}"`, undefined, undefined, { ref });
    return { m, model, name: nameOf(ref) };
  };

  /**
   * The PAE of a structure, fetched through the run's assets (none: refused, never the engine's manager). Concurrent
   * asks of one model and one read scope share one read, which lives while any of them waits (each caller's abort is
   * its own); a narrower or wider scope reads on its own. A result for a structure removed or replaced meanwhile is
   * dropped.
   */
  const fetched = async (ref: Ref, assets: AssetManager | undefined, signal: AbortSignal, scope: string) => {
    const { m, model, name } = structureOf(ref);
    if (m.has(ref, model)) return { m, name, already: true as const };
    const source = m.source(ref, model);
    if (!source)
      throw codedError(
        'struct.properties.not-applicable',
        `"${name}" names no PAE file and is not an AlphaFold DB entry (an AF-<UniProt>-F<n> id): there is no PAE to fetch`,
      );
    if (!assets)
      throw codedError(
        'struct.properties.failed',
        `No read policy to fetch from ${source.service}: compose the security feature`,
      );
    const list = m.inflight.get(ref) ?? [];
    let f = list.find((e) => e.model === model && e.scope === scope);
    if (!f) {
      const read = new AbortController();
      m.setStatus(ref, model, (x) => ({ fetching: x.fetching + 1 }));
      const json = (url: string) => readUrl(assets, url, 'json', read.signal);
      const done = (async (): Promise<Fetched> => {
        if (source.service === 'AlphaFold DB') {
          const got = await readAfdbPae(source.entry, json, read.signal);
          const mx = jsonMatrix(model, got.json);
          if (typeof mx === 'string') throw new Error(`the PAE from ${got.url} does not fit "${name}": ${mx}`);
          return { model, matrix: mx, ...(got.note ? { note: got.note } : {}) };
        }
        return { model, ...(await readAssociated(assets, source.file, model, read.signal)) };
      })();
      const entry: Inflight = { model, scope, done, read, waiting: 0 };
      m.inflight.set(ref, [...list, entry]);
      const leave = () => {
        const rest = (m.inflight.get(ref) ?? []).filter((e) => e !== entry);
        if (rest.length) m.inflight.set(ref, rest);
        else m.inflight.delete(ref);
      };
      done.then(
        (x) => {
          leave();
          // a result for a model replaced meanwhile is not the new one's
          if (m.modelOf(ref) === model) m.fetched.set(ref, x);
          m.setStatus(ref, model, (s) => ({ fetching: s.fetching - 1 }));
          m.bump();
        },
        (e: unknown) => {
          leave();
          const why = e instanceof AfdbError ? e.message : message(e);
          const text = `Could not fetch the PAE of ${source.id}: ${why}`;
          // every asker gone: no failure to keep
          m.setStatus(ref, model, (s) => ({
            fetching: s.fetching - 1,
            ...(read.signal.aborted ? {} : { error: text }),
          }));
        },
      );
      f = entry;
    }
    const entry = f;
    entry.waiting++;
    // this caller's abort is its own: the read stops when the last one waiting leaves
    let off = () => {};
    const aborted = new Promise<never>((_, reject) => {
      const stop = () => reject(signal.reason ?? new Error('Aborted'));
      if (signal.aborted) return stop();
      signal.addEventListener('abort', stop, { once: true });
      off = () => signal.removeEventListener('abort', stop);
    });
    try {
      await Promise.race([entry.done, aborted]);
    } catch (e) {
      if (signal.aborted) throw signal.reason ?? new Error('Aborted');
      const why = e instanceof AfdbError ? e.message : message(e);
      const code = String((e as { code?: unknown })?.code ?? '');
      throw codedError(
        code.startsWith('struct.security.') ? (code as 'struct.properties.failed') : 'struct.properties.failed',
        `Could not fetch the PAE of ${source.id}: ${why}`,
        undefined,
        e,
      );
    } finally {
      off();
      if (--entry.waiting === 0 && signal.aborted) entry.read.abort(signal.reason);
    }
    if (m.modelOf(ref) !== model)
      throw codedError('struct.scene.not-found', `"${name}" changed while its PAE was fetched`, undefined, undefined, {
        ref,
      });
    return { m, name, already: false as const, service: source.service };
  };

  /** A run's read scope as a key: one read is shared by the runs of one scope only. */
  const scopeOf = (o: StructRunOptions | undefined) => JSON.stringify(o?.scope ?? { origin: o?.origin ?? 'person' });

  const fetch: StructCommand<FetchArgs> = {
    id: Ids.fetch,
    title: 'Fetch the PAE',
    ...PaeListing.fetch,
    category: 'Model quality',
    effect: 'read',
    params: () => ({ structure: PD.Text('') }),
    async run(args, c, signal, options) {
      const r = await fetched(args.structure, c.assets, signal, scopeOf(options));
      if (r.already) return { changed: false, message: `"${r.name}" has a PAE already` };
      const mx = r.m.matrix(args.structure)!;
      return {
        changed: false,
        message: `Fetched the PAE of "${r.name}" from ${r.service as PaeService}: ${mx.size} × ${mx.size} residues, up to ${mx.max.toFixed(1)} Å`,
      };
    },
  };

  const show: StructCommand<ShowArgs> = {
    id: Ids.show,
    title: 'Open the PAE plot',
    ...PaeListing.show,
    category: 'Model quality',
    effect: 'view',
    params: () => ({
      structure: PD.Text(''),
      target: PD.Optional(PD.Value<TargetInput>('')) as never,
      metric: PD.Optional(PD.Numeric(0)) as never,
    }),
    async run(args, c, signal, options) {
      const m = pae();
      const target = args.target || undefined;
      const atoms = target !== undefined ? c.targets.resolveLoci(target).loci : undefined;
      // the atom menu's: the structure its target is in, else the first that has or can fetch one
      const picked = atoms && [...atoms].find(([s, l]) => l.elements.length > 0 && m.appliesNow(s))?.[0];
      const ref = args.structure || picked || m.structures.value[0];
      if (!ref) throw codedError('struct.properties.not-applicable', 'No structure has or can fetch a PAE');
      // one of the model's own metrics (the pane's choice): checked against the file's
      if (args.metric !== undefined) {
        const model = m.modelOf(ref);
        if (!model || !m.metrics(model).some((x) => x.id === args.metric))
          throw codedError('struct.properties.not-applicable', `The model has no PAE metric ${args.metric}`);
        m.metricChoice.set(ref, args.metric);
        m.bump();
      }
      const r = await fetched(ref, c.assets, signal, scopeOf(options));
      const loci = atoms?.get(ref);
      m.ask(ref, target, loci && residueIn(m.matrix(ref), loci));
      if (ctx.commands.registered('view.open') !== undefined)
        await ctx.commands.run('view.open', { view: PaePlaceIds.pane }, {
          quiet: true,
          signal,
        } satisfies StructRunOptions);
      return { changed: true, message: `The PAE of "${r.name}"` };
    },
  };

  const setStrips: StructCommand<SetStripsArgs> = {
    id: Ids.setStrips,
    title: 'PAE confidence strips',
    category: 'Model quality',
    effect: 'view',
    safe: true,
    params: () => ({ on: PD.Boolean(true) }),
    async run(args) {
      const m = pae();
      if (m.strips.value === args.on)
        return { changed: false, message: `The strips are ${args.on ? 'shown' : 'hidden'} already` };
      m.setStrips(args.on);
      return { changed: true, message: args.on ? 'Confidence strips shown' : 'Confidence strips hidden' };
    },
  };

  return [fetch, show, setStrips] as StructCommand[];
}

/** Model Archive, loaded: what the stub (`ModelArchive`) declares. */
export const ModelArchiveLoaded: StructExtension = {
  id: ModelArchiveId,
  title: 'Model quality',
  engineHook({ engine, registrar, models }) {
    registrar.registryEntry({
      structure: {
        themes: { color: [PLDDTConfidenceColorThemeProvider, QmeanScoreColorThemeProvider] },
        presets: { representation: [QualityAutoPreset] },
      },
    });
    engine.customModelProperties.register(QualityAssessmentProvider, false);
    // the "Confident pLDDT" keyword's symbols (`QualitySymbols`), counted by the table: undone with the extension
    for (const symbol of QualityQuerySymbols) {
      DefaultQueryRuntimeTable.addSymbol(symbol);
      registrar.add(() => DefaultQueryRuntimeTable.removeSymbol(symbol));
    }
    registrar.add(() => engine.customModelProperties.unregister(QualityAssessmentProvider.descriptor.name));
    Engines.set(models, engine);
    const sub = engine.state.data.events.changed.subscribe(() => {
      const m = Models.get(models);
      m?.prune();
      m?.bump();
    });
    registrar.add(() => {
      sub.unsubscribe();
      Engines.delete(models);
      Models.delete(models);
    });
  },
  models(ctx) {
    const engine = Engines.get(ctx.models);
    if (!engine) throw codedError('struct.extension.failed', 'Model Archive has no engine');
    const pae = new Pae(engine, ctx.models);
    Models.set(ctx.models, pae);
    return { pae };
  },
  commands: (ctx) => commands(ctx as StructExtensionContext),
  labels: [QualityLabel],
  sequenceTracks: [
    {
      id: ConfidenceTrackId,
      label: 'Confidence',
      layer: ({ data }) => confidenceLayer(data),
    },
  ],
};
