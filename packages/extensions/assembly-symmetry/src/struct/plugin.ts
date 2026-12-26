/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Assembly symmetry's Struct* plugin part, loaded (the package's `_spec`, Plugin part): the engine hook registers the
// property, the axes' preset and action and the cluster theme (plugin › Extensions › Engine hook); the model is the
// row's state; the commands fetch (a read, through the run's asset manager: the read policy judges it, EC-344), show,
// hide and remove the axes and set the choice and the coloring (each a step). Imported only by the stub's `load`.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { Task } from '@molstar/core/task';
import type { AssetManager } from '@molstar/core/util/assets';
import type { Structure } from '@molstar/model/model/structure';
import {
  codedError,
  type Ref,
  type StructCommand,
  type StructExtension,
  type StructModels,
  type SceneKind,
} from '@molstar/struct-plugin';
import {
  currentDefinition,
  setCellVisible,
  setParamPath,
  stoppedBy,
  updateCellParams,
} from '@molstar/struct-plugin/extension';
import { AssemblySymmetryClusterColorThemeProvider } from '../color.js';
import { AssemblySymmetryDataProvider, AssemblySymmetryProvider } from '../prop.js';
import { AssemblySymmetry3D, AssemblySymmetryPreset, InitAssemblySymmetry3D } from '../transforms.js';
import { AssemblySymmetryParams as Params } from './params.js';
import {
  appliesTo,
  axesRef,
  bump,
  choose,
  chosenIndex,
  coloredByCluster,
  type EnginePart,
  Engines,
  infosOf,
  isShown,
  PropName,
  recolor,
  removeAxes,
  serviceName,
  serviceParams,
  structureAt,
} from './engine.js';
import {
  type AssemblySymmetryModel,
  AssemblySymmetryCommandIds as Ids,
  AssemblySymmetryId,
  type FetchArgs,
  type HideArgs,
  AxesKind,
  type SetArgs,
  type SetAxesArgs,
  type ShowArgs,
  type SymmetryInfo,
  type SymmetryRow,
} from './types.js';

/**
 * The cluster theme, which never fetches by itself: it colors by what a command fetched (or a session's properties
 * node), so choosing it in a picker reaches no network.
 */
const ClusterColorTheme: typeof AssemblySymmetryClusterColorThemeProvider = {
  ...AssemblySymmetryClusterColorThemeProvider,
  ensureCustomProperties: {
    attach: async (ctx, data) => {
      const s = data.structure?.root;
      if (s && AssemblySymmetryProvider.get(s).value) {
        await AssemblySymmetryClusterColorThemeProvider.ensureCustomProperties!.attach(ctx, data);
      }
    },
    detach: (data) => AssemblySymmetryClusterColorThemeProvider.ensureCustomProperties!.detach(data),
  },
};

type Status = { readonly fetching: number; readonly error?: string };
const message = (e: unknown) => (e instanceof Error ? e.message : String(e));
const sameRow = (a: SymmetryRow, b: SymmetryRow) => JSON.stringify(a) === JSON.stringify(b);

/** The rows' model: each structure's row read from the engine, again at each engine update and fetch. */
class SymmetryModel implements AssemblySymmetryModel {
  readonly status = new State<ReadonlyMap<Ref, Status>>(new Map());
  readonly #rows = new Map<Ref, ReadonlyState<SymmetryRow>>();
  readonly #applies = new Map<Ref, ReadonlyState<boolean>>();

  constructor(readonly part: EnginePart) {}

  applies(structure: Ref): ReadonlyState<boolean> {
    let s = this.#applies.get(structure);
    if (!s) {
      s = derive(this.part.revision, () => appliesTo(structureAt(this.part.engine, structure)));
      this.#applies.set(structure, s);
    }
    return s;
  }

  row(structure: Ref): ReadonlyState<SymmetryRow> {
    let s = this.#rows.get(structure);
    if (!s) {
      s = derive(
        [this.part.revision, this.status],
        (_, status) => this.read(structure, status.get(structure)),
        sameRow,
      );
      this.#rows.set(structure, s);
    }
    return s;
  }

  read(ref: Ref, status: Status | undefined): SymmetryRow {
    const { engine } = this.part;
    const s = structureAt(engine, ref);
    const service = serviceName(engine);
    const fetching = (status?.fetching ?? 0) > 0;
    const error = fetching ? undefined : status?.error;
    if (!s) return { applies: false, service, fetching, shown: false, colorByCluster: false };
    const symmetries = infosOf(s);
    const index = chosenIndex(engine, ref);
    const node = axesRef(engine, ref);
    return {
      applies: appliesTo(s),
      service,
      fetching,
      ...(error ? { error } : {}),
      ...(symmetries ? { symmetries } : {}),
      ...(index >= 0 && symmetries?.[index] ? { chosen: index + 1 } : {}),
      shown: isShown(engine, node),
      ...(node ? { node } : {}),
      colorByCluster: coloredByCluster(engine, ref),
    };
  }

  /** A structure's status, written only while it is there: a fetch ending after its removal leaves no entry. */
  setStatus(ref: Ref, f: (s: Status) => Status) {
    if (!this.part.engine.state.data.cells.has(ref)) return;
    const m = new Map(this.status.value);
    m.set(ref, f(m.get(ref) ?? { fetching: 0 }));
    this.status.set(m);
  }

  /** Each structure's fetch in flight (one query however many ask), by the structure object it was asked for. */
  readonly inflight = new Map<
    Ref,
    { readonly s: Structure; readonly done: Promise<void>; waiters: number; abort(): void }
  >();

  /** Forgets what is kept for structures and representations gone (an engine update). */
  prune() {
    const cells = this.part.engine.state.data.cells;
    for (const map of [this.#rows, this.#applies, this.part.colors] as Map<Ref, unknown>[])
      for (const ref of map.keys()) if (!cells.has(ref)) map.delete(ref);
    if ([...this.status.value.keys()].some((ref) => !cells.has(ref)))
      this.status.set(new Map([...this.status.value].filter(([ref]) => cells.has(ref))));
  }
}

const Models = new WeakMap<object, SymmetryModel>();

function commands(models: StructModels): StructCommand[] {
  const model = () => {
    const m = Models.get(models);
    if (!m) throw codedError('struct.extension.unknown', 'Assembly symmetry is not loaded');
    return m;
  };

  /** The structure, applicable, with its label. */
  const structureOf = (ref: Ref) => {
    const m = model();
    const s = structureAt(m.part.engine, ref);
    if (!s) throw codedError('struct.scene.not-found', `No structure "${ref}"`, undefined, undefined, { ref });
    const name = models.scene.node(ref).value?.label ?? ref;
    if (!appliesTo(s)) {
      throw codedError(
        'struct.properties.not-applicable',
        `${serviceName(m.part.engine)} annotates the symmetry of a PDB entry's assemblies of two chains or more; "${name}" is not one`,
      );
    }
    return { m, s, name };
  };

  /**
   * The symmetries the service has for the structure, fetched once through the run's assets (judged by its scope; none:
   * refused, never the engine's unscoped manager). Concurrent asks share one query; a result for a structure removed or
   * replaced meanwhile is dropped (the ask fails, nothing is chosen on it).
   */
  const fetched = async (ref: Ref, assets: AssetManager | undefined, signal: AbortSignal) => {
    const { m, s, name } = structureOf(ref);
    const have = infosOf(s);
    if (have) return { m, s, name, list: have };
    const engine = m.part.engine;
    const service = serviceName(engine);
    if (!assets)
      throw codedError(
        'struct.properties.failed',
        `No read policy to fetch from ${service}: compose the security feature`,
      );
    let f = m.inflight.get(ref);
    if (!f || f.s !== s) {
      const reads = new AbortController();
      const task = Task.create('Assembly symmetry', (runtime) =>
        AssemblySymmetryDataProvider.attach(
          { runtime, assetManager: stoppedBy(assets, reads.signal), errorContext: engine.errorContext },
          s,
          serviceParams(engine),
        ),
      );
      const current = () => structureAt(engine, ref) === s;
      m.setStatus(ref, (x) => ({ fetching: x.fetching + 1 }));
      const entry = {
        s,
        waiters: 0,
        abort() {
          engine.managers.task.requestAbort(task.id, 'Cancelled');
          reads.abort();
          // an ask after it reads anew
          if (m.inflight.get(ref) === entry) m.inflight.delete(ref);
        },
        done: engine.runTask(task).then(
          () => m.setStatus(ref, (x) => ({ fetching: x.fetching - 1 })),
          (e: unknown) => {
            const text = `Could not get the symmetry of "${name}" from ${service}: ${message(e)}`;
            // a cancel is no failure; a failure for a structure replaced meanwhile is not the new one's
            m.setStatus(ref, (x) => ({
              fetching: x.fetching - 1,
              ...(current() && !reads.signal.aborted ? { error: text } : {}),
            }));
            throw codedError('struct.properties.failed', text, undefined, e);
          },
        ),
      };
      entry.done.then(
        () => m.inflight.get(ref) === entry && m.inflight.delete(ref),
        () => m.inflight.get(ref) === entry && m.inflight.delete(ref),
      );
      m.inflight.set(ref, entry);
      f = entry;
    }
    const mine = f;
    mine.waiters++;
    // each leaves at once; the last waiter to cancel cancels the query
    let onAbort = () => {};
    const left = new Promise<void>((resolve) => {
      onAbort = () => {
        if (--mine.waiters === 0) mine.abort();
        resolve();
      };
    });
    signal.addEventListener('abort', onAbort, { once: true });
    try {
      await Promise.race([mine.done, left]);
    } finally {
      signal.removeEventListener('abort', onAbort);
      if (!signal.aborted) mine.waiters--;
    }
    if (signal.aborted) throw signal.reason ?? new Error('Aborted');
    if (structureAt(engine, ref) !== s)
      throw codedError(
        'struct.scene.not-found',
        `"${name}" changed while its symmetry was fetched`,
        undefined,
        undefined,
        { ref },
      );
    return { m, s, name, list: infosOf(s) ?? [] };
  };

  /** The symmetry asked for (by number), else the chosen one, else the first that is not C1. */
  const pick = (
    list: readonly SymmetryInfo[],
    n: number | undefined,
    chosen: number,
    name: string,
    service: string,
  ) => {
    const symmetric = list.filter((x) => x.symbol !== 'C1');
    if (!symmetric.length)
      throw codedError('struct.structure.no-symmetry', `${service} lists no symmetry but C1 for "${name}"`);
    if (!n) return list[chosen] && list[chosen].symbol !== 'C1' ? list[chosen] : symmetric[0];
    const x = list[n - 1];
    if (!x || x.symbol === 'C1') {
      const numbers = symmetric.map((y) => y.index).join(', ');
      throw codedError('struct.structure.no-symmetry', `"${name}" has no symmetry ${n} with axes: give ${numbers}`);
    }
    return x;
  };

  const fetch: StructCommand<FetchArgs, readonly SymmetryInfo[]> = {
    id: Ids.fetch,
    title: 'Fetch the assembly symmetry',
    category: 'Assembly symmetry',
    effect: 'read',
    params: Params.fetch,
    async run(args, ctx, signal) {
      // a structure the service does not cover answers none when asked so (a preset's `after`: the look kept, v5's)
      if (args.ifCovered) {
        const m = model();
        const s = structureAt(m.part.engine, args.structure);
        if (s && !appliesTo(s)) {
          const name = models.scene.node(args.structure).value?.label ?? args.structure;
          return { data: [], changed: false, message: `${serviceName(m.part.engine)} does not cover "${name}"` };
        }
      }
      const { list, name, m } = await fetched(args.structure, ctx.assets, signal);
      const n = list.filter((x) => x.symbol !== 'C1').length;
      return {
        data: list,
        changed: false,
        message: `${serviceName(m.part.engine)} lists ${n} symmetr${n === 1 ? 'y' : 'ies'} besides C1 for "${name}"`,
      };
    },
  };

  const hide: StructCommand<HideArgs> = {
    id: Ids.hide,
    title: 'Hide the symmetry axes',
    category: 'Assembly symmetry',
    effect: 'commit',
    params: Params.hide,
    async run(args) {
      const { m, name } = structureOf(args.structure);
      const axes = axesRef(m.part.engine, args.structure);
      if (!axes || !setCellVisible(m.part.engine, axes, false))
        return { changed: false, message: `"${name}" shows no symmetry axes` };
      return { changed: true, message: `Hid the symmetry axes of "${name}"` };
    },
  };

  const remove: StructCommand<HideArgs> = {
    id: Ids.remove,
    title: 'Remove the symmetry axes',
    category: 'Assembly symmetry',
    effect: 'commit',
    params: Params.hide,
    async run(args) {
      const { m, name } = structureOf(args.structure);
      if (!(await removeAxes(m.part.engine, args.structure)))
        return { changed: false, message: `"${name}" has no symmetry axes drawn` };
      return { changed: true, message: `Removed the symmetry axes of "${name}"` };
    },
  };

  const show: StructCommand<ShowArgs, SymmetryInfo | undefined> = {
    id: Ids.show,
    title: 'Show the symmetry axes',
    category: 'Assembly symmetry',
    effect: 'commit',
    params: Params.show,
    // the service is asked before the run waits for its turn; `run` finds the answer attached
    async before(args, ctx, signal) {
      if (args.visible !== false) await fetched(args.structure, ctx.assets, signal);
      return undefined;
    },
    async run(args, ctx, signal, options) {
      if (args.visible === false)
        return { ...(await hide.run({ structure: args.structure }, ctx, signal, options)), data: undefined };
      const { m, s, name, list } = await fetched(args.structure, ctx.assets, signal);
      const engine = m.part.engine;
      const chosen = chosenIndex(engine, args.structure);
      const x = pick(list, args.symmetry, chosen, name, serviceName(engine));
      if (isShown(engine, axesRef(engine, args.structure)) && chosen === x.index - 1)
        return { data: x, changed: false, message: `"${name}" already shows its ${x.symbol} axes` };
      await choose(m.part, args.structure, s, x.index - 1, { axes: true }, ctx.assets!);
      return { data: x, changed: true, message: `Showed the ${x.symbol} axes of "${name}"` };
    },
  };

  const set: StructCommand<SetArgs, SymmetryInfo | undefined> = {
    id: Ids.set,
    title: 'Set the assembly symmetry',
    category: 'Assembly symmetry',
    effect: 'commit',
    params: Params.set,
    async before(args, ctx, signal) {
      if (args.symmetry || args.colorByCluster) await fetched(args.structure, ctx.assets, signal);
      return undefined;
    },
    async run(args, ctx, signal) {
      const ref = args.structure;
      const { m, name } = structureOf(ref);
      const engine = m.part.engine;
      const colored = coloredByCluster(engine, ref);
      // turning the coloring off needs no symmetry: nothing fetched
      if (!args.symmetry && !args.colorByCluster) {
        if (args.colorByCluster === undefined || !colored)
          return { changed: false, message: `Nothing to change on "${name}"` };
        const b = engine.state.data.build();
        recolor(m.part, b, ref, false);
        await b.commit({ revertOnError: true });
        return { changed: true, message: `"${name}" no longer colored by symmetry cluster` };
      }
      const { s, list } = await fetched(ref, ctx.assets, signal);
      const chosen = chosenIndex(engine, ref);
      const x = pick(list, args.symmetry, chosen, name, serviceName(engine));
      if (args.colorByCluster && !x.clusters)
        throw codedError('struct.structure.no-symmetry', `The ${x.symbol} symmetry of "${name}" has no clusters`);
      const color =
        args.colorByCluster === undefined || args.colorByCluster === colored ? undefined : args.colorByCluster;
      if (chosen === x.index - 1 && color === undefined)
        return { data: x, changed: false, message: `"${name}" already has its ${x.symbol} symmetry so` };
      // a new choice recolors what is colored by the clusters (the theme reads the chosen symmetry)
      await choose(m.part, ref, s, x.index - 1, color === undefined ? {} : { color }, ctx.assets!);
      const said = color === undefined ? '' : color ? ', colored by cluster' : ', no longer colored by cluster';
      return { data: x, changed: true, message: `"${name}": the ${x.symbol} symmetry${said}` };
    },
  };

  // the axes' params edited by path (the inspector's full form over the axes' node: plugin › Scene › Kinds, `update`)
  const setAxes: StructCommand<SetAxesArgs> = {
    id: Ids.setAxes,
    title: 'Set the symmetry axes',
    category: 'Assembly symmetry',
    effect: 'commit',
    needs: ['loaded-structure'],
    coalesce: Ids.setAxes,
    params: Params.setAxes,
    async run(args) {
      const node = models.scene.get(args.ref);
      const m = Models.get(models);
      const cell = m?.part.engine.state.data.cells.get(args.ref);
      if (!m || !node || node.kind !== AxesKind || !cell)
        throw codedError('struct.scene.not-found', `No symmetry axes '${args.ref}'`);
      const next = setParamPath(
        cell.transform.params as object,
        currentDefinition(m.part.engine, args.ref),
        args.path,
        args.value,
        {
          noPath: 'struct.assembly-symmetry.no-path',
          badValue: 'struct.assembly-symmetry.bad-value',
        },
      );
      if (!(await updateCellParams(m.part.engine, args.ref, next)))
        return { changed: false, message: `'${node.label}' already has its ${args.path} so` };
      return { changed: true, message: `'${node.label}': ${args.path} set` };
    },
  };

  return [fetch, show, hide, remove, set, setAxes] as StructCommand[];
}

/**
 * The axes' scene kind (plugin › Scene › Kinds): their node under their structure's Other group, not a root shape;
 * its params edited in the inspector's full form (`set-axes`). Registered while the part is loaded.
 */
const AxesSceneKind: SceneKind = {
  kind: AxesKind,
  group: 'other',
  match: (c) => c.transformer === AssemblySymmetry3D.id,
  parent: (c) => c.structureRef ?? 'skip-to-parent',
  label: (c) => c.objectLabel,
  update: Ids.setAxes,
};

/** Assembly symmetry, loaded: what the stub (`AssemblySymmetry`) declares. */
export const AssemblySymmetryLoaded: StructExtension = {
  id: AssemblySymmetryId,
  title: 'Assembly symmetry',
  engineHook({ engine, registrar, models }) {
    registrar.registryEntry({
      structure: {
        themes: { color: [ClusterColorTheme] },
        presets: { representation: [AssemblySymmetryPreset] },
      },
      actions: [InitAssemblySymmetry3D],
    });
    engine.customStructureProperties.register(AssemblySymmetryProvider, false);
    registrar.add(() => engine.customStructureProperties.unregister(PropName));
    const part: EnginePart = { engine, revision: new State(0), colors: new Map() };
    Engines.set(models, part);
    const sub = engine.state.data.events.changed.subscribe(() => {
      Models.get(models)?.prune();
      bump(part);
    });
    // hidden or shown is no change of the tree
    const eye = engine.state.data.events.cell.stateUpdated.subscribe(() => bump(part));
    registrar.add(() => {
      eye.unsubscribe();
      sub.unsubscribe();
      Engines.delete(models);
      Models.delete(models);
    });
  },
  models(ctx) {
    const part = Engines.get(ctx.models);
    if (!part) throw codedError('struct.extension.failed', 'Assembly symmetry has no engine');
    const model = new SymmetryModel(part);
    Models.set(ctx.models, model);
    return { symmetry: model };
  },
  commands: (ctx) => commands(ctx.models),
  init: (ctx) => ctx.models.scene.registerKind(AxesSceneKind),
  session: { transformers: [AssemblySymmetry3D as never] },
};
