/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Unit cell row's inspector body (viewer › Scene › Extras): v5's properties of the cell shown under the
// structure's model (Opacity, Quality, Ref, Attachment first, the rest under Advanced: ui's params form), read by
// `scene.read-node` as the cell is now (committed ⊕ pending) and again at each of its versions; each edit a
// transaction through `structure.update-unit-cell` (`models.scene.editParam`: a drag one gesture and one step). A
// chunk of its own, loaded at the first open.

import { derive, State } from '@molstar/core/reactive';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { domView, onCleanup, Show } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { ViewRow } from '@molstar/ui/components/view/row';
import type { Ref, SceneNodeParams, StructResult } from '@molstar/struct-plugin';
import type { SceneOtherRowContext } from '../../spec.js';

function CellForm(props: { ctx: SceneOtherRowContext; id: Ref }) {
  const { ctx, id } = props;
  const form = new State<ParamsFormModel | undefined>(undefined);
  let disposed = false;
  let reads = 0;
  const read = async () => {
    const seq = ++reads;
    const r = await (
      ctx.plugin.commands as unknown as {
        run(id: string, args: object): Promise<StructResult<SceneNodeParams | null>>;
      }
    ).run('scene.read-node', { node: id });
    const data = r.ok ? r.value : undefined;
    if (disposed || seq !== reads || !data) return;
    const now = form.value;
    if (now) {
      now.load(data.params as never);
      return;
    }
    // every edit a transaction on the cell's param (plugin › Scene › Read a node, `editParam`): a drag one gesture
    // and one step, shown live, its row never loaded over while held; a pick one step
    form.set(
      new ParamsFormModel(data.definition, data.params as never, {
        transactions: {
          begin: (path) =>
            ctx.plugin.models.scene.editParam(id, path, 'structure.update-unit-cell', () => ({
              run: (cmd: string, args: object, o: { gesture?: string }) => ctx.viewer.run(cmd, args, o),
            })),
        },
      }),
    );
  };
  // the cell as it is now, then each version of it (an undo, another view's edit)
  let version = -1;
  const node = ctx.plugin.models.scene.node(id);
  const follow = () => {
    const n = node.value;
    if (!n || n.version === version) return;
    version = n.version;
    void read();
  };
  follow();
  onCleanup(node.listen(follow));
  onCleanup(() => {
    disposed = true;
  });
  return (
    <Show when={form} fallback={() => <ViewRow icon="loader-circle" label="Reading its properties…" />}>
      {(f) => (
        <div style="display: grid;" data-unit-cell-form="">
          <ParamsForm form={f} />
        </div>
      )}
    </Show>
  );
}

/** The body: the shown cell's properties, else how to show it. */
export const UnitCellView = domView<SceneOtherRowContext>(({ ctx }) => {
  const scene = ctx.plugin.models.scene;
  // one cell a model, tagged or not: the shape that owns the structure's model (the row's eye reads the same)
  const cell = derive([scene.roots, scene.node(ctx.structure)], (roots, s) =>
    s?.model === undefined ? undefined : roots.find((n) => n.owned && n.model === s.model)?.id,
  );
  return (
    <Show
      when={cell}
      fallback={() => <ViewRow plain label="Not shown" description="Show it (its eye) to set its properties." />}
    >
      {(id) => <CellForm ctx={ctx} id={id} />}
    </Show>
  );
});
