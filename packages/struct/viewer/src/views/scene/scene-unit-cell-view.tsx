/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Unit cell row's inspector body (viewer › Scene › Extras): v5's properties of the cell shown under the
// structure's model (Opacity, Quality, Ref, Attachment first, the rest under Advanced: ui's params form), read by
// `scene.read-node` as the cell is now and again at each of its versions; each edit one `structure.update-unit-cell`
// (a slider's drag the row's debounced edit, one step). A chunk of its own, loaded at the first open.

import { derive, State } from '@molstar/core/reactive';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { domView, onCleanup, Show } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { ViewRow } from '@molstar/ui/shell/view-frame';
import type { Ref, SceneNodeParams, StructResult } from '@molstar/struct-plugin';
import type { SceneOtherRowContext } from '../../spec.js';

type Values = Record<string, unknown>;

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
    const params = data.definition;
    form.set(
      new ParamsFormModel(params, data.params as never, {
        onChange: (next, name) => {
          const args = { structure: ctx.structure, path: name, value: (next as Values)[name] };
          // a number is a slider's drag: the row's debounced edit; a choice, a color, a switch at once
          if ((params[name] as PD.Any).type === 'number') ctx.edit('structure.update-unit-cell', args);
          else void ctx.viewer.run('structure.update-unit-cell', args);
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
