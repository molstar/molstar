/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The whole form of a scene node an other row owns (viewer › Scene › Other rows, One row: the unit cell, a membrane,
// symmetry axes): its params read by `scene.read-node` as the node is now (committed ⊕ pending) and again at each of its
// versions; each edit a transaction through its kind's `update` (`models.scene.editParam`: a drag one gesture and one
// step). A chunk of its own, loaded at the first open.

import { State } from '@molstar/core/reactive';
import { ParamsForm } from '@molstar/ui/forms/params/params-form';
import { onCleanup } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { type ContentState, DefaultContentWords } from '@molstar/ui/components/content/content-state';
import { Pending } from '@molstar/ui/components/button/pending';
import { ViewContent } from '@molstar/ui/components/content/view-content';
import type { Ref, SceneNodeParams, StructResult } from '@molstar/struct-plugin';
import type { StructPanelContext } from '../../spec.js';
import type { EditRunOptions } from '../run-options.js';

export function NodeForm(props: { ctx: StructPanelContext; id: Ref }) {
  const { ctx, id } = props;
  const content = new State<ContentState<ParamsFormModel>>({ state: 'loading' });
  let form: ParamsFormModel | undefined;
  let disposed = false;
  let reads = 0;
  const node = ctx.plugin.models.scene.node(id);
  const retry = new Pending().action('read', { label: DefaultContentWords.retry, run: () => read() });
  const read = async () => {
    const seq = ++reads;
    const r = await (
      ctx.plugin.commands as unknown as {
        run(id: string, args: object): Promise<StructResult<SceneNodeParams | null>>;
      }
    ).run('scene.read-node', { node: id });
    if (disposed || seq !== reads) return;
    if (!r.ok) {
      if (!form) content.set({ state: 'failed', message: r.message, retry });
      return;
    }
    const data = r.value;
    const update = node.value?.update;
    if (!data || !update) {
      // a node without params, or whose kind has no command that edits them (an extension's `node` may be any)
      if (!form) content.set({ state: 'unavailable', why: 'It has no settings.' });
      return;
    }
    if (form) return form.load(data.params as never);
    form = new ParamsFormModel(data.definition, data.params as never, {
      transactions: {
        begin: (path) =>
          ctx.plugin.models.scene.editParam(id, path, update, () => ({
            run: (cmd: string, args: object, o: EditRunOptions) => ctx.viewer.run(cmd, args, o),
          })),
      },
    });
    content.set({ state: 'ready', value: form });
  };
  // the node as it is now, then each version of it (an undo, another view's edit)
  let version = -1;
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
    <div style="display: grid;" data-node-form={id}>
      <ViewContent state={content}>{(f) => <ParamsForm form={f.value} />}</ViewContent>
    </div>
  );
}
