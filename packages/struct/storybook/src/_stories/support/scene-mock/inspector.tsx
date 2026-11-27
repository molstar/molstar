/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What is left of the retired Scene mock: the one view frame the State tree mock still draws in; it goes with that
// mock. The built view is `Viewer/Scene`.

import type { Child } from '@molstar/ui/dom';
import { domView } from '@molstar/ui/dom';
import { ShellModel, type ShellViewDef } from '@molstar/ui/shell/shell-model';
import { ViewFrame } from '@molstar/ui/shell/view-frame';

/** One view frame in its own shell: the inspector's header (the node's title, its kind muted, the eye) and body. */
export function Frame(props: {
  title: string;
  kind?: string;
  actions?: () => Child;
  view: () => Child;
  /** The view fills its body and scrolls its own parts (the tree; a tree over an inspector). */
  fill?: boolean;
  /** `none`: a frame inside a fill view that the outer header already names. */
  head?: 'header' | 'none';
  /** The docked view's ✕ (shell §3.1: every view has one); a frame nested in it has none. */
  closable?: boolean;
}) {
  const shell = new ShellModel();
  const id = `scene-frame-${props.title}-${props.head ?? 'header'}`;
  const def: ShellViewDef = {
    id,
    title: props.title,
    kind: props.kind,
    icon: 'layers',
    actions: props.actions ? domView(props.actions) : undefined,
    fill: props.fill,
    render: domView(props.view),
  };
  shell.registerViews([def]);
  return (
    <ViewFrame
      shell={shell}
      ref={id}
      def={def}
      placement="docked"
      head={props.head}
      onClose={props.closable ? () => {} : undefined}
    />
  );
}
