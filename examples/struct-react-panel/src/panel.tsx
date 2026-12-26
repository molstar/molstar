/** @jsxImportSource react */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { useEffect, useRef, useState } from 'react';
import type { StructPlugin } from '@molstar/struct-plugin';
import { createStructCanvas } from '@molstar/struct-viewer/canvas';
import { useReactive } from '@molstar/ui/react';

/** The canvas, and the panel beside it once there is a plugin to drive. */
export function StructureWithPanel({ file }: { file: string }) {
  const view = useRef<HTMLDivElement>(null);
  const [plugin, setPlugin] = useState<StructPlugin>();
  useEffect(() => {
    let gone = false;
    const canvas = createStructCanvas(view.current!, { loads: [{ kind: 'url', url: file }] });
    void canvas.then((c) => gone || setPlugin(c.plugin));
    return () => {
      gone = true;
      setPlugin(undefined);
      void canvas.then((c) => c.dispose());
    };
  }, [file]);
  return (
    <>
      <div className="view" ref={view} />
      <aside>{plugin && <Panel plugin={plugin} />}</aside>
    </>
  );
}

function Panel({ plugin }: { plugin: StructPlugin }) {
  const structures = useReactive(plugin.models.scene.roots);
  return (
    <>
      <button onClick={() => plugin.commands.run('camera.reset')}>Reset the camera</button>
      {structures.map((s) => (
        <Components key={s.id} plugin={plugin} structure={s.id} />
      ))}
    </>
  );
}

function Components({ plugin, structure }: { plugin: StructPlugin; structure: string }) {
  const components = useReactive(plugin.models.scene.children(structure));
  return components.map(({ id, label, visible }) => (
    <label key={id}>
      <input
        type="checkbox"
        checked={visible}
        onChange={() => plugin.commands.run('scene.set-visibility', { node: id, visible: !visible })}
      />
      {label}
    </label>
  ));
}
