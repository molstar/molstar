## Plugin composition: the canvas host

- `@molstar/plugin-headless`: the canvas host a plugin's `attachCanvas` takes, `CanvasHost` (`/canvas-host`, types
  only), and the headless renderer as one, `headlessCanvasHost` (`/headless-canvas-host`, Node), moved here from
  `@molstar/struct-plugin` so any viewer on the engine shares it. `@molstar/struct-plugin` re-exports the types from its
  root; its `engine/canvas-host` entry is gone.
