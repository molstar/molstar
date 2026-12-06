# Mol\* canvas with a host

Two pages around a Mol\* canvas (a plugin without a UI, 1CBS from the PDB) for code that draws next to Mol\* or into its
frames: the v6 docs' [Driving the canvas](../../apps/docs/src/content/docs/v6/graphics/host-sync.md) and
[Composition with a host renderer](../../apps/docs/src/content/docs/v6/graphics/composition.md) pages.

```sh
pnpm -C examples/canvas-host dev        # http://localhost:5173, from the workspace sources
pnpm -C examples/canvas-host build      # vite build → build/
pnpm -C examples/canvas-host typecheck
```

- **Labels** (`index.html`, [`src/labels.ts`](src/labels.ts)): HTML labels on every tenth residue, kept on their atoms
  by `Canvas3D.frameDrawn` (each frame's own view, without the samples' jitter) and dimmed where the molecule is in
  front of them by `Canvas3D.queryDepth`: one query at a time, for the newest frame.
- **Composition** (`composition.html`, [`src/composition.ts`](src/composition.ts),
  [`src/plane-host.ts`](src/plane-host.ts)): a plane under the molecule drawn by a host that knows WebGL or WebGPU and
  nothing of Mol\*, through `createCanvas3DComposition` at the `'afterOpaque'` layer point: in the scene's colour and
  opaque depth, so the plane and the molecule hide each other, and SSAO, outlines, fog and antialiasing go over both. On
  WebGPU a uniform buffer a draw: the layer is called once a sample on one encoder.

It is a Vite app: `"molstar": { "builder": "vite" }` keeps it out of `pnpm build:apps`, and `pnpm dev` or
`pnpm dev:examples` start its own dev server beside theirs (its path on theirs redirects there). Its workspace packages
resolve to their sources with the `molstar-src` export condition.
