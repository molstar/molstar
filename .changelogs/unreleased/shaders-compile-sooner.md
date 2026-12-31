## Graphics: shader compiling

- What a click likely turns on next is compiled while the canvas is at rest: illumination, the other projection, each
  effect, the other transparency modes. Two compiles at a time, none while anything is drawn.
  `Canvas3DAttribs.idlePrecompile`, on by default in browsers with `requestIdleCallback`, off in headless canvases
