## Graphics

- Fix a render item throwing on its uniforms when a define changes inside a frame (e.g. a component's `ignoreLight` set
  while the canvas redraws every frame): the program rebuilt for it is finalized before it draws (#2106)
