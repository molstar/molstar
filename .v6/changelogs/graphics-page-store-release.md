## Graphics

- Fix a leak of GPU buffers when a particle page store resets (a document opened after another, a target given
  another geometry): the object it drops is now disposed, so the sphere raster releases its buffers (four storage
  buffers an object were kept for the canvas's life).
- In debug mode the sphere raster reports an object it holds buffers for that no view draws and that was never
  disposed.
