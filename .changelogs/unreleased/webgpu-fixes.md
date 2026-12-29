## Graphics

- Fix geometry drawn torn for a frame on WebGPU while it changes (a trajectory playing, a representation updated): new
  vertices were drawn with the old triangles, and new instance transforms with the old instance count and data. All
  geometries were affected: meshes (cartoons, surfaces) by both, spheres, cylinders, lines and text by their instances
- Fix frames dropped on WebGPU with a canvas shared by several views (`setPreserveDrawingBuffer`): a frame could copy
  the canvas texture of the frame before
