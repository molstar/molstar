## Graphics

- Fix surfaces of several chains drawn with large false triangles on WebGPU on Apple GPUs (molecular and Gaussian
  surfaces and their wireframes; seen on macOS 26): surfaces made together were given the same vertex pages, as were
  those made after them
