## Graphics: blob surface clustering

- Spherical-harmonics blob surfaces on WebGPU past degree 6 where the device's workgroup memory holds the fit's normal
  equations (`getBlobShMaxDegree`: degree 8 in 32 KiB, 10 in 48 KiB; 6 in the 16 KiB every device has), with kernels
  compiled for the degree; a higher degree stays on the CPU, its fallback reason naming the device's largest
