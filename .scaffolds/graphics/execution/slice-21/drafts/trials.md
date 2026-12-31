# The author's setup, tried

The viewer's production build in Chrome, 1,200 × 800, a 12 GB card; one run each, so differences under about 1 ms say
nothing. Gaussian surface, cartoon from 300 Å down to the camera, ball & stick from 100 Å, spheres at 0.7 for targets
without a trace. Milliseconds a frame; the distance is the camera's from the point looked at.

## Tolerances, off the store

| Pack, looked at from outside | Pixels | 150 Å | 350 Å | 700 Å | 2,000 Å | Whole | GPU MB, most |
|---|---|---|---|---|---|---|---|
| `MG_1184` | 8 | 5.0 | 3.1 | 3.4 | 6.1 | 2.8 | 859 |
| | 6 | 4.7 | 3.8 | 3.5 | 6.1 | 2.9 | 860 |
| | 4 | 6.7 | 5.1 | 4.2 | 6.4 | 2.7 | 947 |
| | 2 | 11.7 | 8.6 | 8.0 | 7.6 | 2.8 | 1,015 |
| `isg_mature` | 8 | 3.0 | 2.8 | 2.9 | 2.9 | 1.5 | 392 |
| | 6 | 3.9 | 3.2 | 4.0 | 3.0 | 1.5 | 497 |
| | 4 | 5.4 | 4.1 | 3.7 | 3.3 | 1.5 | 522 |
| | 2 | 11.1 | 9.8 | 8.3 | 6.4 | 1.5 | 673 |
| `yeast_slab` | 8 | 3.9 | 4.5 | 4.0 | 4.3 | 10.9 | 1,303 |
| | 4 | 4.8 | 4.6 | 4.6 | 4.7 | 10.9 | 1,438 |
| | 2 | 7.4 | 7.2 | 7.1 | 7.0 | 10.9 | 1,615 |
| `yeast_cell` | 8 | | 12.4 | 12.0 | 12.3 | 17.3 | 2,919 |
| | 4 | | 13.6 | 13.0 | 13.0 | 17.3 | 3,089 |
| | 2 | | 18.1 | 16.6 | 15.8 | 17.1 | 3,282 |

| `isg_mature` from within | 60 Å | 400 Å | 1,000 Å |
|---|---|---|---|
| 8 | 10.5 | 9.9 | 17.6 |
| 4 | 16.1 | 21.8 | 21.9 |
| 2 | 25.3 | 31.2 | 37.4 |

## On the store

| Pack | Pixels | 150 Å | 700 Å | Whole | GPU MB, most |
|---|---|---|---|---|---|
| `yeast_cell` | 8 | 9.2 | 7.5 | 15.5 | 3,728 |
| | 4 | 10.2 | 8.5 | 15.5 | 3,796 |
| `MG_1184` | 8 | 4.2 | 4.0 | | 1,035 |
| | 4 | 6.7 | 4.4 | | 1,114 |

## What the pictures showed

- **Tolerance**: at 700 Å a protein's surface is faceted at 8, rounded at 4, with small detail at 2. At 350 Å 4 and 2
  are nearly the same picture.
- **Lipids**: spheres at 0.7 keep the membrane closed. Ball & stick from 300 Å (proteins with sticks from there too, by
  how it was tried) leaves it see-through from 180 Å, and takes 0.5 to 1.5 ms more.
- **Gaps**: a few pixels of the background through dense layers up close, the occlusion test's (`occluderOpticalDepth`
  5). Pixels of `MG_1184` that differ from a frame without that test at 60, 130 and 320 Å: 205, 43, 46 at 5; 15, 0, 1
  at 8; none at 12 and 20. Milliseconds at 5 and 12: 7.7 and 8.3, 7.2 and 7.8, 6.0 and 6.0.
- **Dots of the hand-over at 300 Å**: gone at rest with temporal multi-sampling; a shorter hand-over (0.2 of the
  distance for 0.4) changes little.
