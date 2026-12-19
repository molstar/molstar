# Plan: Video export speed (the settings and what they cost)

## Status

Steps 1 to 5 done (no regression; the sweep; level 2 by default; hardware encoding where available; overlapping not
taken), 6 (the time left while exporting, the settings' costs) and 7 (docs) done; WebGPU's one-sample render profiled
(the benchmark's own wait, below); 5b (NV12 on the GPU for WebGL) and 5c (WebGL's frame from its canvas, no read) deferred.

WebGPU's "4 ms one-sample render" profiled: not the render. The scene at 1080p takes about 0.3 ms of GPU on both
backends (`passes/video-scene`, `--gpu-timing`) and 0.3 ms of the CPU to submit; the benchmark's `waitForGpu` after
the samples (to count their GPU time there) waits about 3.3 ms on WebGPU (`onSubmittedWorkDone`'s latency above the
work) against 1 on WebGL2: its own cost, not the export's, which waits for nothing there. The `samples` stage now apart
from its `wait`; `noWait` measures the export's pace (`video-sweep/level-{0,2,4}-no-wait`), twice, ms a 1080p frame
WebGL2 / WebGPU: level 0 11.6, 12.2 / 6.9, 7.2; level 2 12.5, 13.6 / 7.4, 7.6; level 4 17.1, 18.1 / 10.9, 11.8 (the
docs' table these). Without the wait WebGPU's time is the encoder's (about 4.5 ms waited on the queue: the hardware
encoder's pace) and the muxing (1.7): its render is not where the time goes. Follows [modular-passes.md](modular-passes.md) steps 1, 5 and 9 (no CPU division, the sample level a video
option, WebGPU frames from a canvas on the device, no readback): the path is done; this plan picks the settings by what
they cost and what they show, and looks at what is left per frame.

## Today

`video/*` (`tests/src/benchmark/video.ts`: 7qpd as cartoon and ball-and-stick, default postprocessing, 1920x1080, 30
frames, mp4/avc at the defaults, RTX 4070 Ti), ms a frame, WebGL2 / WebGPU (canvas: `getVideoFrame`, no readback):

| Case                     | Frame        | Samples     | Read        | Encode      | Finalize    |
| ------------------------ | ------------ | ----------- | ----------- | ----------- | ----------- |
| level 4 (the default)    | 23.5 / 17.7  | 9.9 / 12.5  | 2.8 / 0.25  | 8.7 / 3.4   | 1.5 / 1.3   |
| level 2                  | 17.6 / 13.4  | 3.8 / 6.8   | 2.7 / 0.26  | 9.1 / 4.7   | 1.7 / 1.4   |
| samples off (read back)  | 17.4 / 16.4  | 1.9 / 4.2   | 3.0 / 5.5   | 9.9 / 5.1   | 1.8 / 1.3   |
| level 4, no encoding     | 12.4 / 15.5  | 9.3 / 9.5   | 2.9 / 5.6   | -           | -           |
| level 4, SSAO reused     | 23.0 / 21.3  | 9.5 / 10.8  | 2.8 / 5.5   | 9.0 / 3.3   | 1.6 / 1.4   |

(The WebGPU rows other than level 4 and level 2 read back; `-canvas` cases are the export's path where it can.)

- The samples are the largest part at the default level (16 a frame): level 2 halves the frame's render.
- Encoding costs WebGL2 about 9 ms and WebGPU 3 to 5: on WebGL the `VideoFrame` is made from bytes read back (the
  encoder uploads them again); on WebGPU from a canvas on the device.
- WebGL2's level 4 frame was 18.1 ms when modular-passes step 1 was measured, 23.5 now (the samples 7.9 → 9.9, the
  encode about the same): noise or a regression since, unknown.
- The encoder: Mediabunny over WebCodecs, `latencyMode: 'quality'` fixed, `hardwareAcceleration` a setting
  (no preference by default: `prefer-hardware` was 3.5 ms faster on Windows in step 1, without a software fallback),
  the quality a preset (`high` by default) or a bitrate, `keyFrameInterval` a setting. The first frame decoded is off by
  about 3 levels on average at `high`.
- Encoding overlaps the next frame already (`addFrame` resolves when queued); rendering the next frame while the last
  encodes gained nothing in step 1 (the encoder's work held the GPU process), measured on WebGL's read-back path and
  WebGPU's before the canvas.

## Steps

1. The WebGL2 difference: the level 4 case at the commit that measured 18.1 ms and now, the same machine and runs;
   bisected where it is real (the samples' 2 ms: the effect chain's changes since, SSAO, the products). Done: no
   regression. `ed93c2ce3` (the 18.1 ms) and now, alternated: 22.0, 21.9, 21.9 against 22.3, 21.6 ms (the samples
   8.8 against 7.9 to 9.2, the encode 9.0 against 8.2 to 8.8); the 18.1 was the machine's state then. The table's
   23.5 was under the load of other runs: alone 20.3 to 22.3 ms.
2. A settings sweep in the benchmark (cases of their own, opt in, not in `video/*`'s default run): the sample level 0
   to 4; the encoder's `latencyMode` (`quality`, `realtime`), `hardwareAcceleration` (no preference, prefer
   hardware), the quality presets, the codecs the browser encodes (avc, hevc, vp9, av1); each: ms a frame by stage,
   the file's size, and the decoded frames against the encoded ones (PSNR over the 30 frames, not the first alone).
   Done: `video-sweep/*` (on demand), every fifth frame decoded (PSNR over the RGB of 6 frames; the 4:2:0 chroma's loss
   on coloured edges in it, so for comparing settings, not as an absolute); the encoder's `latencyMode` a setting
   (`quality` by default, as before). ms a frame WebGL2 / WebGPU (read back / canvas), the encode stage, PSNR, size:

   | Setting                 | Frame       | Encode     | PSNR dB | MB   |
   | ----------------------- | ----------- | ---------- | ------- | ---- |
   | level 0 (samples off)   | 15.5 / 11.1 | 8.9 / 4.7  | 28.8    | 0.76 |
   | level 1                 | 15.6 / 12.0 | 8.2 / 4.8  | 29.2    | 0.76 |
   | level 2                 | 16.7 / 12.3 | 8.5 / 4.2  | 30.0    | 0.77 |
   | level 3                 | 17.9 / 13.5 | 7.6 / 4.5  | 30.3    | 0.75 |
   | level 4 (the default)   | 21.1 / 17.8 | 7.2 / 3.1  | 30.4    | 0.74 |
   | `realtime`              | 20.4 / 16.4 | 7.3 / 3.2  | 30.4    | 0.74 |
   | `prefer-hardware`       | 18.0 / 13.0 | 6.1 / 0.9  | 30.4    | 0.74 |
   | `prefer-software`       | 19.5 / 17.4 | 5.8 / 5.6  | 29.6    | 0.76 |
   | quality `low`           | 21.1 / 16.1 | 7.4 / 3.1  | 26.7    | 0.22 |
   | quality `medium`        | 22.1 / 15.9 | 7.4 / 3.2  | 28.7    | 0.41 |
   | quality `very-high`     | 21.1 / 16.5 | 7.7 / 3.1  | 31.1    | 1.04 |
   | mp4 / hevc (`high`)     | 18.1 / 14.5 | 5.4 / 0.1  | 29.2    | 0.46 |
   | webm / vp9 (`high`)     | 15.7 / 13.3 | 1.8 / 0.9  | 29.2    | 0.40 |
   | mp4 / av1 (`high`)      | 17.4 / 13.5 | 4.4 / 0.1  | 27.5    | 0.30 |

   - The sample level is the render's cost alone (the PSNR's rise with it the codec's, on smoother frames; the
     image's quality is step 3's): level 4 to 2 saves about 4.5 ms on both backends, to 3 about 3.5.
   - `realtime`: no difference for avc here (the same bytes; the frame within noise): not worth a default.
   - `prefer-hardware`: the same bytes as no preference (the same encoder), the encode waited on 2 to 3 ms less on
     both backends; checked by alternating runs (21.9, 21.7 against 19.6, 17.5 ms on WebGL2; 16.2, 16.9 against 14.1,
     12.7 on WebGPU). The automatic choice reaches the same encoder slower.
   - The quality presets change size and PSNR, not the time.
   - hevc, vp9 and av1 encode in hardware here (the encode stage near nothing on WebGPU), smaller at their `high`
     with a lower PSNR (each preset's bitrate the codec's): no equal-quality comparison; avc stays the default for
     compatibility.
   - On WebGL the encode is longer for every codec (the frame made from bytes read back, uploaded again), most for
     avc (7 to 9 ms against vp9's 1.8).
3. The sample level by eye: frames of a moving camera (the rotation the benchmark uses) at levels 1 to 4 against level
   5, still and in motion (a video's frames are seen for 1/fps: aliasing crawls, a static edge less so), the default
   for video chosen there (level 2 or 3 likely), not the screenshot's; DOF and CAS once a frame already (step 5).
   Judged on stills: 7qpd as cartoon and ball-and-stick (thin sticks: the hardest edges), 1080p, the default
   postprocessing (SSAO, SMAA per sample), crops at 2x. Level 1 (2 samples) steps visibly on the sticks; from level 2
   (4) the edges are smooth; levels 3 to 5 alike. The PSNR against level 5 (25.9, 33.6, 35.2, 33.7 dB for 1 to 4) is
   not monotonic: SSAO's noise differs by the sample pattern, it measures that more than the edges. Motion (crawling
   edges) not judged here: by exporting a clip at each level in the app. Decided: level 2 (4 samples) by default for
   video (`DefaultVideoSampleLevel`): the video controls' "Antialiasing samples" and Prism's export, no longer the
   screenshot's level (4 with float targets).
4. The encoder's defaults by step 2: `realtime` where its PSNR is close (a faster encode at the same bitrate), the
   hardware preference where it falls back cleanly (a failed hardware configure retried without it), the default
   codec where avc is not the fastest at its quality. Done for the hardware: `hardwareAcceleration` `'auto'`
   ("Automatic", the default; the old automatic `no-preference` now "No preference"), resolved where the encoding is
   made (`resolveEncodingConfig`: `create`, `validate`, the codecs' discovery): `prefer-hardware` where the encoder
   supports it for the codec at the size and rate, else no preference (a device without one keeps the codec). Test: a
   unit test of both (an encoder refusing hardware). Measured (level 4, mp4/avc `high`): WebGL2 21 to 22 → 17.6 ms a
   frame (the encode 7 to 9 → 5.4), WebGPU's canvas path 16.5 to 17.8 → 14.0 (the encode 3 → 0.1), the file the
   same size. Not taken: `realtime` (no difference for avc), another default codec (avc for compatibility).
5. Overlap again: rendering frame i + 1 while frame i encodes (the queue bounded at 2: memory), measured on WebGL
   (its encode 9 ms, the main thread waiting) and WebGPU's canvas path, taken where it gains. Done, not taken: the
   benchmark's `overlap` (`video-sweep/overlap`, `-level-2`: the last frame's add awaited after the next frame
   rendered), alternated with the same without, ms a frame WebGL2 / WebGPU: level 4 17.6, 18.4 / 13.4, 14.6 against
   18.3, 18.1 / 12.9, 13.1; level 2 13.0, 14.1 / 8.9, 9.1 against 13.4, 13.5 / 9.1, 9.1. No gain: with hardware
   encoding WebGPU waits on nothing (0.1 ms), and WebGL's 5 to 6 ms is not a wait but the add's own work on the main
   thread (the `VideoFrame` made from 8 MB of RGBA bytes), the same overlapped. With the defaults now (level 2,
   hardware) a 1080p frame is about 13.5 ms on WebGL2 and 9 on WebGPU (23.5 and 17.7 at the start). At 4K too (the
   benchmark's `videoSize`, `video-sweep/4k-level-{2,4}{,-overlap}`, the export's pace): ms a 3840x2160 frame WebGL2 /
   WebGPU, level 2 27.0 / 14.0 against 26.3 / 12.1 overlapped, the WebGPU pair alternated twice more 13.0, 12.7
   against 13.1, 12.7: noise; level 4 41.0 / 23.9 against 41.2 / 23.8. Not taken at any size measured. At 4K WebGL2's
   read (with the GPU's work in it) is 15.5 ms at level 2 and 28.4 at level 4, more of the frame than at 1080p: 5b
   would gain more there. At 8K (`video-sweep/8k-{codec}{,-overlap}`, level 2, 7680x4320), ms a frame WebGL2 /
   WebGPU: H.265 103 / 73.3 against 104 / 74.1 overlapped, VP9 103 / 91.8 against 105 / 95.4; H.264 has no encoder
   at that size and AV1 fails with an encoding error on both backends. WebGL2's read is about 59 ms of the frame,
   WebGPU's H.265 encode about 50, and the muxing at the end about 20 ms a frame on both.
5b. WebGL's frame made smaller (deferred: a candidate, not planned in detail): the frame converted to NV12 on the GPU
   before it is read (1.5 bytes a pixel read and handed over against 4; the encoder's own RGB conversion skipped where
   it takes NV12), the `VideoFrame` made as `NV12` with its colour space said (BT.709, limited range: the matrix must be the
   encoder's, or colours shift: checked by the decoded frames against the RGBA ones). Measured first by the add's time
   for an NV12 frame of the same size.
5c. WebGL's frame handed to the encoder without a read (deferred: a candidate, not planned in detail): as WebGPU's
   (`createCanvasOutput`), but a WebGL context has one canvas and shares no textures with another, so the frame is
   drawn into the live canvas's drawing buffer (its pixel size the video's for the export, its CSS size kept, under
   the export's overlay; `visibleRect` where the canvas is larger) and `new VideoFrame(canvas)` made in the same task,
   before it is presented; the size restored after, a context loss handled. Whether the browser keeps the frame on the
   GPU is its own (Chrome's accelerated canvas likely; others may read back inside): measured first by a prototype
   against `video/*` on WebGL2 at 1080p, 4K and 8K. The read it would remove: about 2.5 ms of a 1080p frame, 15.5 at
   4K, 59 at 8K.
6. The UI: the video controls' defaults as chosen (the sample level, the encoder's), each setting's description saying
   what it costs (e.g. "4: 16 samples a frame, about twice the render of 2"); an estimate of the export's time from
   the first frames shown while it runs. Done: the progress message tells the time left at the pace so far
   (`renderingMessage`: after 5 frames and half a second, "about 12 s left", minutes past 60 s), in the classic
   controls' and Prism's task overlay alike (both through the task's progress); the settings' help says their cost
   (antialiasing samples and illumination iterations: each step about doubles the render; the frame rate: more frames
   to render and encode; the encoder's quality: the file's size; hardware: the speed). Test: unit (the message).
7. Docs: the video export's page (the settings and their cost), the changelog; this plan's results recorded here.
   Done: `v6/graphics/video-export` (the settings and their costs, the fastest settings, the measured frame times, the
   call), in the sidebar after screen effects. The fastest at the live view's quality (`video-sweep/live-*`): the
   live view draws one sample a frame while it moves (temporal multi-sampling adds samples when still, level 2: the
   video's default matches it settled); one sample (level 0) with hardware encoding 11.6 to 11.9 ms a 1080p frame on
   WebGL2 and 7.8 on WebGPU (avc and av1 alike; vp9 slower on WebGPU, 11.4), against 13.4 and 8.7 at level 2. Left
   per frame: WebGL2's frame made from bytes (about 6 ms) and the read (2.5): 5b; WebGPU's one-sample render 4 ms
   against WebGL2's 1.6 on the same scene (to profile); the hardware encoder's pace (about 2 ms waited on WebGPU); the
   file's muxing (about 1 ms a frame).

## Decisions open

- The default sample level for video (2 or 3), by step 3's images.
- `realtime` latency by default, by step 2's PSNR and sizes.
- Whether the export may pick hardware encoding itself (with a fallback) or leaves it a setting.
