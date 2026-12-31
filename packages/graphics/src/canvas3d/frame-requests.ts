/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/**
 * The most frames in a row that only follow the one before (`FrameRequests.requestFollowUp`): one for the GPU's
 * occlusion test, two for the CPU's (`HiZPass.noteCulled`), and the last (`isLastFollowUp`)
 */
const MaxFollowUps = 4;

/** What the next tick of a canvas draws (`Canvas3D.tick`), asked for since its last: the scene, or an output alone */
export class FrameRequests {
  private scene = false;
  private output = false;
  private followUp = false;
  /** the frames of the scene drawn last that nothing else asked for */
  private followUps = 0;

  /** the scene: it changed, or somebody wants a frame of it */
  request() {
    this.scene = true;
  }

  /** the effects of the output phase (`EffectView.requestOutputFrame`): with the scene, where that is drawn */
  requestOutput() {
    this.output = true;
  }

  /**
   * The scene once more after a frame culled by what others than its own hid, which may miss what came into view. A
   * host that writes in each `frameStarted` has every frame such a one: `MaxFollowUps` in a row, the last whole by
   * itself (`isLastFollowUp`), or its canvas never came to rest
   */
  requestFollowUp() {
    if (!this.isLastFollowUp) this.followUp = true;
  }

  /** the frame of the scene drawn last (the one being drawn) is followed by none: to be culled by the view alone */
  get isLastFollowUp() {
    return this.followUps === MaxFollowUps;
  }

  get isPending() {
    return this.isScenePending || this.output;
  }

  get isScenePending() {
    return this.scene || this.followUp;
  }

  /** as a tick draws: whether the scene is drawn, `isChanged` where the tick found that itself */
  takeScene(isChanged: boolean) {
    const isAsked = isChanged || this.scene;
    const isDrawn = isAsked || this.followUp;
    if (isAsked) this.followUps = 0;
    else if (this.followUp) this.followUps += 1;
    this.scene = false;
    this.followUp = false;
    return isDrawn;
  }

  /** and whether an output was asked for */
  takeOutput() {
    const { output } = this;
    this.output = false;
    return output;
  }
}
