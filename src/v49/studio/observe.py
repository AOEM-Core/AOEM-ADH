"""CPU landmark inference on independent local reference crops. Outputs image coordinates."""
from pathlib import Path
import sys
import numpy as np
from PIL import Image
from gnm.prediction.predictors import landmarks
from gnm.prediction.predictors.detectors import iterative_detector

def run(weights, refs, out):
    model=landmarks.LandmarkModel.from_custom_dir(weights)
    detector=iterative_detector.IterativeDetector(model=model)
    for key in ('01_01','01_02'):
        source=next(refs.glob('*/'+key+'*.png'))
        rgb=np.array(Image.open(source).convert('RGB'))
        # Exclude the body from the detector window; keep pixel (0,0) fixed.
        for height in (300,330,360):
            arr=rgb[:height]
            boxes=detector.predict_from_image(arr)
            if len(boxes)!=1:
                print(key,height,'ambiguous detections',len(boxes))
                continue
            pred=model.predict_from_image(arr,roi=model.roi_from_box(boxes[0]))
            uv=pred.image_coordinates[0]
            sigma=pred.image_sigmas[0]
            assert uv.shape==(729,2) and np.isfinite(uv).all()
            print(key,height,uv[0],np.median(sigma))
            np.savez(out/f'{key}_{height}.glr.npz',uv=uv,sigma=sigma)
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
