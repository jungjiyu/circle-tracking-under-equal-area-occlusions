"""Create paired 3-label image sequences; run only to regenerate data/inputs.mat."""
from pathlib import Path
import numpy as np
from scipy.io import savemat

ROOT = Path(__file__).resolve().parent
FRACTIONS = np.array([.25, .50, .75, .90])
TRIALS, FRAMES, HEIGHT, WIDTH, RADIUS = 16, 64, 80, 112, 14
Y, X = np.mgrid[1:HEIGHT+1, 1:WIDTH+1]

def render(cx, cy, direction, fraction, central):
    disk = (X-cx)**2 + (Y-cy)**2 <= RADIUS**2
    labels = disk.astype(np.uint8)
    if fraction:
        projection = (X-cx)*np.cos(direction) + (Y-cy)*np.sin(direction)
        order = abs(projection) if central else projection
        count = int(np.floor(disk.sum()*fraction + .5))
        threshold = np.partition(order[disk], count-1)[count-1]
        labels[order <= threshold] = 2
    return labels

def main():
    truth = np.empty((TRIALS,FRAMES,2))
    shapes = []
    for trial in range(TRIALS):
        rng = np.random.default_rng(20261130 + trial)
        t = np.arange(FRAMES)
        phase = rng.uniform(-.45,.45)
        truth[trial] = np.column_stack((19 + 1.12*t,
            40 + 10*np.sin(t/11+phase) + 0.075*np.maximum(t-32,0)))
        observed = truth[trial] + rng.normal(0,.70,(FRAMES,2))
        direction = rng.uniform(0,2*np.pi)
        for frac in FRACTIONS:
            for central in [False,True]:
                frames = [render(*point,direction,frac if 20 <= k < 48 else 0,central)
                          for k,point in enumerate(observed)]
                shapes.append(np.stack(frames,axis=2))
    # MATLAB axis order: row, column, frame, sequence.
    target=ROOT/'data'/'inputs.mat'
    savemat(target,dict(labels=np.stack(shapes,axis=3),truth=truth,
            fractions=FRACTIONS,occluded_frames=np.arange(21,49)),do_compression=True)
    print(target)
if __name__ == '__main__':
    main()
