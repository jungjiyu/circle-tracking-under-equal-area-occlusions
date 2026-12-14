"""Independent NumPy/SciPy implementation used to produce the reported results."""
from pathlib import Path
import csv
import numpy as np
from scipy.io import loadmat
from scipy.ndimage import binary_erosion, binary_dilation
ROOT=Path(__file__).resolve().parent
METHODS=('centroid','predict','area_gate','arc','geometry_gate')
KERNEL=np.ones((3,3),bool)

def center_fit(points,radius):
    a=points.mean(axis=0)
    d=points-a
    coef=np.linalg.lstsq(np.column_stack([2*d,np.ones(len(d))]),(d*d).sum(axis=1),rcond=None)[0]
    center=a+coef[:2]
    for _ in range(8):
        ray=center-points
        length=np.maximum(np.linalg.norm(ray,axis=1),1e-10)
        J=ray/length[:,None]
        if np.linalg.cond(J)>1e6: return None,0.
        step=np.linalg.lstsq(J,radius-length,rcond=None)[0]
        center+=step
        if np.linalg.norm(step)<1e-7: break
    ray=center-points
    J=ray/np.maximum(np.linalg.norm(ray,axis=1)[:,None],1e-10)
    return center,np.linalg.eigvalsh(J.T@J/len(points))[0]

def measure(frame,radius=None):
    visible=frame==1
    y,x=np.nonzero(visible); centroid=np.array([x.mean()+1,y.mean()+1])
    edge=visible & ~binary_erosion(visible,KERNEL) & ~binary_dilation(frame==2,KERNEL)
    y,x=np.nonzero(edge); points=np.column_stack([x+1,y+1])
    if radius is None:radius=np.linalg.norm(points-centroid,axis=1).mean()
    fit,score=center_fit(points,radius) if len(points)>=4 else (None,0.)
    return centroid,fit,score,visible.sum(),radius

def track(frames):
    F=np.array([[1.,0,1,0],[0,1,0,1],[0,0,1,0],[0,0,0,1]])
    G=np.vstack((.5*np.eye(2),np.eye(2)))
    Q=.15**2*(G@G.T)
    H=np.eye(2,4); R=.7**2*np.eye(2)
    K=len(METHODS); T=frames.shape[2]
    out=np.empty((T,K,2));used=np.zeros((T,K),bool)
    for k in range(T):
        c,fit,score,n,rad=measure(frames[:,:,k],None if k==0 else radius)
        if k==0:
            n0=n; radius=rad
            state=np.tile(np.r_[c,[0.,0.]],(K,1))
            cov=np.tile(np.diag([.49,.49,4.,4.]),(K,1,1))
            out[k]=state[:,:2];used[k]=True
            continue
        # Area loss over 5% flags occlusion; masks/truth never control the filter.
        partial=n/n0<.95
        obs=[c,None if partial else c,(fit if partial else c) if n/n0>=.60 else None,
             fit if partial else c,(fit if score>=.14 else None) if partial else c]
        for m,z in enumerate(obs):
            s=F@state[m]; P=F@cov[m]@F.T+Q
            if z is not None:
                gain=np.linalg.solve(H@P@H.T+R,H@P).T
                s+=gain@(z-H@s)
                M=np.eye(4)-gain@H
                P=M@P@M.T+gain@R@gain.T
                used[k,m]=True
            state[m]=s; cov[m]=P;out[k,m]=s[:2]
    return out,used

def main():
    src=loadmat(ROOT/'data'/'inputs.mat')
    labels,truth=src['labels'],src['truth']
    result=ROOT/'results'
    with (result/'trial_results.csv').open('w',newline='') as summary,(result/'frame_results.csv').open('w',newline='') as detail:
        sw,dw=csv.writer(summary),csv.writer(detail)
        sw.writerow(['trial','fraction','shape','method','rmse_px','update_rate'])
        dw.writerow(['sequence','frame','method','true_x','true_y','estimate_x','estimate_y','updated'])
        for i in range(labels.shape[3]):
            trial=i//8; frac=src['fractions'].ravel()[(i%8)//2]
            shape=['side','strip'][i%2]
            out,used=track(labels[:,:,:,i])
            gt=truth[trial]; interval=src['occluded_frames'].ravel()-1
            for m,name in enumerate(METHODS):
                error=out[interval,m]-gt[interval]
                sw.writerow([trial+1,frac,shape,name,np.sqrt((error**2).sum(1).mean()),used[interval,m].mean()])
                for k,xy in enumerate(out[:,m]):
                    dw.writerow([i+1,k+1,name,*gt[k],*xy,int(used[k,m])])
if __name__=='__main__':main()
