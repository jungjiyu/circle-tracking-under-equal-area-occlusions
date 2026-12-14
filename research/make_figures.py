"""Read the saved data and trial results to regenerate the paper figures and table."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.io import loadmat
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
root=Path(__file__).resolve().parent
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.labelcolor':'#222222','lines.linewidth':1.7})
data=loadmat(root/'data/inputs.mat')
df=pd.read_csv(root/'results/trial_results.csv')
details=pd.read_csv(root/'results/frame_results.csv')
g=df.groupby(['fraction','shape','method'],sort=False)
g.agg(mean_rmse_px=('rmse_px','mean'),sd_between_trials=('rmse_px','std'),
      mean_update_rate=('update_rate','mean')).to_csv(root/'results/summary.csv')
def save(fig,name):
    fig.savefig(root/'figures'/name,dpi=400,bbox_inches='tight',pad_inches=.06)
    plt.close(fig)
def grid(ax):
    ax.grid(axis='y',alpha=.2)
    ax.set_axisbelow(True)

# At a fixed frame, change only the screen shape. Coordinates use MATLAB indexing.
k=33
fig,axes=plt.subplots(1,2,figsize=(4.0,2.1))
for idx,(ax,title) in enumerate(zip(axes,['One-sided','Centered strip'])):
    frame=data['labels'][:,:,k,2+idx]
    truth=data['truth'][0,k]
    y,x=np.nonzero(frame==1)
    ax.imshow(frame,cmap=ListedColormap(['#fbfbf8','#347c86','#cdd0d2']),vmin=0,vmax=2,
              extent=[.5,112.5,80.5,.5],interpolation='nearest')
    ax.scatter(*truth,s=58,marker='o',facecolor='none',edgecolor='black',linewidth=1.3)
    ax.scatter(x.mean()+1,y.mean()+1,s=42,marker='+',c='#a52218',linewidths=1.6)
    ax.set(xlim=(truth[0]-18,truth[0]+18),ylim=(truth[1]+18,truth[1]-18),title=title)
    ax.set_xticks([]);ax.set_yticks([])
fig.legend(handles=[Line2D([],[],marker='o',mfc='none',color='black',ls='none',label='True center'),
      Line2D([],[],marker='+',color='#a52218',ls='none',label='Visible centroid')],loc='lower center',ncol=2,frameon=False)
fig.subplots_adjust(bottom=.22,wspace=.10)
save(fig,'fig1_masks.png')

fig,ax=plt.subplots(figsize=(4.15,2.7))
for shape,color in [('side','#a53822'),('strip','#177888')]:
    for method,mark,ls in [('centroid','o','-'),('arc','x','--')]:
        subset=df[df['method'].eq(method)&df['shape'].eq(shape)].groupby('fraction').rmse_px
        avg=subset.mean()
        ax.plot(100*avg.index,avg.values,linestyle=ls,color=color,marker=mark,label=f'{shape.capitalize()} / {method}')
ax.set(xticks=[25,50,75,90],xlabel='Occluded area (%)',ylabel='Tracking RMSE (px)',ylim=(-.1,12.8))
ax.legend(frameon=False,fontsize=8,loc='upper left',ncol=1);grid(ax)
fig.tight_layout();save(fig,'fig2_rmse.png')

fig,ax=plt.subplots(figsize=(4.15,2.5))
sub=details[details.sequence.eq(7)]
colors={'centroid':'#b13d25','predict':'#555555','arc':'#087a76','geometry_gate':'#71559a'}
for method,ls in [('centroid','-'),('predict','--'),('geometry_gate','-.'),('arc','-')]:
    h=sub[sub.method.eq(method)]
    err=np.hypot(h.estimate_x-h.true_x,h.estimate_y-h.true_y)
    ax.plot(h.frame,err,color=colors[method],ls=ls,label=method.replace('_',' '))
ax.axvspan(20.5,48.5,color='#b4c7cc',alpha=.22)
ax.set(xlabel='Frame',ylabel='Position error (px)',xlim=(1,64))
ax.legend(frameon=False,ncol=2,fontsize=8);grid(ax);fig.tight_layout()
save(fig,'fig3_timeline.png')

# Side-by-side presentation of the exact 50% trial shown in the paper.
from PIL import Image, ImageDraw, ImageFont
def font(size):
    path=matplotlib.font_manager.findfont('DejaVu Sans')
    return ImageFont.truetype(path,size)
scale=3; panel=112*scale
palette=np.array([[246,247,245],[47,122,133],[200,203,207]],dtype=np.uint8)
frames=[]
for k in range(64):
    im=Image.new('RGB',(2*panel+24,80*scale+80),'white'); draw=ImageDraw.Draw(im)
    for j,name in enumerate(['One-sided','Centered strip']):
        offset=8+j*(panel+8)
        panel_im=Image.fromarray(palette[data['labels'][:,:,k,2+j]]).resize((panel,80*scale),Image.Resampling.NEAREST)
        im.paste(panel_im,(offset,31))
        draw.text((offset,6),name,font=font(17),fill='#151515')
        def marker(x,y,kind):
            x=offset+(x-.5)*scale; y=31+(y-.5)*scale
            if kind=='truth':draw.ellipse((x-8,y-8,x+8,y+8),outline='black',width=2)
            if kind=='centroid':
                draw.line((x-5,y,x+5,y),fill='#a22d1f',width=2)
                draw.line((x,y-5,x,y+5),fill='#a22d1f',width=2)
            if kind=='arc':draw.rectangle((x-3,y-3,x+3,y+3),outline='#0048ab',width=2)
        h=details[details.sequence.eq(3+j)&details.frame.eq(k+1)].set_index('method')
        marker(*data['truth'][0,k],'truth')
        for meth in ['centroid','arc']:marker(h.loc[meth,'estimate_x'],h.loc[meth,'estimate_y'],meth)
    draw.text((10,278),f'Frame {k+1:02d}   |   Occlusion {50 if 20<=k<48 else 0}%',font=font(15),fill='black')
    draw.text((10,297),'Circle: ground truth     Red cross: centroid KF     Blue square: arc-fit KF',font=font(14),fill='#252525')
    frames.append(im)
frames[0].save(root/'figures/trial_01_50pct.gif',save_all=True,append_images=frames[1:],duration=130,loop=0)
