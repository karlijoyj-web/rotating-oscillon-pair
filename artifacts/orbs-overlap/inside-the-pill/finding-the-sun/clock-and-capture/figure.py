"""Draw the speed scan, clock shifts, initial-data comparison and standing oval."""
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import PowerNorm
from matplotlib.patches import Circle
import numpy as np

HERE=Path(__file__).resolve().parent
COLORS={'f':'#754597','h':'#087c78','x':'#af5828','z':'#395d91'}
LABELS={'f':'2/15','h':'0.10','x':'0.08','z':'1/15'}
SPEEDS=['slower','lower-quarter','midpoint','upper-quarter','baseline','fast']


def style(ax,title,xlabel,ylabel):
    ax.set_title(title,loc='left',fontsize=15,pad=10,fontweight='bold')
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.spines[['top','right']].set_visible(False)
    ax.grid(axis='y',alpha=.17)
    ax.set_axisbelow(True)


def draw():
    scores=json.loads((HERE/'scores.json').read_text())
    cases=scores['launches']
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.labelcolor':'#33343c',
                         'xtick.color':'#33343c','ytick.color':'#33343c'})
    fig,axes=plt.subplots(2,2,figsize=(12,8.7))
    fig.subplots_adjust(left=.085,right=.98,top=.86,bottom=.095,wspace=.28,hspace=.57)
    fig.text(.055,.958,'Testing the space between two captures',fontsize=26,fontfamily='DejaVu Serif')
    fig.text(.057,.916,'Five fixed speeds followed to shared times, with separate checks of the incoming phase, mesh and seed.',fontsize=12)
    ax=axes[0,0]
    for grid,shift in [('f',-.0014),('h',.0014)]:
        for label in SPEEDS:
            entry=cases[grid][label]
            offset=100*(entry['input_speed']/.123-1)
            t=max(map(int,entry['horizons']))
            row=entry['horizons'][str(t)]
            tt=t if row['survived'] else row['half_energy_time']
            ax.scatter(offset+shift,tt,marker='^' if row['survived'] else 'x',s=55,
                       color=COLORS[grid],zorder=3)
    ax.set_yscale('log')
    ax.set_yticks([1000,2400,5000,10000,20000],['1k','2.4k','5k','10k','20k'])
    ax.set_ylim(580,34000)
    ax.set_xticks([-.10,-.075,-.05,-.025,0,.10],['−.10','−.075','−.05','−.025','0','+.10'])
    ax.legend(handles=[Line2D([],[],color=COLORS[g],lw=3,label='Δx = '+LABELS[g]) for g in ('f','h')],loc='lower left',frameon=False)
    style(ax,'A   How long did the core stay?','Launch speed relative to baseline (%)','Time since launch')
    ax.text(.015,.62,'▲ still localized at endpoint     × first below 50% after entry',transform=ax.transAxes,fontsize=9)
    ax=axes[0,1]
    for grid in ('f','h'):
        for label,ls in [('fast','-'),('fast-corrected','--')]:
            with np.load(HERE/'records'/f'{grid}-{label}-2400.npz') as z:
                t,e=z['rows'][:,:2].T
                marker='o' if label=='fast-corrected' else None
                ax.plot(t,100*e/z['launch'][0],ls,color=COLORS[grid],lw=1.5,marker=marker,
                        markevery=(10,20),markerfacecolor='white',markersize=3.5)
    ax.legend(handles=[Line2D([],[],color='#414149',label='Launch phase 0°'),
                       Line2D([],[],ls='--',color='#414149',marker='o',mfc='white',ms=4,label='Both clocks +15.6°')],
              frameon=False,loc='center right')
    ax.set_ylim(-4,106)
    style(ax,'B   At 0.1% above baseline','Time since launch','Launch energy inside r = 16 (%)')
    ax=axes[1,0]
    for label,marker,face in [('baseline','o','full'),('smooth-baseline','s','none'),('flat-baseline','+','full')]:
        samples=[]
        for index,g in enumerate(('c','f','h','x','z','0.05')):
            if label in cases[g]:
                offset={'baseline':-.12,'smooth-baseline':0,'flat-baseline':.12}[label]
                samples.append((index+offset,100*cases[g][label]['horizons']['2400']['energy_fraction']))
        if samples:
            xx,yy=np.array(samples).T
            ax.plot(xx,yy,marker=marker,fillstyle=face,markersize=9,lw=0,
                    color={'baseline':'#af5828','smooth-baseline':'#087c78','flat-baseline':'#454455'}[label],
                    label={'baseline':'Original seed','smooth-baseline':'Even quadratic centre','flat-baseline':'Constant centre'}[label])
    ax.set_xticks(range(6),['0.20','2/15','0.10','0.08','1/15','0.05'])
    ax.set_xlim(-.4,5.4)
    ax.set_ylim(-5,106)
    ax.legend(frameon=False,loc='center left',fontsize=9)
    style(ax,'C   What filling the seed centre changes','Grid spacing (finer to the right)','Core energy at 2,400 (%)')
    ax=axes[1,1]
    for g in ('f','h'):
        v=scores['ovals'][g]
        y=[v[k]['carrier_averaged_switch_interval'] for k in ('quarter','half','full')]
        ax.plot([.25,.5,1],y,'o-',lw=1.3,color=COLORS[g],label='Δx = '+LABELS[g])
    ax.set_xticks([.25,.5,1],['Quarter','Half','Full'])
    ax.legend(frameon=False,loc='upper left')
    style(ax,'D   How fast does the oval switch axes?','Initial standing deformation','Median switch interval')
    fig.savefig(HERE/'capture-controls.png',dpi=155,facecolor='white',
                metadata={'Software':'Matplotlib'})
    plt.close(fig)


def draw_seed_comparison():
    times=(400,900,1250)
    rows=[]
    for label in ('baseline','smooth-baseline'):
        with np.load(HERE/'records'/f'x-{label}-2400.npz') as data:
            indices=np.searchsorted(data['map_t'],times)
            np.testing.assert_array_equal(data['map_t'][indices],times)
            maps=100*(data['maps'][indices].astype(float)/65535)**2
            rows.append((maps,100*data['rows'][-1,1]/data['launch'][0]))
            cell=float(data['map_dx'])
    ny,nx=rows[0][0].shape[1:]
    extent=(-nx*cell/2,nx*cell/2,-ny*cell/2,ny*cell/2)
    vmax=max(maps.max() for maps,_ in rows)
    norm=PowerNorm(.5,vmin=0,vmax=vmax)
    fig,axes=plt.subplots(2,3,figsize=(11,7.6))
    fig.subplots_adjust(left=.16,right=.875,bottom=.13,top=.82,wspace=.055,hspace=.06)
    fig.text(.045,.947,'The same launch with four seed cells restored',fontsize=23,fontfamily='DejaVu Serif')
    fig.text(.047,.897,'Two full-plane runs at speed 0.123 and grid spacing 0.08. The dashed circle has radius 16.',fontsize=11)
    for col,t in enumerate(times):
        axes[0,col].set_title(f't = {t:,}',fontsize=13,pad=8)
    for row,(maps,end_fraction) in enumerate(rows):
        for ax,field in zip(axes[row],maps):
            im=ax.imshow(field,origin='lower',extent=extent,cmap='magma',norm=norm,interpolation='nearest')
            ax.add_patch(Circle((0,0),16,fill=False,edgecolor='#b9c4d3',lw=.7,ls='--',alpha=.8))
            ax.set(xlim=(-56,56),ylim=(-56,56),xticks=[],yticks=[])
            for spine in ax.spines.values():
                spine.set_visible(False)
        label=('Original seed','Filled centre')[row]
        axes[row,0].annotate(label,xy=(-.07,.53),xycoords='axes fraction',ha='right',va='center',
                             fontsize=12,fontweight='bold')
    color_ax=fig.add_axes([.903,.25,.011,.46])
    cb=fig.colorbar(im,cax=color_ax)
    cb.ax.tick_params(labelsize=8)
    cb.set_label('Launch energy per image cell (%)',fontsize=9)
    ax=axes[1,-1]
    ax.plot([27,47],[-48,-48],color='white',lw=1.5)
    ax.text(37,-44,'20 units',ha='center',fontsize=8,color='white')
    fig.text(.046,.064,f'At t = 2,400 the disk holds {rows[0][1]:.4f}% of launch energy with the original seed and '
             f'{rows[1][1]:.4f}% with the regular centre.',fontsize=11)
    fig.savefig(HERE/'same-launch.png',dpi=155,facecolor='white',metadata={'Software':'Matplotlib'})
    plt.close(fig)


if __name__=='__main__':
    draw()
    draw_seed_comparison()
