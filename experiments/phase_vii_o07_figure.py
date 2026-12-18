"""Plot saved O07 results, retaining each multipole and each EOS separately."""
import argparse
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Patch
from matplotlib.colors import ListedColormap
from .phase_vii_o07 import read, FAMILIES, PRESSURES, ELLS
from gph.relativity_mat_core.tov import exterior

ink,grey,green,orange,blue,pale = '#162f47','#526b7c','#007965','#bd4d22','#3f60aa','#e4ebee'
colors=['#a7b7c3','#8169ae','#327bad','#17a99a',green,orange]
fonts = {f.name for f in font_manager.fontManager.ttflist}
jp = next((f for f in ('Hiragino Sans','Noto Sans CJK JP','Yu Gothic') if f in fonts),None)


def tr(ja,en):
    return ja if jp else en


def canvas(title,i):
    plt.rcParams.update({'font.family':jp or 'DejaVu Sans','font.size':11,
        'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#bccad1',
        'axes.labelcolor':grey,'xtick.color':grey,'ytick.color':grey,
        'text.color':ink,'axes.unicode_minus':False})
    fig=plt.figure(figsize=(15,9.5),facecolor='white')
    fig.text(.066,.945,'GPH    /    PHASE VII     •     O07                                      '+i+'    /    INVERSE DESIGN',
             color=green,weight='bold',fontsize=12)
    fig.text(.065,.889,title,fontsize=22,weight='bold')
    return fig


def panel(ax,title,xlabel):
    ax.set_title(title,loc='left',pad=10,color=ink,fontsize=13,weight='bold')
    ax.set_xlabel(xlabel)
    ax.set_axisbelow(True)
    ax.grid(axis='y',lw=.7,color=pale)


def vals(data,key):
    return np.array([float(r[key]) if r[key] else np.nan for r in data])


def profiles(folder):
    rows=read(folder/'profiles.csv')
    fig=canvas(tr('星の内部構造と、波が通れる領域','Stellar interiors and wave propagation'),'01')
    gs=fig.add_gridspec(2,3,left=.068,right=.97,top=.758,bottom=.12,hspace=.49,wspace=.28)
    axes=[fig.add_subplot(k) for k in gs]
    titles=[tr('エネルギー密度   ε / $ε_s$','Energy density   ε / $ε_s$'),
            tr('圧力   p / $ε_s$','Pressure   p / $ε_s$'),
            tr('内部質量   m / M','Enclosed mass   m / M'),
            tr('リッチスカラー   M² Ric','Ricci scalar   M² Ric'),
            tr('有効ポテンシャル   ℓ = 2','Axial potential   ℓ = 2'),
            tr('有効ポテンシャル   ℓ = 40','Axial potential   ℓ = 40')]
    for i,(axis,title) in enumerate(zip(axes,titles)):
        panel(axis,title,tr('半径  r / R','Radius  r / R') if i<4 else tr('面積半径  r / M','Areal radius  r / M'))
    labels=[tr('比較 A','Control A')+'    s = 1/3,  $p_c$ = 1.0',
            tr('比較 B','Control B')+'    s = 0.80,  $p_c$ = 1.8',
            tr('逆算解','Inverse')+'    s = 0.98,  $p_c$ = 1.96094']
    for k,col,label in zip(['soft','moderate','inverse'],[grey,blue,green],labels):
        data=[r for r in rows if r['name']==k]
        for i,key in enumerate(['epsilon','p','m_M','ricci','V2','V40']):
            ax=axes[i]
            ax.plot(vals(data,'r_R' if i<4 else 'r_M'),vals(data,key),color=col,
                    lw=2.5 if k=='inverse' else 1.7,label=label)
            if i>=4:
                l=2 if i==4 else 40
                R=float(data[-1]['r_M'])
                x=np.linspace(R,5.,600)
                ax.plot(x,exterior(x,l),color=col,lw=1.4,ls='--')
                ax.plot([R,R],[float(data[-1][key]),exterior(R,l)],':',lw=1,color=col)
    for ax in axes[:4]:
        ax.set_xlim(0,1)
    axes[3].axhline(0,color=grey,lw=.7)
    axes[4].set(xlim=(1.55,4.7),ylim=(.115,.24),ylabel='M² V')
    axes[5].set(xlim=(1.55,4.7),ylim=(53.,68.),ylabel='M² V')
    w=float(read(folder/'inverse.csv')[0]['omega'])
    axes[5].axhline(w*w,color=orange,ls='-.',lw=1.5)
    axes[5].text(3.48,60.1,'(M Re ω)²',color=orange)
    fig.legend(*axes[0].get_legend_handles_labels(),frameon=False,ncol=3,
               bbox_to_anchor=(.056,.862),loc='upper left',fontsize=12)
    fig.text(.066,.035,tr('全て b = 0。$p_c$ は表面エネルギー密度で割った中心圧力。右下2図は星内を実線、真空外部を破線で示す。橙は逆算解の準固有モード。','All b = 0. Central pressure in surface density units. Solid curves inside, dashed in vacuum. Orange marks the inverse mode.'),color=grey)
    fig.savefig(folder/'structure.png',dpi=155)
    plt.close(fig)


def performance(folder):
    stars,modes,hits,traces=[read(folder/(k+'.csv')) for k in ('stars','modes','excitation','traces')]
    fig=canvas(tr('長く残る条件と、多く取り込める条件','Lifetime and excitation are distinct objectives'),'02')
    gs=fig.add_gridspec(2,2,left=.085,right=.964,top=.797,bottom=.122,hspace=.55,wspace=.22)
    a,b,c,d=[fig.add_subplot(k) for k in gs]
    panel(a,tr('01   物理条件と保持の両立   ℓ = 40','01   Admissibility and storage   ℓ = 40'),
          tr('中心圧力  $p_c$   （標本順）','Central pressure  $p_c$   (sample index)'))
    panel(b,tr('02   コンパクトネスと保持時間','02   Compactness and lifetime'),
          tr('コンパクトネス  M / R','Compactness  M / R'))
    panel(c,tr('03   入射終了 100 M 後の星内残量','03   Interior energy 100 M after input'),
          tr('エネルギー保持時間  τ / M','Energy lifetime  τ / M'))
    panel(d,tr('04   同じ星での自由減衰    s = 0.98,  $p_c$ = 2','04   Ring-down in the same star    s = 0.98,  $p_c$ = 2'),
          tr('入射終了からの時間  t / M','Time after input  t / M'))
    grid=np.zeros((len(FAMILIES),len(PRESSURES)),int)
    for r in stars:
        i=FAMILIES.index((float(r['s']),float(r['b'])))
        j=PRESSURES.index(float(r['pc']))
        grid[i,j]=int(r['ok']=='True')
    for r in hits:
        if r['kind']=='grid' and r['ell']=='40':
            i=FAMILIES.index((float(r['s']),float(r['b'])))
            j=PRESSURES.index(float(r['pc']))
            grid[i,j]=3 if float(r['tau'])>=684.8 else 2
    shades=['#b6c2cd','#ebf0f2','#52ac9c',orange]
    a.grid(False)
    a.imshow(grid,aspect='auto',cmap=ListedColormap(shades),interpolation='nearest',vmin=0,vmax=3)
    a.set_yticks(range(9),['1/3','0.60','0.80','0.90','0.95','0.98','1.00','1, .05','1, .15'],fontsize=9)
    a.set_ylabel('(s, b)')
    ticks=[0,4,8,12,15,17,20,22]
    a.set_xticks(ticks,[f'{PRESSURES[i]:g}' for i in ticks],fontsize=9)
    a.set_xticks(np.arange(-.5,23),minor=True)
    a.set_yticks(np.arange(-.5,9),minor=True)
    a.grid(which='minor',color='white',lw=.7)
    a.tick_params(which='minor',length=0)
    labels=[tr('動径不安定','Unstable'),tr('その他の安定解','Other stable'),tr('障壁下の極','Below peak'),'τ $\\geq$ 684.8 M']
    fig.legend(handles=[Patch(color=q,label=l) for q,l in zip(shades,labels)],
               bbox_to_anchor=(.075,.875),ncol=4,fontsize=10,loc='upper left',frameon=False)
    for l,col in zip(ELLS,colors):
        v=[r for r in modes if int(r['ell'])==l]
        b.scatter(vals(v,'C'),vals(v,'tau'),s=15,c=col,label=f'ℓ={l}',alpha=.85)
        v=[r for r in hits if int(r['ell'])==l and r['kind']=='grid']
        if v:
            c.scatter(vals(v,'tau'),100*vals(v,'E100'),s=22,c=col,alpha=.86)
    b.set(yscale='log',ylabel='τ / M',ylim=(2.,3300.))
    fig.legend(*b.get_legend_handles_labels(),ncol=6,fontsize=9,loc='upper right',
               bbox_to_anchor=(.97,.875),frameon=False,handletextpad=.15,columnspacing=.85)
    b.axhline(684.8,ls=':',color=grey)
    c.axvline(684.8,ls=':',color=grey)
    c.set(xscale='log',ylim=(0,33))
    c.text(720,30,'684.8 M',color=grey,fontsize=10)
    for axis in (c,d):
        axis.set_ylabel(tr('入射量に対する割合  (%)','Incident energy  (%)'))
    for k,l,col in [('lower',16,colors[2]),('intermediate',32,green),('example',40,orange)]:
        v=[r for r in traces if r['variant']=='base' and r['case']==k and float(r['time'])>=0]
        d.plot(vals(v,'time'),100*vals(v,'inside'),lw=2.5,label=f'ℓ = {l}',c=col)
    d.set(xlim=(0,1200),ylim=(0,43))
    d.legend(frameon=False)
    fig.text(.085,.032,tr('図03は障壁下の84条件。図03・04は各モードに周波数を合わせた長さ600 Mの入射波。割合の分母は選択した角次数の入射エネルギー。','Panel 03 shows 84 sub-barrier cases. Panels 03–04 use 600 M pulses tuned separately, normalized by incident energy in the chosen multipole.'),color=grey)
    fig.savefig(folder/'performance.png',dpi=155)
    plt.close(fig)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    folder=p.parse_args().folder
    profiles(folder)
    performance(folder)
