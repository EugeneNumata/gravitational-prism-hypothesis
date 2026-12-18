"""Two comparisons at 100 Hz. All plotted values are read from saved tables."""
from pathlib import Path
import argparse
import csv
import numpy as np
from matplotlib import pyplot as plt, font_manager


def figure(out):
    def table(file):
        with (out/(file+'.csv')).open() as src:
            return list(csv.DictReader(src))
    names={f.name for f in font_manager.fontManager.ttflist}
    font=next((n for n in ('Hiragino Sans','Noto Sans CJK JP','Yu Gothic') if n in names),None)
    def tr(ja,en):
        return ja if font else en
    if font:
        plt.rcParams['font.family']=font
    ink,muted,teal,orange='#142f43','#466276','#007565','#b34a21'
    plt.rcParams.update({'axes.unicode_minus':False,'axes.labelcolor':ink,'text.color':ink,
                         'xtick.color':muted,'ytick.color':muted,'font.size':10.5})
    fig,(a,b)=plt.subplots(1,2,figsize=(12.8,5.9))
    fig.subplots_adjust(left=.085,right=.965,bottom=.185,top=.72,wspace=.29)
    fig.text(.038,.91,tr('どこまで質量を減らして、同じ受信量を保てるか','How much mass delivers the same received energy?'),
             fontsize=19,weight='bold')
    fig.text(.038,.842,tr('100 Hz  |  正面入射  |  5層の環状配列  |  弱重力場での数値計算',
                         '100 Hz  |  On axis  |  Five annular planes  |  Weak-field simulation'),color=muted,fontsize=11)
    for ax in (a,b):
        ax.set_axisbelow(True)
        ax.grid(axis='y',color='#e2e8ea')
        ax.spines[['top','left','right']].set_visible(False)
        ax.spines['bottom'].set_color('#b3c6ca')
        ax.tick_params(length=0,pad=6)
        ax.set_xlabel(tr('総質量（太陽質量）','Total mass (solar masses)'),labelpad=9)
    a.set_title(tr('質量が小さくなると、配置による差が縮む','Shape matters less at low mass'),loc='left',pad=12)
    data=table('choices')
    for name,label,color,marker in [('array',tr('5層環','Five planes'),teal,'o'),('disk',tr('円盤','Disk'),orange,'s'),
                                    ('ring',tr('単一環','Ring'),ink,'x')]:
        sel=[r for r in data if r['shape']==name and r['receiver']=='fixed']
        a.plot([float(r['solar_mass']) for r in sel],[float(r['relative_to_point']) for r in sel],
               marker=marker,ms=6,color=color,ls='-' if name=='array' else '--',alpha=.93,label=label)
    a.set_xscale('log')
    a.set_xticks([.0808,.808,8.08,80.8,808],['0.0808','0.808','8.08','80.8','808'])
    a.set_ylim(.84,4.15)
    a.set_ylabel(tr('同じ質量の点レンズに対する比','Relative to the same-mass point lens'))
    a.legend(loc='upper left',frameon=False)
    b.set_title(tr('約808太陽質量の点レンズを基準にする','Match an 808-solar-mass point lens'),loc='left',pad=12)
    raw=table('fine_grid')
    b.axhline(1,color=ink,ls=':',lw=1.4)
    for name,label,color in [('fixed',tr('受信半径を固定','Fixed radius'),teal),
                             ('scaled',tr('受信半径を縮小','Scaled radius'),orange)]:
        row=next(r for r in table('inverse') if r['receiver']==name and r['target']=='full_point'
                 and r['metric']=='total_over_full_vacuum')
        sel=[r for r in raw if r['receiver']==name]
        x=float(row['solar_mass'])
        b.plot([float(r['solar_mass']) for r in sel],
               [float(r['total_over_full_vacuum'])/float(row['goal']) for r in sel],label=label,color=color,lw=2.4)
        b.vlines(x,0,1,ls='--',color=color,lw=1.1)
        b.scatter([x],[1],s=35,color=color,zorder=5)
        b.text(x-8,.12,f'{x:.0f}',ha='right',color=color,weight='bold',fontsize=11)
    b.set(xlim=(0,820),ylim=(0,4.35),xticks=[0,200,400,600,800])
    b.set_ylabel(tr('基準に対する総受信量の比','Total energy relative to the reference'))
    b.legend(loc='upper left',frameon=False)
    fig.text(.048,.04,tr('左は事前指定の11半径から選択。右は半径を細分した追加探索。線は計算点を結ぶ補助線。',
                         'Left: 11 radii. Right: follow-up search with 150 radii. Lines connect sampled points.'),
             color=muted,fontsize=9.5)
    fig.savefig(out/'mass.png',dpi=165)
    plt.close(fig)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run',type=Path)
    figure(parser.parse_args().run)

