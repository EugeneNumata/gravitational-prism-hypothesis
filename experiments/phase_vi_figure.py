"""Phase VI figures from stored samples only."""
import argparse
import csv
from pathlib import Path
import numpy as np
from matplotlib import pyplot as plt, font_manager
from gph.common.constants import SOLAR_MASS_TIME_S


def plot(out):
    def load(name):
        with (out/(name+'.csv')).open() as f:
            return list(csv.DictReader(f))
    names={x.name for x in font_manager.fontManager.ttflist}
    font=next((x for x in ('Hiragino Sans','Noto Sans CJK JP','Yu Gothic') if x in names),None)
    def tr(j,e):
        return j if font else e
    if font:
        plt.rcParams['font.family']=font
    ink,blue,orange,teal='#172f45','#446a96','#b74722','#007164'
    plt.rcParams.update({'axes.unicode_minus':False,'text.color':ink,'axes.labelcolor':ink,
                         'font.size':10.5,'xtick.color':ink,'ytick.color':ink})
    fig,(a,b)=plt.subplots(1,2,figsize=(12.6,6.1),sharey=True)
    fig.subplots_adjust(left=.077,right=.967,bottom=.21,top=.725,wspace=.14)
    fig.text(.045,.91,tr('重力波の一時的な保持と、第2波による放出時期の変化',
                          'Transient trapping and phase-sensitive de-excitation'),fontsize=19,weight='bold')
    fig.text(.045,.84,tr('理想化した一様密度星  /  100太陽質量に換算  /  星の内部に残る波のエネルギー',
                         'Uniform-density star  /  Scaled to 100 solar masses  /  Interior wave energy'),fontsize=11)
    for ax in (a,b):
        ax.grid(axis='y',color='#e0e7ed')
        ax.set_axisbelow(True)
        ax.spines[['top','right','left']].set_visible(False)
        ax.spines['bottom'].set_color('#b3c6ca')
        ax.tick_params(length=0,pad=6)
        ax.set_ylim(0,42)
        ax.set_xlabel(tr('第1波の入射終了からの時間（秒）','Seconds since end of first incident packet'),labelpad=8)
        ax.set_xlim(.049,.64)
    a.set_ylabel(tr('第1波の初期エネルギーに対する割合（%）','Fraction of first packet energy (%)'),labelpad=8)
    a.set_title(tr('同じ長さの波を入れたときの3モードの比較','Three modes at fixed pulse duration'),loc='left',fontsize=12,pad=11)
    b.set_title(tr('同じ強さの第2波でも、位相で結果が変わる','Same second-pulse energy, different phase'),loc='left',fontsize=12,pad=11)
    def series(ax,table,key,tag,field,label,color):
        values=np.array([(float(r['t'])*100*SOLAR_MASS_TIME_S,100*float(r[field])) for r in table
                         if r[key]==tag and float(r['t'])>=100])
        ax.plot(*values.T,lw=1.65,color=color,label=label)
    packet=load('traces')
    for key,name,col in [('slow','Q ≈ 881',blue),('middle','Q ≈ 234',teal),('fast','Q ≈ 82',orange)]:
        series(a,packet,'tag',key,'E_inside',name,col)
    control=load('release_trace')
    b.axvspan(30000*SOLAR_MASS_TIME_S,90000*SOLAR_MASS_TIME_S,color='#ede6d6',alpha=.65)
    for key,name,col in [('',tr('第2波なし','No second pulse'),ink),('180',tr('強める位相','Reinforce'),blue),
                         ('0',tr('弱める位相','Deplete'),orange)]:
        series(b,control,'phase_error_deg',key,'inner',name,col)
    for ax in (a,b):
        ax.legend(frameon=False,loc='upper right',ncol=3,fontsize=9.0,handlelength=1.1,columnspacing=.95)
    fig.text(.045,.058,tr('右図の網掛けは第2波の入射区間。第2波のエネルギーは第1波の約26.9%。星の圧力は現実的な物質の条件を満たさない。',
                         'Shading marks the second pulse (26.9% of the first). The stellar pressure is physically unrealistic.'),
             fontsize=10,color='#476277')
    fig.savefig(out/'retention.png',dpi=145)
    plt.close(fig)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('run',type=Path)
    plot(p.parse_args().run)
