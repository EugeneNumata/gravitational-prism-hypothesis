"""Build the comparison figure from the saved CSV tables."""
import csv
from matplotlib import pyplot as plt, font_manager
from gph.common.experiment import RESULTS


def make_figure(out):
    with (out/'band.csv').open() as stream:
        band = {row['shape']:float(row['band_ratio']) for row in csv.DictReader(stream)}
    with (out/'profiles.csv').open() as stream:
        profiles = [r for r in csv.DictReader(stream) if r['w']=='32']
    family = [f.name for f in font_manager.fontManager.ttflist]
    japanese = next((n for n in ('Hiragino Sans','Noto Sans CJK JP','Yu Gothic') if n in family), None)
    if japanese:
        plt.rcParams['font.family'] = japanese
    plt.rcParams['axes.unicode_minus'] = False
    def label(ja,en):
        return ja if japanese else en
    names = ['disk','annular','sphere','cylinder','cone','bay_reversed','bay','ring','point','u','binary']
    labels = label(['円盤','環状配列','均一球','円筒','円錐','逆向きの湾','先細り湾','単一環','点質量','U字','二連球'],
                   ['Disk','Ring array','Sphere','Cylinder','Cone','Reversed bay','Tapered bay','Annulus','Point','U-shape','Binary'])
    labels = dict(zip(names,labels))
    names.sort(key=band.get,reverse=True)
    ink, muted = '#153444','#577080'
    colors = {'bay':'#b54a23','bay_reversed':'#00776e','point':ink}
    fig, (a,b) = plt.subplots(1,2,figsize=(12.4,5.8),gridspec_kw={'width_ratios':[1,1.05]})
    fig.subplots_adjust(left=.118,right=.965,top=.76,bottom=.18,wspace=.28)
    fig.text(.035,.923,label('同じ質量をどう配置すると、受信量が増えるか','How mass distribution changes received energy'),
             fontsize=19,color=ink,weight='bold')
    fig.text(.035,.865,label('総質量 808 太陽質量  /  受信円の半径 4.06 au  /  正面入射',
                            '808 solar masses   /   4.06 au receiver radius   /   on axis'),fontsize=11,color=muted)
    for ax in (a,b):
        ax.spines[['top','right','left']].set_visible(False)
        ax.spines['bottom'].set_color('#c0cfd4')
        ax.tick_params(length=0,labelcolor=ink,pad=6)
        ax.set_axisbelow(True)
    a.grid(axis='x',color='#e2e9eb')
    a.set_title(label('評価用13周波数の受信量比','Received energy across 13 test frequencies'),loc='left',color=ink,pad=12)
    a.barh(range(len(names)),[band[k] for k in names],height=.61,color=[colors.get(k,'#7799aa') for k in names])
    a.set_yticks(range(len(names)),[labels[k] for k in names])
    a.invert_yaxis()
    a.axvline(1,linestyle=':',color=ink,lw=1)
    for i,k in enumerate(names):
        a.text(band[k]+.07,i,f'{band[k]:.2f}',va='center',color=ink,fontsize=10)
    a.set_xlim(0,5.65)
    a.set_xlabel(label('点質量 = 1   /   80〜560 Hz、40 Hz 間隔','Point = 1   /   80 to 560 Hz in 40 Hz steps'),labelpad=9)
    b.set_title(label('湾を逆にすると、中心の強度は同じで幅が変わる','Same center, different width at 320 Hz'),loc='left',color=ink,pad=12)
    b.grid(axis='y',color='#e2e9eb')
    b.axvspan(0,.025,color='#f4e9d0',alpha=.85,label=label('受信半径内','Receiver'))
    for k in ('bay','bay_reversed','point'):
        data = [r for r in profiles if r['shape']==k]
        b.plot([float(r['y']) for r in data],[float(r['azimuthal_mean_I']) for r in data],
               label=labels[k],lw=2.6,color=colors[k],ls='--' if k=='point' else '-')
    b.set(xlim=(0,.18),ylim=(0,165))
    b.set_xticks([0,.025,.05,.075,.1,.125,.15,.175])
    b.set_xlabel(label('中心からの換算距離 y   /   320 Hz','Reduced radius y   /   320 Hz'),labelpad=9)
    b.set_ylabel(label('強度増幅率（真空 = 1）','Intensity gain (vacuum = 1)'),labelpad=8)
    b.legend(loc='upper right',frameon=False)
    fig.savefig(out/'comparison.png',dpi=160)
    plt.close(fig)


if __name__=='__main__':
    import argparse
    from pathlib import Path
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run',type=Path,nargs='?',default=RESULTS/'phase_iv')
    make_figure(parser.parse_args().run)
