"""Render a Phase VII run. The curves come from the Phase VI equations and rerun."""
import argparse
import json
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import font_manager
from .phase_vii import rows
from gph.relativity_mat_core import axial as ax


def draw(out):
    fonts = {f.name for f in font_manager.fontManager.ttflist}
    jp = next((f for f in ('Hiragino Sans','Noto Sans CJK JP','Yu Gothic') if f in fonts),None)
    def tr(ja,en):
        return ja if jp else en
    ink, teal, orange, muted = '#142f49','#007970','#c15221','#49657d'
    plt.rcParams.update({'font.family':jp or 'DejaVu Sans','font.size':11,
                         'axes.spines.top':False,'axes.spines.right':False,
                         'axes.edgecolor':'#a9bac7','axes.labelcolor':muted,
                         'xtick.color':muted,'ytick.color':muted,'text.color':ink,
                         'axes.unicode_minus':False})
    meta = json.loads((out/'input.json').read_text())
    g = meta['star']
    xs = g['surface']
    turn = rows(out/'turning.csv')[1]
    level = float(turn['level'])
    fig = plt.figure(figsize=(14,8.5),facecolor='white')
    gs = fig.add_gridspec(2,2,left=.075,right=.964,top=.80,bottom=.13,
                          width_ratios=(1.48,1),hspace=.51,wspace=.23)
    a,b,c,d = [fig.add_subplot(gs[i,j]) for i,j in [(0,0),(0,1),(1,0),(1,1)]]
    fig.text(.075,.937,'GPH    /    PHASE VII     +     O01                                      R/M = 2.26    •    ℓ = 2    •    G = c = M = 1',color=teal,weight='bold')
    fig.text(.074,.87,tr('波が残る場所と、外へ漏れる速さ','Where the wave stays and how fast it leaks'),fontsize=23,weight='bold')
    titles=[tr('星の内部に広がる井戸','Interior well'),tr('表面の段差と外側の障壁','Surface step and outer barrier'),
            tr('入射終了後 100–300 M の平均エネルギー分布','Mean energy profile, 100–300 M after input'),
            tr('外側の障壁を低くした対照計算','Counterfactual barrier reduction')]
    for k,(axis,title) in enumerate(zip([a,b,c,d],titles)):
        axis.grid(axis='y',color='#e3eaf0',lw=.8)
        axis.set_axisbelow(True)
        axis.set_title('0'+str(k+1)+'   '+title,loc='left',pad=12,fontsize=13,weight='bold',color=ink)
        if k<3:
            axis.axvline(xs,color=muted,lw=1,ls=':')
            axis.set_xlabel(tr('亀の子座標  x / M','Tortoise coordinate  x / M'))
    xi = np.linspace(g['center']+.1,xs,3000)
    xo = np.linspace(xs,16,2000)
    vi = ax.interior(xi-g['center'],ax.star(g['R']))
    vo = ax.exterior(xo)
    for axis in (a,b):
        axis.plot(xi,vi,color=ink,lw=2)
        axis.plot(xo,vo,color=ink,lw=2)
        axis.axhline(level,color=orange,lw=1.5,ls='--')
        axis.fill_between(xo,level,vo,where=vo>level,color='#f7ceb9')
        axis.set_ylabel('M² V')
    a.set(xlim=(-76,15),ylim=(0,.18))
    a.fill_between(xi,vi,level,where=vi<level,color='#d3eeee')
    a.text(-53,.057,tr('井戸の底  0.00759','Minimum  0.00759'),color=teal)
    a.text(-62,.127,tr('中間モード  (M Re ω)² = 0.11630','Middle mode  (M Re ω)² = 0.11630'),color=orange)
    b.set(xlim=(-6,13),ylim=(.03,.18))
    b.text(2.39,.159,tr('障壁の頂  0.15129','Peak  0.15129'),ha='center',color=orange)
    b.text(xs+.38,.048,tr('星の表面','Surface'),ha='left',color=muted)
    b.text(2.7,.090,tr('幅  5.96 M','Width  5.96 M'),ha='center',color=orange)
    dens = np.genfromtxt(out/'density.csv',delimiter=',',names=True)
    c.set_xlim(-76,15)
    c.fill_between(dens['x'],0,dens['middle']*100,color='#c1e6e2')
    c.plot(dens['x'],dens['middle']*100,color=teal,lw=1.5)
    c.set_ylim(0,max(dens['middle'])*150)
    c.set_ylabel(tr('初期量に対する割合  (% / M)','Initial energy (% / M)'))
    c.text(.045,.84,tr('星内の残量の約97.5%が井戸の伝播域に分布','97.5% of interior energy in the allowed well'),transform=c.transAxes,color=teal)
    ctrl = [r for r in rows(out/'controls.csv') if r['kind']=='hump']
    d.plot([100*float(r['fraction']) for r in ctrl],[float(r['tau']) for r in ctrl],
           color=orange,lw=2,marker='o',ms=5)
    d.set(xlim=(-4,105),ylim=(0,775),ylabel=r'$\tau_E / M$')
    d.set_xlabel(tr('表面外側を基準とする障壁の高さ  (%)','Excess barrier height (%)'))
    d.text(2,98,'36.4 M',color=orange)
    d.text(94,674,'684.8 M',color=orange,ha='right')
    fig.text(.075,.032,tr('一様密度星の軸性摂動。右下は機構を切り分けるためにポテンシャルを変更した計算。実在の天体への適用は未検証。','Axial perturbations of a uniform-density star. The lower right uses edited potentials for diagnosis only.'),color=muted,fontsize=10)
    fig.savefig(out/'mechanism.png',dpi=155)
    plt.close(fig)


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run_dir',type=Path)
    draw(parser.parse_args().run_dir)
