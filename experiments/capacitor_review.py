"""Build the dated review only from completed reference and factorial runs."""
import csv
import json
from pathlib import Path
from gph.common.experiment import ROOT,RESULTS
from gph.wave_optics_engine.capacitor import SHAPES

LABELS={"vacuum":"真空対照","cone":"円錐","arch_spiral":"アルキメデス螺旋","ring":"リング","closed_square":"閉鎖共振器（方形殻）"}
def latest(kind):
    paths=sorted((RESULTS/"runs").glob(kind+"-*/run.json"),key=lambda p:p.stat().st_mtime,reverse=True)
    return next(p.parent for p in paths if json.loads(p.read_text())["outcome"]=="completed")
def read(path):
    with path.open() as f: return list(csv.DictReader(f))
def pct(row,key): return 100*float(row[key])

def main():
    import matplotlib.pyplot as plt
    ref,scan=latest("storage"),latest("storage_scan")
    sets=read(ref/"capacitor.csv"); data=read(scan/"factorial.csv")
    sens=read(scan/"sensitivity.csv"); fine=read(scan/"fine_grid.csv")
    weak=read(scan/"weak_contrast.csv")
    meta=json.loads((scan/"run.json").read_text())
    def maximum(metric): return max(data,key=lambda r:float(r[metric]))
    hold,out=maximum("retained_at_gate"),maximum("release_per_incident")
    def fine_best(r):
        return next(v for v in fine if all(float(v[k])==float(r[k]) for k in
            ("frequency_Hz","delta_n","loss_per_L0","scale")) and v["shape"]==r["shape"] and v["ppw"]=="32" and v["boundary"]=="wide_sponge")
    lines=["# 重力波コンデンサーの成立条件　初回比較",
    "2026年12月18日　Eugene Numata レビュー用","","## 研究目標",
    "GPHの中心的な到達目標は、重力波そのものを捕捉・蓄積・保持・放出できる物理条件を明らかにすることである。E05・E08の集束比較で円錐型が両螺旋型を上回った結果を保持し、独立の有限パルス実験で各段階のエネルギーを測った。", "",
    "## 同じ条件で何を測ったか",
    "2Dスカラー波の有限差分モデル。基準波長 L₀=c/(100 Hz)=2997.925 km とし、同一の有限長パルスを全形状に与えた。入射総エネルギーを1に規格化した。実装の無次元変数は x/L₀、t×100 Hz であり、保存量は相対モデルエネルギーである。",
    "設計窓の一辺は2.8×scale×L₀。各形状は同じ窓から同数のセル（約26%）を占める。円錐は2D断面、螺旋は開いた有限幅の曲線、リングと閉鎖共振器は円形と方形の有限屈折率殻である。閉じた幾何形状から波が漏れうる。性質は偏極・方向に依存しない仮想媒質とした。比較ごとにパルス・照明幅・領域・入出力窓・読み出し強度を共通化した。",
    "約37.5 msで一時捕捉率 E_box/E_in、約90 msで保持率 E_gate/E_in を測り、約160 msまで追跡した。実際の時刻は格子の半時間刻みでCSVに記録。真空でもパルスの通過中は高い一時捕捉率を示すため、保持率と真空超過量を併記する。保持時間は一時捕捉時点から最初の1/e交差まで、漏出率は保持区間の境界正味流出量を ∫E_box dt で割った量である。",
    "読み出し時に共通の出力領域へ減衰項を付加し、その仕事を仮想負荷の出力として別勘定にした。放出効率は負荷への移送量を、切替時の保持量と切替後の再流入量の和で割る。総合効率は分母を最初の入射エネルギーにする。右側開口を実際に通過する外向きスカラー流束も別に積算し、基準条件では読み出しを切った対照系と比較した。実在する重力波出力ポート、出口の指向性、スイッチの作動エネルギーはモデル化していない。",
    "", "## 基準条件　100 Hz・屈折率差0.4・吸収2%・寸法倍率1・12点/基準波長",
    "", "|形状|一時捕捉率|約90 ms保持率|1/e時間 ms|正味漏出率 s⁻¹|負荷への放出効率|入射から負荷への総合効率|",
    "|---|---:|---:|---:|---:|---:|---:|"]
    for r in sets:
        lines.append(f"|{LABELS[r['shape']]}|{pct(r,'capture_fraction'):.2f}%|{pct(r,'retained_at_gate'):.4f}%|{1000*float(r['tau_first_e_s']):.2f}|{float(r['hold_net_leak_rate_s']):.2f}|{pct(r,'release_efficiency'):.2f}%|{pct(r,'release_per_incident'):.4f}%|")
    lines+=["","真空の読み出し効率の分母はごく小さい。装置の判断には総合効率も必要である。真空を含む上表の Q_eq=2πfτ₁/ₑ は通過時間まで含む参考値である。固有モードQの採択には、エネルギー包絡の指数適合 R²>0.98、観測窓に4周期以上、スペクトル集中度>0.9、1.5 e-fold以上、保持期間の再流入が捕捉量の5%未満を仮の条件とした。これらはこの試験の判定基準で、普遍的な定義ではない。", "",
    "## 成立条件の探索",
    "周波数80・120 Hz、仮想屈折率差0.15・0.50、吸収0・4%、寸法倍率0.85・1.15の全組合せを4形状で評価した。吸収は一様媒質を基準長だけ伝播する弱減衰平面波のエネルギー減少率で、減衰係数 γ=−ln(1−loss)c/(nL₀) に換算する。真空参照、格子・境界の対照、上位条件の追試、微小コントラストの対照を別に実行した。", "",
    "|粗い格子での探索指標|形状|周波数|Δn|吸収|設計窓の一辺|12点|32点・拡張境界|","|---|---|---:|---:|---:|---:|---:|---:|"]
    for r,key,label in [(hold,"retained_at_gate","保持率が最大"),(out,"release_per_incident","総合効率が最大")]:
        lines.append(f"|{label}|{LABELS[r['shape']]}|{float(r['frequency_Hz']):.0f} Hz|{r['delta_n']}|{pct(r,'loss_per_L0'):.0f}%|{float(r['design_side_m'])/1000:.0f} km|{pct(r,key):.3f}%|{pct(fine_best(r),key):.3f}%|")
    m=meta['metrics']
    lines+=["",f"試験用の目標「切替時保持率10%以上、負荷への放出効率50%以上」を同時に満たした条件は64設定中{m['illustrative_target_passes']}件。固有モードのQ採択条件を満たしたのは{m['validated_Q_candidates']}件。目的や応用からこれらの数値目標を決め直す余地がある。全候補の2目的比較は conditions.csv に保存した。",
    "", "## 格子・境界とエネルギー収支",
    "中央差分の半ステップエネルギーを用いた。全領域では初期エネルギー＝残留＋材料吸収＋外周吸収＋負荷出力を検査した。保持領域では別途四辺の外向き・内向き流束を測り、保持量の変化＋流出−流入＋内部吸収＋負荷出力を検査した。", "",
    "|基準条件の保持率|12点|16点|24点|32点|48点|24点・拡張吸収境界|12点・反射外壁|",
    "|---|---:|---:|---:|---:|---:|---:|---:|"]
    for sh in SHAPES:
        vals=[]
        for p,b in [(12,'sponge'),(16,'sponge'),(24,'sponge'),(32,'sponge'),(48,'sponge'),(24,'wide_sponge'),(12,'reflecting')]:
            row=next(r for r in sens+fine if r["shape"]==sh and r["ppw"]==str(p) and r["boundary"]==b and float(r["frequency_Hz"])==100)
            vals.append(f"{pct(row,'retained_at_gate'):.3f}%")
        lines.append("|"+LABELS[sh]+"|"+"|".join(vals)+"|")
    lines+=["",f"入射総エネルギーを1とした収支残差の最大は全領域 {m['max_global_residual']:.2e}、保持領域 {m['max_local_residual']:.2e}。外壁からの再入射や曲線境界の階段近似により、保存則を満たしていても出力順位や絶対効率は変動する。粗い格子の最大値は探索の候補値として扱う。", "",
    "## 現実の重力波に必要なもの",
    f"100 Hzで地球平均密度の薄層則を外挿すると Δn≈5.86×10⁻¹²。探索に与えた屈折率差に比べ桁違いに小さい。基準帯域の外挿値をパルス全体で一定とした感度対照では、真空に対する保持率の最大絶対差は入射比 {max(abs(float(r['excess_gate_vs_vacuum'])) for r in weak):.2e}。これは数値対照であり、分散性のある実地球をこの時間領域モデルで解いた結果ではない。",
    "実現性を問うには、テンソル重力波に対する複素・因果的な物質応答、入射・取り出しに必要な結合、保持中の散乱と吸収、切替に必要な外部仕事を決める必要がある。現段階で実測された捕捉率、固有Q、制御された重力波の再放出は得られていない。[Peters原著](https://doi.org/10.1103/PhysRevD.9.2207)・[弾性体応答の原著](https://doi.org/10.1088/1475-7516/2024/07/028)",
    "", "## 再現と記録",f"基準条件 {ref.name}。条件探索 {scan.name}。40件の入力を取得する観測ラインとは独立した決定論的なスカラー実験。入力、ソースのハッシュ、実行秒数、実行環境は各 run.json に保存した。条件を変えた比較はブラウザのF01、探索全体はF04から再実行できる。", ""]
    (ROOT/"docs/CAPACITOR_REVIEW_JA.md").write_text("\n".join(lines))
    fig,(a,b)=plt.subplots(1,2,figsize=(9,3.3))
    for sh in SHAPES:
        pts=sorted([r for r in sens+fine if r['shape']==sh and r['boundary']=='sponge' and float(r['frequency_Hz'])==100],key=lambda r:int(r['ppw']))
        a.plot([int(r['ppw']) for r in pts],[pct(r,'retained_at_gate') for r in pts],'.-',label=sh)
        b.plot([int(r['ppw']) for r in pts],[pct(r,'release_per_incident') for r in pts],'.-')
    a.set_ylabel("Retained at gate (% incident)");b.set_ylabel("Delivered to load (% incident)")
    for ax in (a,b): ax.set_xlabel("Cells per reference wavelength");ax.grid(alpha=.25)
    a.legend(fontsize=8);fig.tight_layout();fig.savefig(RESULTS/"capacitor_grid.png",dpi=170);plt.close(fig)

if __name__=="__main__":main()
