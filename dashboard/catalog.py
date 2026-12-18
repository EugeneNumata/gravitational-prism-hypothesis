"""The Markdown supplied by Eugene Numata owns the IDs, titles and feasibility labels."""
import re
from gph.common.experiment import ROOT

STATES=["未着手","数式化済み","数値計算済み","既知解との照合済み","観測データ解析済み","物理的実証済み"]
# ID | runnable family | actual maturity for this specific question | equation | evidence/remaining condition.
ROWS="""A01|earth_tests|1|n−1=Gρ/(2πf²), Δφ=GΣ/(cf)|原著抄録の符号・単位と位相への換算を確認。原著全文の散乱導出と地球応答の再導出は未完。
A02|earth_tests|3|ρ(r)=Σ aⱼ(r/R)ʲ|PREM表Iの区分多項式。radial.csvと質量積分を参照。
A03|earth|3|Σ=2∫ρ(√(b²+s²))ds|地表の観測点・直線・球対称。直径と地平線を独立積分で検査。
A04|earth|2|A(lat,lon)=GΣ/c|角度1度の仮想マップ。時刻と天球座標を変更可能。
A05|earth_tests|2|A=A_core+A_noncore|核境界3480 kmで積分を分割。非核側には地殻・海も含む。
A06|earth_tests|2|H=GMST(t)+lon−RA|固定天体方向で24時間、15分間隔。rotation.csvを参照。
A07|earth_tests|2|δt=−2∫Φ ds/c³|有限な地表間の弦、無限遠でΦ=0の弱場座標時。時計間の観測量には端点条件も必要。
A08|earth_tests|1|φ=2πfδt+A/f|異なる周波数依存を出力。無分散項と幾何学的な時刻ずれはこの位相だけでは縮退。
A09|earth_tests|2|F(q)∝∫b J₀(qb)[exp(iφ)−1]db|直線投影による弱いスカラー位相スクリーン。テンソル散乱は未解決。
A10|earth_tests|2|F_proxy=−k/(2∂φ/∂b²)|軸近傍曲率から得る幾何学的指標。Fresnel数で回折を点検。
B01|ranking|4|GPS, ρ_net, Sₙ(f)|GWTC-1 confidentの11件。公開入力のURLとSHA-256を保存。
B02|ranking|2|Σᵢ(α,δ,t)|GWTC-1の全件の事後標本。以後の全カタログの網羅は未了。
B03|ranking|2|Qᵢⱼ=|ΔA|/σᵢⱼ|ネットワークSNRを偏極・PSDで配分した近似指標。選別順位は前提に依存。
B04|observed|4|hᵢ=(F₊h₊+F×h×)exp(iAᵢ/f)|GW170814実測strain。単一テンプレート、サイト別時刻・複素振幅、H–Lの差分。
B05|observed|4|(a,b)=4 Re ∫a*b/Sₙ df|GWTC-1のイベント固有BayesWave PSDと4秒区間。独立雑音を仮定。
B06|observed|2|h′=h M(f) exp(iδφcal)|公表中央値と1σ幅から滑らかな16曲線を生成。周波数間相関は仮定。
B07|population|2|I_stack=Σₑ(ΔAₑ/σₑ)²|独立事象・各事象1対の感度予測のみ。観測尤度を統合した結果は未取得。
B08|observed|4|ΔA=A_H−A_L; −2Δln L|条件付き差分プロファイル。被覆率未検証のため正式な観測上限は未決定。
B09|baseline|2|P_FA=N_reject/N_null|保存済みと再実行のガウス雑音シミュレーション。実検出器背景の偽陽性率は別課題。
B10|population|2|σ_req=|ΔA|/z|z=1,3の必要精度と独立事象の参考感度を比較。
C01|bench|3|I∝|u₁+u₂|²|等振幅・等位相の2点源。対称点で単独源の4倍を検査。
C02|bench|3|I∝|u₁−u₂|²|位相πで対称点の残留強度を検査。
C03|structures|1|Δ(kL)+Δφ=2πm|等位相の必要条件。複数光路の損失・開口も必要。
C04|structures|1|sin θ_null=λ/D|スリット遠方場の第一零点。λ>Dでは実角の零点がない。
C05|compare|2|∇²u+k²n(f)²u=0|三角形と5周波数。出力面の場および角度分布を比較。
C06|field:convex|2|Jₓ∝Im(u*∂ₓu)|仮想凸レンズの固定開口での符号付き流束。
C07|field:fresnel|2|ΔL=mλ/2|100 Hz設計の二値ゾーンプレート。吸収板ではなく仮想位相板。
C08|field:gradient|2|Δn(y)∝exp(−y²/w²)|滑らかな横断屈折率を仮定。
C09|structures|2|n(x,y)=1+δn(m₁∪m₂)|単一と二重プリズムに同一平面波を入射。
C10|compare|2|x_peak=argmax |u(x,0)|²|有限な下流区間。端点最大は焦点特定不能として保存。
C11|field:convex|2|I_model=|u|²|振幅・位相を保存。任意規格化の強度で、分散媒質の絶対エネルギー密度は未決定。
C12|guide|1|Δφ=2π L Δn/λ|所要光路差。実在媒質での要求値との比較はモデル依存。
D01|guide|2|V=ka√(n₁²−n₂²)|V=1を目安として半幅、周波数からΔnを逆算。
D02|guide|3|θc=asin(n₂/n₁)|対称・損失なし、角度は界面法線から。反射の境界条件を使用。
D03|guide|2|a=V/(k NA)|V=1の例。理想スラブ基本モードに有限のカットオフはない。
D04|guide|3|u tan(u−mπ/2)=√(V²−u²)|偶・奇モードの根と減衰長。解析カットオフと照合。
D05|compare|2|η=J_aperture/J_in|直線・曲線の固定開口比較。純粋な曲げ損失には入出力モード分解が必要。
D06|field:branch|2|u_out=S u_in|分岐形状の場と全透過率。各ポートのモード別S行列は未測定。
D07|structures|2|n(y)=1+δn exp(−y²/w²)|グレーデッド構造の有限長伝播。
D08|guide|2|Δn_req/Δn_Peters|薄層則を密度5513 kg/m³に外挿した比較。地球物質の実測屈折率は不明。
E01|structures|2|r=a+bθ, r=a exp(bθ)|物理尺度と巻数を指定した2種類の平面曲線。
E02|structures|2|L=∫√(r²+r′²)dθ|曲線点列から長さを計算。
E03|structures|2|φ=2πfnL/c|一定の仮想nにおける経路長近似。全波動場とは個別に検討。
E04|compare|1|η=∫ap Jₓdy/∫in Jₓdy|同一の照明と出力開口。入力結合、出口幅は追加最適化が必要。
E05|compare|2|η_cone,η_spiral|円錐の2D断面と螺旋ストリップ。入射・読取面を共有。
E06|structures|2|r_gold=r₀ φ_g^(−2θ/π)|黄金螺旋と等間隔螺旋の長さ・位相を比較。出力場の一般的優劣は未確定。
E07|structures|2|max η(turns,width)|6組の離散探索。連続的な最適値や大域最適性は未確認。
E08|compare|2|η_spiral−η_reference|この照明と寸法における対照比較。一般的な利点は未確定。
F01|storage|2|dU/dt=P_in−P_out−P_abs−P_load|4形状＋真空の時間発展。局所保存則、保持量、流出、吸収、仮想負荷での読み出しを記録。
F02|guide|3|Q=2πfτ_E|エネルギー寿命で定義。仮定した周回損失からの計算。
F03|resonance|2|∮k ds=2πm|環の駆動スペクトルを2格子で比較。線幅候補と自由減衰の固有寿命は別途検証が必要。
F04|storage_scan|2|τ_E=−t_rt/ln R_rt|周回モデルの参考式。4形状の条件探索はパルスの1/e時刻・漏出率・放出効率を測る。
F05|structures|3|P_drive∝|1+exp(iφ)|²|同振幅2源の線形駆動。入力源間の位相を掃引。
F06|guide|2|u_ss=ηPτ/V_eff|仮定した容積と入力時の定常値。普遍的な最大値は未決定。
F07|guide|1|χ=2GU/(Rc⁴)|逆反応の無次元目安。自己無撞着な時空の解は未取得。
F08|structures|1|χ∼1 ⇒ U∼Rc⁴/(2G)|コンパクトネスの必要スケールの試算。Geonの存在・安定性は未解決。
G01|network|2|δn=Gρ/(2πf²)|密度を変えた薄層外挿。媒質別の重力波屈折率の測定値は未取得。
G02|network|1|v_el=√(E/ρ)|一次元弾性の材料スケールと潮汐駆動。実試料モードには形状・境界が必要。
G03|clocks|3|x/L=(h/2)ω²/(ω₀²−ω²+iωω₀/Q)|単一機械モードの仮想例。共振点のQ/2利得と照合。
G04|network|0|R_GW(f) 未確定|超伝導薄膜の理論提案を文献に記録。関連実験は古典的比較のみ。
G05|network|1|δTᵀᵀ=χ_TT(ω,k)hᵀᵀ|超流動体の応答関数は状態に依存。公開理論の位置付けのみ。
G06|structures|2|∇²u+k²n_layers²u=0|有限多層の仮想伝播。材料の実測による校正は未実施。
G07|structures|0|n_eff(ω,k) 未同定|有効媒質の微視的モデルと因果・受動性の検査が必要。関連する仮想多層のみ実行可能。
G08|network|2|δn(ρ), v_el(E,ρ)|仮定値を用いた密度・弾性スケール比較。反射率の実験順位は未確定。
H01|clocks|3|dτ=dt √(1−r_s/r)|静的Schwarzschild外部と無限遠の比較、テスト時計。
H02|clocks|3|dτ/dt=√(1−β²)|重力場と等速運動は別の比較。目標時間差から速度を逆算。
H03|clocks|2|y∝nᵢnⱼ Δhᵢⱼ/[2(1−k·n)]|光リンクの送受信時差を含む一次応答。平行方向の極限は有限。
H04|clocks|2|y_ab(t), a,b∈1..4|非共面4時計・6リンクの仮想観測。
H05|network|2|max σ_min(H)|3配置を同一リンク雑音の仮定で比較。配置の連続最適化は未実施。
H06|network|2|ĥ=H⁺y|既知方向・無雑音の2偏極逆推定。特異な配置を記録。
H07|network|1|hᵀᵀ=h₊e₊+h×e×|同方向2偏極の重ね合わせ。非線形重ね合わせを仮定しない。
H08|clocks|3|r_s/r=1−(1−ε)²|1%、0.1%、0.001%遅い静的時計。比較基準を明示。
H09|network|1|R₀ᵢ₀ⱼ∝−ḧᵢⱼ/(2c²)|曲率の一次効果と二次の平均エネルギーを区別。
H10|clocks|1|g_tt と比較世界線が必要|正質量による静的赤方偏移を計算。波の蓄積が時計を加速する解は未取得。"""

REFS={"A":["Peters","PREM"],"B":["GWTC","PSD","cal","PE"],"C":["scalar"],"D":["scalar","Peters"],
      "E":["scalar"],"F":["scalar"],"G":["elastic","superfluid","superconductor","Peters"],"H":["clock","doppler"]}
URLS={"Peters":"https://doi.org/10.1103/PhysRevD.9.2207","PREM":"https://doi.org/10.1016/0031-9201(81)90046-7",
      "GWTC":"https://gwosc.org/GWTC-1/","PSD":"https://dcc.ligo.org/LIGO-P1900011/public",
      "cal":"https://dcc.ligo.org/LIGO-P1900040/public","PE":"https://dcc.ligo.org/LIGO-P1800370/public",
      "scalar":"https://doi.org/10.1017/CBO9781139644181","elastic":"https://doi.org/10.1088/1475-7516/2024/07/028",
      "superfluid":"https://doi.org/10.1103/PhysRevA.107.033327","superconductor":"https://doi.org/10.1016/j.physe.2009.06.056",
      "clock":"https://doi.org/10.1126/science.1192720","doppler":"https://doi.org/10.1007/BF00762449"}

def items():
    source=(ROOT/"docs/RESEARCH_BACKLOG.md").read_text()
    formal=re.findall(r"^\| ([A-H]\d\d) \| ([^|]+?) \| ([◎○△]) \|$",source,re.M)
    assert len(formal)==74
    descriptions={}
    for ln in ROWS.splitlines():
        ident,kind,state,rest=ln.split("|",3)
        # The delimiter after the formula is the last one (formulas can use absolute bars).
        formula,note=rest.rsplit("|",1)
        descriptions[ident]=(kind.split(":")[0],kind.partition(":")[2],int(state),formula,note)
    assert set(descriptions)=={i for i,_,_ in formal}
    result=[]
    for ident,title,feas in formal:
        family,shape,state,formula,note=descriptions[ident]; group=ident[0]
        core="Earth GW" if group in "AB" else "Wave Optics" if group in "CDEF" else "Relativity & Materials"
        result.append(dict(id=ident,title=title,feasibility=feas,core=core,kind=family,
                           preset={"shape":shape} if shape else {},status=STATES[state],formula=formula,
                           note=note,source=KIND_SOURCE[family],refs={n:URLS[n] for n in REFS[group]}))
    from .phase_ii import candidates
    from .curvature import candidates as curvature_candidates
    return result+candidates(STATES)+curvature_candidates(STATES)

KIND_SOURCE = {"orders":"experiments/curvature.py","curvature":"experiments/curvature.py","brill":"experiments/curvature.py","bulk_response":"experiments/matter_conversion.py","gw_power":"experiments/matter_conversion.py","storage":"gph/wave_optics_engine/capacitor.py","storage_scan":"gph/wave_optics_engine/capacitor.py","earth":"gph/earth_gw_core/prem.py","earth_tests":"gph/earth_gw_core/diagnostics.py",
 "baseline":"experiments/check_baseline.py","ranking":"gph/earth_gw_core/catalog.py",
 "population":"experiments/suite.py","observed":"gph/earth_gw_core/observation.py",
 "field":"gph/wave_optics_engine/helmholtz.py","bench":"experiments/suite.py",
 "compare":"experiments/suite.py","structures":"gph/wave_optics_engine/auxiliary.py",
 "guide":"gph/wave_optics_engine/design.py","dispersion":"gph/wave_optics_engine/time_domain.py",
 "clocks":"gph/relativity_mat_core/models.py","network":"gph/relativity_mat_core/network.py",
 "resonance":"gph/wave_optics_engine/ring.py"}
