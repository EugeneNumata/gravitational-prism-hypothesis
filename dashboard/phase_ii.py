import re
from gph.common.experiment import ROOT

SOURCES={
 "弾性体のテンソル応答":"https://doi.org/10.1088/1475-7516/2024/07/028",
 "局所分散式 5.74":"https://faculty.washington.edu/seattle/physics544/2011-lectures/thorne-GW.pdf",
 "Corning HPFS":"https://www.corning.com/media/worldwide/csm/documents/1e624b3034474193b5b00ea6f558dd3d2.pdf",
 "AURIGA":"https://doi.org/10.1088/1367-2630/16/8/085012","Schenberg":"https://doi.org/10.1038/s41598-023-43808-1",
 "超伝導薄膜理論":"https://doi.org/10.1016/j.physe.2009.06.056","超流動Fermi気体":"https://doi.org/10.1103/PhysRevA.107.033327"}
ROWS=[
 ("bulk_response","δTᵀᵀ=−M(ω)hᵀᵀ","等方性で偏極が独立。異方的な2偏極応力ブロックでは混合項が残る。"),
 ("bulk_response","M=μ−iωη, vₛ²=μ/ρ","公称材料値と仮定した粘性。緩和モデルの極・損失・分散積分を照合。"),
 ("bulk_response","n²−1=−16πGM/(c²ω²)","真空との差分場と80桁の層伝達行列で微小応答を照合。"),
 ("bulk_response","α_E=2k₀ Im(n)","シリカと6061-Oの公称せん断率。GWに対する測定値は未取得。"),
 ("bulk_response","R_model=1/(1+x²), κ=n_particle/(12m)","原著の理論内部の条件とスケーリングを照合。強反射率や実試料の応答は未同定。"),
 ("gw_power","F=½m_eff L_eff ḧ_mode","棒と球のモード重なり、定常波と有限チャープを比較。"),
 ("bulk_response","r_stack=r₁+t₁²r_next exp(2ikg)/(1−r₁r_next exp(2ikg))","四分の一波長層と全長を制限した薄層を比較。"),
 ("bulk_response","M_req=−(n_req²−1)c²ω²/(16πG)","過去64条件から符号も含めて必要な応力係数を逆算。"),
 ("gw_power","F_GW=c³ω²h_peak²/(32πG)","単偏極正弦波の周期平均。パルスには時間微分の二乗積分を使用。"),
 ("gw_power","P_abs=F_GW σ_abs","方向・偏極を含む吸収断面積。幾何面積は入射電力の参照面。"),
 ("gw_power","P_load=V_rms²/R_load","受動の電磁回路と圧電回路の比較。回路定数・冷却は例示入力。"),
 ("gw_power","P_net=P_load−P_control−P_cooling","5段階の正味目標出力、熱雑音、再放射、冷却と制御の必要倍率。"),
 ("gw_power","反射フラックス、機械仕事、負荷電力","直接方式の反射量だけから保持・回収効率は決まらない。"),
 ("bulk_response","gain_req=|δn_req|/|δn_phys|","同じ指標で要求値と材料値を比較。ゼロ分母・符号不整合を記録。")]
def candidates(states):
    text=(ROOT/"docs/PHASE_II_REGISTER.md").read_text()
    names=dict(re.findall(r"^\| (I\d\d) \| (.*?) \|$",text,re.M))
    assert len(names)==len(ROWS)==14
    result=[]
    for i,(kind,formula,note) in enumerate(ROWS,1):
        ident=f"I{i:02d}"
        refs=["AURIGA","Schenberg"] if kind=="gw_power" else ["弾性体のテンソル応答","局所分散式 5.74","Corning HPFS"]
        if i==5: refs=["超伝導薄膜理論","超流動Fermi気体"]
        result.append(dict(id=ident,title=names[ident],kind=kind,core="Relativity & Materials",preset={},
            feasibility="研究候補",status=states[1 if i==5 else 2],formula=formula,note=note,
            source="experiments/matter_conversion.py",refs={k:SOURCES[k] for k in refs}))
    return result
