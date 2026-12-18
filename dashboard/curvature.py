"""User-supplied L identifiers. State refers only to the scope in the note."""
import re
from gph.common.experiment import ROOT

SOURCES = {
    'Isaacson II': 'https://doi.org/10.1103/PhysRev.166.1272',
    'Zhang et al.': 'https://doi.org/10.1016/j.physletb.2017.07.050',
    'Christodoulou': 'https://arxiv.org/abs/0805.3880',
    'Horowitz & Santos': 'https://arxiv.org/abs/1408.5906',
    'Brill data': 'https://doi.org/10.1103/PhysRevLett.131.181401',
    'Clock link': 'https://doi.org/10.1007/BF00762449',
}

SCOPES = [
    (3,'F = c³ω²h²/(32πG)','単一偏極の周期平均。局所静止系と波長より長い平均化区間を指定。','Isaacson II'),
    (3,'⟨ḣᵢⱼḣᵢⱼ⟩ ∝ |e₁ + e₂ exp(iφ)|²','TT二波の縞と縞平均を区別。局所の二次量は規約依存。','Isaacson II'),
    (2,'|R₀ₓ₀ₓ| = ω²h/(2c²)','一定パワーの光線束に指定した利得。レンズの成立条件は未解。','Zhang et al.'),
    (3,'Tᵃᵇ = Σ (F/c) ℓᵃℓᵇ','方向ごとの短波平均を加算。無跡性とエネルギー流を検査。','Isaacson II'),
    (2,'R̄ᵃᵇ = 8πG Tᵃᵇ/c⁴','幾何光学極限での平均曲率源と測地線束の膨張率を評価。','Isaacson II'),
    (2,'X″ = ±h F″ X/2','厳密平面波での測地線応答の高次項。波同士の非線形衝突は未計算。','Zhang et al.'),
    (1,'dθ/dλ = −θ²/2 − σₐᵦσᵃᵇ − Rₐᵦkᵃkᵇ','無回転の光線束。入射波による崩壊の原著を参照。自己集束の時間発展は未計算。','Christodoulou'),
    (0,'ℒ_K g = 0','AdSでの螺旋対称性を持つ既報解を参照。Geonの構成・安定性は未検証。','Horowitz & Santos'),
    (2,'Δψ = −ψ(q,ρρ + q,zz)/8','Brill波の真空初期値のみ。臨界振幅は引用値。崩壊時刻・閾値は未再現。','Brill data'),
    (2,'y = Δν/ν, |δt| = |y|/ω','横方向1000 kmの片道時計リンク。固有時間の永続的な変化は未確定。','Clock link'),
]


def candidates(states):
    text = (ROOT/'docs/CURVATURE.md').read_text()
    names = dict(re.findall(r'^\| (L\d\d) \| ([^|]+) \|$', text, re.M))
    result = []
    for i, (state, formula, note, source) in enumerate(SCOPES, 1):
        ident = f'L{i:02d}'
        kind = 'brill' if i in (7,8,9) else 'curvature'
        result.append(dict(id=ident, title=names[ident], core='Relativity & Materials',
                           kind=kind, preset={}, feasibility='研究候補', status=states[state],
                           formula=formula, note=note, source='experiments/curvature.py',
                           refs={source:SOURCES[source]}))
    return result
