# GPH — Gravitational Prism Hypothesis

**重力プリズム仮説 | 重力波コンデンサー・エネルギー利用に向けた公開研究**

着想・提唱：**Eugene Numata**  
研究開始：2026-12-18  
[English README](README.en.md) · [研究理念](RESEARCH_VISION.md) · [98研究項目](RESEARCH_BACKLOG_98.md) · [参加方法](CONTRIBUTING.md)

> 重力波を、観測する対象から利用可能なエネルギーへ変えられるか。
>
> Can gravitational waves be captured, stored as waves, released, and ultimately used as an energy resource?

**研究段階：探索的仮説・数値実験。重力波の人工的な蓄積、制御放出、実用発電、時間制御は未実証です。** 本プロジェクトは査読済み論文ではありません。着想は Eugene Numata によるもので、数式整理・コード・文書作成にはAI支援を利用しています。

**Phase V　位相を揃える条件と必要質量**　[研究報告書](docs/PHASE_V_REVIEW_JA.md) · [比較図](results/phase_v/mass.png) · [計算結果と実行記録](results/phase_v/)

**Phase IV　質量分布による重力波の集束**　[研究報告書](docs/PHASE_IV_REVIEW_JA.md) · [比較図](results/phase_iv/comparison.png) · [計算結果と実行記録](results/phase_iv/)

## 1. 研究の本来の目的

光学のプリズム、レンズ、光ファイバー、共振器に着想を得て、重力波の伝播を制御する物理的条件を探究する。中心となる構想は **Gravitational-Wave Capacitor（重力波コンデンサー）**：重力波そのものを波として捕捉・保持し、必要に応じて放出できるかを調べる仮想的なエネルギー蓄積器である。電気コンデンサーと同じ原理を意味しない。

地球を天然の巨大なプリズムと見立てる観測研究は、伝播特性を調べるための第一歩であり、最終目的ではない。発電については、波の直接蓄積と、機械振動を介した間接的なエネルギー変換を区別して研究する。

```mermaid
flowchart TD
    A[重力波の観測・物質応答] --> B[分散・伝播制御]
    B --> C[導波・集束]
    C --> D[重力波コンデンサー: 捕捉・保持・放出]
    D --> E[エネルギー変換・利用]
    A --> F[機械共振器による間接変換]
    F --> E
    D --> G[時空への作用・固有時間の研究]
```

各矢印は研究上の接続候補であり、成立を保証する因果関係ではない。通常物質との結合が極めて弱いことが主要な障壁である。現時点で実用的な重力波発電を可能にする機構は確認されていない。

## 2. オープンサイエンス方針

- 仮説、数式、コード、実験条件、ログ、否定的結果を可能な限り公開する。
- 仮説の肯定ではなく、成立・不成立の条件を明らかにする。
- 理論値、仮想媒質、観測データ、実証を混同しない。
- 再現、批判、反証、先行研究の指摘、共同研究を歓迎する。
- 訂正は履歴に残し、研究結果の根拠を追跡可能にする。

公開リポジトリであることと再利用許諾は別である。ライセンスは未決定であり、公開自体が自由な再配布・改変の許諾を意味するわけではない。第三者データ・コードの条件も尊重する。

## 3. 現在の研究成果

### 公開済み v0.5

| 研究 | 結果 |
|---|---|
| 合成信号の注入・回収 | 白色ノイズ1,600試行、設計PSD近似1,600試行、合計3,200試行 |
| 帯域による縮退 | 固定SNR 20、白色ノイズで30–300 Hzと80–120 Hzの推定誤差比 約35.8 |
| 有色ノイズの影響 | 同一SNR・30–300 HzでFisher推定誤差 約45.4%増加 |
| 地球透過分散の参考値 | 均一密度・100 Hzの試験モデルで A ≈ 1.56 × 10⁻⁸ Hz |
| 推定精度との隔たり | 設計PSD近似・SNR 100の1σ ≈ 3.16 Hz、参考値の約2.02億倍 |
| GW170817の幾何学 | H1 約11,261 km、L1 約9,293 km、V1 0 kmの地球内部通過距離 |

地球の参考値はPeters（1974）の限定的モデルを単純外挿したものであり、実地球の厳密な予測ではない。1σは検出限界や実測上限ではない。後続のGW170814実測strain解析は固定条件での診断段階であり、地球分散の検出や観測上限の確立には至っていない。

詳細・数式・参考文献：[v0.5研究ノート（旧READMEの保存版）](RESEARCH_V0.5.md)

### 統合した研究結果

- GWTC-1の11事象を比較し、仮定した指標でGW170817のH1–L1が1位だった。[観測解析と制限](docs/REVIEW_JA.md)
- 100 Hzの仮想媒質では、同じ開口への集束で円錐型が両螺旋型を上回った。[否定的結果と比較条件](docs/E05_E08_NEGATIVE_RESULT.md)
- 別の保持実験では、方形殻が4形状中最大となり、48点/基準波長で約90 ms後に3.74%を保持した。64条件中、保持率10%と負荷への放出効率50%を同時に満たしたものは0件。単一モードQの採択も0件だった。[格子・境界・対照試験](docs/CAPACITOR_REVIEW_JA.md)
- 共振棒の定常モデル（898.85 Hz、ひずみピーク10⁻²¹）では負荷出力4.79×10⁻²⁴ W。0.1 sチャープで取り出す量は1.30×10⁻²⁹ J。仮定した制御・冷却を含む定常収支は約−1.001 Wだった。[Phase IIの条件と収支](docs/PHASE_II_REVIEW_JA.md)

- 100 Hzの単一偏極で、ひずみに対する潮汐曲率の指数は1、短波平均した背景の曲率源は2となった。真空のBrill波は初期制約を解き、崩壊と閉じ込めの時間発展は未検証。[時空曲率とGeon](docs/CURVATURE.md)

各研究IDの検証状態と実行記録は[研究索引](results/research_index.csv)から追跡できる。

## 4. 研究ロードマップ — 98項目

| ID | 分野 | 件数 |
|---|---|---:|
| A | 地球型重力プリズム | 10 |
| B | 実測データ解析 | 10 |
| C | 重力波の波動光学 | 12 |
| D | 重力ファイバー | 8 |
| E | 螺旋・集束器 | 8 |
| F | 重力波コンデンサー | 8 |
| G | 重力波応答材料 | 8 |
| H | 時空・固有時間 | 10 |
| I | 現実の物質応答・エネルギー変換（Phase II） | 14 |
| L | 非線形重力波と時空への逆反応 | 10 |
| | **合計** | **98** |

[全研究項目と3コア構成](RESEARCH_BACKLOG_98.md) 。98は研究候補の総数であり、完了数ではない。

仮想装置に必要な物質応答を逆算する研究と、既知の物理で許される応答を計算する研究を並行する。ウェーバー・バー等の共振型検出器を基準とした吸収断面積、有限時間信号、電気負荷、制御・冷却を含む正味収支を検討する。仮想的な屈折率増幅は物理値と区別する。

## 5. 再現実験（公開済み v0.5）

Python 3、NumPy、SciPyが必要。

```bash
git clone https://github.com/EugeneNumata/gravitational-prism-hypothesis.git
cd gravitational-prism-hypothesis
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python gph_01e.py --trials 200 --seed 20261218
python gph_01e_colored.py --trials 200 --seed 20261218
python geometry.py
```

保存ログ：[白色](gph_01e_results.txt) · [有色](gph_01e_colored_results.txt) · [幾何学](geometry_results.txt)。ライブラリのバージョンや実行環境により数値の末尾や最適化結果が異なる可能性がある。

GPH Laboratoryでは、98項目と保存済み30実験を静的HTMLで公開閲覧できる。再計算は手元のPython環境で実行する。環境構築・データ復元・静的版の生成は[起動と再現手順](docs/LABORATORY.md)、入力の出典は[データと謝辞](docs/DATA_SOURCES.md)を参照。

## 6. 参加・引用

[GitHub Issues](https://github.com/EugeneNumata/gravitational-prism-hypothesis/issues) で、物理的な誤り、既存研究、再現結果、否定的結果、改善提案を歓迎する。詳しくは [CONTRIBUTING.md](CONTRIBUTING.md)。引用情報は [CITATION.cff](CITATION.cff) を参照し、可能なら対象コミットも明記する。

## 7. 研究資料

- [RESEARCH_VISION.md](RESEARCH_VISION.md) — 本来の研究目的・蓄積器・発電への展開
- [RESEARCH_V0.5.md](RESEARCH_V0.5.md) — 初期公開時の研究ノート（原文保存）
- [RESEARCH_BACKLOG_98.md](RESEARCH_BACKLOG_98.md) — A〜IとLの研究候補
- [RESEARCH_UPDATE_2026-12-18.md](RESEARCH_UPDATE_2026-12-18.md) — 次期研究の報告と限界
- [GWOSC](https://gwosc.org/) — 公開重力波観測データ

**Science belongs to everyone.** — 知識の共有と検証を通じて、未知を研究する。
