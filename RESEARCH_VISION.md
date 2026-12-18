# GPH — Research Vision / 研究理念と到達目標

**Gravitational Prism Hypothesis（重力プリズム仮説）**  
着想・提唱：Eugene Numata  
初期構想：2026年12月18日  
位置づけ：長期研究構想・未検証仮説（AI支援による文書化）

> **Can gravitational waves be captured, guided, concentrated, stored, and released in a controlled manner?**
>
> 重力波を、通過するだけの現象から、捕捉・誘導・集束・蓄積・放出を制御できる対象へと変えることは可能か。

## 1. 本来の研究目的

GPHの中心的な着想は、光学におけるプリズム、レンズ、光ファイバー、共振器に相当する伝播制御を重力波に対して実現できるか、という問いである。

特に重視するのは、重力波をコンデンサーのように蓄積し、必要に応じて取り出すという構想である。本研究ではこの仮想装置を「重力波コンデンサー（Gravitational-Wave Capacitor）」と呼ぶ。これは機能上の比喩であり、電気コンデンサーと同じ原理を主張するものではない。波そのものの保持という観点では、光共振器や波動エネルギー蓄積器がより近い比較対象となる。

地球を巨大な天然の重力プリズムと見立てる観測研究は、伝播特性を検討するための第一段階であり、研究全体の最終目的ではない。

## 2. 長期研究ロードマップ

```mermaid
flowchart TD
    A[重力プリズム: 分散・伝播特性] --> B[重力ファイバー: 導波・経路制御]
    B --> C[ほら貝型集束器: 捕捉・集束]
    C --> D[重力波コンデンサー: 蓄積・保持・放出]
    D --> E[時空への作用と固有時間の検証]
```

上図は研究上の構想を表す。各段階は独立した物理的検証を要し、前段階の成立が次段階の成立を保証するものではない。

| 研究領域 | 到達目標 | 主な検証対象 |
|---|---|---|
| 重力プリズム | 周波数・位相・伝播方向の制御可能性を調べる | 分散、散乱、回折、物質応答 |
| 重力ファイバー | 重力波を所定の経路に誘導できる条件を求める | 導波モード、閉じ込め、伝播損失 |
| ほら貝型集束器 | 螺旋構造による捕捉・集束の利点を検証する | 位相整合、開口、回折、エネルギー収支 |
| 重力波コンデンサー | 波としてのエネルギーを保持し、制御して放出できる条件を求める | 捕捉効率、保持時間、共振、漏洩、出力制御 |
| 時空・固有時間 | 保持された波の時空への作用を調べる | 計量、逆反応、時計間比較、因果律 |

## 3. 重力波コンデンサーの暫定モデル

捕捉・保持・放出を区別する現象論的なエネルギー収支モデルを考える。

$$
\frac{dE}{dt}=\eta P_{\mathrm{in}}-\frac{E}{\tau_{\mathrm{loss}}}-P_{\mathrm{out}}.
$$

- $E$：仮想蓄積領域に保持された波のエネルギー（J）
- $P_{\mathrm{in}}$：入射重力波パワー（W）
- $\eta$：捕捉効率（0〜1）
- $\tau_{\mathrm{loss}}$：制御放出を除くエネルギー損失の時定数（s）
- $P_{\mathrm{out}}$：制御された出力パワー（W）

一定の入力、一定の捕捉効率・損失時定数、初期蓄積量ゼロ、制御放出なしを仮定すると、

$$
E(t)=\eta P_{\mathrm{in}}\tau_{\mathrm{loss}}\left(1-e^{-t/\tau_{\mathrm{loss}}}\right).
$$

定常状態では、

$$
E_{\infty}=\eta P_{\mathrm{in}}\tau_{\mathrm{loss}}.
$$

単一の弱減衰共振モードを仮定する場合、エネルギー減衰時定数と共振器のQ値の関係は

$$
Q=\omega_0\tau_{\mathrm{loss}}=2\pi f_0\tau_{\mathrm{loss}}.
$$

これらは仮想装置の必要条件を評価するためのモデルであり、重力波を閉じ込める物理機構や装置の存在を導出したものではない。入力結合、出力結合、内部損失は実際の共振器では相互に制約され得る。重力波のエネルギーについても、一般相対論では局所的な定義に注意が必要であり、弱場・短波長近似等の適用範囲を明示する。

また、重力波のエネルギーを物質の振動や電磁エネルギーへ変換して保持することと、重力波そのものを波として閉じ込めることは異なる。GPHの中心的な目標は後者であり、前者は別の比較研究とする。

## 4. 固有時間への作用

長期的な動機の一つは、蓄積された重力波が時空に与える影響を利用し、基準となる時計との間に制御可能な固有時間差を生じさせられるかを調べることである。

計量の符号規約を $(-,+,+,+)$ とすると、時間的世界線に沿った固有時間は

$$
d\tau^2=-\frac{1}{c^2}g_{\mu\nu}\,dx^\mu dx^\nu.
$$

時間経過の比較には、時計の世界線、基準時計、信号交換・同期手順を定義する必要がある。波の振幅やエネルギーを増やすだけで時計が速く進むとは限らない。重力波の蓄積による時間加速の成立は未検証であり、一般相対論に基づく計量と逆反応の解析が必要である。

## 5. 研究方法：順方向と逆方向

- **順方向**：既存物理学・公開観測データから、実際に許される伝播・物質応答・捕捉・保持の範囲を調べる。
- **逆方向**：所望の蓄積量・保持時間・放出効率・固有時間差から、必要な物理条件を逆算する。
- **比較**：両者の隔たりを定量化し、技術的制約と物理的制約を区別する。

仮想屈折率によるスカラー波シミュレーションは装置の条件探索に利用できるが、実在する重力波のテンソル性や物質との相互作用を実証するものではない。仮想モデル、一般相対論に基づく計算、観測結果は明確に区別する。

## 6. 現在の研究と長期目標の関係

初期公開版 v0.5 では、地球透過による仮想分散の感度研究、合成データによる数値実験、GW170817の幾何学的通過経路計算を扱った。詳細は [README.md](README.md) を参照。

地球透過分散の検出が困難であることは重要な制約だが、それだけであらゆる重力波制御機構の成立・不成立が決まるわけではない。同時に、別の制御機構が存在するという証拠にもならない。

重力波の人工的な捕捉・導波・集束・蓄積・制御放出、ならびにそれを用いた固有時間制御は、本研究ではいずれも実証されていない。

## 7. 成功と不成立の判定

研究の目的は仮説の肯定ではなく、その成立条件と限界を明らかにすることである。

- 数理モデルの次元、符号、保存則、適用条件を確認する。
- 数値計算では既知解との照合、格子収束性、エネルギー収支を確認する。
- 物質応答の仮定を独立した理論・実験によって検証する。
- 波としての保持を主張する場合、入射終了後の保持、漏洩、制御放出、エネルギー収支を区別して評価する。
- 実現に必要な条件が既存物理学・観測的制約と両立しない場合も、研究結果として記録する。

## English summary

The Gravitational Prism Hypothesis (GPH), proposed by Eugene Numata, explores whether gravitational waves could be captured, guided, focused, stored as waves, and released in a controlled manner. Its central engineering concept is a hypothetical gravitational-wave energy reservoir, informally called a **Gravitational-Wave Capacitor**. The term describes the intended function, not an established physical mechanism.

Using Earth as a natural test medium is an initial observational research direction, not the ultimate objective. The long-term program investigates the physical requirements for dispersion control, waveguiding, focusing, energy retention and controlled release, followed by an examination of possible effects on spacetime and relative proper time. Forward modeling and inverse requirements analysis are complementary approaches.

No artificial gravitational-wave storage or time-control mechanism has been demonstrated in this project. Synthetic simulations, conditional models, theoretical results and observational evidence must remain distinct. Negative results and physical limits are valuable research outcomes.

## 8. 追加到達目標：重力波エネルギーの利用 / Energy Harvesting

重力波コンデンサーを中心に、重力波から有用なエネルギーを取り出せる物理的条件を調べる。波として直接保持する方式と、機械共振器を介して電気エネルギーへ変換する間接方式を別々に評価する。実用発電を達成したという主張ではない。

入射流束、吸収断面積、有限時間の信号、変換損失、制御・冷却電力を考慮し、正味エネルギー収支と必要改善倍率を算出する。実在材料の物理値と数値実験用の仮想増幅は明確に区別する。

The additional energy-harvesting objective examines both direct wave storage and indirect conversion through mechanical resonators. Practical power generation is not demonstrated. The project aims to quantify physical limits, required improvements and net energy balance.

## 9. オープンサイエンス / Open Science

仮説・数式・コード・再現条件・否定的結果を可能な範囲で公開し、独立した検証、反証、批判、共同研究を歓迎する。公開の可否は第三者の権利と個人情報の保護を考慮する。再利用ライセンスは別途決定する。See [CONTRIBUTING.md](CONTRIBUTING.md).

## 10. 重力波エネルギーと時空への逆反応 / Gravitational-wave backreaction

入射波の伝播、エネルギーの集中、背景曲率の変化が相互に作用する条件を研究する。一次の潮汐、短波平均に基づく二次の曲率源、非線形な真空初期値を個別に検証し、持続性には時間発展と安定性を要求する。[L01〜L10](docs/CURVATURE.md)

Category L asks how concentrated gravitational radiation affects spacetime and its own propagation. The observables include relative acceleration, clock comparisons and curvature invariants. Self-confinement and controlled release remain open questions.
