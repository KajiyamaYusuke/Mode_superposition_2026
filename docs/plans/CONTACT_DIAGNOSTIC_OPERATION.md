# B'接触診断の運用と出力時刻

## 入力設定

`contactAPSections = 136` を既定値とする。136は2026-12-18の実メッシュ静的収束試験で選定した値であり、従来の68を明示指定することもできる。

```
contactMethod = projected_z_3d
contactAPSections = 136
contactDiagnosticInterval = 1
```

`contactDiagnosticInterval` は0以上の整数。時間積分のループ番号`n`（0始まり）に対して以下のように動作する。

| 設定 | 詳細診断を実行するstep |
| --- | --- |
| 0 | 実行しない。contact_summary.csvは生成しない |
| 1（既定） | 全step（従来仕様） |
| 5 | 0, 5, 10, 15, … |
| 正の整数 K | `n % K == 0` |

最後のstepも同じ条件で選ぶ。通常出力ディレクトリを再利用して0に設定した場合は、以前のcontact_summary.csvを残さない。明示的な `initialGeometryOnly=1` は時間積分とは独立した初期形状診断であるため、従来どおり初期接触・流路のCSVを出力する。

接触反復、採用荷重、残差、Newmarkによる再計算、流体更新、放射音圧および既存出力の間隔はこの設定に依存しない。B'では最終予測形状に対する固定z範囲、AP順序、有限性、投影法線、求積点の荷重・重みなどの数値ガードが毎step必要である。詳細診断を行うstepでは従来のdiagnosticOnly評価にガードを含め、その他のstepでは同じ接触カーネルの検査経路でガードのみを実行する。検査経路では詳細量の集計、観察用節点荷重の配分、CSV出力を省く。異常時の停止と座標保存は維持する。

Timing Summaryの `contactDiagnostic`（変数 `time_contactDiagnostic`、ms）には、指定stepのdiagnosticOnly再評価（数値ガードも含む）とcontact_summary.csvの行出力を含める。`contactValidation`（ms）は、詳細診断を省いたstepのB'最終予測形状検査を測る。いずれも `calcDis`（接触反復中の採用荷重計算）とは別であり、`for all` に加算する。両項目の合計が最終予測形状の検査・詳細診断に費やした時間になる。

## contact_summary.csv の時刻

時間刻みをdt、ループ番号をnとする。ループ冒頭の形状を確定状態 `t_n = n * dt` と呼ぶ。

1. 確定形状で流路断面と流体荷重を計算する。
2. 流体荷重を固定した接触反復から採用された接触荷重を得る。
3. 採用荷重でNewmarkの最終再計算と全節点変位・速度の再構築を行う。
4. 必要なstepで最終予測形状をdiagnosticOnlyで再評価し、状態確定前にcontact_summary.csvへ記録する。
5. `State::uf2u()` により状態を確定する。

CSVの `step` はn、`time_s` は従来どおり `(n+1)*dt`（予測先の公称時刻）である。

- `iterations`、`stop_reason`、`force_residual`、`penetration_residual_m` は接触反復の停止時の情報。
- `max_penetration_m`、XYZ反力、面積・法線・仕事率等の集約値は最後に採用された接触荷重の評価時の予測形状に対応する。
- `observed_max_penetration_m` は採用荷重による最終再計算後の予測形状の診断値。採用段階の貫入と少し異なる場合がある。
- B'の `grid_low_mm`、`grid_high_mm`、`dz_mm` は観察に実際に使った固定z積分範囲。接触反復がある場合は当該stepの固定範囲を再利用する。`ncont=0` の場合は確定形状と最終予測形状から診断専用の範囲を生成するため、共通z範囲があればグリッド値が出力される。この場合は採用接触荷重がなく、反復数は0、従来のstop_reasonはlimitとなる。legacy_same_jにはB'の物理z積分グリッドがないため、従来どおりグリッド値は0となる。

最終ループ（n=nstep−1）には既存のState::mode2ufおよびmode2ufSurfaceの範囲チェック（step >= nSteps）が適用される。最後の再構築要求n+1=nstepはスキップされ、それ以前の節点予測座標・速度が使われる。この行のtime_sは従来の公称時刻であり、節点形状を新たにnstep時点まで再構築したという意味ではない。最終ステップの条件と時刻ラベルは今回変更していない。

## 既存出力の時刻

| 出力 | 時刻ラベル・間隔 | 参照状態 |
| --- | --- | --- |
| displace.dat、displace_xy.dat | time_s = n*dt、n % 5 == 0 | 接触反復前の確定節点変位（剛体回転後の基準座標からの差） |
| area.dat、section_x.dat、gap_cubed.dat、separation.datの幾何量 | step = n、n % 5 == 0 | 確定形状から計算した流路断面・分離位置 |
| pressure.dat、pressure_vt.dat、airflow_vt.dat、separation.datの圧力 | step = n、n % 5 == 0 | t_nの流体更新後の値。確定形状の流路情報を使って音響状態を1回更新した結果 |
| acoustic_trace.csv（有効時） | step = n、time_s = n*dt、全step | 同じ流体更新の直後の音響・流量情報 |
| pressure_schedule.csv（非legacy_cosine時） | step = n、time_s = n*dt、nwrite間隔と最終step | t_nで使用された圧力指令値と係数 |
| glottal_methods.csv（有効時） | step = n、time_s = n*dt、全step | 同じ流体更新での流路・分離・圧力回復情報 |
| radiation_acoustics.csv（有効時） | step = n、time_s = n*dt、全step | 構造確定後に記録するが流体量はt_nの流体更新後の値。口唇流量の時間差分もこのサンプル列に対応する |
| test_sound.wav、lip_flow.wav、radiated_sound.wav（有効時） | サンプルn、計算間隔dt、WAVヘッダ周波数round(1/dt) Hz | 同じt_nの流体更新後の出口圧力・口唇流量・放射圧 |

contact_summary.csvと同じstep番号のdat行はこのように参照する構造状態が異なる。例えばstep=5のdatは確定形状t_5、接触診断は5→6の反復・予測先を参照する。既存出力の時刻を変更せず、この区別を使って照合する。通常のVTUは有効時に状態確定後の形状を保存する（ファイル番号は出力連番）。初期形状診断CSVおよびacoustic_coefficients.csvは初期状態・初期係数の出力である。

## 初期開口のgap定義

manifestの `initial_opening_anterior_paired_gap_after_mm`、`initial_opening_posterior_paired_gap_after_mm` は前端・後端で左右の材料格子iを対応させ、各側の端jにある点の `y_R-y_L` を求めて、その最小値を保存する。回転後には対応点のx、特に物理zが一致するとは限らない。回転前の `*_gap_before_mm` も同じ対応点方式である。

B'の共通物理z断面におけるギャップは、左右の材料格子を独立に補間して、同じ物理(x,z)における内側面の `g_y = y_R(x,z) - y_L(x,z)` を求める。共通法線nに沿ったギャップは `g_n = g_y * n_y` であり、貫入は `max(0, -g_n) * 1e-3` m とする。paired_gapは端の材料点対応量、共通物理断面のgapは同一物理位置での開閉量である。初期の流路面積は現代流路の共通物理x断面における正のギャップのz積分を使用する。
