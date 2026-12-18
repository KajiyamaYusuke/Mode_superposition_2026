# Codex実装指示書：主ピーク対応3%流量下降Jitterの複数run一括解析

- 作成日：2026-11-08
- 目的：既存の **`peak-associated-closure` の「主ピーク対応・局所ピーク流量3%下降」**を変更せず、複数の声帯振動計算結果に対して**パス一覧だけで一括実行し、条件ごとの数値と条件間の比較結果を得る**。
- 対象：C++シミュレーションではなく **Pythonの既存後処理**。新しい「ソルバ」や物理計算の変更・再計算は不要。
- 基本時間窓：`[0.50, 1.00)` s（ケース別指定を可能にするが、比較表では窓が異なるケースを明示）。
- **最優先：既存の3%イベント定義・主ピーク選択・Jitter計算を不変とし、バッチ化はその薄いラッパーとして実装する。**

## 0. 最初に確認すること

1. ローカルの `AGENTS.md`、`git status --short`、`tools/analyze_airflow_metrics.py` の最新版、および利用できる既存テストを確認する。GitHub上の古いコードで作業中のローカル変更を上書きしない。
2. 直近の `peak-associated-closure` 実装とその出力レポート／`selection_rules.md`／`results/comparison.csv` を読む。実体がないファイル名を憶測で利用せず、必要な関数や引数は現物から決定する。
3. `manual_run_archive` の入力データは最優先保護。現在の `analysis_runs/jitter_all_events_20261107/` および既存レポートは非改変。追加の大規模クリーンアップや移動は不要。
4. 現在のユーザー依頼は **「バッチ処理用Pythonコードの実装」**。新しい剛性条件の入力パスはまだ指定されていないため、勝手にケースを列挙したり追加シミュレーションをしない。実装・合成テスト・既存2ケースでの回帰動作確認までで完了とする。

## 1. 主解析法の固定：主ピーク対応3%下降

**新コード内でピーク検出・到達判定を再実装しない。既存の `--tracking-method peak-associated-closure` と同じコア関数を呼ぶ。** 必要なら単一runの処理を関数化してCLIとバッチ双方で共有する（旧CLIの出力・仕様は保つ）。

以下は現行レポートで確定した主方法であり、**変更禁止**：

- 局所ACFによる `T0(t)` 推定：100 ms窓、20 ms hop、60–400 Hz（ソース上で実定義を確認）。ACFは探索スケール用で、算出周期を強制補正しない。
- 予測周期に基づく半開探索領域の中で、既存の**局所振幅に対するprominence 10%、上下振幅10%、既存MAD床**を満たす流量極大を検出。領域内で最大prominenceの候補を主ピークとする（同点処理も既存どおり）。副ピークは記録するが、新しい主3%列へ混入させない。
- 主ピークのraw最大サンプルから**次の主ピーク直前までの実下降系列**を探索。3%閾値は **その主ピークの `0.03 × Upeak`（0流量基準）**。谷からの振幅3%ではない。
- 実際の2サンプル間の**下降交差**から線形補間で到達時刻を得る。主枝内に0到達があればその最初の0までの最後の3%下降交差、0未到達なら区間内の最初の実測全体最小点までの最後の3%下降交差を選ぶ、という**既存の選択規則を厳守**。詳細は実コードの `selection_rules.md` を正本として確認する。
- 3%へ未到達なら当該主ピークの3%イベントは**なし**。次の実到達時刻との長い間隔を**1間隔として採用**。仮イベント挿入、周期へのスナップ、長短間隔の除外・分割、segment分断、最長区間限定は禁止。
- `t_i` は `[start,end)` 内の全採用3%イベントを時刻順に並べた列、`T_i=t_{i+1}-t_i`。Jitter local、RAP、PPQ5の計算式・端点の扱い・分母・項数は旧 `peak-associated-closure` を**変更しない**。
- 「主ピーク対応0到達」「10%下降」「副ピーク込み」などは既存処理から得られるなら**参考値として出力可能**だが、新バッチの主比較は**3%**。新機能を理由にこれらの既存計算を変更しない。

## 2. バッチ入力：CSV manifestを標準、パス直接指定も可能

### 2.1 `--manifest` を推奨

新CLI（例：`tools/batch_analyze_airflow_jitter.py`）はCSV一覧を受け取る。標準ライブラリ `csv` で読み、不要な外部依存を追加しない。**1行=独立した計算run**。推奨列は次のとおり：

| 列 | 必須 | 意味 |
|---|---|---|
| `case_id` | 必須 | 出力ファイル名のキー。空白/重複/パストラバーサル禁止。 |
| `flow_path` | `run_path` といずれか必須 | 実際の `airflow_vt.dat` へのパス。 |
| `run_path` | `flow_path` といずれか必須 | `snapshot/dat/` またはrun snapshot等のディレクトリ。実在ファイルを厳密に探索し、曖昧ならエラー。 |
| `area_path` | 任意 | **同じrun**の `area.dat`。省略時は `flow_path` と同じ `dat` ディレクトリにあるものだけ自動検出。 |
| `stiffness_ratio` | 任意（比較時推奨） | ユーザーが指定する剛性比。名称から勝手に意味や値を推定しない。 |
| `pressure_pa` | 任意（比較時推奨） | 声門下圧。条件の違う圧力を同一系列として接続しない。 |
| `label` | 任意 | グラフ・レポートの人間可読名。 |
| `dt_s` | 任意 | 計算の1 step当たり秒数。省略時はCLIの `--dt 1e-5`、実データのstepと保存strideを検証。 |
| `start_s`,`end_s` | 任意 | 省略時 `[0.50,1.00)`。条件が異なる場合、比較表・図で別群とする。 |
| `notes` | 任意 | 任意の実験メモ。数値処理には使わない。 |

CSV内相対パスは**リポジトリルートから解決**すると明記・統一する。絶対パス（WSL/Linux）も許可し、スペース・非ASCIIを含むパスに対応。`flow_path`と`run_path`が両方入った場合はエラーとする。存在する各ケースを開く前にファイル種別・列・時間を検証する。

例（ユーザーは必要なrunを増やすだけでよい）：

```csv
case_id,flow_path,area_path,stiffness_ratio,pressure_pa,label,dt_s,start_s,end_s,notes
r0p25,analysis_runs/manual_run_archive/r0p25_P900/snapshot/dat/airflow_vt.dat,analysis_runs/manual_run_archive/r0p25_P900/snapshot/dat/area.dat,0.25,900,r=0.25,1e-5,0.50,1.00,reference
r0p30,analysis_runs/manual_run_archive/r0p30_P900/snapshot/dat/airflow_vt.dat,analysis_runs/manual_run_archive/r0p30_P900/snapshot/dat/area.dat,0.30,900,r=0.30,1e-5,0.50,1.00,reference
```

例の2行は既存回帰用であり、**新しい計算ケースはユーザーのパス指定があるまで作らない**。剛性比が「左右Bodyヤング率比」か他の物性比かなどはユーザー記載のメタデータとして扱い、推測で材料条件へ変換しない。

### 2.2 複数のパスを直接渡せる簡易モード

```bash
python3 tools/batch_analyze_airflow_jitter.py \
  --paths /path/to/run1/snapshot/dat /path/to/run2/snapshot/dat \
  --dt 1e-5 --start 0.50 --end 1.00 \
  --out-dir analysis_runs/jitter_batch_20261108/my_batch
```

こちらではパスごとに一意の`case_id`を安全生成し、結果の順番は入力順に保つ。剛性比・声門下圧を推定して埋めず、`NA`で記録する。数値と剛性比を横軸にした正式比較にはCSV manifestを推奨する。`--manifest`と`--paths`の同時指定は拒否。

## 3. バッチ処理の挙動と失敗時の安全性

1. manifestを読み、全行の重複ID・パス解決・ファイル存在・フォーマット・step単調性・時刻窓を**事前検証**して一覧表示（`--dry-run`対応）。
2. ケースごとに**既存peak-associated-closureの単一run解析関数**を呼び、同じ設定・規則で3%イベントと指標を得る。新しい独立検出器やACF実装は作らない。
3. `--continue-on-error`既定ONまたは明示スイッチを設け、1件失敗しても他ケースを実行、`status=FAILED`と理由を残す。全失敗なら非ゼロ終了コード、部分失敗は別の非ゼロ終了コードか明示ステータス。黙って成功扱いしない。`--fail-fast`も可能なら用意。
4. 部分的に得たケース結果は一時ファイル→atomic renameで確定。中断・例外で出来損ないを成功扱いしない。新規out-dirのみ作成し、既存結果を無断上書きしない（既存CLIのout-dir保護と同等）。
5. `case_id`やmetadataは出力値と必ず対応させ、manifestの行順を維持。stdoutに**見やすい全ケース要約表**を出し、保存先と成功件数/失敗件数を最後に示す。
6. 過去の`analysis_runs`を整理・削除しない。`manual_run_archive`、既存コード、旧レポート、元dat、ソルバ、CPPは非改変。

## 4. 必須出力（最小限・数値中心）

新ディレクトリ例 `analysis_runs/jitter_batch_20261108/<user_batch_name>/`：

```text
<out-dir>/
  report.md                  # ケース一覧、定義、主要比較表、警告、元パスの対応
  summary.csv                # 1ケース1行、主3%指標の統合結果
  inputs_resolved.csv        # case_id、実パス、実際のdt/stride/fs/時間窓、SHA256、設定・ソース識別子
  failures.csv               # status, case_id, path, reason（失敗が0件でもヘッダー）
  events_3pct.csv            # 全runの3%イベント（case_id, parent_peak_id, event_time_s等）
  periods_3pct.csv           # 全隣接間隔とJ_i（case_id、start/end、T、next_T、寄与等）
  area_alignment.csv         # 同じrunにarea.datがある場合の周期内最小断面積/時刻対応
  figures/
    jitter_by_stiffness_ratio.png  # 比較できる数値メタデータがある場合のみ
    closure_3pct_coverage.png      # 必要に応じて1枚程度
```

**`summary.csv`に最低限含める列**：

`case_id, label, stiffness_ratio, pressure_pa, start_s, end_s, status, event_method, n_acf_regions, n_main_peaks, n_with_3pct_event, n_without_3pct_event, n_events, n_intervals, n_jitter_terms, jitter_local_pct, rap_pct, ppq5_pct, mean_interval_ms, sd_interval_ms, min_interval_ms, max_interval_ms, median_interval_ms, first_event_s, last_event_s, event_span_fraction, n_multiple_crossing_branches, n_reached_zero, n_reached_ten_pct, warnings`

- ユーザーが**パスを追加するだけで複数ケースの3% Jitterを取得**でき、結果を一つのCSVに並べて比較できること。
- 複数の剛性比があるときは `pressure_pa`, `[start,end)`, 3%方式の設定が同じ行を比較群としてまとめる。異なる圧力/時間窓の結果を混ぜて1本の傾向線を作らない。剛性比の数値列が与えられた場合だけx軸にしてプロット。`NA`なら入力順の一覧のみ。
- `report.md`は主3% Jitter、RAP、PPQ5、イベント数、未到達主ピーク数、主ピーク検出数、平均/最大間隔を表にして、特殊例（0に近いが3%に未到達等）を警告として簡潔に記載。
- 生波形や全候補の大量コピー、各ケースごとの大量PNG/JSONは**生成しない**。必要なときは`--save-diagnostics`や`--plot-case case_id`等で既存単一run詳細図を**任意生成**できるようにしてよいが必須ではない。
- `inputs_resolved.csv`に実行時の解析コードcommit/hash、既存関数のモード、3%主選択規則を残す。過去のrun識別子と元ファイルのSHA256を示し、入力の自動変更をしていないことを確認可能にする。

### 4.1 欠測/定義不能の出力

- 3%イベントが少なくて Jitter/RAP/PPQ5が定義不能なら**空欄/NaN + `INSUFFICIENT_EVENTS`**とし、0%にしない。
- 正常な入力でも3%到達しない主ピークは存在する。このときもイベント補完・等間隔化しない。`n_without_3pct_event`として記録する。
- areaがないケースは**3%主処理を実行**し、area欄のみ`AREA_NOT_AVAILABLE`。対応する別runのareaを勝手に流用しない。
- `event_span_fraction=(last_event_s-first_event_s)/(end_s-start_s)`はあくまで**参考の観測イベント幅**。全窓探索率・物理的な閉鎖率・Jitter計算時間率と呼ばない。

## 5. 最小断面積との対応：オプションだが軽量な初期評価を実装

ユーザーは当面3% Jitterを主結果にする。最小断面積は**3%の採用ルールへ一切フィードバックしない独立した補助情報**として対応付ける。

- `area.dat`が存在すれば、既存 `read_minimum_area` 相当の定義を再利用：step+50断面から、**両端2断面を除いた0-based列2〜49の48断面の有効最小値**。NaNを0として扱わない。物理単位はmm²。異なる形式を推測だけで読み取らず、認識できない場合はarea対応だけ失敗にする。
- **同じrun**の流量/面積のstep×dtにより実時刻を比較。元データが別strideでもサンプル時刻で対応付け、無断のリサンプル・位相シフト禁止。読込後は時間被覆・単調性を検証。
- 各3%イベントについて、対応する**主ピークの時刻から次の主ピーク直前**までの最小断面積の最小値、極小時刻、およびその最小値が生じた断面indexを求める。左右端/右打ち切りによる不完全な窓はフラグを付ける。断面間のindex飛び移りや平坦部があれば診断に記録する。
- `lag_ms = 1000 * (t_Amin_min - t_Ug_3pct)`、`Amin_at_3pct_mm2`（同時刻への**明記した補間規則**を使用可能）、`Amin_min_mm2`、`min_section_index`、`parent_peak_id`を`area_alignment.csv`へ保存。近い時刻だけを「閉鎖一致」と断定しない。
- ケース集計として**対応成功イベント数、lag中央値/IQR、area最小値の中央値、area有効率**などを`summary.csv`または別の`area_summary.csv`へ任意で出す。閾値を恣意的に決めて面積0率・「完全閉鎖率」と断定しない。
- 3%イベントが存在しない主ピークについても、周期内`Amin_min`と`min_section_index`を対応表に残せるようにする（3%時刻・lagは空欄）。これにより**3%未到達の状態を後から点検できる**。
- 面積に情報を加えたことにより**3%Jitterのイベント列と数値は一切変わらない**ことをテストする。

## 6. 一括処理の実行例と使い方説明

```bash
# ユーザーが複数パスと条件を記入したCSVを渡す
python3 tools/batch_analyze_airflow_jitter.py \
  --manifest configs/jitter_batch_cases.csv \
  --out-dir analysis_runs/jitter_batch_20261108/batch_001

# パスだけ直接渡す簡易実行
python3 tools/batch_analyze_airflow_jitter.py \
  --paths /path/to/run_A/snapshot/dat /path/to/run_B/snapshot/dat \
  --start 0.50 --end 1.00 --dt 1e-5 \
  --out-dir analysis_runs/jitter_batch_20261108/paths_001

# 実行前に対象ケースを確認
python3 tools/batch_analyze_airflow_jitter.py \
  --manifest configs/jitter_batch_cases.csv --dry-run
```

上記CLIは**提案するユーザー向け仕様**。内部のコード・関数名は既存ソースに合わせて最小限の追加にしてください。`--help`とREADME/MDに、CSV見本、列定義、パス解決方法、結果の読み方を記載。`configs/jitter_batch_cases.example.csv`のような**サンプルmanifest**も作成（新しい実データのパスはダミー例にする）。

## 7. 回帰・合成テスト（実装完了条件）

### 必須回帰：既存2ケースで単一runとバッチが一致

直近の`peak-associated-closure`の**主ピーク対応3%下降**の保存済み参照：

| 条件 | 主3%イベントM | 隣接間隔N | Jitter local[%] | RAP[%] | PPQ5[%] |
|---|---:|---:|---:|---:|---:|
| r0p25・900Pa | **61** | **60** | **21.925136** | **14.578583** | **14.318879** |
| r0p30・900Pa | **58** | **57** | **16.986170** | **10.929045** | **11.737681** |

- 同じ原入力・dt・窓・パラメータを指定した時、各runの**主ピークID・3%交差イベントID/時刻（許容差を明記）・全周期間隔・Jitter/RAP/PPQ5が従来単一runの結果と一致**する。表示桁は上表、可能なら元CSVの全精度で比較。**バッチ実装で検出ルールを改変していないことが最重要**。
- バッチ1件処理と既存単一run呼び出しの差がゼロ（浮動小数点時刻比較は既存数値精度の範囲内）。同じmanifestを同じ出力先へ実行し直す場合は上書き禁止を維持。

### 必須合成テスト

1. 1行/複数行のmanifest、複数`--paths`、非ASCII/空白パス、重複ID、存在しないパス、run_path解決、manifestを別CWDから起動した場合。
2. 複数ケースの一覧・入力順維持、1件失敗時にも他ケースは成功、失敗理由と終了コードが明確。
3. 3%未到達主ピーク、長いイベント間隔、複数下降交差、ACFの領域端、右打ち切り。**イベント間隔の埋め合わせ・間引き0件**。
4. Jitterの項数が `N−1`、RAP `N−2`、PPQ5 `N−4`（存在時）となり、全3%イベント間隔が採用されている。CSVから独立再計算一致。
5. `area.dat`有/無、異なるstride、NaN断面、最小断面index変化、3%未到達主ピーク、空欄/単位/lagの符号。area追加によって3%Jitterが不変。
6. 異なるpressure_pa・時間窓・不明ratioを比較プロットで自動混合しない。CSVのsummaryは全条件を残す。
7. ソース・旧解析出力・元入力・`manual_run_archive`の保護。大量のPNG/JSONを生成していない。

## 8. 提出・完了条件

- [ ] `tools/batch_analyze_airflow_jitter.py`または既存CLIの薄いバッチ入り口を実装し、複数パス/CSVを指定できる。
- [ ] **既存の主ピーク対応3%検出器を共用**し、ピーク・交差選択の新規調整をしない。
- [ ] `summary.csv`と`report.md`に全ケースのJitter/RAP/PPQ5とイベント数、未到達数、必要メタデータがある。
- [ ] 必要な全イベント/周期の時刻と、Jitter寄与が統合CSVから追跡できる。
- [ ] 同じrunの最小断面積との対応は**任意補助**として保存、3%判定には使用しない。
- [ ] 入力不足・解析失敗のケースを隠さず、処理済みケースと分けて報告する。
- [ ] 既存2ケースの主3%結果・全時刻が旧単一runと一致。
- [ ] 既存ソルバ・CPP・archive・分析レポートとローカル変更を保護、他runのシミュレーション実行なし。
- [ ] 完成後は**利用方法・manifest例・テスト結果・出力場所**を短く報告する。指定されていない新runの仮想結果を作らない。

## 9. Codexに送る短い依頼文

> この指示書を正本として、既存`peak-associated-closure`の「主ピーク対応・3%流量下降時刻」からJitterを算出する**バッチPythonスクリプトだけ**を実装してください。複数の`airflow_vt.dat`/runディレクトリのパスをCSV manifestまたは`--paths`で渡し、1ケース1行の統合`summary.csv`、`report.md`、全3%イベント/周期のCSVを作ってください。剛性比と圧力はmanifestの明示値を使い、異なる圧力や時間窓の結果を自動混合しないでください。同じrunの`area.dat`があれば、3%交差と最小断面積の極小・断面index・時間差を**診断としてのみ**対応付け、3%Jitterの選択ルールは絶対に変えないでください。既存2ケースr0p25/r0p30で単一run結果（Jitter 21.925136% / 16.986170%）およびイベント時刻との完全な回帰一致を確認してください。`manual_run_archive`・C++ソルバ・CPP・既存解析結果は非改変。新しい計算ケースのパスはまだ渡していないので、実装・テスト・サンプルmanifest作成だけ完了し、追加ケースの数値を創作・実行しないでください。
