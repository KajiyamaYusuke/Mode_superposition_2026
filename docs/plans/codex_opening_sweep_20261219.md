# Codex実装指示書：声帯厚さ×Body剛性比×初期開口角（0°・5°・10°）一括並列スイープ基盤の構築

- 作成日：2026-12-19
- 対象ワークツリー：`/home/kajiyama/code/simulation-main`（ブランチ `main`、commit `19245d9` 以降）
- 目的：既存のC++ソルバ（`contactMethod = projected_z_3d`、CPU専用版）を**一切改修せず**、厚さ3条件（3.0, 4.5, 6.0 mm）× Body剛性比（Cover 3 kPa系列）× 右初期開口角3条件（0°, 5°, 10°）のパラメータ生成、代表5条件の0.15秒事前テスト（自動ゲート）、本計算（0.75秒）の並列実行・再開、およびPraat解析用WAV自動集約を**ユーザー自身の1コマンド起動**で無人完走させるスクリプト群を構築する。
- **最重要制約**：
  1. **C++ソルバの物理式・接触計算・流体式・出力仕様は変更しない。**
  2. **JitterやCPPSの後処理計算は実装しない**（WAV集約と `wav_manifest.csv` 出力まで）。
  3. **Codexセッション内で本計算（長時間計算）を起動しない。** Codexの作業範囲は「環境・ビルド確認 → 入力インベントリ検証（`initialGeometryOnly = 1` による `T3`/`T4p5`/`T6` の10°初期形状確認を含む）→ 全パラメータ生成 → 実行・集約スクリプト作成と `--dry-run` / 単体テスト検証 → 起動用1コマンドの提示」までとし、AIトークンを消費せずユーザーが `nohup` 1コマンドで事前テスト〜本計算〜WAV集約を一気通貫起動できるようにする。

---

## 1. 事前確認された計算機資源と入力ファイル構成

### 1.1 計算機資源（WSL2 / `Intel Core i5-14400F`）
- 論理CPU数：`16`（物理コア相当 8〜10コア、L3キャッシュ `20 MiB`）
- **推奨並列設定（既定値）**：**同時実行数 `--jobs 5` × `OMP_NUM_THREADS=2`**（計10スレッド；CLI引数 `--jobs` / `--omp-threads` で変更可能にすること。例：`--jobs 4 --omp-threads 3`）。
  - ※16論理CPU機で `6並列 × 4スレッド = 24スレッド` にすると過飽和・キャッシュ競合で遅くなるため、既定は `5 × 2 = 10` とする。
- **【重要】OpenMPスレッド固定の禁止**：
  - 複数プロセス並列時に `OMP_PROC_BIND=close` や `OMP_PLACES=cores` を設定すると、全ワーカープロセスが同一コア（CPU 0–1等）にピン留めされて深刻な競合を起こす。ワーカー起動時の環境変数は **`OMP_NUM_THREADS=<threads>`、`OMP_PROC_BIND=false`** とし、`OMP_PLACES` は除去（unset）すること。

### 1.2 対象入力データ（`Cover = 3 kPa` / `c3` 系列のみ厳密抽出）
`input/M5_test/` 配下には **`c2`（Cover 2 kPa）系列や `:Zone.Identifier` ファイルが混在している**ため、必ず **`c3`（左 Body 12 kPa / Cover 3 kPa = `b12c3` 固定、右 Cover 3 kPa = `b*c3`）のみ**を対象とする。

現時点で実在する `c3` 系列は **`r = 0.05`（`b0p6c3`）が存在しないため、19 + 19 + 10 = 48剛性条件 × 3角度 = 計144条件** である（将来 `b0p6c3` や `T6` の中間比が追加された際に自動で取り込める発見ロジックにすること）：

| 厚さラベル | 厚さ [mm] | 声帯質量 `mass` [kg] | 表面NAS（左右共通） | 左声帯（`b12c3` 固定） | 右声帯（`b*c3` スイープ対象） | 現存条件数 |
|---|---:|---:|---|---|---|---:|
| `T3` | `3.0` | `1.12672498E-3` | `input/M5_test/M5_surface_T3_d2.nas` | `input/M5_test/M5_freq_T3_d2_b12c3.txt`<br>`input/M5_test/M5_mode_T3_b12c3.vtu` | `r = 0.10..0.95`（18点）：`input/M5_test/261103/b*c3.{txt,vtu}`<br>`r = 1.00`（1点）：左と同じ `M5_{freq,mode}_T3_*b12c3.{txt,vtu}` | **19**（×3角 = 57） |
| `T4p5` | `4.5` | `1.24570577E-3` | **`input/M5_test/M5_surface_T450_d2.nas`**<br>（※名称は `T450`） | `input/M5_test/261216/freq/T4p5_1216/M5_freq_T4p5_d2_b12c3.txt`<br>`input/M5_test/261216/mode/T4p5_1216/M5_mode_T4p5_d2_b12c3.vtu` | `input/M5_test/261216/{freq,mode}/T4p5_1216/M5_{freq,mode}_T4p5_d2_b*c3.{txt,vtu}`（`r = 0.10..1.00`、`0.05`刻み） | **19**（×3角 = 57） |
| `T6` | `6.0` | `1.35211727E-3` | `input/M5_test/M5_surface_T6_d2.nas` | `input/M5_test/261216/freq/T6_1216/M5_freq_T6_d2_b12c3.txt`<br>`input/M5_test/261216/mode/T6_1216/M5_mode_T6_d2_b12c3.vtu` | `input/M5_test/261216/{freq,mode}/T6_1216/M5_{freq,mode}_T6_d2_b*c3.{txt,vtu}`（`r = 0.10..1.00`、`0.10`刻み） | **10**（×3角 = 30） |

- **注意1（質量単位）**：表の `mass` は既に `g → kg` 換算済み（`1.12672498E-3`, `1.24570577E-3`, `1.35211727E-3`）。`input/param.txt` の旧値 `1.07155257E-3` をそのまま流用してはならない。
- **注意2（`c2` 混入防止）**：`261216/` 内の `*c2.txt` / `*c2.vtu`、および `*:Zone.Identifier` は正規表現 `b(?P<int>\d+)(?:p(?P<frac>\d+))?c3$`（拡張子除く末尾トークン）で厳密に除外し、`Decimal` で `E_B,R = int.frac`、`ratio = E_B,R / Decimal("12")` を算出する。`ratio` が `[0.05, 1.00]` 範囲外のもの（`b16c3` 等）も対象外とする。

---

## 2. 共通計算パラメータ仕様

既存 `input/param.txt`（ワークスペース上の原本は編集・上書き禁止）をベーステンプレートとして読み込み、各条件の `param.txt` を生成する際、以下の値を確実に設定・検証すること：

| パラメータ | 本計算（`0.75 s`） | 事前テスト（`0.15 s`） | 備考 |
|---|---|---|---|
| `nmode` | `20` | `20` | 位置引数 |
| `nstep` | `75000` | `15000` | 位置引数 |
| `nwrite` | `5` | `5` | 位置引数 |
| `dt` | `1.0E-5` | `1.0E-5` | 位置引数（WAV `Fs = 100,000 Hz`） |
| `zetaL`, `zetaR` | `0.06`, `0.06` | `0.06`, `0.06` | 位置引数 |
| `kc1`, `kc2`, `kc3` | `5   6000   5000` | `5   6000   5000` | 位置引数 |
| `ncont` | `100` | `100` | 位置引数 |
| `iforce` | `0` | `0` | 位置引数（2箇所とも `0`） |
| `Ps` | `800` | `800` | 位置引数（全条件 `800 Pa` 固定） |
| `rho`, `mu`, `c_sound` | `1.13`, `1.83000E-5`, `343.0` | 同左 | 位置引数（現行 `input/param.txt` 準拠） |
| `mass` | 厚さ別（表1.2） | 厚さ別（表1.2） | 位置引数（**厚さごとに切替必須**） |
| `pressureRampTimeSec` | `0.05` | `0.05` | 名前付き引数（明示） |
| `vocalTractLengthM` | `0.175` | `0.175` | 名前付き引数（明示） |
| `radiationOutputEnabled` | `1` | `1` | 名前付き引数（明示、`radiated_sound.wav` 出力用） |
| `writeDeformationVtu` | `0` | `0` | 名前付き引数（省容量） |
| `contactMethod` | `projected_z_3d` | `projected_z_3d` | 名前付き引数 |
| `contactAPSections` | `136` | `136` | 名前付き引数 |
| `contactGaussPoints` | `3` | `3` | 名前付き引数 |
| `contactDiagnosticInterval` | `5` | `5` | 名前付き引数（数値ガードは毎step有効のままCSV容量1/5） |
| `initialGapMm` | `0.0` | `0.0` | 名前付き引数 |
| `initialOpeningAngleLeftDeg` | `0.0` | `0.0` | 名前付き引数 |
| `initialOpeningAngleRightDeg` | `0.0` / `5.0` / `10.0` | `10.0` | 名前付き引数 |
| `initialOpeningAnteriorEnd` | `z_min` | `z_min` | 名前付き引数（`deg0` を含む全条件で `z_min` 明示） |
| 6つの入力ファイルパス | **絶対パス** | **絶対パス** | `left/rightFrequencyFile`, `left/rightModeFile`, `left/rightSurfaceNasFile` |

- **重要**：`Simulation::initialize` は相対パスを `param.txt` の親ディレクトリ基準で解決するため、6つの入力ファイルは**必ず絶対パス**で書き出すこと。
- **出力分離**：各ソルバ実行時は必ず環境変数 `SIMULATION_RUN_DIR=<case_dir>/output` を指定し、リポジトリ直下の `output/` や `result/` を一切汚さないこと。

---

## 3. 保存ディレクトリ構成とファイル命名規則

スイープルート既定値：`analysis_runs/opening_sweep_20261219/`（CLI `--sweep-dir` で変更可能）

```text
analysis_runs/opening_sweep_20261219/
├── mode_inventory.csv              # 発見・検証済みの全剛性モデル一覧（48行）
├── case_manifest.csv               # 全計算条件（144行）の設定・ハッシュ・実行状態
├── preflight_manifest.csv          # 事前テスト代表5条件の状態
├── failures.csv                    # 失敗条件の一覧（0件でもヘッダ出力）
├── wav_manifest.csv                # 完了条件のWAV一覧・音響/振動サマリ
├── run_all.sh                      # ユーザーが1コマンドで起動するラッパースクリプト
├── preflight_0p15s/                # 0.15秒（15,000 step）事前テスト専用（本計算と完全分離）
│   ├── T3_deg10_r0p50/
│   ├── T4p5_deg10_r0p50/
│   ├── T6_deg10_r0p50/
│   ├── T4p5_deg10_r0p10/
│   └── T6_deg10_r0p10/
├── T3/
│   ├── deg0/
│   │   ├── r0p10/
│   │   │   ├── input/param.txt
│   │   │   ├── output/             # SIMULATION_RUN_DIR
│   │   │   ├── status.json         # atomic write (.tmp -> rename)
│   │   │   ├── stdout.log
│   │   │   └── stderr.log
│   │   └── ... (r0p10 .. r1p00)
│   ├── deg5/
│   └── deg10/
├── T4p5/
│   ├── deg0/
│   ├── deg5/
│   └── deg10/
├── T6/
│   ├── deg0/
│   ├── deg5/
│   └── deg10/
├── wav_collection_full/            # 全長 0.00〜0.75 s (75,000 samples)
└── wav_collection_0p25_0p75/       # 解析区間 0.25〜0.75 s (50,000 samples、再正規化なし)
```

### 3.1 WAVファイル命名規則
両ディレクトリ（`wav_collection_full/` と `wav_collection_0p25_0p75/`）とも以下の統一名称とする：
- `radiated_sound_{thickness_label}_r{ratio_token}_P{Ps}_deg{angle_int}.wav`
  - 例：
    - `radiated_sound_T3_r0p50_P800_deg0.wav`
    - `radiated_sound_T3_r0p50_P800_deg5.wav`
    - `radiated_sound_T4p5_r0p50_P800_deg10.wav`
    - `radiated_sound_T6_r1p00_P800_deg10.wav`
  - `ratio_token` は小数第2位固定の `p` 表記（`0.10 -> 0p10`, `0.50 -> 0p50`, `1.00 -> 1p00`）。

### 3.2 WAV切り出しと `wav_manifest.csv` 仕様
1. **再正規化禁止**：
   - `wav_collection_full/` には `<case_dir>/output/wav/radiated_sound.wav`（16-bit PCM, mono, `Fs = 100,000 Hz`, `75,000` frames）をコピーする。
   - `wav_collection_0p25_0p75/` には、元WAVの16-bit PCMサンプル列から **`frame_index = 25000` 以上 `75000` 未満（`[0.25, 0.75) s` の `50,000` サンプル）を、`int16` サンプル値を一切スケーリング・再正規化せずにそのままスライス**して書き出す（Python標準ライブラリ `wave` を使用）。
2. **実音圧RMSと発振継続情報の記録（`wav_manifest.csv`）**：
   - C++の `WavWriter` は各条件の全長最大絶対値でフルスケール正規化するため、`wav_manifest.csv` には `<case_dir>/output/csv/radiation_acoustics.csv` の実音圧列（Pa）から直接計算した物理量と、変位・面積の振動継続指標を1条件1行（または `collection_type` 列を持たせるか、`wav_0p25_0p75_filename` と `wav_full_filename` を併記）で保存する。
   - **必須カラム**：
     - `case_id`（例：`T3_r0p50_P800_deg5`）
     - `thickness_mm`（`3.0`, `4.5`, `6.0`）
     - `thickness_label`（`T3`, `T4p5`, `T6`）
     - `stiffness_ratio`（`0.10` 〜 `1.00`）
     - `body_left_kpa`（`12.0`）, `body_right_kpa`（`1.2` 〜 `12.0`）, `cover_kpa`（`3.0`）
     - `mass_kg`
     - `subglottal_pressure_pa`（`800`）
     - `opening_angle_left_deg`（`0`）, `opening_angle_right_deg`（`0`, `5`, `10`）
     - `wav_filename`（`radiated_sound_T3_r0p50_P800_deg5.wav`）
     - `wav_full_path`, `wav_window_path`
     - `sample_rate_hz`（`100000`）
     - `window_start_s`（`0.25`）, `window_end_s`（`0.75`）
     - `radiated_pressure_rms_pa`（`[0.25, 0.75) s` における放射音圧の実効値 [Pa]）
     - `radiated_pressure_max_abs_full_pa`（`[0.00, 0.75) s` 全長の最大絶対音圧 [Pa]；WAVの `int16 -> Pa` 換算係数復元用）
     - `disp_left_y_p2p_mm`, `disp_right_y_p2p_mm`（`dat/displace_xy.dat` の `[0.25, 0.75) s` における左右 $y$ 変位 peak-to-peak [mm]）
     - `area_min_mm2`, `area_max_mm2`, `area_p2p_mm2`（`dat/area.dat` の内側断面における `[0.25, 0.75) s` の最小声門面積の最小値・最大値・変動幅 [mm²]）
     - `oscillation_check_note`（数値データを補助するための簡易メモ。閾値で結果を破棄したりエラー扱いしてはならない。**無発振も正常な研究結果として `completed` で保存する**）

---

## 4. 実装するスクリプトと動作フロー

`tools/opening_sweep/`（または `tools/run_opening_sweep.py` ＋ 生成される `analysis_runs/opening_sweep_20261219/run_all.sh`）としてクリーンに実装する。既存ファイルを壊さないこと。

### 段階1：環境・最新 `main` ビルド・空き容量チェック
1. `git status --short`、`git branch --show-current`、`git rev-parse HEAD` を確認。`19245d9`（`ProjectedZContact` + `contactDiagnosticInterval` 対応コミット）が含まれていることを確認。未コミットファイルや既存 `analysis_runs/`、`manual_run_archive/` は一切削除・上書きしない。
2. CPU Releaseビルドを更新・確認：
   ```bash
   cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DENABLE_KANAYA_DIAGNOSTICS=OFF
   cmake --build build -j
   ```
3. `free -h` と `df -h .` を確認し、ディスク空き容量が **15 GiB以上** あることを検証する（144条件で約8〜10 GB消費するため、スクリプト起動時にも空き容量 < 12 GiB なら警告/停止ガードを入れる）。

### 段階2：入力ファイル棚卸しと初期幾何検証（Codexセッション内で実行）
1. 表1.2の規則に従って入力ファイルをスキャンし、`mode_inventory.csv` を出力・検証する：
   - 全 `.txt` が3列（`freq omega damping`）で20モード以上あること。
   - 全 `.vtu` が XML ASCII 形式で `ModeData::loadFromVTU` が要求する `Displacement_field,_X-component_@...` 等の X/Y/Z 配列を20モード以上持ち、周波数が `.txt` の先頭20モードと整合すること。
   - 各厚さの左 `b12c3.vtu`・右 `b*c3.vtu` の節点数が一致すること。
2. **新厚さ（`T4p5`, `T6`）を含む `initialGeometryOnly = 1` 即時チェック（数秒）**：
   - `T3`, `T4p5`, `T6` それぞれ1条件ずつ（例：`r = 0.50`, `deg10`, `initialOpeningAnteriorEnd = z_min`, `initialGeometryOnly = 1`）をソルバで実行し、
     - `M5_surface_T450_d2.nas` および `M5_surface_T6_d2.nas` がエラーなく読み込めること
     - `z_min` 前端での初期ギャップが ~`0 mm`、後端 `z_max` で開口（約 `2.9〜3.0 mm`）していること
     - `mass_kg` がそれぞれ `1.12672498e-3`, `1.24570577e-3`, `1.35211727e-3` として認識されていること
     をCodexセッション内で実測確認する。

### 段階3：事前テスト5条件＋本計算144条件のパラメータ一括生成
1. `preflight_0p15s/` 配下に以下の代表5条件（すべて `Ps = 800 Pa`, `deg10`, `nstep = 15000` [0.15 s]）を生成：
   - `T3` / `r = 0.50`（`b6c3`） / `10°`
   - `T4p5` / `r = 0.50`（`b6c3`） / `10°`
   - `T6` / `r = 0.50`（`b6c3`） / `10°`
   - `T4p5` / 利用可能な最小剛性比 `r = 0.10`（`b1p2c3`） / `10°`
   - `T6` / 利用可能な最小剛性比 `r = 0.10`（`b1p2c3`） / `10°`
2. `T3/`, `T4p5/`, `T6/` 配下に本計算全144条件（`nstep = 75000` [0.75 s]）の `input/param.txt` と `case_manifest.csv` を生成する。

### 段階4〜6：`run_all.sh`（自動パイプライン）の挙動
ユーザーが `run_all.sh` を起動すると、以下の順序で自動実行されること：

1. **フェーズA：代表5条件の短時間テスト（0.15 s、並列実行）**
   - 本計算と同じ並列ワーカー機構（既定 `--jobs 5 --omp-threads 2`, `OMP_PROC_BIND=false`）で5条件を同時に走らせ、並列実行時のファイル分離・接触計算・WAV出力を検証する。
   - **合格基準**（発振の有無は問わない）：
     - 5条件すべて `returncode == 0`
     - `output/txt/manifest.txt`, `output/csv/contact_summary.csv`, `output/csv/radiation_acoustics.csv`, `output/dat/airflow_vt.dat`, `output/wav/radiated_sound.wav` が実在し非空
     - `radiated_sound.wav` が `100,000 Hz`・`15,000` フレームであり、`radiation_acoustics.csv` に `NaN/Inf` がないこと
   - **1条件でも失敗した場合**：本計算へ進まず、失敗条件と `stderr.log` の末尾を出力して非ゼロ終了する。
   - ※再実行時、既に5条件すべて合格済みなら事前テストは自動スキップして本計算へ進む（`--rerun-preflight` で再実行可）。

2. **フェーズB：全144条件の本計算（0.75 s、並列実行・エラー隔離・再開対応）**
   - `concurrent.futures.ThreadPoolExecutor(max_workers=jobs)` 等で各条件の `subprocess` を並列管理する。
   - **完了済みスキップ判定（再開機能）**：
     - `status.json` が `status == "completed"` かつ `nstep == 75000` であり、さらに `output/wav/radiated_sound.wav` が実在して **`75,000` サンプル**を持つことを確認できた条件はスキップする。
     - 途中中断（`status == "running"`）や過去失敗（`status == "simulation_failed"`）の条件は、`output/` をクリーンに初期化してから再計算する（`--skip-failed` オプションも任意で用意してよい）。
   - **エラー継続（Continue-on-error）**：
     - ある条件が接触法線ガード（`normal_y < 1e-3`）や非有限値で非ゼロ終了した場合、`status.json` に `status = "simulation_failed"`, `return_code`, `elapsed_s`, `stderr_tail`, および `output/json/contact_failure_step_*.json` の有無を記録し、`failures.csv` に追記したうえで **残りの条件の計算を止めずに継続する**。
   - **進捗ログと逐次WAV回収**：
     - 1条件完了するごとに `[12/144] COMPLETED T3_r0p50_P800_deg5 (942.1s) | ok=12 fail=0 skip=0 | ETA=...` のようにタイムスタンプ付きで flush 出力する。
     - 完了した条件から順次（または最後にまとめて＋途中でも集計可能な単体コマンド `--collect-only` 付きで）`wav_collection_full/` と `wav_collection_0p25_0p75/` へのWAV配置を行い、`case_manifest.csv` と `wav_manifest.csv` をアトミック更新する。これにより夜間途中で確認しても完了分のWAVがすぐ揃う。

3. **フェーズC：最終WAV集約・サマリ出力**
   - 全条件終了後、`case_manifest.csv`, `wav_manifest.csv`, `failures.csv` を最終確定し、完了数・失敗数・所要時間を出力する。
   - 他マシン（`phoenix` / `Samarqand` 等）との分担実行にも対応できるよう、`--thickness T3` や `--thickness T4p5,T6` のようなフィルタ引数もサポートしておくこと。

---

## 5. Codex完了時の検証とユーザーへの報告内容

Codexは以下を実行・確認して作業を完了すること（**本計算および0.15秒×5条件フル実行はユーザー起動に任せるか、もし0.15秒×5条件もCodex外で一括実行するなら `--dry-run` と `initialGeometryOnly = 1` テストまでで止めること**）：

1. 生成スクリプトの単体テスト（WAVの非正規化スライス検証、`c2` 除外・`c3` 48モデル抽出テスト、再開スキップ判定テスト）を作成・実行してPASSすること。
2. `analysis_runs/opening_sweep_20261219/` に144条件＋事前テスト5条件の `param.txt` と `mode_inventory.csv` / `case_manifest.csv` を実際に生成し、`--dry-run` がエラーなく通ること。
3. `T3`, `T4p5`, `T6` の `deg10` で `initialGeometryOnly = 1` を各1回走らせ、3厚さすべてでメッシュ・モード読み込み・前交連 `z_min` 回転が正常に動作することを実証すること。
4. 最後に、ユーザーがそのままターミナルに貼り付けて夜間バックグラウンド実行を開始できる以下の起動コマンドと進捗確認コマンドを提示すること：

```bash
# バックグラウンド起動（SSH切断後も継続）
cd ~/code/simulation-main
nohup ./analysis_runs/opening_sweep_20261219/run_all.sh --jobs 5 --omp-threads 2 \
  > analysis_runs/opening_sweep_20261219/sweep_master.log 2>&1 &
echo "PID=$!"

# 進捗確認コマンド
tail -f analysis_runs/opening_sweep_20261219/sweep_master.log
```
