# 変位振幅比の一括解析

リポジトリのルートで次を実行すると、`analysis_runs/manual_run_archive` 内の
各 run の `snapshot/dat/displace_xy.dat` を読み込み、結果を CSV で表示します。

```bash
python3 tools/RMS.py
python3 tools/RMS.py > rms_results.csv
```

別のアーカイブや解析区間を指定する場合:

```bash
python3 tools/RMS.py --archive /path/to/manual_run_archive --start 0.5 --end 1.0
```

解析区間は開始を含み終了を含まない秒単位の区間で、既定は `[0.5, 1.0)` です。
`rms_ratio_right_left` は左右変位の標準偏差の比（右/左）、
`amplitude_ratio_right_left` は95パーセンタイルと5パーセンタイルの差の比（右/左）です。
左側の分母がゼロの場合は `nan` です。
ファイルの欠落やデータ不足がある run も `status` にエラーを記録して次を処理し、
一件でも失敗した場合は終了コード1を返します。
