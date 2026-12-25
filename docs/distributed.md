# 分散計算: 13〜20頂点（10〜17次元）のCosmohedronの面数

`higher` は12頂点までを2つの方法で数えていた。遅いほうの `walk`（全分割を歩く）を18台に分けて、20頂点まで届かせた。
結果は [distributed-cosmohedron.json](distributed-cosmohedron.json)。`codimension_vector` は余次元0から順に並ぶ。

| 頂点 | 次元 | 余次元1（ファセット） | 頂点の数 |
| --- | --- | --- | --- |
| 13 | 10 | 2,646,722 | 3,365,194,560 |
| 14 | 11 | 13,648,868 | 57,019,105,920 |
| 15 | 12 | 71,039,372 | 1,020,662,366,400 |
| 16 | 13 | 372,693,518 | 19,238,635,678,208 |
| 17 | 14 | 1,968,801,518 | 380,825,404,556,288 |
| 18 | 15 | 10,463,578,352 | 7,898,501,807,543,808 |
| 19 | 16 | 55,909,013,008 | 171,304,216,873,595,136 |
| 20 | 17 | 300,159,426,962 | 3,878,189,367,387,230,720 |

## 確かめたこと

- `walk`（`research/jobs/`、C）と `transfer`（`higher.py`、境界の合成）はコードを共有しない。3〜20頂点の全項が一致する。
- 全項でオイラー＝ポアンカレ関係が成り立ち、7頂点までは論文の表と一致する。
- 分割の数は、セルの形ごとに公式 (n+k−2)! / ((n−1)! ∏ mᵢ!) と一致する。
- 2026-12-25の[実行記録](https://github.com/gentaron/mathematical-physics-records/actions/runs/51725988018): 72 vCPU、延べ5,564 CPU秒を133秒で計算。無作為の8単位を再計算して一致。

## 主張しないこと

- 2つの方法は同じ漸化式（論文の式11）に基づく。漸化式そのものの証明ではない。
- 面を数えただけで、座標、体積、canonical form、波動関数は求めていない。
- 文献に同じ数がないかは調べていない。新しい結果とは主張しない。
- 面数だけなら `transfer` で足りる。18台を使う意味は、別の方法による検算にある。

## 再実行

Actions の **Distributed Cosmohedron walk** から実行する。`research/jobs/` を変更したときも自動で走る。
計算エンジンは [gentaron/project-ant](https://github.com/gentaron/project-ant) をコミット固定で呼ぶ。
JSON の出どころは `gh attestation verify docs/distributed-cosmohedron.json --repo gentaron/mathematical-physics-records --signer-repo gentaron/project-ant` で確かめられる。
