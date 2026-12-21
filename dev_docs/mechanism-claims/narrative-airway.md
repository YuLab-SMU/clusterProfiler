# airway 机制解说（LLM 渲染，已通过 grounding 校验）

生成时间：2026-12-21T17:03:28+0800
模型：deepseek-flash ｜ prompt=5168 tokens ｜ completion=3682 tokens
校验：**PASS**

## 解说

**候选结论：NR3C1 必要性获支持，但驱动性与冲突并存，其余因子证据空缺**

NR3C1 对 GO:0007015、GO:0007411、GO:0008015、GO:0030198、GO:0032970 的 necessity 状态均为 support（2/0），但这只支持必要性，不提供上游因果关系。下一步应对各程序做 NR3C1 扰动并测量程序变化。

*依据：`clm-5191c6004c7d3ec522ce`, `clm-8001c624ddacd61f814b`, `clm-f191ec3110f0cb6d0c90`, `clm-40650a687592211be137`, `clm-b374610ec853b0741934`*

NR3C1 的 driver 条目在 GO:0007015、GO:0007411、GO:0008015 上为 undetermined，首个 gap 为 upstreamness_not_established；其中 GO:0007411 另有相反极性条目 clm-6455fe5c07a6f8d422ee，state=conflict、首个 gap token 为 -，不可用平均值掩盖。下一步对 undetermined 条目建立上游特异性，对 conflict 条目扰动 NR3C1 并测量 GO:0007411 是否移动。

*依据：`clm-90fd26c521f942bda8c2`, `clm-82660d0d0a460df04404`, `clm-24758e0d03712968b8c6`, `clm-6455fe5c07a6f8d422ee`*

CEBPA、CRX、PGR、SON 的代表性 driver 与 necessity 条目均为 undetermined，首个 gap 为 no_evidence；例如所列条目尚未提供证据。下一步分别扰动这些因子并测量相应 GO 程序。

*依据：`clm-04656da922d77b53838b`, `clm-2c010096670823185877`, `clm-6969c2479c2b4ed911dc`, `clm-456df60254940594ebdf`, `clm-9ea9762f0c077baf2ed5`*

## 局限（由模型根据账本列出）

- 未覆盖的 CEBPA、CRX、PGR、SON 条目同样为 undetermined、no_evidence，需逐条扰动验证。
- NR3C1 的 driver 条目 gap 为 upstreamness_not_established，不能由 necessity support 外推。
- clm-6455fe5c07a6f8d422ee 为 conflict，首个 gap token 为 -，方向仍待实验判定。
- 本输出不给出候选排序或裁决。

## grounding 校验明细

| # | claims | 结论 |
|---|---|---|
| 1 | clm-5191c6004c7d3ec522ce,clm-8001c624ddacd61f814b,clm-f191ec3110f0cb6d0c90,clm-40650a687592211be137,clm-b374610ec853b0741934 | ok |
| 2 | clm-90fd26c521f942bda8c2,clm-82660d0d0a460df04404,clm-24758e0d03712968b8c6,clm-6455fe5c07a6f8d422ee | ok |
| 3 | clm-04656da922d77b53838b,clm-2c010096670823185877,clm-6969c2479c2b4ed911dc,clm-456df60254940594ebdf,clm-9ea9762f0c077baf2ed5 | ok |

## 状态表（模型看到的就是这些行）

```
clm-04656da922d77b53838b | driver | CEBPA -> GO:0007015 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-cfc692d9ad1967f563bf | driver | CEBPA -> GO:0007411 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-35ff5a5990cd42185553 | driver | CEBPA -> GO:0008015 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-bb27436a1ad5bd560f55 | driver | CEBPA -> GO:0030198 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-368820fa0dc2d18ed58b | driver | CEBPA -> GO:0032970 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-2c010096670823185877 | necessity | CEBPA -> GO:0007015 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-b5b45afe592ba621ed09 | necessity | CEBPA -> GO:0007411 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-9198654eb3019521d332 | necessity | CEBPA -> GO:0008015 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-0d5753d4ff04a63eabbd | necessity | CEBPA -> GO:0030198 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-d5a6ede0f59e92d23c82 | necessity | CEBPA -> GO:0032970 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-6969c2479c2b4ed911dc | driver | CRX -> GO:0007015 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-7101297c428409ddd7a3 | driver | CRX -> GO:0007411 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-681db1584f0bfd482294 | driver | CRX -> GO:0008015 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-7fda865fe05a034841fd | driver | CRX -> GO:0030198 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-5975c5b51db1df2b6238 | driver | CRX -> GO:0032970 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-2a5aafa800ebb44cdd86 | necessity | CRX -> GO:0007015 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-7fe6e62e24ba10a378df | necessity | CRX -> GO:0007411 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-dc54f78f568cb30db850 | necessity | CRX -> GO:0008015 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-f5b3db84188af0d36695 | necessity | CRX -> GO:0030198 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-7f215b12556dcbd02ebb | necessity | CRX -> GO:0032970 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-90fd26c521f942bda8c2 | driver | NR3C1 -> GO:0007015 | polarity=activates | state=undetermined | witnesses=2/0 | gaps=upstreamness_not_established | entity_is_de=FALSE
clm-82660d0d0a460df04404 | driver | NR3C1 -> GO:0007411 | polarity=activates | state=undetermined | witnesses=2/0 | gaps=upstreamness_not_established | entity_is_de=FALSE
clm-6455fe5c07a6f8d422ee | driver | NR3C1 -> GO:0007411 | polarity=represses | state=conflict | witnesses=0/2 | gaps=- | entity_is_de=FALSE
clm-24758e0d03712968b8c6 | driver | NR3C1 -> GO:0008015 | polarity=activates | state=undetermined | witnesses=2/0 | gaps=upstreamness_not_established | entity_is_de=FALSE
clm-6bcddade52f31a271b82 | driver | NR3C1 -> GO:0030198 | polarity=activates | state=undetermined | witnesses=2/0 | gaps=upstreamness_not_established | entity_is_de=FALSE
clm-d045ec6bb65cfe790d89 | driver | NR3C1 -> GO:0032970 | polarity=activates | state=undetermined | witnesses=2/0 | gaps=upstreamness_not_established | entity_is_de=FALSE
clm-5191c6004c7d3ec522ce | necessity | NR3C1 -> GO:0007015 | polarity=activates | state=support | witnesses=2/0 | gaps=- | entity_is_de=FALSE
clm-8001c624ddacd61f814b | necessity | NR3C1 -> GO:0007411 | polarity=activates | state=support | witnesses=2/0 | gaps=- | entity_is_de=FALSE
clm-f191ec3110f0cb6d0c90 | necessity | NR3C1 -> GO:0008015 | polarity=activates | state=support | witnesses=2/0 | gaps=- | entity_is_de=FALSE
clm-40650a687592211be137 | necessity | NR3C1 -> GO:0030198 | polarity=activates | state=support | witnesses=2/0 | gaps=- | entity_is_de=FALSE
clm-b374610ec853b0741934 | necessity | NR3C1 -> GO:0032970 | polarity=activates | state=support | witnesses=2/0 | gaps=- | entity_is_de=FALSE
clm-456df60254940594ebdf | driver | PGR -> GO:0007015 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-5ba4c2bb56a47c54c0f4 | driver | PGR -> GO:0007411 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-173337009f16a22e5a6b | driver | PGR -> GO:0008015 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-17c05885f1e0819b9206 | driver | PGR -> GO:0030198 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-c8f17edb0b76f74b981b | driver | PGR -> GO:0032970 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-fcbcf30f5902f96c2d03 | necessity | PGR -> GO:0007015 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-354f1d2d7748618cbf46 | necessity | PGR -> GO:0007411 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-2f79e82b58ee4a129662 | necessity | PGR -> GO:0008015 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-f0a0c1866868413d2e03 | necessity | PGR -> GO:0030198 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-c1349058656fdd8869d5 | necessity | PGR -> GO:0032970 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-9ea9762f0c077baf2ed5 | driver | SON -> GO:0007015 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-2bc1fc359476854246d8 | driver | SON -> GO:0007411 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-e8973384f45a72e0558d | driver | SON -> GO:0008015 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-7038df40a7ecf2acc309 | driver | SON -> GO:0030198 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-a9b890295efada3fbbf8 | driver | SON -> GO:0032970 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-23de37d6177631aef7b8 | necessity | SON -> GO:0007015 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-c4154af75fcd963c46d5 | necessity | SON -> GO:0007411 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-e662740b27c1f0167474 | necessity | SON -> GO:0008015 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-4e46bb96f7a09756df61 | necessity | SON -> GO:0030198 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
clm-bed71eb9267794bb842d | necessity | SON -> GO:0032970 | polarity=activates | state=undetermined | witnesses=0/0 | gaps=no_evidence | entity_is_de=FALSE
```
