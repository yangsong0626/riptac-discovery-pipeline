# 调控性诱导邻近靶向嵌合体（RIPTACs）靶点–效应蛋白配对的定量多组学发现与泛癌种验证

---

## 摘要

调控性诱导邻近靶向嵌合体（Regulated Induced Proximity Targeting Chimeras, RIPTACs）是一种“扣押-致死（hold-and-kill）”型小分子治疗模态：它通过小分子诱导肿瘤富集且理想情况下非必需的**靶蛋白（target protein, TP）**与泛必需的**效应蛋白（effector protein, EP）**形成三元复合物，从而仅在恶性肿瘤细胞内特异性隔离并失活 EP 功能。尽管该策略已迅速进入临床转化——典型代表为用于转移性去势抵抗性前列腺癌（mCRPC）的雄激素受体（AR）–BRD4 RIPTAC 药物 HLD-0915（NCT06800313）——目前仍缺乏一套能够兼顾化学计量滴定、亚细胞共定位及 TP 安全性的跨实体瘤系统化、定量化 TP–EP 配对筛选框架。本研究构建了一个完全可复现的多组学发现管线，整合了 **UniProtKB/Swiss-Prot**（20,429 个经审阅人类蛋白）、五个 **CPTAC** 配对肿瘤与癌旁正常组织（NAT）蛋白质组队列（**BRCA**、**UCEC**、**CCRCC**、**PDAC** 与 **LUAD**）、**人类蛋白质图谱（HPA v24+）**亚细胞定位（13,218 个蛋白）及正常组织免疫组化（IHC；1,152,524 条测量，12,957 个蛋白）、**PaxDb 5.0** 全生物体绝对蛋白丰度（17,469 个蛋白）、**DepMap 22Q2** Chronos CRISPR 基因依赖性数据（1,840 株细胞系、17,332 个基因）、**ChEMBL** 结合活性数据（696 个优先靶点中缓存完成 556 个；171 个具配体），并进一步引入全部 **Pharos `Tclin`/`Tchem` 可成药人类靶点（2,691 个经审阅蛋白）** 以消除预选偏倚，同时联合 **UniProt 亚细胞定位补全（17,520 个蛋白）**、**OpenTargets 可成药性评估**、**RCSB PDB 共晶结构** 与 **AlphaFold DB**。所提出的乘-加混合评分函数（`RIPTAC_Score`）将亚细胞共定位门控（`G_loc`）与化学计量过量门控（`G_stoich`）同加权肿瘤特异性（`S_spec`）、效应蛋白必需性（`S_ess`）及双靶点配体化能力（`S_lig`）相结合，并扩展引入 **TP 非必需性安全因子（`1 − S_ess(TP)`）** 与 **肿瘤校正混合化学计量丰度（`A_PaxDb + log₂FC_T/NAT`）**。在 556 靶点 ChEMBL 基准集（25,893 个队列–配对评估）中，PaxDb 绝对化学计量在 **5/5 个癌种队列** 中均优于 CPTAC 相对 TMT 比值（ΔAUROC **+0.024 至 +0.268**）；加入 `Safe-TP` 后，**5/5 个队列均达到 Benjamini–Hochberg FDR < 0.05**（`Hybrid + Safe-TP` AUROC：BRCA **0.929**，*q* = 0.012；UCEC **0.903**，*q* = 0.012；CCRCC **0.909**，*q* = 0.012；PDAC **0.973**，*q* = 0.048；LUAD **0.977**，*q* = 0.048），并全面超越所有单特征基线。推广至**无偏 2,691 靶点 Pharos 蛋白质组（1,470,630 次队列–配对评估）**后，**5/5 个队列均通过 1,000 次置换检验（*p* < 0.05）**（`Safe-TP` AUROC：BRCA **0.744**，*p* = 0.027；UCEC **0.751**，*p* = 0.048；CCRCC **0.879**，*p* = 0.026；PDAC **0.993**，*p* = 0.007；LUAD **0.999**，*p* = 0.004；对比分泌/区室不兼容负对照集 AUROC 达 **0.899–1.000**），`TP53–PLK1` 在各队列 258,000–333,000 个候选配对中稳定位居 **前 0.12%–1.20%**。值得注意的是，消除预选偏倚后发掘出了此前不可见的泛癌种头号 RIPTAC 候选靶点——**烟酰胺 *N*-甲基转移酶（`NNMT`）**，与 **14-3-3σ（`SFN`）** 并列领先，其中 **`NNMT–KIF11`**（平均百分位 **0.012%**）、**`NNMT–POLD1`**（0.025%）、**`NNMT–AURKA`**（0.030%）、**`SFN–PLK1`**（0.034%）、**`SFN–CHEK1`**（0.035%）和 **`CASP3–KIF11`**（0.036%）尤为突出。在确认 **18/18** 个入围蛋白同时具备 AlphaFold DB 预测模型和配体共晶 PDB 实验结构的基础上，我们进一步构建了 **P3 定量治疗窗与正常器官毒性审计模块**，整合 **HPA/GTEx 共识 RNA-seq（51 种正常组织）**、**13 个扩展剂量限制性毒性（DLT）关键器官**（新增皮肤、食管、胃、十二指肠、小肠、结肠、肺和胰腺）以及精确的 **Douglass 等人（2013）三体结合平衡质量作用模型**。该扩展安全审计揭示了此前 5 器官筛查遗漏的显著正常组织风险——`S100A9`（骨髓 **`30,401 nTPM`**）、`SFN`（食管 **`2,405 nTPM`**；皮肤高 IHC）及 `NNMT`（肝脏 **`297 nTPM`**）——并从质量作用动力学层面证实：弱 EP 二元亲和力与正协同效应（`α ≥ 10`）对于维持 >100× 治疗指数（TI）缺一不可（理想模型 TI = `162×`，而未优化 `Kd 1×/α=1` 骤降至 `16.2×`，`NNMT` 类比模型为 `14.4×`，`SFN` 类比模型仅 `4.3×`）。在修复 UniProt `Note=` 解析缺陷（恢复 `ER` 定位）并施加严格的 **`DLT-13 IHC ≤ Low` + RNA 安全性** 重排后，**`PGR–CDC7` / `PGR–PLK4`** 跃升至 BRCA 与 UCEC 前两名，泛癌种干净治疗窗（Clean-Window）共识候选则聚焦于 **`CBFB–WEE1`**（`0.011%`，`dlt13_max = 0.0`，胃最高 RNA `14.2 nTPM`）、**`CBFB–PLK1`**（`0.014%`）及 **`CBFB–CHEK1`**（`0.017%`）。

**关键词：** RIPTAC，诱导邻近，多组学整合，CPTAC，DepMap，PaxDb，化学计量门控，稳健秩聚合（RRA），靶蛋白安全性，治疗窗

---

## 1. 引言

传统的肿瘤靶向治疗主要依赖抑制致癌驱动蛋白活性，或利用 PROTAC 与分子胶诱导靶蛋白降解。这两种范式在实际转化中均面临反复出现的瓶颈：耐药性靶点突变、非催化支架功能难以抑制、E3 泛素连接酶低表达或缺失，以及当必需靶点缺乏肿瘤选择性抑制剂时治疗窗过窄。**调控性诱导邻近靶向嵌合体（RIPTACs）** 提供了一种机制截然不同的“扣押-致死”替代方案（Raina et al., 2024）。双功能小分子 RIPTAC 将一个在肿瘤中富集、在正常组织中理想情况下非必需的**靶蛋白（TP）**，与一个**泛必需效应蛋白（EP）**招募成稳定的非降解型三元复合物（`TP:RIPTAC:EP`）。由于有效隔离 EP 依赖同一细胞内区室中 TP 相对 EP 的化学计量过量，EP 活性仅在高表达 TP 的肿瘤细胞中被选择性关闭，而在低表达 TP 的重要正常器官中得以保留。

该概念的临床可行性已由 **HLD-0915**（JNJ-101556143）率先验证：这是一款靶向 AR–BRD4 的首创（first-in-class）RIPTAC 药物，目前正在开展针对转移性去势抵抗性前列腺癌（mCRPC）的 1/2 期开放标签临床试验（NCT06800313），旨在通过形成 AR:HLD-0915:BRD4 三元复合物，跨越多种 AR 基因组变异类型选择性清除 AR 阳性肿瘤细胞。

然而，要将 RIPTAC 的发现从 AR–BRD4 和 ER–BRD4 推广至广泛的实体瘤谱系，必须同时满足六项相互耦合的约束条件：

1. **亚细胞兼容性（Subcellular Compatibility）：** TP 与 EP 必须位于可接触的细胞内区室以支持三元复合物形成（排除分泌型/胞外蛋白）。
2. **化学计量可行性（Stoichiometric Feasibility）：** TP 的摩尔丰度必须等于或高于 EP，使 TP“汇（sink）”足以滴定并耗竭必需的 EP 蛋白池。
3. **治疗窗 / 肿瘤特异性（Therapeutic Window）：** TP 应在肿瘤组织中相对配对癌旁正常组织（NAT）显著过表达，且在健康关键器官（骨髓、心肌、肝脏、肾脏、大脑皮层）中尽量低表达。
4. **TP 非必需性 / 安全性（TP Non-Essentiality）：** 与传统抗肿瘤靶点相反，理想的 RIPTAC TP 本身不应是泛必需基因，以避免对正常增殖组织造成在靶毒性。
5. **效应蛋白必需性（Effector Essentiality）：** EP 的缺失或功能性隔离必须能在目标癌种中可靠杀伤癌细胞。
6. **双靶点可配体化能力（Dual Ligandability）：** *双端*靶点均须具备（或可开发）具有溶剂暴露导出矢量（exit vector）的小分子配体。

本研究将上述六项约束形式化为一个开源、可复现的评分框架（`RIPTAC_Score` 及其安全增强版 `RIPTAC_Score_Safe`），系统修复了五项真实世界公共数据库整合缺陷；在五个 CPTAC 癌种队列上完成了**三种化学计量表征**、**单特征基线**及 **Benjamini–Hochberg 多重检验校正（BH-FDR）** 评估；借助精确的**蛋白级与配对级过滤审计**定位了基准配对失配原因；实施了**联合门控超参数敏感性分析**（区分全空间与非零 Top-10% 子集秩稳定性）；并以**稳健秩聚合（RRA）**取代原始得分平均。在此基础上，我们进一步扩展至 **2,691 个 Pharos `Tclin`/`Tchem` 无偏靶点（147 万配对）**（P2）及 **13 器官 DLT 毒性 + 51 组织 RNA + Douglass（2013）精确三体平衡治疗窗模型**（P3），形成了完整的 V4 端到端发现与转化评估体系。

---

## 2. 方法

### 2.1 管线架构与多组学数据协调

全部公共数据集均通过编程方式获取，统一映射至 **UniProtKB/Swiss-Prot 经审阅人类蛋白登录号**（UniProt Consortium, 2023；共 20,429 条条目；主 HGNC 基因符号映射 20,188 条；Entrez GeneID 映射 19,253 条），并缓存至 Google Drive 以确保完全可复现（图 1）。开发过程中共识别并修复了五项关键公共数据库缺陷：

1. **HPA 接口迁移：** 旧版 `normal_tissue.tsv.zip` 在 HPA v24+ 中返回 HTTP 404；已迁移至新版 `normal_ihc_data.tsv.zip`（`normal_ihc_data.tsv`）。
2. **UniProt–HPA ID 映射修正：** UniProt 流式接口返回的 `xref_ensembl` 仅包含转录本 ID（`ENST`），与 `ENSG` 零匹配（`0/20,429`），会静默丢弃全部 HPA 记录。改为通过主 HGNC `Gene name` 映射后，成功恢复 `subcellular_location.tsv` 中的 **13,218** 个唯一蛋白（13,224 行）和 `normal_ihc_data.tsv` 中的 **12,957** 个唯一蛋白（1,152,524 行）。
3. **CPTAC 自动化获取替代：** Python `cptac` 库因 Zenodo API 记录 `8394329` 返回 HTTP 403 而失效。改用直连 **NCI Proteomic Data Commons (PDC)** GraphQL 接口获取乳腺癌前瞻队列 `PDC000120`（118 例原发肿瘤 / 18 例正常实体组织样本；Krug et al., 2020），并从 **LinkedOmics**（Vasaikar et al., 2018）获取 **LUAD**（110T/101N；Gillette et al., 2020）、**PDAC**（140T/75N；Cao et al., 2021）、**CCRCC**（110T/84N；Clark et al., 2019）和 **UCEC**（95T/49N；Dou et al., 2020）配对 Tumor/NAT 蛋白质组矩阵。
4. **DepMap CRISPR 数据镜像获取：** 从 `depmap.org` 与 Figshare 自动下载遭遇人机验证或 HTTP 403。本研究直接从官方 **Bioconductor ExperimentHub** 镜像获取 **DepMap Public 22Q2**（Dempster et al., 2021；`EH7554` `crispr_22Q2.rda` 与 `EH7558` `metadata_22Q2.rda`；覆盖 1,840 株细胞系、17,332 个映射基因、18,881,196 条依赖性测量值，其中乳腺 = 86、肺 = 274、胰腺 = 60、肾 = 60、子宫 = 40）。
5. **HPA 多细胞类型 IHC 聚合修正：** 由于 `normal_ihc_data.tsv` 在单个器官内包含多种细胞类型标注，直接逐行求和会导致惩罚项超过 1.0 并使 `S_spec` 变为负值。改为先对每个 `(protein, organ)` 取**最大 IHC 得分**，再跨越 5 个关键器官求和并除以 5，严格保证 `vital_ihc_penalty ∈ [0, 1]` 且 `S_spec ∈ [0, 1]`。此外额外记录 `vital_ihc_max`（任意关键器官中的最高 IHC 得分）用于转化分流。

```mermaid
flowchart LR
    subgraph Sources["公共多组学数据库"]
        U["UniProt Swiss-Prot<br/>(20,429 审阅蛋白)"]
        C["CPTAC 肿瘤 vs 癌旁<br/>(BRCA, UCEC, CCRCC, PDAC, LUAD)"]
        H["HPA v24+<br/>(亚细胞定位 & 正常 IHC)"]
        P["PaxDb 5.0<br/>(17,469 ppm 蛋白)"]
        D["DepMap 22Q2 Chronos<br/>(17,332 基因; 1,840 细胞系)"]
        CH["ChEMBL REST API<br/>(556/696 已缓存; 171 具配体)"]
    end

    subgraph Engine["RIPTAC 核心评分引擎 (V2)"]
        S1["S_spec: Tumor/NAT log2FC<br/>× (1 − 关键器官 IHC 惩罚)"]
        S2["S_ess: 泛癌+谱系 Chronos<br/>混合 Sigmoid 映射"]
        S3["S_lig: 归一化最大 pChEMBL<br/>几何平均"]
        G1["G_loc: 亚细胞共定位门控"]
        G2["G_stoich: 化学计量门控<br/>(CPTAC vs PaxDb vs Hybrid)"]
        G3["Safe-TP 因子:<br/>1 − S_ess(TP)"]
    end

    subgraph Outputs["验证与候选发现"]
        R["RIPTAC_Score_Safe =<br/>G_loc × G_stoich × (1 − S_ess(TP))<br/>× (0.4 S_spec + 0.3 S_ess + 0.3 S_lig)"]
        V["5 队列基准评估、BH-FDR、<br/>审计与 200× 联合敏感性"]
        N["RRA 泛癌种共识<br/>Safe-TP 候选 (SFN/NNMT/CBFB 轴)"]
    end

    U --> S1
    C --> S1
    C --> G2
    H --> S1
    H --> G1
    P --> G2
    D --> S2
    D --> G3
    CH --> S3
    S1 --> R
    S2 --> R
    S3 --> R
    G1 --> R
    G2 --> R
    G3 --> R
    R --> V
    R --> N
```

**Figure 1. RIPTAC target–effector discovery architecture (V2 core scoring engine; extended in V3/V4 with P2 unbiased Pharos screening and P3 therapeutic-window auditing).** （图 1：RIPTAC 靶点–效应蛋白发现架构。V2 核心评分引擎将六大公共多组学资源统一映射至 UniProtKB/Swiss-Prot 登录号，计算肿瘤特异性 `S_spec`、效应必需性 `S_ess`、双靶可配体性 `S_lig`，并叠加亚细胞共定位 `G_loc`、化学计量门控 `G_stoich`（比较 CPTAC、PaxDb 与 Hybrid 肿瘤校正模式）以及 TP 非必需性因子 `1 − S_ess(TP)`；V3/V4 阶段进一步扩展至 P2 无偏 Pharos 蛋白质组筛查与 P3 13 器官 DLT 治疗窗定量审计。）

### 2.2 化学计量模式：CPTAC、PaxDb 5.0 与肿瘤校正混合丰度（Hybrid）

我们从 **PaxDb 5.0**（Huang et al., 2023）获取人类全生物体整合蛋白丰度文件（`9606-WHOLE_ORGANISM-integrated.txt`，单位 ppm），通过 UniProt ID Mapping API 将 Ensembl 蛋白 ID（`ENSP`）映射至经审阅 Swiss-Prot 登录号，共获得 **17,469** 个蛋白（$A_{\text{PaxDb}}(i) = \log_2(\text{ppm}(i)+1)$）。针对静态全身均值无法反映肿瘤特异性上调的局限，我们在 `G_stoich` 中系统比较了**三种化学计量表征**：

1. **CPTAC 相对比值：** 队列内质谱测得的肿瘤中位丰度（`tumor_abundance`）。
2. **PaxDb 全生物体绝对丰度：** TP 与 EP 均采用 $A_{\text{PaxDb}}(i)$。
3. **Hybrid 肿瘤校正混合丰度：** $A_{\text{tumor}}(i) = A_{\text{PaxDb}}(i) + \log_2\text{FC}_{\text{T/NAT}}(i)$（若某 EP 缺乏该队列质谱定量，则回退使用 $A_{\text{PaxDb}}$）。

### 2.3 ChEMBL 生物活性获取与覆盖率审计

针对 7 个基准蛋白（`AR`、`ER`、`TP53`、`BRD4`、`CREBBP`、`EP300`、`PLK1`）、各队列肿瘤上调排名前 120 蛋白以及 DepMap 泛癌必需排名前 150 基因的并集（共 **696 个唯一靶点**），我们以 40 个为一批次调用 **ChEMBL REST API**（Zdrazil et al., 2024）检索单蛋白靶点（`target_type=SINGLE PROTEIN`），继而提取结合实验（`assay_type=B`，`standard_type ∈ {IC50, Ki, Kd}`）的 `pChEMBL` 值，并采用分级高亲和力探针（`≥ 8.5`、`≥ 7.5`，随后无排序 `limit=50` 且 `only=pchembl_value`）绕开服务端全表排序超时问题。在 210 s Colab 运行预算内，**556/696（79.9%）** 个靶点完成查询并缓存至本地（140 个超时，已在局限性中说明），共识别 **171 个具配体蛋白**，完整覆盖全部 7 个基准对照蛋白（表 1）。

| 基因符号 | UniProt ID | 角色 | 最大结合 `pChEMBL` | `L_score` | 是否在 PaxDb | HPA `Enh/Supp` | `Chronos_pan` | `S_ess` (BRCA) | CPTAC 质谱检出 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **AR** | `P10275` | TP | 8.70 | 0.925 | 是 | 是 | +0.027 | 0.044 | BRCA, UCEC, CCRCC |
| **ER (ESR1)** | `P03372` | TP | 9.00 | 1.000 | 是 | **否** | −0.029 | 0.057 | BRCA, UCEC |
| **TP53** | `P04637` | TP | 6.12 | 0.280 | 是 | 是 | +0.146 | 0.030 | 全部 5 个队列 |
| **BRD4** | `O60885` | EP | 9.40 | 1.000 | 是 | 是 | −1.047 | 0.760 | BRCA, UCEC, CCRCC, PDAC |
| **CREBBP (CBP)** | `Q92793` | EP | 9.03 | 1.000 | 是 | 是 | −0.043 | **0.065** | 全部 5 个队列 |
| **EP300 (p300)** | `Q09472` | EP | 9.92 | 1.000 | 是 | 是 | −0.229 | 0.118 | 全部 5 个队列 |
| **PLK1** | `P53350` | EP | 9.10 | 1.000 | 是 | 是 | −2.323 | 0.998 | UCEC, CCRCC, PDAC, LUAD |

**表 1. 基准蛋白生物活性、必需性与多组学覆盖审计。** 加粗项标示导致基准配对在过滤中被剔除的确切原因（`ER`：缺少 HPA `Enhanced`/`Supported` 亚细胞可靠性标记；`CREBBP`：因与 `EP300` 存在旁系同源功能缓冲，单基因 `S_ess < 0.10`）。

### 2.4 定量评分函数与 Safe-TP 安全扩展

对于任意有序候选配对 `(TP, EP)`（满足 `TP ≠ EP`）：

$$\text{RIPTAC\_Score}(\text{TP}, \text{EP}) = G_{\text{loc}} \cdot G_{\text{stoich}} \cdot \big(w_{\text{spec}}\, S_{\text{spec}} + w_{\text{ess}}\, S_{\text{ess}} + w_{\text{lig}}\, S_{\text{lig}}\big)$$

默认权重设定为 $w_{\text{spec}}=0.40$、$w_{\text{ess}}=0.30$、$w_{\text{lig}}=0.30$，各组成项定义如下：

- **肿瘤特异性（`S_spec`）：** $S_{\text{spec}}(\text{TP}) = \text{clip}(\Delta / 3.0,\, 0,\, 1) \cdot (1 - P_{\text{vital}}(\text{TP}))$，其中 $\Delta = \log_2\text{FC}_{\text{T/NAT}}$，$P_{\text{vital}} = \frac{1}{5}\sum_{o\in O}\max_{c\in\text{cells}(o)} \text{IHC}(\text{TP}, o, c)$，覆盖骨髓、心肌、肝脏、肾脏与大脑皮层五种关键器官（`Not detected=0, Low=1, Medium=2, High=3`，并除以 3 归一化）。
- **效应蛋白必需性（`S_ess`）：** $S_{\text{ess}}(\text{EP}) = 1 / [1 + \exp(4.0 \cdot (C_{\text{eff}} + 0.75))]$，其中 $C_{\text{eff}} = 0.5\,C_{\text{pan}} + 0.5\,C_{\text{lineage}}$。
- **双靶点可配体化能力（`S_lig`）：** $S_{\text{lig}} = \sqrt{L_{\text{TP}} \cdot L_{\text{EP}}}$，其中 $L_i = \text{clip}((\text{pChEMBL}_i - 5.0)/4.0, 0, 1)$。
- **亚细胞共定位门控（`G_loc`）：** 限定使用 HPA `Enhanced`/`Supported` 高置信注释。若任一蛋白为 `Secreted`（分泌型）则取 `0.0`；共同定位于 `Nucleus` 或 `Cytosol` 取 `1.0`；胞质 TP 配对核内 EP 取 `0.6`；其余情形取 `0.0`。
- **化学计量过量门控（`G_stoich`）：** $G_{\text{stoich}} = 1 / [1 + \exp(-k \cdot (A_{\text{TP}} - A_{\text{EP}} - \theta))]$，默认 $k = 1.5$、$\theta = 0.0$。
- **Safe-TP 安全扩展（`RIPTAC_Score_Safe`）：** 为防止泛必需酶充当高毒性的 TP 支架，在原分数上乘以基于 `Chronos_pan(TP)` 计算的 $(1 - S_{\text{ess}}(\text{TP}))$（在 Safe-TP 泛癌共识发现中额外施加硬过滤 `Chronos_pan(TP) > −0.5`）。

候选过滤保留两端 `L_score ≥ 0.10`、`S_ess(EP) ≥ 0.10` 及 `tp_abundance_pct = 0.0`（同时在消融实验中直接检验了经验性阈值 `0.6` 的后果）。

### 2.5 验证策略、多重检验校正、稳健秩聚合（RRA）与敏感性分析

基准评估采用五组文献报道的 RIPTAC/诱导邻近配对（`AR–BRD4`、`ER–BRD4`、`AR–CBP`、`AR–p300`、`TP53–PLK1`）。我们系统对比了**五种评分变体**（`CPTAC`、`PaxDb`、`PaxDb + Safe-TP`、`Hybrid`、`Hybrid + Safe-TP`）与**三种单特征基线**（仅 `TP log₂FC`、仅 `EP S_ess`、仅 `S_lig`），计算指标包括 AUROC、AUPRC、单侧 Mann–Whitney *U* 检验 *p* 值、跨五个队列的 **Benjamini–Hochberg FDR（*q*）** 以及富集因子（$\text{EF}_5\%$、$\text{EF}_{10}\%$）。

为避免 `PDAC`（MD 强度）与 `BRCA/UCEC/CCRCC/LUAD`（TMT 比值）间的量纲差异扭曲泛癌平均排序，对 5/5 队列均出现的候选配对（排除基准对）按各队列百分位秩执行**精确稳健秩聚合（RRA）**（Kolde et al., 2012）。

敏感性分析（**200 次蒙特卡洛迭代**，`seed=42`）对比了两种扰动方案：（i）**仅扰动线性权重**（`±0.15`，重新归一化）；（ii）**线性权重与全部五个门控超参数联合扰动**（`k ~ U[0.5, 3.0]`、`θ ~ U[-1.5, +1.5]`、`g_cross ~ U[0.2, 0.8]`、`fc_denom ~ U[1.5, 5.0]`、`ess_mid ~ U[-1.0, -0.5]`），同时报告**全空间 Spearman *ρ*** 与**非零 Top-10% 子集 Spearman *ρ***。

### 2.6 无偏全蛋白质组扩展（P2）：Pharos、UniProt 补全、负对照与结构就绪评估

为彻底消除 696 靶点 ChEMBL 预选偏倚并评估转化可行性，我们构建了四项 P2 扩展（`scripts/run_p2_upgrades.py`）：

1. **无偏 Pharos 可成药蛋白质组：** 通过 **Pharos GraphQL API**（Kelleher et al., 2023）获取全部人类 `Tclin`（704 个）与 `Tchem`（1,902 个）靶点，并与本地 ChEMBL `pChEMBL` 缓存合并，得到 **2,691** 个经审阅蛋白（有 ChEMBL `pChEMBL` 时优先使用精确值，否则按 `Tclin ∈ [0.85, 1.00]` 结合 `log₁₀(drug_count + 1)`、`Tchem ∈ [0.45, 0.85]` 结合 `log₁₀(ligand_count + 1)` 赋分）。将全部 `Tclin`/`Tchem` TP（`L_score ≥ 0.45`，并入基准与负对照蛋白）同全部 `Tclin`/`Tchem` EP（`L_score ≥ 0.45`、`S_ess ≥ 0.25`，并入基准效应蛋白）配对，单队列评估规模达 **257,661–333,070 对（累计 1,470,630 对）**。
2. **UniProt 亚细胞定位补全与负对照构建：** 将 UniProt 经审阅人类 `cc_subcellular_location` 注释（17,363 条）作为 HPA `Enhanced`/`Supported`（5,734 条）的回退来源，合并后共覆盖 **17,520** 个定位蛋白，成功使 **`ER (P03372)`** 重返基准集。负对照集由 12 个分泌/胞外蛋白（`ALB`、`TF`、`FN1`、`APOB`、`HP`、`FGG`、`SERPINA1`、`CXCL12`、`C3`、`AHSG`、`HPX`、`A2M`）与全部区室不兼容配对（`G_loc = 0.0`）组成。
3. **1,000 次置换零假设检验：** 在每个队列中随机抽取 `n_pos` 对重复 1,000 次，比较随机均值与基准配对实测 `RIPTAC_Score_Safe` 均值，计算经验 *p* 值。
4. **前列腺组织数据深度探测与阶段 2 结构分流：** 核查了 DepMap 22Q2 中 **14 株前列腺癌细胞系**（`LNCaP`、`VCaP`、`22Rv1`、`PC-3`、`DU 145`、`MDA PCa 2b` 等）、**PaxDb 5.0** 前列腺组织（`9606-PROSTATE_GLAND-integrated.txt`）及 **LinkedOmics TCGA-PRAD**。同时对 18 个唯一基准与头号无偏共识蛋白批量检索 **RCSB PDB**（Burley et al., 2023）实验结构数与配体共晶数、**Open Targets Platform**（Ochoa et al., 2023）小分子可成药性标记（`Approved Drug`、`Phase 1+`、`Structure with Ligand`、`HQ Ligand`、`HQ Pocket`）及 **AlphaFold DB**（Varadi et al., 2024）模型可用性。

### 2.7 定量治疗窗与 13 器官正常组织毒性评估模块（P3）

为直接量化正常细胞毒性与机制性治疗窗（`scripts/run_p3_therapeutic_window.py`），本研究整合了两个互补层级：

1. **13 器官扩展 DLT 安全图谱与 51 组织共识 RNA 图谱：** 在原有 5 个关键器官（骨髓、心肌、肝脏、肾脏、大脑皮层）基础上，新增 **8 个常见剂量限制性毒性（DLT）器官**（皮肤、食管、胃、十二指肠、小肠、结肠、肺、胰腺），同时结合 `normal_ihc_data.tsv`（按器官取最大 IHC；合并 `skin 1`/`2` 与 `stomach 1`/`2`）及 HPA **共识 RNA-seq 图谱**（`rna_tissue_consensus.tsv`，整合 GTEx 与 HPA 共 **51 种正常人体组织**，单位 `nTPM`）。同时修复了 UniProt 自由文本亚细胞定位解析缺陷——在 `Note=` 关键字前截断文本，准确将 `ER (P03372)` 恢复为 `{'Nucleus', 'Cytosol'}`。
2. **精确三体结合质量作用治疗窗模型：** 遵循 **Douglass 等人（2013）** 数学框架，通过二次质量守恒精确求解游离药物浓度 $[L]_f$ 下的肿瘤三元复合物占率（$f_{\text{tern,tum}}$）、正常器官三元复合物占率（$f_{\text{tern,nrm}}$）与非复合物态 **EP 二元抑制剂占率（$f_{\text{bin,EP}}$）**：

   $$[TP\cdot L\cdot EP] = \frac{\alpha\,[L]_f}{K_{d,TP}\,K_{d,EP}}\,[TP]_f\,[EP]_f, \qquad f_{\text{tox,normal}} = f_{\text{tern,nrm}} + f_{\text{bin,EP}}$$

   定义 $f_{\text{tern,tum}} = 0.50$ 时为 $\text{EC}_{50,\text{tum}}$、$f_{\text{tox,nrm}} = 0.50$ 时为 $\text{TC}_{50,\text{nrm}}$，**治疗指数（Therapeutic Index）**为 $\text{TI} = \text{TC}_{50,\text{nrm}} / \text{EC}_{50,\text{tum}}$；并在 $[L]_f \in [10^{-11}, 10^{-4}]\text{ M}$ 剂量范围与 `7 × 7` 药物化学相图（`Kd,EP/Kd,TP ∈ [0.1, 100]`，`α ∈ [0.5, 100]`）内系统扫描。
3. **干净治疗窗（Clean-Window）泛癌种重排：** 对无偏 Pharos `Tclin`/`Tchem` TP 施加 **`Chronos_pan > −0.5`** 与 **`dlt13_ihc_max ≤ 0.34`**（全部 13 个 DLT 器官 IHC 最高不超过 `Low`），并乘以平滑 RNA 安全权重 $1 / [1 + \log(1 + \max\text{nTPM}_{\text{DLT13}} / 25)]$，随后跨 5 个 CPTAC 队列执行精确 RRA 聚合。

---

## 3. 结果

### 3.1 精确基准过滤审计揭示 `ER–BRD4` 与 `AR–CBP` 失配原因

在五个 CPTAC 队列中，多组学交集共产生 **4,673–5,401** 个待评估 TP–EP 配对/队列（累计 **25,893** 次队列–配对评估）。系统过滤审计（表 2）将每一例基准缺失都精确定位到了具体的数据库属性：

- **`TP53–PLK1`** 在 **5/5 个队列** 中均成功评分（PaxDb/Hybrid 模式下；CPTAC 丰度模式下 `PDC000120` 缺失 `PLK1` 质谱定量）。
- **`AR–BRD4`** 与 **`AR–p300`** 在 **BRCA、UCEC、CCRCC** 中成功评分，但在 LUAD 和 PDAC 中因 `AR` 未在对应 CPTAC 蛋白质组矩阵中检出而缺失。
- **`ER–BRD4`** 在**全部队列**中被剔除，唯一原因是 `ER (P03372)` 缺少 HPA 的 `Enhanced` 或 `Supported` 亚细胞可靠性标记（尽管其在 PaxDb、DepMap、ChEMBL `pChEMBL=9.0` 以及 CPTAC BRCA/UCEC 中均完整存在）。
- **`AR–CBP`** 在**全部队列**中被剔除，唯一原因是 `CREBBP (Q92793)` 的单基因 DepMap `S_ess = 0.050–0.065`（`< 0.10`），反映了其与旁系同源蛋白 `EP300` 的功能冗余缓冲。

| 基准配对 | BRCA | UCEC | CCRCC | PDAC | LUAD |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **`TP53–PLK1`** | **已评分** | **已评分** | **已评分** | **已评分** | **已评分** |
| **`AR–BRD4`** | **已评分** | **已评分** | **已评分** | `TP_missing_CPTAC` | `TP_missing_CPTAC` |
| **`AR–p300`** | **已评分** | **已评分** | **已评分** | `TP_missing_CPTAC; EP_low_S_ess(0.069)` | `TP_missing_CPTAC; EP_low_S_ess(0.095)` |
| **`AR–CBP`** | `EP_low_S_ess(0.065)` | `EP_low_S_ess(0.052)` | `EP_low_S_ess(0.051)` | `TP_missing_CPTAC; EP_low_S_ess(0.050)` | `TP_missing_CPTAC; EP_low_S_ess(0.056)` |
| **`ER–BRD4`** | `TP_missing_HPA_EnhSupp` | `TP_missing_HPA_EnhSupp` | `TP_missing_CPTAC; TP_missing_HPA_EnhSupp` | `TP_missing_CPTAC; TP_missing_HPA_EnhSupp` | `TP_missing_CPTAC; TP_missing_HPA_EnhSupp` |

**表 2. 五个 CPTAC 队列中全部五组基准配对的逐步过滤审计。**

### 3.2 跨癌种基准评估：化学计量、Safe-TP、单特征基线与 BH-FDR

全部五个队列呈现高度一致的两大定量规律（表 3；图 3A 与图 4A）：

1. **绝对化学计量全面击败相对质谱比值：** PaxDb 在 **5/5 个队列** 中均优于 CPTAC TMT 比值（ΔAUROC **+0.024 至 +0.268**：BRCA `0.733 vs. 0.585`，UCEC `0.706 vs. 0.470`，CCRCC `0.717 vs. 0.637`，PDAC `0.940 vs. 0.916`，LUAD `0.972 vs. 0.704`）。但基线 PaxDb 单独使用时尚未通过 FDR 0.05（全部队列 `q = 0.1045`），体现了 *n* = 1–3 正样本下的统计检验力限制。
2. **引入 Safe-TP 因子（`1 − S_ess(TP)`）实现 5/5 队列 BH-FDR 显著并超越全部单特征基线：** `PaxDb + Safe-TP` 将 AUROC 提升至 **0.914–0.990**，`Hybrid + Safe-TP` 达到 **0.903–0.977** 且 **`BH-FDR q = 0.0116`（BRCA、UCEC、CCRCC）与 `q = 0.0478`（PDAC、LUAD）**——全面胜过 `log₂FC`-only（0.102–0.696）、`S_ess`-only（0.325–0.822）及 `S_lig`-only（0.381–0.749）。*（注：如第 4.2 节所述，PDAC 与 LUAD 的 `n_pos = 1`，此时 AUROC 等价于 `1 − 百分位排名`，因此下文同时报告排名百分位。）*

| 队列 (*n*_pos) | CPTAC 比值 | PaxDb | **PaxDb + Safe-TP** | Hybrid (Pax+FC) | **Hybrid + Safe-TP** | 仅 `log₂FC` | 仅 `S_ess` | 仅 `S_lig` | *p* (PaxDb) | *q* (BH-FDR PaxDb) | *p* (Hyb+Safe) | ***q* (BH-FDR Hyb+Safe)** |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **BRCA** (3) | 0.5846 | 0.7332 | **0.9203** | 0.7544 | **0.9287** | 0.6716 | 0.3694 | 0.7485 | 0.0774 | 0.1045 | 0.0044 | **0.0116** |
| **UCEC** (3) | 0.4700 | 0.7059 | **0.9135** | 0.6755 | **0.9031** | 0.1022 | 0.3694 | 0.7458 | 0.1045 | 0.1045 | 0.0069 | **0.0116** |
| **CCRCC** (3) | 0.6373 | 0.7166 | **0.9151** | 0.7142 | **0.9085** | 0.4044 | 0.3249 | 0.7491 | 0.0933 | 0.1045 | 0.0064 | **0.0116** |
| **PDAC** (1) | 0.9160 | 0.9399 | **0.9825** | 0.9358 | **0.9729** | 0.6964 | 0.8221 | 0.3861 | 0.0605 | 0.1045 | 0.0478 | **0.0478** |
| **LUAD** (1) | 0.7039 | 0.9717 | **0.9897** | 0.9493 | **0.9771** | 0.6184 | 0.8223 | 0.3808 | 0.0476 | 0.1045 | 0.0458 | **0.0478** |

**表 3. 跨癌种 AUROC 基准比较（化学计量模式、Safe-TP 扩展、单特征基线与 Benjamini–Hochberg FDR）。**

在 **BRCA** 中，**Hybrid 肿瘤校正丰度**（`A_PaxDb + log₂FC_T/NAT`）使全部三组基准配对的化学计量门控均朝生物物理预期方向优化（表 4）：**`AR–BRD4`** 的 `G_stoich` 几乎翻倍（`0.038 → 0.071`），**`AR–p300`** 明显提升（`0.548 → 0.697`，排名 `1,536 → 1,279`），**`TP53–PLK1`** 升至 `0.991`。而在 `AR` 未相对癌旁上调的 **UCEC** 中，Hybrid 丰度恰当地降低了 `AR` 配对得分（`AR–p300`：`0.548 → 0.278`）。

| 队列 | 配对 | PaxDb `G_stoich` | PaxDb 排名 / 总数 | **Hybrid `G_stoich`** | Hybrid 排名 / 总数 | TP `S_ess` |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **BRCA** | `TP53–PLK1` | 0.972 | 120 / 5,165 (2.32%) | **0.991** | 124 / 5,165 | 0.027 |
| **BRCA** | `AR–p300` | 0.548 | 1,536 / 5,165 (29.74%) | **0.697** | **1,279 / 5,165** | 0.043 |
| **BRCA** | `AR–BRD4` | 0.038 | 2,482 / 5,165 (48.05%) | **0.071** | **2,406 / 5,165** | 0.043 |
| **UCEC** | `TP53–PLK1` | 0.972 | 450 / 5,343 (8.42%) | 0.929 | 563 / 5,343 | 0.027 |
| **UCEC** | `AR–p300` | 0.548 | 1,729 / 5,343 (32.36%) | 0.278 | 2,004 / 5,343 | 0.043 |
| **UCEC** | `AR–BRD4` | 0.038 | 2,538 / 5,343 (47.50%) | 0.017 | 2,637 / 5,343 | 0.043 |
| **CCRCC** | `TP53–PLK1` | 0.972 | 363 / 5,401 (6.72%) | **0.991** | 370 / 5,401 | 0.027 |
| **CCRCC** | `AR–p300` | 0.548 | 1,688 / 5,401 (31.25%) | 0.546 | 1,712 / 5,401 | 0.043 |
| **CCRCC** | `AR–BRD4` | 0.038 | 2,545 / 5,401 (47.12%) | 0.038 | 2,552 / 5,401 | 0.043 |

**表 4. 全生物体 PaxDb 与 Hybrid 肿瘤校正化学计量（`A_PaxDb + log₂FC_T/NAT`）在基准配对上的表现比较。** 在 `PDAC` 与 `LUAD` 中，`TP53–PLK1` 的 PaxDb 基线排名分别为 320 / 5,311（6.03%）和 133 / 4,673（2.85%）。

### 3.3 扩展门控消融、丰度过滤陷阱与诚实敏感性分析

扩展消融实验（图 2C；表 5）证实**两道生物物理门控缺一不可**：移除 `G_stoich` 使 AUROC 下降 **−0.105**（BRCA）和 **−0.181**（UCEC）；移除 `G_loc` 使 AUROC 下降 **−0.113**（BRCA）和 **−0.126**（UCEC）；同时移除二者则令 UCEC 跌至随机水平以下（**0.394，−0.312**）。相反，加入 `Safe-TP (1 − S_ess(TP))` 将 **UCEC EF₅% 从 0.0× 跃升至 6.65×**，AUROC 升至 **0.914**（BRCA：**0.920**）。

| 模型变体 | BRCA AUROC | BRCA EF₅% | UCEC AUROC | UCEC EF₅% | UCEC EF₁₀% |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Safe-TP (`PaxDb × (1−S_ess(TP))`)** | **0.9203** | **6.65×** | **0.9135** | **6.65×** | — |
| **Hybrid (`A_PaxDb + log₂FC`)** | 0.7544 | **6.65×** | 0.6755 | 0.00× | — |
| **完整模型 (`PaxDb`)** | 0.7332 | **6.65×** | 0.7059 | 0.00× | 3.33× |
| 移除化学计量门控 (`G_stoich = 1`) | 0.6282 | 0.00× | 0.5245 | 0.00× | 0.00× |
| 移除亚细胞定位门控 (`G_loc = 1`) | 0.6206 | 6.65× | 0.5798 | 0.00× | 0.00× |
| 移除全部门控（线性加权和） | 0.6030 | 0.00× | 0.3944 | 0.00× | 0.00× |
| CPTAC 相对比值（替代 PaxDb） | 0.5846 | 0.00× | 0.4700 | 0.00× | 0.00× |

**表 5. BRCA 与 UCEC 中跨门控、化学计量来源及 Safe-TP 扩展消融结果。** 此外，若硬性施加 60% 分位肿瘤丰度截断（`tp_abundance_pct = 0.6`），将直接丢弃 UCEC 全部正对照（`n_pos = 0`），并将 BRCA 缩减至 475 对（`n_pos = 2`，AUROC = 0.718）。

为规避“门控主导导致的权重敏感性虚高”，我们进行了 **200 次蒙特卡洛扰动**，同时比较仅扰动权重与**联合扰动权重 + 5 项门控超参数**，并同时汇报全空间与**非零 Top-10% 子集** Spearman *ρ*（图 4D）：

- **BRCA：**
  - *仅扰动权重（±0.15）：* 全空间 *ρ* = **0.9993**（最低 0.9968）；**Top-10% *ρ* = 0.9217**（最低 0.7711）；AUROC = **0.7329 ± 0.0086**。
  - *权重 + 门控联合扰动（`k, θ, g_cross, fc_denom, ess_mid`）：* 全空间 *ρ* = **0.9913**（最低 0.9660）；**Top-10% *ρ* = 0.7597**（最低 0.3866）；AUROC = **0.7319 ± 0.0176**。
- **UCEC：**
  - *仅扰动权重（±0.15）：* 全空间 *ρ* = **0.9993**（最低 0.9966）；**Top-10% *ρ* = 0.9219**（最低 0.7587）；AUROC = **0.7055 ± 0.0070**。
  - *权重 + 门控联合扰动：* 全空间 *ρ* = **0.9919**（最低 0.9685）；**Top-10% *ρ* = 0.7668**（最低 0.3675）；AUROC = **0.7019 ± 0.0151**。

可见全空间 *ρ*（>0.99）主要反映稳定的“零 vs 非零”门控边界；而在 **Top-10% 头部子集内**，具体排序对化学计量斜率与阈值参数存在合理敏感性（`ρ ≈ 0.76`），但整体判别性能 AUROC 仍高度稳健（波动仅 `±0.015–0.018`）。

### 3.4 Safe-TP 稳健秩聚合清除高毒支架并突出 `SFN` 靶点轴

在未引入 TP 安全性的 **Baseline RRA** 中，泛癌共识前 10 名有 7 对依赖**泛必需且在关键器官高表达的细胞周期酶**（`CDK1`：`Chronos_pan = −2.042`，`vital_ihc_max = 0.667`；`TOP2A`：`Chronos_pan = −1.911`，`vital_ihc_max = 1.000`）。施加 **Safe-TP RRA**（`Chronos_pan(TP) > −0.5`，图 4B–C；表 6）后，这些高毒支架被彻底清除，非必需支架蛋白 **`SFN`（stratifin / 14-3-3σ；`Chronos_pan = −0.110`，5 个关键器官 IHC 全零 `vital_ihc_max = 0.000`）** 占据了第 **#1–#6、#8–#10 与 #12 名**。相同排序在 **Hybrid + Safe-TP RRA** 下完全复现（`SFN–PLK1` 平均 **0.54%**、`SFN–CHEK1` **0.58%**、`SFN–WEE1` **0.64%**、`SFN–KIF11` **0.71%**、`SFN–BRD4` **1.45%**）。相比之下，`SLC16A3–WEE1` 与 `PNP–KIF11` 的 `vital_ihc_max = 1.000`，提示需警惕其关键器官在靶风险。

| Safe-TP 排名 | 配对 (TP–EP) | 平均百分位 (%) | `TP Chronos_pan` | `TP vital_ihc_max` | BRCA (%) | UCEC (%) | CCRCC (%) | PDAC (%) | LUAD (%) |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1 | **`SFN–PLK1`** | **0.28%** | −0.110 | **0.000** | 0.48% | 0.77% | **0.04%** | **0.04%** | **0.04%** |
| 2 | **`SFN–CHEK1`** | **0.33%** | −0.110 | **0.000** | 0.53% | 0.86% | 0.09% | 0.09% | 0.09% |
| 3 | **`SFN–WEE1`** | **0.37%** | −0.110 | **0.000** | 0.57% | 0.90% | 0.13% | 0.13% | 0.13% |
| 4 | **`SFN–KIF11`** | **0.44%** | −0.110 | **0.000** | 0.66% | 1.03% | 0.17% | 0.17% | 0.17% |
| 5 | **`SFN–TOP2A`** | **0.55%** | −0.110 | **0.000** | 0.88% | 1.20% | 0.21% | 0.22% | 0.22% |
| 6 | **`SFN–RPA1`** | **1.01%** | −0.110 | **0.000** | 1.76% | 1.72% | 0.39% | 0.44% | 0.74% |
| 7 | `SLC16A3–WEE1` | 1.04% | −0.127 | 1.000 | **0.04%** | 0.73% | 0.34% | 2.05% | 2.05% |
| 8 | **`SFN–BRD4`** | **1.03%** | −0.110 | **0.000** | 2.11% | 1.93% | 0.56% | 0.26% | 0.31% |
| 9 | **`SFN–SNRNP200`** | **1.17%** | −0.110 | **0.000** | 2.16% | 1.97% | 0.60% | 0.52% | 0.61% |
| 10 | **`SFN–HCFC1`** | **1.11%** | −0.110 | **0.000** | 2.20% | 2.02% | 0.47% | 0.35% | 0.52% |
| 11 | `PNP–KIF11` | 0.95% | +0.039 | 1.000 | 0.13% | 0.13% | 0.94% | 1.26% | 2.27% |
| 12 | **`SFN–CCNA2`** | **1.21%** | −0.110 | **0.000** | 2.33% | 2.32% | 0.52% | 0.39% | 0.48% |

**表 6. 基于精确 RRA 的 Safe-TP（`Chronos_pan > −0.5`，PaxDb）泛癌种共识新配对 Top 12（全部 RRA *p* < 10⁻¹⁰，覆盖 5/5 队列，已排除基准配对）。** 作为对照，未过滤安全性的 Baseline RRA Top 10 由 `CDK1–PLK1`（0.21%，`−2.042`）、`TOP2A–WEE1`（0.21%，`−1.911`）、`CDK1–CHEK1`（0.23%）、`CDK1–WEE1`（0.25%）与 `TOP2A–PLK1`（0.25%）主导。*（注：`vital_ihc_max` 仅覆盖 5 个核心关键器官；`SFN` 在皮肤、食管等鳞状上皮的毒性风险见第 3.6 节 P3 扩展审计。）*

### 3.5 无偏全蛋白质组发现（147 万配对）：置换显著性、`NNMT` 与结构就绪度

借助 **Pharos `Tclin`/`Tchem`（2,691 个经审阅蛋白）** 与 **UniProt 定位回退（17,520 个蛋白）** 消除 696 靶点预选偏倚后，搜索空间扩大了 **57 倍**，达 **1,470,630 次队列–配对评估**（每队列 257,661–333,070 对；表 7；图 5A–B）。值得强调的是，在纳入全部补全基准配对后，**全部 5/5 个 CPTAC 队列仍通过了 1,000 次经验置换检验（`p < 0.05`）**：

| 队列 | 无偏配对规模 (`TP × EP`) | `n_pos` | 基线 AUROC | **Safe-TP AUROC** | **1,000× 置换 *p*** | Hybrid+Safe AUROC | **vs. 负对照** | `TP53–PLK1` 排名 (%) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **BRCA** | 257,661 (1,222 × 211) | **5** | 0.720 | **0.744** | **0.027** | **0.763** | **0.899** | **325 / 257,661 (0.13%)** |
| **UCEC** | 288,077 (1,420 × 203) | **5** | 0.727 | **0.751** | **0.048** | 0.743 | **0.899** | **3,463 / 288,077 (1.20%)** |
| **CCRCC** | 309,437 (1,503 × 206) | **4** | 0.852 | **0.879** | **0.026** | **0.880** | **0.999** | **2,894 / 309,437 (0.94%)** |
| **PDAC** | 333,070 (1,572 × 212) | 1 | 0.985 | **0.993** | **0.007** | **0.993** | **1.000** | **2,226 / 333,070 (0.67%)** |
| **LUAD** | 282,385 (1,385 × 204) | 1 | 0.997 | **0.999** | **0.004** | **0.998** | **1.000** | **328 / 282,385 (0.12%)** |

**表 7. 五个 CPTAC 队列上无偏 Pharos `Tclin`/`Tchem` 全蛋白质组基准结果（累计 1,470,630 对）。** 对比人工整理分泌/区室不兼容负对照集时，全部队列 AUROC 达 `0.899–1.000`。其中 `AR–p300` 在 BRCA/UCEC/CCRCC 位列前 `11.3%–12.1%`，`AR–CBP` 位列前 `13.9%–15.3%`；而 `ER–BRD4` 在 P2 阶段因 UniProt 自由文本注释误匹配 `Secreted` 关键字导致 `G_loc = 0.0`（已在第 3.6 节 P3 模块中通过截断 `Note=` 修复）。

**无偏筛查发掘出 V1 中完全不可见的全新泛癌靶点轴：** 未被原始 556 靶点 ChEMBL 子集收录的 **烟酰胺 *N*-甲基转移酶（`NNMT`）** 跃居五个 CPTAC 队列的 **#1 无偏 Safe-TP 支架**（图 5C；表 8），**`SFN`（14-3-3σ）** 紧随其后（位列 #5、#6、#9、#11），同时 **`CASP3–KIF11`** 进入前十（#8，平均 0.036%）。

| 排名 | 配对 (TP–EP) | 平均百分位 (%) | BRCA (%) | UCEC (%) | CCRCC (%) | PDAC (%) | LUAD (%) | PDB (配体/总数) TP + EP |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| 1 | **`NNMT–KIF11`** | **0.0121%** | 0.00% | 0.01% | 0.00% | 0.02% | 0.02% | 29/33 + 62/62 |
| 2 | **`NNMT–POLD1`** | **0.0251%** | 0.02% | 0.05% | 0.00% | 0.03% | 0.03% | 29/33 + 6/6 *(Approved)* |
| 3 | **`NNMT–AURKA`** | **0.0301%** | 0.02% | 0.06% | 0.00% | 0.03% | 0.03% | 29/33 + 199/202 |
| 4 | **`NNMT–CDK9`** | **0.0408%** | 0.05% | 0.08% | 0.00% | 0.04% | 0.04% | 29/33 + 25/28 |
| 5 | **`SFN–PLK1`** | **0.0339%** | 0.09% | 0.08% | 0.01% | 0.00% | 0.00% | 561/575 + 59/85 |
| 6 | **`SFN–CHEK1`** | **0.0347%** | 0.09% | 0.08% | 0.01% | 0.00% | 0.00% | 561/575 + 168/168 |
| 7 | **`NNMT–CDK7`** | **0.0458%** | 0.06% | 0.09% | 0.00% | 0.04% | 0.04% | 29/33 + 54/56 |
| 8 | **`CASP3–KIF11`** | **0.0361%** | 0.00% | 0.01% | 0.09% | 0.04% | 0.04% | 64/135 + 62/62 |
| 9 | **`SFN–WEE1`** | **0.0380%** | 0.10% | 0.08% | 0.01% | 0.00% | 0.00% | 561/575 + 28/29 |
| 10 | **`NNMT–MTOR`** | **0.0505%** | 0.06% | 0.11% | 0.00% | 0.05% | 0.04% | 29/33 + 62/79 *(Approved)* |
| 11 | **`SFN–KIF11`** | **0.0421%** | 0.11% | 0.09% | 0.01% | 0.00% | 0.00% | 561/575 + 62/62 |
| 12 | **`DCK–WEE1`** | **0.0572%** | 0.01% | 0.04% | 0.03% | 0.10% | 0.11% | *阶段 2 PDB 待查* |

**表 8. 1,470,630 对无偏全蛋白质组 Safe-TP 泛癌种 RRA 共识 Top 12（5/5 队列；全部 RRA *p* < 10⁻¹⁰）。** 阶段 2 结构检索确认 **18/18** 个被审计基准与头号共识蛋白均同时拥有 **AlphaFold DB 模型** 和 **配体共晶 PDB 实验结构**（图 5D；完整表格见 `results/P2_structural_readiness.csv`），包括 `BRD4`（611/645）、`SFN`（561/575）、`ER`（496/500，Approved）、`TP53`（265/323）、`AURKA`（199/202，HQ Pocket）、`CHEK1`（168/168，HQ Pocket）、`CREBBP`（124/144）、`AR`（94/95，Approved）、`CASP3`（64/135，HQ Pocket）、`KIF11`（62/62，HQ Pocket）、`MTOR`（62/79，Approved）、`PLK1`（59/85，HQ Pocket）、`CDK7`（54/56，HQ Pocket）、`EP300`（49/60，HQ Pocket）、`NNMT`（29/33，HQ Ligand）、`WEE1`（28/29，HQ Pocket）、`CDK9`（25/28，HQ Pocket）与 `POLD1`（6/6，Approved）。

**前列腺癌（`PRAD`）数据深度发现：** 尽管 DepMap 22Q2 收录了 14 株前列腺癌细胞系（17,332 个基因），公开的 `PaxDb 5.0` `9606-PROSTATE_GLAND-integrated.txt` 仅覆盖 **2,036 个蛋白**——因质谱深度不足同时缺失 `AR` 和 `BRD4`——且 LinkedOmics `TCGA-PRAD` 仅提供 `.cct.gz` 格式的 Firehose RSEM RNA-seq 数据。因此在原发前列腺癌中基准评估 `AR–BRD4` 仍需专用深度 mCRPC 绝对蛋白质组数据（如 iBAQ / proteomic ruler）。

### 3.6 定量治疗窗与 13 器官正常组织毒性审计（P3）

将安全评估从 5 个核心器官扩展至 **13 个 DLT 关键器官** 并结合 **51 组织 GTEx/HPA 共识 RNA-seq** 后，此前排名的盲区被直观暴露（图 6A；表 9）：

- **`S100A9`**（V1 `UCEC` 第 8 名）在骨髓中高达 **`30,401.1 nTPM`**（且 IHC 为 High），提示严重的骨髓抑制毒性风险。
- **`SFN`（14-3-3σ）** 在原 5 器官筛查中看似完全干净（`vital5_ihc_max = 0.000`），但实际上在 **`skin` 为高 IHC（`dlt13_ihc_max = 1.000`）**，且在 **`esophagus` 高达 `2,404.7 nTPM`**，存在显著黏膜皮肤毒性风险。
- **`NNMT`**（P2 无偏 #1 TP）在 **`liver` 为高 IHC（`1.000`）** 且 RNA 达 **`297.1 nTPM`**。
- 相比之下，基准核受体在 DLT-13 器官中的最高 RNA 表达水平明显更低（**`ER`**：`dlt13_ihc_max = 0.000`，肝脏 `15.8 nTPM`；**`AR`**：肝脏 `35.8 nTPM`；**`TP53`**：皮肤 `35.4 nTPM`）。

| 基因符号 | 角色 | `vital5_ihc_max` | **`dlt13_ihc_max`**（最差器官） | **`DLT-13 最高 RNA nTPM`**（最差器官） | 全部 51 组织最高 RNA（最差） |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`S100A9`** | TP (V1) | 1.000 | **1.000** (`bone marrow`) | **30,401.1** (`bone marrow`) | 30,401.1 (`bone marrow`) |
| **`SFN`** | TP (P1/P2) | 0.000 | **1.000** (`skin`) | **2,404.7** (`esophagus`) | 2,404.7 (`esophagus`) |
| **`PCNA`** | TP (V1) | 1.000 | 1.000 (`bone marrow`) | 361.5 (`bone marrow`) | 361.5 (`bone marrow`) |
| **`PNP`** | TP (P1) | 1.000 | 1.000 (`bone marrow`) | 299.3 (`bone marrow`) | 551.4 (`epididymis`) |
| **`NNMT`** | TP (P2) | 1.000 | **1.000** (`liver`) | **297.1** (`liver`) | 297.1 (`liver`) |
| **`CDK1`** | TP (V1) | 0.667 | 0.667 (`bone marrow`) | 50.2 (`bone marrow`) | 68.9 (`thymus`) |
| **`CASP3`** | TP (P2) | 0.667 | 0.667 (`bone marrow`) | 47.5 (`duodenum`) | 47.5 (`duodenum`) |
| **`DCK`** | TP (P2) | 0.667 | 0.667 (`bone marrow`) | 41.4 (`bone marrow`) | 98.5 (`thymus`) |
| **`AR`** | TP (BM) | 0.667 | 0.667 (`kidney`) | 35.8 (`liver`) | 35.8 (`liver`) |
| **`TP53`** | TP (BM) | 0.000 | 0.667 (`esophagus`) | 35.4 (`skin`) | 44.0 (`thymus`) |
| **`ER`** | TP (BM) | **0.000** | **0.000** (`bone marrow`) | **15.8** (`liver`) | 103.7 (`endometrium`) |
| **`BRD4`** / **`PLK1`** / **`KIF11`** | EP | 0.667–1.0 | 0.667–1.0 (`b.marrow`/`heart`) | 18.2–31.9 (`skin`/`b.marrow`) | 35.3–59.1 |

**表 9. 13 器官扩展 DLT IHC 与 51 组织 GTEx/HPA 共识 RNA 安全性审计。** 含 `CHEK1`、`WEE1`、`AURKA`、`CDK9`、`MTOR`、`SLC16A3`、`TOP2A` 的完整表格见 `results/P3_DLT13_toxicity_audit.csv`。

**机制性质量作用治疗窗（`Douglass et al., 2013`）：** 精确求解三体结合平衡（`[TP]_tum = 200 nM`、`[EP] = 20 nM`、`[L]_f ∈ [10⁻², 10⁴] nM`）揭示了两条定量设计法则（表 10；图 6B–C）：

1. **药物化学未优化时，二元 EP 抑制毒性占主导：** 即使在 100× 理想 TP 表达选择性（`TP_norm = 0.01×`）下，若不减弱 EP 弹头亲和力且无正协同性（`Kd,EP = Kd,TP`，`α = 1`），**TI 会暴跌 10 倍**（`162.4× → 16.2×`）；反之，强正协同性与弱 EP 亲和力（`Kd,EP/Kd,TP = 100`，`α = 30`）可将 **TI 拓宽至 `445.8×`**（`α = 100` 时可超 `>1,600×`）。
2. **正常器官 TP 本底表达直接压缩治疗窗：** 固定 `Kd,EP/Kd,TP = 10`、`α = 10` 时，随着 `TP_norm / TP_tum` 升高，**TI** 从 `162.4×`（理想谱系 `0.01×`）→ `96.0×`（`CBFB` 类比 `0.05×`）→ `14.4×`（`NNMT` 类比 `0.15×`）→ `4.3×`（`SFN` 类比 `0.30×`）断崖式下跌，最大选择性窗口差值从 `0.771` 缩水至 `0.298`。

| 场景 | `TP_norm / TP_tum` | `Kd,EP / Kd,TP` | `α` | 峰值肿瘤三元占率 | 钩状峰值 (nM) | `EC₅₀` 肿瘤 (nM) | `TC₅₀` 正常 (nM) | **TI (倍数)** | 最大选择性差值 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **强协同优化** | 0.01× | 100 | 30 | 82.0% | 100.0 | 2.15 | 960.41 | **445.8×** | 0.743 |
| **理想谱系 (`AR–BRD4` 模型)** | 0.01× | 10 | 10 | 91.3% | 31.0 | 0.57 | 92.24 | **162.4×** | **0.771** |
| **干净窗口 (`CBFB–WEE1` 模型)** | 0.05× | 10 | 10 | 91.3% | 31.0 | 0.57 | 54.56 | **96.0×** | 0.644 |
| **未优化 (`Kd 1×, α=1`)** | 0.01× | 1 | 1 | 82.1% | 10.0 | 0.59 | 9.60 | **16.2×** | 0.537 |
| **`NNMT–KIF11`（肝/CAF 代理）** | 0.15× | 10 | 10 | 91.3% | 31.0 | 0.57 | 8.17 | **14.4×** | 0.453 |
| **`SFN–PLK1`（皮肤/食管代理）** | 0.30× | 10 | 10 | 91.3% | 31.0 | 0.57 | 2.43 | **4.3×** | 0.298 |

**表 10. 六种典型场景下基于 Douglass 等人（2013）精确质量作用模型的治疗窗指标。**

**干净治疗窗重排（`DLT-13 IHC ≤ Low` + RNA 安全 + `Safe-TP` + `ER` 定位修复）：** 要求全部 13 个 DLT 器官 IHC 最高不超过 `Low` 后，各队列保留 `144–226` 个超洁净 TP 及 `25,776–40,680` 个候选配对。令人振奋的是，`ER`/`AR` 的经典姊妹核受体——**孕激素受体（`PGR`）**——一举包揽了 **BRCA 与 UCEC 的前两名**（`PGR–CDC7`、`PGR–PLK4`，在 BRCA 中还包含 #3 `PGR–KIF18A`）；而跨 5 个 CPTAC 队列的泛癌种 RRA 则提名了 **`CBFB`（核心结合因子亚基 β）** 与 **`HPSE`（乙酰肝素酶）**（图 6D；均满足 `dlt13_max = 0.000`，最高 RNA 仅 `10.4–14.2 nTPM`——比 `SFN` 低 **170–231×**，比 `NNMT` 低 **21–29×**）：

- **泛癌种干净治疗窗共识配对 Top 12（5/5 CPTAC）：** **`CBFB–WEE1`**（平均百分位 **0.011%**，胃最高 RNA `14.2 nTPM`）、**`CBFB–PLK1`**（`0.014%`）、**`CBFB–CHEK1`**（`0.017%`）、**`HPSE–WEE1`**（`0.016%`，食管最高 RNA **`10.4 nTPM`**）、**`CBFB–POLE`**（`0.023%`）、**`HPSE–POLE`**（`0.022%`）、**`CBFB–AURKB`**（`0.031%`）、**`HPSE–CDC7`**（`0.029%`）、**`CBFB–CDC7`**（`0.035%`）、**`CBFB–AURKA`**（`0.052%`）、**`CBFB–POLD1`**（`0.049%`）以及 **`CBFB–CDK9`**（`0.060%`）。
- *（透明性说明：`CBFB` 在实体瘤中是典型的非必需核内转录辅助因子；而 `HPSE` 具有溶酶体/胞外/核内多重定位特征，在投入药物化学优化前须实验验证其胞内可及性。）*

---

## 4. 讨论

本项 V4 研究建立了一套跨越五个 CPTAC 癌种队列的严谨、可复现 RIPTAC 靶点–效应蛋白配对多组学框架，并系统整合了无偏可成药蛋白质组筛查与定量治疗窗安全性评估。

### 4.1 跨五个队列验证的生物物理设计原则

三项核心发现可直接指导诱导邻近药物的转化开发：

1. **绝对化学计量不可替代：** 全生物体 PaxDb 绝对丰度在 **5/5 个队列** 中均击败 CPTAC 相对 TMT 比值，因为相对差异倍数丢失了不同蛋白之间的摩尔量级信息。肿瘤校正混合丰度（`A_PaxDb + log₂FC_T/NAT`）在 BRCA 中进一步改善了生物物理一致性（`AR–BRD4` `G_stoich` 近乎翻倍），同时在 `AR` 未上调的 UCEC 中恰当施加了惩罚。
2. **TP 非必需性（`1 − S_ess(TP)`）化解了“必需–必需”安全悖论：** 缺乏 TP 安全过滤时，高分候选普遍集中于增殖期细胞周期中枢（`CDK1`、`TOP2A`、`PCNA`）。加入 `Safe-TP` 将判别性能推高至 **AUROC = 0.903–0.977（`BH-FDR q = 0.012–0.048`）**，并在 P1 阶段率先提名了非必需支架蛋白 `SFN`（14-3-3σ）；而 P3 的 13 器官 DLT 与质量作用模型进一步表明，即使非必需 TP，正常鳞状上皮或肝脏中的高表达仍会显著压缩 TI，从而推动候选名单从 `SFN`/`NNMT` 向更洁净的 `CBFB` 与 `PGR` 收敛。
3. **数据库可靠性标注与旁系同源缓冲决定召回率：** 过滤审计证实 **`ER–BRD4`** 失配仅源于 HPA 亚细胞可靠性分级过严（`ER` 缺失 `Enhanced`/`Supported` 标签），**`AR–CBP`** 失配仅源于单基因 DepMap 缓冲（`CREBBP` `S_ess = 0.050–0.065`）。下一代管线应联合 HPA 与 UniProt 结构化定位回退，并引入**组合旁系同源 CRISPR 必需性**。

### 4.2 局限性、潜在混杂因素与未来方向

第一，**基准样本量与谱系失配**仍是主要约束：`PDAC` 与 `LUAD` 仅含 1 组已评分基准对（`TP53–PLK1`），此时 AUROC 退化为 `1 − 百分位排名`；同时 `Safe-TP` 天然偏向非必需的基准 TP（`AR` `+0.027`、`TP53` `+0.146`），因此对*新型*配对的前瞻性实验验证至关重要。由于公开 `PaxDb 5.0` 前列腺数据仅覆盖 2,036 个蛋白（缺失 `AR`/`BRD4`），补充**深度前列腺癌（PRAD/mCRPC）绝对蛋白质组**仍是首要优先级。第二，**`NNMT` 迫切需要肿瘤–间质解卷积**：NNMT 在实体瘤的癌相关成纤维细胞（CAF）与恶性上皮细胞中均显著高表达，单凭批量 CPTAC 富集无法区分肿瘤内在与间质化学计量——在推进 `NNMT–KIF11` / `NNMT–AURKA` / `NNMT–CDK9` 前必须开展单细胞/空间蛋白质组验证。第三，**UniProt 自由文本解析缺陷**曾导致 `ER (P03372)` 误标为 `Secreted`，提示生产环境管线应直接解析结构化 JSON 字段 `subcellularLocations[].location.value` 而非对注释文本做正则匹配。第四，**`TP53` 突变状态分层**及**沉默配体（silent-binder）与抑制性导出矢量验证**仍是必不可少的药物化学关口。最后，尽管 **18/18** 个入围蛋白均已拥有 AlphaFold DB 模型与实验配体共晶 PDB 结构，真正的三元复合物协同性（`α` 因子）与导出矢量几何仍需通过 **阶段 3 AlphaFold3 / Rosetta / MD 三元复合物建模** 与生化 TR-FRET/SPR 实验最终验证。

---

## 5. 图表与图注

![Figure 2 — BRCA 回顾性验证、扩展消融与敏感性分析](figures/Figure2_RIPTAC_Validation_BRCA.png)

**Figure 2 (BRCA) ([Vector PDF](figures/Figure2_RIPTAC_Validation_BRCA.pdf)).** 乳腺癌回顾性验证、扩展消融与权重敏感性分析。**(A)** `RIPTAC_Score`（PaxDb 模式）分布对比（全部候选 *N* = 5,165；基准 *n* = 3，*p* = 0.0774）。**(B)** 全空间富集曲线（AUROC = 0.733，AUPRC = 0.0036，EF₅% = 6.65×，EF₁₀% = 3.33×）。**(C)** 七路消融对比，含 `Safe-TP (1−S_ess)`（AUROC **0.920**）、`Hybrid (Pax+FC)`（0.754）、门控移除及 CPTAC 比值（0.585）。**(D)** 蒙特卡洛权重扰动（±0.15）下基准百分位稳定性（200 次 P1 运行全空间 *ρ* = 0.9993，Top-10% *ρ* = 0.9217，AUROC = 0.733 ± 0.009）。

![Figure 2 — UCEC 回顾性验证、扩展消融与敏感性分析](figures/Figure2_RIPTAC_Validation_UCEC.png)

**Figure 2 (UCEC) ([Vector PDF](figures/Figure2_RIPTAC_Validation_UCEC.pdf)).** 子宫内膜癌回顾性验证、扩展消融与权重敏感性分析。**(A)** 得分分布（*N* = 5,343，*n* = 3，*p* = 0.1045）。**(B)** 全空间富集曲线（AUROC = 0.706，AUPRC = 0.0015，EF₁₀% = 3.33×）。**(C)** 七路消融展示 `Safe-TP` 将 AUROC 推升至 **0.914**、EF₅% 由 0.0× 增至 **6.65×**，双门控移除跌至 **0.394**。**(D)** 权重扰动百分位稳定性（全空间 *ρ* = 0.9993，Top-10% *ρ* = 0.9219，AUROC = 0.706 ± 0.007）。

![Figure 3 — 泛癌种基准与共识候选发现](figures/Figure3_RIPTAC_PanCancer_Discovery.png)

**Figure 3 ([Vector PDF](figures/Figure3_RIPTAC_PanCancer_Discovery.pdf)).** 基线泛癌种基准评估与安全性过滤前候选发现。**(A)** 跨癌种 AUROC 显示 PaxDb 绝对丰度在 5/5 队列均优于 CPTAC 相对 TMT 比值。**(B)** 多组学过滤后的 TP × EP 搜索空间（4,673–5,401 对）。**(C)** 安全性过滤前 Top 12 基线共识配对（展示 `SFN` 与 `CDK1`/`TOP2A` 等细胞周期中枢的高得分）。**(D)** BRCA Top 10 基线配对的门控前子得分堆叠分解。

![Figure 4 — P1 同行评议升级：Safe-TP、Hybrid 丰度、RRA 共识与联合敏感性](figures/Figure4_RIPTAC_P1_Upgrades.png)

**Figure 4 ([Vector PDF](figures/Figure4_RIPTAC_P1_Upgrades.pdf)).** P1 方法学升级：基线对照、TP 安全性、RRA 共识与联合门控敏感性。**(A)** 五个队列上 `PaxDb`、`Hybrid (Pax+FC)`、`Hybrid + Safe-TP`（全部 **BH-FDR < 0.05**）、`CPTAC Ratio` 与单特征基线（`log₂FC`-only、`S_ess`-only）AUROC 对比。**(B)** BRCA 基线 `RIPTAC_Score` 与 TP 泛癌 Chronos 依赖性散点图，区分泛必需 TP（`CDK1`、`TOP2A`、`PCNA`，橙色，`≤ −0.5`）与非必需 Safe-TP（`SFN`，青绿，`> −0.5`）。**(C)** 精确 RRA 排序的 Top 12 Safe-TP 泛癌种共识配对热图（越低越好；`0.0` 代表 `< 0.05%`，如 `SFN–PLK1` 在 CCRCC/PDAC/LUAD 为 `0.04%`）。**(D)** 200 次迭代下仅权重与联合 5 参数门控扰动的敏感性对比（全空间 *ρ* > 0.99 vs. 联合 Top-10% *ρ* = 0.760–0.767）。

![Figure 5 — P2 无偏全蛋白质组发现、置换显著性与阶段 2 结构就绪度](figures/Figure5_RIPTAC_P2_Unbiased_PRAD_Struct.png)

**Figure 5 ([Vector PDF](figures/Figure5_RIPTAC_P2_Unbiased_PRAD_Struct.pdf)).** P2 无偏全蛋白质组发现（147 万配对）、负对照分离度与阶段 2 结构就绪度。**(A)** 全部五个 CPTAC 队列无偏 Pharos `Tclin`/`Tchem` AUROC（`257,661–333,070` 对/队列；`n_pos = 5` BRCA/UCEC、`4` CCRCC、`1` PDAC/LUAD），展示 Base、Safe-TP、Hybrid+Safe-TP 及对比分泌/不可及负对照（`0.899–1.000`），并标注 1,000× 经验置换 *p* 值（**5/5 队列 *p* < 0.05**：`*p < 0.05`，`**p < 0.01`）。**(B)** Safe-TP 下基准配对在 258k–333k 对中的对数百分位排名（`TP53–PLK1`：LUAD **0.12%**、BRCA **0.13%**、PDAC **0.67%**、CCRCC **0.94%**、UCEC **1.20%**；`AR–p300`：11.3%–12.1%；`AR–CBP`：13.9%–15.3%）。**(C)** 无偏 Safe-TP 泛癌种 RRA 共识 Top 12（`0.00%–0.12%` 色标），揭示 **`NNMT`**（`NNMT–KIF11`，平均 **0.012%**）与 **`SFN`**、`CASP3–KIF11`。**(D)** Top 12 蛋白的 RCSB PDB 配体共晶/总结构数（log₁₀）及 Open Targets 小分子可成药标记（`★` 已获批药物，`●` 高质量配体）。

![Figure 6 — P3 治疗窗、13 器官 DLT 毒性审计与干净治疗窗共识](figures/Figure6_RIPTAC_P3_Therapeutic_Window.png)

**Figure 6 ([Vector PDF](figures/Figure6_RIPTAC_P3_Therapeutic_Window.pdf)).** P3 定量治疗窗、13 器官 DLT 毒性审计与干净治疗窗候选发现。**(A)** 13 个 DLT 关键正常器官中最高 GTEx/HPA 共识 RNA 暴露（`log₁₀(nTPM + 1)`），暴露 `S100A9`（骨髓 `30,401 nTPM`）、`SFN`（食管 `2,405 nTPM`；皮肤高 IHC）及 `NNMT`（肝脏 `297 nTPM`）与更洁净核受体（`AR`、`ER`）的显著差距。**(B)** 精确 Douglass 等人（2013）三体质量作用剂量–反应曲线，展示钩状效应、EP 二元占位毒性及治疗指数（`TI = TC₅₀/EC₅₀`）从 `162×`（理想 `0.01×`）→ `96×`（`CBFB` 类比 `0.05×`）→ `16.2×`（未优化 `Kd 1×/α=1`）→ `14.4×`（`NNMT` 类比 `0.15×`）→ `4.3×`（`SFN` 类比 `0.30×`）的衰减过程。**(C)** 100× TP 选择性下二元亲和力比（`Kd,EP/Kd,TP`）与三元协同性（`α`）对应的 `log₁₀(TI)` 药物化学相图（`0.00` 表示未达 50% 肿瘤三元占率）。**(D)** 泛癌种干净治疗窗（`DLT-13 IHC ≤ Low` + RNA 安全 + `Safe-TP`）RRA 共识 Top 12，由 **`CBFB`**（`CBFB–WEE1`、`CBFB–PLK1`、`CBFB–CHEK1`）与 **`HPSE`** 主导。

---

## 6. 数据与代码可用性

全部代码、Colab 笔记本、分析脚本、高清图表（300 DPI PNG 与矢量 PDF）、V1/P1/P2/P3 结果 CSV/JSON 及中英文投稿包（PDF、Word 与 Overleaf LaTeX）均已在 **[https://github.com/yangsong0626/riptac-discovery-pipeline](https://github.com/yangsong0626/riptac-discovery-pipeline)** 开源公开：

- **笔记本与脚本：** [`notebooks/RIPTAC_Discovery_Pipeline_Fixed.ipynb`](notebooks/RIPTAC_Discovery_Pipeline_Fixed.ipynb)、[`scripts/run_p2_upgrades.py`](scripts/run_p2_upgrades.py)、[`scripts/run_p3_therapeutic_window.py`](scripts/run_p3_therapeutic_window.py)
- **图表：** `figures/Figure1_RIPTAC_Pipeline.{png,pdf}`、`figures/Figure2_RIPTAC_Validation_{BRCA,UCEC}.{png,pdf}`、`figures/Figure3_RIPTAC_PanCancer_Discovery.{png,pdf}`、`figures/Figure4_RIPTAC_P1_Upgrades.{png,pdf}`、`figures/Figure5_RIPTAC_P2_Unbiased_PRAD_Struct.{png,pdf}`、`figures/Figure6_RIPTAC_P3_Therapeutic_Window.{png,pdf}`
- **结果文件：** `results/Top100_RIPTAC_*.csv`、`results/PanCancer_Consensus_Top15.csv`、`results/P1_*.csv`、`results/P2_Unbiased_RRA_SafeTP_Top15.csv`、`results/P2_structural_readiness.csv`、`results/P3_DLT13_toxicity_audit.csv`、`results/P3_therapeutic_window_model.csv`、`results/P3_CleanWindow_RRA_Top15.csv`、`results/riptac_results_summary.json`、`results/riptac_p1_summary.json`、`results/riptac_p2_summary.json`、`results/riptac_p3_summary.json`
- **文稿与投稿包：** `RIPTAC_Manuscript.md`（英文）、`RIPTAC_Manuscript_ZH.md`（中文）、`submission/pdf/RIPTAC_Manuscript_V4.pdf`、`submission/pdf/RIPTAC_Manuscript_V4_ZH.pdf`、`submission/word/RIPTAC_Manuscript_V4.docx`、`submission/word/Cover_Letter.docx` 与 `submission/RIPTAC_LaTeX_Overleaf_Submission.zip`

所有底层公共数据源均可公开获取自 UniProtKB/Swiss-Prot、Human Protein Atlas（v24+）、PaxDb 5.0、NCI Proteomic Data Commons（`PDC000120`）、LinkedOmics（`CPTAC-LUAD`、`PDAC`、`CCRCC`、`UCEC`）、Bioconductor ExperimentHub（`EH7554`/`EH7558`，DepMap 22Q2）、ChEMBL REST API、Pharos GraphQL、Open Targets Platform、RCSB PDB 及 AlphaFold DB。

---

## 7. 参考文献

1. Raina, K., Forbes, C. D., Stronk, R., Rappi, J. P., Eastman, K. J., Gerritz, S. W., ... & Crews, C. M. (2024). Regulated induced proximity targeting chimeras—RIPTACs—A heterobifunctional small molecule strategy for cancer selective therapies. *Cell Chemical Biology*, 31(9), 1490–1502.e42. https://doi.org/10.1016/j.chembiol.2024.07.005
2. Halda Therapeutics / Johnson & Johnson. (2025). A Study of HLD-0915 (JNJ-101556143) in Patients With Metastatic Prostate Cancer. ClinicalTrials.gov Identifier: NCT06800313.
3. Krug, K., Jaehnig, E. J., Satpathy, S., Blumenberg, L., Karpova, A., Anurag, M., ... & Carr, S. A. (2020). Proteogenomic landscape of breast cancer tumorigenesis and targeted therapy. *Cell*, 183(5), 1436–1456.e31.
4. Gillette, M. A., Satpathy, S., Cao, S., Dhanasekaran, S. M., Vasaikar, S. V., Krug, K., ... & Carr, S. A. (2020). Proteogenomic characterization reveals therapeutic vulnerabilities in lung adenocarcinoma. *Cell*, 182(1), 200–225.e35.
5. Cao, L., Huang, C., Cui Zhou, D., Hu, Y., Lih, T. M., Savage, S. R., ... & Ding, L. (2021). Proteogenomic characterization of pancreatic ductal adenocarcinoma. *Cell*, 184(19), 5031–5052.e26.
6. Clark, D. J., Dhanasekaran, S. M., Petralia, F., Pan, J., Song, X., Hu, Y., ... & Zhang, H. (2019). Integrated proteogenomic characterization of clear cell renal cell carcinoma. *Cell*, 179(4), 964–983.e31.
7. Dou, Y., Kawaler, E. A., Cui Zhou, D., Gritsenko, M. A., Huang, C., Blumenberg, L., ... & Fenyö, D. (2020). Proteogenomic characterization of endometrial carcinoma. *Cell*, 180(4), 729–748.e26.
8. Uhlén, M., Fagerberg, L., Hallström, B. M., Lindskog, C., Oksvold, P., Mardinoglu, A., ... & Pontén, F. (2015). Tissue-based map of the human proteome. *Science*, 347(6220), 1260419.
9. Huang, Q., Szklarczyk, D., Wang, M., Simonovic, M., & von Mering, C. (2023). PaxDb 5.0: Curated protein quantification data suggests adaptive proteome changes in yeasts. *Molecular & Cellular Proteomics*, 22(9), 100640. https://doi.org/10.1016/j.mcpro.2023.100640
10. Dempster, J. M., Boyle, I., Vazquez, F., Root, D. E., Boehm, J. S., Hahn, W. C., Tsherniak, A., & McFarland, J. M. (2021). Chronos: a cell population dynamics model of CRISPR experiments that improves inference of gene fitness effects. *Genome Biology*, 22, 343. https://doi.org/10.1186/s13059-021-02540-7
11. Zdrazil, B., Felix, E., Hunter, F., Manners, E. J., Blackshaw, J., Corbett, S., ... & Leach, A. R. (2024). The ChEMBL Database in 2023: a drug discovery platform spanning multiple bioactivity data types and time periods. *Nucleic Acids Research*, 52(D1), D1180–D1192. https://doi.org/10.1093/nar/gkad1004
12. Vasaikar, S. V., Straub, P., Wang, J., & Zhang, B. (2018). LinkedOmics: analyzing multi-omics data within and across 32 cancer types. *Nucleic Acids Research*, 46(D1), D956–D963.
13. UniProt Consortium. (2023). UniProt: the Universal Protein Knowledgebase in 2023. *Nucleic Acids Research*, 51(D1), D523–D531.
14. Kolde, R., Laur, S., Adler, P., & Vilo, J. (2012). Robust rank aggregation for gene list integration and meta-analysis. *Bioinformatics*, 28(4), 573–580. https://doi.org/10.1093/bioinformatics/btr709
15. Kelleher, K. J., Sheils, T. K., Mathias, S. L., Yang, J. J., Metzger, V. T., Siramshetty, V. B., ... & Oprea, T. I. (2023). Pharos 2023: an integrated resource for the understudied human proteome. *Nucleic Acids Research*, 51(D1), D1405–D1416.
16. Ochoa, D., Hercules, A., Carmona, M., Suveges, D., Baker, J., Malangone, C., ... & McDonagh, E. M. (2023). The next-generation Open Targets Platform: reimagined, redesigned, rebuilt. *Nucleic Acids Research*, 51(D1), D1353–D1359.
17. Burley, S. K., Bhikadiya, C., Bi, C., Bittrich, S., Chao, H., Chen, L., ... & Zardecki, C. (2023). RCSB Protein Data Bank (RCSB.org): delivery of experimentally-determined PDB structures alongside one million computed structure models of proteins from artificial intelligence/machine learning. *Nucleic Acids Research*, 51(D1), D488–D508.
18. Varadi, M., Bertoni, D., Magana, P., Paramval, U., Pidruchna, I., Radhakrishnan, M., ... & Velankar, S. (2024). AlphaFold Protein Structure Database in 2024: providing structure coverage for over 214 million protein sequences. *Nucleic Acids Research*, 52(D1), D368–D375. https://doi.org/10.1093/nar/gkad1011
19. Douglass, E. F., Jr., Miller, C. J., Sparer, G., Shapiro, H., & Spiegel, D. A. (2013). A comprehensive mathematical model for three-body binding equilibria. *Journal of the American Chemical Society*, 135(16), 6092–6099. https://doi.org/10.1021/ja311795d
