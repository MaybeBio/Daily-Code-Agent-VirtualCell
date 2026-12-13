

本页记录了 AthenaBIO 的运行模型：五个运作中的杠杆，通过这些杠杆，一个集中的基础设施能够在不吸收它所资助的约 15 个实验室的情况下，协调一个分散的研究网络。对于每个杠杆，您将找到该资金的具体操作、每个杠杆产生的产物，以及——每个杠杆最重要的一点——在采集第一个样本*之前*做出的承诺，这使得每个杠杆在交付前都是可证伪的。本页属于 Deep Dive（深度探讨）部分的 Operating Model（运行模型）集群；它描述了*如何*进行协调，而[治理与团队架构](11-governance-and-team-structure)则描述了*谁*来运营它，而 [Impact Measurement Framework](12-impact-measurement-framework)（影响衡量框架）则描述了*如何*进行评分。

来源：[README.md](README.md#L52-L54)

## 为什么选择协调，而不是合并

该模型建立在一个明确的架构前提之上：**实验室保持其自主性并留在原地；AthenaBIO 增加了没有任何单个实验室能独立提供的协调功能**。该基金既不迁移实验室，也不吸收实验室，也不拥有它们的科学议程——它插入了一个横向层，用于协调协议、资源和发布时间表。这不是慈善虚荣心问题；这是对已记录的领域默认状态的反制，即卵巢数据是逐个实验室收集的、基于不兼容的协议，并且其中大部分从未发布。README 明确指出，本基金的独特贡献恰恰是**跨实验室的协调、经过验证的生物标志物和终点，以及开放发布**——简而言之，就是这五个杠杆所提供的全部功能。

来源：[README.md](README.md#L52-L54), [README.md](README.md#L69)

第二个设计规则在结构上同样重要：**每个杠杆都附有在采集第一个样本之前可以对此做出的承诺**。在系统术语中，每个杠杆都是一个接口，其契约（成功后置条件）是预先编写的，而不是在部署后重构的。这转化为杠杆的可审计性——资金可以在不科学解释的情况下，根据预注册的问题、固定的发布时间表或许可边界等条款进行评估。

来源：[README.md](README.md#L54)

## 五大杠杆概览

下表是权威参考。每行遵循相同的三列模式——**行动**（基金做什么）、**产物**（它产生什么）以及**承诺**（该基金如何履行责任）。这种重复模式是刻意为之的：它使得每个杠杆的问责维度都是一等公民，而不是事后的想法。

| 杠杆 | 基金的作用 | 它产生什么 | 基金如何履行责任 |
|---|---|---|---|
| **Regranting** | 资助约 15 个卵巢生物学实验室 1–4 年，通过我们的尽职调查管道进行筛选 | 组学数据、生物样本、定向登月项目 | 在资金发放前，每个受资助项目都需说明其问题、主要终点和效能计算 |
| **Shared standards** | 在所有实验室中设定共同的采集、注释和 QC 协议 | 数据可以在不同地点进行合并和比较 | 一套标准适用于每个实验室的每个样本（从第一天起） |
| **Pooled resources** | 谈判共享 CRO、生物样本库和模型系统的使用权。Genesis 项目。 | 每个实验室的成本更低且时间表更快 | 无法单独达到效能的项目，可以在共享协议下跨实验室合并（协调） |
| **Open data release** | 在一个开放许可下托管并发布协调后的数据集 | 为任何研究人员提供 AI-ready 的参考数据 | 数据在 QC 后按固定时间表发布，且不会因等待论文/报告发表而扣留 |
| **Translation bridge** | 为下游公司标记资产和 IP，同时保持数据和工具的开放 | 吸引私人资本的衍生公司和许可证 | 数据和工具保持开放，仅对特定发明进行许可 |

来源：[README.md](README.md#L56-L62)

## 输入杠杆：塑造数据如何产生

前三个杠杆作用于网络的**输入端**——它们决定了在数据集中采集样本时会发生什么。这三个杠杆是使合并成为可能的原因。

**杠杆 1 — Regranting** 是资本分配机制，同时兼作入口控制。约 15 个实验室将获得 1–4 年的资助，筛选完全通过基金的尽职调查管道进行，其预期的产物是组学数据、生物样本以及定向的登月项目。其承诺将发放资助的条件转化为研究契约：在释放任何资金之前，每个项目必须说明其问题、其主要终点及其效能计算。这与下游的问责钩子（accountability hooks）密不可分——实验室进入尽职调查管道，然后由没有利益冲突的顾问进行外部审查，并**将签署共享数据协议作为获得资助的条件**，随后的继续资助则取决于年度里程碑的达成。

来源：[README.md](README.md#L58), [README.md](README.md#L94), [README.md](README.md#L95)

**杠杆 2 — Shared standards** 是网络中的接口契约。该基金在所有实验室中设定共同的采集、注释和 QC 协议，其产物是可以在不同地点进行合并和比较的数据。该承诺在范围和时机上都非常绝对：**一套标准适用于每个实验室的每个样本，从第一天起**。这意味着协调是一种预采集属性，而不是事后的批处理效应校正练习——这一区别决定了下游的每一个合并分析。值得注意的是，即使是对那些失去了 NIH 资助的实验室的延展性资格认定，也是由这一杠杆限制的：只有在工作符合共享标准和数据计划的情况下，它们才有资格获得资助。

来源：[README.md](README.md#L59), [README.md](README.md#L80)

**杠杆 3 — Pooled resources** 通过集中采购和跨实验室合并解决了规模问题。在采购方面，该基金谈判共享 CRO、生物样本库和模型系统的使用权，降低了每个实验室的成本并缩短了时间表；Genesis Project——多模式卵巢图谱——是其旗舰部署（旨在 [Multimodal Ovarian Atlas Design](4-multimodal-ovarian-atlas-design) 中详细设计）。在统计方面，其承诺扩大了合格研究的集合：**那些无法单独达到效能的项目，可以在共享协议下跨实验室合并**（协调）。杠杆 2 使杠杆 3 成为可能——只有当所有实验室已经按照相同的协议运行时，跨实验室合并才是有效的。

来源：[README.md](README.md#L60)

## 输出杠杆：塑造价值如何离开网络

最后两个杠杆作用于网络的**输出端**——它们决定了数据集成熟后会发生什么。它们的联合约束是精妙的非对称性：*数据*必须完全自由地离开网络，而*商业*价值则通过受控通道离开。

**杠杆 4 — Open data release** 是该基金的发布管道。它在一个开放许可下托管并发布协调后的数据集，产生任何研究人员都可以使用的 AI-ready 参考数据（在 [AI-Ready Data Criteria](8-ai-ready-data-criteria) 中形式化为六项标准）。其承诺包含了资助者可以发出的最强烈的时间表保证：**数据在 QC 后按固定时间表发布，且不会因等待论文/报告发表而扣留**。这有意将数据管道与学术发表管道解耦——这是一个设计决策，需要充分理解。

来源：[README.md](README.md#L61), [README.md](README.md#L64-L65)

**杠杆 5 — Translation bridge** 是刻意受限的商业化通道。该基金为下游公司标记资产和 IP，产生吸引私人资本的衍生公司和许可证——但其承诺划定了精确的边界：**数据和工具保持开放，仅对特定发明进行许可**。开放语料库保持完整；只有定义明确的、特定的发明才进入许可轨道。杠杆 4 依赖于此杠杆来保持可信——开放发布的承诺之所以站得住脚，正是因为翻译路径无法回溯性地收回它。

来源：[README.md](README.md#L62)

## 杠杆是如何互锁的

<CgxTip>所有五个杠杆形成了顺序施加的约束，而不是独立的倡议。一套标准（杠杆 2）是跨实验室合并（杠杆 3）的先决条件；协调后的 QC 通过采集是按时间表发布（杠杆 4）的先决条件；开放式发布（杠杆 4）是可信的翻译（杠杆 5）的先决条件。移除或弱化任何单个杠杆，都会级联导致下游杠杆的可审计性失效。</cgx-tip>

在阅读下面的图表之前，请注意它的形状：实线表示资本和数据的强制流；虚线表示施压于实验室节点但未吸收它们的协调约束。所有三个输入杠杆都汇聚在自主实验室集群上；两个输出杠杆管理价值离开网络的方式。

```mermaid
flowchart LR
    DP["Diligence pipeline +<br/>external conflict-free review"] -->|"selects"| L1

    subgraph LEVERS["Five coordination levers"]
        direction LR
        L1["1 · Regranting"] --> L2["2 · Shared<br/>standards"] --> L3["3 · Pooled<br/>resources"] --> L4["4 · Open data<br/>release"] --> L5["5 · Translation<br/>bridge"]
    end

    L1 -->|"funds ≈15 labs<br/>for 1–4 years"| LABS
    L2 -.->|"binds every sample,<br/>every lab, day one"| LABS
    L3 -.->|"shared CROs and biobanks;<br/>cross-lab pooling for power"| LABS

    subgraph LABS["Autonomous labs — they stay where they are"]
        direction TB
        A["Lab 1"] ~~~ B["Lab 2"] ~~~ C["… Lab ≈15"]
    end

    LABS -->|"QC-passed data<br/>on a fixed schedule"| L4
    L4 -->|"one open license,<br/>no publication embargo"| PUB["Any researcher,<br/>any AI model"]
    L4 -->|"flags assets and IP"| L5
    L5 -->|"open data stays open;<br/>only discrete inventions licensed"| SPIN["Spinouts, licenses,<br/>private capital"]
```

从架构角度解读图表：**实验室是节点；AthenaBIO 是协调层**。实验室永远不会成为编排器的下属——根据设计，杠杆 1 分配资本，杠杆 2 和 3 施加接口和池化约束，但科学自主性在所有五个阶段都得到保留。这种拓扑结构就是“协调而不合并”的具体含义。

来源：[README.md](README.md#L52-L62), [README.md](README.md#L94)

## 作为可验证契约的承诺

本页的操作核心是每个承诺都是**预先注册且按杠杆绑定的**——而不是会在机构记忆中消失的愿望声明。下表将每个杠杆的承诺与其执行机制配对，展示了契约如何从第一天起就具有约束力。

| 杠杆 | 预样本承诺 | 执行机制 |
|---|---|---|
| Regranting | 问题 + 主要终点 + 效能计算在资金释放前说明 | 共享数据协议签署是资助的条件；继续资助取决于年度里程碑 |
| Shared standards | 一套标准，适用于所有实验室的所有样本，从第一天起 | 作为资助条件签署协议 |
| Pooled resources | 无法单独达到效能的项目在共享协议下合并 | 共享协议加上谈判的共享 CRO/生物样本库访问权 |
| Open data release | QC 后固定时间表发布；无论文前扣留 | 每个实验室的年度里程碑包括从采集到发布的时间 |
| Translation bridge | 开放的数据和工具；仅许可特定发明 | 随资金形成的许可边界 |

来源：[README.md](README.md#L58-L62), [README.md](README.md#L94-L95)

<cgx-tip>两个承诺设计决策为下游的一切提供了支持。首先，**“第一天”标准规则**意味着协调是预采集的，因此数据合并永远不需要重写历史或校正不兼容协议之间的批处理效应。其次，**“固定时间表，无论发表与否”的发布规则**将数据管道与发表激励解耦，这直接反转了先前未发布数据的领域默认状态。</cgx-tip>

请注意这些承诺与绩效跟踪之间的边界。上述执行机制属于 Operating Model（运行模型）；杠杆性能在交付、吸收和采纳阶段如何*测量*，[Impact Measurement Framework](12-impact-measurement-framework) 有其自身的方法论——例如，发布时间表承诺在交付阶段通过从采集到发布的时间指标来体现。

来源：[README.md](README.md#L95), [README.md](README.md#L102)

## 后续步骤

本页完成了运行模型集群的中间位置。逻辑上的延续如下：

- **[Governance and Team Structure](11-governance-and-team-structure)** —— 杠杆背后的角色：尽职调查负责人管理 Regranting 管道，科学主席领导 Genesis，以及将基金作为 501(c)(3) 建立的治理结构。
- **[Impact Measurement Framework](12-impact-measurement-framework)** —— 五个杠杆的输出如何在多年跨度内跨越交付、吸收和采纳阶段进行测量和发布。
- **[Multimodal Ovarian Atlas Design](4-multimodal-ovarian-atlas-design)** —— Genesis Project，它是 Pooled-resources（汇聚资源）杠杆的旗舰部署，也是第一个对开放发布管道进行端到端测试的数据集。
- **[AI-Ready Data Criteria](8-ai-ready-data-criteria)** —— 六项标准，每个数据集必须满足这些标准才能有资格作为 Open-data-release（开放数据发布）杠杆的产物。

来源：[README.md](README.md#L60), [README.md](README.md#L83-L96), [README.md](README.md#L98-L104)