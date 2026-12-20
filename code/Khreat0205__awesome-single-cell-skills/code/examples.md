# Example prompts · 한국어 가이드

[Back to the list](https://github.com/Khreat0205/awesome-single-cell-skills/blob/HEAD/README.md) · [Cohort](#cohort) · [Annotation](#annotation) · [Replicates](#replicates) · [Figure](#figure) · [Revision](#revision)

Use these prompts with an agent that has access to the named inputs. Replace bracketed text with your own field names. The examples are review tasks and leave the original data unchanged.

아래 예시는 분석 전후에 무엇을 확인할지 정리한 요청문입니다. 대괄호 안을 실제 파일명이나 열 이름으로 바꿔 사용하세요. 스킬을 설치할 때는 연결된 `SKILL.md`와 같은 폴더의 스크립트 및 의존성도 확인하세요.

## Cohort

**How many donors are represented?** · [Public datasets and metadata](https://github.com/Khreat0205/awesome-single-cell-skills/blob/HEAD/README.md#public-datasets-and-metadata)

> Compare [study accession], [sample sheet] and [metadata dictionary]. Build a crosswalk with study, donor, specimen, library and condition. Cite a source field for each mapping. Count distinct IDs at each level by condition. List unresolved identities separately and flag donors seen in more than one condition. Do not infer identity from similar filenames.

> [연구 등록번호], [sample sheet], [메타데이터 설명서]를 대조해 study, donor, specimen, library, condition의 대응표를 만들어 주세요. 각 연결의 근거가 된 열과 조건별 고유 ID 수를 적어 주세요. 여러 조건에 등장하는 donor와 신원이 불분명한 항목은 따로 표시하고, 파일명만으로 동일인 여부를 추정하지 마세요.

**Example · 가상 예시**

| Donor | Specimen | Library | Condition |
| --- | --- | --- | --- |
| D1 | S1 | L1 | Before |
| D1 | S1 | L2 | Before |
| D1 | S2 | L3 | After |
| D2 | S3 | L4 | Before |

4 libraries, 3 specimens, 2 donors, 1 complete pair. Only D1 has both time points.

library는 4개지만 donor는 2명입니다. 전후 자료가 모두 있는 donor는 D1 한 명입니다.

## Annotation

**Do the markers support the label?** · [Cell type annotation](https://github.com/Khreat0205/awesome-single-cell-skills/blob/HEAD/README.md#cell-type-annotation)

> Review [cluster markers] alongside [expression fractions] and [tissue context]. For each cluster, give a proposed broad cell type, a plausible alternative, supporting markers and conflicting observations. Distinguish unmeasured genes from measured genes with low expression. Keep uncertain labels unresolved and suggest one plot that could distinguish the alternatives. Preserve the original labels.

> [cluster marker], [발현 세포 비율], [조직 정보]를 함께 검토해 주세요. cluster별로 상위 cell type 후보, 대안, 지지하는 marker와 상충하는 관찰 결과를 정리해 주세요. 측정하지 않은 유전자와 발현량이 낮은 유전자를 구분하고, 판단이 어려운 cluster는 보류해 주세요. 기존 label을 보존하고 후보를 구분할 수 있는 그림을 하나 제안해 주세요.

## Replicates

**Can we compare conditions within a cell type?** · [Condition comparisons](https://github.com/Khreat0205/awesome-single-cell-skills/blob/HEAD/README.md#condition-comparisons-and-cell-states)

> Before testing expression in [cell type], inspect [count layer] and [sample sheet]. Tabulate cells per donor, condition and specimen. Identify repeated measures, technical replicates, missing combinations and confounding between batch and condition. State the independent unit and propose a contrast and design formula only if identifiable. Stop before fitting a model.

> [cell type]에서 조건별 발현을 비교하기 전에 [count layer]와 [sample sheet]를 검토해 주세요. donor, 조건, 검체별 세포 수를 집계하고 반복 측정, 기술 반복, 누락된 조합, batch와 조건의 교락을 확인해 주세요. 독립적인 분석 단위를 명시하고, 효과를 구분할 수 있을 때만 비교 대상과 모형식을 제안해 주세요. 모형 적합은 보류해 주세요.

## Figure

**Does each point represent what the legend says?** · [Figures and visual checks](https://github.com/Khreat0205/awesome-single-cell-skills/blob/HEAD/README.md#figures-and-visual-checks)

> Trace [panel] from [source table] through [plotting script] to [caption]. Report what one point represents, the number of unique donors in each group, what the error bars mean and the input to the statistical test. Flag discrepancies with row or line references. If a file is missing, mark the corresponding check as unresolved. Do not estimate values from the image.

> [원본 표], [그림 코드], [캡션]을 대조해 [패널]의 점 하나가 무엇을 의미하는지 확인해 주세요. 그룹별 고유 donor 수, 오차 막대의 정의, 통계 검정에 들어간 값을 정리하고, 불일치가 있으면 해당 행이나 코드 위치를 알려 주세요. 자료가 없으면 미확인으로 남기고 그림에서 수치를 추정하지 마세요.

## Revision

**What remains unanswered?** · [Manuscripts and peer review](https://github.com/Khreat0205/awesome-single-cell-skills/blob/HEAD/README.md#manuscripts-and-peer-review)

> Split [reviewer comments] into individual requests. Map each to an existing result, a proposed analysis or a wording change. Cite the exact figure, script or manuscript passage when available. Mark proposed work as pending. Draft a reply only for points supported by the supplied evidence.

> [리뷰 코멘트]를 요청별로 나누고 기존 결과, 추가 분석 제안, 문구 수정 중 어디에 해당하는지 표시해 주세요. 근거가 있으면 그림 번호, 코드 또는 원고 위치를 적어 주세요. 계획 중인 분석은 미완료로 표시하고, 제공된 근거로 답할 수 있는 항목만 답변 초안을 작성해 주세요.
