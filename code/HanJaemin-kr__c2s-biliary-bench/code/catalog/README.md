# 담도암·담낭암 공개 단일세포 데이터 / Public single-cell datasets for biliary tract cancers

공개 연구 데이터의 원본, 검체 구성, 세포별 라벨 확인 상태를 한곳에서 찾을 수 있습니다. 아래 표의 GEO 페이지에서 원본을 받고, 분석에 사용한 원본 연구를 인용해 주세요.

Find public datasets, specimen coverage, and annotation availability. Follow the GEO links for the original files and cite the originating study when you use a dataset.

| 데이터 / Dataset | 암종 및 검체 / Cancer groups and specimens | 세포 라벨과 사용 상태 / Labels and integration |
|---|---|---|
| [GSE125449](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE125449) | 간내 담도암(iCCA) 환자 10명, 간세포암(HCC) 비교군 9명 / 19 liver tumor specimens | 저자 라벨 있음 / Author labels available · [다운로드 코드 / Loader](https://github.com/HanJaemin-kr/c2s-biliary-bench/blob/HEAD/scripts/01_download.py) |
| [GSE138709](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138709) | 간내 담도암(iCCA) 종양 샘플 5개, 인접 비종양 샘플 3개 / 5 tumor and 3 adjacent non-tumor specimens | 세포별 라벨 파일 위치 확인 필요 / Cell-level annotation file unverified |
| [GSE201425](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE201425) | 간내 담도암(iCCA) 2명, 담낭암(GBC) 2명, 원위부 담도암(dCCA) 1명, 총 16개 검체 / 5 donors and 16 matched specimens in an immune-focused study | GEO에 저자 라벨 없음. 이 프로젝트가 마커 기반 기준 라벨 생성 / No author labels on GEO; marker-based reference labels made by this project · [결과 / Results](https://github.com/HanJaemin-kr/c2s-biliary-bench/blob/HEAD/docs/results/gse201425.md) |

- [데이터 목록 CSV / Dataset CSV](https://github.com/HanJaemin-kr/c2s-biliary-bench/blob/HEAD/catalog/datasets.csv) — 환자 수와 검체 수는 따로 기록합니다. 빈 값은 미확인입니다. A blank field means unverified or unavailable in this catalog.
- [원문 라벨과 Cell Ontology 연결표 / Source label and Cell Ontology mappings](https://github.com/HanJaemin-kr/c2s-biliary-bench/blob/HEAD/catalog/cell-labels.csv) — 첫 데이터의 원문 라벨을 보존합니다. `pending` 항목은 출처 검토가 필요합니다. `mapped` indicates a term match for the author label. `not specified` records that the label does not itself establish malignancy.
- [첫 분석과 재실행 방법 / First analysis and rerun instructions](https://github.com/HanJaemin-kr/c2s-biliary-bench/blob/HEAD/docs/results/2b_all/README.md)
- [데이터 제보·수정 / Suggest or correct a dataset](https://github.com/HanJaemin-kr/c2s-biliary-bench/issues/new?template=dataset.yml)

## 메타데이터 기준 / Metadata rules

환자의 암종, 채취한 조직, 세포 유형, 저자의 악성 여부 표기를 각각 기록합니다. 데이터셋 단위 목록의 암종과 검체 설명은 해당 연구의 구성입니다. 개별 세포의 조직이나 악성 여부를 그 구성에서 추정하지 않습니다.

Record disease, sampled tissue, cell type, and the source's malignancy annotation as distinct fields when curating specimen or cell metadata. The dataset CSV describes study coverage. The separate label CSV preserves the study wording and records the source of each mapping. Use [CELLxGENE's metadata guidance](https://cellxgene.cziscience.com/docs/032__Contribute%20and%20Publish%20Data) for Cell Ontology, MONDO, and UBERON identifiers as those fields are added.

GEO의 공개 상태는 목록에서 원본에 접근할 수 있다는 뜻입니다. 파일을 재배포하기 전에는 원본 이용 조건을 확인해 주세요. Public GEO access describes availability. Follow the source's terms when redistributing files.
