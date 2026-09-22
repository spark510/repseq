# `cell_level_qc` — 단일세포 contig QC와 UMI fold-change 옵션

`repseq/src/repseq/qc.py` 의 `cell_level_qc()` 동작을 시나리오별로(어느 contig·서열이
남고 탈락하는지까지) 상세히 정리한다.

이 함수는 10x 단일세포 BCR/TCR에서 **cell 당 어떤 contig를 남길지** 결정한다.
파이프라인의 `annotate` 단계(`repseq.cli.annotate`)에서 heavy/light split 직후 호출되며,
`*_qc-pass.tsv`(통과)와 `*_cell-qc-fail.tsv`(탈락)로 나뉜다.

---

## 0. 설계 원칙 (호환성 보장)

> **`umi_foldchange_cutoff=None`(기본값)이면 기존 동작과 100% 동일하다.**
> 즉 "chain별 최고 UMI contig 1개만 남기고 나머지는 탈락". fold-change 판정은
> **값을 명시(`umi_foldchange_cutoff=2` 등)했을 때만** 작동한다. 기존 파이프라인·노트북은
> 아무 변화 없음.

```python
def cell_level_qc(
    df,
    col_cell="cell_id",
    col_locus="locus",
    col_umi="consensus_count",
    chain_type="IG",            # "IG" | "TR"
    logic_num_hl="1H_min1L",    # "1H_1L" | "1H" | "1H_min1L"
    umi_foldchange_cutoff=None, # None = 기존 동작 / 숫자 = fold-change 판정
    ntop_heavy=1,               # heavy 최대 보존 개수
    ntop_light=1,               # light 최대 보존 개수
): -> (pass_df, fail_df)
```

---

## 1. 용어 / chain 분류

| chain_type | heavy 취급 locus | light 취급 locus |
|---|---|---|
| `IG`  | `IGH` | `IGK`, `IGL` |
| `TR`  | `TRB`, `TRD` | `TRA`, `TRG` |

- **UMI 값(`_umi`)**: `consensus_count` → `duplicate_count` → `consensus_count` → `umis` 순으로
  처음 존재하는 컬럼을 사용. 하나도 없으면 모든 contig의 `_umi=0` (→ 동률, file 순서로 tie-break).
  > 10x에서 `--10x` 병합(파이프라인 기본) 이후 `consensus_count`/`umi_count`가 채워지므로
  > UMI 기반 선택이 실제로 작동한다. 병합 전이면 사실상 file 순서 선택.

---

## 2. 처리 순서 (cell 하나당)

```
1) (TR 전용) 한 cell이 αβ계(TRB/TRA)와 γδ계(TRD/TRG)를 섞으면 → cell 전체 탈락
2) heavy = cell의 heavy contig들,  light = cell의 light contig들
3) logic_num_hl 게이트:
     1H_1L     : heavy 정확히 1개 AND light 정확히 1개
     1H        : heavy >= 1개
     1H_min1L  : heavy >= 1개 AND light >= 1개   (기본값)
   → 불만족이면 cell 전체 탈락
4) 통과 cell: heavy에서 _select_chain_contigs(...), light에서 _select_chain_contigs(...)
   → 선택된 contig만 pass, 나머지 같은 cell contig는 fail
```

### `_select_chain_contigs(chain_df, cutoff, ntop)` 핵심

UMI 내림차순 정렬 후:

- `cutoff is None` → **최상위 1개만** 반환 (기존 동작, `ntop` 무시).
- `cutoff` 지정 → `floor = top_umi / cutoff` 계산 후, 위에서부터:
  - 첫(=지배) contig는 **무조건** 보존,
  - 이후 contig는 `umi >= floor` 이면 보존,
  - 보존 개수가 `ntop`에 도달하면 중단.

정렬이 내림차순이므로 한 번 `floor` 밑으로 내려가면 그 뒤는 전부 탈락한다.

**"cutoff배 이내"의 의미**: `top_umi / secondary_umi <= cutoff`
 ⟺ `secondary_umi >= top_umi / cutoff = floor`.

| cutoff | floor | 의미 |
|---|---|---|
| `None` | – | top-1만 (legacy) |
| `1`    | `top` | top과 **동률**인 것만 (가장 엄격) |
| `2`    | `top/2` | top의 절반 이상 UMI면 보존 |
| `5`    | `top/5` | top의 1/5 이상이면 보존 |
| `1e9`  | ≈0 | UMI 무관, `ntop`개까지 보존 |

---

## 3. 시나리오별 상세 (서열까지)

아래 예시 데이터(IG, `chain_type="IG"`). `junction`은 설명용 가상 CDR3 nt.

### 시나리오 A — 깨끗한 1H+1L 세포
입력:
| cell | locus | consensus_count | junction |
|---|---|---|---|
| C1 | IGH | 120 | `TGTGCGAGAGGGTAC` |
| C1 | IGK |  90 | `TGTCAACAGAGTTAC` |

| 설정 | pass | fail | 비고 |
|---|---|---|---|
| 기본(None) | IGH(120), IGK(90) | – | 둘 다 유일 chain → 모두 보존 |
| cutoff=2, ntop_light=2 | IGH(120), IGK(90) | – | 결과 동일 |

→ **어떤 설정이든 동일.** 단일 pair는 항상 살아남는다.

---

### 시나리오 B — heavy가 2개 (배경/doublet 의심)
입력:
| cell | locus | consensus_count | junction |
|---|---|---|---|
| C2 | IGH | 200 | `TGTGCGAGA...AAA` (dominant) |
| C2 | IGH |  15 | `TGTGCGAGA...GGG` (minor) |
| C2 | IGK | 110 | `TGTCAACAG...TAC` |

`floor(heavy)=200/cutoff`.

| 설정 | pass | fail | 설명 |
|---|---|---|---|
| **기본(None)** | IGH(200), IGK(110) | IGH(15) | heavy top-1만. **기존 동작** |
| cutoff=2, **ntop_heavy=1** | IGH(200), IGK(110) | IGH(15) | ntop_heavy=1이라 top-1 (기본과 동일) |
| cutoff=2, ntop_heavy=2 | IGH(200), IGK(110) | IGH(15) | floor=100, 15<100 → minor 탈락 |
| cutoff=20, ntop_heavy=2 | IGH(200), **IGH(15)**, IGK(110) | – | floor=10, 15≥10 → minor도 보존(2개) |

→ heavy 이중 contig는 보통 배경. fold-change로 **명백히 약한 것만 제거**, 비등하면(=진짜 dual?) 보존.

---

### 시나리오 C — light가 2개 (진짜 dual-light: IGK + IGL) ★핵심
입력:
| cell | locus | consensus_count | junction |
|---|---|---|---|
| C3 | IGH | 150 | `TGTGCGAGAGAT` |
| C3 | IGK |  88 | `TGTCAACAGAGT` |
| C3 | IGL |  70 | `TGTCAGTCATAT` |

`floor(light)=88/cutoff` (light의 top은 IGK 88).

| 설정 | pass | fail | 설명 |
|---|---|---|---|
| **기본(None)** | IGH(150), IGK(88) | **IGL(70)** | light top-1만 → **진짜 두 번째 light를 잃음** |
| cutoff=2, ntop_light=2 | IGH(150), IGK(88), **IGL(70)** | – | floor=44, 70≥44 → 둘 다 보존 ✅ |
| cutoff=2, ntop_light=1 | IGH(150), IGK(88) | IGL(70) | ntop_light=1이라 1개로 collapse |

→ **dandelion식 dual-light 보존**은 `cutoff` + `ntop_light>=2`를 함께 줘야 한다.

---

### 시나리오 D — light 2개지만 하나가 배경
입력:
| cell | locus | consensus_count | junction |
|---|---|---|---|
| C4 | IGH | 150 | `...` |
| C4 | IGK |  95 | `...` (진짜) |
| C4 | IGL |   6 | `...` (배경) |

| 설정 | pass | fail | 설명 |
|---|---|---|---|
| cutoff=2, ntop_light=2 | IGH, IGK(95) | IGL(6) | floor=47.5, 6<47.5 → 배경 IGL 탈락 |
| cutoff=20, ntop_light=2 | IGH, IGK(95), IGL(6) | – | floor=4.75, 6≥4.75 → 보존(주의: 느슨하면 배경도 살림) |

→ cutoff가 클수록 관대 → 배경 혼입 위험. 통상 2~5 권장.

---

### 시나리오 E — light 없음 (1 heavy, 0 light)
입력: C5 = IGH(120)만.

| logic_num_hl | 결과 |
|---|---|
| `1H_min1L`(기본) | **cell 전체 탈락** (light 필요) |
| `1H` | IGH(120) pass (light 선택). cutoff 무관 |

---

### 시나리오 F — heavy 없음 (light만)
입력: C6 = IGK(80), IGL(40)만.

| logic_num_hl | 결과 |
|---|---|
| 모든 옵션 | **cell 전체 탈락** (어떤 logic도 heavy>=1 요구) |

→ heavy 부재 cell은 어떤 설정으로도 통과 못 함.

---

### 시나리오 G — `1H_1L` 엄격 모드에서 contig가 많을 때
입력: C7 = IGH(200), IGH(15), IGK(110).

| logic_num_hl | 결과 |
|---|---|
| `1H_1L` | heavy가 2개 → "정확히 1" 위반 → **cell 전체 탈락** (fold-change 적용 전 게이트에서 컷) |
| `1H_min1L` | 통과 후 시나리오 B처럼 contig 선택 |

→ **`1H_1L`은 fold-change보다 우선**. 게이트에서 cell을 통째로 떨어뜨리므로 contig 선택 로직까지 가지 않음.

---

### 시나리오 H — TCR αβ/γδ 혼합
입력(chain_type="TR"): C8 = TRB(100), TRA(80), TRD(30).

| 결과 |
|---|
| αβ계(TRB/TRA)와 γδ계(TRD)가 한 cell에 공존 → **cell 전체 탈락** (옵션 무관, 최우선 규칙) |

---

### 시나리오 I — UMI 컬럼이 아예 없을 때
`consensus_count`/`duplicate_count`/`umis` 전부 없음 → 모든 `_umi=0`.

| 설정 | 동작 |
|---|---|
| 기본(None) | top-1 = **file 순서 첫 contig** (UMI 동률) |
| cutoff=2, ntop_light=2 | top=0, floor=0/2=0, 모든 contig `0>=0` → **ntop개까지 보존** |

→ UMI가 없으면 fold-change는 사실상 "ntop개까지 무조건 보존"으로 동작. 10x는 `--10x` 병합으로 UMI를 채워두는 게 전제.

---

## 4. 요약 매트릭스

| 상황 | 기본(None) | cutoff=2, ntop=2 |
|---|---|---|
| 1H+1L | 둘 다 | 둘 다 |
| heavy 2개(비등) | top-1 | ntop_heavy=2면 둘 다 |
| heavy 2개(약한 것) | top-1 | 약한 것 탈락 |
| light 2개(진짜 dual) | **1개만(손실)** | **둘 다 보존** |
| light 2개(배경) | 1개 | 배경 탈락 |
| heavy 0 | 탈락 | 탈락 |
| light 0 + 1H_min1L | 탈락 | 탈락 |
| 1H_1L + heavy 2 | cell 탈락 | cell 탈락 |
| TR αβ/γδ 혼합 | cell 탈락 | cell 탈락 |

## 5. 권장 사용

```python
# 기존 동작 (변화 없음)
cell_level_qc(df)

# dandelion식: 진짜 dual-light 보존 + 배경 제거
cell_level_qc(df, umi_foldchange_cutoff=2, ntop_light=2)

# 더 관대(보존 우선)하게
cell_level_qc(df, umi_foldchange_cutoff=5, ntop_heavy=2, ntop_light=2)
```

- 탈락 contig는 버려지지 않고 `fail_df`(→ `*_cell-qc-fail.tsv`)로 보존되어 사후 점검 가능.
- 권장 cutoff: **2~5**. 1은 너무 엄격(동률만), 큰 값은 배경 혼입.

---

## 부록 — `repseq-diversity` CLI 등록

다양성 지표(`diversity.py`)는 `pyproject.toml`의 `[project.scripts]`에 등록되어
설치 후 콘솔 명령으로 호출된다.

```toml
[project.scripts]
repseq-diversity = "repseq.cli.diversity:main"
```

```bash
# 재설치(엔트리포인트 반영)
pip install -e .

# 사용: AIRR TSV(들)에서 그룹별 다양성 + rarefaction
repseq-diversity -i "output/.../mutation/mu_freq_heavy_*.tsv" \
                 -o results/diversity --groupby sample_id --rarefaction
# 또는 모듈 직접 호출
python -m repseq.cli.diversity -i clones.tsv -o out/ --groupby subject_id
```

출력: `diversity.tsv`(그룹별 Shannon/Simpson/Gini/Chao1/d50 등), `--rarefaction` 시 `rarefaction.tsv`.
