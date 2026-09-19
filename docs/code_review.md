# repseq 코드 리뷰 & 수정 기록 (병목 · 역할모호 · 견고성)

실제 스캔/프로파일 + 병렬 에이전트 교차검증 기반. 검증 데이터: 단일세포 10x BCR
(세포 4094, contig 7439, heavy 3264, VJL 그룹 1013, 최대 그룹 86, 61컬럼).

---

## ✅ 오늘 수정 완료 (문제 → 수정 → 결과)

전부 실파이프라인 재실행 + 단위검증 + **82/82 테스트 통과**로 확인. default 과학 출력 불변
(클론 2512 · isotype 98.5% · mutation 2748행).

### 1. isotype(c_call) 0% — MakeDb `--10x` 미사용
- **문제**: IgBLAST가 isotype을 fmt7에 정상 출력하지만, repseq 경로(blast `-outfmt 7` + Change-O
  `MakeDb.py`)가 C-gene을 `c_call`로 안 옮겨 **전 contig c_call=NA(0%)**. QC의 NA 필터가 전 행을 탈락시키기도 함.
- **수정**: `cli/pipeline.py` `annotate()`의 MakeDb `--10x` 플래그를 `input_type=="10x"`면 `true`로
  (`"--mk-10x", "true" if c.input_type=="10x" else "false"`). Cell Ranger `filtered_contig_annotations.csv`의
  `c_gene`(+umi/read count)을 병합.
- **결과**: isotype **0% → 98.5%(전체) / 97.5%(IGH)**, `umi_count`/`consensus_count`도 채워짐, **클론 수 불변(2512)**.
  독립 caller(IgBLAST AIRR)·blastn으로 dandelion(97.9%)과 거의 일치 확인.

### 2. [C2] 다샘플 10x cell_id 충돌 — 조용히 wrong (hl/propagate 모드)
- **문제**: annotate가 `cell_id`를 **bare 바코드**로 설정(샘플 prefix 없음). 여러 샘플을 한 `subject_id`로
  pool하면 **다른 샘플의 동일 10x 바코드가 한 '세포'로 병합**. `hl`/`propagate` 클론모드에서 per-cell
  H/L 시그니처·짝이 **에러 없이 오염**(default `heavy` 모드는 cell_id 미사용이라 무영향).
- **수정**: `cli/pipeline.py` `_concat_tsvs_for_subject`에서 **pooling(>1 샘플) 시** `cell_id`에
  `{sample_id}_` 접두사(heavy/light 동일 적용). 단일 샘플은 불변.
- **결과**: pooled 출력 cell_id **100% 접두사**(`VDJ16_AAAC...`), 충돌 제거, **클론 2512 불변**.

### 3. [B2] 바코드 추출 분산 + anndata_io 정규식 버그
- **문제**: cell_id 추출이 annotate(`_contig_\d+$`)·demux(`split("_contig")`)·`anndata_io._barcode`
  (`^[ACGT]{6,}-\d+`)로 제각각. 특히 anndata 정규식은 **샘플 prefix가 붙거나 `-1`이 없으면 strip 실패 →
  미strip된 contig id 반환 → contig마다 별도 cell → clone size 오류**(테스트로 입증). C2 수정과 충돌.
- **수정**: `utils.cell_id_from_seq_id(seq_id, prefix=None)` 공용 util 추가(앵커드 `_contig_\d+$`),
  `anndata_io._barcode`를 이 util로 교체.
- **결과**: 표준/접두사/`-1`없음 3케이스 모두 정확 strip. C2와 정합.

### 4. [C1] 실패해도 조용히 exit 0 (디버깅 지옥)
- **문제**: annotate가 QC에서 전 행 탈락(c_call NA 등) 시, infer_clone이 입력 0행 시 **출력 0+exit 0**.
  파이프라인은 2~3단계 뒤 bridge에서 `"Bridge produced 0 rows"`로 **엉뚱한 step을 지목**하며 크래시(2회 디버깅함).
- **수정**: `cli/annotate.py` QC 직후 **샘플별 pass/fail 카운트 stderr 출력** + 전 행 탈락 시 원인(qc-col-na) 경고.
  `cli/infer_clone.py` 서브젝트별 **클론 수 출력** + 0클론 경고.
- **결과**: `[annotate] VDJ16: QC pass=2538 fail=37 (db-pass=2575)`,
  `[infer_clone] AQP4: 3264 seqs -> 2512 clones` 즉시 가시화 → 원인 추적 즉시.

### 5. [B3] MakeDb 역할 거짓 로그 + dead import
- **문제**: `cli/annotate.py:201`이 `"MakeDb: using native bcr_makedb (no Change-O dependency)"`라고
  쓰지만 실제론 Change-O `MakeDb.py`를 호출(Change-O 없으면 바로 FileNotFoundError) → 로그가 사실과 반대.
  `from repseq.makedb import make_db`는 **import만 되고 미사용**(미완성 마이그레이션 흔적).
- **수정**: 로그를 `"MakeDb: Change-O MakeDb.py (igblast parser) via subprocess"`로 정정 + dead import 제거.
- **결과**: 로그가 실제 동작과 일치, import 정리.

### 6. dead code 삭제 — `clone._norm_hamming_aa`
- **문제**: `clone.py`의 `_norm_hamming_aa`가 **호출처 0건**(aa 거리 경로는 inline 재구현). 리뷰가 "활성 중복"으로
  오인했으나 실제론 dead.
- **수정**: 함수 삭제.
- **결과**: 코드 감소, 테스트 통과.

### 7. [D2-#1] pipeline 호출부 단일문자 플래그 → `--long`
- **문제**: `cli/pipeline.py` `annotate()`가 `-T`,`-R`,`-9` 등 **~50개 단일문자 플래그**를 인라인으로 박음.
  `-T false`(10x 버그)가 여기서 눈에 안 띄었음.
- **수정**: 전부 자기설명적 long 플래그로(`-T`→`--mk-10x`, `-R`→`--ig-format`, `-9`→`--qc-max-n` …). 파서는 둘 다 수용.
- **결과**: 호출부 가독성↑, **결과 완전 동일**(2512/98.5%/2748)로 동등성 확인.

### 8. pipeline 연산자 우선순위 모호 (`cli/pipeline.py:285`)
- **문제**: `if not A or B and C:` — `and`가 먼저 묶여 의도와 다르게 읽힘(`qc_col_na` 재적용 조건).
- **수정**: `if not A or (B and C):` 괄호 명시(동작 동일, 의도 명확).

### 9. [A1] `graphs._pairwise_hamming_matrix` 순수파이썬 O(n²)
- **문제**: 그룹 내 전쌍 Hamming을 파이썬 이중루프로 계산.
- **수정**: 동일길이일 때 numpy 벡터화(다른 길이는 스칼라 폴백). 결과 동일.
- **결과**: n=800 **760ms→51ms (~15×)**, 네트워크 edge 124 동일. (단, 재평가상 **실제 규모 병목은 아님** —
  최대 그룹 86에선 구코드도 ~9ms. `get_bcr_network`는 standalone `repseq-graphs` 전용이라 파이프라인 무관.)

### 10. [C3] distance KDE 폴백 무로그 (`distance.py:208`)
- **문제**: `*_auto` threshold에서 KDE 실패 시 histogram으로 **조용히** 대체 → 다른 threshold가 silent.
- **수정**: `except Exception as e:` + `log.warning("KDE ... failed (%s: %s); histogram fallback")`.
  폴백은 유지(robustness), silent만 제거.
- **결과**: 저하 시 로그 노출. (default 고정 0.15는 무관.)

### 11. infer_clone propagate dedup이 UMI 무시 (`cli/infer_clone.py`)
- **문제**: `propagate` 모드에서 세포당 heavy 2개면 `drop_duplicates(keep="first")`가 **파일순서**로 선택 →
  light가 지배 BCR이 아닌 heavy의 clone에 짝지어질 수 있음(silent). default heavy 모드 무영향.
- **수정**: dedup 전 **UMI(consensus_count 등) 내림차순 정렬** → "first"=지배 heavy.
- **결과**: 단위검증에서 세포가 UMI 최고 clone(c42, UMI 3000) 선택 확인.

### 12. demux bare except → 모호한 NameError (`demux.py:86`)
- **문제**: hashtag 파일을 탭/콤마 둘 다 못 읽으면 `df` 미정의 → 이후 `df.columns`에서
  `NameError`(원인 오해).
- **수정**: `df=None` 추적 후 둘 다 실패 시 **명확한 ValueError**(파일명 포함).
- **결과**: 못 읽는 파일 → `"Could not read demux file X as TSV or CSV"` 명시.

> 참고: 같은 날 추가한 **dandelion-only 기능**(diversity/spectratype/vj_usage_pca/network metric/anndata
> transfer/cell_level_qc fold-change+annotate_dual/isotype blastn/pseudobulk/io)은 별도 문서 참조:
> `dandelion_only_features.md`, `cell_level_qc_foldchange.md`, `repseq_vs_dandelion.md`.

---

## 🟡 보류 (real이지만 현 규모엔 효과 미미 — bulk/대규모·특정모드 전용)

- **[A4] clone 추론 pandas 오버헤드**: `_count_non_acgt` 벡터화 + 중복 per-group `.copy()` 제거.
  단일세포에선 1.7s/76s≈1%로 무의미, **32k contig에서 20s**일 때 유효. (효과 M)
- **[A3] 거대 VJL 그룹 메모리 가드**: n×n 거리행렬 메모리(15k 그룹=1.8GB). 임계 초과 시 mmseqs2/경고.
  단일세포 최대 그룹 86(2ms)엔 무관, **대규모 bulk public clone OOM 방지**용. (효과 M, 정확성 리스크)

---

## ❌ 재평가로 기각/축소 (병렬 에이전트 교차검증)

- **[A5] bridge 반복 read — WRONG**: 추적 결과 동일 TSV 중복 read 없음. 기각.
- **[A2] get_bcr_network O(n²)**: **파이프라인 미호출(standalone CLI 전용)** → 파이프라인 영향 0.
  또 `get_loc`는 RangeIndex에서 O(1)로 무죄, 진짜는 per-clone 전컬럼 mask. CLI 한정 MARGINAL.
- **[B1] Hamming "하나로 통합"**: 네 구현은 nearest-vector/full-matrix/subject-masked/multi-method로
  **계약이 달라** 통합은 손해. (dead code 삭제 + 반복 커널 추출만 유효 — dead code는 위에서 처리)
- **[D1] 단일문자 플래그 파서 재작성**: 모두 `--long` alias 있고 버그는 caller에 있었음 → 파서 재작성은 churn. 기각.
  (대신 호출부 long 플래그 = D2-#1로 처리.)
- **[D2-#2] QC 기본값(max-N 등) config 노출**: 재현성용 고정값 speculative 노출은 과설계. 보류.

---

## 부록 — 검증 요약
- 전체 파이프라인 EXIT 0, 과학 출력 동일(클론 2512 · isotype 98.5% · mutation 2748).
- cell_id 샘플 접두사 100%, C1 로그 가시화, long-flag 동등성 확인.
- `pytest tests/`: **82 passed**.
