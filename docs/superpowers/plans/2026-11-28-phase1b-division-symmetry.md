# Phase 1b: 나눗셈 대수 + 대칭군 판독 Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** 노름 없이 "영인자 없음" 조건만으로 차원 {1, 2, 4, 8}을 재현하고, 찾은 대수에서 대칭군(미분 대수, SO(3) 이중 덮개)을 판독한다.

**Architecture:** 대칭군 판독은 `algebra_search/` 아래 새 모듈 `division.py`(나눗셈 점수, 적대적 탐색, 영인자 증거)와 `symmetry.py`(미분 대수, 켤레 작용)에서 한다. 탐색은 Phase 1의 `unital_tensor`와 L-BFGS 패턴을 재사용하고, 판정은 `run_phase1b.py`가 사전에 정한 기준으로 한다.

**Tech Stack:** Python 3.11, numpy, torch (CPU, float64), sympy, pytest

**Spec:** `docs/poc_roadmap.md` § Phase 1b, § 실행 루프 규칙

## Global Constraints

- 탐색 코드에 참조 대수(R/C/H/O 곱셈표)를 넣지 않는다. 참조 대수는 테스트와 판정에만 쓴다.
- 모든 무작위성은 시드로 고정한다.
- 성공 기준 (사전 고정):
  - 나눗셈 해가 나오는 차원 = {1, 2, 4, 8} (n = 1..9)
  - dim Der: R 0, C 0, H 3, O 14
  - Der(H)와 Der(O)의 킬링 형식이 음정부호
  - rank Der(O) = 2
  - 켤레 작용 x ↦ qxq⁻¹이 Im H 위의 SO(3) 원소이고, q와 −q가 같은 행렬을 준다.

## Review Focus

1. 얇은 영인자 집합 (D = b²+4a가 아주 작은 양수인 2D 대수): 나눗셈 점수가 0 근처로 나와야 한다. → Task 1 `test_thin_zero_divisor_set_detected`
2. 기저 변환: 단위원을 보존하는 직교 기저 변환 뒤에도 점수와 dim Der가 변하지 않아야 한다. → Task 1, Task 3
3. 계수 폭주: 탐색이 계수를 키워 점수를 속이면 안 된다 (max |C| ≤ 1e3). → Task 2
4. 수치 해의 영공간 허용오차: 잔차 1e-12인 탐색 해에서도 dim Der가 안정적이어야 한다. 특이값 간격이 1e3배 미만이면 "ambiguous"로 표시한다. → Task 3
5. n = 1 경계: 모든 함수가 R(1×1×1)을 처리해야 한다. → Task 1, Task 3

---

### Task 1: 나눗셈 점수와 영인자 증거

**Files:** Create `algebra_search/division.py`, Modify `algebra_search/core.py` (add `change_basis`), Test `tests/test_division.py`

**Interfaces:**
- Produces:
  - `change_basis(C: np.ndarray, P: np.ndarray) -> np.ndarray`: 새 기저 e'_i = Σ P[a,i] e_a에서의 구조 상수
  - `conformality(C: np.ndarray, x: np.ndarray) -> float`: σ_min(L_x)/σ_max(L_x)
  - `division_score(C: np.ndarray, restarts: int = 64, seed: int = 0) -> tuple[float, np.ndarray]`: 단위구 위 최소 conformality와 그 방향 x (torch로 x = z/|z|를 최적화)
  - `zero_divisor_witness(C, x) -> tuple[np.ndarray, np.ndarray, float]`: (x, y, |xy|/(|x||y|)), 여기서 y는 L_x의 최소 특이 벡터

- [ ] Step 1: 테스트 작성
  - `test_reference_division_algebras_score_one`: R, C, H, O 점수 > 0.999
  - `test_split_complex_and_dual_score_zero`: e² = +1과 e² = 0인 2D 대수의 점수 < 1e-6, 증거 비율 < 1e-6
  - `test_sedenions_have_zero_divisors`: 점수 < 1e-4
  - `test_thin_zero_divisor_set_detected`: e² = 1e-4 (D > 0 근소) → 점수 < 1e-2
  - `test_random_odd_dim_algebra_not_division`: 무작위 3D 단위 대수 → 점수 < 1e-6
  - `test_score_invariant_under_orthogonal_basis_change`: O에 단위원 보존 직교 P 적용 → 차이 < 1e-6
- [ ] Step 2: 실행해서 실패 확인 (`pytest tests/test_division.py`)
- [ ] Step 3: 구현
- [ ] Step 4: 통과 확인

### Task 2: 나눗셈 대수 탐색

**Files:** Modify `algebra_search/division.py`, Test `tests/test_division.py`

**Interfaces:**
- Consumes: `unital_tensor`, `n_free` (core), `conformality`
- Produces: `search_division(n: int, restarts: int = 10, seed: int = 0, pool: int = 256, rounds: int = 30) -> Result` (search.Result 재사용; `best_loss` 자리에 `1 - 검증 점수`를 넣는다)

알고리즘 (교대 최적화):

```
free ~ N(0,1)
X = pool개의 무작위 단위 벡터
반복 rounds:
    안쪽: X를 conformality를 줄이는 방향으로 20 step Adam (적대적 방향 갱신)
    바깥: free를 soft-min_τ(conformality(C, X))를 키우는 방향으로 50 step Adam
           (τ = 0.02, 계수 L2 페널티 1e-4)
검증: division_score(C, restarts=128, 독립 시드) — 이 값만 판정에 쓴다
성공: 검증 점수 ≥ 0.5 그리고 max|C| ≤ 1e3
```

- [ ] Step 1: 테스트 작성: `test_division_search_dim2_found`, `test_division_search_dim3_not_found` (검증 점수 < 0.05), `test_division_search_dim4_found`, `test_division_search_coefficients_bounded`
- [ ] Step 2~4: 실패 확인 → 구현 → 통과

### Task 3: 미분 대수와 리 대수 판독

**Files:** Create `algebra_search/symmetry.py`, Test `tests/test_symmetry.py`

**Interfaces:**
- Produces:
  - `derivations(C) -> tuple[np.ndarray, bool]`: (k, n, n) 기저와 ambiguous 여부. 방정식 Σ_k C_ijk D[m,k] = Σ_a D[a,i] C_ajm + Σ_a D[a,j] C_iam의 영공간으로 구한다.
  - `killing_form(basis) -> np.ndarray`: 교환자 구조 상수로부터 계산
  - `lie_rank(basis, seed=0) -> int`: 일반 원소의 중심화 차원

- [ ] Step 1: 테스트 작성
  - `test_derivation_dims`: R 0, C 0, H 3, O 14
  - `test_killing_negative_definite_H_O`
  - `test_rank_G2_is_2`
  - `test_der_dim_invariant_under_basis_change`: O에 무작위 직교 P → 14
  - `test_split_complex_der_dim_0`
- [ ] Step 2~4: 실패 확인 → 구현 → 통과

### Task 4: 사원수 켤레 작용 = SO(3) 이중 덮개

**Files:** Modify `algebra_search/symmetry.py`, Test `tests/test_symmetry.py`

**Interfaces:**
- Produces: `conjugation_matrix(C, q) -> np.ndarray`: Im A 위에서 x ↦ q x q⁻¹ ((n−1)×(n−1)). q⁻¹은 L_q의 역행렬로 구한다(켤레 연산을 가정하지 않기 위해).

- [ ] Step 1: 테스트 `test_conjugation_is_SO3_and_double_cover`: 무작위 단위 q 50개에 대해 MᵀM = I, det M = 1, M(q) = M(−q). 또 서로 다른 단위 q 두 개가 같은 M을 주는 경우는 q′ = ±q뿐이어야 한다(q가 M에서 부호를 제외하고 복원되는지로 확인).
- [ ] Step 2~4: 실패 확인 → 구현 → 통과

### Task 5: Phase 1b 실행과 판정

**Files:** Create `run_phase1b.py`, `results/phase1b_results.json`, `results/phase1b_report.md`

- [ ] Step 1: `python run_phase1b.py`로 n = 1..9 나눗셈 탐색 → 찾은 해와 Phase 1 해에 대칭 판독
- [ ] Step 2: 사전 기준으로 판정해서 PASS/FAIL을 출력한다. FAIL이면 로드맵의 재검증 루프(최대 3회)를 따른다.
- [ ] Step 3: 보고서 작성 (넣은 것/넣지 않은 것, 결과표, 재검증 이력, 한계)
