# 대수 구조로부터 차원 발견하기

> 공간의 차원과 기하학적 성질을 전제하지 않고, 대수적 연산과 원소 사이의 관계만으로 도출할 수 있는가? AI나 탐색으로 그런 구조를 찾을 수 있는가?

출발점: ChatGPT 대화 "허수의 90도 회전" (요약: `docs/origin.md`)

## 현재 상태

| 단계 | 목표 | 상태 |
|---|---|---|
| 선행연구 | 인용 검증, AI 대수 발견, 차원 창발 연구 정리 | 완료: `reports/AI 대수 구조 차원 창발 선행연구.md` |
| 로드맵 | 전체 PoC 계획과 실행 루프 규칙 | `docs/poc_roadmap.md` |
| Phase 1 | 합성 법칙 → 차원 {1,2,4,8}과 R, C, H, O 재발견 | ✅ PASS · `results/phase1_report.md` |
| Phase 1b | 노름 없이 영인자 없음만 → {1,2,4,8}, 대수에서 so(3)·G₂ 판독 | ✅ PASS (재검증 3회) · `results/phase1b_report.md` |
| Phase 2 | v² = Q(v) → 2ⁿ, Bott 표 45/45, 최소 스피너 차원 | ✅ PASS · `results/phase2_report.md` |
| Phase 3 | 좌표 없는 차원 추정 (격자, 퍼지 구, 인과집합, 라벨 섞은 얽힘) | ✅ PASS · `results/phase3_report.md` |
| Phase 4 | 회전 vs 부스트, so(1,3), 3+1 필터 | ✅ PASS · `results/phase4_report.md` |
| Phase 5 | 실수 vs 복소 QM (6√2), 디랙 4성분, E² = p² + m² | ✅ PASS (재검증 1회) · `results/phase5_report.md` |
| Phase 6 | 진화 탐색 + 물리적 관측 기준 (법칙 제안: Claude) → C⊗H⊗O, 발견 없음 | ✅ PASS (재검증 v2) · `results/phase6_report.md` |
| Phase 6c | 순환논증 제거: 4D를 전제한 기준 전부 배제, 차원은 출력 | ✅ C⊗H⊗O 3/3, **시공간 차원은 도출되지 않음** · `results/phase6c_report.md` |
| Phase 7 | 비순환 차원 판독: 스펙트럼 · 궤도 · 얽힘 · 합의 | ✅ 대조군 통과, C⊗H⊗O는 **차원을 정하지 않음** (6.3 / 12 / 정의 불가) · `results/phase7_report.md` |
| Phase 8 | 국소성 규칙 앙상블 (6종) | ✅ 대조군 통과, 규칙마다 4 / 6 / 12 / 정의 불가 → **차원은 국소성 규칙의 함수** · `results/phase8_report.md` |
| Phase 9 | 스펙트럼이 국소성을 고르는가 (CPR, 5큐비트) | ⚠️ 사전 기대 2건 정정. **이 크기에서는 원리적으로 불가능** (매개변수 90 > 조건 31) · `results/phase9_report.md` |
| Phase 10 | 벌 수 m을 정하는 내재적 원리 (삼중성 · 스펙트럼 하한 · 예외 조르당) | 미결정 (3 / 2 / 3). O에 특유한 내재적 3(J₃(O))이 하한 m ≥ 2를 만족 · `results/phase10_report.md` |
| Phase 11 | 예외 조르당 대수 J₃(O)의 차원 판독 | 대조군 통과 (f₄ 수치 재현). 판독 6개 중 합의 없음 → **차원 미결정** · `results/phase11_report.md` |
| Phase 12 | 퍼지 스펙트럼 범위 확장 (무게 블록법, N ≤ 324) | 예측 1건 실패. su(3)의 "≈ 4"는 표현의 실수/복소 선택에 의존. 결론 유지 · `results/phase12_report.md` |
| Phase 13 | 에너지 원리 (graphity형) | 바닥상태는 K₆,₆ / Q₆ 덩어리(유한). 담금질의 "3"은 출발 조건의 기억 · `results/phase13_report.md` |
| Phase 14 | 안정성 원리 (이력 무관 + 다양체다움) | 이력 무관한 응축 상은 있으나 추정기 불일치(3.3 대 2.3) → 차원 미결정 · `results/phase14_report.md` |
| Phase 15 | 얽힘 기하의 상대론적 행동 (인과 원뿔, 중력 응답) | ✗ 사전 기준 실패. 중력형 응답의 증거 없음 (갭 있는 모형) · `results/phase15_report.md` |
| Phase 16 | 얽힘의 제1법칙 (임계 사슬의 국소 모듈러 해밀토니안) | ✅ 재설계 후 통과: 임계 0.995, 갭 있으면 깨짐 (1차 설계는 실패) · `results/phase16_report.md` |

**연구 요약:** [`docs/RESEARCH_SUMMARY.md`](docs/RESEARCH_SUMMARY.md)

**Phase 1 결과 요약.** 차원 n을 1부터 9까지 돌리면서 실수 계수 곱셈표를 맹목적으로 탐색했습니다. 합성 법칙 |xy| = |x||y|를 요구하면 정확히 **1, 2, 4, 8차원에서만** 해가 나왔고, 각각 R, C, H, O로 판정됐습니다(후르비츠 정리 재현). 결합법칙·교대법칙은 요구하지 않았는데도 저절로 성립했습니다. 단위 원소를 곱하는 것이 회전이라는 성질도 측정으로 확인했습니다.

## 구조

```
algebra_search/
  core.py       구조 상수 텐서, 법칙(교환/결합/교대/합성)의 정확한 잔차
  search.py     무작위 재시작 + L-BFGS 맹목 탐색
  classify.py   기저 불변 성질 측정, R/C/H/O 동형 판정, 회전각 측정
  symbolic.py   2차원 단위 대수의 정확한 분류 (SymPy)
  division.py   영인자 탐지(쌍 L-BFGS + SVD 연마), 나눗셈 대수 탐색
  symmetry.py   미분 대수 Der(A), 킬링 형식, 계수, 켤레 작용
  clifford.py   v² = Q(v)로부터 클리퍼드 대수, 닫힘 차원 측정
  structure.py  중심 + 트레이스 형식 부호수로 M_m(R/C/H) 판정
  reps.py       최소 실수 표현 탐색
  dimension.py  하우스도르프/스펙트럼/Weyl/열 트레이스/Myrheim–Meyer 추정기
  benchmarks.py 격자, 퍼지 구, 인과집합, 자유 페르미온 상호정보 그래프
  spacetime.py  이중벡터 분류, so(p,q) 판독, 로터, 3+1 필터
  physics.py    Renou 게임, 복소 감마 행렬 탐색, 디랙 분산
  laws.py       Phase 6 법칙 라이브러리, 부호 있는 합성, 분할 케일리–딕슨
  observe.py    관측 사전: 대수 → 3+1 시공간, 스피너, 편광, 복소 QM, SU(3), SU(2)
  evolve.py     진화 탐색 (중간 저장·재개 지원)
  readout.py    비순환 차원 판독: 퍼지 공간 스펙트럼, 일반 궤도, 생성자 그래프 얽힘
  locality.py   국소성 규칙: 교환 관계 자유 구조(직각 아르틴 군), 계수, 군 차원
  spectral_locality.py  스펙트럼만으로 2-국소 분해 탐색, 유일성 셈과 야코비안
  multiplicity.py 삼중성 대수와 표현 동치, 예외 조르당 대수 검사
  albert.py     J₃(K) 조르당 곱 텐서, 조르당 차수
  fuzzy_blocks.py 퍼지 라플라시안의 정확한 무게 블록 대각화
  graphity.py   차수 보존 이중 간선 교환 담금질, 4-사이클 점진 계산
  emergent_gravity.py 얽힘 가중 그래프, 국소 퀜치, 결손각
run_phase*.py   각 Phase 실행 + 사전 기준 판정 → results/phase*_results.json
tests/          pytest
research_notes/ 선행연구 원노트
reports/        선행연구 보고서
```

## 실행

```bash
python -m pytest -q tests
python -m algebra_search.symbolic
python run_phase1.py --max-n 9
python run_phase1b.py; python run_phase2.py; python run_phase3.py; python run_phase4.py; python run_phase5.py
python run_phase6.py   # 기본 4스레드·낮은 우선순위, results/phase6_ckpt/에서 이어서 실행
python run_phase6c.py  # 순환논증 제거판
python run_phase7.py   # 비순환 차원 판독
python run_phase8.py   # 국소성 규칙 앙상블
python run_phase9.py   # 스펙트럼 국소성 (약 10분)
python run_phase10.py  # 벌 수 원리
python run_phase11.py  # J₃(O) 판독
python run_phase12.py  # 퍼지 범위 확장 (f₄ 단계가 약 30분)
python run_phase13.py; python run_phase13_v2.py  # 에너지 원리
python run_phase14.py  # 안정성 원리 (약 1시간, 중간 저장)
python run_phase15.py  # 인과 원뿔과 중력 응답
python run_phase16.py  # 얽힘의 제1법칙
```

필요 패키지: Python 3.11, `pip install -r requirements.txt` (numpy, scipy, sympy, torch CPU, networkx, pytest).
