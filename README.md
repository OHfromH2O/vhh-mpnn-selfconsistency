# VHH inverse-folding self-consistency benchmark

**한국어** | [English](README.en.md)

ProteinMPNN으로 재설계한 나노바디 서열이, 독립적인 구조 예측기로 되돌렸을 때
원본 backbone을 재현하는가(self-consistency)를 음성·양성 대조군과 함께 측정한 벤치마크 실습.

타깃: PDB 8YVJ — H5.2 나노바디(VHH, 129 aa) / *C. difficile* toxin A CROPs 단편(118 aa), X-ray 1.65 Å

---

## 30초 요약

**만든 것** — ProteinMPNN 설계 48건(2모드 × 3온도 × 8) + 대조군 17건(조성보존
셔플 8 / 완전무작위 8 / native 1)을 ESMFold·ColabFold로 되돌려 재현도를 측정한
벤치마크. 전처리부터 그림까지 전 단계 완료.

설계 변수 두 개를 교차했습니다. **어디를 다시 설계하는가(모드)**와
**얼마나 과감하게 뽑는가(온도)**입니다.

| 모드 | 재설계 자리 | 고정 자리 | 무엇을 보려고 |
|---|---|---|---|
| **M1** | **129자리 전부** | 없음 | 자유도를 최대로 줬을 때의 상한 |
| **M2** | **34자리** (항원과 4.5 Å 이내 접촉 ∪ CDR3) | 나머지 95자리 = 프레임워크 | 항체공학의 실제 관행 — 골격은 두고 결합부만 |

M1 은 "되는가"를, M2 는 "실제로 쓸 수 있는가"를 묻습니다. 그리고 **M2 가
프레임워크를 건드리지 않는다는 사실이 이 레포의 내장 대조군**입니다 —
프레임워크에서 재는 지표는 M2 에서 변하지 않아야 하고, 변하지 않으면 그
지표가 제대로 작동한다는 뜻입니다(결과 10 에서 실제로 그렇게 쓰였습니다).

온도는 ProteinMPNN 의 샘플링 온도 0.1 / 0.2 / 0.3 입니다. 높을수록 확률이
낮은 잔기도 뽑혀 다양성이 늘고 보수성이 줄어듭니다.

**가장 강한 결과** — 설계 scRMSD 중앙값 **1.03 Å** 대 조성보존 셔플 **2.93 Å**
(전수 기준). **분포가 겹치지 않습니다** — 설계 최대 2.11 Å < 셔플 최소 2.51 Å.
조성이 같아도 위치별로 어떤 잔기를 고르느냐가 결과를 가릅니다. 재설계 영역의
이황화결합(Cys110)은 설계 48/48이 보존했고 셔플은 12.5%, 무작위는 0%입니다.

**같이 읽어야 하는 것** — 복합체 계면은 **평가하지 못했습니다.** 양성 대조군인
native의 ipTM이 0.12로 사전 등록 임계값 0.5의 1/4이라, 그 축에 대해서는 아무
주장도 하지 않습니다(결과 6). 물리 기반 경로(Rosetta)로 일부 메웠고, 그 과정에서
설계가 복원하지 못한 축 하나를 찾았습니다 — 매몰 미충족 극성 원자(결과 8).
그리고 정답 서열 자체가 1.80 Å으로 설계 48건 중 47위입니다(결과 9).

**사후에 더 재 본 것** — ① humanness 를 재니 전체 재설계(M1)가 인간 germline 에서
**20포인트** 멀어졌고, hallmark tetrad 를 바꿨으며, 거의 모든 항체에 보존되는
**FR4 의 W-G-x-G 모티프를 24건 중 16건에서 잃었습니다.** 34자리만 바꾼 M2 는
세 축 모두 변화가 없습니다(결과 10). 구조 지표에서 같았던 두 모드가 여기서 갈립니다.
② 위 1.80 Å 의 원인을 영역별로 분해하니 **CDR1·CDR3 가 자리의 21% 로 편차의 72%** 를
만들고, M2 가 손대지 않은 프레임워크 89자리 — 서열이 native 와 글자까지 같은 자리 —
에서는 격차가 0.11 Å 으로 사라집니다. 결합 상태 루프와 자유 상태 예측의 차이라는
쪽이 데이터에 맞습니다(결과 9).

**주장하지 않는 것** — 발현·폴딩·결합은 미측정입니다. humanness 는 germline
동일성이라는 상관 지표이지 면역원성의 측정값이 아닙니다. 단일 타깃, 조건당
14건, 통계 검정 없음.

판정 기준은 코드 실행 전에
[`protein_design_sc_protocol.md`](protein_design_sc_protocol.md) §0.3에 적혀 있었고
사후에 바꾸지 않았습니다. 표 1a의 수치는 `pytest`와 `--verify`가 push마다 깨끗한
러너에서 전부 다시 계산해 대조합니다.

---

## 왜 나노바디인가, 그리고 나노바디의 조건

나노바디(VHH)는 낙타과 중쇄 항체의 가변 도메인 하나로 이루어진 ~15 kDa 단백질입니다.
작아서 조직과 종양에 잘 침투하고, 일반 항체가 닿지 못하는 틈새 에피토프에 접근하며,
미생물 발현계에서 저렴하게 만들 수 있습니다. 이 저장소가 나노바디를 고른 직접적인
이유는 단일 도메인이라 inverse folding의 입력으로 깔끔하다는 점이지만, 설계 결과를
약으로 보려면 두 가지 조건이 먼저 걸립니다.

**첫째, 크기가 곧 약동학입니다.** 신사구체 여과 역치는 50–60 kDa 근처이고 ~15 kDa인
VHH는 그 아래에 있어 신장에서 그대로 걸러집니다. 게다가 Fc 도메인이 없으므로 항체의
반감기를 늘려 주는 FcRn 재활용을 받지 못합니다. 결과가 투여 빈도로 나타납니다 —
최초로 승인된 나노바디 caplacizumab은 매일 피하주사로 투여합니다. 반감기는 Fc 융합,
알부민 결합 모이어티, PEG화로 늘릴 수 있지만 그러면 분자량이 커지면서 **조직 침투라는
나노바디의 장점 자체를 잃습니다.** 이 트레이드오프를 어느 쪽으로 풀 것인지가 설계
목표를 정합니다.

**둘째, 면역원성입니다.** 서열이 낙타과 유래이므로 사람에게 쓰려면 humanization이
전제입니다. caplacizumab도 인간화된 블록 두 개를 연결한 구조입니다. 그리고 모든
생물학적 제제는 1%에서 90%까지의 비율로 항약물항체를 유발하며, 인간 유래 서열을
써도 완전히 없앨 수는 없습니다. 항약물항체가 생기면 청소율이 빨라지고 중화 활성이
생겨 효능이 떨어집니다.

**이 저장소는 둘 중 어느 것도 측정하지 않습니다.** 측정한 것은 inverse folding으로
재설계한 서열이 독립적인 구조 예측기로 되돌렸을 때 원본 backbone을 재현하는가 하나이고,
그것은 발현성·결합력·면역원성의 대리 지표가 아닙니다. 설계 서열은 humanness 점수와
응집 경향 평가를 거쳐야 실험 후보가 됩니다. **humanness 와 화학적 라이어빌리티·
전하·pI 는 사후에 측정했고(결과 10·11), 응집 경향과 소수성 패치, 발현 숙주 제약은
아직 하지 않았습니다**([다음 단계 B-6](RESULTS_ANALYSIS.md#b-6-실험-가능성-필터-추가)).

한편 이 작업에서 나온 서열에는 측정하지 않은 쓰임이 하나 더 있습니다. 설계한 VHH가
기존 항체와 **겹치지 않는 에피토프**에 결합한다면, 같은 항원을 두 번 선별하는
sandwich ELISA의 capture·detection 쌍으로 쓸 수 있습니다. 서로 다른 부위에 결합하는
항체 두 종이 있어야 성립하는 포맷이므로, 에피토프 비중첩성은 그 자체로 가치가
됩니다. 이 저장소는 그 비중첩성을 확인하지 않았습니다.

---

## 한눈에 보기

| 단계 | 도구 | 핵심 결과 | 주요 한계 |
|---|---|---|---|
| **타깃 선정** | RCSB Search API | 8YVJ — VHH 129 aa / 항원 118 aa, X-ray 1.65 Å. 후보 3건 중 항원이 펩타이드가 아닌 유일한 건 | 단일 타깃 (한계 6) |
| **전처리 · 영역 정의** | PDBFixer, OpenMM, Biopython | 재설계 영역 **34/129자리** = 인터페이스(4.5 Å) ∪ CDR3 | ANARCI 미사용 → 정통 CDR 정의 아님 (한계 7) |
| **서열 설계** | **ProteinMPNN** | 설계 48건 — M1(129자리 전부) · M2(34자리만, 프레임워크 고정) × 온도 0.1/0.2/0.3 × 8 + 대조군 17건 | — |
| **단량체 재예측** | **ESMFold** | scRMSD **설계 1.20 Å** vs 셔플 3.01 / 무작위 3.90 → **H1 지지** | 조건당 14건 (한계 3) |
| **복합체 재예측** | **ColabFold** (AF2-multimer v3) | **ipTM 측정 실패** — 양성 대조군 native가 0.12 (임계값 0.5) | 축소 실행 (한계 4), 선정 편향 (한계 5) |
| **계면 교차검증** *(탐색적)* | **PyRosetta** ref2015 · InterfaceAnalyzer | 설계 **42/42** dG<0, 셔플 **0/5**. native가 전체 1위 (−49.6 REU).<br>단 **매몰 미충족 극성 원자**는 대조군과 구별 안 됨 (결과 8) | 고정 백본 가정 (한계 11), REU는 kcal/mol 아님 (한계 12) |
| **시각화** | **PyMOL** (스크립트 생성 + 헤드리스) | Fig 3–5 — `.pml`까지 커밋해 재현 가능 | ESMFold 예측 구조 기반 |

상세: [무엇을 했는가](#무엇을-했는가) · [결과](RESULTS_ANALYSIS.md#결과) · [한계](RESULTS_ANALYSIS.md#한계) · [다음 단계](RESULTS_ANALYSIS.md#다음-단계)

### 세 줄 요약

1. 되는 것 — inverse folding 서열은 원본 backbone을 재현하고(1.20 Å),
   그 재현도는 조성을 보존한 음성 대조군(3.01 Å)과 겹치지 않습니다.
2. 안 되는 것 — 복합체 계면은 평가조차 못 했습니다. 양성 대조군이 먼저 실패했고,
   그래서 그 축은 결과 대신 측정 실패로 보고하였습니다.
3. 그래서 한 것 — 물리 기반 경로(Rosetta)로 계면 축을 일부 복구했습니다.
   기준은 실행 전에 등록했고(`preregistration.md` §0.4), 선후는 커밋 순서로 확인됩니다.
   그 과정에서 설계가 복원하지 못한 축 하나를 찾았습니다. 계면에 묻힌
   극성 원자의 수소결합 짝(결과 8). 이 축에서는 설계가 무작위 대조군과
   구별되지 않습니다.

---

## 이 문서를 읽는 법

결과보다 한계를 먼저 읽도록 썼습니다. [무엇을 하지 않았는가](#무엇을-하지-않았는가)가
[무엇을 했는가](#무엇을-했는가) 바로 뒤에 오고, 판정 기준은 코드를 실행하기 전에
[`preregistration.md`](preregistration.md)에 등록했습니다. 양성 대조군이 통과하지
못한 지표(ipTM, native 0.12)는 측정 실패로 보고하였고, 그 축에 대해서는
아무것도 주장하지 않습니다.

이렇게 쓰는 이유는 저자가 계산 결과를 받는 쪽에 있어 봤기 때문입니다.
석사 과정에서 클로닝·단백질 정제·LC/MS를 직접 수행했고, iGEM에서는 드라이랩의
후보 선별 결과를 웻랩 실험 우선순위로 넘기는 역할을 맡았습니다. 실험으로 넘어가는
순간 중요해지는 것은 순위 자체보다 그 순위가 무엇을 보장하지 않는가였습니다.
in silico self-consistency는 발현성이나 결합력의 대리 지표가 아니며,
이 레포는 그 경계를 지표마다 명시합니다.

---

## 무엇을 했는가

1. RCSB Search API로 나노바디 복합체 후보를 조회하고, 사슬 구성으로 2차 선별해 타깃을 확정했습니다.
   해상도 ≤ 2.5 Å · 총 ≤ 300잔기 조건을 만족한 3건 중, 항원이 펩타이드가 아닌 단백질인 것은 8YVJ뿐이었습니다
   (나머지 2건은 14 aa Tau PHF6 펩타이드 복합체). → `data/chain_composition.csv`
2. PDBFixer로 전처리하고, 재설계 영역을 항원과 4.5 Å 이내 접촉하는 잔기 ∪ CDR3 (34/129자리)로 정의했습니다.
   → `work/01_clean/designable.json`, 정의 변경 사유는 [`work/01_clean/README_definition_note.md`](work/01_clean/README_definition_note.md)
3. ProteinMPNN으로 2모드 × 3온도 × 8서열 = 48 설계 서열을 생성했습니다.
   - **M1** — VHH 129자리 **전부** 재설계. 프레임워크까지 바뀝니다.
   - **M2** — 2에서 정의한 **34자리만** 재설계. 나머지 95자리(프레임워크)는 native 그대로.
   - 두 모드의 차이가 곧 "프레임워크를 건드렸는가"이므로, 프레임워크에서 재는
     지표(germline 동일성 등)는 M2 에서 변하지 않아야 합니다. 내장 대조군입니다.
   - temperature 0.1 / 0.2 / 0.3 — ProteinMPNN 샘플링 온도. 높을수록 다양성↑ 보수성↓
4. 대조군 17건: 조성 보존 셔플 8, 완전 무작위 치환 8 (모두 재설계 영역 한정), native 1(양성 대조군)
5. 2단계로 재예측했습니다.
   - S1: ESMFold로 VHH 단량체 65건 전부
   - S2: ColabFold(AF2-multimer v3)로 복합체 13건 (S1 pLDDT 상위 설계 6 + 대조군 6 + native 1)
6. scRMSD · TM-score · pLDDT(전체/재설계 영역) · ipTM · seq_recovery를 산출했습니다.

---

## 무엇을 하지 않았는가

다음은 본 산출물로 입증되지 않습니다.

- 설계 서열이 실제로 발현·폴딩된다는 것 (실험 검증 없음)
- 설계 서열이 항원에 결합한다는 것 (결합 친화도 미측정)
- 복합체 계면을 재현한다는 것 — ipTM 측정에 실패했습니다 (결과 6).
  델타 A(결과 7)는 복합체를 예측하지 않고 native 결합 양식을 전제한 뒤
  서열이 그 기하에 맞는지만 봅니다. 결합 양식 자체는 여전히 가정입니다.
- 통계적 유의성 (N이 작아 기술통계 수준의 비교만 수행)

확실히 주장할 수 있는 사실: 주어진 backbone에 대해 inverse folding으로 생성한 서열이,
독립적인 구조예측기로 되돌렸을 때 원본 backbone을 재현하며, 그 재현도가 음성 대조군보다
명확히 높다.

---

## 사전 등록된 기준

판정 기준은 [`protein_design_sc_protocol.md`](protein_design_sc_protocol.md)(2026-10-22) §0.3에 코드 실행 전부터 적혀 있었고,
결과를 본 뒤 완화하거나 변경하지 않았습니다. 다만 이를 담은 [`preregistration.md`](preregistration.md) 파일은
분석을 마친 뒤에 작성되었으므로, 선후를 증명할 커밋 기록은 없습니다.
그 사실과 "데이터를 본 뒤에 내린 결정" 목록을 [`preregistration.md`](preregistration.md)에 전부 적었습니다.

```
성공 판정 (설계 1건 단위)
  scRMSD (재예측 구조 vs 원본 backbone, Cα) < 2.0 Å
  재예측 pLDDT 평균 > 80
  (복합체 수행 시) ipTM > 0.5

H1: 설계 서열의 scRMSD 중앙값 < 셔플 대조군의 scRMSD 중앙값
H0: 차이 없음
```

기준은 사후에 변경하지 않았습니다. 아래 통과 집계는 위 기준을 그대로 적용한 결과입니다.

### 임계값의 출처

| 값 | 쓰이는 곳 | 근거 |
|---|---|---|
| **4.5 Å** | 재설계 영역 정의 (항원과 접촉하는 자리) | 중원자 vdW 접촉 3.4 Å(C···C 반지름 합)과 수소결합 2.8–3.2 Å을 모두 덮으면서 좌표 오차를 흡수하는 거리. 계면 분석에서 통용되는 4–5 Å의 중간 |
| **2.0 Å** | scRMSD 성공 판정 | 구조 비교에서 "같은 접힘"의 관례적 경계 |
| **80** | pLDDT 성공 판정 | AlphaFold 신뢰도 구간의 통상 기준 (70 이상 보통, 90 이상 매우 높음) |
| **0.5** | ipTM 성공 판정 | AF2-multimer 복합체 예측을 신뢰하는 통상 하한 |

**넷 모두 관례이지 유도된 값이 아닙니다.** 사전 등록이 보장하는 것은
"결과를 보고 조정하지 않았다"이지, 그 값이 옳다는 뜻이 아닙니다. 그리고
이 저장소는 네 값 중 어느 것에 대해서도 민감도 스윕을 하지 않았습니다 —
임계값을 바꾸면 결론이 달라지는지는 **확인되지 않았습니다.**

---

## 양성 대조군이 통과하는 측정기만 씁니다

이 저장소에는 축을 하나 통째로 버린 자리가 있습니다. 그 판단의 근거를
적어 둡니다.

### ipTM 0.12를 어떻게 읽었는가

**ipTM이 재는 것.** AF2-multimer가 **자기 예측의 사슬 간 배치 정확도를
스스로 추정한 값**입니다(0–1). 통상 0.5 미만이면 복합체 예측을 신뢰하지 않고,
0.2 미만은 사실상 "예측 없음"입니다. 0.12는 모델이 자기가 내놓은 복합체를
믿지 않는다고 말하고 있는 상태입니다.

**왜 이것이 설계의 문제가 아닌가.** 그 입력은 native 서열이었습니다. 그리고
**8YVJ는 1.65 Å 결정 구조입니다.** 존재가 증명된 복합체의 진짜 서열을 넣었는데
모델이 0.12를 냈습니다. 즉 실패한 것은 설계가 아니라 **측정기**입니다.
알려진 양성에서 작동하지 않는 도구로 미지의 대상을 판정할 수 없습니다.

**왜 이것이 변명이 아닌가.** 양성 대조군과 임계값 0.5를 **둘 다 실행 전에
등록했습니다**(§0.3). 결과를 본 뒤에 썼다면 축을 버리는 것은 반증 불가능한
조작입니다. 이 축을 버린 게 결과가 나빠서가 아니라는 근거는, **버릴 조건을
먼저 써 뒀다는 것** 하나뿐입니다.

**원인 — 셋을 후보로 두고 확정하지 않았습니다.**

| 후보 | 근거 | 확인 방법 |
|---|---|---|
| 축소 설정 | 모델 1개·recycle 3회·seed 1개로 실행 | 모델 5개·recycle 증가·seed 다수로 재측정. 가장 싸고 먼저 할 일 |
| VHH–항원 복합체의 난이도 | 단일 도메인 결합제는 계면이 작고 얕아 AF2-multimer가 약한 영역으로 보고됨 | 알려진 VHH–항원 복합체 패널로 ipTM 벤치마크 |
| 항원의 반복 구조 | CROPs는 β-solenoid 반복이라 반복 단위를 따라 거의 동등한 배치가 여럿 생김 (레지스터 모호성) | 비반복 항원에서 같은 측정 |

**무엇을 했는가.** 그 축은 측정 실패로 보고하고 아무 주장도 하지 않았습니다.
값 자체는 숨기지 않고 라벨을 붙여 보고합니다 — 숨기면 나중에 발견됐을 때 더
나쁘고, 라벨이 있으면 독자가 판단할 수 있습니다. 그리고 직교하는 물리 기반
경로(PyRosetta InterfaceAnalyzer)로 계면 질문의 일부를 복구했으며, 그 경로의
판정 기준도 실행 전에 등록했습니다.

**핵심은 그 경로에서 양성 대조군이 통과한다는 것입니다.** native가
`dG_separated` −49.6 REU로 전체 1위입니다. 두 지표를 가른 것은 성능이 아니라
양성 대조군의 통과 여부입니다 — "AF2가 틀렸고 Rosetta가 맞다"가 아니라,
**양성 대조군이 통과하는 측정기만 썼다**가 이 저장소의 규칙입니다.

**주장하지 않는 것.** 양성 대조군은 **n = 1**입니다. ipTM이 이 계열 전체에서
안 되는 것인지 이 복합체에서만 안 되는 것인지 갈라내지 못했습니다. 제대로
하려면 알려진 VHH–항원 복합체 몇 건으로 작은 패널을 만들어야 하고, 하지
않았습니다([한계 2](RESULTS_ANALYSIS.md#한계)).

---

## 방법 (버전 고정)

| 항목 | 값 |
|---|---|
| 실행 환경 | Google Colab, Tesla T4 (15,360 MiB), Linux 6.6.122, Python 3.13.16 |
| 실행 시각 | 2026-10-26 05:52 UTC |
| seed | 42 (전 단계 고정) |
| ProteinMPNN | `dauparas/ProteinMPNN` (MIT License), `vanilla_model_weights/v_48_020.pt` |
| ESMFold | `facebook/esmfold_v1` (HuggingFace transformers), 언어모델 fp16 / 폴딩 트렁크 fp32 |
| ColabFold | `alphafold2_multimer_v3`, `--num-recycle 3 --num-models 1 --random-seed 42` |
| 전처리 | PDBFixer 1.x + OpenMM 8.6.1 (측쇄 보완, 말단 결측은 보완하지 않음) |
| 구조 비교 | Biopython 1.88 Cα 중첩 (US-align 미사용 — 아래 한계 참조) |
| 기타 | numpy 2.1.3, pandas 2.2.3, matplotlib 3.10.0, torch 2.11.0+cu130 |
| 계면 점수 (탐색적) | PyRosetta 2026.39 `python310.ubuntu`, ref2015, WSL2 Ubuntu 22.04 / Python 3.10.12 |
| 구조 렌더링 | pymol-open-source 3.2.0a0, 헤드리스(`pymol -cq`), 같은 WSL2 환경 |

셀 `[45]`·`[46]`과 `scripts/06_render.py`는 네이티브 Windows에서 돌지 않습니다.
PyRosetta는 Linux 휠만 제공하고, PyMOL은 PyPI Windows 휠이 의존 DLL을 번들하지
않아 import에서 실패합니다. 해당 단계는 WSL2에서 실행했습니다.

환경 파일은 단계별로 나누어 두었습니다. `requirements.txt`가 지표 산출과
`scripts/`, `requirements-colab.txt`가 GPU 단계, `requirements-structure.txt`가
PyMOL·PyRosetta 단계, `requirements-dev.txt`가 테스트입니다.

seed·버전·플랫폼의 기록은 두 곳에 있고, 가리키는 실행이 다릅니다.
`work/04_metrics/metrics.csv`의 `run_utc`·`python`·`platform`·`tool_version`
컬럼은 행마다 그 값을 낸 실행을 가리키며, 위 표의 Colab 실행과 일치합니다.
`work/04_metrics/provenance.json`은 그 디렉터리에 마지막으로 쓴 실행 하나만
남기므로, 11월 2일 WSL2에서 Rosetta·PyMOL 델타를 돌린 실행으로 덮여 있습니다.
거기 적힌 Python 3.10.12와 numpy 2.2.6은 그 실행의 값이고 Colab 본 실행의
값이 아닙니다. 행 단위로 남는 CSV 컬럼이 기준입니다.

---

## 결과 요약

각 항목의 표와 근거는 [`RESULTS_ANALYSIS.md`](RESULTS_ANALYSIS.md)에 있습니다.

| stage | design | shuffle | random | native |
|---|---|---|---|---|
| S1 — ESMFold 단량체 (n=52) | 1.20 Å | 3.01 Å | 3.90 Å | **1.80 Å** |
| S2 — AF2-multimer 복합체 (n=13) | 1.55 Å | 3.20 Å | 4.81 Å | 1.69 Å |

scRMSD 중앙값입니다. 두 예측기는 입력도 모델도 다르므로 한 축에서
비교하지 않습니다.

S1 행의 n=52는 ESMFold로 접은 65건 중 복합체 단계(S2)로 올라간 13건을 뺀
수입니다. 그 13건은 **모든 군에서 pLDDT 상위**로 골랐으므로(한계 5), S1 집계는
각 군의 상위 일부가 빠진 값입니다. 구조 65건이 모두 커밋되어 있어 전수로 다시
재면 설계 **1.03 Å**(n=48), 셔플 **2.93 Å**(n=8), 무작위 **4.25 Å**(n=8)입니다.
결론은 바뀌지 않고 군 간 분리는 오히려 커집니다. 아래 표와 본문의 1차 수치는
사전 등록 당시의 집계 단위를 유지하기 위해 S1 52건 기준을 그대로 둡니다.

![Fig 1 — 그룹별 scRMSD 분포](figures/fig1_scrmsd.png)

**(1) H1 지지.** 조성을 보존한 셔플 대조군이 3 Å 이상이라는 점이
핵심입니다. 설계가 1.20 Å을 받은 것은 아미노산 조성이 그럴듯해서가
아니라 위치별로 어떤 잔기를 고르느냐에서 나온 결과입니다.
[상세](RESULTS_ANALYSIS.md#1-h1-지지--두-예측기-모두)

**(2) 온도의 효과는 scRMSD에서만 보입니다.** 0.1에서 0.3으로 올리면
scRMSD가 0.90 → 1.10 → 1.36 Å으로 단조 증가하는데, seq_recovery와
pLDDT는 평평합니다. seq_recovery를 품질 지표로 쓰면 안 되는 이유를 본
데이터가 보여줍니다.
[상세](RESULTS_ANALYSIS.md#2-샘플링-온도의-효과는-scrmsd에서만-보인다)

**(3) pLDDT는 재설계 영역에서 재야 합니다.** 전체 평균으로는 설계 90 대
대조군 79로 10점 차이지만, 재설계 34자리만 보면 85 대 56으로 26점
차이입니다. 129잔기 중 95잔기를 건드리지 않아 평균이 희석됩니다.
[상세](RESULTS_ANALYSIS.md#3-plddt는-재설계-영역에서-재야-판별력이-있다)

**(4) M1과 M2는 구조에서 차이가 없습니다.** 전체 재설계(1.19 Å)와 재설계
영역 한정(1.21 Å)이 같습니다. 자유도가 4배인 M1이 나빠지지 않았다는 것은
프레임워크 재현은 쉽고 잔여 오차가 재설계 루프에 몰린다는 뜻입니다.
[상세](RESULTS_ANALYSIS.md#4-m1전체-재설계과-m2재설계-영역-한정는-구조에서-차이가-없다)

**(5) 이황화결합 보존.** 재설계 영역의 Cys110을 설계 48건이 전부
보존했습니다. 셔플 12.5%, 무작위 0%.
[상세](RESULTS_ANALYSIS.md#5-이황화결합-보존--설계-100-셔플-125-무작위-0)

**(6) ipTM 측정 실패 — 음성 결과.** 양성 대조군인 native의 ipTM이
0.12입니다. 실제로 결정화된 복합체인데 사전 등록 임계값 0.5의 1/4
수준입니다. 양성 대조군이 통과하지 못하는 지표로는 설계를 평가할 수
없으므로, 계면 재현에 대해서는 아무 주장도 하지 않습니다.
[상세](RESULTS_ANALYSIS.md#6-iptm-측정-실패--음성-결과)

**(7) 계면 점수 — Rosetta 교차검증(탐색적).** (6)의 공백을 오차의
원천이 다른 경로로 일부 메웠습니다. 설계 42/42가 dG < 0, 셔플 0/5,
native가 전체 1위(−49.6 REU)입니다. 독립적인 검증이라고 쓰지 않는
이유는 Rosetta가 AF2로부터는 독립이지만 ProteinMPNN으로부터는 독립이
아니기 때문입니다.
[상세](RESULTS_ANALYSIS.md#7-계면-점수--rosetta-교차검증-탐색적)

**(8) 설계가 복원하지 못한 축.** 계면에 묻혔는데 수소결합 짝을 찾지
못한 극성 원자가 native 5.0, 설계 12.5~14.5로 약 3배이고, 이 값이
셔플·무작위(13.0~15.5)와 겹칩니다. dG와 수소결합 수에서는 설계가
대조군과 완전히 갈렸으므로 축의 성격 차이로 읽었습니다. 이것이 본
산출물에서 기존 문헌의 재현이 아닌 유일한 관찰이고, 단일 타깃·고정
백본·통계 검정 없음이라는 조건 아래에서만 성립합니다.
[상세](RESULTS_ANALYSIS.md#8-설계가-복원하지-못한-축--매몰-미충족-극성-원자)

**(9) 자기일관성의 바닥 — 정답 서열이 설계 48건 중 47위입니다.** native 서열을
설계와 똑같은 ESMFold 파이프라인으로 되돌리면 1.80 Å이고, 설계 46/48건이 이보다
좋습니다. 대조군 16건은 하나도 이보다 좋지 않습니다. 지표가 신호와 잡음은 제대로
가르지만 척도의 위쪽이 고정되어 있지 않다는 뜻입니다. 원인 후보 셋(apo–holo 차이 /
예측기 친화성 / 이 타깃에서의 ESMFold 오차 바닥)과 그것을 구별할 실험을 함께
적었습니다. 이 결과는 H1을 뒤집지 않고 "원본 backbone을 재현한다"는 서술의 강도를
조정합니다.
[상세](RESULTS_ANALYSIS.md#9-자기일관성의-바닥--native-서열이-설계-48건-중-47위입니다)

**(10) humanness — 재설계가 서열을 사람 쪽에서 멀어지게 합니다.** 인간 IGHV
germline 241개와 대조한 결과, M1(전체 129자리 재설계)의 프레임워크 동일성이
native 71.2% → **51.2%로 20포인트** 떨어집니다. M2(34자리 한정)는 **±0.0pt**로
변화가 없고, 이 0.0이 측정의 자기검정입니다. **결과 4는 두 모드가 구조에서
같다고 보고했는데, 이 축에서는 갈립니다.** M1은 VHH hallmark tetrad(IMGT
42/49/50/52)의 E49·G52도 바꿨습니다 — 단일 도메인 용해도를 지탱하는 자리입니다.
[상세](RESULTS_ANALYSIS.md#10-humanness--재설계는-서열을-사람-쪽에서-멀어지게-합니다-사후-2026-12-16)

**(11) developability — 설계는 깨끗합니다.** N-결합 당화 sequon 0건, 고위험
탈아미드화(NG) 0건, Asp 이성질화는 native 3 → 설계 1로 감소, 홀수 Cys는 무작위
대조군 2건뿐입니다. humanness와 달리 이 축에서는 설계가 native와 다르지 않습니다.
[상세](RESULTS_ANALYSIS.md#11-developability-라이어빌리티--설계는-깨끗합니다-사후-2026-12-16)

![Fig 3 — native vs 설계 중첩](figures/fig3_superposition.png)

회색이 native 사슬 A, 파랑이 설계 `M2_T0.3_s2`(scRMSD 1.21 Å, 중앙값에
해당하는 설계)입니다. 주황과 연분홍이 각각의 CDR3, 노란 막대가 Cys110.
β-샌드위치 프레임워크는 거의 겹치고 CDR3에서 벌어집니다.

사전 등록 기준 통과 집계는
[여기](RESULTS_ANALYSIS.md#사전-등록-기준-통과-집계)에 있습니다. S1은
52건 중 40건, S2는 13건 중 4건이 통과했고, ipTM까지 전부 적용하면 설계
6건 중 1건입니다. S2의 native(양성 대조군)는 불통과입니다.

---

## 한계

전부 열여덟 개이고 [`RESULTS_ANALYSIS.md`](RESULTS_ANALYSIS.md#한계)에
적어 두었습니다. 위 숫자를 읽기 전에 알아야 하는 것은 이 일곱입니다.

1. 실험 검증이 없습니다. in silico self-consistency는 발현성이나
   결합력의 대리 지표가 아닙니다.
2. ipTM 측정에 실패해 계면 재현은 평가하지 못했습니다. 결과 7의
   Rosetta 점수는 복합체를 예측하는 방법이 아니고 native 결합 양식을
   전제한 고정 백본 평가이므로, 이 공백을 부분적으로만 메웁니다.
3. n이 작습니다. S1은 조건당 14건, S2는 조건당 1–3건이고 통계 검정은
   하지 않았습니다.
4. S2 13건은 ESMFold pLDDT 상위로 골랐으므로 설계 분포의 대표 표본이
   아니라 최선의 설계들입니다.
5. 단일 타깃입니다. 일반화를 주장할 수 없습니다.
6. 설계의 pLDDT가 native보다 높은 것을 "설계가 원본보다 낫다"로 읽어서는
   안 됩니다. pLDDT는 정확도가 아니라 예측기의 자신감이고,
   random_s3(pLDDT 85.4, scRMSD 5.50 Å)가 반례입니다.
7. 같은 주의가 주 지표에도 적용됩니다. 정답 서열의 scRMSD가 1.80 Å이고 설계
   46/48이 이를 상회하므로(결과 9), 척도의 위쪽이 고정되어 있지 않습니다.
   설계값이 작을수록 좋다는 해석의 상한이 정해지지 않습니다.

재설계 영역 정의를 원문 프로토콜에서 바꾼 것, US-align 대신 Biopython을
쓴 것, 델타 A가 사후 추가된 탐색적 단계라는 것은 그쪽 문서에 적었습니다.

---

## 다음 단계

지금 자원으로 할 수 있는 것과 GPU가 있어야 하는 것을 나눠
[`RESULTS_ANALYSIS.md`](RESULTS_ANALYSIS.md#다음-단계)에 정리했습니다.
번호는 한계 목록의 번호입니다.

우선순위는 ipTM 실패의 원인 분리입니다. 축소 설정(모델 1개·recycle 3·
단일 seed) 때문인지, 항체–항원 계면에서의 AF2-multimer 한계 때문인지,
항원의 β-solenoid 반복 구조 때문인지가 갈리지 않은 상태입니다. 이것을
가르지 못하면 계면 축 전체가 비어 있습니다.

그다음이 예측기 다중화와 타깃 확대입니다. 결과 8의 관찰이 다른 타깃에서도
재현되는지는 지금 데이터로 알 수 없습니다.

---

## 재현 방법

```bash
git clone <this-repo> && cd vhh-mpnn-selfconsistency
# Colab에서 protein_design_sc.ipynb 를 열고 런타임을 T4 GPU로 설정
# 셀 01 → 50 을 순서대로 실행 (10·11은 타깃 선정 기록용, 생략 가능)
```

GPU가 없어도 표 1a의 scRMSD는 전부 다시 계산할 수 있습니다. 재예측 구조와
원본 구조가 저장소에 들어 있고, 지표 산출은 CPU만 씁니다.

```bash
pip install -r requirements-dev.txt
pytest
python scripts/sc_metrics.py --verify work/04_metrics/metrics.csv
```

`--verify`는 S1 전체를 다시 계산해 `metrics.csv`에 기록된 scRMSD와 대조하고,
0.01 Å을 넘는 차이가 하나라도 있으면 실패로 끝납니다. GitHub Actions가
push마다 같은 두 명령을 Python 3.10과 3.12에서 돌립니다
([`.github/workflows/tests.yml`](.github/workflows/tests.yml)).

중첩 계산 자체는 [`scripts/sc_metrics.py`](scripts/sc_metrics.py)에 모아 두었고
[`tests/test_sc_metrics.py`](tests/test_sc_metrics.py)가 검증합니다. 회전·평행이동
불변성과 거울상 거부는 셀 `[40]`이 쓴 `Bio.PDB.Superimposer`와 교차 확인합니다.
셀 `[40]`은 두 사슬의 Cα 개수가 다를 때 짧은 쪽에 맞춰 잘랐는데, 모듈 쪽은
에러를 냅니다. 설계 사슬 A(129잔기) 대신 항원 사슬 B(118잔기)를 집으면
전자는 118잔기만 비교한 숫자를 조용히 돌려주기 때문입니다.

노트북은 자신이 있는 폴더를 저장소 루트로 인식하므로(`LOCAL_ROOT = cwd`),
clone 위치에 관계없이 그대로 동작합니다.

### 노트북 두 개의 역할이 다릅니다

[`protein_design_sc.ipynb`](protein_design_sc.ipynb)는 **돌릴 템플릿**입니다.
출력과 실행 번호를 비워 두었습니다. 받은 사람이 "이게 그때 나온 값인가"를
묻지 않아도 되게 하려는 것입니다.

[`protein_design_sc_executed.ipynb`](protein_design_sc_executed.ipynb)는
**출력 보존본**입니다. Colab 세션에서 단계를 나눠 재실행하며 만든 기록이라
셀 실행 번호가 선형이 아니고, 셀 순서대로 한 번에 돌린 결과가 아닙니다.
GPU 단계를 다시 돌릴 방법이 없어 그대로 두었습니다. 셀 헤더에 적힌
`scripts/*.py` 경로도 당시 계획대로 남아 있는데, 그 파일들은 만들어지지
않았습니다(템플릿 쪽은 정리했습니다).

같은 이유로 이 보존본에는 당시 실행 환경의 로컬 경로(`LOCAL_ROOT`)가 그대로
남아 있습니다. 기록이므로 고치지 않습니다. 돌릴 때 쓰는 템플릿 쪽에서는
일반화했으므로, 재현에 쓰는 경로는 환경에 맞게 바꾸시면 됩니다.

그래서 **선형 재현의 근거는 노트북이 아니라 CI입니다.** 위의 `pytest` 와
`--verify` 두 명령이 push마다 깨끗한 러너에서 돌고, 표 1a의 scRMSD를
전부 다시 계산해 기록된 값과 대조합니다. 노트북이 해 줄 수 없는 증명을
그쪽이 합니다.

[`tests/test_notebook_hygiene.py`](tests/test_notebook_hygiene.py)가 위
두 문단의 약속을 검사합니다. 템플릿에 실행 흔적이 남지 않았는지, 실행본에는
반대로 출력이 남아 있는지, 셀 헤더가 없는 파일을 가리키지 않는지, 그리고
바로 위 `셀 01 → 50` 이라는 안내가 실제 셀 라벨과 맞는지.

노트북은 Colab과 로컬 Windows 양쪽에서 동작합니다. 로컬 환경 구축과 단계별 실행 환경은
[`COLAB_RUNBOOK.md`](COLAB_RUNBOOK.md) 참조. GPU 없이 로컬에서 돌릴 경우 ProteinMPNN(CPU, 8서열/27초)까지만
가능하며, 재예측 단계는 GPU가 필요합니다.

---

## 산출물

```
protein_design_sc.ipynb         실행용 템플릿 (Colab / 로컬 공용, 출력·실행번호 없음)
protein_design_sc_executed.ipynb  출력 보존본 — 단계별 재실행 기록 (선형 실행본 아님)
protein_design_sc_protocol.md   사전 작성한 기획·프로토콜 문서 (2026-10-22)
data/
  target_candidates.csv       RCSB 조회 결과
  chain_composition.csv       사슬 구성 2차 선별 — 타깃 선정 근거
work/01_clean/
  8YVJ_clean.pdb              전처리 구조
  designable.json             재설계 영역 정의 + 변경 사유
  README_definition_note.md   정의 변경 상세
work/02_mpnn/
  all_sequences.csv           65 서열 (설계 48 + 대조군 16 + native 1)
  all_monomer.fasta / all_complex.fasta / selected.fasta
work/03_refold/
  S1_esmfold/                 ESMFold 구조 65건
  S2_colabfold/               AF2-multimer 구조 13건 + MSA/PAE/점수
work/04_metrics/
  screening.csv               S1 pLDDT
  metrics.csv                 전 지표 + provenance
  cys_retention.csv           이황화결합 보존율
  table1.md                   표 1a / 1b
  provenance.json             seed·버전·플랫폼
work/05_rosetta/                (탐색적 — 사전 등록 §0.4)
  rosetta_interface.csv       설계별 계면 점수 중앙값 + provenance
  rosetta_interface_raw.csv   반복별 원시값 (산포 확인용)
  README_rosetta_note.md      가정·한계·라이선스 고지
figures/
  fig1_scrmsd.png  fig2_scrmsd_vs_plddt.png
  fig3_superposition.png  fig4_interface_contacts.png  fig5_cdr3_ensemble.png
  fig6_rosetta_interface.png
  scripts/*.pml               그림을 만든 PyMOL 스크립트 (생성물이자 검증 대상)
  README.md                   그림별 선택 근거
work/06_developability/
  humanness.csv               germline 동일성·IMGT 영역·hallmark·FR4 (결과 10)
  liabilities.csv             화학적 라이어빌리티·전하·pI (결과 11)
  deviation_profile.csv       잔기별 편차의 IMGT 영역 분해 (결과 9)
scripts/
  06_render.py                .pml 생성 + 헤드리스 렌더링
  sc_metrics.py               scRMSD·TM-score 참조 구현 + 표 1a 재계산 CLI
  humanness.py                인간 IGHV germline 241개 대조 + IMGT 번호 전이
  developability.py           라이어빌리티 모티프 스캔 + 전하·pI
  deviation_profile.py        apo-holo 대 예측기 선호 판별 (GPU 불필요)
tests/
  test_sc_metrics.py          기하·짝짓기·표 1a 대조
  test_notebook_hygiene.py    노트북이 인용한 경로·실행 흔적·README 셀 범위
requirements.txt                지표 산출·scripts (핀 고정)
requirements-colab.txt          GPU 단계
requirements-structure.txt      PyMOL·PyRosetta (Linux 전용)
requirements-dev.txt            테스트
.github/workflows/tests.yml     push마다 pytest + 표 1a 재계산
```

상세 분석과 해석은 [`RESULTS_ANALYSIS.md`](RESULTS_ANALYSIS.md) 참조.

---

## 참고문헌

한계 2번의 근거입니다. 한계 2의 전문은 [`RESULTS_ANALYSIS.md`](RESULTS_ANALYSIS.md#한계).

- Yin R, Pierce BG (2024) Evaluation of AlphaFold antibody–antigen modeling with implications
  for improving predictive accuracy. *Protein Science* 33(1):e4865.
  [doi:10.1002/pro.4865](https://doi.org/10.1002/pro.4865)
- Yin R, Feng BY, Varshney A, Pierce BG (2022) Benchmarking AlphaFold for protein complex
  modeling reveals accuracy determinants. *Protein Science* 31(8):e4379.
  [doi:10.1002/pro.4379](https://doi.org/10.1002/pro.4379)

---

## 라이선스 고지

ProteinMPNN은 MIT License (Copyright (c) 2022 Justas Dauparas) 하에 사용했습니다.
