# VHH inverse-folding self-consistency benchmark

**한국어** | [English](README.en.md)

ProteinMPNN으로 재설계한 나노바디 서열이, 독립적인 구조 예측기로 되돌렸을 때
원본 backbone을 재현하는가(self-consistency)를 음성·양성 대조군과 함께 측정한 벤치마크 실습.

타깃: PDB 8YVJ — H5.2 나노바디(VHH, 129 aa) / *C. difficile* toxin A CROPs 단편(118 aa), X-ray 1.65 Å

---

## 한눈에 보기

| 단계 | 도구 | 핵심 결과 | 주요 한계 |
|---|---|---|---|
| **타깃 선정** | RCSB Search API | 8YVJ — VHH 129 aa / 항원 118 aa, X-ray 1.65 Å. 후보 3건 중 항원이 펩타이드가 아닌 유일한 건 | 단일 타깃 (한계 6) |
| **전처리 · 영역 정의** | PDBFixer, OpenMM, Biopython | 재설계 영역 **34/129자리** = 인터페이스(4.5 Å) ∪ CDR3 | ANARCI 미사용 → 정통 CDR 정의 아님 (한계 7) |
| **서열 설계** | **ProteinMPNN** | 설계 48건 (2모드 × 3온도 × 8) + 대조군 17건 | — |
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
   - M1: VHH 전체 129자리 재설계 / M2: 위 34자리만 재설계(프레임워크 고정)
   - temperature 0.1 / 0.2 / 0.3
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
| S1 — ESMFold 단량체 (n=52) | 1.20 Å | 3.01 Å | 3.90 Å | — |
| S2 — AF2-multimer 복합체 (n=13) | 1.55 Å | 3.20 Å | 4.81 Å | 1.69 Å |

scRMSD 중앙값입니다. 두 예측기는 입력도 모델도 다르므로 한 축에서
비교하지 않습니다.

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

**(4) M1과 M2는 차이가 없습니다.** 전체 재설계(1.19 Å)와 CDR 한정
(1.21 Å)이 같습니다. 자유도가 4배인 M1이 나빠지지 않았다는 것은
프레임워크 재현은 쉽고 잔여 오차가 재설계 루프에 몰린다는 뜻입니다.
[상세](RESULTS_ANALYSIS.md#4-m1전체-재설계과-m2cdr-한정는-차이가-없다)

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

전부 열세 개이고 [`RESULTS_ANALYSIS.md`](RESULTS_ANALYSIS.md#한계)에
적어 두었습니다. 위 숫자를 읽기 전에 알아야 하는 것은 이 여섯입니다.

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
scripts/
  06_render.py                .pml 생성 + 헤드리스 렌더링
  sc_metrics.py               scRMSD·TM-score 참조 구현 + 표 1a 재계산 CLI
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
