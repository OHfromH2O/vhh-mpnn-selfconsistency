"""scripts/sc_metrics.py — scRMSD·TM-score 계산의 검증.

표 1a의 숫자가 전부 이 계산에서 나오므로, 여기가 틀리면 결과 절 전체가
틀립니다. 그래서 세 층으로 봅니다.

1. 기하가 맞는가       회전·평행이동 불변, 거울상 거부, 알려진 값
2. 짝짓기가 안전한가   사슬을 잘못 주면 조용히 잘리지 않고 에러가 나는가
3. 표와 맞는가         metrics.csv의 S1 행을 다시 계산해 대조 (느린 테스트)

3번은 저장소에 예측 구조가 들어 있어서 가능합니다. GPU는 필요 없습니다.
"""
import json
import math
from pathlib import Path

import numpy as np
import pytest

import sc_metrics as sm

ROOT = Path(__file__).resolve().parent.parent
RNG = np.random.default_rng(42)


def random_coords(n=60, spread=20.0):
    return RNG.uniform(-spread, spread, size=(n, 3))


def random_rotation():
    """Haar 분포에서 뽑은 정규직교 회전 행렬 (det = +1)."""
    q, _ = np.linalg.qr(RNG.normal(size=(3, 3)))
    if np.linalg.det(q) < 0:
        q[:, 0] *= -1
    return q


# --------------------------------------------------------------------
# 1. d0 와 TM-score
# --------------------------------------------------------------------
def test_d0_short_chains_are_clamped():
    """L <= 21 에서는 공식이 쓸 수 없어 0.5로 고정합니다."""
    for length in (1, 10, 21):
        assert sm.d0(length) == 0.5
    assert sm.d0(22) != 0.5


def test_d0_is_continuous_and_increasing():
    """길이가 늘면 d0도 늘어야 합니다. 22에서 음수나 허수로 가지 않아야 합니다."""
    vals = [sm.d0(n) for n in range(22, 400)]
    assert all(v > 0 for v in vals)
    assert all(b > a for a, b in zip(vals, vals[1:]))


@pytest.mark.parametrize("length, expected", [(50, 2.2561), (100, 3.6521),
                                              (129, 4.2125), (200, 5.2655)])
def test_d0_known_values(length, expected):
    """Zhang & Skolnick 공식의 회귀 고정값. 상수를 건드리면 여기서 걸립니다."""
    assert sm.d0(length) == pytest.approx(expected, abs=1e-3)


def test_tm_score_is_one_for_identical_structures():
    assert sm.tm_score(np.zeros(100)) == pytest.approx(1.0)


def test_tm_score_is_half_at_d0():
    """모든 잔기가 정확히 d0만큼 떨어지면 TM-score는 0.5입니다.

    1/(1+(d/d0)^2) 에 d = d0 를 넣으면 1/2 입니다. d0의 의미가
    "이 거리에서 반점"이라는 것을 확인하는 테스트입니다.
    """
    length = 129
    assert sm.tm_score(np.full(length, sm.d0(length))) == pytest.approx(0.5)


def test_tm_score_stays_in_unit_interval():
    for length in (30, 129, 400):
        d = RNG.uniform(0, 30, size=length)
        assert 0.0 < sm.tm_score(d) <= 1.0


def test_tm_score_decreases_as_structures_diverge():
    length = 129
    scores = [sm.tm_score(np.full(length, x)) for x in (0.5, 1.0, 2.0, 5.0)]
    assert all(b < a for a, b in zip(scores, scores[1:]))


def test_tm_score_rejects_empty_input():
    with pytest.raises(ValueError):
        sm.tm_score([])


# --------------------------------------------------------------------
# 2. Kabsch 중첩
# --------------------------------------------------------------------
def test_kabsch_is_zero_for_the_same_structure():
    p = random_coords()
    rmsd, _ = sm.kabsch(p, p)
    assert rmsd == pytest.approx(0.0, abs=1e-9)


def test_kabsch_is_invariant_under_rotation_and_translation():
    """구조 비교에서 위치와 방향은 의미가 없어야 합니다.

    같은 구조를 임의로 돌리고 옮긴 뒤 RMSD를 재면 0이어야 합니다.
    이게 깨지면 scRMSD가 "모양 차이"가 아니라 "놓인 자리 차이"를
    재고 있는 것입니다.
    """
    p = random_coords()
    moved = (random_rotation() @ p.T).T + np.array([120.0, -8.0, 37.5])
    rmsd, _ = sm.kabsch(moved, p)
    assert rmsd == pytest.approx(0.0, abs=1e-6)


def test_kabsch_refuses_to_superpose_a_mirror_image():
    """거울상은 겹쳐지면 안 됩니다.

    SVD 결과의 부호를 교정하지 않으면 왼손 구조와 오른손 구조가
    RMSD 0으로 나옵니다. 단백질에서 그건 다른 분자입니다.
    """
    p = random_coords()
    mirrored = p * np.array([1.0, 1.0, -1.0])
    rmsd, _ = sm.kabsch(mirrored, p)
    assert rmsd > 1.0


def test_kabsch_returns_aligned_coordinates_consistent_with_rmsd():
    """반환한 좌표에서 직접 계산한 RMSD가 반환값과 같아야 합니다."""
    p, q = random_coords(), random_coords()
    rmsd, aligned = sm.kabsch(p, q)
    manual = math.sqrt(((aligned - q) ** 2).sum() / len(q))
    assert rmsd == pytest.approx(manual)


def test_kabsch_rmsd_grows_with_a_known_perturbation():
    """한 축으로 d만큼 흔들면 RMSD는 0과 d 사이에 들어와야 합니다."""
    p = random_coords(n=120)
    q = p.copy()
    q[:, 0] += RNG.normal(0, 1.0, size=len(q))
    rmsd, _ = sm.kabsch(p, q)
    assert 0.5 < rmsd < 1.5


def test_kabsch_rejects_mismatched_shapes():
    with pytest.raises(ValueError):
        sm.kabsch(random_coords(10), random_coords(11))


def test_kabsch_rejects_degenerate_input():
    with pytest.raises(ValueError):
        sm.kabsch(random_coords(2), random_coords(2))


def test_kabsch_matches_biopython_superimposer():
    """셀 [40]이 쓴 Bio.PDB.Superimposer와 같은 값을 내는지 교차 확인.

    모듈은 numpy로 다시 구현한 것이므로, 노트북이 실제로 쓴 구현과
    같은 숫자를 내야 이 모듈로 표 1a를 검증할 수 있습니다.
    """
    Bio = pytest.importorskip("Bio.PDB")
    from Bio.PDB.Atom import Atom
    from Bio.PDB.Superimposer import Superimposer

    def atoms(coords):
        return [Atom("CA", c, 0.0, 1.0, " ", "CA", i, "C")
                for i, c in enumerate(coords)]

    p, q = random_coords(80), random_coords(80)
    sup = Superimposer()
    sup.set_atoms(atoms(q), atoms(p))      # fixed=q, moving=p
    mine, _ = sm.kabsch(p, q)
    assert mine == pytest.approx(sup.rms, abs=1e-6)


# --------------------------------------------------------------------
# 3. 잔기 짝짓기 — 조용히 틀리는 걸 막는 부분
# --------------------------------------------------------------------
def test_pair_by_order_pairs_one_to_one_ignoring_numbering():
    """번호가 달라도 순서가 같으면 1:1로 짝지어야 합니다.

    예측 구조는 1부터 번호를 다시 매기고 원본은 PDB 고유 번호를 씁니다.
    번호로 맞추면 어긋나므로 순서로 맞춥니다.
    """
    pk, qk = sm.pair_by_order(range(1, 31), range(201, 231))
    assert pk == list(range(1, 31))
    assert qk == list(range(201, 231))


def test_pair_by_order_raises_when_chain_lengths_differ():
    """8YVJ의 실제 실패 모드입니다.

    설계 사슬 A는 129잔기, 항원 사슬 B는 118잔기입니다. 사슬을 잘못 주면
    셀 [40]의 옛 코드는 118잔기만 비교한 scRMSD를 조용히 돌려줬습니다.
    """
    with pytest.raises(sm.ChainLengthMismatch):
        sm.pair_by_order(range(129), range(118))


def test_pair_by_order_non_strict_reproduces_the_old_truncation():
    """옛 동작을 기록으로 남깁니다 — 왜 strict가 필요한지 보이기 위해."""
    pk, qk = sm.pair_by_order(range(129), range(118), strict=False)
    assert len(pk) == len(qk) == 118


def test_pair_by_order_rejects_too_few_pairs():
    with pytest.raises(ValueError):
        sm.pair_by_order(range(5), range(5))


# --------------------------------------------------------------------
# 4. pLDDT 스케일 판정
# --------------------------------------------------------------------
@pytest.mark.parametrize("values, factor", [
    ([0.91, 0.85, 0.42], 100.0),      # ESMFold, 0-1
    ([91.0, 85.0, 42.0], 1.0),        # ColabFold, 0-100
    ([1.0, 1.0, 1.0], 100.0),         # 전부 1.0 — 0-1 쪽
    ([1.49], 100.0),                  # 경계 바로 아래
    ([1.51], 1.0),                    # 경계 바로 위
    ([], 1.0),                        # 빈 입력에서 터지지 않아야
])
def test_plddt_scale_factor(values, factor):
    assert sm.plddt_scale_factor(values) == factor


# --------------------------------------------------------------------
# 5. 표 1a 와의 대조
# --------------------------------------------------------------------
METRICS = ROOT / "work/04_metrics/metrics.csv"
CLEAN = ROOT / "work/01_clean/8YVJ_clean.pdb"
S1_DIR = ROOT / "work/03_refold/S1_esmfold"

needs_data = pytest.mark.skipif(
    not (METRICS.is_file() and CLEAN.is_file() and S1_DIR.is_dir()),
    reason="예측 구조 또는 metrics.csv가 없습니다")


@needs_data
def test_design_chain_is_the_longer_one():
    """designable.json의 design_chain이 실제로 긴 사슬인지 확인.

    여기가 뒤집히면 표 1a 전체가 항원을 재고 있는 것이 됩니다.
    """
    chains = json.loads((ROOT / "work/01_clean/8YVJ_chains.json")
                        .read_text(encoding="utf-8"))
    design = json.loads((ROOT / "work/01_clean/designable.json")
                        .read_text(encoding="utf-8"))["design_chain"]
    longest = max(chains, key=lambda c: chains[c]["length"])
    assert design == longest


@needs_data
def test_s1_rows_reproduce_the_recorded_scrmsd():
    """metrics.csv의 S1 행을 다시 계산해 기록된 값과 맞는지 봅니다.

    느린 테스트입니다 (예측 구조 60여 개를 파싱). 그래도 넣어 두는 이유는,
    README가 내세우는 숫자를 레포만 받은 사람이 CI 로그에서 확인할 수
    있는 유일한 지점이기 때문입니다.
    """
    pytest.importorskip("Bio.PDB")
    pd = pytest.importorskip("pandas")

    design_chain = json.loads((ROOT / "work/01_clean/designable.json")
                              .read_text(encoding="utf-8"))["design_chain"]
    s1 = pd.read_csv(METRICS).query("stage == 'S1'")
    assert len(s1) > 0

    checked, worst = 0, 0.0
    for _, row in s1.iterrows():
        pred = S1_DIR / f"{row['name']}.pdb"
        if not pred.is_file():
            continue
        got = sm.ca_align(pred, CLEAN, None, design_chain)["scRMSD"]
        worst = max(worst, abs(got - float(row["scRMSD"])))
        checked += 1

    assert checked >= 10, f"대조한 행이 {checked}개뿐입니다"
    assert worst < 0.01, f"기록된 scRMSD와 최대 {worst:.4f} Å 차이"


@needs_data
def test_wrong_chain_is_caught_instead_of_returning_a_number():
    """항원 사슬을 주면 숫자가 아니라 에러가 나와야 합니다."""
    pytest.importorskip("Bio.PDB")
    pred = next(S1_DIR.glob("*.pdb"))
    with pytest.raises(sm.ChainLengthMismatch):
        sm.ca_align(pred, CLEAN, None, "B")
