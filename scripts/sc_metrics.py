#!/usr/bin/env python3
"""scRMSD·TM-score 계산의 참조 구현과, 표 1a를 한 건 단위로 다시 재는 CLI.

노트북 셀 [40]이 metrics.csv를 만들 때 쓰는 기하 계산을 모듈로 꺼낸 것입니다.
꺼낸 이유는 둘입니다.

1. 노트북 셀 안에 있는 함수는 테스트할 수 없습니다. 여기 있는 함수는
   tests/test_sc_metrics.py에서 합성 좌표로 검증하고, 회전·평행이동
   불변성과 거울상 거부는 Biopython Superimposer와 교차 확인합니다.
2. README 표 1a의 숫자를 레포만 받은 사람이 직접 다시 낼 수 있습니다.
   예측 구조와 원본 구조가 저장소에 들어 있으므로 GPU 없이 돕니다.

       python scripts/sc_metrics.py --verify work/04_metrics/metrics.csv
       python scripts/sc_metrics.py --pred work/03_refold/S1_esmfold/M1_T0.1_s1.pdb \
                                    --ref  work/01_clean/8YVJ_clean.pdb --ref-chain A

셀 [40]과 의도적으로 다른 점이 하나 있습니다. 셀 [40]은 두 사슬의 Cα
개수가 다르면 min()으로 짧은 쪽에 맞춰 잘랐습니다. 사슬을 잘못 주면
(설계 사슬 A 129잔기 대신 항원 사슬 B 118잔기) 에러 없이 118잔기만
비교한 scRMSD가 나옵니다. 셀 [40]의 주석이 바로 그 실패를 경고하는데
코드에는 막는 장치가 없었습니다. 여기서는 strict=True가 기본이고
길이가 다르면 ChainLengthMismatch를 냅니다.

TM-score는 US-align이 없을 때의 근사값입니다. RMSD 최적 중첩에서
계산하므로 TM 최적 중첩에서 계산하는 원 정의보다 낮게 나옵니다.
그래서 반환 키를 tm_score_approx로 표시합니다.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np


class ChainLengthMismatch(ValueError):
    """출현 순서로 1:1 짝지으려는데 Cα 개수가 다를 때."""


MIN_PAIRS = 10          # 이보다 적으면 중첩이 의미 없습니다
TM_SHORT_D0 = 0.5       # L <= 21 에서 쓰는 d0 (Zhang & Skolnick)


# --------------------------------------------------------------------
# 순수 기하 — numpy만 씁니다. 테스트가 전부 이쪽을 봅니다.
# --------------------------------------------------------------------
def d0(length: int) -> float:
    """TM-score의 길이 정규화 상수 (Zhang & Skolnick 2004).

    "이 정도 거리면 맞다고 볼 수 있다"는 기준을 길이에 따라 조정해,
    길이가 다른 구조끼리도 비교할 수 있게 만듭니다. 짧은 사슬에서는
    공식이 음수나 허수로 가므로 0.5 Å로 고정합니다.
    """
    if length <= 21:
        return TM_SHORT_D0
    return 1.24 * (length - 15) ** (1 / 3) - 1.8


def tm_score(distances, length: int | None = None) -> float:
    """중첩 후 잔기별 거리에서 TM-score. 모든 잔기가 짝지어진 경우를 가정합니다."""
    d = np.asarray(distances, dtype=float)
    if d.ndim != 1 or d.size == 0:
        raise ValueError("거리 1차원 배열이 필요합니다")
    scale = d0(length if length is not None else d.size)
    return float(np.mean(1.0 / (1.0 + (d / scale) ** 2)))


def kabsch(moving, fixed) -> tuple[float, np.ndarray]:
    """fixed에 겹치도록 moving을 회전·평행이동한 좌표와 RMSD.

    구조 비교에서 위치와 방향은 의미가 없고 모양만 보려는 것이므로,
    겹쳐 놓고 남은 차이를 잽니다. SVD의 부호를 교정하므로 거울상은
    겹쳐지지 않습니다 — 왼손 구조와 오른손 구조를 같다고 하지 않습니다.
    """
    P = np.asarray(moving, dtype=float)
    Q = np.asarray(fixed, dtype=float)
    if P.shape != Q.shape or P.ndim != 2 or P.shape[1] != 3:
        raise ValueError(f"(N,3) 두 벌이 같은 모양이어야 합니다: {P.shape} vs {Q.shape}")
    if len(P) < 3:
        raise ValueError("최소 3점이 필요합니다")

    pc, qc = P.mean(axis=0), Q.mean(axis=0)
    P0, Q0 = P - pc, Q - qc
    U, _, Vt = np.linalg.svd(P0.T @ Q0)
    sign = np.sign(np.linalg.det(Vt.T @ U.T))
    rot = Vt.T @ np.diag([1.0, 1.0, sign]) @ U.T
    aligned = (rot @ P0.T).T + qc
    rmsd = float(np.sqrt(((aligned - Q) ** 2).sum() / len(Q)))
    return rmsd, aligned


def pair_by_order(pred_keys, ref_keys, strict: bool = True,
                  min_pairs: int = MIN_PAIRS) -> tuple[list, list]:
    """잔기 키를 출현 순서로 1:1 짝짓습니다.

    번호로 맞출 수 없기 때문입니다. 예측 구조는 잔기 번호가 1부터 다시
    매겨지는데 원본 결정 구조는 PDB 고유 번호를 쓰고 결번도 있습니다.
    inverse folding은 길이를 바꾸지 않으므로 순서로 맞추면 1:1이 됩니다.

    길이가 다르면 짝짓기 자체가 틀렸다는 뜻입니다. strict=False는
    셀 [40]의 옛 동작(짧은 쪽에 맞춰 자름)을 재현하며 테스트에서만 씁니다.
    """
    pk, qk = sorted(pred_keys), sorted(ref_keys)
    if len(pk) != len(qk):
        if strict:
            raise ChainLengthMismatch(
                f"Cα 개수가 다릅니다: 예측 {len(pk)} vs 원본 {len(qk)}. "
                "사슬 지정을 확인하십시오 — 설계 사슬 대신 항원 사슬을 "
                "집었을 때 나오는 증상입니다.")
        n = min(len(pk), len(qk))
        pk, qk = pk[:n], qk[:n]
    if len(pk) < min_pairs:
        raise ValueError(f"대응 가능한 Cα가 {len(pk)}개뿐입니다")
    return pk, qk


def align_coords(pred_xyz, ref_xyz) -> dict:
    """짝지어진 Cα 좌표 두 벌에서 scRMSD와 TM-score."""
    rmsd, aligned = kabsch(pred_xyz, ref_xyz)
    dist = np.linalg.norm(aligned - np.asarray(ref_xyz, dtype=float), axis=1)
    return {"scRMSD": rmsd,
            "tm_score_approx": tm_score(dist),
            "n_pairs": len(dist)}


def plddt_scale_factor(bfactors) -> float:
    """B-factor 컬럼을 0-100으로 맞추는 배수.

    ESMFold(HF infer_pdb)는 0-1로, ColabFold는 0-100으로 기록합니다.
    파일 전체 최댓값으로 판정합니다. 1.5를 경계로 둔 것은 0-1 스케일에서
    1.0을 조금 넘겨 기록하는 경우를 흡수하기 위해서입니다.
    """
    vals = [v for v in bfactors if v is not None]
    if not vals:
        return 1.0
    return 100.0 if max(vals) <= 1.5 else 1.0


# --------------------------------------------------------------------
# PDB 입출력 — Biopython이 필요합니다. 순수 기하 테스트는 이쪽을 안 씁니다.
# --------------------------------------------------------------------
def ca_by_resnum(pdb_path, chain_id: str | None = None) -> dict:
    """{잔기번호: Cα 좌표(np.ndarray)}. 표준 잔기만."""
    from Bio.PDB import PDBParser
    model = PDBParser(QUIET=True).get_structure("s", str(pdb_path))[0]
    chains = [model[chain_id]] if chain_id else list(model)
    out = {}
    for ch in chains:
        for res in ch:
            if res.id[0] == " " and "CA" in res:
                out[res.id[1]] = np.asarray(res["CA"].coord, dtype=float)
    return out


def ca_align(pred, ref, pred_chain: str | None = None,
             ref_chain: str | None = None, strict: bool = True) -> dict:
    """두 PDB의 Cα를 출현 순서로 짝지어 겹치고 scRMSD·TM-score를 냅니다."""
    p, q = ca_by_resnum(pred, pred_chain), ca_by_resnum(ref, ref_chain)
    pk, qk = pair_by_order(p.keys(), q.keys(), strict=strict)
    res = align_coords([p[k] for k in pk], [q[k] for k in qk])
    res["align_method"] = "biopython-CA (tm_score_approx)"
    return res


# --------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------
def _repo_root() -> Path:
    return Path(__file__).resolve().parent.parent


def verify_metrics(csv_path: Path, tol: float = 0.01) -> int:
    """metrics.csv의 S1 행을 다시 계산해 기록된 값과 비교합니다.

    S1(ESMFold 단량체)만 봅니다. S2 복합체 예측 구조는 저장소에
    들어 있지만 사슬 순서 가정이 추가로 걸리므로 CLI에서는 다루지 않습니다.
    """
    import pandas as pd

    root = _repo_root()
    spec = json.loads((root / "work/01_clean/designable.json")
                      .read_text(encoding="utf-8"))
    design_chain = spec["design_chain"]
    ref = root / f"work/01_clean/{spec.get('pdb_id', '8YVJ')}_clean.pdb"

    df = pd.read_csv(csv_path)
    s1 = df[df["stage"] == "S1"]
    if s1.empty:
        print("S1 행이 없습니다.", file=sys.stderr)
        return 1

    print(f"원본 {ref.name} 사슬 {design_chain} 기준, S1 {len(s1)}건 재계산\n")
    print(f"{'name':18}{'기록':>10}{'재계산':>10}{'차이':>10}")
    worst, missing, bad = 0.0, 0, 0
    for _, row in s1.iterrows():
        pred = root / "work/03_refold/S1_esmfold" / f"{row['name']}.pdb"
        if not pred.is_file():
            missing += 1
            continue
        got = ca_align(pred, ref, None, design_chain)["scRMSD"]
        diff = abs(got - float(row["scRMSD"]))
        worst = max(worst, diff)
        if diff > tol:
            bad += 1
            print(f"{row['name']:18}{float(row['scRMSD']):10.3f}"
                  f"{got:10.3f}{diff:10.3f}   <-- 불일치")
    print(f"\n최대 차이 {worst:.4f} Å / 허용 {tol} Å"
          + (f" / 예측 구조 없음 {missing}건" if missing else ""))
    if bad:
        print(f"불일치 {bad}건.")
        return 1
    print("전부 일치합니다.")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        description="scRMSD·TM-score를 다시 계산합니다.")
    ap.add_argument("--pred", help="예측 구조 PDB")
    ap.add_argument("--ref", help="원본 구조 PDB")
    ap.add_argument("--pred-chain", default=None)
    ap.add_argument("--ref-chain", default=None)
    ap.add_argument("--verify", metavar="METRICS_CSV",
                    help="metrics.csv의 S1 행 전체를 재계산해 대조")
    ap.add_argument("--tol", type=float, default=0.01,
                    help="--verify 의 허용 차이 (Å, 기본 0.01)")
    a = ap.parse_args(argv)

    if a.verify:
        return verify_metrics(Path(a.verify), a.tol)
    if not (a.pred and a.ref):
        ap.error("--pred 와 --ref 를 함께 주거나 --verify 를 쓰십시오")

    r = ca_align(a.pred, a.ref, a.pred_chain, a.ref_chain)
    print(f"짝지은 Cα        {r['n_pairs']}")
    print(f"scRMSD           {r['scRMSD']:.3f} A")
    print(f"TM-score (근사)  {r['tm_score_approx']:.3f}")
    print(f"중첩 방법        {r['align_method']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
