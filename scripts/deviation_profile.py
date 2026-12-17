#!/usr/bin/env python3
"""잔기별 Cα 편차를 IMGT 영역으로 분해합니다.

왜 이걸 재는가
--------------
결과 (9) 에서 native 자신의 refold scRMSD 가 1.80 Å 으로 설계체 중앙값
1.03 Å 보다 나빴습니다. 후보 설명이 셋이었습니다.

  ① apo–holo 차이 — native.pdb 는 항원과 결합한 상태의 구조이고
     refold 는 서열만 보고 접으므로 결합 전 모양을 냅니다. 결합 시
     움직이는 곳은 CDR 루프입니다.
  ② 예측기 선호 — ProteinMPNN 이 ESMFold 가 자신 있게 접는 서열을
     고르는 쪽으로 치우쳐 있을 수 있습니다.
  ③ ESMFold 자체 오차 바닥.

① 이 맞다면 편차가 CDR 루프에 몰려야 하고, 결합해도 거의 변하지 않는
프레임워크 β-샌드위치에서는 native 와 설계체가 비슷해야 합니다.
② 가 맞다면 서열이 바뀌지 않은 자리에서도 설계체가 유리해야 합니다.
이 스크립트는 그 둘을 가릅니다. ③ 은 두 번째 예측기가 있어야 갈립니다.

GPU 도 네트워크도 필요 없습니다. 이미 커밋된 구조만 씁니다.

중첩은 저장소의 검증된 코드(`sc_metrics.kabsch`)를 그대로 재사용합니다.
`kabsch` 가 돌려주는 정렬 좌표에서 잔기별 거리를 직접 꺼냅니다.

영역 경계는 native 에서 한 번만 정하고 모든 서열에 같은 위치로
적용합니다. inverse folding 은 길이를 보존하므로 위치 대응이 1:1 입니다.
서열마다 다시 정의하면 M1 처럼 FR4 모티프가 사라진 설계체에서
경계를 못 찾아 비교가 깨집니다.
"""
from __future__ import annotations

import argparse
import csv
import glob
import json
import os
import statistics as st
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sc_metrics as S  # noqa: E402

GROUPS = ["native", "shuffle", "random", "design M1", "design M2"]


def native_regions(nat_seq: str, hum_native: dict) -> dict[int, str]:
    """native 서열 위에 CDR1/2/3 위치를 찍습니다 (1-기반)."""
    reg: dict[int, str] = {}
    for key in ("cdr1", "cdr2", "cdr3"):
        sub = hum_native.get(key, "")
        if not sub:
            continue
        i = nat_seq.find(sub)
        if i < 0:
            raise SystemExit(f"[중단] native 서열에서 {key} 를 못 찾았습니다: {sub}")
        for j in range(i + 1, i + len(sub) + 1):
            reg[j] = key
    return reg


def per_residue_dev(pred_pdb: str, ref_pdb: str, ref_chain: str) -> np.ndarray:
    """전체 Cα 중첩 후 잔기별 거리(Å). 순서는 잔기 번호 오름차순."""
    p = S.ca_by_resnum(pred_pdb, None)
    q = S.ca_by_resnum(ref_pdb, ref_chain)
    pk, qk = S.pair_by_order(list(p), list(q))
    P = np.array([p[k] for k in pk], dtype=float)
    Q = np.array([q[k] for k in qk], dtype=float)
    _, aligned = S.kabsch(P, Q)
    return np.linalg.norm(aligned - Q, axis=1)


def rms(vals) -> float | None:
    v = [x for x in vals if x is not None]
    return float(np.sqrt(np.mean(np.square(v)))) if v else None


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--refold", default="work/03_refold/S1_esmfold")
    ap.add_argument("--ref", default="work/01_clean/8YVJ_clean.pdb")
    ap.add_argument("--ref-chain", default="A")
    ap.add_argument("--seqs", default="work/02_mpnn/all_sequences.csv")
    ap.add_argument("--humanness", default="work/06_developability/humanness.csv")
    ap.add_argument("--designable", default="work/01_clean/designable.json")
    ap.add_argument("--out", default="work/06_developability/deviation_profile.csv")
    a = ap.parse_args()

    meta = {r["name"]: r for r in csv.DictReader(open(a.seqs, encoding="utf-8"))}
    hum = {r["name"]: r for r in csv.DictReader(open(a.humanness, encoding="utf-8"))}
    red = set(json.loads(Path(a.designable).read_text())["designable_1based"])

    nat = meta["native"]["sequence"].strip()
    reg = native_regions(nat, hum["native"])
    n_res = len(nat)
    fw_all = [i for i in range(1, n_res + 1) if i not in reg]
    fw_fixed = [i for i in fw_all if i not in red]

    rows = []
    for f in sorted(glob.glob(os.path.join(a.refold, "*.pdb"))):
        name = os.path.basename(f)[:-4]
        if name not in meta:
            continue
        seq = meta[name]["sequence"].strip()
        if len(seq) != n_res:
            raise SystemExit(f"[중단] {name} 길이 {len(seq)} != native {n_res}")
        d = per_residue_dev(f, a.ref, a.ref_chain)
        if len(d) != n_res:
            raise SystemExit(f"[중단] {name} 정렬 쌍 {len(d)} != {n_res}")
        grp = hum[name]["group"]
        mode = meta[name]["mode"]
        bucket = "native" if grp == "native" else (
            grp if grp in ("shuffle", "random") else f"design {mode}")
        same = [i for i in fw_fixed if seq[i - 1] == nat[i - 1]]
        rows.append(dict(
            name=name, bucket=bucket, group=grp, mode=mode,
            all=rms(d),
            framework=rms([d[i - 1] for i in fw_all]),
            fw_not_redesigned=rms([d[i - 1] for i in fw_fixed]),
            fw_seq_identical=rms([d[i - 1] for i in same]),
            n_seq_identical=len(same),
            cdr1=rms([d[i - 1] for i in reg if reg[i] == "cdr1"]),
            cdr2=rms([d[i - 1] for i in reg if reg[i] == "cdr2"]),
            cdr3=rms([d[i - 1] for i in reg if reg[i] == "cdr3"]),
        ))

    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    with open(a.out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    sizes = {"framework": len(fw_all), "cdr1": sum(1 for v in reg.values() if v == "cdr1"),
             "cdr2": sum(1 for v in reg.values() if v == "cdr2"),
             "cdr3": sum(1 for v in reg.values() if v == "cdr3")}
    print(f"\n영역 크기 — 프레임워크 {sizes['framework']}, CDR1 {sizes['cdr1']}, "
          f"CDR2 {sizes['cdr2']}, CDR3 {sizes['cdr3']} (합 {n_res})")
    print(f"재설계 34자리 중 CDR 내부 {len(red & set(reg))}, 프레임워크 {len(red & set(fw_all))}\n")

    cols = ["all", "framework", "cdr1", "cdr2", "cdr3"]
    print("영역별 RMSD 중앙값 (Å)")
    print(f"{'군':14s}{'n':>3s}" + "".join(f"{c:>12s}" for c in cols))
    for b in GROUPS:
        v = [r for r in rows if r["bucket"] == b]
        if not v:
            continue
        print(f"{b:14s}{len(v):3d}" + "".join(
            f"{st.median([r[c] for r in v]):12.2f}" for c in cols))

    print("\n②(예측기 선호) 검정 — 서열이 native 와 같은 프레임워크 자리만")
    print(f"{'군':14s}{'n':>3s}{'RMSD':>8s}{'해당 자리수':>12s}")
    for b in GROUPS:
        v = [r for r in rows if r["bucket"] == b]
        if not v:
            continue
        print(f"{b:14s}{len(v):3d}{st.median([r['fw_seq_identical'] for r in v]):8.2f}"
              f"{st.median([r['n_seq_identical'] for r in v]):12.0f}")

    nat_row = next(r for r in rows if r["bucket"] == "native")
    print("\nnative 편차의 영역별 기여 (제곱합 기준)")
    tot = sum(sizes[k] * nat_row[k] ** 2 for k in sizes)
    for k in ["cdr3", "cdr1", "framework", "cdr2"]:
        share = sizes[k] * nat_row[k] ** 2 / tot
        print(f"  {k:12s} {sizes[k]:3d}자리 ({100*sizes[k]/n_res:4.1f}%) -> 편차의 {100*share:4.1f}%")
    print(f"\n-> {a.out}")


if __name__ == "__main__":
    main()
