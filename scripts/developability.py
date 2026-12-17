#!/usr/bin/env python3
"""설계 서열의 developability 라이어빌리티 스캔.

왜 이것을 보는가
----------------
in silico 점수가 좋아도 발현·정제가 안 되면 실험으로 넘길 수 없습니다.
이 스크립트는 **서열만으로 판정 가능한** 화학적 라이어빌리티와 전하 성질을
셉니다. 구조 기반 응집 예측이나 실측을 대신하지 않습니다.

무엇을 세는가
------------
| 라이어빌리티 | 모티프 | 왜 문제인가 |
|---|---|---|
| N-결합 당화 | `N[^P][ST]` | 불균일한 당쇄 → 로트 간 차이, 면역원성 |
| 탈아미드화 | `NG` (고위험), `NS`/`NT`/`NH`/`NA`/`ND` | Asn→Asp 전환으로 전하·활성 변화 |
| 이성질화·절단 | `DG`/`DS` (이성질화), `DP` (산성 절단) | 보관 중 분해 |
| 산화 | `M`, `W` | 메싸이오닌·트립토판 산화로 활성 손실 |
| 비대합 Cys | 홀수 개의 Cys | 분자간 이황화 → 응집 |

전하는 pH 7.4 에서의 순전하와 등전점(pI)을 Bjellqvist pKa 로 계산합니다.
pI 가 중성(약 6–8)에 가까우면 용해도가 낮아지는 경향이 있습니다.

CDR 안의 라이어빌리티를 따로 셉니다. CDR 의 라이어빌리티는 결합 자체를
망가뜨릴 수 있어 프레임워크의 같은 모티프보다 위험합니다. CDR 경계는
`humanness.py` 가 낸 IMGT 정의를 씁니다.

무엇을 하지 않는가
-----------------
- 응집 경향을 예측하지 않습니다(TANGO/AggScore 등의 영역).
- 발현량을 예측하지 않습니다.
- 모티프가 있다는 것이 곧 문제가 생긴다는 뜻이 아닙니다. 노출도와 구조적
  맥락에 따라 다르며, 여기서는 **후보를 좁히는 플래그**로만 씁니다.

사용
----
    python scripts/developability.py --out work/06_developability/liabilities.csv
"""
from __future__ import annotations

import argparse
import csv
import re
import statistics as st
from collections import Counter
from pathlib import Path

MOTIFS = {
    "nglyc":     (r"N[^P][ST]",  "N-결합 당화 sequon"),
    "deamid_hi": (r"NG",          "탈아미드화 고위험"),
    "deamid_lo": (r"N[STHAD]",    "탈아미드화 저위험"),
    "isomer":    (r"D[GS]",       "Asp 이성질화"),
    "cleavage":  (r"DP",          "산성 절단"),
}

# 전하와 pI 는 Biopython 의 구현을 씁니다. 직접 구현한 Bjellqvist 식과
# Biopython 이 최대 1.3 pH 단위까지 어긋나 자체 구현을 버렸습니다.
# 어느 쪽이 옳은지 외부 기준 없이 가릴 수 없고, 널리 쓰이는 쪽이 검증 가능합니다.
from Bio.SeqUtils.ProtParam import ProteinAnalysis


def net_charge(seq: str, pH: float) -> float:
    return ProteinAnalysis(seq).charge_at_pH(pH)


def isoelectric_point(seq: str) -> float:
    return ProteinAnalysis(seq).isoelectric_point()


def scan(seq: str, cdr_spans: list[tuple[int, int]]) -> dict:
    def in_cdr(i: int) -> bool:
        return any(a <= i <= b for a, b in cdr_spans)

    out, detail = {}, []
    for key, (pat, label) in MOTIFS.items():
        hits = [m.start() + 1 for m in re.finditer(f"(?={pat})", seq)]
        out[key] = len(hits)
        out[key + "_cdr"] = sum(1 for h in hits if in_cdr(h))
        detail += [f"{key}@{h}{'*' if in_cdr(h) else ''}" for h in hits]

    ncys = seq.count("C")
    out["n_cys"] = ncys
    out["unpaired_cys"] = "yes" if ncys % 2 else "no"
    out["n_met"] = seq.count("M")
    out["n_trp"] = seq.count("W")
    out["met_trp_cdr"] = sum(1 for i, a in enumerate(seq, 1) if a in "MW" and in_cdr(i))
    out["charge_pH7.4"] = round(net_charge(seq, 7.4), 2)
    out["pI"] = round(isoelectric_point(seq), 2)
    out["detail"] = ";".join(detail)
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sequences", default="work/02_mpnn/all_sequences.csv")
    ap.add_argument("--humanness", default="work/06_developability/humanness.csv",
                    help="IMGT CDR 정의를 여기서 가져옵니다")
    ap.add_argument("--out", default="work/06_developability/liabilities.csv")
    a = ap.parse_args(argv)

    seqs = {r["name"]: r for r in csv.DictReader(open(a.sequences))}
    hum = {r["name"]: r for r in csv.DictReader(open(a.humanness))}

    rows = []
    for name, r in seqs.items():
        s = r["sequence"].strip()
        h = hum.get(name)
        spans = []
        if h:
            for k in ("cdr1", "cdr2", "cdr3"):
                sub = h[k]
                if sub:
                    i = s.find(sub)
                    if i >= 0:
                        spans.append((i + 1, i + len(sub)))
        rows.append(dict(name=name, group=r["group"], mode=r["mode"],
                         temperature=r["temperature"], **scan(s, spans)))

    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    by = {}
    for r in rows:
        k = "native" if r["group"] == "native" else (
            r["group"] if r["group"] in ("shuffle", "random") else f"design {r['mode']}")
        by.setdefault(k, []).append(r)

    cols = ["nglyc", "deamid_hi", "isomer", "cleavage", "n_cys", "charge_pH7.4", "pI"]
    print(f"{'군':14s}{'n':>3s}" + "".join(f"{c:>13s}" for c in cols))
    for k in ["native", "shuffle", "random", "design M1", "design M2"]:
        v = by.get(k)
        if not v:
            continue
        line = f"{k:14s}{len(v):3d}"
        for c in cols:
            line += f"{st.median([float(x[c]) for x in v]):13.2f}"
        print(line)

    print("\nCDR 안의 라이어빌리티 (중앙값)")
    cc = ["nglyc_cdr", "deamid_hi_cdr", "isomer_cdr", "met_trp_cdr"]
    print(f"{'군':14s}" + "".join(f"{c:>16s}" for c in cc))
    for k in ["native", "shuffle", "random", "design M1", "design M2"]:
        v = by.get(k)
        if not v:
            continue
        print(f"{k:14s}" + "".join(
            f"{st.median([float(x[c]) for x in v]):16.2f}" for c in cc))

    bad = [r for r in rows if r["unpaired_cys"] == "yes"]
    print(f"\n홀수 Cys(비대합 가능): {len(bad)}/{len(rows)}건")
    for r in bad[:8]:
        print(f"  {r['name']:16s} Cys {r['n_cys']}개")
    print(f"\n-> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
