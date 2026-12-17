#!/usr/bin/env python3
"""설계 서열의 humanness 와 IMGT 영역 정의.

왜 이것을 보는가
----------------
VHH 는 낙타과 유래입니다. 사람에게 쓰려면 humanization 이 전제이고, 모든
생물학적 제제는 항약물항체(ADA)를 유발합니다. ProteinMPNN 은 구조적
적합성만 최적화하고 humanness 는 목적함수에 없으므로, **재설계가 서열을
사람 쪽으로 옮기는지 반대쪽으로 옮기는지는 측정해야 알 수 있습니다.**

이 레포는 M1(전체 129자리 재설계)과 M2(34자리 한정, 프레임워크 고정)를
모두 가지고 있어 그 자체가 대조 구조입니다. M2 는 프레임워크를 건드리지
않으므로 humanness 가 native 와 같아야 하고, M1 은 달라질 수 있습니다.

무엇을 계산하는가
----------------
1. **최근접 인간 germline** — abnumber 가 동봉한 IMGT 정렬 인간 IGHV 241개와
   전역 정렬(BLOSUM62, affine gap, 말단 갭 자유)하여 가장 높은 점수의 유전자.
2. **germline identity** — 전체 V 영역, 그리고 **프레임워크만**. CDR 은 원래
   달라야 하는 부위이므로 프레임워크 동일성이 humanness 에 더 가깝습니다.
3. **IMGT 영역 정의** — germline 의 IMGT 위치 라벨을 정렬을 통해 쿼리로
   옮겨 CDR1(27–38)·CDR2(56–65)·CDR3(105–117)을 정의합니다.
   이 레포의 한계 7("ANARCI 미설치로 정통 CDR 정의를 쓰지 못함")에 대한 답입니다.
4. **VHH hallmark tetrad** — IMGT 42·49·50·52. 낙타과 VHH 는 통상
   Y/F42, E49, R50, G/L/F52 를 가지며, 사람·통상 VH 는 V42, G49, L50, W52 입니다.
   이 네 자리는 VL 과 맞닿던 소수성 면을 친수성으로 바꿔 단일 도메인으로
   용해되게 하는 자리이므로, **설계가 여기를 사람 쪽으로 되돌리면 humanness 는
   올라가지만 단일 도메인 안정성은 위험해집니다.** 둘을 같이 봅니다.

무엇을 계산하지 않는가
---------------------
- T세포 에피토프를 예측하지 않습니다. MHC II 결합 예측기가 필요합니다.
- ADA 발생률을 예측하지 않습니다. germline identity 는 상관 지표이지
  면역원성의 측정값이 아닙니다.
- 구조 기반 응집 경향은 `developability.py` 쪽입니다.

검증
----
IMGT 번호 전이가 맞는지 **보존 시스테인 두 개**로 자기검정합니다. 모든 V
도메인은 IMGT 23 과 104 에 Cys 를 가집니다. 둘 중 하나라도 Cys 가 아니면
그 서열은 경고와 함께 표시하고 영역 정의를 신뢰하지 않습니다.

사용
----
    python scripts/humanness.py --out work/06_developability/humanness.csv
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import warnings
from pathlib import Path

warnings.filterwarnings("ignore", category=DeprecationWarning)
warnings.filterwarnings("ignore", module="Bio")

from Bio.Align import PairwiseAligner, substitution_matrices
from abnumber.germlines import HUMAN_IMGT_IG_V

# IMGT 영역 경계 (Lefranc et al.)
CDR1 = (27, 38)
CDR2 = (56, 65)
CDR3 = (105, 117)
HALLMARK = (42, 49, 50, 52)
CONSERVED_CYS = (23, 104)
# 통상 VH(사람) 쪽 hallmark. 낙타과 VHH 는 이와 다릅니다.
VH_HALLMARK = {42: "V", 49: "G", 50: "L", 52: "W"}

_GL = HUMAN_IMGT_IG_V["H"]
GL_POS = [int(p[1:]) for p in _GL["positions"]]
GL_SEQS = _GL["aligned_sequences"]


def make_aligner() -> PairwiseAligner:
    a = PairwiseAligner()
    a.substitution_matrix = substitution_matrices.load("BLOSUM62")
    a.open_gap_score = -11
    a.extend_gap_score = -1
    a.mode = "global"
    # 쿼리는 J 영역까지 포함한 전체 도메인, germline 은 V 조각이므로
    # 말단 갭에 벌점을 주지 않습니다.
    a.end_gap_score = 0
    return a


def imgt_positions_of(aligned_germline: str) -> list[int]:
    """정렬된 germline(갭 포함) 의 비갭 잔기 순서 -> IMGT 번호."""
    return [GL_POS[c] for c, ch in enumerate(aligned_germline) if ch != "-"]


def assign(query: str, aligner: PairwiseAligner):
    """최근접 germline 과 IMGT 번호 매핑을 돌려준다."""
    best = None
    for name, aligned in GL_SEQS.items():
        g = aligned.replace("-", "")
        aln = aligner.align(query, g)[0]
        if best is None or aln.score > best[0]:
            best = (aln.score, name, aln, aligned)
    sc, name, aln, aligned_gl = best
    qa, ga = str(aln[0]), str(aln[1])
    gl_imgt = imgt_positions_of(aligned_gl)

    num = {}          # 쿼리 1-기반 위치 -> IMGT 번호
    matched = ident = 0
    qi = gi = 0
    per_pos = {}      # IMGT 번호 -> (쿼리 잔기, germline 잔기)
    for x, y in zip(qa, ga):
        if x != "-":
            qi += 1
        if y != "-":
            gi += 1
        if x != "-" and y != "-":
            n = gl_imgt[gi - 1]
            num[qi] = n
            per_pos[n] = (x, y)
            matched += 1
            ident += (x == y)
    return dict(score=sc, germline=name, numbering=num, per_pos=per_pos,
                matched=matched, identical=ident)


def in_region(n: int, lo: int, hi: int) -> bool:
    return lo <= n <= hi


def is_cdr(n: int) -> bool:
    # 프레임워크 동일성에서 뺄 위치. CDR3 는 germline 정렬 범위를 거의 벗어나
    # 애초에 매칭되는 컬럼이 없지만 경계값(105-107)을 위해 남겨 둡니다.
    return (in_region(n, *CDR1) or in_region(n, *CDR2) or in_region(n, *CDR3))


def analyse(name: str, group: str, seq: str, aligner: PairwiseAligner) -> dict:
    a = assign(seq, aligner)
    num = a["numbering"]
    inv = {v: k for k, v in num.items()}

    # 자기검정 — 보존 시스테인
    cys = {n: (seq[inv[n] - 1] if n in inv else None) for n in CONSERVED_CYS}
    cys_ok = all(v == "C" for v in cys.values())

    # 동일성 — 전체 / 프레임워크만
    fw_m = fw_i = 0
    for n, (q, g) in a["per_pos"].items():
        if not is_cdr(n):
            fw_m += 1
            fw_i += (q == g)

    def region(lo, hi):
        idx = sorted(i for i, n in num.items() if in_region(n, lo, hi))
        return "".join(seq[i - 1] for i in idx)

    # CDR3 는 V 유전자만으로 정의되지 않습니다. V germline 은 IMGT 107 근처에서
    # 끝나고 CDR3(105–117)의 대부분은 D·J 가 만듭니다. 정렬만으로 자르면
    # 2–3 잔기짜리 토막이 나옵니다(실제로 그랬습니다).
    # 표준 IMGT 경계로 직접 자릅니다 — 보존 Cys(104) 다음부터, FR4 의
    # W-G-x-G 모티프 직전까지. 두 닻 모두 서열에서 직접 찾습니다.
    cdr3 = ""
    c104 = inv.get(104)
    if c104:
        m = re.search(r"W[GA][QRKPAE]G", seq[c104:])
        if m:
            cdr3 = seq[c104:c104 + m.start()]

    hall = {n: (seq[inv[n] - 1] if n in inv else "-") for n in HALLMARK}
    hall_vhh = sum(1 for n, r in hall.items() if r != VH_HALLMARK[n] and r != "-")

    return dict(
        name=name, group=group, length=len(seq),
        germline=a["germline"],
        v_identity=round(100 * a["identical"] / a["matched"], 1) if a["matched"] else "",
        fw_identity=round(100 * fw_i / fw_m, 1) if fw_m else "",
        fw_positions=fw_m,
        cdr1=region(*CDR1), cdr2=region(*CDR2), cdr3=cdr3,
        cdr3_method="C104+1 .. W[GA]x G 직전" if cdr3 else "미정의",
        hallmark="".join(hall[n] for n in HALLMARK),
        hallmark_vhh_like=hall_vhh,
        cys23=cys[23] or "-", cys104=cys[104] or "-",
        numbering_ok="yes" if cys_ok else "NO",
    )


def read_fasta(path: Path) -> dict[str, str]:
    out, name, buf = {}, None, []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if name:
                out[name] = "".join(buf)
            name, buf = line[1:].strip(), []
        elif line.strip():
            buf.append(line.strip())
    if name:
        out[name] = "".join(buf)
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", default="work/02_mpnn/all_sequences.csv",
                    help="설계·대조군 서열 (CSV 또는 FASTA)")
    ap.add_argument("--native-pdb", default="work/01_clean/8YVJ_clean.pdb")
    ap.add_argument("--chain", default="A")
    ap.add_argument("--out", default="work/06_developability/humanness.csv")
    a = ap.parse_args(argv)

    aligner = make_aligner()
    seqs: list[tuple[str, str, str]] = []

    # 설계·대조군·native
    p = Path(a.fasta)
    if p.suffix == ".csv":
        for r in csv.DictReader(open(p)):
            s = r.get("sequence") or r.get("seq")
            n = r.get("name") or r.get("id")
            g = r.get("group") or ""
            if s and n:
                seqs.append((n, g, s.strip()))
    else:
        for n, s in read_fasta(p).items():
            seqs.append((n, "", s))

    # 자기검정 — 입력의 native 가 구조와 같은 서열인가.
    # 다르면 영역 정의가 구조 기반 결과와 어긋나므로 중단합니다.
    from Bio.PDB import PDBParser
    from Bio.PDB.Polypeptide import three_to_index, index_to_one
    st = PDBParser(QUIET=True).get_structure("n", a.native_pdb)
    nat = "".join(index_to_one(three_to_index(r.get_resname()))
                  for r in st[0][a.chain] if r.id[0] == " ")
    have = {n: s for n, _, s in seqs}
    if "native" in have and have["native"] != nat:
        raise SystemExit("[중단] 입력의 native 서열이 구조와 다릅니다.")
    if "native" not in have:
        seqs.insert(0, ("native", "native", nat))

    print(f"서열 {len(seqs)}건, 인간 IGHV germline {len(GL_SEQS)}개와 대조")
    rows = []
    for i, (n, g, s) in enumerate(seqs, 1):
        rows.append(analyse(n, g, s, aligner))
        if i % 10 == 0:
            print(f"  {i}/{len(seqs)}")

    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    bad = [r for r in rows if r["numbering_ok"] != "yes"]
    print(f"\n번호 자기검정(IMGT 23·104 = Cys): {len(rows)-len(bad)}/{len(rows)} 통과")
    for r in bad[:5]:
        print(f"  [경고] {r['name']}: C23={r['cys23']} C104={r['cys104']}")

    # 군별 요약
    import statistics as st
    by = {}
    for r in rows:
        by.setdefault(r["group"] or "?", []).append(r)
    print(f"\n{'군':14s}{'n':>3s}{'germline ident':>15s}{'framework ident':>17s}{'VHH hallmark':>14s}")
    for k, v in sorted(by.items()):
        vi = [r["v_identity"] for r in v if r["v_identity"] != ""]
        fi = [r["fw_identity"] for r in v if r["fw_identity"] != ""]
        hm = [r["hallmark_vhh_like"] for r in v]
        print(f"{k:14s}{len(v):3d}{st.median(vi):14.1f}%{st.median(fi):16.1f}%"
              f"{st.median(hm):13.1f}/4")
    print(f"\n-> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
