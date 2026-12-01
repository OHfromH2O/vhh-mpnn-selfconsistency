"""노트북과 문서가 어긋나지 않는지 검사합니다.

이 레포는 노트북이 주 산출물이라, 노트북이 하는 말이 곧 문서입니다.
그런데 노트북 안의 말은 아무도 검사하지 않습니다 — 코드는 돌려 보면
틀린 것이 드러나지만, 셀 헤더에 적힌 파일 경로나 README가 인용한 셀
범위는 틀려도 아무 일도 일어나지 않습니다. 실제로 셀 헤더 7개가 존재하지
않는 `scripts/*.py` 를 가리키고 있었습니다. 단계별로 쪼갤 계획이 헤더에만
남고 파일은 만들어지지 않은 것입니다.

그래서 여기서 검사합니다.

1. 노트북이 인용한 `scripts/*.py` 가 실제로 있는가
2. 실행용 노트북에 실행 흔적이 남아 있지 않은가
3. 실행본 노트북에는 반대로 출력이 남아 있는가
4. README가 말하는 셀 범위가 노트북의 실제 라벨과 맞는가
"""
import json
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
TEMPLATE = ROOT / "protein_design_sc.ipynb"
EXECUTED = ROOT / "protein_design_sc_executed.ipynb"
README = ROOT / "README.md"

# "helper_scripts/parse_multiple_chains.py" 처럼 다른 경로의 꼬리를 잡지
# 않도록 앞에 단어 문자나 슬래시가 오면 제외합니다. ProteinMPNN 헬퍼는
# third_party 클론 안에 있고 노트북도 그쪽을 가리키므로 대상이 아닙니다.
SCRIPT_RE = re.compile(r"(?<![\w/])scripts/[0-9A-Za-z_]+\.py")
LABEL_RE = re.compile(r"^#\s*\[(\d+)\]")


def load(path):
    if not path.is_file():
        pytest.skip(f"{path.name} 이 없습니다")
    return json.loads(path.read_text(encoding="utf-8"))


def code_cells(nb):
    return [c for c in nb["cells"] if c["cell_type"] == "code"]


def sources(nb):
    return ["".join(c["source"]) for c in nb["cells"]]


# --------------------------------------------------------------------
# 1. 인용한 경로가 실제로 있는가
# --------------------------------------------------------------------
def test_template_notebook_only_cites_scripts_that_exist():
    """셀 헤더가 없는 파일을 가리키면 안 됩니다.

    결과 (5)의 근거를 보려고 `scripts/04_metrics.py` 를 찾아간 사람이
    빈손으로 돌아오는 상황을 막습니다. 계획만 있고 파일이 없으면 괄호를
    지우고, 실제로 꺼낸 것이 있으면 그 이름을 적으십시오.
    """
    missing = sorted({p for s in sources(load(TEMPLATE))
                      for p in SCRIPT_RE.findall(s)
                      if not (ROOT / p).is_file()})
    assert not missing, (
        "노트북이 없는 파일을 가리킵니다: " + ", ".join(missing))


def test_scripts_directory_is_not_empty():
    """위 테스트가 '아무것도 인용하지 않아서' 통과하는 경우를 막습니다."""
    assert list((ROOT / "scripts").glob("*.py"))


# --------------------------------------------------------------------
# 2·3. 두 노트북의 역할이 반대입니다
# --------------------------------------------------------------------
def test_template_notebook_carries_no_execution_state():
    """실행용 노트북은 비어 있어야 합니다.

    실행 흔적이 남아 있으면 받는 사람이 "이게 그때 나온 값인가" 하고
    묻게 됩니다. 출력이 필요한 쪽은 실행본이고, 이쪽은 돌릴 템플릿입니다.
    """
    cells = code_cells(load(TEMPLATE))
    assert cells, "코드 셀이 없습니다"
    with_count = [i for i, c in enumerate(cells)
                  if c.get("execution_count") is not None]
    with_output = [i for i, c in enumerate(cells) if c.get("outputs")]
    assert not with_count, f"execution_count가 남은 셀: {with_count}"
    assert not with_output, f"출력이 남은 셀: {with_output}"


def test_executed_notebook_still_carries_its_outputs():
    """실행본은 반대로 출력이 남아 있어야 합니다.

    위 테스트를 통과시키려고 실행본까지 비우면 결과 기록이 사라집니다.
    GPU가 필요해 다시 만들 수 없으므로 한 번 지우면 끝입니다.
    """
    cells = code_cells(load(EXECUTED))
    assert sum(1 for c in cells if c.get("outputs")) >= 10


# --------------------------------------------------------------------
# 4. README가 말하는 셀 범위
# --------------------------------------------------------------------
def cell_labels(nb):
    """`# [40] ...` 형태의 셀 라벨을 셀 순서대로.

    헤더는 `# ====` 구분선 아래 둘째 줄에 오므로 첫 줄만 보면 놓칩니다.
    셀마다 처음 나오는 라벨 하나만 셉니다.
    """
    out = []
    for s in sources(nb):
        for ln in s.splitlines():
            m = LABEL_RE.match(ln)
            if m:
                out.append(m.group(1))
                break
    return out


def test_readme_cell_range_matches_the_notebook():
    """README의 "셀 01 → 50 을 순서대로 실행"이 실제 라벨과 맞는지.

    노트북 코드 셀은 21개인데 라벨은 50번까지 갑니다. 번호를 띄엄띄엄
    매겨 두었기 때문입니다. 그래서 눈으로는 틀린 것처럼 보이는데 맞습니다.
    그 대응을 기계가 확인하게 둡니다.
    """
    nb = load(TEMPLATE)
    labels = sorted(int(x) for x in cell_labels(nb))
    assert labels, "셀 라벨을 찾지 못했습니다"

    text = README.read_text(encoding="utf-8")
    m = re.search(r"셀\s*(\d+)\s*(?:→|->)\s*(\d+)", text)
    assert m, "README에서 셀 범위 문장을 찾지 못했습니다"
    lo, hi = int(m.group(1)), int(m.group(2))
    assert lo == labels[0], f"README는 {lo}부터라는데 실제 첫 라벨은 {labels[0]}"
    assert hi == labels[-1], f"README는 {hi}까지라는데 실제 마지막 라벨은 {labels[-1]}"


def test_cell_labels_ascend():
    """라벨이 뒤섞이면 "순서대로 실행"이라는 안내가 무너집니다."""
    labels = [int(x) for x in cell_labels(load(TEMPLATE))]
    assert labels == sorted(labels), f"라벨 순서가 어긋납니다: {labels}"
    assert len(labels) == len(set(labels)), "중복된 라벨이 있습니다"
