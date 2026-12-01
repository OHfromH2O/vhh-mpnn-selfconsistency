# 자동 생성 — scripts/06_render.py. 직접 수정하지 마십시오.
reinitialize
set ray_opaque_background, 0
set cartoon_transparency, 0
set ray_shadows, 0
set antialias, 2
set cartoon_fancy_helices, 1
set auto_zoom, off
bg_color white

# 투명 표면을 ray로 렌더링하면 잘린 안쪽 면이 기본값(검정)으로 칠해져
# 계면이 검은 덩어리로 덮입니다. 내부 색을 밝게 주고 양면 조명을 켜면
# 표면 안쪽이 자연스럽게 보입니다.
set ray_interior_color, grey80
set ray_interior_texture, 0
set two_sided_lighting, on
set transparency_mode, 2

# Fig 3 — native 사슬 A vs 설계 M2_T0.3_s2 (ESMFold S1 예측)
# 중첩 기준: 전체 Cα를 출현 순서로 1:1 짝지은 최소제곱 적합. 셀 [40]과
# scripts/sc_metrics.py의 scRMSD와 같은 정의라 그림과 수치가 대응합니다.
#
# pair_fit을 쓰는 이유가 있습니다. super는 cycles를 주지 않으면 이상치
# 제거를 5회 돌리고 정렬 대상 원자도 스스로 고릅니다. 그러면 보고한
# scRMSD보다 잘 맞은 상태로 그림이 그려집니다. pair_fit은 두 선택의
# 원자를 순서대로 전부 짝지어 씁니다. 개수가 다르면 에러로 멈추는데
# 그것도 의도한 동작입니다 — 사슬을 잘못 집었을 때 조용히 틀린 그림이
# 나오는 쪽이 더 나쁩니다.
#
# (참고: 프레임워크만으로 맞추면 CDR3 차이가 더 커 보이지만 보고한 수치와
#  어긋납니다. Fig 5는 루프 비교가 목적이라 프레임워크 기준을 씁니다.)
load /mnt/c/Users/PC/Downloads/exercise/work/01_clean/8YVJ_clean.pdb, native
load /mnt/c/Users/PC/Downloads/exercise/work/03_refold/S1_esmfold/M2_T0.3_s2.pdb, design

# 항원 사슬은 이 그림의 주제가 아니므로 제거
remove native and not chain A

hide everything
show cartoon
color grey70, native
color skyblue, design
color orange, native and resi 100+101+102+103+104+105+106+107+108+109+110+111+112+113+114+115+116+117+118
color salmon, design and resi 100+101+102+103+104+105+106+107+108+109+110+111+112+113+114+115+116+117+118

# 재설계 영역에 포함된 Cys — 나노바디 CDR1-CDR3 추가 이황화결합의 파트너.
# 보존 여부가 README 결과 (5)의 근거이므로 눈으로도 확인할 수 있게 둡니다.
show sticks, (native or design) and resi 110 and not hydro
color yellow, (native or design) and resi 110 and elem S

# scRMSD = 1.21 A (셀 [40] metrics.csv 기준)
pair_fit design and name CA, native and name CA
orient native
turn y, 20

png /mnt/c/Users/PC/Downloads/exercise/figures/fig3_superposition.png, width=1800, height=1350, dpi=300, ray=1
