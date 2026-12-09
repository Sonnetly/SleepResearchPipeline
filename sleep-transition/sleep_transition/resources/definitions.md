# 분석 정의와 해석

이 문서는 패키지의 계산 정의입니다. 참고 PPT/문헌에서 영감을 받은 출력과 논문별
exact replication은 구분합니다. Mouse ID, 조건명, ZT, 분석 범위, epoch, threshold는
실험별 설정이며 특정 실험 값이 코드에 고정되지 않습니다.

## 상태와 bout

1/129는 W, 2/130은 NR, 3/131은 R로 매핑하며 원래 code를 보존합니다.
255/허용된 미채점은 UNKNOWN입니다. 유효하게 연속된 동일 상태 구간이 bout입니다.
UNKNOWN, epoch gap, 제외 구간, 별도 session을 가로지르지 않습니다.

3-state W/NR/R와 binary W/S를 별도로 계산합니다. Binary는 NR/R를 먼저 S로 합친 뒤
bout를 재구성합니다. NR20초→R20초는 두 stage bout이지만 S40초 bout 하나입니다.
Raw의 W→S에는 W→NR과 W→R가 모두 포함됩니다. 보고 목록에 없는 W→R도 내부 QC에
보존합니다. Binary/3-state 결과는 독립된 일곱 범주가 아니므로 모두 더하지 않습니다.

## Genuine

기본 threshold는 **≥30초**, 10초 epoch에서는 3 epochs입니다.

- `raw`: 관찰된 모든 실제 전이.
- `genuine_source`: 출발 bout가 threshold를 충족한 실제 이탈.
- `genuine_both`: 출발·도착 bout가 모두 threshold를 충족한 실제 인접 전이.

Short bout를 삭제해 양옆을 붙이지 않습니다. `NR long→W20초→R long`에서 W를 제외해도
NR→R는 생기지 않습니다. Smoothing은 이 정의에 포함되지 않습니다.

자격은 전체 available 기록의 bout로 판단하고 target 안 count/exposure를 집계합니다.
경계 bout의 관찰 duration은 실제 duration의 하한입니다. 하한만으로 ≥30초가 확인되면
yes, 실제 onset/exit가 모두 확인되고 미달이면 no, 경계에 잘려 미달 여부를 알 수 없으면
unknown입니다. Genuine both에서 목적지 unknown을 0으로 간주하지 않습니다.

## 시간과 분모

Protocol target, score가 지원하는 available interval, 두 구간의 교집합인 effective
interval을 구분합니다. Target/bin은 `[start,end)`입니다. Epoch는 실제 interval
overlap 초수로 exposure를 배분하고 transition은 실제 경계 시각으로 한 bin에 배정합니다.
Timestamp를 이동시키거나 fractional transition count를 만들지 않습니다.

기본 endpoint 정책은 헤더 `[Start,End)`에 clip합니다. 마지막 row=End일 때 그 뒤 epoch를
자동 추가하지 않습니다. 이는 보수적인 input profile이며 export 사양이 검증된 경우
`full_last_epoch`로 명시 변경할 수 있습니다. Header End는 분석 target End와 별개입니다.

출발 i, 도착 j, 전이 수 N_ij, 출발 상태 시간 T_i(h), 전체 유효 기록시간 T_valid(h):

| 지표 | 식 |
|---|---|
| Count | N_ij |
| Source-time rate | N_ij / T_i |
| Recording frequency | N_ij / T_valid |
| Epoch probability | 유효 i→j pair 수 / 모든 유효 i→next pair 수 |
| Exit destination fraction | N_ij / Σ_(k≠i) N_ik |

Genuine source-time rate는 qualifying source bout 관찰시간 **전체**를 사용합니다.
첫 30초를 자동 제외하는 conditional hazard가 아닙니다. Recording frequency의
T_valid는 mode 간 동일합니다. Epoch probability는 self-transition을 포함하고 next가
UNKNOWN/미관찰이면 그 pair를 분모에 넣지 않습니다. 따라서 rate와
probability×3600/epoch는 끝점/공백에서 반드시 같지는 않습니다.

Genuine both probability는 qualifying source의 유효 next pair 분모를 유지하고
short/unknown target 범주를 별도로 기록합니다. 상태 열만의 합이 1보다 작을 수 있습니다.
목적지 fraction도 전체 qualifying source 이탈을 분모로 유지하므로 short target을 제외한
목적지들끼리 다시 100%로 정규화한 값과 다릅니다.

분모 0은 NA, exposure가 있으나 전이 0이면 0입니다. Target/bin 경계의 전이가 source
exposure 0인 뒤 bin에 배정되면 count는 유지하고 rate는 NA로 둡니다. 임의 epsilon을
분모에 더하지 않습니다.

## Survival, CIF, hazard

State-retention survival은 `S_i(t)=P(T_i>t)`이며 다른 어느 상태로든 관찰된 이탈이
event입니다. Known-onset bouts를 cohort로 하고 target end/gap/available end에서
censor합니다. 처음부터 이어진 bout를 새로운 onset으로 만들지 않습니다.

Discrete score에서 관찰 exposure 끝과 마지막 평가 가능한 exit 경계는 다를 수 있습니다.
Survival의 censor time에는 실제로 판정 가능한 경계를 사용하며, rate의 exposure와
별도 필드로 보존합니다. Time-resolved survival은 해당 bin 안에 시작한 bout를 cohort로
하고 다음 bin까지 추적하되 target 끝에서 follow-up을 마칩니다.

NR→R만 관심 event일 때 NR→W는 competing event입니다. NR→W를 단순 censor한
`1−KM`를 NR→R의 실제 누적확률로 해석하지 않습니다. 목적지별 누적확률은
Aalen–Johansen CIF로 계산합니다. 사후 목적지로 골라 그린 duration 분포는 별도
descriptive 출력이며 전체 cohort의 목적지별 CIF와 다릅니다.

≥30초 genuine survival은 `P(T>t | T≥30초)`입니다. 정확히 30초에서 끝나는 event도
포함합니다. 10초 격자에서 `T≥30`은 `T>20`과 같으므로 delayed entry는 20초입니다.
일반적으로 entry는 `(ceil(threshold/epoch)−1)×epoch`이고 entry를 넘는 관찰만 사용합니다.
엄격 `>`를 별도로 설정하면 그에 맞는 entry를 사용해야 합니다. 30초를 지나야 한다는
선택 규칙을 조건 차이로 해석하지 않습니다. 목적지 bout가 짧다는 이유로 실제 exit를
censor하지 않습니다. 따라서 `genuine_both`를 별도 KM event 필터로 사용하지 않습니다.

Discrete age hazard는 age interval의 events/at-risk bouts이며 interval 폭을 명시합니다.
Exposure hazard는 events/bout-age exposure로 계산하고 per-minute 단위로 표시합니다.
ZT별 rate의 시간축은 clock/zeitgeber time, hazard의 시간축은 bout age입니다.

## 개체 단위 비교

Mouse가 독립 단위입니다. Epoch/bout 수를 동물 n처럼 사용하지 않습니다. 여러 session은
mouse 안에서 먼저 집계합니다. 그룹 평균/SEM, pairing과 bootstrap에서 mouse ID를
유지합니다. Pooled-bout curve는 descriptive estimate이고 mouse-cluster bootstrap CI는
충분한 mouse가 있을 때만 제공합니다.

Rate ratio는 두 조건 rate의 비이고 Cox HR과 다릅니다. Cause-specific HR은 아직 source에
남아 있는 bout의 해당 이탈 hazard를 비교합니다. Competing exit는 그 시점에 risk set에서
제거합니다. 반복 mouse, pairing, PH 진단과 수렴을 확인하고 부족한 비교는 이유와 함께
skip/not-estimable로 출력합니다. Count model은 source-hour offset과 반복 측정 구조를
사용합니다. 여러 mouse의 평균 rate와 Σcount/Σexposure는 다르며 후자는 exposure-weighted
pooled 값입니다. 검정 family와 다중 비교 보정도 결과에 기록합니다.

## Prism 및 추가 입력

일반 Prism KM는 conditional/delayed-entry, CIF, mouse-cluster CI를 재현하지 못합니다.
이 결과는 Python 추정값/CI를 XY로 옮겨 그립니다. Raw duration/event와 censor 정보는
함께 제공하며 대상 Prism 버전의 censor 표현을 확인해야 합니다.

Score TSV만으로 state time, count/rate/probability, bout distribution, KM/CIF/hazard를
계산할 수 있습니다. Laser-aligned analysis에는 stimulation event 시각이 필요하고,
spindle-density 상관/PSD에는 spindle event나 EEG 및 sampling 정보가 추가로 필요합니다.

참고한 출력 유형: Weber et al. 2018 (10.1038/s41467-017-02765-w), Stephenson et al.
2013 (10.5665/sleep.2970), Klerman et al. 2013, Kim et al. 2012, Stucynski et al. 2022,
Zhao et al. 2026의 사용자 제공 PPT. 일부 cumulative weighting, destination conditioning,
event-aligned 식은 원문과 완전히 대조하지 못했으므로 동일 구현이라고 표기하지 않습니다.
Genuine ≥30초는 사용자 지정 규칙이며 모든 참고문헌의 공통 표준으로 주장하지 않습니다.
