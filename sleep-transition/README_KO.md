# Sleep transition pipeline

Sirenia의 timestamped epoch score TSV 폴더를 읽어 전이·bout·생존 분석,
Prism용 표와 그림을 생성하는 Python 패키지입니다. 같은 폴더의 `SKILL.md`는
Codex에서 이 코드를 실행하는 절차입니다. Mouse ID나 조건 이름은 실험별 입력에서
읽고, 실험에 따라 바뀌는 값은 YAML/JSON 설정으로 관리합니다.

## 설치

Python **3.10 이상**을 사용합니다. 분석 환경은 가상환경으로 분리하는 것을 권장합니다.

Windows PowerShell에서 압축을 푼 패키지 폴더로 이동한 뒤:

```powershell
py -m venv .venv
.\.venv\Scripts\python.exe -m pip install --upgrade pip
.\.venv\Scripts\python.exe -m pip install -e .
.\.venv\Scripts\python.exe -m sleep_transition init-config --output experiment.yaml
```

Linux/macOS:

```sh
python3 -m venv .venv
.venv/bin/python -m pip install --upgrade pip
.venv/bin/python -m pip install -e .
.venv/bin/python -m sleep_transition init-config --output experiment.yaml
```

Parquet도 저장하려면 `pip install -e '.[parquet]'`, 테스트 환경은
`pip install -e '.[dev,parquet]'`를 사용합니다. Parquet 엔진이 없을 때는 TSV/Excel을
유지하고 해당 선택 출력이 생략되었음을 기록합니다. Arial 글꼴은 패키지에 포함하지
않습니다. 사용할 수 없으면 대체 글꼴과 경고를 기록하며,
`output.font_path`로 사용 권한이 있는 font 파일을 지정할 수 있습니다.

## 빠른 실행

먼저 `experiment.yaml`에서 경로와 실험 설정을 수정합니다. 경로에 공백·한글이 있으면
CLI에서는 따옴표로 감쌉니다.

```powershell
.\.venv\Scripts\python.exe -m sleep_transition inspect --input "G:\내 드라이브\실험 폴더" --config experiment.yaml
.\.venv\Scripts\python.exe -m sleep_transition run --input "G:\내 드라이브\실험 폴더" --config experiment.yaml --output "G:\내 드라이브\분석 결과"
```

Linux/macOS에서는 `.venv/bin/python`을 사용합니다. 설치 후 `sleep-transition` console
명령도 같은 기능을 제공합니다. 패키지를 설치하지 않은 환경에서는 의존성을 설치한 뒤
`python scripts/run_pipeline.py inspect ...` / `run ...`으로 호출할 수도 있습니다.

`G:\`는 그 드라이브가 연결된 Windows 컴퓨터에서 읽을 수 있습니다. Cloud 컴퓨터는
사용자 PC의 드라이브를 직접 읽지 못하므로, 필요한 원본을 Cloud 입력 폴더로 전달한 뒤
`--input`으로 그 경로를 지정해야 합니다. Codex에서 연결된 Google Drive 도구를 쓸
때에도 대상 파일을 먼저 로컬 작업 폴더로 가져와 분석합니다.

## 실험 설정

기본값은 ZT0=07:00, lights-off=19:00, 목표 ZT0–3, 1시간 bin, epoch 기대값 10초,
genuine **≥30초**입니다. 다음은 자주 바꾸는 항목만 적은 설정입니다. 생략한 항목에는
검증된 기본값이 적용됩니다.

```yaml
input:
  directory: './scores'
  recursive: true

time:
  timezone: Asia/Seoul
  lights_on: '07:00'
  lights_off: '19:00'
  expected_epoch_seconds: 10
  epoch_label: start
  final_epoch_policy: clip_to_header_end

analysis:
  window:
    basis: zt
    start: 0
    end: 3
  bin_seconds: 3600
  bin_basis: zt
  genuine_seconds: 30
  genuine_operator: '>='

comparison:
  reference_condition: sham
  paired: true

output:
  directory: './results'
  formats: [png, pdf, svg]
  font_family: Arial
```

파일에 명시한 상대 경로는 **그 설정 파일의 위치**를 기준으로 해석합니다. CLI의
`--input`/`--output`은 현재 작업 폴더 기준이며 설정값을 덮어씁니다. `inherits`로
공통 설정을 상속할 수 있고, 상속된 경로는 그 경로를 선언한 설정 파일 기준입니다.
알 수 없는 설정 키는 오류로 처리하여 오타가 조용히 무시되지 않도록 합니다.

전체 관찰 구간을 분석하려면:

```yaml
analysis:
  window:
    basis: recording
    start: null
    end: null
```

`recording`의 숫자는 초 단위입니다. 절대 시각을 쓰려면 `basis: clock`,
`start: '07:00'`, `end: '10:00'`을 지정합니다. Clock 범위는 자정을 넘을 수 있습니다.
ZT는 시간 단위이고 자정을 넘는 범위는 예를 들어 `start: 22, end: 26`으로 씁니다.
Bin 폭은 초 단위이며 `bin_basis`는 `zt` 또는 `recording`입니다.

## 입력과 ID

기본 파일명은 `{mouse_id}_{condition}_scores.tsv`입니다. `sham`, `stim`, `base` 등
조건은 고정 목록이 아니며 입력에서 발견합니다. Mouse ID에 underscore가 없다는 기본
규칙과 맞지 않으면 `input.filename_pattern` 또는 manifest로 구분합니다.

Sirenia 헤더 뒤에서 `Date`, `Time`, `Time from Start`, score numeric column을 찾습니다.
Score column이 여러 개면 `input.score_column`으로 선택해야 합니다.

| 원래 code | 상태 |
|---|---|
| 1, 129 | W |
| 2, 130 | NR |
| 3, 131 | R |
| 255 | UNKNOWN |

원래 code는 보존합니다. UNKNOWN과 빠진 epoch는 관찰 공백이며 전이를 연결하지
않습니다. 미등록 code의 기본 처리는 오류이고, 명시적으로 `unknown_code_policy:
unknown`을 선택하면 UNKNOWN으로 남깁니다.

파일명이 복잡하거나 같은 mouse·condition에 여러 session이 있으면 manifest를 씁니다.

```text
path,mouse_id,condition,session_id,exclude
scores/arbitrary_one.tsv,M01,sham,day1,false
scores/arbitrary_two.tsv,M01,stim,day2,false
scores/arbitrary_three.tsv,M02,base,day1,true
```

`input.manifest`에 CSV/TSV 경로를 지정합니다. 각 원본 경로는 manifest 기준입니다.
서로 다른 session은 자동 concatenate하지 않으며, 중복 mouse/condition 파일에는
명시적인 session ID가 필요합니다. ID 오타는 사용자가 확인한 경우에만 해당 실험의
`input.mouse_id_aliases`에 원래 ID→분석용 ID로 지정합니다. 공통 코드에는 특정
실험의 ID나 alias가 없습니다.

## 시간 경계와 사전 점검

`inspect`로 파일 목록과 epoch, 범위, coverage를 확인한 뒤 `run`을 사용합니다.
Epoch는 timestamp 간격에서 추정하여 기대값과 비교합니다. 불규칙 간격, 중복·역전,
헤더 행 수 불일치, 미등록 code, 조건/session 중복은 조용히 보정하지 않습니다.
기대값을 의도적으로 지정하지 않으려면 `expected_epoch_seconds: null`로 관측 간격만
추정할 수 있지만, 규칙적 누락과 실제 긴 epoch는 파일만으로 구별할 수 없습니다.
기본 10초 기대값 대조를 권장합니다. 서로 다른 epoch 혼합은 기본 거절하며 명시적으로
허용해도 lag가 다른 epoch probability는 같은 비교로 합치지 않습니다.

프로토콜의 목표 `[07:00,10:00)`와 실제 score가 지원하는 범위를 구분합니다. 계산
구간은 두 범위의 교집합입니다. `06:59:58–07:00:08` epoch가 있으면 목표 안의
8초만 상태 노출시간에 반영합니다. Timestamp를 07:00으로 이동하거나 동일 행 수로
강제 정렬하지 않습니다. 전이는 정수 count로 유지합니다.

기본 `clip_to_header_end`는 헤더 `[Start,End)`까지만 관찰 범위로 인정합니다.
마지막 timestamp가 End와 같은 1,081행/3시간 export에서 10초를 추가 산정하지
않는 보수적 정책입니다. Sirenia의 마지막 row가 실제로 그 뒤 10초를 나타낸다는 것이
검증된 input profile에는 `full_last_epoch`를 명시할 수 있습니다. 이 선택은 QC와 실제
설정에 남으며, 기본 정책의 경계 부족이 실제 원본에 정보가 없다는 확정은 아닙니다.

각 끝에서 최대 1 epoch의 부족은 기본적으로 `accepted_with_edge_loss`로 표시하고
실제 관찰시간을 분모로 씁니다. 더 큰 부족이나 내부 gap은 `review_required`로 남겨
기본 그룹 비교에서 제외하고 개별 descriptive 결과는 보존합니다. 허용치는
`analysis.max_edge_loss_epochs`로 조정합니다. 파일 전체와 각 bin의 coverage가 저장됩니다.

앞으로 목표가 07:00–10:00이라면 06:55–10:05처럼 여유를 두어 export한 뒤 분석
목표만 정확하게 crop하면 경계 coverage와 bout 자격 확인에 도움이 됩니다. ±5분은
편의상 예시이며 필수 값이 아닙니다.

## 분석 정의

자세한 수식과 한계는 [references/definitions.md](references/definitions.md)에 있습니다.

- **Raw:** 모든 유효 실제 전이.
- **Genuine source:** 출발 bout ≥30초인 실제 전이. 기본 genuine 결과.
- **Genuine both:** 출발·도착 bout 모두 ≥30초인 실제 전이. 보조 결과.

10초 epoch에서 ≥30초는 3 epochs입니다. 짧은 bout를 지워 이웃을 이어 붙이지
않습니다. W/S는 NR과 R을 S로 바꾼 다음 bout를 다시 만들고 자격을 판정합니다.
Bout는 전체 연속 관찰에서 검출한 후 bin에 집계합니다.

| 지표 | 분모/의미 |
|---|---|
| Count | 실제 전이 횟수 |
| Source-time rate | 출발 상태 관찰시간(h) |
| Recording frequency | 전체 유효 관찰시간(h), mode 간 동일 |
| Epoch probability | 유효 source→next pair 수; self-transition 포함 |
| Destination fraction | 출발 상태의 실제 전체 이탈 수 |

Genuine source-time rate는 qualifying source bout의 관찰시간 전체를 분모로 합니다.
Threshold 이후의 hazard와는 다른 descriptive 지표입니다. 분모가 없으면 NA,
관찰시간이 있는데 전이가 없으면 0입니다. 경계에서 자격을 확인할 수 없는 bout는
short와 구분합니다. Genuine both의 미확정 목적지는 불확실한 결과를 0으로
간주하지 않고 미확정 event 수·가능 범위를 제공합니다.

Survival은 onset이 확인된 bout로 상태 유지 KM를 계산합니다. Target 끝과 gap에서는
censor하고, 목적지별 누적 전이는 경쟁 이탈을 고려한 CIF로 제공합니다. Genuine
조건부 survival은 정확히 30초에서 끝나는 event도 포함합니다. 도착 bout가 짧다는
이유로 실제 exit를 censor하지 않습니다. Bout age hazard와 ZT별 rate는 다른 시간축입니다.

독립 단위는 mouse입니다. 반복 session은 mouse 안에서 먼저 집계하고 그룹 오차를
계산합니다. Pooled-bout 곡선은 descriptive estimate이며 충분한 mouse가 있을 때
mouse-cluster bootstrap CI를 제공합니다. 모델/마우스/event 정보가 부족하면 HR과
조건 비교를 계산하지 않고 이유를 남깁니다. 기본 모델 최소 mouse 수와 event 수는
`comparison.min_mice`, `comparison.cox_min_events`에 있습니다.

## 결과 폴더

실행마다 새 폴더를 생성하고 성공 시 완료 marker를 남깁니다. 실패한 부분 결과는
성공으로 표시하지 않습니다.

```text
실험명_실행시각/
├── report.html
├── summary.xlsx
├── prism/
│   ├── transition_counts.xlsx
│   ├── transition_rates.xlsx
│   ├── timecourses.xlsx
│   ├── survival.xlsx
│   └── bout_distributions.xlsx
├── figures/
├── data/
│   ├── metrics_long.tsv
│   ├── bouts.tsv
│   └── transitions.tsv
└── run_info/
    ├── config_used.yaml
    ├── input_manifest.tsv
    └── qc.tsv
```

`report.html`은 QC·설정·그림·비교 결과를 확인하는 시작점입니다. `summary.xlsx`에는
개체별 전체/phase/bin 결과를 모읍니다. `prism/`의 각 파일은 `Prism` 시트 한 장으로
구성됩니다. 원하는 표 제목(예: `count_raw_W_to_NR_whole`)을 찾아 바로 아래의
열 머리글과 개체별 값을 복사하세요. 숫자 0은 관찰된 0이고 빈칸은 결측입니다.
기본 ZT0–3처럼 모든 기록에서 같은 명기 또는 암기 구간이 분석 범위 전체와 일치하면
전이 수·비율 파일에는 `whole`만 표시합니다. 분석 범위가 명기와 암기에 걸치면
`whole`, `D0 light`, `D0 dark`처럼 구간별 표가 함께 표시됩니다.

PNG/PDF/SVG 그림은 개체 점과 paired line,
설정된 font/색상을 사용합니다. 적용 font와 대체 여부도 저장합니다.

**Prism 주의:** 일반 Prism KM 재계산은 conditional/delayed-entry survival,
competing-risk CIF, mouse-cluster CI를 재현하지 못합니다. 이런 분석은 Python의
추정값·CI를 XY로 옮겨 그립니다. Raw survival은 duration/event 표를 함께 제공하고,
version-dependent censor paste 표현은 workbook 설명을 확인합니다.

## 자극 정렬 및 추가 입력

`stim`이라는 조건명만으로 자극 onset은 알 수 없습니다. 자극 시각이 있으면
`events.path`와 pre/post/bin 설정을 사용합니다. CSV/TSV 예시는 다음과 같습니다.

```text
mouse_id,condition,session_id,event_id,onset_seconds,duration_seconds
M01,stim,day2,laser_001,600,30
M01,stim,day2,laser_002,1200,30
```

`onset_seconds`는 **기록의 첫 score timestamp부터의 초수**이며 ZT0부터의 초수가
아닙니다. 대신 `onset_local`에 날짜 포함 시각을 적을 수 있습니다. 두 형식을 함께
쓰면 서로 일치해야 합니다. Mouse/condition과 필요시 session으로 recording을
구분하거나, 검사 결과의 `recording_id`를 명시합니다.

```yaml
events:
  path: './events.csv'
  pre_seconds: 120
  post_seconds: 300
  bin_seconds: 10
```

이 모듈은 onset에 정렬한 **고정 lag probability**입니다. Lag d=`bin_seconds`에 대해
상대 시각 t의 source는 onset+t−d, target은 onset+t에서 평가하고 self-transition도
포함합니다. 같은 mouse의 event들을 먼저 모아 확률을 구한 뒤 mouse 간 평균/SEM을
구합니다. Main target window와 별개로 전체 available 기록에서 참조하고, unavailable
pair는 missing으로 유지합니다. 겹치는 event window는 관측을 재사용하므로 flag와
함께 descriptive로 제공하며 독립 trial을 가정한 유의성 검정은 만들지 않습니다.

EEG PSD와 spindle density는 원신호 또는 검출 event가 필요한 별도 확장 영역이며
score TSV만으로 생성하지 않습니다.

## Codex skill로 사용

이 폴더 전체를 Codex에서 사용하는 skill 위치에 `sleep-transition` 이름으로 배치합니다.
프로젝트에 포함할 때는 `.agents/skills/sleep-transition/`처럼 프로젝트의 skill
디렉터리에 배치하고, 개인용 등록 경로는 사용하는 Codex 클라이언트의
[공식 skill 안내](https://developers.openai.com/codex/skills)를 따릅니다.
`SKILL.md`와 Python 코드·설정·references를 함께 유지해야 합니다.
Python 의존성 설치는 별도로 필요합니다. 이 ZIP을 만드는 것과 현재 사용 중인
Codex에 자동 등록하는 것은 별도이며, 개인 설정 폴더를 임의로 수정하지 않습니다.

사용 예:

> 이 폴더를 sleep transition 분석해 줘. ZT0는 07:00, 목표는 ZT0–3,
> bin은 30분, genuine은 30초 이상으로 해 줘.

Skill은 사전 점검→설정 저장→Python 실행→결과 설명을 담당합니다. 같은 설정으로
CLI에서도 동일 분석을 재실행할 수 있습니다.

## 검증과 재현성

```sh
python -m pytest
```

테스트는 합성 Sirenia 예제로 code mapping, ≥30초 경계, W/S 통합, short-bout/gap
비연결, 시간 bin 경계, 끝점 exposure, KM/CIF known answer와 censoring을 검증합니다.
실제 연구 데이터는 배포용 테스트 fixture에 포함하지 않습니다. 각 실행은 resolved
config, input hash, 버전·seed와 QC를 보존합니다.

참고 PPT의 출력 유형을 반영한 자체 정의를 제공합니다. 원문에서 확인하지 못한 세부
수식까지 모든 논문과 동일하게 재현한다고 주장하지 않습니다.
