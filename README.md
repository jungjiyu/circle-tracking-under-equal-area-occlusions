# 동일 가림률에서 가림 형태에 따른 원형 물체 추적 오차 분석

로봇응용시스템 Term Project · 컴퓨터공학전공 20231073 정지유

[발표자료 열기](https://jungjiyu.github.io/circle-tracking-under-equal-area-occlusions/) · [PDF 보기](https://jungjiyu.github.io/circle-tracking-under-equal-area-occlusions/presentation.pdf)

원판을 한쪽에서 가릴 때와 중앙을 띠 모양으로 가릴 때의 위치 추적 오차를 비교했습니다. 128개 합성 영상에 동일한 등속 칼만 필터를 적용하고, 다섯 가지 측정 규칙에 따른 오차와 보정률을 분석했습니다.

## 연구 자료

- [논문 PDF](research/paper.pdf) · [논문 HTML](research/paper.html)
- [MATLAB 추적 및 검증 코드](research/run_experiment.m) · [합성 영상 입력 데이터](research/data/inputs.mat)
- [MATLAB 실험 결과](research/matlab_results/) · [조건별 평균](research/matlab_results/summary.csv) · [검증 기록](research/matlab_results/verification.txt)
- [논문 그림과 추적 시연 GIF](research/figures/) · [Python 참조 구현](research/reference.py) · [Python 참조 결과](research/results/)

MATLAB에서 `research` 폴더를 현재 폴더로 지정하고 `run_experiment`를 실행하면 됩니다. 입력 데이터와 Python 참조 결과가 포함되어 있어 MATLAB 실험에 Python 설치는 필요하지 않습니다. 실행 시 `matlab_results/`의 결과 파일이 갱신됩니다. 데이터 구조와 재현 절차는 [실험 안내](research/README.md)에서 확인할 수 있습니다.

## 발표자료 사용법

브라우저에서 열거나 `index.html`을 다운로드해 오프라인에서 실행할 수 있습니다. 6장에 들어가면 두 가림 조건의 추적 결과가 같은 시간축으로 재생됩니다.

| 키 | 동작 |
| --- | --- |
| ← / → | 이전 장 / 다음 장 |
| F | 전체 화면 전환 |
| Home / End | 첫 장 / 마지막 장 |
| P / R | 6장 시연 일시 정지·재개 / 처음부터 재생 |

발표자료에 포함한 Wanted Sans 글꼴은 [SIL Open Font License 1.1](OFL.txt)을 따릅니다.
