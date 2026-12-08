# 인접 문헌과 조회 범위

[증명] Dumitriu·Edelman 정리 2.1의 Householder 축소에서는 실대칭 GOE의 남은 블록이 독립 GOE이고, 한 열의 가우스 성분과 나머지 길이가 독립이다. 여기서는 스핀 하나의 장을 관측한 다음 같은 축소를 적용한다. 두 스핀의 공유 열과 안정성에 따른 절단은 별도의 계산이다. [정리 2.1](https://math.mit.edu/~edelman/publications/matrix_models.pdf#page=6)

[증명] Gamboa·Rouault는 태그한 벡터의 가중 스펙트럼 측도의 큰편차를 반원법칙의 역방향 상대엔트로피와 고유값 이탈 항으로 표현한다. 행렬값 판은 Gamboa·Nagel·Rouault가 다룬다. 안정 상태의 에너지 창에는 별도로 행의 양수 제약과 좌표분포가 들어간다. [스칼라 논문](https://arxiv.org/abs/0804.4322) · [행렬값 논문](https://arxiv.org/abs/1601.08135)

[수치만] 2026-12-08 조회에서 arXiv의 2026년 11월 이후 논문, OpenAlex의 \(\texttt{Ising quenched complexity Lanczos}\) 제목·초록 검색, GitHub 코드의 \(\texttt{"quenched complexity" "Lanczos" language:TeX}\), McKenna·Wu의 Semantic Scholar 인용 목록을 확인했다. OpenAlex는 15건을 반환했고 상위 5건은 양자계의 spread complexity, 신경망 양자 상태, 베타 앙상블에 관한 논문이었다. GitHub 검색 결과와 조회된 인용 목록은 각각 0건이었다. SK 검색에는 McKenna·Wu의 gapped 상태 기대 개수 연구가 포함됐다. 검색어와 색인 범위에 한계가 있으며 이 기록으로 우선권을 판단하지 않는다. [McKenna·Wu](https://arxiv.org/abs/2611.08374) · [인용 목록](https://api.semanticscholar.org/graph/v1/paper/ARXIV:2611.08374/citations?fields=title%2Cyear%2CexternalIds&limit=30) · [기존 조사](../sources/E.md)

[수치만] 2026-12-08 01:26 KST. SK의 유한온도 자유에너지 수렴과 바닥 근방 국소장 자료를 추가 대조했다. Aronow·Lopatto의 결과는 주어진 온도에서 유한 크기 자유에너지 편향과 꼬리를 다룬다. Erba 등의 quench 논문은 국소 탐색으로 도달한 상태의 에너지와 국소장 밀도를 수치로 연구한다. 이 구분은 바닥 에너지 바로 아래의 안정 상태 개수를 읽어내는 데 중요하다. [Aronow·Lopatto](https://arxiv.org/abs/2609.09103) · [Quenches in the Sherrington-Kirkpatrick model](https://doi.org/10.1088/1742-5468/ad685a)

[증명] 바닥 부근에서 사용한 가정과 정리 번호를 확인했다. Hazan·Jaakkola 따름정리 1은 좌표별 Gumbel 섭동으로 로그 분배함수를 제한한다. Sellke 정리 1과 (1.2)는 i.i.d. 외부장의 법칙에 대해 영온 Parisi 함수의 초기값을 평균한다. Chen·Handschy·Lerman 명제 2와 3은 영온 PDE의 공간 정칙성과 영온 Parisi 측도 지지점에서의 곡률 부등식을 준다. [섭동 부등식](https://arxiv.org/pdf/1206.6410) · [외부장에서의 영온 정리](https://arxiv.org/pdf/2105.03506#page=4) · [정칙성과 곡률 부등식](https://arxiv.org/pdf/1609.04368#page=14)

[수치만] 2026-12-08 02:28 KST. Stiefel 다양체에서 경험 좌표의 큰편차를 다룬 Kim·Ramanan의 정리 2.8과, 가우스 근사에 사용되는 Hermite 전개를 다룬 Bobkov·Chistyakov·Götze를 대조했다. Chatterjee의 여러 골짜기 정리는 거의 직교하는 저에너지 배치를 다루며 각 배치의 모든 단일 뒤집기 부등식을 주지 않는다. 영온 다단계 시험의 제안값에는 Oppermann·Schmidt의 수치상 순서함수를 사용했다. Pankov의 식 (13), (14)는 유효장 엔트로피와 온사거 항을 비교할 수 있게 한다. 수치 제안값의 정확성은 개수 증명이나 바닥 상계 인증의 가정에 쓰지 않았다. [Stiefel 큰편차](https://arxiv.org/abs/2105.04685) · [엔트로피 전개](https://arxiv.org/abs/1104.3994) · [여러 골짜기](https://arxiv.org/abs/0907.3381) · [영온 시험](https://arxiv.org/abs/cond-mat/0509700) · [영온 엔트로피](https://arxiv.org/pdf/cond-mat/0512253#page=3)

[증명] 고유공간에서 추출한 여러 배치의 쌍별 겹침을 제한한 뒤 안정 조건을 버린 열적 압력은 Panchenko의 벡터 스핀 모형에 속한다. 원문 5쪽과 9쪽의 정리 2, 보조정리 2에서 자기 겹침 행렬을 고정한다. 단일 뒤집기 안정성은 그 자기 겹침만으로 정해지지 않는다. [Panchenko 원문](https://arxiv.org/pdf/1512.04441)

[증명] Panchenko의 압력 미분 가능성 정리 1에서 순수 2-spin의 역온도 기울기가 존재한다. 이 결과와 유한 차분 Chernoff 추정으로 제한을 두지 않은 배치의 에너지 창 지수를 얻고, 그 값과 안정 배치 지수의 엄격한 차이를 비교했다. [미분 가능성 정리 1](https://arxiv.org/pdf/0709.1514) · [Parisi 압력 정리 1](https://arxiv.org/pdf/1112.4409)

## 2026-12-08 · 고정 스핀의 자유 최대점과 저온 엔트로피

[증명] 가우스 외부장 문제는 Sellke 정리 1과 최적 확산의 성질을 사용한다. H.-B. Chen 정리 1.3은 정확히 영외부장 SK의 영온 파리시 측도 지지가 전체 구간이라는 진술이다. W.-K. Chen 정리 3은 같은 결합과 다른 외부장의 양의 온도 Gibbs 겹침을 다룬다. 이 정리에서 영온의 두 최적점에 대한 필요한 직교 영역 확률은 바로 따라오지 않는다. [Sellke](https://arxiv.org/abs/2105.03506) · [H.-B. Chen, 정리 1.3](https://arxiv.org/pdf/2607.18032#page=3) · [W.-K. Chen, 정리 3](https://arxiv.org/pdf/1211.7354#page=5)

[증명] H.-B. Chen 명제 2.1의 끝점 모멘트와 Lopatto 정리 B.1의 끝점 원자 하계는 이번 열적 엔트로피 비교에 선행한다. Pankov의 저온 엔트로피 계수는 물리적 스케일링 해의 정밀 수치다. 여기서 얻은 두 상수와 전형적 단일 안정 상태의 지수는 서로 다른 양이다. [끝점 모멘트](https://arxiv.org/pdf/2607.18032#page=5) · [끝점 원자](https://arxiv.org/pdf/2610.00127#page=42) · [Pankov](https://arxiv.org/abs/cond-mat/0512253)
