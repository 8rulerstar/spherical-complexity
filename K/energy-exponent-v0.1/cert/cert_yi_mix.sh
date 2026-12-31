#!/bin/zsh
# 정리 Y 전 구간 인증을 혼합마다 (a+b_계수). 구간은 자동. 다시 실행하면 같은 코드판으로 끝난 공은 건너뛴다.
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1; PY=${PY:-python3}; NW=${NW:-8}
for m in ${=MIXES:-4+40_.15 3+40_.15 3+30_.15 3+20_.2 4+60_.12 4+40_.1 4+40_.2 4+50_.15 3+60_.1 3+100_.03 4+100_.06}; do YMIX=$m $PY -W ignore cert_yi_all.py $NW; done | tee cert_yi_mix.out
