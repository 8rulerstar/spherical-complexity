# SK 쌍 상계와 고확률 증폭의 독립 감사

[증명] [구간산술 인증] 에너지 .69, .70, .72, .74의 원래 분산 상한 및 .03을 줄인 상한, 에너지 .75의 양의 마진 세 경우에서 계산한 상계의 방향과 전체 겹침 피복을 확인했다. 원래 분산 상한에서 개수가 annealed 지수와 같다는 결론은 분산 게이트를 부과한 개수에 적용한다. 에너지 .75의 마진 .093, 분산 .4999 결과는 더 큰 집합에 대한 양의 **하한**이다. [영마진 증명](exact/METHODS.md) · [양의 마진 증명](../pair-law/positive/PROOF.md)

## 수식과 적분

[증명] 양의 마진을 $b$, $u=1+r$, $w=u/2$로 둔다. 정규화된 기울인 두 좌표 각각의 평균을 $m_1$이라 쓰면 $J_a=2(m_1-a)/u$이다. 따라서 $G(a)=-a^2/2+wJ(a)$는 $G'(a)=m_1-2a$를 만족한다. 제곱항 승수 $g\le0$에서 양의 사분면에 지지된 가중치가 로그오목이므로 $G''\le-1$. 임의의 시험 이동에서 $G(a)+G'(a)^2/2$는 $\sup G$의 상계다. 두 이동의 상계를 합치고 $2l\mu+2gM+2s$를 빼면 단일 지수 제곱 대비 쌍 초과의 상계가 된다. 두 상태가 유한 창 안에서 따로 움직이는 경우에는 두 창의 오차를 각각 더해야 한다. 각 상태의 에너지와 제2모멘트가 모든 표본에서 같다고 두는 단계는 없다.

[증명] 기본 코드의 적분은 $p(T,R)=\Phi(T)-\pi^{-1}\int_0^{\sqrt{(1-R)/(1+R)}}e^{-T^2(1+x^2)/2}(1+x^2)^{-1}\,dx$이다. $p_T>0$, $p_R>0$이므로 $T,R$ 상자의 두 대각 끝점으로 함수값을 감싼다. $p_T=2\phi(T)\Phi(T\sqrt{(1-R)/(1+R)})$, $p_R=e^{-T^2/(1+R)}/(2\pi\sqrt{1-R^2})$이다. Arb 급수의 고차 계수는 이 두 미분의 체인 법칙을 적분하여 구한다. 코드의 실수부는 실수 적분값을 포함한다. 복소 커널은 유리함수와 전함수로 구성되어 있고 분모가 0을 포함하면 Arb가 유한한 역수를 만들 수 없다. 지정한 적분 허용오차 자체를 인증 오차로 간주하지 않고 최종 공의 상단이 음수인지 검사한다. [원 코드](exact/verify.py)

[구간산술 인증] $T,R$의 부호와 크기가 다른 일곱 점에서 독립 수식 $p(T,R)=\Phi(T)^2+\int_0^R p_R(T,x)\,dx$의 52자리 Decimal 외향 구간과 145비트 Arb 구간이 모두 교차했다. 대조군으로 $q=.5$에서 같은 상계의 양의 블록 이동만 $.30$ 증가시켰다. 네 에너지의 원래 상단은 차례로 $-.00935,-.00772,-.00447,-.00136$보다 작았고, 변경한 상계의 **하단**은 각각 $.01652,.02091,.02946,.03761$보다 컸다. 잘못 선택한 시험 이동은 엄격한 음수 판정에서 FAIL이다. [독립 Decimal 적분](../pair/certified.py)

## 중앙과 분할의 재계산

[증명] 원점에서 양쪽 이동은 $e$이고 한 상태의 평균과 분산이 정확히 목표와 일치해 $U(0)=0$이다. 블록 교환으로 홀수 차수가 사라진다. 원점 이동 최대점의 미분은 $\pm ev/(2-v)$이다. 코드가 이 기울기를 사용하므로 실제 최대 이동과 시험 이동의 차는 $O(q^2)$이고 접선 보정의 제곱은 $O(q^4)$이다. $l(q),g(q)$의 $q^2$ 계수도 단일 평균과 제2모멘트 방정식에 의해 2차항에 기여하지 않는다. 따라서 $U''(0)=v((2e)^2-(2-v)^2)/(2-v)$이다. $v=2-2e$에서 0차부터 3차까지 정확히 소실된다는 이 항등식이 필요하다. Taylor 계수 구간이 0을 포함한다는 검사만으로는 충분하지 않다. 이를 설명하는 수식이 영마진 증명에 반영되어 있다. [중앙 점검](exact/cap_verify.py)

[구간산술 인증] 저장된 각 패널을 유리수 중점에서 양분하고, 중간영역 평균값 정리의 기준점을 왼쪽에서 폭의 $3/8$ 지점으로 옮겼다. Arb 정밀도를 105비트에서 145비트로 올렸다. 새 검사에서도 모든 상단이 음수였다. 표의 각 상단은 0 방향으로 반올림한 값이다. 중앙 검사는 분산을 줄인 경우 $U''$, 원래 상한에서는 $U^{(4)}/24$를 대상으로 한다. 중간 검사는 두 경우 모두 $U$ 자체를 대상으로 한다.

| $e$ | 분산 축소 | 재검사 패널 수 | 중앙 최대 상단 이하 | 중간 최대 상단 이하 |
|---:|---:|---:|---:|---:|
| .69 | .03 | 1,088 | −.02219 | −.0000209 |
| .70 | .03 | 1,088 | −.02067 | −.0000195 |
| .72 | .03 | 1,090 | −.01752 | −.0000194 |
| .74 | .03 | 1,094 | −.01419 | −.0000209 |
| .69 | 0 | 1,130 | −.07816 | −.0000161 |
| .70 | 0 | 1,162 | −.06438 | −.0000158 |
| .72 | 0 | 1,224 | −.04139 | −.0000085 |
| .74 | 0 | 1,622 | −.01513 | −.0000038 |

[증명] 각 패널의 승수는 그 패널에서 상수로 썼다. 다른 패널에서 다른 상계를 사용해도 각 상계가 전체 쌍 지수를 누르므로 접합점에 연속인 시험함수가 필요하지 않다. 원 코드에서 패널 양끝을 생성하는 이진 분할은 이 깊이의 정수와 이진 유리수를 정확히 표현한다. 재검사에서는 좌표를 Fraction으로 읽고 양의 폭, 양쪽 닫힌 끝점의 일치와 최종 .998을 확인했다. CSV에 표시하는 상단의 이진64 변환은 최종 판정 이후에만 수행된다.

## .75의 양의 마진

[구간산술 인증] 양의 마진 코드의 $X-b$ 좌표 이동을 피한 별도 식으로 세 경우의 모든 패널을 재계산했다. $v_\pm=(1\pm r)/(1-2g(1\pm r))$, $\sigma^2=(v_++v_-)/2$, $d=a/(1+r)+l$을 원 좌표에서 사용한다. 정규 누적함수 문턱은 $(dv_+-b)/\sigma$이며 완전제곱의 상수는 $-a^2/(1+r)+d^2v_+$이다. 원래 마진 코드의 $2(lb+gb^2)$ 항을 이 독립 표현에 넣지 않는다. 각 경우의 양 끝점에서 Hamming 엔트로피가 단일 지수보다 작다는 것도 재확인했다. [마진 코드](../pair-law/positive/verify.py) · [단일 지수와 끝점](../pair-law/positive/one_and_tail.py)

| $b$ | $v$ | 중앙 재검사 패널 | 중간 재검사 패널 | 중앙 최대 상단 이하 | 중간 최대 상단 이하 | 끝점 연결 |
|---:|---:|---:|---:|---:|---:|---:|
| .100 | .4990 | 1,024 | 1,804 | −.0004960 | −.000000000837 | .9997 |
| .100 | .4975 | 512 | 1,582 | −.001568 | −.0000000424 | .9998 |
| .093 | .4999 | 2,048 | 4,550 | −.0000529 | −.000000000164 | .9994 |

[구간산술 인증] 재검사에는 각 원 패널의 절반, 145비트와 $3/8$ 기준점을 사용했다. .100 두 경우에는 가까운 표 좌표의 시험 승수를 골랐고, 필요한 경우 패널을 더 나눴다. .093에서는 고정 기준점의 보간 승수를 사용했다. 어떤 승수를 사용하더라도 해당 패널 내 미분을 계산할 때에는 상수로 유지했다. 원 코드의 곡선에서 얻은 식, Arb와 시험 승수 제안은 공유한다. 이 감사에서 서로 다른 적분 백엔드로 전 구간을 재인증했다고 주장하지 않는다.

## 고확률 하한으로 넘어가는 조건

[증명] $|q|$가 1에 가까울 때는 한 배치를 지정한 다음 Hamming 구에서 상대 배치를 센다. 정규화한 초과 상계는 $H((1-|q|)/2)-s$이며, 닫힌 꼬리구간 전체에서 시작점 값이 가장 크다. 에너지·모멘트 창에서 가중치를 바꾸는 비용은 고정 승수들의 차에 창의 폭을 곱한 만큼이다. 유한한 중간 패널에서 최소 여유가 양수이므로 충분히 좁은 고정 창을 일괄 선택할 수 있다.

[증명] 분산 상한을 정확히 채운 점의 음의 4차항은 그 점 자체에서 상수배 2차 모멘트를 주지 않는다. 평균은 고정하고 분산을 조금 낮추며 마진에 여유를 주는 근방을 사용한다. 정확한 원점 조건과 중앙 4차항은 이 파라미터에 연속이고 2차항은 엄격한 음수가 된다. 창 치환의 $O(\eta q^2)$ 오차는 그 음의 2차항이 흡수한다. $n^{-1/2}\exp(-cnq^2)$의 겹침별 합에 상수 상계가 생긴 뒤에 Paley–Zygmund를 적용한다. .75의 세 시험분산은 이미 엄격한 음의 곡률을 갖는다.

[증명] 목표 창보다 엄격한 에너지·분산·마진으로 양의 상수 확률 하한을 얻는다. 순위통계의 활성 규격을 나누면 행 분지의 대칭성 항은 $4/\log(n/2)$, 에너지 또는 정규화한 중심화 장노름의 전체 기울기 제곱 항은 $4/n$ 이하이다. 따라서 고정 여유를 갖는 양의 상수 확률 하한이 목표 창의 고확률 하한으로 넘어간다. 창의 폭은 이 논증에서 $n$보다 먼저 0으로 보내지 않는다. .75에서 증명한 하한은 $.002849096845140589328682327$이며 단일 지수의 유리 하단보다 작음도 확인했다.

[구간산술 인증] 검토한 프로그램의 SHA-256은 영마진 verify.py가 a1d2f132a618ae204d63948f6c5a6fcbef39876f9c3f51b9aa1a34d2afcb2367, cap_verify.py가 fed4f1f445a07c3e4244a6791318bea2c26f111368a425f2b72046a89645c7f6, 양의 마진 verify.py가 da20ba9fb071ebf95ca77e21f5779664e5a88ef0f0bd3219596cbb541d13944c, one_and_tail.py가 0584c5db209b8b66a2e5a1d7af5932ee879605f954b7c7ddbd42095ae49d6cdd이다. 판정은 Python의 assert 검사가 켜진 실행으로 확인했다.

## 재현 명령

[구간산술 인증] Python 3과 python-flint 0.8.0을 사용한다. 다음 명령은 E 디렉터리에서 실행하며 출력은 표준출력이다. 소스의 원래 105비트 실행은 lower/exact에서 `python -B verify.py`와 `python -B cap_verify.py`, pair-law/positive에서 `python -B verify.py`이다. 아래 코드는 저장한 전체 피복을 입력으로 받되, 모든 절반 패널의 부호를 다시 판정한다.

```sh
python -B - <<'PY'
import bisect, csv, sys
from fractions import Fraction as F
from pathlib import Path
E = Path.cwd()
P = E / 'lower/exact'
D = E / 'pair-law/positive'
sys.path[:0] = [str(P),str(D)]
import verify as v
import cap_verify as cap
from one_and_tail import single
A = v.A
v.ctx.prec, v.ctx.cap = 145, 6
def ball(x):
    return A(x.numerator)/x.denominator
def num(x):
    return A(str(x.lower)).union(A(str(x.upper)))
def read(p):
    with p.open() as f:
        return list(csv.DictReader(f))
def trial(row):
    return tuple(A(row[k]) for k in ('plus','minus','lam','gam'))
for prefix in ('','cap-'):
    for e in ('0.69','0.70','0.72','0.74'):
        rs = [r for r in read(P/(prefix+'dual.csv')) if r['e']==e]
        prm = v.params(e,rs[0]['slack'],rs[0]['t'])
        if prefix:
            r = next(x for x in read(P/'cap-taylor.csv') if x['e']==e)
            c = [A(r[k]) for k in ('shift2','lin2','quad2')]
        count = 0
        prev = F(0)
        for r in read(P/(prefix+'boxes-'+e+'.csv')):
            lo,hi = F(r['1000q_low'])/1000,F(r['1000q_high'])/1000
            assert prev==lo<hi
            prev = hi
            for k in (0,1):
                a = ball(lo+(hi-lo)*k/2)
                b = ball(lo+(hi-lo)*(k+1)/2)
                cell = a.union(b)
                x = (5*a+3*b)/8
                if r['domain']=='center':
                    z = cap.central(cell,prm,c)[4] if prefix else 2*v.upper(cell,prm,None,True,3)[2]
                else:
                    tr = trial(rs[int((lo+hi)*250)])
                    z = v.upper(x,prm,tr,False,1)[0]+v.upper(cell,prm,tr,False,2)[1]*(cell-x)
                assert z<0
                count += 1
        assert prev==F('.998') and v.entropy(A('.001'))<prm[-1]/2
        print(prefix,e,count)
def direct(z,r,l,g,n):
    u,w = 1+r,1-r
    vp,vm = u/(1-2*g*u),w/(1-2*g*w)
    sig = ((vp+vm)/2).sqrt()
    R = (vp-vm)/(vp+vm)
    d = z/u+l
    m = d*vp
    T = (m-margin)/sig
    p = v.orth(T,R,n)
    mu = m+vp*v.normal(T)*v.cdf(T*((1-R)/(1+R)).sqrt())/(sig*p)
    J = -z*z/u-((1-2*g*u)*(1-2*g*w)).log()/2+d*d*vp+p.log()
    return -z*z/2+u*J/2+(mu-2*z)**2/2
v.calc_row = direct
for bv,sl,end in [('.10','.001','.9997'),('.10','.0025','.9998'),('.093','.0001','.9994')]:
    margin = A(bv)
    _,l,g,s,_ = single(sl,bv)
    m,V = A('1.5'),A('.5')-A(sl)
    prm = (m,V,m*m+V,num(l),num(g),num(s))
    rs = [r for r in read(D/'dual.csv') if F(r['b'])==F(bv) and F(r['slack'])==F(sl)]
    qs,ys = [F(r['q']) for r in rs],[trial(r) for r in rs]
    counts = [0,0]
    prev = F(0)
    for r in read(D/('boxes-'+sl+'.csv')):
        lo,hi = F(r['q_low']),F(r['q_high'])
        assert prev==lo<hi
        prev = hi
        phase = int(r['branch']=='middle')
        anchor = (lo+hi)/2
        if bv=='.10' and lo>=F('.998'):
            stops = sorted(set(x for x in map(F,['.998','.9992','.9996','.99975',end]) if x<=F(end)))
            anchor = next((a+b)/2 for a,b in zip(stops,stops[1:]) if a<=lo and hi<=b)
        tr = trial(min(rs,key=lambda y:abs(F(y['q'])-anchor)))
        mid = (lo+hi)/2
        work = [(lo,mid,0),(mid,hi,0)]
        while work:
            a,b,depth = work.pop()
            c = (5*a+3*b)/8
            cell,x = ball(a).union(ball(b)),ball(c)
            if phase==0:
                z = 2*v.upper(cell,prm,None,True,3)[2]
            else:
                if bv=='.093':
                    j = bisect.bisect_left(qs,c)
                    t = ball((c-qs[j-1])/(qs[j]-qs[j-1]))
                    tr = tuple(y+t*(h-y) for y,h in zip(ys[j-1],ys[j]))
                z = v.upper(x,prm,tr,False,1)[0]+v.upper(cell,prm,tr,False,2)[1]*(cell-x)
            if z<0:
                counts[phase] += 1
            else:
                assert depth<14
                mid = (a+b)/2
                work.extend([(a,mid,depth+1),(mid,b,depth+1)])
    assert prev==F(end) and v.entropy((1-ball(prev))/2)<num(s)
    print(bv,sl,counts)
PY
```
